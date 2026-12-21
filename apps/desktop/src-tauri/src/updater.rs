//! In-app GitHub Releases update checker with strict SHA-256 verification.
//!
//! - `app_check_update` never fails loudly: offline, timeout, 404 (private repo / no release yet)
//!   and rate limits all return `status: "offline_or_private"` with `update_available: false`.
//! - `app_download_and_open_update` only accepts this repository's GitHub URLs, refuses path
//!   traversal in asset names, verifies the installer against `SHA256SUMS.txt`, deletes it on any
//!   mismatch, and only then hands it to the OS launcher.

use std::fs;
use std::io::{Read, Write};
use std::path::{Path, PathBuf};
use std::time::Duration;

use reqwest::Url;
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};

pub const CURRENT_VERSION: &str = env!("CARGO_PKG_VERSION");
pub const RELEASES_API_URL: &str =
    "https://api.github.com/repos/jameshyojaelee/BondSmith/releases/latest";
pub const RELEASES_PAGE_URL: &str = "https://github.com/jameshyojaelee/BondSmith/releases";
pub const GUIDE_BOOK_URL: &str = "https://jameshyojaelee.github.io/BondSmith/guide/";
const REPO_PATH_PREFIX: &str = "/jameshyojaelee/BondSmith/";
const SHA256SUMS_NAME: &str = "SHA256SUMS.txt";
const CHECK_TIMEOUT: Duration = Duration::from_secs(4);
const MAX_SUMS_BYTES: u64 = 1024 * 1024;
const MAX_INSTALLER_BYTES: u64 = 2 * 1024 * 1024 * 1024;

fn user_agent() -> String {
    format!("BondSmith/{CURRENT_VERSION}")
}

// =============================================================================
// Semver
// =============================================================================

/// `major.minor.patch` plus an optional pre-release tag (`v` prefix and `+build` ignored).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Semver {
    pub major: u64,
    pub minor: u64,
    pub patch: u64,
    pub pre: Option<String>,
}

#[must_use]
pub fn parse_semver(raw: &str) -> Option<Semver> {
    let s = raw.trim();
    let s = s.strip_prefix(['v', 'V']).unwrap_or(s);
    let s = s.split('+').next()?;
    let (core, pre) = match s.split_once('-') {
        Some((c, p)) if !p.is_empty() => (c, Some(p.to_owned())),
        Some(_) => return None,
        None => (s, None),
    };
    let mut parts = core.split('.');
    let major = parts.next()?.parse().ok()?;
    let minor = parts.next().map_or(Some(0), |p| p.parse().ok())?;
    let patch = parts.next().map_or(Some(0), |p| p.parse().ok())?;
    if parts.next().is_some() {
        return None;
    }
    Some(Semver {
        major,
        minor,
        patch,
        pre,
    })
}

/// `true` when `latest` is strictly newer than `current` (a release outranks its pre-releases).
#[must_use]
pub fn is_newer(latest: &str, current: &str) -> bool {
    let (Some(l), Some(c)) = (parse_semver(latest), parse_semver(current)) else {
        return false;
    };
    let core = (l.major, l.minor, l.patch).cmp(&(c.major, c.minor, c.patch));
    match core {
        std::cmp::Ordering::Greater => true,
        std::cmp::Ordering::Less => false,
        std::cmp::Ordering::Equal => match (&l.pre, &c.pre) {
            (None, Some(_)) => true,
            (Some(lp), Some(cp)) => lp > cp,
            _ => false,
        },
    }
}

// =============================================================================
// Release metadata
// =============================================================================

/// Exact installer asset for this build's OS + CPU architecture.
#[must_use]
pub fn platform_asset_name() -> Option<&'static str> {
    if cfg!(target_os = "macos") && cfg!(target_arch = "aarch64") {
        Some("BondSmith-macOS-arm64.dmg")
    } else if cfg!(target_os = "macos") && cfg!(target_arch = "x86_64") {
        Some("BondSmith-macOS-x64.dmg")
    } else if cfg!(target_os = "windows") && cfg!(target_arch = "x86_64") {
        Some("BondSmith-Windows-x64-Setup.exe")
    } else if cfg!(target_os = "linux") && cfg!(target_arch = "x86_64") {
        Some("BondSmith-Linux-x64.AppImage")
    } else {
        None
    }
}

#[derive(Debug, Deserialize)]
struct GhAsset {
    name: String,
    browser_download_url: String,
}

#[derive(Debug, Deserialize)]
struct GhRelease {
    tag_name: String,
    #[serde(default)]
    html_url: Option<String>,
    #[serde(default)]
    body: Option<String>,
    #[serde(default)]
    assets: Vec<GhAsset>,
}

#[derive(Debug, Clone, Serialize, PartialEq, Eq)]
pub struct UpdateInfo {
    pub current_version: String,
    pub latest_version: String,
    pub update_available: bool,
    pub release_url: String,
    pub download_url: Option<String>,
    pub sha256sums_url: Option<String>,
    pub asset_name: Option<String>,
    pub release_notes: String,
    /// `"update_available"` | `"up_to_date"` | `"offline_or_private"`
    pub status: String,
}

#[must_use]
pub fn offline_info(current: &str) -> UpdateInfo {
    UpdateInfo {
        current_version: current.to_owned(),
        latest_version: current.to_owned(),
        update_available: false,
        release_url: RELEASES_PAGE_URL.to_owned(),
        download_url: None,
        sha256sums_url: None,
        asset_name: None,
        release_notes: String::new(),
        status: "offline_or_private".to_owned(),
    }
}

/// Parses the GitHub `releases/latest` JSON into [`UpdateInfo`] for `asset` (pure: no I/O).
#[must_use]
pub fn parse_release_json(raw: &str, current: &str, asset: Option<&str>) -> UpdateInfo {
    let Ok(rel) = serde_json::from_str::<GhRelease>(raw) else {
        return offline_info(current);
    };
    let Some(latest) = parse_semver(&rel.tag_name) else {
        return offline_info(current);
    };
    let latest_version = match latest.pre {
        Some(ref p) => format!("{}.{}.{}-{p}", latest.major, latest.minor, latest.patch),
        None => format!("{}.{}.{}", latest.major, latest.minor, latest.patch),
    };
    let update_available = is_newer(&latest_version, current);
    let find = |name: &str| {
        rel.assets
            .iter()
            .find(|a| a.name == name)
            .map(|a| a.browser_download_url.clone())
            .filter(|u| validate_download_url(u).is_ok())
    };
    let download_url = asset.and_then(find);
    let release_url = rel
        .html_url
        .filter(|u| u.starts_with("https://github.com/jameshyojaelee/BondSmith/"))
        .unwrap_or_else(|| RELEASES_PAGE_URL.to_owned());
    UpdateInfo {
        current_version: current.to_owned(),
        latest_version,
        update_available,
        release_url,
        asset_name: download_url.as_ref().and(asset.map(str::to_owned)),
        download_url,
        sha256sums_url: find(SHA256SUMS_NAME),
        release_notes: rel.body.unwrap_or_default(),
        status: if update_available {
            "update_available"
        } else {
            "up_to_date"
        }
        .to_owned(),
    }
}

// =============================================================================
// URL + asset-name validation
// =============================================================================

fn allowed_redirect_host(host: &str) -> bool {
    matches!(
        host,
        "github.com" | "objects.githubusercontent.com" | "release-assets.githubusercontent.com"
    )
}

/// Accepts only `https://github.com/jameshyojaelee/BondSmith/…` as a starting download URL
/// (no userinfo, port, or dot-segments). CDN hosts (`objects.githubusercontent.com`,
/// `release-assets.githubusercontent.com`) are only allowed as redirect targets.
pub fn validate_download_url(raw: &str) -> Result<Url, String> {
    let lowered = raw.to_ascii_lowercase();
    if lowered.contains("..") || lowered.contains("%2e") || lowered.contains('\\') {
        return Err("download URL contains path traversal".into());
    }
    let url = Url::parse(raw).map_err(|_| "download URL is not a valid URL".to_owned())?;
    if url.scheme() != "https" {
        return Err("download URL must use https".into());
    }
    if !url.username().is_empty() || url.password().is_some() || url.port().is_some() {
        return Err("download URL must not carry credentials or a port".into());
    }
    match url.host_str() {
        Some("github.com") if url.path().starts_with(REPO_PATH_PREFIX) => Ok(url),
        _ => Err("download URL is not a BondSmith GitHub release asset".into()),
    }
}

/// Plain file name only: no separators, no `..`, no control characters.
pub fn validate_asset_name(name: &str) -> Result<(), String> {
    let bad = name.is_empty()
        || name.len() > 255
        || name.contains('/')
        || name.contains('\\')
        || name.contains("..")
        || name.starts_with('.')
        || name.chars().any(|c| c.is_control() || c == ':');
    if bad {
        Err(format!("refusing unsafe asset name `{name}`"))
    } else {
        Ok(())
    }
}

// =============================================================================
// SHA-256
// =============================================================================

/// Finds `asset`'s digest in `sha256sum` output (`<hex>  name` or `<hex> *name`).
#[must_use]
pub fn expected_sha256(sums: &str, asset: &str) -> Option<String> {
    sums.lines().find_map(|line| {
        let mut parts = line.split_whitespace();
        let hex = parts.next()?;
        let name = parts.next()?.trim_start_matches('*');
        let name = name.rsplit('/').next().unwrap_or(name);
        (name == asset && hex.len() == 64 && hex.chars().all(|c| c.is_ascii_hexdigit()))
            .then(|| hex.to_ascii_lowercase())
    })
}

pub fn sha256_file(path: &Path) -> std::io::Result<String> {
    let mut f = fs::File::open(path)?;
    let mut hasher = Sha256::new();
    let mut buf = vec![0u8; 64 * 1024];
    loop {
        let n = f.read(&mut buf)?;
        if n == 0 {
            break;
        }
        hasher.update(&buf[..n]);
    }
    Ok(hex(&hasher.finalize()))
}

fn hex(bytes: &[u8]) -> String {
    bytes.iter().map(|b| format!("{b:02x}")).collect()
}

/// Verifies `part` against `expected`; on match renames it to `dest`, otherwise deletes it.
pub fn verify_and_finalize(part: &Path, dest: &Path, expected: &str) -> Result<String, String> {
    let actual = match sha256_file(part) {
        Ok(h) => h,
        Err(e) => {
            let _ = fs::remove_file(part);
            return Err(format!("cannot hash download: {e}"));
        }
    };
    if !actual.eq_ignore_ascii_case(expected.trim()) {
        let _ = fs::remove_file(part);
        return Err(format!(
            "SHA-256 mismatch: expected {expected}, got {actual}; the download was deleted"
        ));
    }
    if dest.exists() {
        fs::remove_file(dest).map_err(|e| format!("cannot replace {}: {e}", dest.display()))?;
    }
    fs::rename(part, dest).map_err(|e| format!("cannot finalize download: {e}"))?;
    Ok(actual)
}

// =============================================================================
// Network
// =============================================================================

fn http_client(timeout: Option<Duration>) -> Result<reqwest::blocking::Client, String> {
    let policy = reqwest::redirect::Policy::custom(|attempt| {
        let ok = attempt.previous().len() < 6
            && attempt.url().scheme() == "https"
            && attempt.url().host_str().is_some_and(allowed_redirect_host);
        if ok {
            attempt.follow()
        } else {
            attempt.error("redirect left the GitHub release hosts")
        }
    });
    let mut b = reqwest::blocking::Client::builder()
        .user_agent(user_agent())
        .redirect(policy)
        .connect_timeout(Duration::from_secs(4));
    if let Some(t) = timeout {
        b = b.timeout(t);
    }
    b.build()
        .map_err(|e| format!("HTTP client init failed: {e}"))
}

/// Blocking: queries GitHub `releases/latest` (4 s timeout). Never returns an error.
#[must_use]
pub fn check_update_blocking() -> UpdateInfo {
    let Ok(client) = http_client(Some(CHECK_TIMEOUT)) else {
        return offline_info(CURRENT_VERSION);
    };
    let resp = client
        .get(RELEASES_API_URL)
        .header("Accept", "application/vnd.github+json")
        .send();
    match resp {
        Ok(r) if r.status().is_success() => match r.text() {
            Ok(body) => parse_release_json(&body, CURRENT_VERSION, platform_asset_name()),
            Err(_) => offline_info(CURRENT_VERSION),
        },
        _ => offline_info(CURRENT_VERSION),
    }
}

fn downloads_dir() -> PathBuf {
    std::env::var_os("HOME")
        .or_else(|| std::env::var_os("USERPROFILE"))
        .map(|h| PathBuf::from(h).join("Downloads"))
        .filter(|d| d.is_dir())
        .unwrap_or_else(std::env::temp_dir)
}

fn fetch_text(client: &reqwest::blocking::Client, url: &Url) -> Result<String, String> {
    let resp = client
        .get(url.clone())
        .send()
        .map_err(|e| format!("download failed: {e}"))?;
    if !resp.status().is_success() {
        return Err(format!("download failed: HTTP {}", resp.status()));
    }
    let mut buf = String::new();
    resp.take(MAX_SUMS_BYTES)
        .read_to_string(&mut buf)
        .map_err(|e| format!("cannot read {SHA256SUMS_NAME}: {e}"))?;
    Ok(buf)
}

fn fetch_to_file(client: &reqwest::blocking::Client, url: &Url, path: &Path) -> Result<(), String> {
    let resp = client
        .get(url.clone())
        .send()
        .map_err(|e| format!("download failed: {e}"))?;
    if !resp.status().is_success() {
        return Err(format!("download failed: HTTP {}", resp.status()));
    }
    let mut file = fs::File::create(path).map_err(|e| format!("cannot create download: {e}"))?;
    let copied = std::io::copy(&mut resp.take(MAX_INSTALLER_BYTES + 1), &mut file);
    let ok = matches!(copied, Ok(n) if n <= MAX_INSTALLER_BYTES) && file.flush().is_ok();
    drop(file);
    if !ok {
        let _ = fs::remove_file(path);
        return Err("download interrupted or too large".into());
    }
    Ok(())
}

fn open_with_os(path: impl AsRef<std::ffi::OsStr>) -> Result<(), String> {
    let path = path.as_ref();
    let mut cmd = if cfg!(target_os = "macos") {
        let mut c = std::process::Command::new("open");
        c.arg(path);
        c
    } else if cfg!(windows) {
        // Use `explorer.exe` directly without `cmd /C start` to avoid shell metacharacter parsing.
        let mut c = std::process::Command::new("explorer.exe");
        c.arg(path);
        c
    } else {
        let mut c = std::process::Command::new("xdg-open");
        c.arg(path);
        c
    };
    cmd.spawn()
        .map(|_| ())
        .map_err(|e| format!("cannot launch the OS opener: {e}"))
}

#[derive(Debug, Clone, Deserialize)]
pub struct DownloadUpdateRequest {
    pub download_url: String,
    pub asset_name: String,
    pub sha256sums_url: String,
}

#[derive(Debug, Clone, Serialize)]
pub struct DownloadUpdateResult {
    pub path: String,
    pub sha256: String,
    pub verified: bool,
    pub opened: bool,
}

/// Validates every input before any network or disk access (requiring exact platform asset match).
pub fn validate_download_request(req: &DownloadUpdateRequest) -> Result<(Url, Url), String> {
    validate_asset_name(&req.asset_name)?;
    let expected_asset = platform_asset_name()
        .ok_or_else(|| "automatic update download is not supported on this platform".to_owned())?;
    if req.asset_name != expected_asset {
        return Err(format!(
            "refusing unexpected asset `{}` (expected `{expected_asset}`)",
            req.asset_name
        ));
    }
    let installer = validate_download_url(&req.download_url)?;
    let sums = validate_download_url(&req.sha256sums_url)?;
    Ok((installer, sums))
}

fn download_and_open_blocking(req: &DownloadUpdateRequest) -> Result<DownloadUpdateResult, String> {
    let (_req_installer, _req_sums) = validate_download_request(req)?;
    // Re-resolve authoritative release metadata & asset URLs from GitHub API inside Rust rather
    // than trusting webview-supplied URLs alone.
    let latest = check_update_blocking();
    let expected_asset = platform_asset_name()
        .ok_or_else(|| "automatic update download is not supported on this platform".to_owned())?;
    let resolved_asset = latest
        .asset_name
        .as_deref()
        .ok_or_else(|| "latest GitHub release does not provide an installer for this platform".to_owned())?;
    if resolved_asset != expected_asset || resolved_asset != req.asset_name {
        return Err(format!(
            "release asset mismatch: resolved `{resolved_asset}` vs requested `{}`",
            req.asset_name
        ));
    }
    let installer_raw = latest
        .download_url
        .as_deref()
        .ok_or_else(|| "latest release has no valid installer download URL".to_owned())?;
    let sums_raw = latest
        .sha256sums_url
        .as_deref()
        .ok_or_else(|| format!("latest release is missing {SHA256SUMS_NAME}"))?;
    let installer_url = validate_download_url(installer_raw)?;
    let sums_url = validate_download_url(sums_raw)?;
    let client = http_client(Some(Duration::from_secs(30 * 60)))?;

    let sums = fetch_text(&client, &sums_url)?;
    let expected = expected_sha256(&sums, resolved_asset)
        .ok_or_else(|| format!("{SHA256SUMS_NAME} has no entry for {resolved_asset}"))?;

    let dir = downloads_dir();
    let dest = dir.join(resolved_asset);
    let part = dir.join(format!("{resolved_asset}.part"));
    fetch_to_file(&client, &installer_url, &part)?;
    let sha256 = verify_and_finalize(&part, &dest, &expected)?;
    let opened = open_with_os(&dest).is_ok();
    Ok(DownloadUpdateResult {
        path: dest.to_string_lossy().into_owned(),
        sha256,
        verified: true,
        opened,
    })
}

/// Opens the fixed BondSmith releases page in the default browser (takes no URL argument:
/// the webview has no opener plugin, so `target="_blank"` links do nothing).
#[tauri::command]
pub async fn app_open_releases_page() -> Result<(), String> {
    tauri::async_runtime::spawn_blocking(|| open_with_os(RELEASES_PAGE_URL))
        .await
        .map_err(|e| format!("open task failed: {e}"))?
}

/// Opens the fixed BondSmith User Guide Book in the default browser (takes no URL argument).
#[tauri::command]
pub async fn app_open_guide_book() -> Result<String, String> {
    tauri::async_runtime::spawn_blocking(|| {
        open_with_os(GUIDE_BOOK_URL)?;
        Ok(GUIDE_BOOK_URL.to_owned())
    })
    .await
    .map_err(|e| format!("open guide book task failed: {e}"))?
}

#[tauri::command]
pub async fn app_check_update() -> Result<UpdateInfo, String> {
    Ok(tauri::async_runtime::spawn_blocking(check_update_blocking)
        .await
        .unwrap_or_else(|_| offline_info(CURRENT_VERSION)))
}

#[tauri::command]
pub async fn app_download_and_open_update(
    req: DownloadUpdateRequest,
) -> Result<DownloadUpdateResult, String> {
    tauri::async_runtime::spawn_blocking(move || download_and_open_blocking(&req))
        .await
        .map_err(|e| format!("update task failed: {e}"))?
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parse_semver_and_compare() {
        assert_eq!(
            parse_semver("v0.2.1"),
            Some(Semver {
                major: 0,
                minor: 2,
                patch: 1,
                pre: None
            })
        );
        assert_eq!(
            parse_semver("1.2.3-beta.1+build5").and_then(|s| s.pre),
            Some("beta.1".into())
        );
        assert_eq!(parse_semver("garbage"), None);
        assert_eq!(parse_semver("1.2.3.4"), None);
        assert!(is_newer("v0.2.1", "0.2.0"));
        assert!(is_newer("0.10.0", "0.9.9"), "numeric, not lexicographic");
        assert!(is_newer("1.0.0", "0.99.99"));
        assert!(
            is_newer("0.2.0", "0.2.0-rc.1"),
            "release beats its pre-release"
        );
        assert!(!is_newer("0.2.0-rc.1", "0.2.0"));
        assert!(!is_newer("0.2.0", "0.2.0"));
        assert!(!is_newer("v0.1.9", "0.2.0"));
        assert!(!is_newer("not-a-version", "0.2.0"));
    }

    #[test]
    fn release_json_selects_platform_asset_and_sums() {
        let json = r#"{
            "tag_name": "v0.2.1",
            "html_url": "https://github.com/jameshyojaelee/BondSmith/releases/tag/v0.2.1",
            "body": "Fixes",
            "assets": [
              {"name": "BondSmith-macOS-arm64.dmg", "browser_download_url": "https://github.com/jameshyojaelee/BondSmith/releases/download/v0.2.1/BondSmith-macOS-arm64.dmg"},
              {"name": "BondSmith-Linux-x64.AppImage", "browser_download_url": "https://github.com/jameshyojaelee/BondSmith/releases/download/v0.2.1/BondSmith-Linux-x64.AppImage"},
              {"name": "SHA256SUMS.txt", "browser_download_url": "https://github.com/jameshyojaelee/BondSmith/releases/download/v0.2.1/SHA256SUMS.txt"}
            ]
        }"#;
        let info = parse_release_json(json, "0.2.0", Some("BondSmith-macOS-arm64.dmg"));
        assert!(info.update_available);
        assert_eq!(info.status, "update_available");
        assert_eq!(info.latest_version, "0.2.1");
        assert_eq!(
            info.asset_name.as_deref(),
            Some("BondSmith-macOS-arm64.dmg")
        );
        assert!(
            info.download_url
                .as_deref()
                .is_some_and(|u| u.ends_with("arm64.dmg"))
        );
        assert!(
            info.sha256sums_url
                .as_deref()
                .is_some_and(|u| u.ends_with("SHA256SUMS.txt"))
        );

        let same = parse_release_json(json, "0.2.1", Some("BondSmith-macOS-arm64.dmg"));
        assert!(!same.update_available);
        assert_eq!(same.status, "up_to_date");

        let missing = parse_release_json(json, "0.2.0", Some("BondSmith-Windows-x64-Setup.exe"));
        assert!(missing.download_url.is_none() && missing.asset_name.is_none());

        let offline = parse_release_json("{\"message\":\"Not Found\"}", "0.2.0", None);
        assert_eq!(offline, offline_info("0.2.0"));
        assert_eq!(offline.release_url, RELEASES_PAGE_URL);
    }

    #[test]
    fn hostile_urls_and_asset_names_are_rejected() {
        let good = "https://github.com/jameshyojaelee/BondSmith/releases/download/v0.2.1/BondSmith-macOS-arm64.dmg";
        assert!(validate_download_url(good).is_ok());
        // CDN host is only allowed as a redirect target, never as a starting URL.
        assert!(
            validate_download_url(
                "https://objects.githubusercontent.com/github-production-release-asset/1/abc"
            )
            .is_err()
        );
        assert!(allowed_redirect_host("objects.githubusercontent.com"));
        assert!(allowed_redirect_host("release-assets.githubusercontent.com"));
        for bad in [
            "http://github.com/jameshyojaelee/BondSmith/releases/download/v1/x.dmg",
            "https://github.com/evil/BondSmith/releases/download/v1/x.dmg",
            "https://github.com/jameshyojaelee/BondSmith/../../evil/x.dmg",
            "https://github.com/jameshyojaelee/BondSmith/%2e%2e/%2e%2e/evil/x.dmg",
            "https://github.com.evil.com/jameshyojaelee/BondSmith/x.dmg",
            "https://evil.com/https://github.com/jameshyojaelee/BondSmith/x.dmg",
            "https://user:pw@github.com/jameshyojaelee/BondSmith/x.dmg",
            "https://github.com:8443/jameshyojaelee/BondSmith/x.dmg",
            "https://objects.githubusercontent.com.evil.io/x",
            "file:///etc/passwd",
            "not a url",
        ] {
            assert!(
                validate_download_url(bad).is_err(),
                "accepted hostile URL {bad}"
            );
        }
        assert!(validate_asset_name("BondSmith-macOS-arm64.dmg").is_ok());
        for bad in [
            "../evil.dmg",
            "a/b.dmg",
            "a\\b.exe",
            "..",
            "",
            ".hidden",
            "C:evil.exe",
        ] {
            assert!(
                validate_asset_name(bad).is_err(),
                "accepted unsafe asset name {bad:?}"
            );
        }
        let req = DownloadUpdateRequest {
            download_url: good.into(),
            asset_name: "../../.zshrc".into(),
            sha256sums_url: good.into(),
        };
        assert!(validate_download_request(&req).is_err());
    }

    #[test]
    fn sha256sums_parsing_handles_both_formats() {
        let a = "a".repeat(64);
        let b = "B".repeat(64);
        let sums = format!(
            "{a}  BondSmith-macOS-arm64.dmg\n{b} *BondSmith-Windows-x64-Setup.exe\nzz  short.txt\n"
        );
        assert_eq!(expected_sha256(&sums, "BondSmith-macOS-arm64.dmg"), Some(a));
        assert_eq!(
            expected_sha256(&sums, "BondSmith-Windows-x64-Setup.exe"),
            Some("b".repeat(64))
        );
        assert_eq!(expected_sha256(&sums, "short.txt"), None);
        assert_eq!(expected_sha256(&sums, "missing.dmg"), None);
    }

    #[test]
    fn sha256_verification_accepts_match_and_deletes_mismatch() {
        let dir =
            std::env::temp_dir().join(format!("bondsmith-updater-test-{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).expect("dir");
        // SHA-256("abc"), FIPS 180-2 test vector.
        let abc = "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad";

        let part = dir.join("BondSmith-test.dmg.part");
        let dest = dir.join("BondSmith-test.dmg");
        fs::write(&part, b"abc").expect("write");
        let got =
            verify_and_finalize(&part, &dest, &abc.to_ascii_uppercase()).expect("match passes");
        assert_eq!(got, abc);
        assert!(dest.exists() && !part.exists());

        let part2 = dir.join("BondSmith-bad.dmg.part");
        let dest2 = dir.join("BondSmith-bad.dmg");
        fs::write(&part2, b"tampered").expect("write");
        let err = verify_and_finalize(&part2, &dest2, abc).expect_err("mismatch rejects");
        assert!(err.contains("mismatch"), "{err}");
        assert!(!part2.exists(), "mismatched download deleted");
        assert!(!dest2.exists(), "mismatched download never finalized");
        let _ = fs::remove_dir_all(dir);
    }
}
