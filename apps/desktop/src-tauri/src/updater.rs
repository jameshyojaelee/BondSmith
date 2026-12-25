//! In-app GitHub Releases update checker with strict SHA-256 verification.
//!
//! - `app_check_update` never fails loudly: offline, timeout, 404 (private repo / no release yet)
//!   and rate limits all return `status: "offline_or_private"` with `update_available: false`.
//! - `app_download_and_open_update` only accepts this repository's GitHub URLs, refuses path
//!   traversal in asset names, verifies the installer against `SHA256SUMS.txt`, deletes it on any
//!   mismatch, and only then hands it to the OS launcher.

use std::fs::{self, DirBuilder, OpenOptions};
use std::io::{Read, Seek, SeekFrom, Write};
use std::path::{Path, PathBuf};
use std::time::Duration;

use reqwest::Url;
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};
use uuid::Uuid;

pub const CURRENT_VERSION: &str = env!("CARGO_PKG_VERSION");
pub const OSI_UPDATES_API_URL: &str = "https://openscienceinfra.com/api/updates/bondsmith";
pub const RELEASES_API_URL: &str =
    "https://api.github.com/repos/jameshyojaelee/BondSmith/releases/latest";
pub const RELEASES_PAGE_URL: &str = "https://github.com/jameshyojaelee/BondSmith/releases";
pub const GUIDE_BOOK_URL: &str = "https://jameshyojaelee.github.io/BondSmith/guide/";
const REPO_PATH_PREFIX: &str = "/jameshyojaelee/BondSmith/";
const SHA256SUMS_NAME: &str = "SHA256SUMS.txt";
const CHECK_TIMEOUT: Duration = Duration::from_secs(4);
const MAX_API_BYTES: u64 = 1024 * 1024;
const MAX_SUMS_BYTES: u64 = 1024 * 1024;
const MAX_INSTALLER_BYTES: u64 = 2 * 1024 * 1024 * 1024;

/// Normalized OS token for the Open Science Infra edge updates proxy (`macos`, `windows`, `linux`).
#[must_use]
pub const fn current_os() -> &'static str {
    if cfg!(target_os = "macos") {
        "macos"
    } else if cfg!(target_os = "windows") {
        "windows"
    } else {
        "linux"
    }
}

/// Normalized CPU architecture token for the Open Science Infra edge updates proxy
/// (`arm64`, `x64`, or `unknown`).
#[must_use]
pub const fn current_arch() -> &'static str {
    if cfg!(target_arch = "aarch64") {
        "arm64"
    } else if cfg!(target_arch = "x86_64") {
        "x64"
    } else {
        "unknown"
    }
}

/// Builds the zero-PII Open Science Infra edge update-check URL:
/// `https://openscienceinfra.com/api/updates/bondsmith?v=<version>&os=<os>&arch=<arch>`.
#[must_use]
pub fn build_osi_update_check_url(current_version: &str, os: &str, arch: &str) -> String {
    let params = [
        ("v", current_version.trim()),
        ("os", os.trim()),
        ("arch", arch.trim()),
    ];
    Url::parse_with_params(OSI_UPDATES_API_URL, &params)
        .map(|u| u.to_string())
        .unwrap_or_else(|_| {
            format!(
                "{OSI_UPDATES_API_URL}?v={}&os={}&arch={}",
                current_version.trim(),
                os.trim(),
                arch.trim()
            )
        })
}

#[must_use]
const fn resolve_offline_lock(strict_offline: bool, zero_egress: bool) -> bool {
    strict_offline || zero_egress
}

/// Returns `true` when `PrivacyTier::StrictOffline` (`OSI_PRIVACY_TIER=strict_offline` /
/// `OSI_STRICT_OFFLINE=1`) or enterprise zero-egress lock (`BONDSMITH_ZERO_EGRESS=1`) is active,
/// forbidding all outbound update checks and downloads.
#[must_use]
pub fn is_offline_locked() -> bool {
    resolve_offline_lock(
        bondsmith_ai::is_strict_offline(None),
        bondsmith_engine::capabilities::is_zero_egress_enforced(),
    )
}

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

fn linux_x64_asset_name(is_appimage: bool) -> &'static str {
    if is_appimage {
        "BondSmith-Linux-x64.AppImage"
    } else {
        "BondSmith-Linux-x64.deb"
    }
}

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
        Some(linux_x64_asset_name(std::env::var_os("APPIMAGE").is_some()))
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
    draft: bool,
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
    if rel.draft {
        return offline_info(current);
    }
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

fn is_allowed_redirect_url(url: &Url) -> bool {
    url.scheme() == "https"
        && url.username().is_empty()
        && url.password().is_none()
        && url.port().is_none()
        && url.host_str().is_some_and(allowed_redirect_host)
}

fn allowed_api_redirect_host(host: &str) -> bool {
    matches!(host, "openscienceinfra.com" | "api.github.com")
}

fn is_allowed_api_redirect_url(url: &Url) -> bool {
    url.scheme() == "https"
        && url.username().is_empty()
        && url.password().is_none()
        && url.port().is_none()
        && url.host_str().is_some_and(allowed_api_redirect_host)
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

pub fn sha256_reader<R: Read>(reader: &mut R) -> std::io::Result<String> {
    let mut hasher = Sha256::new();
    let mut buf = vec![0u8; 64 * 1024];
    loop {
        let n = reader.read(&mut buf)?;
        if n == 0 {
            break;
        }
        hasher.update(&buf[..n]);
    }
    Ok(hex(&hasher.finalize()))
}

pub fn sha256_file(path: &Path) -> std::io::Result<String> {
    let mut f = fs::File::open(path)?;
    sha256_reader(&mut f)
}

fn hex(bytes: &[u8]) -> String {
    bytes.iter().map(|b| format!("{b:02x}")).collect()
}

fn refuse_symlink(path: &Path, label: &str) -> Result<(), String> {
    match fs::symlink_metadata(path) {
        Ok(meta) if meta.file_type().is_symlink() => {
            Err(format!("refusing symlinked {label}: {}", path.display()))
        }
        Ok(_) => Ok(()),
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => Ok(()),
        Err(e) => Err(format!("cannot inspect {label} {}: {e}", path.display())),
    }
}

/// Verifies `part` against `expected`; on match renames it to `dest`, otherwise deletes it.
pub fn verify_and_finalize(part: &Path, dest: &Path, expected: &str) -> Result<String, String> {
    if let Some(parent) = dest.parent() {
        refuse_symlink(parent, "download directory")?;
    }
    refuse_symlink(dest, "destination file")?;
    refuse_symlink(part, "staging file")?;

    let mut file = match fs::File::open(part) {
        Ok(f) => f,
        Err(e) => {
            let _ = fs::remove_file(part);
            return Err(format!("cannot hash download: {e}"));
        }
    };
    verify_open_handle_and_finalize(&mut file, part, dest, expected, false)
}

fn verify_open_handle_and_finalize(
    file: &mut fs::File,
    part: &Path,
    dest: &Path,
    expected: &str,
    make_executable: bool,
) -> Result<String, String> {
    if let Some(parent) = dest.parent() {
        refuse_symlink(parent, "download directory")?;
    }
    refuse_symlink(dest, "destination file")?;

    let actual = match file
        .seek(SeekFrom::Start(0))
        .and_then(|_| sha256_reader(file))
    {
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
    #[cfg(unix)]
    if make_executable {
        use std::os::unix::fs::PermissionsExt as _;
        if let Err(e) = file.set_permissions(fs::Permissions::from_mode(0o755)) {
            let _ = fs::remove_file(part);
            return Err(format!("cannot set executable permissions on AppImage: {e}"));
        }
    }
    #[cfg(not(unix))]
    let _ = make_executable;

    // Re-check destination symlink immediately before atomic rename.
    refuse_symlink(dest, "destination file")?;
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
        let ok = attempt.previous().len() < 6 && is_allowed_redirect_url(attempt.url());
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

fn check_http_client(timeout: Duration) -> Result<reqwest::blocking::Client, String> {
    let policy = reqwest::redirect::Policy::custom(|attempt| {
        let ok = attempt.previous().len() < 3 && is_allowed_api_redirect_url(attempt.url());
        if ok {
            attempt.follow()
        } else {
            attempt.error("redirect left the trusted update metadata hosts")
        }
    });
    reqwest::blocking::Client::builder()
        .user_agent(user_agent())
        .redirect(policy)
        .connect_timeout(Duration::from_secs(4))
        .timeout(timeout)
        .build()
        .map_err(|e| format!("HTTP client init failed: {e}"))
}

fn fetch_release_info_from(
    client: &reqwest::blocking::Client,
    endpoint_url: &str,
    current: &str,
    asset: Option<&str>,
) -> Option<UpdateInfo> {
    let resp = client
        .get(endpoint_url)
        .header("Accept", "application/vnd.github+json")
        .header("X-GitHub-Api-Version", "2022-11-28")
        .send()
        .ok()?;
    if !resp.status().is_success() {
        return None;
    }
    let mut bytes = Vec::new();
    resp.take(MAX_API_BYTES + 1).read_to_end(&mut bytes).ok()?;
    if (bytes.len() as u64) > MAX_API_BYTES {
        return None;
    }
    let body = String::from_utf8(bytes).ok()?;
    let info = parse_release_json(&body, current, asset);
    (info.status != "offline_or_private").then_some(info)
}

/// Blocking: queries the zero-PII Open Science Infra edge proxy
/// (`openscienceinfra.com/api/updates/bondsmith?v=...&os=...&arch=...`) with automatic fallback to
/// GitHub `releases/latest` (4 s timeout, 1 MiB response cap). Never returns an error.
/// Short-circuits immediately with zero outbound network calls when `StrictOffline` or
/// `BONDSMITH_ZERO_EGRESS=1` is active.
#[must_use]
pub fn check_update_blocking() -> UpdateInfo {
    if is_offline_locked() {
        return offline_info(CURRENT_VERSION);
    }
    let Ok(client) = check_http_client(CHECK_TIMEOUT) else {
        return offline_info(CURRENT_VERSION);
    };
    let asset = platform_asset_name();
    let osi_url = build_osi_update_check_url(CURRENT_VERSION, current_os(), current_arch());
    if let Some(info) = fetch_release_info_from(&client, &osi_url, CURRENT_VERSION, asset) {
        return info;
    }
    if is_offline_locked() {
        return offline_info(CURRENT_VERSION);
    }
    fetch_release_info_from(&client, RELEASES_API_URL, CURRENT_VERSION, asset)
        .unwrap_or_else(|| offline_info(CURRENT_VERSION))
}

fn private_updates_dir() -> Result<PathBuf, String> {
    let base = if cfg!(target_os = "macos") {
        std::env::var_os("HOME").map(|h| {
            PathBuf::from(h)
                .join("Library")
                .join("Caches")
                .join("BondSmith")
                .join("updates")
        })
    } else if cfg!(windows) {
        std::env::var_os("LOCALAPPDATA")
            .map(|d| PathBuf::from(d).join("BondSmith").join("updates"))
            .or_else(|| {
                std::env::var_os("USERPROFILE").map(|h| {
                    PathBuf::from(h)
                        .join("AppData")
                        .join("Local")
                        .join("BondSmith")
                        .join("updates")
                })
            })
    } else {
        std::env::var_os("XDG_CACHE_HOME")
            .filter(|v| !v.is_empty())
            .map(|d| PathBuf::from(d).join("BondSmith").join("updates"))
            .or_else(|| {
                std::env::var_os("HOME")
                    .map(|h| PathBuf::from(h).join(".cache").join("BondSmith").join("updates"))
            })
    };

    let dir = match base {
        Some(p) => p,
        None => std::env::temp_dir().join(format!("bondsmith-updates-{}", Uuid::new_v4())),
    };

    // Always inspect via `symlink_metadata` (never `dir.exists()`, which returns `false`
    // for dangling symlinks on POSIX).
    match fs::symlink_metadata(&dir) {
        Ok(meta) => {
            if meta.file_type().is_symlink() || !meta.is_dir() {
                return Err(format!(
                    "refusing unsafe private updates directory `{}`",
                    dir.display()
                ));
            }
            refuse_symlink(&dir, "private updates directory")?;
        }
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => {
            let mut builder = DirBuilder::new();
            builder.recursive(true);
            #[cfg(unix)]
            {
                use std::os::unix::fs::DirBuilderExt as _;
                builder.mode(0o700);
            }
            builder.create(&dir).map_err(|e| {
                format!(
                    "cannot create private updates directory {}: {e}",
                    dir.display()
                )
            })?;
        }
        Err(e) => {
            return Err(format!(
                "cannot inspect private updates directory {}: {e}",
                dir.display()
            ));
        }
    }
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt as _;
        fs::set_permissions(&dir, fs::Permissions::from_mode(0o700))
            .map_err(|e| format!("cannot secure private updates directory {}: {e}", dir.display()))?;
    }
    Ok(dir)
}

fn downloads_dir() -> Result<PathBuf, String> {
    if let Some(dl) = std::env::var_os("HOME")
        .or_else(|| std::env::var_os("USERPROFILE"))
        .map(|h| PathBuf::from(h).join("Downloads"))
        && let Ok(meta) = fs::symlink_metadata(&dl)
        && meta.is_dir()
        && !meta.file_type().is_symlink()
    {
        return Ok(dl);
    }
    private_updates_dir()
}

fn fetch_text(client: &reqwest::blocking::Client, url: &Url) -> Result<String, String> {
    let resp = client
        .get(url.clone())
        .send()
        .map_err(|e| format!("download failed: {e}"))?;
    if !resp.status().is_success() {
        return Err(format!("download failed: HTTP {}", resp.status()));
    }
    let mut buf = Vec::new();
    resp.take(MAX_SUMS_BYTES + 1)
        .read_to_end(&mut buf)
        .map_err(|e| format!("cannot read {SHA256SUMS_NAME}: {e}"))?;
    if buf.len() as u64 > MAX_SUMS_BYTES {
        return Err(format!(
            "{SHA256SUMS_NAME} exceeds maximum size of {MAX_SUMS_BYTES} bytes"
        ));
    }
    String::from_utf8(buf).map_err(|e| format!("invalid UTF-8 in {SHA256SUMS_NAME}: {e}"))
}

fn create_private_staging_file(dir: &Path, resolved_asset: &str) -> Result<(PathBuf, fs::File), String> {
    refuse_symlink(dir, "download directory")?;
    for _ in 0..16 {
        let part = dir.join(format!("{resolved_asset}.{}.part", Uuid::new_v4()));
        let mut opts = OpenOptions::new();
        opts.read(true).write(true).create_new(true);
        #[cfg(unix)]
        {
            use std::os::unix::fs::OpenOptionsExt as _;
            opts.mode(0o600);
        }
        match opts.open(&part) {
            Ok(file) => return Ok((part, file)),
            Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => continue,
            Err(e) => return Err(format!("cannot create staging file {}: {e}", part.display())),
        }
    }
    Err("cannot allocate unique staging file name".into())
}

fn fetch_to_open_file(
    client: &reqwest::blocking::Client,
    url: &Url,
    file: &mut fs::File,
    path: &Path,
) -> Result<(), String> {
    let resp = client
        .get(url.clone())
        .send()
        .map_err(|e| format!("download failed: {e}"))?;
    if !resp.status().is_success() {
        let _ = fs::remove_file(path);
        return Err(format!("download failed: HTTP {}", resp.status()));
    }
    let copied = std::io::copy(&mut resp.take(MAX_INSTALLER_BYTES + 1), file);
    let ok = matches!(copied, Ok(n) if n <= MAX_INSTALLER_BYTES)
        && file.flush().is_ok()
        && file.sync_all().is_ok();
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

fn resolve_authoritative_download<'a>(
    req: &DownloadUpdateRequest,
    latest: &'a UpdateInfo,
    expected_asset: &str,
) -> Result<(&'a str, Url, Url), String> {
    if latest.status == "offline_or_private" {
        return Err(
            "GitHub Releases unreachable or rate-limited; try again or open the Releases page"
                .to_owned(),
        );
    }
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
    Ok((resolved_asset, installer_url, sums_url))
}

fn download_and_open_blocking(req: &DownloadUpdateRequest) -> Result<DownloadUpdateResult, String> {
    if is_offline_locked() {
        return Err(
            "STRICT_OFFLINE_BLOCKED: update downloads are disabled under PrivacyTier::StrictOffline or BONDSMITH_ZERO_EGRESS"
                .to_owned(),
        );
    }
    let (_req_installer, _req_sums) = validate_download_request(req)?;
    // Re-resolve authoritative release metadata & asset URLs from GitHub API inside Rust rather
    // than trusting webview-supplied URLs alone.
    let latest = check_update_blocking();
    let expected_asset = platform_asset_name()
        .ok_or_else(|| "automatic update download is not supported on this platform".to_owned())?;
    let (resolved_asset, installer_url, sums_url) =
        resolve_authoritative_download(req, &latest, expected_asset)?;
    let client = http_client(Some(Duration::from_secs(30 * 60)))?;

    let sums = fetch_text(&client, &sums_url)?;
    let expected = expected_sha256(&sums, resolved_asset)
        .ok_or_else(|| format!("{SHA256SUMS_NAME} has no entry for {resolved_asset}"))?;

    let dir = downloads_dir()?;
    refuse_symlink(&dir, "download directory")?;
    let dest = dir.join(resolved_asset);
    refuse_symlink(&dest, "destination file")?;
    let (part, mut file) = create_private_staging_file(&dir, resolved_asset)?;
    fetch_to_open_file(&client, &installer_url, &mut file, &part)?;
    let make_executable = resolved_asset.ends_with(".AppImage");
    let sha256 =
        verify_open_handle_and_finalize(&mut file, &part, &dest, &expected, make_executable)?;
    drop(file);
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

    #[test]
    fn fix5_updater_redirect_linux_asset_offline_message_and_symlink_guards() {
        // 1. Linux x64 asset selection: AppImage when APPIMAGE is set, .deb otherwise.
        assert_eq!(linux_x64_asset_name(true), "BondSmith-Linux-x64.AppImage");
        assert_eq!(linux_x64_asset_name(false), "BondSmith-Linux-x64.deb");

        // 2. Redirect URL validator rejects userinfo, explicit ports, non-https, and foreign hosts.
        assert!(is_allowed_redirect_url(
            &Url::parse("https://objects.githubusercontent.com/github-production-release-asset/1/abc").unwrap()
        ));
        assert!(is_allowed_redirect_url(
            &Url::parse("https://release-assets.githubusercontent.com/asset.dmg").unwrap()
        ));
        for bad in [
            "https://user:pass@github.com/jameshyojaelee/BondSmith/x.dmg",
            "https://user@objects.githubusercontent.com/x.dmg",
            "https://objects.githubusercontent.com:8443/x.dmg",
            "http://github.com/jameshyojaelee/BondSmith/x.dmg",
            "https://evil.example/x.dmg",
        ] {
            assert!(
                !is_allowed_redirect_url(&Url::parse(bad).unwrap()),
                "redirect must reject {bad}"
            );
        }

        // 3. offline_or_private status returns clear network/rate-limit error message.
        let req = DownloadUpdateRequest {
            download_url: "https://github.com/jameshyojaelee/BondSmith/releases/download/v0.4.1/BondSmith-macOS-arm64.dmg".into(),
            asset_name: "BondSmith-macOS-arm64.dmg".into(),
            sha256sums_url: "https://github.com/jameshyojaelee/BondSmith/releases/download/v0.4.1/SHA256SUMS.txt".into(),
        };
        let err = resolve_authoritative_download(
            &req,
            &offline_info("0.4.0"),
            "BondSmith-macOS-arm64.dmg",
        )
        .expect_err("offline_or_private must fail cleanly");
        assert_eq!(
            err,
            "GitHub Releases unreachable or rate-limited; try again or open the Releases page"
        );

        // 4. private_updates_dir never returns raw std::env::temp_dir() directly and sets 0700 on Unix.
        let priv_dir = private_updates_dir().expect("private_updates_dir");
        assert_ne!(priv_dir, std::env::temp_dir());
        #[cfg(unix)]
        {
            use std::os::unix::fs::PermissionsExt as _;
            let mode = fs::metadata(&priv_dir).unwrap().permissions().mode() & 0o777;
            assert_eq!(mode, 0o700, "private updates dir must have 0700 mode");
        }

        // 5. Open-handle verification sets 0755 for AppImage and refuses symlink destination.
        let dir = std::env::temp_dir().join(format!("bondsmith-updater-fix5-{}", Uuid::new_v4()));
        fs::create_dir_all(&dir).unwrap();
        let abc = "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad";

        let (part, mut f) =
            create_private_staging_file(&dir, "BondSmith-Linux-x64.AppImage").unwrap();
        f.write_all(b"abc").unwrap();
        f.sync_all().unwrap();
        let dest = dir.join("BondSmith-Linux-x64.AppImage");
        let got = verify_open_handle_and_finalize(&mut f, &part, &dest, abc, true)
            .expect("verify AppImage");
        drop(f);
        assert_eq!(got, abc);
        #[cfg(unix)]
        {
            use std::os::unix::fs::PermissionsExt as _;
            let mode = fs::metadata(&dest).unwrap().permissions().mode() & 0o777;
            assert_eq!(mode, 0o755, "verified AppImage must be chmod 0755");
        }

        #[cfg(unix)]
        {
            let target = dir.join("victim.txt");
            fs::write(&target, b"keep").unwrap();
            let sym_dest = dir.join("BondSmith-sym.dmg");
            std::os::unix::fs::symlink(&target, &sym_dest).unwrap();
            let (part2, mut f2) = create_private_staging_file(&dir, "BondSmith-sym.dmg").unwrap();
            f2.write_all(b"abc").unwrap();
            let err = verify_open_handle_and_finalize(&mut f2, &part2, &sym_dest, abc, false)
                .expect_err("must refuse symlink destination");
            drop(f2);
            let _ = fs::remove_file(&part2);
            assert!(err.contains("symlink"), "got: {err}");
            assert_eq!(fs::read(&target).unwrap(), b"keep");
        }

        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn osi_proxy_url_redirect_isolation_draft_rejection_and_offline_lock() {
        assert_eq!(
            build_osi_update_check_url("1.2.0", "macos", "arm64"),
            "https://openscienceinfra.com/api/updates/bondsmith?v=1.2.0&os=macos&arch=arm64"
        );
        assert!(matches!(current_os(), "macos" | "windows" | "linux"));
        assert!(matches!(current_arch(), "arm64" | "x64" | "unknown"));

        // Offline lock must trigger for EITHER StrictOffline OR BONDSMITH_ZERO_EGRESS.
        assert!(!resolve_offline_lock(false, false));
        assert!(resolve_offline_lock(true, false));
        assert!(resolve_offline_lock(false, true));
        assert!(resolve_offline_lock(true, true));

        // Metadata redirect allowlist permits only openscienceinfra.com and api.github.com over HTTPS.
        assert!(is_allowed_api_redirect_url(
            &Url::parse("https://openscienceinfra.com/api/updates/bondsmith?v=1.2.0").unwrap()
        ));
        assert!(is_allowed_api_redirect_url(
            &Url::parse("https://api.github.com/repos/jameshyojaelee/BondSmith/releases/latest").unwrap()
        ));
        for bad in [
            "http://openscienceinfra.com/api/updates/bondsmith",
            "https://openscienceinfra.com:8443/api/updates/bondsmith",
            "https://user@openscienceinfra.com/api/updates/bondsmith",
            "https://evil.example/api/updates/bondsmith",
        ] {
            assert!(
                !is_allowed_api_redirect_url(&Url::parse(bad).unwrap()),
                "metadata redirect must reject {bad}"
            );
        }
        // Binary download redirect allowlist must NEVER accept openscienceinfra.com.
        assert!(!allowed_redirect_host("openscienceinfra.com"));

        // Exact OSI edge proxy payload shape (with extra `openscienceinfra` object) parses cleanly,
        // while draft releases or non-GitHub asset URLs are rejected.
        let osi_payload = r#"{
            "tag_name": "v1.2.0",
            "name": "BondSmith v1.2.0",
            "html_url": "https://github.com/jameshyojaelee/BondSmith/releases/tag/v1.2.0",
            "published_at": "2026-12-25T21:00:00Z",
            "prerelease": false,
            "draft": false,
            "body": "v1.2.0 release",
            "assets": [
              {"name": "BondSmith-macOS-arm64.dmg", "browser_download_url": "https://github.com/jameshyojaelee/BondSmith/releases/download/v1.2.0/BondSmith-macOS-arm64.dmg"},
              {"name": "SHA256SUMS.txt", "browser_download_url": "https://github.com/jameshyojaelee/BondSmith/releases/download/v1.2.0/SHA256SUMS.txt"}
            ],
            "openscienceinfra": {
              "app": "bondsmith",
              "latestVersion": "1.2.0",
              "downloadBase": "https://openscienceinfra.com/dl/bondsmith"
            }
        }"#;
        let parsed = parse_release_json(osi_payload, "1.1.0", Some("BondSmith-macOS-arm64.dmg"));
        assert_eq!(parsed.status, "update_available");
        assert!(parsed.update_available);
        assert_eq!(parsed.latest_version, "1.2.0");
        assert_eq!(
            parsed.download_url.as_deref(),
            Some("https://github.com/jameshyojaelee/BondSmith/releases/download/v1.2.0/BondSmith-macOS-arm64.dmg")
        );

        let draft_payload = r#"{"tag_name":"v1.2.0","draft":true,"assets":[]}"#;
        assert_eq!(
            parse_release_json(draft_payload, "1.1.0", Some("BondSmith-macOS-arm64.dmg")),
            offline_info("1.1.0")
        );

        let tampered_asset = r#"{
            "tag_name": "v1.2.0",
            "assets": [
              {"name": "BondSmith-macOS-arm64.dmg", "browser_download_url": "https://openscienceinfra.com/dl/bondsmith/BondSmith-macOS-arm64.dmg"}
            ]
        }"#;
        let parsed_tampered =
            parse_release_json(tampered_asset, "1.1.0", Some("BondSmith-macOS-arm64.dmg"));
        assert!(
            parsed_tampered.download_url.is_none(),
            "non-GitHub asset URLs must be rejected even if returned by metadata proxy"
        );
    }
}
