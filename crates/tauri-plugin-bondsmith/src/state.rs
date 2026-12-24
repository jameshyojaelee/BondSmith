//! Managed plugin state and the iOS-safe locations BondSmith reads and writes.

use std::collections::{BTreeMap, HashSet};
use std::ffi::OsString;
use std::fs;
use std::path::{Component, Path, PathBuf, Prefix};
use std::sync::atomic::AtomicBool;
use std::sync::{Arc, Mutex};

use nmr_dsp::Pipeline1D;
use tauri::{AppHandle, Manager, Runtime};

use crate::backend::EngineCore;

/// Per-request cancellation flags of in-flight `ai_chat_stream` calls.
pub type CancelTokens = Arc<Mutex<BTreeMap<String, Arc<AtomicBool>>>>;

/// Standard refusal error for any webview path escaping the OSI Vault without a host picker grant.
pub const PATH_TRAVERSAL_ERR: &str =
    "PATH_TRAVERSAL: path is outside the OSI Vault and not host-granted";

/// Where the plugin keeps files. The core crates' defaults do not work on iOS: they use
/// `$HOME/.config`, and an app cannot create entries at the root of its container.
#[derive(Debug, Clone)]
pub struct StudioPaths {
    /// AI provider settings, including API keys. Never inside the user-visible vault.
    pub ai_settings: PathBuf,
    /// BondSmith's folder in the shared OSI Vault; relative study names resolve here.
    pub vault: PathBuf,
}

impl StudioPaths {
    /// Resolves the locations for `app`.
    ///
    /// - iOS: `<App>/Documents/OSI-Vault/Chemistry` (per `SPEC.md §1.2`).
    /// - Desktop: `$OSI_VAULT_ROOT/Chemistry` when `OSI_VAULT_ROOT` is set, otherwise
    ///   `~/OSI-Vault/Chemistry` (falling back to `app_data_dir/OSI-Vault/Chemistry`).
    pub fn resolve<R: Runtime>(app: &AppHandle<R>) -> tauri::Result<Self> {
        let resolver = app.path();
        let vault = if cfg!(target_os = "ios") {
            resolver.document_dir()?.join("OSI-Vault").join("Chemistry")
        } else if let Some(root) = std::env::var_os("OSI_VAULT_ROOT")
            .filter(|v| !v.to_string_lossy().trim().is_empty())
        {
            PathBuf::from(root).join("Chemistry")
        } else if let Some(home) = resolver
            .home_dir()
            .ok()
            .or_else(|| {
                std::env::var_os("HOME")
                    .filter(|v| !v.is_empty())
                    .map(PathBuf::from)
            })
            .or_else(|| {
                std::env::var_os("USERPROFILE")
                    .filter(|v| !v.is_empty())
                    .map(PathBuf::from)
            })
        {
            home.join("OSI-Vault").join("Chemistry")
        } else {
            resolver.app_data_dir()?.join("OSI-Vault").join("Chemistry")
        };

        Ok(Self {
            ai_settings: resolver
                .app_config_dir()?
                .join("bondsmith")
                .join("ai-settings.json"),
            vault,
        })
    }

    /// Root of the shared OSI Vault (`OSI-Vault/`, parent of `Chemistry/`).
    #[must_use]
    pub fn vault_root(&self) -> PathBuf {
        let resolved = resolve_system_symlink(&self.vault);
        if resolved.file_name().and_then(|n| n.to_str()) == Some("Chemistry")
            && let Some(parent) = resolved.parent()
            && !parent.as_os_str().is_empty()
        {
            return parent.to_path_buf();
        }
        resolved
    }

    /// Folder the AI tools may export figures to (visible in the Files app and the hub).
    #[must_use]
    pub fn ai_exports(&self) -> PathBuf {
        resolve_system_symlink(&self.vault.join("AI Exports"))
    }

    /// Resolves a path sent by the webview, strictly confined to the shared OSI Vault.
    ///
    /// Accepts:
    /// - `vault://<rel_path>` URIs (including `vault://Chemistry/...` and `vault://Handoff/...`)
    /// - plain relative filenames/paths inside `self.vault` (`OSI-Vault/Chemistry/`)
    /// - canonical absolute paths already contained inside `self.vault_root()`
    ///
    /// Refuses traversal (`..`, `.`), backslashes, NUL/control characters, hidden `.osi/` paths,
    /// symlinks escaping the vault, and arbitrary outside absolute paths.
    pub fn document(&self, raw: &str) -> Result<PathBuf, String> {
        self.resolve_document(raw, None)
    }

    /// Internal resolver shared by [`Self::document`] and [`BondSmithState::resolve_document_path`].
    pub(crate) fn resolve_document(
        &self,
        raw: &str,
        picker_grants: Option<&HashSet<PathBuf>>,
    ) -> Result<PathBuf, String> {
        if raw.contains('\0') || raw.chars().any(char::is_control) {
            return Err("PATH_TRAVERSAL: path contains disallowed control characters".to_owned());
        }
        let raw = raw.trim();
        if raw.is_empty() {
            return Err("path is empty".to_owned());
        }

        // 1. `vault://` URI -> resolve relative to `OSI-Vault/` root.
        if let Some(rel) = raw.strip_prefix("vault://") {
            validate_vault_relative_str(rel)?;
            let canonical_vault_root = canonicalize_best_effort(&self.vault_root())?;
            let candidate = self.vault_root().join(rel);
            let canonical = canonicalize_best_effort(&candidate)?;
            if !canonical.starts_with(&canonical_vault_root) {
                return Err(PATH_TRAVERSAL_ERR.to_owned());
            }
            reject_hidden_osi_under(&canonical, &canonical_vault_root)?;
            return Ok(canonical);
        }

        // Refuse any other URI scheme (e.g. `file:///etc/passwd`).
        if raw.contains("://") {
            return Err(format!("PATH_TRAVERSAL: unsupported URI scheme in `{raw}`"));
        }

        let path = Path::new(raw);
        reject_unsafe_path_prefixes_or_roots(path)?;

        // 2. Absolute path -> ONLY allowed if already inside `canonical_vault_root` (excluding
        //    `.osi/`) OR matching an explicit host-registered `picker_grants` canonical entry.
        if path.is_absolute() {
            if path
                .components()
                .any(|c| matches!(c, Component::ParentDir))
            {
                return Err(PATH_TRAVERSAL_ERR.to_owned());
            }
            let canonical_vault_root = canonicalize_best_effort(&self.vault_root())?;
            let canonical = canonicalize_best_effort(path)?;
            if canonical.starts_with(&canonical_vault_root) {
                reject_hidden_osi_under(&canonical, &canonical_vault_root)?;
                return Ok(canonical);
            }
            if let Some(grants) = picker_grants
                && grants.contains(&canonical)
            {
                return Ok(canonical);
            }
            return Err(PATH_TRAVERSAL_ERR.to_owned());
        }

        // 3. Plain relative path -> resolve inside `self.vault` (`OSI-Vault/Chemistry/`).
        validate_vault_relative_str(raw)?;
        let canonical_vault_root = canonicalize_best_effort(&self.vault_root())?;
        let canonical_chemistry = canonicalize_best_effort(&self.vault)?;
        let candidate = self.vault.join(path);
        let canonical = canonicalize_best_effort(&candidate)?;
        if !canonical.starts_with(&canonical_chemistry)
            || !canonical.starts_with(&canonical_vault_root)
        {
            return Err(PATH_TRAVERSAL_ERR.to_owned());
        }
        reject_hidden_osi_under(&canonical, &canonical_vault_root)?;
        Ok(canonical)
    }
}

/// Returns `true` when a path segment resolves to the hidden `.osi` metadata directory,
/// including Windows NTFS trailing dots/spaces (e.g. `.osi.`, `.osi `).
fn is_hidden_osi_segment(seg: &str) -> bool {
    seg.trim_end_matches(['.', ' ']).eq_ignore_ascii_case(".osi")
}

/// Rejects Windows UNC/DeviceNS prefixes and non-absolute paths carrying a drive prefix or
/// root directory (`C:foo`, `\foo`) before any filesystem metadata or canonicalize call.
fn reject_unsafe_path_prefixes_or_roots(path: &Path) -> Result<(), String> {
    let is_abs = path.is_absolute();
    for comp in path.components() {
        match comp {
            Component::Prefix(prefix)
                if matches!(
                    prefix.kind(),
                    Prefix::UNC(..) | Prefix::VerbatimUNC(..) | Prefix::DeviceNS(..)
                ) =>
            {
                return Err(PATH_TRAVERSAL_ERR.to_owned());
            }
            Component::Prefix(_) | Component::RootDir if !is_abs => {
                return Err(PATH_TRAVERSAL_ERR.to_owned());
            }
            _ => {}
        }
    }
    Ok(())
}

/// Validates a relative path segment string for `vault://` URIs and plain relative document paths:
/// rejects empty strings, leading/trailing/empty slashes, backslashes, `.` / `..`, and `.osi`.
fn validate_vault_relative_str(rel: &str) -> Result<(), String> {
    if rel.is_empty() || rel.starts_with('/') || rel.contains('\\') {
        return Err(format!("PATH_TRAVERSAL: invalid relative path `{rel}`"));
    }
    for seg in rel.split('/') {
        if seg.is_empty() || seg == "." || seg == ".." {
            return Err(format!("PATH_TRAVERSAL: invalid relative path `{rel}`"));
        }
        if is_hidden_osi_segment(seg) {
            return Err("PATH_TRAVERSAL: hidden .osi paths are not accessible".to_owned());
        }
    }
    let path = Path::new(rel);
    if path.components().next().is_none()
        || !path.components().all(|c| matches!(c, Component::Normal(_)))
    {
        return Err(format!("PATH_TRAVERSAL: invalid relative path `{rel}`"));
    }
    Ok(())
}

/// Rejects any canonical path inside `canonical_vault_root` that traverses a hidden `.osi` segment.
fn reject_hidden_osi_under(
    canonical_target: &Path,
    canonical_vault_root: &Path,
) -> Result<(), String> {
    let Ok(rel) = canonical_target.strip_prefix(canonical_vault_root) else {
        return Err(PATH_TRAVERSAL_ERR.to_owned());
    };
    for comp in rel.components() {
        if let Component::Normal(name) = comp
            && is_hidden_osi_segment(&name.to_string_lossy())
        {
            return Err("PATH_TRAVERSAL: hidden .osi paths are not accessible".to_owned());
        }
    }
    Ok(())
}

/// Canonicalizes `path` by resolving its deepest existing ancestor (inspected via
/// `symlink_metadata` so dangling/broken symlinks are caught and rejected) and re-attaching
/// remaining non-existent normal segments.
fn canonicalize_best_effort(path: &Path) -> Result<PathBuf, String> {
    let resolved = resolve_system_symlink(path);
    let mut tail: Vec<OsString> = Vec::new();
    let mut cur = resolved.as_path();

    loop {
        match fs::symlink_metadata(cur) {
            Ok(meta) => {
                let canon = fs::canonicalize(cur).map_err(|_| {
                    if meta.file_type().is_symlink() {
                        PATH_TRAVERSAL_ERR.to_owned()
                    } else {
                        format!("cannot canonicalize path `{}`", cur.display())
                    }
                })?;
                let mut out = canon;
                for seg in tail.into_iter().rev() {
                    out.push(seg);
                }
                return Ok(out);
            }
            Err(err) if err.kind() == std::io::ErrorKind::NotFound => {
                let Some(name) = cur.file_name() else {
                    let mut out = cur.to_path_buf();
                    for seg in tail.into_iter().rev() {
                        out.push(seg);
                    }
                    return Ok(out);
                };
                tail.push(name.to_os_string());
                match cur.parent() {
                    Some(parent) if !parent.as_os_str().is_empty() => cur = parent,
                    _ => {
                        let mut out = PathBuf::new();
                        for seg in tail.into_iter().rev() {
                            out.push(seg);
                        }
                        return Ok(out);
                    }
                }
            }
            Err(err) => {
                return Err(format!("cannot inspect path `{}`: {err}", cur.display()));
            }
        }
    }
}

/// Rewrites a leading `/var` or `/tmp` to its real location.
///
/// iOS hands out container paths below `/var`, a system symlink to `/private/var`. The shared
/// atomic writer refuses symlinked parents and only makes an exception for these two on macOS,
/// so without this every export would fail on a device.
#[must_use]
pub fn resolve_system_symlink(path: &Path) -> PathBuf {
    for link in ["/var", "/tmp"] {
        if let Ok(rest) = path.strip_prefix(link)
            && let Ok(real) = Path::new(link).canonicalize()
        {
            return real.join(rest);
        }
    }
    path.to_path_buf()
}

/// State shared by every `plugin:bondsmith|*` command.
#[derive(Debug)]
pub struct BondSmithState {
    pub engine: Mutex<EngineCore>,
    /// Object ids selected on the Draw canvas, used to ground AI chats.
    pub live_selection_ids: Mutex<Vec<String>>,
    pub ai_cancel_tokens: CancelTokens,
    pub paths: StudioPaths,
    /// Host-granted canonical paths outside the OSI Vault (registered only by trusted host Rust
    /// code via [`Self::grant_picker_path`], never exposed as an arbitrary webview IPC command).
    pub picker_grants: Mutex<HashSet<PathBuf>>,
}

impl BondSmithState {
    #[must_use]
    pub fn new(paths: StudioPaths) -> Self {
        Self {
            engine: Mutex::new(EngineCore::new()),
            live_selection_ids: Mutex::new(Vec::new()),
            ai_cancel_tokens: CancelTokens::default(),
            paths,
            picker_grants: Mutex::new(HashSet::new()),
        }
    }

    /// Host-only method registering a user-picked path outside the OSI Vault so subsequent
    /// webview commands may read or write that exact canonical location.
    pub fn grant_picker_path(&self, path: &Path) -> Result<PathBuf, String> {
        if path.as_os_str().is_empty() {
            return Err("picker grant path is empty".to_owned());
        }
        if let Some(s) = path.to_str()
            && s.chars().any(char::is_control)
        {
            return Err("picker grant path contains disallowed control characters".to_owned());
        }
        if !path.is_absolute() {
            return Err("picker grant path must be absolute".to_owned());
        }
        reject_unsafe_path_prefixes_or_roots(path)?;
        if path
            .components()
            .any(|c| matches!(c, Component::ParentDir))
        {
            return Err(PATH_TRAVERSAL_ERR.to_owned());
        }
        let canonical = canonicalize_best_effort(path)?;
        let mut grants = self
            .picker_grants
            .lock()
            .map_err(|_| "picker grants lock poisoned".to_owned())?;
        grants.insert(canonical.clone());
        Ok(canonical)
    }

    /// Resolves a webview-supplied document path against the OSI Vault and host picker grants.
    pub fn resolve_document_path(&self, raw: &str) -> Result<PathBuf, String> {
        let grants = self
            .picker_grants
            .lock()
            .map_err(|_| "picker grants lock poisoned".to_owned())?;
        self.paths.resolve_document(raw, Some(&grants))
    }

    /// Runs `f` with the engine locked.
    pub fn with_engine<T>(
        &self,
        f: impl FnOnce(&mut EngineCore) -> Result<T, String>,
    ) -> Result<T, String> {
        let mut engine = self
            .engine
            .lock()
            .map_err(|_| "engine lock poisoned".to_owned())?;
        f(&mut engine)
    }
}

/// Drops undo history and cached DSP stages of every compound. Structures, spectra, assignments
/// and the unsaved-changes flag are untouched.
pub fn release_memory(engine: &mut EngineCore) {
    engine.undo_stack = Vec::new();
    engine.redo_stack = Vec::new();
    for slot in &mut engine.slots {
        slot.undo = Vec::new();
        slot.redo = Vec::new();
    }
    engine.pipeline = Pipeline1D::new();
}
