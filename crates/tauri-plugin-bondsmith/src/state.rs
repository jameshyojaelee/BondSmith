//! Managed plugin state and the iOS-safe locations BondSmith reads and writes.

use std::collections::BTreeMap;
use std::path::{Component, Path, PathBuf};
use std::sync::atomic::AtomicBool;
use std::sync::{Arc, Mutex};

use nmr_dsp::Pipeline1D;
use tauri::{AppHandle, Manager, Runtime};

use crate::backend::EngineCore;

/// Per-request cancellation flags of in-flight `ai_chat_stream` calls.
pub type CancelTokens = Arc<Mutex<BTreeMap<String, Arc<AtomicBool>>>>;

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
    /// Resolves the locations for `app`. The vault path mirrors `tauri-plugin-osi-platform`.
    pub fn resolve<R: Runtime>(app: &AppHandle<R>) -> tauri::Result<Self> {
        let resolver = app.path();
        let documents = if cfg!(target_os = "ios") {
            resolver.document_dir()?
        } else {
            resolver.app_data_dir()?
        };
        Ok(Self {
            ai_settings: resolver
                .app_config_dir()?
                .join("bondsmith")
                .join("ai-settings.json"),
            vault: documents.join("OSI-Vault").join("Chemistry"),
        })
    }

    /// Folder the AI tools may export figures to (visible in the Files app and the hub).
    #[must_use]
    pub fn ai_exports(&self) -> PathBuf {
        resolve_system_symlink(&self.vault.join("AI Exports"))
    }

    /// Resolves a path sent by the webview: absolute paths are used as given (the iOS sandbox is
    /// the boundary), relative names stay inside BondSmith's vault folder.
    pub fn document(&self, raw: &str) -> Result<PathBuf, String> {
        let raw = raw.trim();
        if raw.is_empty() {
            return Err("path is empty".to_owned());
        }
        let path = Path::new(raw);
        if path.is_absolute() {
            return Ok(resolve_system_symlink(path));
        }
        if !path.components().all(|c| matches!(c, Component::Normal(_))) {
            return Err(format!("invalid relative path `{raw}`"));
        }
        Ok(resolve_system_symlink(&self.vault.join(path)))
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
}

impl BondSmithState {
    #[must_use]
    pub fn new(paths: StudioPaths) -> Self {
        Self {
            engine: Mutex::new(EngineCore::new()),
            live_selection_ids: Mutex::new(Vec::new()),
            ai_cancel_tokens: CancelTokens::default(),
            paths,
        }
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
