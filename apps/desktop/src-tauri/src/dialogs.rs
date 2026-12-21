//! Native OS file dialogs (`rfd`, MIT) for Save / Save As / Open / Export / Open Bruker Folder.
//!
//! AppKit requires panels on the main thread: every dialog is executed inside
//! `app.run_on_main_thread(...)` and its result is returned over a channel. The calling Tauri
//! commands are `async` (worker thread), and the engine mutex is NEVER held while a modal is open.

use std::path::PathBuf;
use std::sync::mpsc;

use tauri::{AppHandle, State};

use crate::backend::{ActionReceipt, BrukerImportDto, StudyStateDto};
use crate::commands::DesktopState;

fn run_on_main<F>(app: &AppHandle, f: F) -> Result<Option<PathBuf>, String>
where
    F: FnOnce() -> Option<PathBuf> + Send + 'static,
{
    let (tx, rx) = mpsc::sync_channel::<Option<PathBuf>>(1);
    app.run_on_main_thread(move || {
        let _ = tx.send(f());
    })
    .map_err(|e| format!("main-thread dialog dispatch failed: {e}"))?;
    rx.recv()
        .map_err(|_| "dialog channel closed".to_owned())
}

fn documents_dir() -> Option<PathBuf> {
    std::env::var_os("HOME")
        .or_else(|| std::env::var_os("USERPROFILE"))
        .map(|h| PathBuf::from(h).join("Documents"))
}

/// Outcome of a dialog-driven action; `cancelled` is a normal, non-error result.
#[derive(Debug, Clone, serde::Serialize)]
pub struct DialogOutcome<T> {
    pub cancelled: bool,
    pub result: Option<T>,
    pub message: String,
}

impl<T> DialogOutcome<T> {
    fn cancelled(what: &str) -> Self {
        Self {
            cancelled: true,
            result: None,
            message: format!("{what} cancelled"),
        }
    }
}

/// `⌘S` (save in place when the study already has a path) / `⇧⌘S` (always ask).
#[tauri::command(async)]
pub fn study_save_dialog(
    save_as: bool,
    app: AppHandle,
    state: State<'_, DesktopState>,
) -> Result<DialogOutcome<StudyStateDto>, String> {
    let (existing, default_name) = {
        let engine = state.engine.lock().map_err(|_| "engine lock poisoned".to_owned())?;
        (engine.document_path.clone(), engine.document_name())
    };
    let target = match existing {
        Some(p) if !save_as => p,
        _ => {
            let start_dir = existing
                .as_ref()
                .and_then(|p| p.parent().map(PathBuf::from))
                .or_else(documents_dir);
            let picked = run_on_main(&app, move || {
                let mut d = rfd::FileDialog::new()
                    .set_title("Save BondSmith Study")
                    .add_filter("BondSmith Study Archive (.chemz)", &["chemz"])
                    .add_filter("BondSmith Study Package (.chem folder)", &["chem"])
                    .set_file_name(default_name);
                if let Some(dir) = start_dir {
                    d = d.set_directory(dir);
                }
                d.save_file()
            })?;
            let Some(mut p) = picked else {
                return Ok(DialogOutcome::cancelled("Save"));
            };
            let ext = p.extension().and_then(|e| e.to_str()).map(str::to_ascii_lowercase);
            if !matches!(ext.as_deref(), Some("chem" | "chemz")) {
                p.set_extension("chemz");
            }
            p
        }
    };
    let mut engine = state.engine.lock().map_err(|_| "engine lock poisoned".to_owned())?;
    let receipt = engine.save_document(&target)?;
    Ok(DialogOutcome {
        cancelled: false,
        message: receipt.message.clone(),
        result: Some(engine.study_state(receipt.message)),
    })
}

/// `⌘O`: native Open panel for `.chemz` archives / `.chem` packages.
#[tauri::command(async)]
pub fn study_open_dialog(
    app: AppHandle,
    state: State<'_, DesktopState>,
) -> Result<DialogOutcome<StudyStateDto>, String> {
    let start_dir = documents_dir();
    let picked = run_on_main(&app, move || {
        let mut d = rfd::FileDialog::new()
            .set_title("Open BondSmith Study")
            .add_filter("BondSmith Study (.chemz, .chem)", &["chemz", "chem"]);
        if let Some(dir) = start_dir {
            d = d.set_directory(dir);
        }
        d.pick_file()
    })?;
    let Some(path) = picked else {
        return Ok(DialogOutcome::cancelled("Open"));
    };
    let mut engine = state.engine.lock().map_err(|_| "engine lock poisoned".to_owned())?;
    engine.open_document(&path)?;
    let message = format!(
        "Opened {} ({} compound{})",
        engine.document_name(),
        engine.slots.len(),
        if engine.slots.len() == 1 { "" } else { "s" }
    );
    Ok(DialogOutcome {
        cancelled: false,
        message: message.clone(),
        result: Some(engine.study_state(message)),
    })
}

/// Export the active structure as PDF 1.4 / SVG / 600-DPI PNG through a native Save panel.
#[tauri::command(async)]
pub fn export_structure_dialog(
    format: String,
    app: AppHandle,
    state: State<'_, DesktopState>,
) -> Result<DialogOutcome<ActionReceipt>, String> {
    let (ext, filter) = match format.as_str() {
        "pdf" => ("pdf", "PDF 1.4 vector"),
        "svg" => ("svg", "SVG vector"),
        "png" => ("png", "PNG 600 DPI"),
        other => return Err(format!("unsupported export format `{other}`")),
    };
    let base = {
        let engine = state.engine.lock().map_err(|_| "engine lock poisoned".to_owned())?;
        if crate::scheme_ops::fragment_is_empty(&engine.scene) {
            return Err("Canvas is empty: nothing to export".into());
        }
        let label: String = engine
            .properties
            .label
            .chars()
            .map(|c| if c.is_alphanumeric() || c == '-' || c == '_' { c } else { '_' })
            .collect();
        format!("{}.{ext}", label.trim_matches('_'))
    };
    let start_dir = documents_dir();
    let picked = run_on_main(&app, move || {
        let mut d = rfd::FileDialog::new()
            .set_title("Export Structure")
            .add_filter(filter, &[ext])
            .set_file_name(base);
        if let Some(dir) = start_dir {
            d = d.set_directory(dir);
        }
        d.save_file()
    })?;
    let Some(mut path) = picked else {
        return Ok(DialogOutcome::cancelled("Export"));
    };
    if path.extension().and_then(|e| e.to_str()).map(str::to_ascii_lowercase).as_deref() != Some(ext) {
        path.set_extension(ext);
    }
    let mut engine = state.engine.lock().map_err(|_| "engine lock poisoned".to_owned())?;
    let receipt = engine.export_structure(ext, &path)?;
    Ok(DialogOutcome {
        cancelled: false,
        message: receipt.message.clone(),
        result: Some(receipt),
    })
}

/// Native folder picker (`folder` = true / omitted) or file picker (`.zip`, `fid`, `acqus`, `1r`) for Bruker 1D.
#[tauri::command(async)]
pub fn spectra_pick_bruker_folder(
    folder: Option<bool>,
    app: AppHandle,
    state: State<'_, DesktopState>,
) -> Result<DialogOutcome<BrukerImportDto>, String> {
    let folder = folder.unwrap_or(true);
    let start_dir = documents_dir();
    let picked = run_on_main(&app, move || {
        let mut d = rfd::FileDialog::new();
        if let Some(dir) = start_dir {
            d = d.set_directory(dir);
        }
        if folder {
            d.set_title("Open Bruker 1D experiment or sample folder").pick_folder()
        } else {
            // Do not set an extension filter: macOS NSOpenPanel filters strictly by extension
            // and would grey out real extensionless Bruker files (`fid`, `acqus`, `1r`, `procs`).
            d.set_title("Open zipped Bruker folder or a Bruker file (fid / acqus / 1r)")
                .pick_file()
        }
    })?;
    let Some(path) = picked else {
        return Ok(DialogOutcome::cancelled("Open Bruker data"));
    };
    // Perform ZIP extraction and Bruker disk I/O outside the engine mutex.
    let prepared = crate::backend::prepare_bruker_import(&path.to_string_lossy())?;
    let imported = {
        let mut engine = state.engine.lock().map_err(|_| "engine lock poisoned".to_owned())?;
        engine.finish_bruker_import(prepared)?
    };
    Ok(DialogOutcome {
        cancelled: false,
        message: format!(
            "Loaded {} ({} experiment{} found)",
            imported.loaded.name,
            imported.experiments.len(),
            if imported.experiments.len() == 1 { "" } else { "s" }
        ),
        result: Some(imported),
    })
}
