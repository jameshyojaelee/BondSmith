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

/// `⌘O`: native Open panel for `.chemz` archives, `.chem` packages, or binary `.cdx` files.
#[tauri::command(async)]
pub fn study_open_dialog(
    app: AppHandle,
    state: State<'_, DesktopState>,
) -> Result<DialogOutcome<StudyStateDto>, String> {
    let start_dir = documents_dir();
    let picked = run_on_main(&app, move || {
        let mut d = rfd::FileDialog::new()
            .set_title("Open BondSmith Study or CDX File")
            .add_filter(
                "BondSmith Study & CDX (.chemz, .chem, .cdx)",
                &["chemz", "chem", "cdx"],
            )
            .add_filter("Binary CDX (.cdx)", &["cdx"]);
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

/// Native folder picker (`folder` = true / omitted) or file picker (`.zip`, `fid`, `acqus`, `1r`,
/// `.jdx`, `.dx`, `.csv`, `.tsv`) for Bruker, Varian/Agilent, JCAMP-DX, and CSV/TSV 1D NMR.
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
            d.set_title("Open 1D NMR folder (Bruker or Varian .fid)")
                .pick_folder()
        } else {
            // Do not set an extension filter: macOS NSOpenPanel filters strictly by extension
            // and would grey out real extensionless Bruker/Varian files (`fid`, `acqus`, `procpar`, `1r`, `procs`).
            d.set_title("Open 1D NMR file (Bruker ZIP/fid/acqus, Varian, JCAMP-DX, CSV/TSV)")
                .pick_file()
        }
    })?;
    let Some(path) = picked else {
        return Ok(DialogOutcome::cancelled("Open NMR data"));
    };
    // Perform vendor detection, ZIP extraction, and disk I/O outside the engine mutex.
    if matches!(
        crate::multi_spectra_import::detect_vendor_format(&path),
        Some(
            crate::multi_spectra_import::DetectedVendorFormat::JcampDx
                | crate::multi_spectra_import::DetectedVendorFormat::VarianAgilent
                | crate::multi_spectra_import::DetectedVendorFormat::CsvTsv
        )
    ) {
        let spec = crate::multi_spectra_import::load_multi_vendor_1d(&path)?;
        let res = {
            let mut engine = state
                .engine
                .lock()
                .map_err(|_| "engine lock poisoned".to_owned())?;
            engine.install_imported_spectrum_1d(&spec, &path, None, true)?
        };
        let vendor_label = res
            .vendor_label
            .clone()
            .unwrap_or_else(|| res.vendor.label().to_owned());
        let name = res.loaded.name.clone();
        return Ok(DialogOutcome {
            cancelled: false,
            message: format!("Loaded {name} ({vendor_label})"),
            result: Some(BrukerImportDto {
                loaded: res.loaded,
                experiments: Vec::new(),
            }),
        });
    }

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

fn sanitize_export_stem(raw: &str, fallback: &str) -> String {
    let clean: String = raw
        .chars()
        .map(|c| {
            if c.is_ascii_alphanumeric() || c == '-' || c == '_' {
                c
            } else {
                '_'
            }
        })
        .take(64)
        .collect();
    let trimmed = clean.trim_matches('_');
    if trimmed.is_empty() {
        fallback.to_owned()
    } else {
        trimmed.to_owned()
    }
}

/// Native Save dialog for exporting the active 3D conformer as `.xyz` (symlink-safe atomic write).
#[tauri::command(async)]
pub fn chem_export_xyz_dialog(
    include_hydrogens: bool,
    app: AppHandle,
    state: State<'_, DesktopState>,
) -> Result<crate::v04_dto::ChemicalExportDialogResult, String> {
    let (xyz_bytes, default_name) = {
        let engine = state
            .engine
            .lock()
            .map_err(|_| "engine lock poisoned".to_owned())?;
        if engine.scene.atoms.is_empty() {
            return Ok(crate::v04_dto::ChemicalExportDialogResult {
                ok: false,
                path: None,
                cancelled: Some(false),
                error: Some("Canvas is empty: nothing to export".to_owned()),
            });
        }
        let conf = chem_model::conformer::generate_conformer_3d(&engine.scene, include_hydrogens);
        let xyz = chem_model::conformer::export_xyz(&conf, &engine.properties.label);
        let stem = sanitize_export_stem(&engine.properties.label, "conformer");
        (xyz.into_bytes(), format!("{stem}.xyz"))
    };

    let start_dir = documents_dir();
    let picked = run_on_main(&app, move || {
        let mut d = rfd::FileDialog::new()
            .set_title("Export 3D Conformer (.xyz)")
            .add_filter("XYZ 3D Coordinates (.xyz)", &["xyz"])
            .set_file_name(default_name);
        if let Some(dir) = start_dir {
            d = d.set_directory(dir);
        }
        d.save_file()
    })?;
    let Some(mut path) = picked else {
        return Ok(crate::v04_dto::ChemicalExportDialogResult {
            ok: false,
            path: None,
            cancelled: Some(true),
            error: None,
        });
    };
    if path
        .extension()
        .and_then(|e| e.to_str())
        .map(str::to_ascii_lowercase)
        .as_deref()
        != Some("xyz")
    {
        path.set_extension("xyz");
    }

    match crate::v04_dto::symlink_safe_atomic_write(&path, &xyz_bytes) {
        Ok(()) => Ok(crate::v04_dto::ChemicalExportDialogResult {
            ok: true,
            path: Some(path.to_string_lossy().into_owned()),
            cancelled: Some(false),
            error: None,
        }),
        Err(err) => Ok(crate::v04_dto::ChemicalExportDialogResult {
            ok: false,
            path: None,
            cancelled: Some(false),
            error: Some(err),
        }),
    }
}

/// Native Save dialog for chemical interchange formats:
/// `"cdx"`, `"cdxml"`, `"mol_v2000"`, `"mol_v3000"`, `"sdf"`, `"xyz"` (symlink-safe atomic write).
#[tauri::command(async)]
pub fn chem_export_format_dialog(
    format: String,
    app: AppHandle,
    state: State<'_, DesktopState>,
) -> Result<crate::v04_dto::ChemicalExportDialogResult, String> {
    let (bytes, ext, filter_label, default_name) = {
        let engine = state
            .engine
            .lock()
            .map_err(|_| "engine lock poisoned".to_owned())?;
        let (bytes, ext, filter_label) = match engine.export_chemical_format_bytes(&format) {
            Ok(v) => v,
            Err(err) => {
                return Ok(crate::v04_dto::ChemicalExportDialogResult {
                    ok: false,
                    path: None,
                    cancelled: Some(false),
                    error: Some(err),
                });
            }
        };
        let stem = sanitize_export_stem(&engine.properties.label, "structure");
        (bytes, ext, filter_label, format!("{stem}.{ext}"))
    };

    let start_dir = documents_dir();
    let title = format!("Export Chemical Structure ({filter_label})");
    let picked = run_on_main(&app, move || {
        let mut d = rfd::FileDialog::new()
            .set_title(title)
            .add_filter(filter_label, &[ext])
            .set_file_name(default_name);
        if let Some(dir) = start_dir {
            d = d.set_directory(dir);
        }
        d.save_file()
    })?;
    let Some(mut path) = picked else {
        return Ok(crate::v04_dto::ChemicalExportDialogResult {
            ok: false,
            path: None,
            cancelled: Some(true),
            error: None,
        });
    };
    if path
        .extension()
        .and_then(|e| e.to_str())
        .map(str::to_ascii_lowercase)
        .as_deref()
        != Some(ext)
    {
        path.set_extension(ext);
    }

    match crate::v04_dto::symlink_safe_atomic_write(&path, &bytes) {
        Ok(()) => Ok(crate::v04_dto::ChemicalExportDialogResult {
            ok: true,
            path: Some(path.to_string_lossy().into_owned()),
            cancelled: Some(false),
            error: None,
        }),
        Err(err) => Ok(crate::v04_dto::ChemicalExportDialogResult {
            ok: false,
            path: None,
            cancelled: Some(false),
            error: Some(err),
        }),
    }
}

/// Native Open dialog for multi-vendor 1D NMR spectra (`.jdx`, `.dx`, `.jcamp`, `.fid`,
/// `.csv`, `.tsv`, `.zip`) loaded via `multi_spectra_import::load_multi_vendor_1d`.
#[tauri::command(async)]
pub fn spectra_open_multi_vendor_dialog(
    app: AppHandle,
    state: State<'_, DesktopState>,
) -> Result<Option<crate::v04_dto::SpectraLoadResultDto>, String> {
    let start_dir = documents_dir();
    let picked = run_on_main(&app, move || {
        // Do not set an extension filter: macOS NSOpenPanel filters strictly by extension
        // and would grey out extensionless Varian (`procpar`/`fid`) and Bruker files.
        let mut d = rfd::FileDialog::new()
            .set_title("Open 1D NMR Spectrum (JCAMP-DX, Varian, Bruker ZIP, CSV/TSV)");
        if let Some(dir) = start_dir {
            d = d.set_directory(dir);
        }
        d.pick_file()
    })?;
    let Some(path) = picked else {
        return Ok(None);
    };

    // Perform vendor detection, ZIP extraction, and disk reads outside the engine mutex.
    let vendor = crate::multi_spectra_import::detect_vendor_format(&path);
    if vendor == Some(crate::multi_spectra_import::DetectedVendorFormat::Bruker) {
        let prepared = crate::backend::prepare_bruker_import(&path.to_string_lossy())?;
        let imported = {
            let mut engine = state
                .engine
                .lock()
                .map_err(|_| "engine lock poisoned".to_owned())?;
            engine.finish_bruker_import(prepared)?
        };
        let name = imported.loaded.name.clone();
        return Ok(Some(crate::v04_dto::SpectraLoadResultDto {
            loaded: imported.loaded,
            vendor: crate::multi_spectra_import::DetectedVendorFormat::Bruker,
            vendor_label: Some(
                crate::multi_spectra_import::DetectedVendorFormat::Bruker
                    .label()
                    .to_owned(),
            ),
            experiments: Some(imported.experiments),
            cancelled: Some(false),
            message: Some(format!("Loaded {name} (Bruker 1D)")),
        }));
    }

    let spec = crate::multi_spectra_import::load_multi_vendor_1d(&path)?;
    let mut engine = state
        .engine
        .lock()
        .map_err(|_| "engine lock poisoned".to_owned())?;
    let res = engine.install_imported_spectrum_1d(&spec, &path, None, true)?;
    Ok(Some(res))
}

/// Native Open dialog for loading a secondary comparison 1D NMR trace (Bruker ZIP, JCAMP-DX,
/// Varian/Agilent, or CSV/TSV) as a `SpectraOverlayTrace` JSON payload.
#[tauri::command(async)]
pub fn spectra_load_overlay_dialog(
    app: AppHandle,
) -> Result<Option<crate::v04_dto::SpectraOverlayTraceDto>, String> {
    static OVERLAY_COLOR_SEQ: std::sync::atomic::AtomicUsize =
        std::sync::atomic::AtomicUsize::new(0);

    let start_dir = documents_dir();
    let picked = run_on_main(&app, move || {
        // Do not set an extension filter: macOS NSOpenPanel filters strictly by extension
        // and would grey out extensionless Varian (`procpar`/`fid`) and Bruker files.
        let mut d = rfd::FileDialog::new()
            .set_title("Add Overlay 1D NMR Spectrum (JCAMP-DX, Varian, Bruker ZIP, CSV/TSV)");
        if let Some(dir) = start_dir {
            d = d.set_directory(dir);
        }
        d.pick_file()
    })?;
    let Some(path) = picked else {
        return Ok(None);
    };

    let spec = crate::multi_spectra_import::load_multi_vendor_1d(&path)?;
    let palette = &crate::v04_dto::OVERLAY_TRACE_PALETTE;
    let color = palette[OVERLAY_COLOR_SEQ.fetch_add(1, std::sync::atomic::Ordering::Relaxed)
        % palette.len()];
    let trace = crate::v04_dto::imported_spectrum_to_overlay_trace(&spec, color)?;
    Ok(Some(trace))
}
