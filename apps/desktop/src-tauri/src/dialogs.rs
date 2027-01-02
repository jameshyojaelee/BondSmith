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

fn run_on_main<T, F>(app: &AppHandle, f: F) -> Result<T, String>
where
    T: Send + 'static,
    F: FnOnce() -> T + Send + 'static,
{
    let (tx, rx) = mpsc::sync_channel::<T>(1);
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

fn ensure_allowed_extension(path: PathBuf, allowed_exts: &[&str], default_ext: &str) -> PathBuf {
    let has_allowed = path
        .extension()
        .and_then(|e| e.to_str())
        .map(str::to_ascii_lowercase)
        .is_some_and(|ext| allowed_exts.iter().any(|a| a.eq_ignore_ascii_case(&ext)));
    if has_allowed {
        path
    } else {
        let mut os = path.into_os_string();
        os.push(".");
        os.push(default_ext);
        PathBuf::from(os)
    }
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
    include_raw_2d: Option<bool>,
    app: AppHandle,
    state: State<'_, DesktopState>,
) -> Result<DialogOutcome<StudyStateDto>, String> {
    let (file_id, existing, default_name) = {
        let engine = state.engine.lock().map_err(|_| "engine lock poisoned".to_owned())?;
        (
            engine.active_file_id(),
            engine.document_path.clone(),
            engine.document_name(),
        )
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
            let Some(p) = picked else {
                return Ok(DialogOutcome::cancelled("Save"));
            };
            ensure_allowed_extension(p, &["chem", "chemz"], "chemz")
        }
    };
    let mut engine = state.engine.lock().map_err(|_| "engine lock poisoned".to_owned())?;
    let receipt = engine.save_study_file_with_options(
        file_id,
        &target,
        include_raw_2d.unwrap_or(true),
    )?;
    Ok(DialogOutcome {
        cancelled: false,
        message: receipt.message.clone(),
        result: Some(engine.study_state(receipt.message)),
    })
}

/// Native Save dialog returning a `.chemz` destination path for exporting a single compound.
#[tauri::command]
pub async fn study_save_compound_dialog(
    app: AppHandle,
    default_name: Option<String>,
) -> Result<Option<String>, String> {
    tauri::async_runtime::spawn_blocking(move || {
        let raw_trimmed = default_name.as_deref().map(str::trim).unwrap_or("");
        let raw_stem = if raw_trimmed.len() >= 6
            && raw_trimmed.as_bytes()[raw_trimmed.len() - 6..].eq_ignore_ascii_case(b".chemz")
        {
            &raw_trimmed[..raw_trimmed.len() - 6]
        } else {
            raw_trimmed
        };
        let stem = sanitize_export_stem(raw_stem, "compound");
        let suggested_name = format!("{stem}.chemz");
        let start_dir = documents_dir();
        let picked = run_on_main(&app, move || {
            let mut d = rfd::FileDialog::new()
                .set_title("Save Compound Archive")
                .add_filter("BondSmith Compound Archive (*.chemz)", &["chemz"])
                .set_file_name(suggested_name);
            if let Some(dir) = start_dir {
                d = d.set_directory(dir);
            }
            d.save_file()
        })?;
        let Some(path) = picked else {
            return Ok(None);
        };
        let path = ensure_allowed_extension(path, &["chemz"], "chemz");
        Ok(Some(path.to_string_lossy().into_owned()))
    })
    .await
    .map_err(|e| format!("Save compound dialog task failed: {e}"))?
}

/// `⌘O`: native Open panel for BondSmith studies (`.chemz`, `.chem`, `.bchem`), chemical
/// structures & NMReData (`.cdx`, `.cdxml`, `.mol`, `.sdf`), and NMR / LC-MS files
/// (`.jdx`, `.jdf`, `.ft2`, `.mzml`, `.csv`).
#[tauri::command(async)]
pub fn study_open_dialog(
    app: AppHandle,
    state: State<'_, DesktopState>,
    v05: State<'_, crate::v05_commands::V05SessionState>,
) -> Result<DialogOutcome<StudyStateDto>, String> {
    let start_dir = documents_dir();
    let picked = run_on_main(&app, move || {
        let mut d = rfd::FileDialog::new()
            .set_title("Open BondSmith Study, Structure, or Spectral File")
            .add_filter(
                "All Supported (.chemz, .chem, .bchem, .cdx, .cdxml, .mol, .sdf, .jdx, .jdf, .ft2, .mzml, .csv)",
                &[
                    "chemz", "chem", "bchem", "cdx", "cdxml", "mol", "sdf", "jdx", "dx", "jcamp",
                    "jdf", "ft2", "mzml", "csv", "tsv",
                ],
            )
            .add_filter(
                "BondSmith Study (.chemz, .chem, .bchem)",
                &["chemz", "chem", "bchem"],
            )
            .add_filter(
                "Chemical Structures & NMReData (.cdx, .cdxml, .mol, .sdf)",
                &["cdx", "cdxml", "mol", "sdf"],
            )
            .add_filter(
                "NMR & LC-MS Spectra (.jdx, .jdf, .ft2, .mzml, .csv)",
                &["jdx", "dx", "jcamp", "jdf", "ft2", "mzml", "csv", "tsv"],
            );
        if let Some(dir) = start_dir {
            d = d.set_directory(dir);
        }
        d.pick_file()
    })?;
    let Some(path) = picked else {
        return Ok(DialogOutcome::cancelled("Open"));
    };

    let ext = path
        .extension()
        .and_then(|e| e.to_str())
        .map(str::to_ascii_lowercase)
        .unwrap_or_default();

    match ext.as_str() {
        "cdx" | "cdxml" | "mol" | "sdf" => {
            let study = {
                let mut engine = state
                    .engine
                    .lock()
                    .map_err(|_| "engine lock poisoned".to_owned())?;
                engine.open_in_new_file(|e| bondsmith_engine::payload::open_study(e, &path))?
            };
            v05.clear_study_session();
            Ok(DialogOutcome {
                cancelled: false,
                message: study.message.clone(),
                result: Some(study),
            })
        }
        "jdx" | "dx" | "jcamp" | "jdf" | "csv" | "tsv" => {
            let spec = crate::multi_spectra_import::load_multi_vendor_1d(&path)?;
            let mut engine = state
                .engine
                .lock()
                .map_err(|_| "engine lock poisoned".to_owned())?;
            let res = engine.install_imported_spectrum_1d(&spec, &path, None, true)?;
            let vendor_label = res
                .vendor_label
                .clone()
                .unwrap_or_else(|| res.vendor.label().to_owned());
            let msg = format!("Loaded {} ({vendor_label})", res.loaded.name);
            Ok(DialogOutcome {
                cancelled: false,
                message: msg.clone(),
                result: Some(engine.study_state(msg)),
            })
        }
        "ft2" => {
            if let Ok(mut engine) = state.engine.lock() {
                engine.keep_2d_state();
            }
            let summary =
                crate::v05_commands::nmr_load_2d_spectrum_impl(&path.to_string_lossy(), &v05)?;
            let mut engine = state
                .engine
                .lock()
                .map_err(|_| "engine lock poisoned".to_owned())?;
            crate::v05_commands::attach_2d_summary_to_engine(&mut engine, &summary);
            let msg = format!("Loaded 2D NMR {} ({})", summary.name, summary.experiment);
            Ok(DialogOutcome {
                cancelled: false,
                message: msg.clone(),
                result: Some(engine.study_state(msg)),
            })
        }
        "mzml" => {
            let summary = crate::v05_commands::ms_load_mzml_impl(&path.to_string_lossy(), &v05)?;
            let mut engine = state
                .engine
                .lock()
                .map_err(|_| "engine lock poisoned".to_owned())?;
            crate::v05_commands::attach_mzml_summary_to_engine(&mut engine, &summary);
            let msg = format!(
                "Loaded LC-MS/HRMS {} ({} spectra)",
                summary.name, summary.spectrum_count
            );
            Ok(DialogOutcome {
                cancelled: false,
                message: msg.clone(),
                result: Some(engine.study_state(msg)),
            })
        }
        _ => {
            let (msg, study, focused_existing) = {
                let mut engine = state
                    .engine
                    .lock()
                    .map_err(|_| "engine lock poisoned".to_owned())?;
                if let Some(existing_id) = engine.find_open_file_by_path(&path) {
                    engine.select_study_file(existing_id)?;
                    let msg = format!("Switched to {}", engine.document_name());
                    let study = engine.study_state(msg.clone());
                    (msg, study, true)
                } else {
                    engine.open_in_new_file(|e| e.open_document(&path))?;
                    let msg = format!(
                        "Opened {} ({} compound{})",
                        engine.document_name(),
                        engine.slots.len(),
                        if engine.slots.len() == 1 { "" } else { "s" }
                    );
                    let study = engine.study_state(msg.clone());
                    (msg, study, false)
                }
            };
            if !focused_existing {
                v05.clear_study_session();
            }
            Ok(DialogOutcome {
                cancelled: false,
                message: msg,
                result: Some(study),
            })
        }
    }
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
        let stem = sanitize_export_stem(&engine.properties.label, "structure");
        format!("{stem}.{ext}")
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
    let Some(path) = picked else {
        return Ok(DialogOutcome::cancelled("Export"));
    };
    let path = ensure_allowed_extension(path, &[ext], ext);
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
            d.set_title("Open 1D NMR folder (Bruker, Varian .fid, or Magritek)")
                .pick_folder()
        } else {
            // Do not set an extension filter: macOS NSOpenPanel filters strictly by extension
            // and would grey out real extensionless Bruker/Varian files (`fid`, `acqus`, `procpar`, `1r`, `procs`).
            d.set_title("Open 1D NMR file (Bruker ZIP/fid/acqus, Varian, JEOL .jdf, JCAMP-DX, CSV/TSV)")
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
                | crate::multi_spectra_import::DetectedVendorFormat::JeolJdf
                | crate::multi_spectra_import::DetectedVendorFormat::MagritekSpinsolve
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
    let Some(path) = picked else {
        return Ok(crate::v04_dto::ChemicalExportDialogResult {
            ok: false,
            path: None,
            cancelled: Some(true),
            error: None,
        });
    };
    let path = ensure_allowed_extension(path, &["xyz"], "xyz");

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
    let Some(path) = picked else {
        return Ok(crate::v04_dto::ChemicalExportDialogResult {
            ok: false,
            path: None,
            cancelled: Some(true),
            error: None,
        });
    };
    let path = ensure_allowed_extension(path, &[ext], ext);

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
            .set_title("Open 1D NMR Spectrum (JCAMP-DX, JEOL .jdf, Varian, Magritek, Bruker ZIP, CSV/TSV)");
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
            .set_title("Add Overlay 1D NMR Spectrum (JCAMP-DX, JEOL .jdf, Varian, Magritek, Bruker ZIP, CSV/TSV)");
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

/// Native picker for a 2D NMR dataset: picks a Bruker 2D / Varian 2D folder by default
/// (`folder` omitted or `Some(true)`), or a 2D NMR file (e.g. NMRPipe `.ft2`/`.ft1`/`.dat`,
/// Bruker `ser`/`2rr`) when `folder == Some(false)`.
#[tauri::command(async)]
pub fn spectra_pick_2d_dialog(
    folder: Option<bool>,
    app: AppHandle,
) -> Result<Option<String>, String> {
    let pick_folder = folder.unwrap_or(true);
    let start_dir = documents_dir();
    let picked = run_on_main(&app, move || {
        let mut d = rfd::FileDialog::new();
        if let Some(dir) = start_dir {
            d = d.set_directory(dir);
        }
        if pick_folder {
            d.set_title("Open 2D NMR Folder (Bruker 2D or Varian/Agilent 2D)")
                .pick_folder()
        } else {
            // Do not set an extension filter so macOS NSOpenPanel allows extensionless
            // Bruker/Varian files (`ser`, `2rr`, `fid`) alongside `.ft2`/`.ft1`/`.dat`.
            d.set_title("Open 2D NMR File (NMRPipe .ft2/.ft1/.dat or Bruker/Varian 2D)")
                .pick_file()
        }
    })?;
    Ok(picked.map(|p| p.to_string_lossy().into_owned()))
}

/// Native multi-file picker for selecting 1D NMR archives or spectral files.
#[tauri::command]
pub async fn spectra_pick_files_dialog(app: AppHandle) -> Result<Vec<String>, String> {
    tauri::async_runtime::spawn_blocking(move || {
        let start_dir = documents_dir();
        let picked = run_on_main(&app, move || {
            let mut d = rfd::FileDialog::new()
                .set_title("Open 1D NMR Archives / Files")
                .add_filter(
                    "1D NMR Archives & Files",
                    &[
                        "zip", "jdx", "dx", "jcamp", "nmredata", "fid", "1r", "csv", "txt",
                    ],
                );
            if let Some(dir) = start_dir {
                d = d.set_directory(dir);
            }
            d.pick_files()
        })?;
        Ok(picked
            .unwrap_or_default()
            .into_iter()
            .map(|p| p.to_string_lossy().into_owned())
            .collect())
    })
    .await
    .map_err(|e| format!("1D NMR multi-file dialog task failed: {e}"))?
}

/// Native file picker for selecting a 2D NMR archive or file.
#[tauri::command]
pub async fn spectra_pick_2d_file_dialog(app: AppHandle) -> Result<Option<String>, String> {
    tauri::async_runtime::spawn_blocking(move || {
        let start_dir = documents_dir();
        let picked = run_on_main(&app, move || {
            let mut d = rfd::FileDialog::new()
                .set_title("Open 2D NMR Archive / File")
                .add_filter(
                    "2D NMR Archives & Files",
                    &["zip", "ft2", "dat", "nv", "ucsf", "jdx"],
                );
            if let Some(dir) = start_dir {
                d = d.set_directory(dir);
            }
            d.pick_file()
        })?;
        Ok(picked.map(|p| p.to_string_lossy().into_owned()))
    })
    .await
    .map_err(|e| format!("2D NMR file dialog task failed: {e}"))?
}

/// Native file picker for selecting an LC-HRMS/MS `.mzML` dataset.
#[tauri::command]
pub async fn spectra_pick_mzml_dialog(app: AppHandle) -> Result<Option<String>, String> {
    tauri::async_runtime::spawn_blocking(move || {
        let start_dir = documents_dir();
        let picked = run_on_main(&app, move || {
            let mut d = rfd::FileDialog::new()
                .set_title("Open LC-HRMS/MS (.mzML)")
                .add_filter("mzML LC-MS", &["mzml", "xml"]);
            if let Some(dir) = start_dir {
                d = d.set_directory(dir);
            }
            d.pick_file()
        })?;
        Ok(picked.map(|p| p.to_string_lossy().into_owned()))
    })
    .await
    .map_err(|e| format!("mzML dialog task failed: {e}"))?
}

/// Native folder picker for selecting the root directory of a batch NMR processing job.
#[tauri::command(async)]
pub fn spectra_pick_batch_folder_dialog(app: AppHandle) -> Result<Option<String>, String> {
    let start_dir = documents_dir();
    let picked = run_on_main(&app, move || {
        let mut d =
            rfd::FileDialog::new().set_title("Select Root Folder for Batch NMR Processing");
        if let Some(dir) = start_dir {
            d = d.set_directory(dir);
        }
        d.pick_folder()
    })?;
    Ok(picked.map(|p| p.to_string_lossy().into_owned()))
}

/// Native Save dialog returning a chosen filesystem path for Supporting Information PDF/DOCX,
/// NMReData `.sdf`, or 2D NMR SVG/PDF exports.
#[tauri::command(async)]
pub fn export_pick_save_path_dialog(
    app: AppHandle,
    default_name: String,
    filter_name: String,
    extensions: Vec<String>,
) -> Result<Option<String>, String> {
    let clean_exts: Vec<String> = extensions
        .into_iter()
        .map(|e| e.trim().trim_start_matches('.').to_ascii_lowercase())
        .filter(|e| !e.is_empty() && e.chars().all(|c| c.is_ascii_alphanumeric()))
        .collect();
    let allowed_exts = clean_exts.clone();
    let safe_name = default_name.trim().to_owned();
    let safe_filter = if filter_name.trim().is_empty() {
        "Export File".to_owned()
    } else {
        filter_name.trim().to_owned()
    };
    let start_dir = documents_dir();
    let picked = run_on_main(&app, move || {
        let mut d = rfd::FileDialog::new().set_title(format!("Save {safe_filter}"));
        if !clean_exts.is_empty() {
            let ext_refs: Vec<&str> = clean_exts.iter().map(String::as_str).collect();
            d = d.add_filter(&safe_filter, &ext_refs);
        }
        if !safe_name.is_empty() {
            d = d.set_file_name(safe_name);
        }
        if let Some(dir) = start_dir {
            d = d.set_directory(dir);
        }
        d.save_file()
    })?;
    let Some(mut path) = picked else {
        return Ok(None);
    };
    if let Some(primary_ext) = allowed_exts.first() {
        let has_allowed = path
            .extension()
            .and_then(|e| e.to_str())
            .map(str::to_ascii_lowercase)
            .is_some_and(|ext| allowed_exts.iter().any(|allowed| allowed == &ext));
        if !has_allowed {
            let mut os = path.into_os_string();
            os.push(".");
            os.push(primary_ext);
            path = PathBuf::from(os);
        }
    }
    Ok(Some(path.to_string_lossy().into_owned()))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bh6_p2_4_dotted_filenames_preserve_stem_and_punctuation_labels_fallback() {
        assert_eq!(
            ensure_allowed_extension(
                PathBuf::from("/tmp/Compound 1.2"),
                &["chem", "chemz"],
                "chemz"
            ),
            PathBuf::from("/tmp/Compound 1.2.chemz")
        );
        assert_eq!(
            ensure_allowed_extension(PathBuf::from("/tmp/Compound 1.2"), &["pdf"], "pdf"),
            PathBuf::from("/tmp/Compound 1.2.pdf")
        );
        assert_eq!(
            ensure_allowed_extension(
                PathBuf::from("/tmp/already.CHEMZ"),
                &["chem", "chemz"],
                "chemz"
            ),
            PathBuf::from("/tmp/already.CHEMZ")
        );
        assert_eq!(
            ensure_allowed_extension(PathBuf::from("/tmp/conformer.1"), &["xyz"], "xyz"),
            PathBuf::from("/tmp/conformer.1.xyz")
        );
        assert_eq!(sanitize_export_stem("***", "structure"), "structure");
        assert_eq!(sanitize_export_stem("...", "structure"), "structure");
        assert_eq!(sanitize_export_stem("   ", "structure"), "structure");
        assert_eq!(
            sanitize_export_stem("Aspirin 1a", "structure"),
            "Aspirin_1a"
        );
    }
}
