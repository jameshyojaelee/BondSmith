pub mod ai_bridge;
pub mod backend;
pub mod bruker_import;
pub mod commands;
pub mod dialogs;
pub mod draw_ops;
#[cfg(test)]
mod draw_tests;
pub mod examples;
pub mod ipc_wire;
pub mod linux_guard;
pub mod macos_promotion;
pub mod multi_spectra_import;
pub mod scheme_ops;
pub mod scheme_templates;
pub mod updater;
pub mod v04_dto;
pub mod v05_commands;
pub mod v05_dto;
pub mod v11_commands;
pub mod v11_dto;
pub mod v13_commands;
#[cfg(test)]
mod scheme_tests;
#[cfg(test)]
mod v04_tests;

use std::time::{Duration, Instant};

use tauri::menu::{MenuBuilder, MenuItemBuilder, SubmenuBuilder};
use tauri::{Emitter, Manager, RunEvent};

use crate::commands::DesktopState;
use crate::linux_guard::{CRASH_SENTINEL_WINDOW_SECS, LinuxGraphicsGuardReport};

/// Tauri event emitted when the OS opens files with BondSmith (Finder double-click / dock drop).
pub const OPEN_FILES_EVENT: &str = "bondsmith://open-files";

/// Menu id of the guarded Quit item (`⌘Q`).
const QUIT_MENU_ID: &str = "app.quit";

/// Normalizes a CLI argument or `file://` URL into a local filesystem path string.
#[must_use]
pub fn normalize_open_path(raw: &str) -> Option<String> {
    normalize_open_path_for_os(raw, cfg!(windows))
}

fn normalize_open_path_for_os(raw: &str, is_windows: bool) -> Option<String> {
    let trimmed = raw.trim();
    if trimmed.is_empty() || trimmed.starts_with('-') {
        return None;
    }
    if let Some(rest) = trimmed.strip_prefix("file://") {
        let path_part = rest.strip_prefix("localhost").unwrap_or(rest);
        let decoded = percent_decode_path(path_part);
        if decoded.is_empty() {
            return None;
        }
        if is_windows {
            let bytes = decoded.as_bytes();
            if bytes.len() >= 3
                && bytes[0] == b'/'
                && bytes[1].is_ascii_alphabetic()
                && bytes[2] == b':'
            {
                return Some(decoded[1..].to_owned());
            }
        }
        return Some(decoded);
    }
    Some(trimmed.to_owned())
}

fn percent_decode_path(input: &str) -> String {
    let bytes = input.as_bytes();
    let mut out = Vec::with_capacity(bytes.len());
    let mut i = 0;
    while i < bytes.len() {
        if bytes[i] == b'%'
            && i + 2 < bytes.len()
            && let (Some(hi), Some(lo)) = (hex_val(bytes[i + 1]), hex_val(bytes[i + 2]))
        {
            out.push((hi << 4) | lo);
            i += 3;
            continue;
        }
        out.push(bytes[i]);
        i += 1;
    }
    String::from_utf8_lossy(&out).into_owned()
}

const fn hex_val(b: u8) -> Option<u8> {
    match b {
        b'0'..=b'9' => Some(b - b'0'),
        b'a'..=b'f' => Some(b - b'a' + 10),
        b'A'..=b'F' => Some(b - b'A' + 10),
        _ => None,
    }
}

pub fn run(linux_guard: LinuxGraphicsGuardReport, launched_at: Instant) {
    let effective_gpu_mode = linux_guard.effective_mode;
    let state = DesktopState::new(linux_guard);
    if let Ok(mut engine) = state.engine.lock() {
        let has_recovery = engine
            .check_autosave_recovery()
            .map(|r| r.has_recovery)
            .unwrap_or(false);
        engine.set_recovery_pending(has_recovery);
        engine.set_autosave_enabled(true);
        engine.set_sync_autosave_on_dirty(false);
    }
    let smoke_exit = std::env::args().any(|a| a == "--smoke-startup");

    // Capture any file paths passed on the CLI (skip flags like `--smoke-startup`, `-psn_*`).
    let cli_paths: Vec<String> = std::env::args()
        .skip(1)
        .filter_map(|a| normalize_open_path(&a))
        .collect();
    if !cli_paths.is_empty()
        && let Ok(mut pending) = state.pending_open_paths.lock()
    {
        pending.extend(cli_paths);
    }

    let v05_session = state
        .engine
        .lock()
        .map(|e| e.v05_session())
        .unwrap_or_default();

    tauri::Builder::default()
        .plugin(tauri_plugin_updater::Builder::new().build())
        .plugin(tauri_plugin_process::init())
        .manage(state)
        .manage(v05_session)
        .setup(move |app| {
            // Native OS menu bar (macOS Help fuzzy search + real native accelerators)
            // Not the predefined Quit item: on macOS that sends `terminate:`, which exits without
            // `CloseRequested` and so skips the unsaved-changes prompt.
            let mi_quit = MenuItemBuilder::with_id(QUIT_MENU_ID, "Quit BondSmith")
                .accelerator("CmdOrCtrl+Q")
                .build(app)?;
            let app_menu = SubmenuBuilder::new(app, "BondSmith")
                .about(None)
                .text("app.check_updates", "Check for Updates…")
                .separator()
                .services()
                .separator()
                .hide()
                .hide_others()
                .show_all()
                .separator()
                .item(&mi_quit)
                .build()?;

            let mi_new_compound = MenuItemBuilder::with_id("file.new_compound", "New Compound")
                .accelerator("CmdOrCtrl+N")
                .build(app)?;
            let mi_open = MenuItemBuilder::with_id("file.open", "Open Study…")
                .accelerator("CmdOrCtrl+O")
                .build(app)?;
            let mi_save = MenuItemBuilder::with_id("file.save", "Save Study")
                .accelerator("CmdOrCtrl+S")
                .build(app)?;
            let mi_save_as = MenuItemBuilder::with_id("file.save_as", "Save Study As…")
                .accelerator("Shift+CmdOrCtrl+S")
                .build(app)?;
            let mi_export_options = MenuItemBuilder::with_id("file.export_options", "Export Options…")
                .accelerator("CmdOrCtrl+Shift+E")
                .build(app)?;

            let file_menu = SubmenuBuilder::new(app, "File")
                .item(&mi_new_compound)
                .text("file.new", "New Blank Canvas")
                .separator()
                .item(&mi_open)
                .item(&mi_save)
                .item(&mi_save_as)
                .separator()
                .item(&mi_export_options)
                .text("file.export_pdf", "Export Structure as PDF 1.4…")
                .text("file.export_svg", "Export Structure as SVG…")
                .text("file.export_png", "Export Structure as 600-DPI PNG…")
                .separator()
                .text("file.import_bruker", "Import Bruker 1D Folder…")
                .text("file.import_bruker_file", "Import Zipped Bruker Data / File…")
                .build()?;

            let edit_menu = SubmenuBuilder::new(app, "Edit")
                .undo()
                .redo()
                .separator()
                .cut()
                .copy()
                .paste()
                .select_all()
                .separator()
                .text("edit.copy_universal", "Copy Vector (Universal Mac PDF 1.4)")
                .text("edit.copy_office", "Copy Vector (MS Office SVG-First)")
                .text("edit.copy_smiles", "Copy Canonical SMILES")
                .text("edit.copy_inchikey", "Copy InChIKey")
                .build()?;

            let mi_mode_draw = MenuItemBuilder::with_id("view.mode_draw", "Draw Mode")
                .accelerator("CmdOrCtrl+1")
                .build(app)?;
            let mi_mode_spectra = MenuItemBuilder::with_id("view.mode_spectra", "Spectra Mode")
                .accelerator("CmdOrCtrl+2")
                .build(app)?;
            let mi_mode_assign = MenuItemBuilder::with_id("view.mode_assign", "Assign Mode")
                .accelerator("CmdOrCtrl+3")
                .build(app)?;
            let mi_zoom_in = MenuItemBuilder::with_id("view.zoom_in", "Zoom In")
                .accelerator("CmdOrCtrl+=")
                .build(app)?;
            let mi_zoom_out = MenuItemBuilder::with_id("view.zoom_out", "Zoom Out")
                .accelerator("CmdOrCtrl+-")
                .build(app)?;
            let mi_fit_window = MenuItemBuilder::with_id("view.zoom_fit", "Fit to Window")
                .accelerator("CmdOrCtrl+0")
                .build(app)?;
            let mi_actual_size = MenuItemBuilder::with_id("view.zoom_100", "Actual Size")
                .accelerator("Alt+CmdOrCtrl+0")
                .build(app)?;
            let mi_toggle_ai = MenuItemBuilder::with_id("view.toggle_ai", "AI Assistant & MCP…")
                .accelerator("Shift+CmdOrCtrl+I")
                .build(app)?;

            let view_menu = SubmenuBuilder::new(app, "View")
                .item(&mi_mode_draw)
                .item(&mi_mode_spectra)
                .item(&mi_mode_assign)
                .separator()
                .item(&mi_zoom_in)
                .item(&mi_zoom_out)
                .item(&mi_fit_window)
                .item(&mi_actual_size)
                .separator()
                .text("view.print_preview", "Toggle Print Preview Lock")
                .text("view.toggle_theme", "Toggle Dark / Light Appearance")
                .separator()
                .item(&mi_toggle_ai)
                .build()?;

            let mi_guide_book =
                MenuItemBuilder::with_id("help.guide_book", "BondSmith Guide Book")
                    .accelerator("Shift+CmdOrCtrl+/")
                    .build(app)?;

            let help_menu = SubmenuBuilder::new(app, "Help")
                .item(&mi_guide_book)
                .separator()
                .text("help.toggle_ai", "AI Assistant & MCP…")
                .text("help.check_updates", "Check for Updates…")
                .build()?;

            let menu = MenuBuilder::new(app)
                .items(&[&app_menu, &file_menu, &edit_menu, &view_menu, &help_menu])
                .build()?;
            app.set_menu(menu)?;

            app.on_menu_event(|app_handle, event| {
                let id = event.id().as_ref();
                if id == QUIT_MENU_ID {
                    // Same path as the window's close button, so the frontend can ask to save.
                    match app_handle.get_webview_window("main") {
                        Some(window) => {
                            // A minimized window would hide the prompt.
                            if window.is_minimized().unwrap_or(false) {
                                let _ = window.unminimize();
                            }
                            let _ = window.close();
                        }
                        None => app_handle.exit(0),
                    }
                    return;
                }
                let _ = match id {
                    "app.check_updates" | "help.check_updates" => {
                        app_handle.emit("bondsmith://menu-check-updates", id)
                    }
                    "view.toggle_ai" | "help.toggle_ai" => {
                        app_handle.emit("bondsmith://menu-toggle-ai", id)
                    }
                    _ => app_handle.emit("bondsmith://menu-action", id),
                };
            });

            // Guarded macOS < 26 WKWebView 120Hz ProMotion unlock (no-op on macOS >= 26, MAS, or non-macOS)
            if let Some(window) = app.get_webview_window("main") {
                let status = macos_promotion::enable_macos_promotion_120hz(window.as_ref());
                if let Some(desktop_state) = app.try_state::<DesktopState>()
                    && let Ok(mut guard) = desktop_state.promotion_status.lock()
                {
                    *guard = status;
                }
            }

            // Warm libchem_rdkit on a background worker AFTER window setup (never blocks first paint),
            // so live SMILES / InChIKey are ready by the user's first structure edit.
            let _rdkit_warmup = std::thread::Builder::new()
                .name("chem-rdkit-init".into())
                .spawn(|| {
                    if let Err(e) = chem_rdkit_bridge::bridge() {
                        eprintln!("[bondsmith] RDKit bridge init warning: {e}");
                    }
                });

            if smoke_exit {
                let setup_ms = launched_at.elapsed().as_secs_f64() * 1000.0;
                println!("BONDSMITH_SETUP_READY_MS={setup_ms:.2}");
                let handle = app.handle().clone();
                std::thread::spawn(move || {
                    std::thread::sleep(Duration::from_millis(600));
                    handle.exit(0);
                });
            }

            // Clear Linux 3-second crash sentinel once the window survives cleanly
            std::thread::spawn(move || {
                std::thread::sleep(Duration::from_secs(CRASH_SENTINEL_WINDOW_SECS));
                linux_guard::mark_launch_healthy(effective_gpu_mode);
            });

            Ok(())
        })
        .invoke_handler(tauri::generate_handler![
            commands::get_runtime_status,
            commands::app_consume_pending_open_paths,
            commands::draw_get_scene_binary,
            commands::draw_set_style,
            commands::draw_load_smiles,
            commands::draw_insert_smiles,
            commands::draw_smart_paste,
            commands::draw_import_file,
            commands::draw_apply_action,
            commands::draw_apply_edit,
            commands::draw_preview_edit,
            commands::draw_refresh_properties,
            commands::draw_validate_structure,
            commands::draw_apply_lint_fix,
            commands::clipboard_copy,
            commands::document_save,
            commands::document_open,
            commands::document_is_dirty,
            commands::document_mark_clean,
            commands::export_structure_with_options,
            commands::export_open_in_figsmith,
            commands::list_dev_bmrb_fixtures,
            commands::open_bruker_1d,
            commands::spectra_update_recipe,
            commands::spectra_auto_phase,
            commands::spectra_analyze_multiplets,
            commands::spectra_exclude_impurities,
            commands::spectra_get_multiplets,
            commands::spectra_add_integral_region,
            commands::spectra_delete_multiplet,
            commands::spectra_calibrate_integral,
            commands::spectra_update_integral_bias,
            commands::spectra_classify_multiplet_from_peaks,
            commands::spectra_toggle_signal_peak,
            commands::spectra_signals_from_fit,
            commands::spectra_suggest_signal_peaks,
            commands::spectra_get_study_1d_traces,
            commands::spectra_copy_to_compound,
            commands::spectra_move,
            commands::spectra_remove,
            commands::spectra_set_open_options,
            commands::spectra_move_between_files,
            commands::study_files,
            commands::study_files_reorder,
            commands::study_file_new,
            commands::study_file_select,
            commands::study_file_close,
            commands::spectra_save_view_figure,
            commands::spectra_pick_peaks_in_region,
            commands::spectra_set_linear_prediction,
            commands::spectra_scan_nmr_path,
            commands::spectra_open_detected_nmr,
            commands::spectra_draft_experimental,
            commands::spectra_export_figure,
            commands::assign_list_links,
            commands::assign_create_link,
            commands::assign_delete_link,
            commands::drag_phase_frame,
            commands::study_state,
            commands::study_new_empty,
            commands::study_save_compound,
            commands::compound_new,
            commands::compound_select,
            commands::compound_rename,
            commands::compound_duplicate,
            commands::compound_delete,
            dialogs::study_save_dialog,
            dialogs::study_save_compound_dialog,
            dialogs::study_open_dialog,
            dialogs::export_structure_dialog,
            dialogs::spectra_pick_bruker_folder,
            commands::spectra_import_path,
            commands::draw_get_scene_json,
            commands::scheme_align,
            commands::scheme_copy_selection,
            commands::scheme_insert_template,
            commands::scheme_list_templates,
            ai_bridge::ai_detect_providers,
            ai_bridge::ai_save_settings,
            ai_bridge::ai_chat,
            ai_bridge::ai_chat_stream,
            ai_bridge::ai_chat_cancel,
            ai_bridge::ai_list_models,
            ai_bridge::ai_test_connection,
            ai_bridge::ai_update_selection,
            ai_bridge::ai_compact_handoff,
            ai_bridge::ai_launch_cli_login,
            ai_bridge::mcp_get_hub_info,
            ai_bridge::mcp_install_client_config,
            ai_bridge::mcp_toggle_live_bridge,
            updater::app_check_update,
            updater::app_install_signed_update,
            updater::app_download_and_open_update,
            updater::app_open_releases_page,
            updater::app_open_guide_book,
            commands::chem_search_names,
            commands::chem_resolve_name,
            commands::chem_structure_to_name,
            commands::chem_list_templates,
            commands::chem_insert_quick,
            commands::chem_compute_descriptors,
            commands::chem_simulate_isotope,
            commands::chem_compute_stoichiometry,
            commands::chem_generate_conformer_3d,
            dialogs::chem_export_xyz_dialog,
            dialogs::chem_export_format_dialog,
            commands::chem_copy_format_text,
            commands::nmr_predict_shifts,
            commands::nmr_auto_assign,
            dialogs::spectra_open_multi_vendor_dialog,
            dialogs::spectra_load_overlay_dialog,
            dialogs::spectra_pick_files_dialog,
            dialogs::spectra_pick_2d_dialog,
            dialogs::spectra_pick_2d_file_dialog,
            dialogs::spectra_pick_mzml_dialog,
            dialogs::spectra_pick_batch_folder_dialog,
            dialogs::export_pick_save_path_dialog,
            commands::study_open_lab_example,
            // v0.5–v1.0 standalone engines (25 commands)
            v05_commands::nmr_load_2d_spectrum,
            v05_commands::nmr_process_2d_spectrum,
            v05_commands::nmr_set_2d_linear_prediction,
            v05_commands::nmr_render_2d_frame_nmr2,
            v05_commands::nmr_pick_2d_peaks,
            v05_commands::nmr_clear_2d_peaks,
            v05_commands::nmr_2d_peak_at,
            v05_commands::nmr_set_2d_markers,
            v05_commands::nmr_auto_assign_2d,
            v05_commands::nmr_export_2d_figure,
            v05_commands::nmr_deconvolve_region,
            v05_commands::nmr_detect_impurities,
            v05_commands::nmr_compute_qnmr,
            v05_commands::nmr_fit_pseudo2d,
            v05_commands::nmr_batch_process_folder,
            v05_commands::ms_load_mzml,
            v05_commands::ms_extract_eic,
            v05_commands::ms_match_hrms_envelope,
            v05_commands::chem_generate_etkdg_ensemble,
            v05_commands::chem_measure_3d_geometry,
            v05_commands::chem_build_helm_biopolymer,
            v05_commands::chem_check_mechanism_step,
            v05_commands::chem_render_tlc_svg,
            v05_commands::chem_export_chemfig,
            v05_commands::chem_export_nmredata,
            v05_commands::chem_import_nmredata,
            v05_commands::chem_compile_si_pdf,
            v05_commands::chem_export_si_docx,
            v05_commands::ai_rank_regioisomers_case,
            // v0.5–v1.0 EngineCore backend wrappers (13 commands)
            commands::nmr_add_manual_peak,
            commands::nmr_delete_manual_peak,
            commands::nmr_edit_multiplet,
            commands::nmr_merge_multiplets,
            commands::nmr_delete_multiplets,
            commands::nmr_delete_multiplet_line,
            commands::nmr_delete_peaks_in_region,
            commands::nmr_split_multiplet,
            commands::nmr_update_processing_params,
            commands::set_layout_annotation_options,
            commands::write_autosave_snapshot,
            commands::check_autosave_recovery,
            commands::restore_autosave_recovery,
            commands::discard_autosave_recovery,
            commands::reorder_compounds,
            commands::list_compound_spectra,
            commands::select_compound_spectrum,
            // v1.1 engines (8 commands: DFT-GIAO, 3D forward NMR, Adductomics, 25-gate CASE)
            v11_commands::nmr_generate_dft_deck,
            v11_commands::nmr_save_dft_deck_file,
            v11_commands::nmr_parse_dft_boltzmann,
            v11_commands::nmr_score_dp4_plus,
            v11_commands::nmr_predict_3d_forward,
            v11_commands::ms_build_covalent_adduct,
            v11_commands::ms_screen_mzml_adducts,
            v11_commands::ai_verify_structure_25_gates,
            // v1.2 capabilities, organic drawing, CLI, Reviewer #2 Audit & manuscript sync
            commands::get_runtime_capabilities,
            commands::draw_flip_chair,
            commands::draw_auto_abbreviate,
            commands::draw_diff_reaction_step,
            commands::scheme_group,
            commands::scheme_ungroup,
            commands::nmr_exec_cli,
            commands::study_run_pre_submission_audit,
            commands::chem_patch_docx_in_place,
            commands::chem_export_overleaf_compounds_sty,
            commands::study_renumber_compounds_atomic,
            commands::study_set_characterization,
            commands::spectra_set_view_state,
            // v1.3 open chemistry lookup, verified ORD deposit, certified chiral %ee & 3D PDA homogeneity
            v13_commands::lookup_get_status,
            v13_commands::lookup_blur_reaction_preview,
            v13_commands::lookup_reaction_precedents,
            v13_commands::lookup_compound_novelty,
            v13_commands::lookup_reference_nmr,
            v13_commands::lookup_export_verified_ord,
            v13_commands::ms_analyze_chiral_certified,
            v13_commands::ms_analyze_pda_homogeneity,
        ])
        .build(tauri::generate_context!())
        .expect("error while building BondSmith Tauri application")
        .run(move |app_handle, event| {
            match event {
                #[cfg(any(target_os = "macos", target_os = "ios"))]
                RunEvent::Opened { urls } => {
                    let paths: Vec<String> = urls
                        .iter()
                        .filter_map(|u| {
                            u.to_file_path()
                                .ok()
                                .map(|p| p.to_string_lossy().into_owned())
                                .or_else(|| normalize_open_path(u.as_str()))
                        })
                        .collect();
                    if !paths.is_empty() {
                        if let Some(state) = app_handle.try_state::<DesktopState>()
                            && let Ok(mut pending) = state.pending_open_paths.lock()
                        {
                            pending.extend(paths.iter().cloned());
                        }
                        let _ = app_handle.emit(OPEN_FILES_EVENT, paths);
                    }
                }
                RunEvent::Exit => {
                    // Materialize any delayed OS clipboard formats (Windows WM_RENDERALLFORMATS)
                    // before process termination.
                    chem_clipboard::flush_clipboard();
                    // Stop the Live MCP Bridge, clean up extracted Bruker temp dirs, and clear Linux
                    // crash sentinel on clean exit.
                    linux_guard::mark_launch_healthy(effective_gpu_mode);
                    if let Some(state) = app_handle.try_state::<DesktopState>() {
                        let server = state
                            .live_bridge
                            .lock()
                            .ok()
                            .and_then(|mut bridge| bridge.take());
                        if let Some(mut server) = server {
                            server.stop();
                        }
                        if let Ok(mut engine) = state.engine.lock() {
                            // Discard this clean session's autosave ONLY when no unacknowledged
                            // crash recovery is still pending user Restore/Discard.
                            if engine.autosave_enabled && !engine.is_recovery_pending() {
                                let _ = engine.discard_autosave_recovery();
                            }
                            engine.cleanup_bruker_temp_dirs();
                        }
                    }
                }
                _ => {}
            }
        });
}

#[cfg(test)]
mod tests {
    use super::normalize_open_path_for_os;

    #[test]
    fn bh6_p2_1_normalize_open_path_handles_windows_drive_file_urls() {
        assert_eq!(
            normalize_open_path_for_os("file:///C:/Users/alice/My%20Study.chemz", true).as_deref(),
            Some("C:/Users/alice/My Study.chemz")
        );
        assert_eq!(
            normalize_open_path_for_os("file://localhost/D:/data/sample.chemz", true).as_deref(),
            Some("D:/data/sample.chemz")
        );
        assert_eq!(
            normalize_open_path_for_os("file:///c%3A/temp/test.chemz", true).as_deref(),
            Some("c:/temp/test.chemz")
        );
        assert_eq!(
            normalize_open_path_for_os("file:///Users/alice/My%20Study.chemz", false).as_deref(),
            Some("/Users/alice/My Study.chemz")
        );
        assert_eq!(
            normalize_open_path_for_os("file:///C:/posix/path.chemz", false).as_deref(),
            Some("/C:/posix/path.chemz")
        );
        assert_eq!(normalize_open_path_for_os("--smoke-startup", true), None);
        assert_eq!(normalize_open_path_for_os("   ", true), None);
    }

    #[test]
    fn w5_vfy05_p1_2_exit_flushes_clipboard_and_run_disables_sync_dirty_autosave() {
        // Smoke-check that `flush_clipboard()` is safe to call on every platform.
        chem_clipboard::flush_clipboard();

        let src = include_str!("lib.rs");
        let exit_pos = src
            .find("RunEvent::Exit =>")
            .expect("RunEvent::Exit handler present");
        let exit_body = &src[exit_pos..];
        assert!(
            exit_body.contains("chem_clipboard::flush_clipboard();"),
            "RunEvent::Exit must call chem_clipboard::flush_clipboard()"
        );
        assert!(
            src.contains("engine.set_sync_autosave_on_dirty(false);"),
            "lib.rs::run must set sync_autosave_on_dirty(false)"
        );
    }
}
