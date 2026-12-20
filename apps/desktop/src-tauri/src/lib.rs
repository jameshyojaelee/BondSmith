pub mod backend;
pub mod bruker_import;
pub mod commands;
pub mod dialogs;
pub mod draw_ops;
#[cfg(test)]
mod draw_tests;
pub mod ipc_wire;
pub mod linux_guard;
pub mod macos_promotion;

use std::time::{Duration, Instant};

use tauri::menu::{MenuBuilder, SubmenuBuilder};
use tauri::{Emitter, Manager};

use crate::commands::DesktopState;
use crate::linux_guard::{CRASH_SENTINEL_WINDOW_SECS, LinuxGraphicsGuardReport};

pub fn run(linux_guard: LinuxGraphicsGuardReport, launched_at: Instant) {
    let effective_gpu_mode = linux_guard.effective_mode;
    let state = DesktopState::new(linux_guard);
    let smoke_exit = std::env::args().any(|a| a == "--smoke-startup");

    tauri::Builder::default()
        .manage(state)
        .setup(move |app| {
            // Native OS menu bar (macOS Help fuzzy search + standard shortcuts)
            let app_menu = SubmenuBuilder::new(app, "BondSmith")
                .about(None)
                .separator()
                .services()
                .separator()
                .hide()
                .hide_others()
                .show_all()
                .separator()
                .quit()
                .build()?;

            let file_menu = SubmenuBuilder::new(app, "File")
                .text("file.new_compound", "New Compound  (⌘N)")
                .text("file.new", "New Blank Canvas")
                .separator()
                .text("file.open", "Open Study…  (⌘O)")
                .text("file.save", "Save Study  (⌘S)")
                .text("file.save_as", "Save Study As…  (⇧⌘S)")
                .separator()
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
                .text("edit.copy_universal", "Copy Vector (Universal Mac PDF 1.4)")
                .text("edit.copy_office", "Copy Vector (MS Office SVG-First)")
                .text("edit.copy_smiles", "Copy Canonical SMILES")
                .separator()
                .paste()
                .select_all()
                .build()?;

            let view_menu = SubmenuBuilder::new(app, "View")
                .text("view.mode_draw", "Draw Mode")
                .text("view.mode_spectra", "Spectra Mode")
                .text("view.mode_assign", "Assign Preview")
                .separator()
                .text("view.print_preview", "Toggle Print Preview Lock")
                .text("view.toggle_theme", "Toggle Dark / Light Appearance")
                .build()?;

            let menu = MenuBuilder::new(app)
                .items(&[&app_menu, &file_menu, &edit_menu, &view_menu])
                .build()?;
            app.set_menu(menu)?;

            app.on_menu_event(|app_handle, event| {
                let _ = app_handle.emit("bondsmith://menu-action", event.id().as_ref());
            });

            // Guarded macOS < 26 WKWebView 120Hz ProMotion unlock (no-op on macOS >= 26, MAS, or non-macOS)
            if let Some(window) = app.get_webview_window("main") {
                let status = macos_promotion::enable_macos_promotion_120hz(window.as_ref());
                if let Some(desktop_state) = app.try_state::<DesktopState>() {
                    if let Ok(mut guard) = desktop_state.promotion_status.lock() {
                        *guard = status;
                    }
                }
            }

            // Warm libchem_rdkit on a background worker AFTER window setup (never blocks first paint),
            // so live SMILES / InChIKey are ready by the user's first structure edit.
            let _rdkit_warmup = chem_rdkit_bridge::init_in_background();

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
            commands::draw_get_scene_binary,
            commands::draw_set_style,
            commands::draw_load_smiles,
            commands::draw_apply_action,
            commands::draw_apply_edit,
            commands::draw_preview_edit,
            commands::draw_refresh_properties,
            commands::clipboard_copy,
            commands::document_save,
            commands::document_open,
            commands::list_dev_bmrb_fixtures,
            commands::open_bruker_1d,
            commands::spectra_update_recipe,
            commands::spectra_auto_phase,
            commands::drag_phase_frame,
            commands::study_state,
            commands::compound_new,
            commands::compound_select,
            commands::compound_rename,
            commands::compound_duplicate,
            commands::compound_delete,
            dialogs::study_save_dialog,
            dialogs::study_open_dialog,
            dialogs::export_structure_dialog,
            dialogs::spectra_pick_bruker_folder,
            commands::spectra_import_path,
        ])
        .run(tauri::generate_context!())
        .expect("error while running BondSmith Tauri application");
}
