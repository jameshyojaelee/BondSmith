//! BondSmith studio plugin for the unified OpenScienceInfra iOS/iPadOS host.
//!
//! ```ignore
//! tauri::Builder::default().plugin(tauri_plugin_bondsmith::init())
//! ```
//!
//! The host's capability must also list `"bondsmith:default"`.
//!
//! # Shared engine
//! The engine modules below are the desktop app's own source files, included by path. The iOS
//! studio and the desktop app therefore run the same CAD / NMR code, and `apps/desktop/src-tauri`
//! needs no change. They refer to each other as `crate::backend`, `crate::draw_ops`, … so they
//! must stay at this crate's root, and they may not start using desktop-only modules
//! (`dialogs`, `updater`, `ai_bridge`, `linux_guard`, `macos_promotion`).
//!
//! `cargo fmt` follows these paths and would reformat the desktop files: run `rustfmt` on this
//! crate's own files instead.
//!
//! # What the plugin does not do
//! It never opens a dialog, touches the OS pasteboard or spawns a process. Commands return
//! payloads for `plugin:osi-platform|*` (share sheet, multi-UTI clipboard, handoff) instead.

#[path = "../../../apps/desktop/src-tauri/src/backend.rs"]
pub mod backend;
#[path = "../../../apps/desktop/src-tauri/src/bruker_import.rs"]
pub mod bruker_import;
#[path = "../../../apps/desktop/src-tauri/src/draw_ops.rs"]
pub mod draw_ops;
#[path = "../../../apps/desktop/src-tauri/src/examples.rs"]
pub mod examples;
#[path = "../../../apps/desktop/src-tauri/src/ipc_wire.rs"]
pub mod ipc_wire;
#[path = "../../../apps/desktop/src-tauri/src/multi_spectra_import.rs"]
pub mod multi_spectra_import;
#[path = "../../../apps/desktop/src-tauri/src/scheme_ops.rs"]
pub mod scheme_ops;
#[path = "../../../apps/desktop/src-tauri/src/scheme_templates.rs"]
pub mod scheme_templates;
#[path = "../../../apps/desktop/src-tauri/src/v04_dto.rs"]
pub mod v04_dto;

pub mod ai;
pub mod commands;
pub mod payload;
pub mod state;
pub mod v05_pure;

#[cfg(test)]
mod tests;

use tauri::plugin::{Builder, TauriPlugin};
use tauri::{Listener, Manager, RunEvent, Runtime};

use crate::state::{BondSmithState, StudioPaths};

/// Every command exposed as `plugin:bondsmith|<name>`.
pub const COMMANDS: &[&str] = include!("command_list.rs");

/// Host event after which studios must drop caches and undo snapshots (STUDIO_CONTRACT.md §4).
pub const MEMORY_WARNING_EVENT: &str = "osi:memory-warning";

/// Builds the plugin.
#[must_use]
pub fn init<R: Runtime>() -> TauriPlugin<R> {
    Builder::new("bondsmith")
        .invoke_handler(tauri::generate_handler![
            commands::get_runtime_status,
            commands::draw_get_scene_binary,
            commands::draw_get_scene_json,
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
            commands::scheme_align,
            commands::scheme_copy_selection,
            commands::scheme_insert_template,
            commands::scheme_list_templates,
            commands::clipboard_copy,
            commands::clipboard_serialize_ios,
            commands::export_payload_bytes,
            commands::export_open_in_figsmith,
            commands::export_structure_with_options,
            commands::document_save,
            commands::document_open,
            commands::document_is_dirty,
            commands::document_mark_clean,
            commands::study_state,
            commands::study_open_path,
            commands::study_export_bytes,
            commands::study_open_lab_example,
            commands::compound_new,
            commands::compound_select,
            commands::compound_rename,
            commands::compound_duplicate,
            commands::compound_delete,
            commands::list_dev_bmrb_fixtures,
            commands::open_bruker_1d,
            commands::spectra_import_path,
            commands::spectra_load_overlay_path,
            commands::spectra_update_recipe,
            commands::spectra_auto_phase,
            commands::drag_phase_frame,
            commands::spectra_analyze_multiplets,
            commands::spectra_get_multiplets,
            commands::spectra_add_integral_region,
            commands::spectra_delete_multiplet,
            commands::spectra_calibrate_integral,
            commands::spectra_draft_experimental,
            commands::spectra_export_figure,
            commands::assign_list_links,
            commands::assign_create_link,
            commands::assign_delete_link,
            commands::nmr_predict_shifts,
            commands::nmr_auto_assign,
            commands::nmr_detect_impurities,
            commands::nmr_deconvolve_region,
            commands::chem_search_names,
            commands::chem_resolve_name,
            commands::chem_structure_to_name,
            commands::chem_list_templates,
            commands::chem_insert_quick,
            commands::chem_compute_descriptors,
            commands::chem_simulate_isotope,
            commands::chem_compute_stoichiometry,
            commands::chem_generate_conformer_3d,
            commands::chem_copy_format_text,
            commands::chem_export_chemfig,
            commands::chem_export_nmredata,
            commands::chem_export_si_docx,
            commands::chem_build_helm_biopolymer,
            ai::ai_detect_providers,
            ai::ai_save_settings,
            ai::ai_chat,
            ai::ai_chat_stream,
            ai::ai_chat_cancel,
            ai::ai_list_models,
            ai::ai_test_connection,
            ai::ai_update_selection,
        ])
        .setup(|app, _api| {
            app.manage(BondSmithState::new(StudioPaths::resolve(app)?));

            let handle = app.clone();
            app.listen_any(MEMORY_WARNING_EVENT, move |_| {
                // Off the emitting thread: the engine lock may be held by a long RDKit call.
                let handle = handle.clone();
                tauri::async_runtime::spawn_blocking(move || {
                    if let Ok(mut engine) = handle.state::<BondSmithState>().engine.lock() {
                        state::release_memory(&mut engine);
                    }
                });
            });
            Ok(())
        })
        .on_event(|app, event| {
            if matches!(event, RunEvent::Exit)
                && let Some(state) = app.try_state::<BondSmithState>()
            {
                if let Ok(mut engine) = state.engine.lock() {
                    engine.cleanup_bruker_temp_dirs();
                }
                state.clear_bruker_experiment_grants();
            }
        })
        .build()
}
