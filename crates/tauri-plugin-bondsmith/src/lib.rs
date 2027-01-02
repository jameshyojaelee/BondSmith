//! BondSmith studio plugin for the unified OpenScienceInfra iOS/iPadOS host.
//!
//! ```ignore
//! tauri::Builder::default().plugin(tauri_plugin_bondsmith::init())
//! ```
//!
//! The host's capability must also list `"bondsmith:default"`.
//!
//! # Shared engine
//! Imports [`bondsmith_engine`] directly via Cargo dependency (zero cross-crate `#[path]`
//! splices) so Desktop, iOS plugin, CLI, and WASM execute the exact same chemistry CAD, 1D/2D NMR,
//! `.mzML`, audit, and export code.
//!
//! # What the plugin does not do
//! It never opens a dialog, touches the OS pasteboard or spawns a process. Commands return
//! payloads for `plugin:osi-platform|*` (share sheet, multi-UTI clipboard including native
//! `CDX`/`CDXML`, handoff) instead.

pub use bondsmith_engine::{
    RuntimeCapabilities, backend, bruker_import, capabilities, draw_ops, examples, ipc_wire,
    multi_spectra_import, organic_ops, payload, scheme_ops, scheme_templates, snapshots,
    superatoms, v04_dto, v05_dto, v05_engine, v12_ops, v13_ops,
};

pub mod ai;
pub mod commands;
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
            commands::get_runtime_capabilities,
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
            commands::draw_flip_chair,
            commands::draw_auto_abbreviate,
            commands::draw_diff_reaction_step,
            commands::scheme_align,
            commands::scheme_group,
            commands::scheme_ungroup,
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
            commands::study_new_empty,
            commands::study_save_compound,
            commands::study_open_path,
            commands::study_export_bytes,
            commands::study_open_lab_example,
            commands::study_run_pre_submission_audit,
            commands::study_renumber_compounds_atomic,
            commands::study_set_characterization,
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
            commands::spectra_pick_peaks_in_region,
            commands::study_export_compound_bytes,
            commands::study_files,
            commands::study_files_reorder,
            commands::study_file_new,
            commands::study_file_select,
            commands::study_file_close,
            commands::spectra_set_open_options,
            commands::nmr_update_processing_params,
            commands::nmr_edit_multiplet,
            commands::nmr_merge_multiplets,
            commands::nmr_delete_multiplets,
            commands::nmr_delete_multiplet_line,
            commands::nmr_delete_peaks_in_region,
            commands::nmr_split_multiplet,
            commands::list_compound_spectra,
            commands::reorder_compounds,
            commands::spectra_move,
            commands::spectra_remove,
            commands::spectra_move_between_files,
            commands::select_compound_spectrum,
            commands::nmr_add_manual_peak,
            commands::nmr_delete_manual_peak,
            commands::spectra_set_linear_prediction,
            commands::spectra_scan_nmr_path,
            commands::spectra_open_detected_nmr,
            commands::spectra_draft_experimental,
            commands::spectra_export_figure,
            commands::spectra_set_view_state,
            commands::nmr_exec_cli,
            commands::assign_list_links,
            commands::assign_create_link,
            commands::assign_delete_link,
            commands::nmr_predict_shifts,
            commands::nmr_auto_assign,
            commands::nmr_detect_impurities,
            commands::nmr_deconvolve_region,
            commands::nmr_load_2d_spectrum,
            commands::nmr_process_2d_spectrum,
            commands::nmr_set_2d_linear_prediction,
            commands::nmr_render_2d_frame_nmr2,
            commands::nmr_pick_2d_peaks,
            commands::nmr_clear_2d_peaks,
            commands::nmr_2d_peak_at,
            commands::nmr_set_2d_markers,
            commands::nmr_auto_assign_2d,
            commands::nmr_export_2d_figure,
            commands::nmr_compute_qnmr,
            commands::nmr_fit_pseudo2d,
            commands::ms_load_mzml,
            commands::ms_extract_eic,
            commands::ms_match_hrms_envelope,
            commands::ms_analyze_chiral_certified,
            commands::ms_analyze_pda_homogeneity,
            commands::lookup_get_status,
            commands::lookup_blur_reaction_preview,
            commands::lookup_reaction_precedents,
            commands::lookup_compound_novelty,
            commands::lookup_reference_nmr,
            commands::lookup_export_verified_ord,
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
            commands::chem_measure_3d_geometry,
            commands::chem_check_mechanism_step,
            commands::chem_render_tlc_svg,
            commands::chem_export_chemfig,
            commands::chem_export_nmredata,
            commands::chem_export_si_docx,
            commands::chem_compile_si_pdf,
            commands::chem_patch_docx_in_place,
            commands::chem_export_overleaf_compounds_sty,
            commands::chem_build_helm_biopolymer,
            ai::ai_detect_providers,
            ai::ai_save_settings,
            ai::ai_chat,
            ai::ai_chat_stream,
            ai::ai_chat_cancel,
            ai::ai_list_models,
            ai::ai_test_connection,
            ai::ai_update_selection,
            ai::ai_compact_handoff,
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
