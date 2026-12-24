## Default Permission

Grants every `plugin:bondsmith|*` command to the webviews the host capability lists
(`"bondsmith:default"` in the host's `capabilities/default.json`).

#### This default permission set includes the following:

- `allow-get-runtime-status`
- `allow-draw-get-scene-binary`
- `allow-draw-get-scene-json`
- `allow-draw-set-style`
- `allow-draw-load-smiles`
- `allow-draw-insert-smiles`
- `allow-draw-smart-paste`
- `allow-draw-import-file`
- `allow-draw-apply-action`
- `allow-draw-apply-edit`
- `allow-draw-preview-edit`
- `allow-draw-refresh-properties`
- `allow-draw-validate-structure`
- `allow-draw-apply-lint-fix`
- `allow-scheme-align`
- `allow-scheme-copy-selection`
- `allow-scheme-insert-template`
- `allow-scheme-list-templates`
- `allow-clipboard-copy`
- `allow-clipboard-serialize-ios`
- `allow-export-payload-bytes`
- `allow-export-open-in-figsmith`
- `allow-export-structure-with-options`
- `allow-document-save`
- `allow-document-open`
- `allow-document-is-dirty`
- `allow-document-mark-clean`
- `allow-study-state`
- `allow-study-open-path`
- `allow-study-export-bytes`
- `allow-study-open-lab-example`
- `allow-compound-new`
- `allow-compound-select`
- `allow-compound-rename`
- `allow-compound-duplicate`
- `allow-compound-delete`
- `allow-list-dev-bmrb-fixtures`
- `allow-open-bruker-1d`
- `allow-spectra-import-path`
- `allow-spectra-load-overlay-path`
- `allow-spectra-update-recipe`
- `allow-spectra-auto-phase`
- `allow-drag-phase-frame`
- `allow-spectra-analyze-multiplets`
- `allow-spectra-get-multiplets`
- `allow-spectra-add-integral-region`
- `allow-spectra-delete-multiplet`
- `allow-spectra-calibrate-integral`
- `allow-spectra-draft-experimental`
- `allow-spectra-export-figure`
- `allow-assign-list-links`
- `allow-assign-create-link`
- `allow-assign-delete-link`
- `allow-nmr-predict-shifts`
- `allow-nmr-auto-assign`
- `allow-nmr-detect-impurities`
- `allow-nmr-deconvolve-region`
- `allow-chem-search-names`
- `allow-chem-resolve-name`
- `allow-chem-structure-to-name`
- `allow-chem-list-templates`
- `allow-chem-insert-quick`
- `allow-chem-compute-descriptors`
- `allow-chem-simulate-isotope`
- `allow-chem-compute-stoichiometry`
- `allow-chem-generate-conformer-3d`
- `allow-chem-copy-format-text`
- `allow-chem-export-chemfig`
- `allow-chem-export-nmredata`
- `allow-chem-export-si-docx`
- `allow-chem-build-helm-biopolymer`
- `allow-ai-detect-providers`
- `allow-ai-save-settings`
- `allow-ai-chat`
- `allow-ai-chat-stream`
- `allow-ai-chat-cancel`
- `allow-ai-list-models`
- `allow-ai-test-connection`
- `allow-ai-update-selection`

## Permission Table

<table>
<tr>
<th>Identifier</th>
<th>Description</th>
</tr>


<tr>
<td>

`bondsmith:allow-ai-chat`

</td>
<td>

Enables the ai_chat command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-ai-chat`

</td>
<td>

Denies the ai_chat command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-ai-chat-cancel`

</td>
<td>

Enables the ai_chat_cancel command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-ai-chat-cancel`

</td>
<td>

Denies the ai_chat_cancel command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-ai-chat-stream`

</td>
<td>

Enables the ai_chat_stream command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-ai-chat-stream`

</td>
<td>

Denies the ai_chat_stream command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-ai-detect-providers`

</td>
<td>

Enables the ai_detect_providers command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-ai-detect-providers`

</td>
<td>

Denies the ai_detect_providers command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-ai-list-models`

</td>
<td>

Enables the ai_list_models command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-ai-list-models`

</td>
<td>

Denies the ai_list_models command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-ai-save-settings`

</td>
<td>

Enables the ai_save_settings command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-ai-save-settings`

</td>
<td>

Denies the ai_save_settings command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-ai-test-connection`

</td>
<td>

Enables the ai_test_connection command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-ai-test-connection`

</td>
<td>

Denies the ai_test_connection command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-ai-update-selection`

</td>
<td>

Enables the ai_update_selection command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-ai-update-selection`

</td>
<td>

Denies the ai_update_selection command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-assign-create-link`

</td>
<td>

Enables the assign_create_link command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-assign-create-link`

</td>
<td>

Denies the assign_create_link command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-assign-delete-link`

</td>
<td>

Enables the assign_delete_link command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-assign-delete-link`

</td>
<td>

Denies the assign_delete_link command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-assign-list-links`

</td>
<td>

Enables the assign_list_links command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-assign-list-links`

</td>
<td>

Denies the assign_list_links command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-chem-build-helm-biopolymer`

</td>
<td>

Enables the chem_build_helm_biopolymer command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-chem-build-helm-biopolymer`

</td>
<td>

Denies the chem_build_helm_biopolymer command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-chem-compute-descriptors`

</td>
<td>

Enables the chem_compute_descriptors command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-chem-compute-descriptors`

</td>
<td>

Denies the chem_compute_descriptors command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-chem-compute-stoichiometry`

</td>
<td>

Enables the chem_compute_stoichiometry command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-chem-compute-stoichiometry`

</td>
<td>

Denies the chem_compute_stoichiometry command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-chem-copy-format-text`

</td>
<td>

Enables the chem_copy_format_text command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-chem-copy-format-text`

</td>
<td>

Denies the chem_copy_format_text command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-chem-export-chemfig`

</td>
<td>

Enables the chem_export_chemfig command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-chem-export-chemfig`

</td>
<td>

Denies the chem_export_chemfig command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-chem-export-nmredata`

</td>
<td>

Enables the chem_export_nmredata command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-chem-export-nmredata`

</td>
<td>

Denies the chem_export_nmredata command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-chem-export-si-docx`

</td>
<td>

Enables the chem_export_si_docx command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-chem-export-si-docx`

</td>
<td>

Denies the chem_export_si_docx command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-chem-generate-conformer-3d`

</td>
<td>

Enables the chem_generate_conformer_3d command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-chem-generate-conformer-3d`

</td>
<td>

Denies the chem_generate_conformer_3d command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-chem-insert-quick`

</td>
<td>

Enables the chem_insert_quick command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-chem-insert-quick`

</td>
<td>

Denies the chem_insert_quick command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-chem-list-templates`

</td>
<td>

Enables the chem_list_templates command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-chem-list-templates`

</td>
<td>

Denies the chem_list_templates command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-chem-resolve-name`

</td>
<td>

Enables the chem_resolve_name command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-chem-resolve-name`

</td>
<td>

Denies the chem_resolve_name command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-chem-search-names`

</td>
<td>

Enables the chem_search_names command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-chem-search-names`

</td>
<td>

Denies the chem_search_names command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-chem-simulate-isotope`

</td>
<td>

Enables the chem_simulate_isotope command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-chem-simulate-isotope`

</td>
<td>

Denies the chem_simulate_isotope command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-chem-structure-to-name`

</td>
<td>

Enables the chem_structure_to_name command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-chem-structure-to-name`

</td>
<td>

Denies the chem_structure_to_name command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-clipboard-copy`

</td>
<td>

Enables the clipboard_copy command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-clipboard-copy`

</td>
<td>

Denies the clipboard_copy command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-clipboard-serialize-ios`

</td>
<td>

Enables the clipboard_serialize_ios command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-clipboard-serialize-ios`

</td>
<td>

Denies the clipboard_serialize_ios command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-compound-delete`

</td>
<td>

Enables the compound_delete command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-compound-delete`

</td>
<td>

Denies the compound_delete command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-compound-duplicate`

</td>
<td>

Enables the compound_duplicate command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-compound-duplicate`

</td>
<td>

Denies the compound_duplicate command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-compound-new`

</td>
<td>

Enables the compound_new command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-compound-new`

</td>
<td>

Denies the compound_new command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-compound-rename`

</td>
<td>

Enables the compound_rename command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-compound-rename`

</td>
<td>

Denies the compound_rename command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-compound-select`

</td>
<td>

Enables the compound_select command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-compound-select`

</td>
<td>

Denies the compound_select command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-document-is-dirty`

</td>
<td>

Enables the document_is_dirty command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-document-is-dirty`

</td>
<td>

Denies the document_is_dirty command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-document-mark-clean`

</td>
<td>

Enables the document_mark_clean command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-document-mark-clean`

</td>
<td>

Denies the document_mark_clean command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-document-open`

</td>
<td>

Enables the document_open command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-document-open`

</td>
<td>

Denies the document_open command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-document-save`

</td>
<td>

Enables the document_save command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-document-save`

</td>
<td>

Denies the document_save command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-drag-phase-frame`

</td>
<td>

Enables the drag_phase_frame command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-drag-phase-frame`

</td>
<td>

Denies the drag_phase_frame command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-draw-apply-action`

</td>
<td>

Enables the draw_apply_action command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-draw-apply-action`

</td>
<td>

Denies the draw_apply_action command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-draw-apply-edit`

</td>
<td>

Enables the draw_apply_edit command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-draw-apply-edit`

</td>
<td>

Denies the draw_apply_edit command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-draw-apply-lint-fix`

</td>
<td>

Enables the draw_apply_lint_fix command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-draw-apply-lint-fix`

</td>
<td>

Denies the draw_apply_lint_fix command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-draw-get-scene-binary`

</td>
<td>

Enables the draw_get_scene_binary command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-draw-get-scene-binary`

</td>
<td>

Denies the draw_get_scene_binary command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-draw-get-scene-json`

</td>
<td>

Enables the draw_get_scene_json command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-draw-get-scene-json`

</td>
<td>

Denies the draw_get_scene_json command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-draw-import-file`

</td>
<td>

Enables the draw_import_file command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-draw-import-file`

</td>
<td>

Denies the draw_import_file command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-draw-insert-smiles`

</td>
<td>

Enables the draw_insert_smiles command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-draw-insert-smiles`

</td>
<td>

Denies the draw_insert_smiles command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-draw-load-smiles`

</td>
<td>

Enables the draw_load_smiles command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-draw-load-smiles`

</td>
<td>

Denies the draw_load_smiles command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-draw-preview-edit`

</td>
<td>

Enables the draw_preview_edit command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-draw-preview-edit`

</td>
<td>

Denies the draw_preview_edit command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-draw-refresh-properties`

</td>
<td>

Enables the draw_refresh_properties command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-draw-refresh-properties`

</td>
<td>

Denies the draw_refresh_properties command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-draw-set-style`

</td>
<td>

Enables the draw_set_style command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-draw-set-style`

</td>
<td>

Denies the draw_set_style command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-draw-smart-paste`

</td>
<td>

Enables the draw_smart_paste command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-draw-smart-paste`

</td>
<td>

Denies the draw_smart_paste command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-draw-validate-structure`

</td>
<td>

Enables the draw_validate_structure command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-draw-validate-structure`

</td>
<td>

Denies the draw_validate_structure command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-export-open-in-figsmith`

</td>
<td>

Enables the export_open_in_figsmith command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-export-open-in-figsmith`

</td>
<td>

Denies the export_open_in_figsmith command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-export-payload-bytes`

</td>
<td>

Enables the export_payload_bytes command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-export-payload-bytes`

</td>
<td>

Denies the export_payload_bytes command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-export-structure-with-options`

</td>
<td>

Enables the export_structure_with_options command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-export-structure-with-options`

</td>
<td>

Denies the export_structure_with_options command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-get-runtime-status`

</td>
<td>

Enables the get_runtime_status command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-get-runtime-status`

</td>
<td>

Denies the get_runtime_status command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-list-dev-bmrb-fixtures`

</td>
<td>

Enables the list_dev_bmrb_fixtures command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-list-dev-bmrb-fixtures`

</td>
<td>

Denies the list_dev_bmrb_fixtures command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-nmr-auto-assign`

</td>
<td>

Enables the nmr_auto_assign command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-nmr-auto-assign`

</td>
<td>

Denies the nmr_auto_assign command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-nmr-deconvolve-region`

</td>
<td>

Enables the nmr_deconvolve_region command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-nmr-deconvolve-region`

</td>
<td>

Denies the nmr_deconvolve_region command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-nmr-detect-impurities`

</td>
<td>

Enables the nmr_detect_impurities command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-nmr-detect-impurities`

</td>
<td>

Denies the nmr_detect_impurities command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-nmr-predict-shifts`

</td>
<td>

Enables the nmr_predict_shifts command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-nmr-predict-shifts`

</td>
<td>

Denies the nmr_predict_shifts command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-open-bruker-1d`

</td>
<td>

Enables the open_bruker_1d command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-open-bruker-1d`

</td>
<td>

Denies the open_bruker_1d command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-scheme-align`

</td>
<td>

Enables the scheme_align command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-scheme-align`

</td>
<td>

Denies the scheme_align command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-scheme-copy-selection`

</td>
<td>

Enables the scheme_copy_selection command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-scheme-copy-selection`

</td>
<td>

Denies the scheme_copy_selection command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-scheme-insert-template`

</td>
<td>

Enables the scheme_insert_template command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-scheme-insert-template`

</td>
<td>

Denies the scheme_insert_template command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-scheme-list-templates`

</td>
<td>

Enables the scheme_list_templates command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-scheme-list-templates`

</td>
<td>

Denies the scheme_list_templates command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-spectra-add-integral-region`

</td>
<td>

Enables the spectra_add_integral_region command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-spectra-add-integral-region`

</td>
<td>

Denies the spectra_add_integral_region command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-spectra-analyze-multiplets`

</td>
<td>

Enables the spectra_analyze_multiplets command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-spectra-analyze-multiplets`

</td>
<td>

Denies the spectra_analyze_multiplets command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-spectra-auto-phase`

</td>
<td>

Enables the spectra_auto_phase command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-spectra-auto-phase`

</td>
<td>

Denies the spectra_auto_phase command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-spectra-calibrate-integral`

</td>
<td>

Enables the spectra_calibrate_integral command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-spectra-calibrate-integral`

</td>
<td>

Denies the spectra_calibrate_integral command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-spectra-delete-multiplet`

</td>
<td>

Enables the spectra_delete_multiplet command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-spectra-delete-multiplet`

</td>
<td>

Denies the spectra_delete_multiplet command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-spectra-draft-experimental`

</td>
<td>

Enables the spectra_draft_experimental command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-spectra-draft-experimental`

</td>
<td>

Denies the spectra_draft_experimental command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-spectra-export-figure`

</td>
<td>

Enables the spectra_export_figure command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-spectra-export-figure`

</td>
<td>

Denies the spectra_export_figure command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-spectra-get-multiplets`

</td>
<td>

Enables the spectra_get_multiplets command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-spectra-get-multiplets`

</td>
<td>

Denies the spectra_get_multiplets command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-spectra-import-path`

</td>
<td>

Enables the spectra_import_path command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-spectra-import-path`

</td>
<td>

Denies the spectra_import_path command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-spectra-load-overlay-path`

</td>
<td>

Enables the spectra_load_overlay_path command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-spectra-load-overlay-path`

</td>
<td>

Denies the spectra_load_overlay_path command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-spectra-update-recipe`

</td>
<td>

Enables the spectra_update_recipe command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-spectra-update-recipe`

</td>
<td>

Denies the spectra_update_recipe command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-study-export-bytes`

</td>
<td>

Enables the study_export_bytes command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-study-export-bytes`

</td>
<td>

Denies the study_export_bytes command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-study-open-lab-example`

</td>
<td>

Enables the study_open_lab_example command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-study-open-lab-example`

</td>
<td>

Denies the study_open_lab_example command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-study-open-path`

</td>
<td>

Enables the study_open_path command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-study-open-path`

</td>
<td>

Denies the study_open_path command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-study-state`

</td>
<td>

Enables the study_state command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-study-state`

</td>
<td>

Denies the study_state command without any pre-configured scope.

</td>
</tr>
</table>
