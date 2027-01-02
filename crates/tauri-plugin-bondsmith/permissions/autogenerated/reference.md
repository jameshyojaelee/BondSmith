## Default Permission

Grants every `plugin:bondsmith|*` command to the webviews the host capability lists
(`"bondsmith:default"` in the host's `capabilities/default.json`).

#### This default permission set includes the following:

- `allow-get-runtime-status`
- `allow-get-runtime-capabilities`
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
- `allow-draw-flip-chair`
- `allow-draw-auto-abbreviate`
- `allow-draw-diff-reaction-step`
- `allow-scheme-align`
- `allow-scheme-group`
- `allow-scheme-ungroup`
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
- `allow-study-new-empty`
- `allow-study-save-compound`
- `allow-study-open-path`
- `allow-study-export-bytes`
- `allow-study-open-lab-example`
- `allow-study-run-pre-submission-audit`
- `allow-study-renumber-compounds-atomic`
- `allow-study-set-characterization`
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
- `allow-spectra-exclude-impurities`
- `allow-spectra-get-multiplets`
- `allow-spectra-add-integral-region`
- `allow-spectra-delete-multiplet`
- `allow-spectra-calibrate-integral`
- `allow-spectra-update-integral-bias`
- `allow-spectra-classify-multiplet-from-peaks`
- `allow-spectra-toggle-signal-peak`
- `allow-spectra-signals-from-fit`
- `allow-spectra-suggest-signal-peaks`
- `allow-spectra-get-study-1d-traces`
- `allow-spectra-copy-to-compound`
- `allow-spectra-pick-peaks-in-region`
- `allow-study-export-compound-bytes`
- `allow-study-files`
- `allow-study-files-reorder`
- `allow-study-file-new`
- `allow-study-file-select`
- `allow-study-file-close`
- `allow-spectra-set-open-options`
- `allow-nmr-update-processing-params`
- `allow-nmr-edit-multiplet`
- `allow-nmr-merge-multiplets`
- `allow-nmr-delete-multiplets`
- `allow-nmr-delete-multiplet-line`
- `allow-nmr-delete-peaks-in-region`
- `allow-nmr-split-multiplet`
- `allow-list-compound-spectra`
- `allow-reorder-compounds`
- `allow-spectra-move`
- `allow-spectra-remove`
- `allow-spectra-move-between-files`
- `allow-select-compound-spectrum`
- `allow-nmr-add-manual-peak`
- `allow-nmr-delete-manual-peak`
- `allow-spectra-set-linear-prediction`
- `allow-spectra-scan-nmr-path`
- `allow-spectra-open-detected-nmr`
- `allow-spectra-draft-experimental`
- `allow-spectra-export-figure`
- `allow-spectra-set-view-state`
- `allow-nmr-exec-cli`
- `allow-assign-list-links`
- `allow-assign-create-link`
- `allow-assign-delete-link`
- `allow-nmr-predict-shifts`
- `allow-nmr-auto-assign`
- `allow-nmr-detect-impurities`
- `allow-nmr-deconvolve-region`
- `allow-nmr-load-2d-spectrum`
- `allow-nmr-process-2d-spectrum`
- `allow-nmr-set-2d-linear-prediction`
- `allow-nmr-render-2d-frame-nmr2`
- `allow-nmr-pick-2d-peaks`
- `allow-nmr-clear-2d-peaks`
- `allow-nmr-2d-peak-at`
- `allow-nmr-set-2d-markers`
- `allow-nmr-auto-assign-2d`
- `allow-nmr-export-2d-figure`
- `allow-nmr-compute-qnmr`
- `allow-nmr-fit-pseudo2d`
- `allow-ms-load-mzml`
- `allow-ms-extract-eic`
- `allow-ms-match-hrms-envelope`
- `allow-ms-analyze-chiral-certified`
- `allow-ms-analyze-pda-homogeneity`
- `allow-lookup-get-status`
- `allow-lookup-blur-reaction-preview`
- `allow-lookup-reaction-precedents`
- `allow-lookup-compound-novelty`
- `allow-lookup-reference-nmr`
- `allow-lookup-export-verified-ord`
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
- `allow-chem-measure-3d-geometry`
- `allow-chem-check-mechanism-step`
- `allow-chem-render-tlc-svg`
- `allow-chem-export-chemfig`
- `allow-chem-export-nmredata`
- `allow-chem-export-si-docx`
- `allow-chem-compile-si-pdf`
- `allow-chem-patch-docx-in-place`
- `allow-chem-export-overleaf-compounds-sty`
- `allow-chem-build-helm-biopolymer`
- `allow-ai-detect-providers`
- `allow-ai-save-settings`
- `allow-ai-chat`
- `allow-ai-chat-stream`
- `allow-ai-chat-cancel`
- `allow-ai-list-models`
- `allow-ai-test-connection`
- `allow-ai-update-selection`
- `allow-ai-compact-handoff`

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

`bondsmith:allow-ai-compact-handoff`

</td>
<td>

Enables the ai_compact_handoff command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-ai-compact-handoff`

</td>
<td>

Denies the ai_compact_handoff command without any pre-configured scope.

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

`bondsmith:allow-chem-check-mechanism-step`

</td>
<td>

Enables the chem_check_mechanism_step command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-chem-check-mechanism-step`

</td>
<td>

Denies the chem_check_mechanism_step command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-chem-compile-si-pdf`

</td>
<td>

Enables the chem_compile_si_pdf command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-chem-compile-si-pdf`

</td>
<td>

Denies the chem_compile_si_pdf command without any pre-configured scope.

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

`bondsmith:allow-chem-export-overleaf-compounds-sty`

</td>
<td>

Enables the chem_export_overleaf_compounds_sty command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-chem-export-overleaf-compounds-sty`

</td>
<td>

Denies the chem_export_overleaf_compounds_sty command without any pre-configured scope.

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

`bondsmith:allow-chem-measure-3d-geometry`

</td>
<td>

Enables the chem_measure_3d_geometry command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-chem-measure-3d-geometry`

</td>
<td>

Denies the chem_measure_3d_geometry command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-chem-patch-docx-in-place`

</td>
<td>

Enables the chem_patch_docx_in_place command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-chem-patch-docx-in-place`

</td>
<td>

Denies the chem_patch_docx_in_place command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-chem-render-tlc-svg`

</td>
<td>

Enables the chem_render_tlc_svg command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-chem-render-tlc-svg`

</td>
<td>

Denies the chem_render_tlc_svg command without any pre-configured scope.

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

`bondsmith:allow-draw-auto-abbreviate`

</td>
<td>

Enables the draw_auto_abbreviate command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-draw-auto-abbreviate`

</td>
<td>

Denies the draw_auto_abbreviate command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-draw-diff-reaction-step`

</td>
<td>

Enables the draw_diff_reaction_step command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-draw-diff-reaction-step`

</td>
<td>

Denies the draw_diff_reaction_step command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-draw-flip-chair`

</td>
<td>

Enables the draw_flip_chair command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-draw-flip-chair`

</td>
<td>

Denies the draw_flip_chair command without any pre-configured scope.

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

`bondsmith:allow-get-runtime-capabilities`

</td>
<td>

Enables the get_runtime_capabilities command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-get-runtime-capabilities`

</td>
<td>

Denies the get_runtime_capabilities command without any pre-configured scope.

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

`bondsmith:allow-list-compound-spectra`

</td>
<td>

Enables the list_compound_spectra command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-list-compound-spectra`

</td>
<td>

Denies the list_compound_spectra command without any pre-configured scope.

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

`bondsmith:allow-lookup-blur-reaction-preview`

</td>
<td>

Enables the lookup_blur_reaction_preview command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-lookup-blur-reaction-preview`

</td>
<td>

Denies the lookup_blur_reaction_preview command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-lookup-compound-novelty`

</td>
<td>

Enables the lookup_compound_novelty command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-lookup-compound-novelty`

</td>
<td>

Denies the lookup_compound_novelty command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-lookup-export-verified-ord`

</td>
<td>

Enables the lookup_export_verified_ord command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-lookup-export-verified-ord`

</td>
<td>

Denies the lookup_export_verified_ord command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-lookup-get-status`

</td>
<td>

Enables the lookup_get_status command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-lookup-get-status`

</td>
<td>

Denies the lookup_get_status command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-lookup-reaction-precedents`

</td>
<td>

Enables the lookup_reaction_precedents command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-lookup-reaction-precedents`

</td>
<td>

Denies the lookup_reaction_precedents command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-lookup-reference-nmr`

</td>
<td>

Enables the lookup_reference_nmr command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-lookup-reference-nmr`

</td>
<td>

Denies the lookup_reference_nmr command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-ms-analyze-chiral-certified`

</td>
<td>

Enables the ms_analyze_chiral_certified command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-ms-analyze-chiral-certified`

</td>
<td>

Denies the ms_analyze_chiral_certified command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-ms-analyze-pda-homogeneity`

</td>
<td>

Enables the ms_analyze_pda_homogeneity command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-ms-analyze-pda-homogeneity`

</td>
<td>

Denies the ms_analyze_pda_homogeneity command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-ms-extract-eic`

</td>
<td>

Enables the ms_extract_eic command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-ms-extract-eic`

</td>
<td>

Denies the ms_extract_eic command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-ms-load-mzml`

</td>
<td>

Enables the ms_load_mzml command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-ms-load-mzml`

</td>
<td>

Denies the ms_load_mzml command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-ms-match-hrms-envelope`

</td>
<td>

Enables the ms_match_hrms_envelope command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-ms-match-hrms-envelope`

</td>
<td>

Denies the ms_match_hrms_envelope command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-nmr-2d-peak-at`

</td>
<td>

Enables the nmr_2d_peak_at command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-nmr-2d-peak-at`

</td>
<td>

Denies the nmr_2d_peak_at command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-nmr-add-manual-peak`

</td>
<td>

Enables the nmr_add_manual_peak command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-nmr-add-manual-peak`

</td>
<td>

Denies the nmr_add_manual_peak command without any pre-configured scope.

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

`bondsmith:allow-nmr-auto-assign-2d`

</td>
<td>

Enables the nmr_auto_assign_2d command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-nmr-auto-assign-2d`

</td>
<td>

Denies the nmr_auto_assign_2d command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-nmr-clear-2d-peaks`

</td>
<td>

Enables the nmr_clear_2d_peaks command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-nmr-clear-2d-peaks`

</td>
<td>

Denies the nmr_clear_2d_peaks command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-nmr-compute-qnmr`

</td>
<td>

Enables the nmr_compute_qnmr command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-nmr-compute-qnmr`

</td>
<td>

Denies the nmr_compute_qnmr command without any pre-configured scope.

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

`bondsmith:allow-nmr-delete-manual-peak`

</td>
<td>

Enables the nmr_delete_manual_peak command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-nmr-delete-manual-peak`

</td>
<td>

Denies the nmr_delete_manual_peak command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-nmr-delete-multiplet-line`

</td>
<td>

Enables the nmr_delete_multiplet_line command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-nmr-delete-multiplet-line`

</td>
<td>

Denies the nmr_delete_multiplet_line command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-nmr-delete-multiplets`

</td>
<td>

Enables the nmr_delete_multiplets command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-nmr-delete-multiplets`

</td>
<td>

Denies the nmr_delete_multiplets command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-nmr-delete-peaks-in-region`

</td>
<td>

Enables the nmr_delete_peaks_in_region command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-nmr-delete-peaks-in-region`

</td>
<td>

Denies the nmr_delete_peaks_in_region command without any pre-configured scope.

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

`bondsmith:allow-nmr-edit-multiplet`

</td>
<td>

Enables the nmr_edit_multiplet command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-nmr-edit-multiplet`

</td>
<td>

Denies the nmr_edit_multiplet command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-nmr-exec-cli`

</td>
<td>

Enables the nmr_exec_cli command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-nmr-exec-cli`

</td>
<td>

Denies the nmr_exec_cli command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-nmr-export-2d-figure`

</td>
<td>

Enables the nmr_export_2d_figure command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-nmr-export-2d-figure`

</td>
<td>

Denies the nmr_export_2d_figure command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-nmr-fit-pseudo2d`

</td>
<td>

Enables the nmr_fit_pseudo2d command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-nmr-fit-pseudo2d`

</td>
<td>

Denies the nmr_fit_pseudo2d command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-nmr-load-2d-spectrum`

</td>
<td>

Enables the nmr_load_2d_spectrum command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-nmr-load-2d-spectrum`

</td>
<td>

Denies the nmr_load_2d_spectrum command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-nmr-merge-multiplets`

</td>
<td>

Enables the nmr_merge_multiplets command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-nmr-merge-multiplets`

</td>
<td>

Denies the nmr_merge_multiplets command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-nmr-pick-2d-peaks`

</td>
<td>

Enables the nmr_pick_2d_peaks command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-nmr-pick-2d-peaks`

</td>
<td>

Denies the nmr_pick_2d_peaks command without any pre-configured scope.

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

`bondsmith:allow-nmr-process-2d-spectrum`

</td>
<td>

Enables the nmr_process_2d_spectrum command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-nmr-process-2d-spectrum`

</td>
<td>

Denies the nmr_process_2d_spectrum command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-nmr-render-2d-frame-nmr2`

</td>
<td>

Enables the nmr_render_2d_frame_nmr2 command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-nmr-render-2d-frame-nmr2`

</td>
<td>

Denies the nmr_render_2d_frame_nmr2 command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-nmr-set-2d-linear-prediction`

</td>
<td>

Enables the nmr_set_2d_linear_prediction command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-nmr-set-2d-linear-prediction`

</td>
<td>

Denies the nmr_set_2d_linear_prediction command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-nmr-set-2d-markers`

</td>
<td>

Enables the nmr_set_2d_markers command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-nmr-set-2d-markers`

</td>
<td>

Denies the nmr_set_2d_markers command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-nmr-split-multiplet`

</td>
<td>

Enables the nmr_split_multiplet command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-nmr-split-multiplet`

</td>
<td>

Denies the nmr_split_multiplet command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-nmr-update-processing-params`

</td>
<td>

Enables the nmr_update_processing_params command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-nmr-update-processing-params`

</td>
<td>

Denies the nmr_update_processing_params command without any pre-configured scope.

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

`bondsmith:allow-reorder-compounds`

</td>
<td>

Enables the reorder_compounds command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-reorder-compounds`

</td>
<td>

Denies the reorder_compounds command without any pre-configured scope.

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

`bondsmith:allow-scheme-group`

</td>
<td>

Enables the scheme_group command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-scheme-group`

</td>
<td>

Denies the scheme_group command without any pre-configured scope.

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

`bondsmith:allow-scheme-ungroup`

</td>
<td>

Enables the scheme_ungroup command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-scheme-ungroup`

</td>
<td>

Denies the scheme_ungroup command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-select-compound-spectrum`

</td>
<td>

Enables the select_compound_spectrum command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-select-compound-spectrum`

</td>
<td>

Denies the select_compound_spectrum command without any pre-configured scope.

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

`bondsmith:allow-spectra-classify-multiplet-from-peaks`

</td>
<td>

Enables the spectra_classify_multiplet_from_peaks command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-spectra-classify-multiplet-from-peaks`

</td>
<td>

Denies the spectra_classify_multiplet_from_peaks command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-spectra-copy-to-compound`

</td>
<td>

Enables the spectra_copy_to_compound command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-spectra-copy-to-compound`

</td>
<td>

Denies the spectra_copy_to_compound command without any pre-configured scope.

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

`bondsmith:allow-spectra-exclude-impurities`

</td>
<td>

Enables the spectra_exclude_impurities command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-spectra-exclude-impurities`

</td>
<td>

Denies the spectra_exclude_impurities command without any pre-configured scope.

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

`bondsmith:allow-spectra-get-study-1d-traces`

</td>
<td>

Enables the spectra_get_study_1d_traces command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-spectra-get-study-1d-traces`

</td>
<td>

Denies the spectra_get_study_1d_traces command without any pre-configured scope.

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

`bondsmith:allow-spectra-move`

</td>
<td>

Enables the spectra_move command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-spectra-move`

</td>
<td>

Denies the spectra_move command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-spectra-move-between-files`

</td>
<td>

Enables the spectra_move_between_files command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-spectra-move-between-files`

</td>
<td>

Denies the spectra_move_between_files command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-spectra-open-detected-nmr`

</td>
<td>

Enables the spectra_open_detected_nmr command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-spectra-open-detected-nmr`

</td>
<td>

Denies the spectra_open_detected_nmr command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-spectra-pick-peaks-in-region`

</td>
<td>

Enables the spectra_pick_peaks_in_region command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-spectra-pick-peaks-in-region`

</td>
<td>

Denies the spectra_pick_peaks_in_region command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-spectra-remove`

</td>
<td>

Enables the spectra_remove command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-spectra-remove`

</td>
<td>

Denies the spectra_remove command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-spectra-scan-nmr-path`

</td>
<td>

Enables the spectra_scan_nmr_path command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-spectra-scan-nmr-path`

</td>
<td>

Denies the spectra_scan_nmr_path command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-spectra-set-linear-prediction`

</td>
<td>

Enables the spectra_set_linear_prediction command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-spectra-set-linear-prediction`

</td>
<td>

Denies the spectra_set_linear_prediction command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-spectra-set-open-options`

</td>
<td>

Enables the spectra_set_open_options command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-spectra-set-open-options`

</td>
<td>

Denies the spectra_set_open_options command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-spectra-set-view-state`

</td>
<td>

Enables the spectra_set_view_state command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-spectra-set-view-state`

</td>
<td>

Denies the spectra_set_view_state command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-spectra-signals-from-fit`

</td>
<td>

Enables the spectra_signals_from_fit command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-spectra-signals-from-fit`

</td>
<td>

Denies the spectra_signals_from_fit command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-spectra-suggest-signal-peaks`

</td>
<td>

Enables the spectra_suggest_signal_peaks command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-spectra-suggest-signal-peaks`

</td>
<td>

Denies the spectra_suggest_signal_peaks command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-spectra-toggle-signal-peak`

</td>
<td>

Enables the spectra_toggle_signal_peak command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-spectra-toggle-signal-peak`

</td>
<td>

Denies the spectra_toggle_signal_peak command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-spectra-update-integral-bias`

</td>
<td>

Enables the spectra_update_integral_bias command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-spectra-update-integral-bias`

</td>
<td>

Denies the spectra_update_integral_bias command without any pre-configured scope.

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

`bondsmith:allow-study-export-compound-bytes`

</td>
<td>

Enables the study_export_compound_bytes command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-study-export-compound-bytes`

</td>
<td>

Denies the study_export_compound_bytes command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-study-file-close`

</td>
<td>

Enables the study_file_close command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-study-file-close`

</td>
<td>

Denies the study_file_close command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-study-file-new`

</td>
<td>

Enables the study_file_new command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-study-file-new`

</td>
<td>

Denies the study_file_new command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-study-file-select`

</td>
<td>

Enables the study_file_select command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-study-file-select`

</td>
<td>

Denies the study_file_select command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-study-files`

</td>
<td>

Enables the study_files command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-study-files`

</td>
<td>

Denies the study_files command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-study-files-reorder`

</td>
<td>

Enables the study_files_reorder command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-study-files-reorder`

</td>
<td>

Denies the study_files_reorder command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-study-new-empty`

</td>
<td>

Enables the study_new_empty command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-study-new-empty`

</td>
<td>

Denies the study_new_empty command without any pre-configured scope.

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

`bondsmith:allow-study-renumber-compounds-atomic`

</td>
<td>

Enables the study_renumber_compounds_atomic command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-study-renumber-compounds-atomic`

</td>
<td>

Denies the study_renumber_compounds_atomic command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-study-run-pre-submission-audit`

</td>
<td>

Enables the study_run_pre_submission_audit command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-study-run-pre-submission-audit`

</td>
<td>

Denies the study_run_pre_submission_audit command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-study-save-compound`

</td>
<td>

Enables the study_save_compound command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-study-save-compound`

</td>
<td>

Denies the study_save_compound command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:allow-study-set-characterization`

</td>
<td>

Enables the study_set_characterization command without any pre-configured scope.

</td>
</tr>

<tr>
<td>

`bondsmith:deny-study-set-characterization`

</td>
<td>

Denies the study_set_characterization command without any pre-configured scope.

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
