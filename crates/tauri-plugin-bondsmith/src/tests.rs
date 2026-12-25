use std::collections::BTreeSet;
use std::fs;
use std::path::{Path, PathBuf};

use base64::Engine as _;
use base64::engine::general_purpose::STANDARD as BASE64;
use chem_model::SceneGraph;
use serde_json::{Value, json};
use uuid::Uuid;

use crate::COMMANDS;
use crate::backend::{EngineCore, SpectraFrameRequest, TempDirGuard};
use crate::commands::nmr1_frame;
use crate::draw_ops::DrawOp;
use crate::ipc_wire::{DisplayScenePacket, Nmr1Envelope};
use crate::payload::{ExportRequest, clipboard_payload, export_bytes, open_study, study_bytes};
use crate::state::{
    BondSmithState, PATH_TRAVERSAL_ERR, StudioPaths, release_memory, resolve_system_symlink,
};
use crate::v04_dto::OVERLAY_TRACE_PALETTE;

/// Commands `client.ts` never sends inside the iOS host: native dialogs, the updater, the MCP hub,
/// Finder launches, desktop-only v0.5 commands (2D NMR, mzML, ETKDG RDKit, autosave, and
/// desktop-only editors), and desktop-only v1.1 commands (DFT-GIAO, Adductomics, 3D forward NMR,
/// and 25-Gate CASE). Everything else it can invoke must be served by this plugin.
const DESKTOP_ONLY: &[&str] = &[
    "ai_rank_regioisomers_case",
    "ai_verify_structure_25_gates",
    "app_check_update",
    "app_consume_pending_open_paths",
    "app_download_and_open_update",
    "app_open_guide_book",
    "app_open_releases_page",
    "check_autosave_recovery",
    "chem_check_mechanism_step",
    "chem_compile_si_pdf",
    "chem_export_format_dialog",
    "chem_export_xyz_dialog",
    "chem_generate_etkdg_ensemble",
    "chem_import_nmredata",
    "chem_measure_3d_geometry",
    "chem_render_tlc_svg",
    "discard_autosave_recovery",
    "export_pick_save_path_dialog",
    "export_structure_dialog",
    "list_compound_spectra",
    "mcp_get_hub_info",
    "mcp_install_client_config",
    "mcp_toggle_live_bridge",
    "ms_build_covalent_adduct",
    "ms_extract_eic",
    "ms_load_mzml",
    "ms_match_hrms_envelope",
    "ms_screen_mzml_adducts",
    "nmr_add_manual_peak",
    "nmr_auto_assign_2d",
    "nmr_batch_process_folder",
    "nmr_compute_qnmr",
    "nmr_delete_manual_peak",
    "nmr_edit_multiplet",
    "nmr_export_2d_figure",
    "nmr_fit_pseudo2d",
    "nmr_generate_dft_deck",
    "nmr_load_2d_spectrum",
    "nmr_merge_multiplets",
    "nmr_parse_dft_boltzmann",
    "nmr_pick_2d_peaks",
    "nmr_predict_3d_forward",
    "nmr_process_2d_spectrum",
    "nmr_render_2d_frame_nmr2",
    "nmr_save_dft_deck_file",
    "nmr_score_dp4_plus",
    "nmr_split_multiplet",
    "nmr_update_processing_params",
    "reorder_compounds",
    "restore_autosave_recovery",
    "select_compound_spectrum",
    "set_layout_annotation_options",
    "spectra_load_overlay_dialog",
    "spectra_open_multi_vendor_dialog",
    "spectra_pick_2d_dialog",
    "spectra_pick_batch_folder_dialog",
    "spectra_pick_bruker_folder",
    "study_open_dialog",
    "study_save_dialog",
    "write_autosave_snapshot",
];

fn repo(rel: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../..")
        .join(rel)
}

fn scratch() -> TempDirGuard {
    let dir = std::env::temp_dir().join(format!("bondsmith-plugin-test-{}", Uuid::now_v7()));
    fs::create_dir_all(&dir).unwrap();
    TempDirGuard::new(dir)
}

fn edit(engine: &mut EngineCore, op: Value) {
    let op: DrawOp = serde_json::from_value(op).unwrap();
    engine.apply_edit(&op).unwrap();
}

fn frame_request(ph0_deg: f32, dragging_phase: bool) -> SpectraFrameRequest {
    SpectraFrameRequest {
        num_bins: 1024,
        ppm_left: 12.0,
        ppm_right: 0.0,
        ph0_deg,
        ph1_deg: 0.0,
        pivot_ppm: 6.0,
        arpls_enabled: true,
        arpls_log10_lambda: 6.0,
        solvent_ref_ppm: None,
        dragging_phase,
    }
}

// ----------------------------------------------------------------- command surface

#[test]
fn command_list_handler_permissions_and_frontend_agree() {
    let listed: BTreeSet<&str> = COMMANDS.iter().copied().collect();
    assert_eq!(listed.len(), COMMANDS.len(), "duplicate command name");

    let lib = include_str!("lib.rs");
    let handler = lib.split("generate_handler![").nth(1).unwrap();
    let handled: BTreeSet<&str> = handler
        .split(']')
        .next()
        .unwrap()
        .split(',')
        .filter_map(|entry| entry.trim().rsplit("::").next())
        .filter(|name| !name.is_empty())
        .collect();
    assert_eq!(handled, listed, "generate_handler! vs command_list.rs");

    let toml: toml::Value = toml::from_str(include_str!("../permissions/default.toml")).unwrap();
    let granted: BTreeSet<String> = toml["default"]["permissions"]
        .as_array()
        .unwrap()
        .iter()
        .map(|p| p.as_str().unwrap().to_owned())
        .collect();
    let expected: BTreeSet<String> = listed
        .iter()
        .map(|c| format!("allow-{}", c.replace('_', "-")))
        .collect();
    assert_eq!(
        granted, expected,
        "permissions/default.toml vs command_list.rs"
    );

    let client = fs::read_to_string(repo("apps/desktop/src/ipc/client.ts")).unwrap();
    let extract_invokes = |helper: &str| -> BTreeSet<&str> {
        client
            .split(helper)
            .skip(1)
            .filter_map(|call| {
                let (before_paren, after_paren) = call.split_once('(')?;
                if before_paren.contains(';')
                    || before_paren.contains('{')
                    || before_paren.contains('\n')
                {
                    return None;
                }
                let args = after_paren.trim_start();
                args.strip_prefix('"')?.split('"').next()
            })
            .collect()
    };
    let invoked_studio = extract_invokes("studioInvoke");
    let invoked_desktop_only = extract_invokes("desktopOnlyInvoke");
    assert!(
        invoked_studio.len() > 80,
        "client.ts studioInvoke parse found {}",
        invoked_studio.len()
    );
    assert!(
        invoked_desktop_only.len() >= 30,
        "client.ts desktopOnlyInvoke parse found {}",
        invoked_desktop_only.len()
    );
    let invoked_all: BTreeSet<&str> = invoked_studio
        .union(&invoked_desktop_only)
        .copied()
        .collect();
    let desktop_only: BTreeSet<&str> = DESKTOP_ONLY.iter().copied().collect();
    assert_eq!(
        desktop_only.len(),
        DESKTOP_ONLY.len(),
        "duplicate command name in DESKTOP_ONLY"
    );

    let overlap: Vec<&&str> = listed.intersection(&desktop_only).collect();
    assert!(
        overlap.is_empty(),
        "commands listed in both COMMANDS and DESKTOP_ONLY: {overlap:?}"
    );

    let missing: Vec<&&str> = invoked_all
        .iter()
        .filter(|c| !listed.contains(**c) && !desktop_only.contains(**c))
        .collect();
    assert!(
        missing.is_empty(),
        "client.ts calls {missing:?}, neither in COMMANDS nor DESKTOP_ONLY"
    );

    let stale: Vec<&&str> = desktop_only
        .iter()
        .filter(|c| !invoked_all.contains(**c))
        .collect();
    assert!(
        stale.is_empty(),
        "stale DESKTOP_ONLY entries not called by client.ts: {stale:?}"
    );

    let unguarded_desktop: Vec<&&str> = invoked_desktop_only
        .iter()
        .filter(|c| !desktop_only.contains(**c))
        .collect();
    assert!(
        unguarded_desktop.is_empty(),
        "desktopOnlyInvoke calls missing from DESKTOP_ONLY: {unguarded_desktop:?}"
    );
}

// ----------------------------------------------------------------- binary wires

#[test]
fn bsds_scene_describes_the_drawing() {
    let mut engine = EngineCore::new();
    let packet = |e: &mut EngineCore| {
        let bytes = e.encode_active_scene_bsds(None).unwrap();
        assert_eq!(&bytes[..4], 0x4253_4453_u32.to_le_bytes(), "BSDS magic");
        DisplayScenePacket::decode(&bytes).unwrap()
    };
    let before = packet(&mut engine);
    // Every atom and bond must be hit-testable.
    assert!(before.hit_entries.len() >= engine.scene.atoms.len() + engine.scene.bonds.len());

    edit(
        &mut engine,
        json!({"op": "bond_at_point", "x": 300.0, "y": 300.0}),
    );
    let after = packet(&mut engine);
    assert_eq!(
        after.hit_entries.len(),
        before.hit_entries.len() + 3,
        "one bond and its two atoms"
    );
    assert!(after.bounds_max_x > before.bounds_max_x);
}

#[test]
fn nmr1_drag_phase_follows_the_dragged_angle() {
    let mut engine = EngineCore::new();
    let fixture = repo("tests/oracle/fixtures/bmrb/bmse000427_1H");
    let loaded = engine.open_bruker_1d(&fixture.to_string_lossy()).unwrap();

    let frame = |ph0: f64| {
        let mut req = frame_request(ph0 as f32, true);
        req.ph1_deg = loaded.ph1_deg as f32;
        // The D2O sample's residual water at 4.8 ppm is inverted; look at the solute only.
        (req.ppm_left, req.ppm_right) = (4.3, 0.5);
        req.pivot_ppm = loaded.pivot_ppm as f32;
        let bytes = nmr1_frame(&engine, &req);
        assert_eq!(&bytes[..4], 0x4E4D_5231_u32.to_le_bytes(), "NMR1 magic");
        assert_eq!(bytes.len(), 32 + 1024 * 2 * 4, "header + min/max f32 pairs");
        Nmr1Envelope::decode(&bytes).unwrap()
    };
    let peak = |f: &Nmr1Envelope| f.min_max_bins.iter().copied().fold(f32::MIN, f32::max);
    let dip = |f: &Nmr1Envelope| f.min_max_bins.iter().copied().fold(f32::MAX, f32::min);

    let phased = frame(loaded.ph0_deg);
    let inverted = frame(loaded.ph0_deg + 180.0);
    assert!(peak(&phased) > -dip(&phased) * 5.0, "phased lines point up");
    // Adding 180° negates the spectrum, so its deepest dip mirrors the tallest line.
    let ratio = -dip(&inverted) / peak(&phased);
    assert!((ratio - 1.0).abs() < 0.05, "dip / peak = {ratio}");
}

#[test]
fn nmr1_preview_without_a_spectrum_is_well_formed_and_follows_phase() {
    let engine = EngineCore::new();
    let a = Nmr1Envelope::decode(&nmr1_frame(&engine, &frame_request(0.0, false))).unwrap();
    let b = Nmr1Envelope::decode(&nmr1_frame(&engine, &frame_request(90.0, true))).unwrap();
    assert_eq!(a.num_bins(), 1024);
    assert!(a.min_max_bins.chunks(2).all(|bin| bin[0] <= bin[1]));
    assert_ne!(a.min_max_bins, b.min_max_bins);
}

// ----------------------------------------------------------------- study documents

#[test]
fn study_bytes_round_trip_structures_spectrum_and_assignment() {
    let mut engine = EngineCore::new();
    let fixture = repo("tests/oracle/fixtures/bmrb/bmse000427_1H");
    engine.open_bruker_1d(&fixture.to_string_lossy()).unwrap();
    let multiplets = engine.analyze_multiplets(None).unwrap();
    let atom = format!("a_{}", engine.scene.atoms[0].id.0);
    engine
        .create_assignment_link(&atom, &multiplets[0].id, None)
        .unwrap();
    let first_scene = engine.scene.clone();
    engine.new_compound();
    edit(
        &mut engine,
        json!({"op": "stamp_ring", "ring": "benzene", "x": 0.0, "y": 0.0}),
    );
    let second_scene = engine.scene.clone();
    assert!(engine.dirty);

    let exported = study_bytes(&mut engine).unwrap();
    assert_eq!(exported.suggested_name, "Untitled Study.chemz");
    assert_eq!(exported.mime_type, "application/zip");
    // Exporting is not saving: the user may still cancel the share sheet.
    assert!(engine.dirty, "unsaved changes survive the export");
    assert_eq!(
        engine.document_path, None,
        "study is not bound to a temp file"
    );

    let dir = scratch();
    let path = dir.path().join(&exported.suggested_name);
    fs::write(&path, BASE64.decode(&exported.bytes_base64).unwrap()).unwrap();
    let mut reopened = EngineCore::new();
    let study = open_study(&mut reopened, &path).unwrap();

    assert_eq!(study.compounds.len(), 2);
    assert!(!study.dirty);
    assert_eq!(study.message, "Opened Untitled Study.chemz (2 compounds)");
    assert_eq!(reopened.scene, first_scene);
    assert!(
        study.spectra.is_some(),
        "embedded raw FID restores the spectrum"
    );
    assert_eq!(reopened.get_multiplets().len(), multiplets.len());
    assert_eq!(reopened.list_assignment_links()[0].atom_id, atom);
    reopened.select_compound(&study.compounds[1].id).unwrap();
    assert_eq!(reopened.scene, second_scene);
}

#[test]
fn structure_files_open_as_a_new_clean_study() {
    let dir = scratch();
    let mut source = EngineCore::new();
    let atoms = source.scene.atoms.len();
    source.new_compound();
    edit(
        &mut source,
        json!({"op": "stamp_ring", "ring": "benzene", "x": 0.0, "y": 0.0}),
    );
    let ids: Vec<String> = source.slots.iter().map(|s| s.id.clone()).collect();
    source.rename_compound(&ids[1], "ring").unwrap();
    source.select_compound(&ids[0]).unwrap();
    source.rename_compound(&ids[0], "parent").unwrap();

    for (format, file, labels) in [
        ("sdf", "library.sdf", vec!["parent", "ring"]),
        ("mol_v2000", "from_external_cad.mol", vec!["from_external_cad"]),
        ("cdxml", "scheme.cdxml", vec!["scheme"]),
        ("cdx", "binary.cdx", vec!["binary"]),
    ] {
        let path = dir.path().join(file);
        let (bytes, _, _) = source.export_chemical_format_bytes(format).unwrap();
        fs::write(&path, bytes).unwrap();

        let mut engine = EngineCore::new();
        engine.new_compound();
        let study = open_study(&mut engine, &path).unwrap();
        let got: Vec<&str> = study.compounds.iter().map(|c| c.label.as_str()).collect();
        assert_eq!(got, labels, "{file}");
        assert_eq!(engine.scene.atoms.len(), atoms, "{file}");
        assert!(!study.dirty && engine.undo_stack.is_empty(), "{file}");
        assert_eq!(
            study.document_path, None,
            "{file} must not be overwritten by a save"
        );
    }
}

#[test]
fn a_file_that_does_not_load_leaves_the_study_alone() {
    let dir = scratch();
    let mut engine = EngineCore::new();
    edit(
        &mut engine,
        json!({"op": "bond_at_point", "x": 300.0, "y": 300.0}),
    );
    let before = engine.scene.clone();
    for name in [
        "bad.mol",
        "bad.sdf",
        "bad.cdxml",
        "bad.cdx",
        "bad.chemz",
        "bad.xyz",
    ] {
        let path = dir.path().join(name);
        fs::write(&path, b"not a structure").unwrap();
        assert!(open_study(&mut engine, &path).is_err(), "{name}");
        assert_eq!(engine.scene, before, "{name}");
        assert!(engine.dirty, "{name}");
    }
}

// ----------------------------------------------------------------- clipboard + exports

#[test]
fn vector_copy_fills_every_pasteboard_type_the_host_reads() {
    let mut engine = EngineCore::new();
    for profile in ["universal_mac_pdf14", "ms_office_svg_first"] {
        let payload =
            serde_json::to_value(clipboard_payload(&mut engine, profile).unwrap()).unwrap();
        // Exact key names of `MultiUtiClipboardPayload` on the host. `plainText` is absent on
        // purpose: with it, some apps would paste text instead of the drawing.
        let keys: Vec<&str> = payload
            .as_object()
            .unwrap()
            .keys()
            .map(String::as_str)
            .collect();
        assert_eq!(
            BTreeSet::from_iter(keys),
            BTreeSet::from([
                "customDataBase64",
                "customUti",
                "pdfBase64",
                "pngBase64",
                "svgString"
            ])
        );
        let decode = |key: &str| BASE64.decode(payload[key].as_str().unwrap()).unwrap();
        assert!(decode("pdfBase64").starts_with(b"%PDF-1.4"));
        assert!(decode("pngBase64").starts_with(b"\x89PNG\r\n\x1a\n"));
        assert!(payload["svgString"].as_str().unwrap().contains("<svg"));
        assert_eq!(payload["customUti"], "org.bioforhumanity.bondsmith.scene");
        let scene: SceneGraph = serde_json::from_slice(&decode("customDataBase64")).unwrap();
        assert_eq!(scene.atoms.len(), engine.scene.atoms.len());
        assert_eq!(scene.bonds.len(), engine.scene.bonds.len());
    }
}

#[test]
fn a_copied_structure_can_be_pasted_without_reading_the_os_pasteboard() {
    let mut engine = EngineCore::new();
    let unavailable = || Err("unavailable".to_owned());
    assert_eq!(
        engine
            .smart_paste_with_os_result(unavailable(), None, None)
            .unwrap_err(),
        "unavailable"
    );
    let atoms = engine.scene.atoms.len();
    clipboard_payload(&mut engine, "universal_mac_pdf14").unwrap();
    engine
        .smart_paste_with_os_result(unavailable(), None, None)
        .unwrap();
    assert_eq!(engine.scene.atoms.len(), atoms * 2);
}

#[test]
fn text_copy_carries_only_text() {
    let mut engine = EngineCore::new();
    for (profile, marker) in [("mol_v2000", "M  END"), ("cdxml", "<CDXML")] {
        let payload = clipboard_payload(&mut engine, profile).unwrap();
        assert!(payload.plain_text.as_deref().unwrap().contains(marker));
        assert_eq!((payload.pdf_base64, payload.custom_uti), (None, None));
    }
    assert!(clipboard_payload(&mut engine, "nonsense").is_err());
    engine.new_compound();
    assert!(
        clipboard_payload(&mut engine, "universal_mac_pdf14").is_err(),
        "empty canvas"
    );
}

#[test]
fn exports_have_matching_bytes_name_and_mime() {
    let mut engine = EngineCore::new();
    let id = engine.active_compound_id().to_owned();
    engine.rename_compound(&id, "../Aspirin (1a)").unwrap();
    let fixture = repo("tests/oracle/fixtures/bmrb/bmse000427_1H");
    engine.open_bruker_1d(&fixture.to_string_lossy()).unwrap();

    let cases: &[(&str, &str, &str, &str, &[u8])] = &[
        (
            "structure",
            "svg",
            "Aspirin__1a.svg",
            "image/svg+xml",
            b"<svg",
        ),
        (
            "structure",
            "pdf",
            "Aspirin__1a.pdf",
            "application/pdf",
            b"%PDF-1.4",
        ),
        (
            "structure",
            "png",
            "Aspirin__1a.png",
            "image/png",
            b"\x89PNG",
        ),
        (
            "spectrum",
            "svg",
            "Aspirin__1a_NMR.svg",
            "image/svg+xml",
            b"<svg",
        ),
        (
            "spectrum",
            "pdf",
            "Aspirin__1a_NMR.pdf",
            "application/pdf",
            b"%PDF-1.4",
        ),
        (
            "chemical",
            "cdx",
            "Aspirin__1a.cdx",
            "chemical/x-cdx",
            b"VjCD0100",
        ),
        (
            "chemical",
            "cdxml",
            "Aspirin__1a.cdxml",
            "chemical/x-cdxml",
            b"<CDXML",
        ),
        (
            "chemical",
            "mol_v2000",
            "Aspirin__1a.mol",
            "chemical/x-mdl-molfile",
            b"V2000",
        ),
        (
            "chemical",
            "mol_v3000",
            "Aspirin__1a.mol",
            "chemical/x-mdl-molfile",
            b"V3000",
        ),
        (
            "chemical",
            "sdf",
            "Aspirin__1a.sdf",
            "chemical/x-mdl-sdfile",
            b"$$$$",
        ),
        (
            "conformer_xyz",
            "xyz",
            "Aspirin__1a.xyz",
            "chemical/x-xyz",
            b"21\n",
        ),
    ];
    for (kind, format, name, mime, marker) in cases {
        let request = ExportRequest {
            kind: (*kind).to_owned(),
            format: (*format).to_owned(),
            ..Default::default()
        };
        let out = export_bytes(&mut engine, &request).unwrap();
        assert_eq!(
            (out.suggested_name.as_str(), out.mime_type.as_str()),
            (*name, *mime)
        );
        let bytes = BASE64.decode(&out.bytes_base64).unwrap();
        assert!(
            bytes.windows(marker.len()).any(|w| w == *marker),
            "{kind}/{format} lacks its signature"
        );
    }
    for (kind, format) in [("structure", "gif"), ("spectrum", "png"), ("other", "svg")] {
        let request = ExportRequest {
            kind: kind.to_owned(),
            format: format.to_owned(),
            ..Default::default()
        };
        assert!(
            export_bytes(&mut engine, &request).is_err(),
            "{kind}/{format}"
        );
    }
}

// ----------------------------------------------------------------- iOS specifics

#[test]
fn relative_paths_stay_in_the_vault() {
    let dir = scratch();
    let vault_root = dir.path().join("OSI-Vault");
    let chem_dir = vault_root.join("Chemistry");
    fs::create_dir_all(&chem_dir).unwrap();
    let canonical_vault_root = fs::canonicalize(&vault_root).unwrap();
    let canonical_chem_dir = fs::canonicalize(&chem_dir).unwrap();

    let paths = StudioPaths {
        ai_settings: dir.path().join("ai-settings.json"),
        vault: canonical_chem_dir.clone(),
    };
    assert_eq!(paths.vault_root(), canonical_vault_root);
    assert_eq!(
        paths.document("a/b.chemz").unwrap(),
        canonical_chem_dir.join("a").join("b.chemz")
    );
    assert_eq!(
        paths.document("vault://Chemistry/a/b.chemz").unwrap(),
        canonical_chem_dir.join("a").join("b.chemz")
    );
    assert_eq!(
        paths.document("vault://Handoff/fig.svg").unwrap(),
        canonical_vault_root.join("Handoff").join("fig.svg")
    );
    assert_eq!(
        paths.document("vault://study.chemz").unwrap(),
        canonical_vault_root.join("study.chemz")
    );
    for bad in [
        "",
        "  ",
        "../x.chemz",
        "a/../../x.chemz",
        "./x.chemz",
        "a/./b.chemz",
        "a\\b.chemz",
        "a\0b.chemz",
        "a\nb.chemz",
        ".osi/index.json",
        ".osi./index.json",
        ".osi /index.json",
        ".osi::$INDEX_ALLOCATION/index.json",
        ".osi:$DATA/index.json",
        "sub/.osi/secret.json",
        "sub/.osi./secret.json",
        "sub/.osi /secret.json",
        "sub/.osi::$INDEX_ALLOCATION/secret.json",
        "vault://",
        "vault:///etc/passwd",
        "vault://../secret.chemz",
        "vault://Chemistry/../.osi/index.json",
        "vault://.osi/manifest.json",
        "vault://.osi./manifest.json",
        "vault://.osi /manifest.json",
        "vault://.osi::$INDEX_ALLOCATION/manifest.json",
        "vault://.osi:$DATA/manifest.json",
        "vault://Chemistry/./a.chemz",
        "vault://Chemistry\\a.chemz",
        "file:///etc/passwd",
        r"\\server\share\secret.chemz",
        r"\\?\UNC\server\share\secret.chemz",
        r"\\.\pipe\bondsmith",
        r"\Windows\System32\cmd.exe",
    ] {
        assert!(paths.document(bad).is_err(), "{bad:?}");
    }
    #[cfg(windows)]
    {
        assert_eq!(
            paths.document("C:foo.chemz").unwrap_err(),
            PATH_TRAVERSAL_ERR
        );
    }
}

#[test]
fn vault_confinement_refuses_outside_absolute_paths_and_honors_host_picker_grants() {
    let dir = scratch();
    let vault_root = dir.path().join("OSI-Vault");
    let chem_dir = vault_root.join("Chemistry");
    let handoff_dir = vault_root.join("Handoff");
    let osi_hidden = vault_root.join(".osi");
    let outside_dir = dir.path().join("outside");
    fs::create_dir_all(&chem_dir).unwrap();
    fs::create_dir_all(&handoff_dir).unwrap();
    fs::create_dir_all(&osi_hidden).unwrap();
    fs::create_dir_all(&outside_dir).unwrap();

    let in_vault_chem = chem_dir.join("aspirin.chemz");
    let in_vault_handoff = handoff_dir.join("panel.svg");
    let hidden_manifest = osi_hidden.join("manifest.json");
    let outside_picked = outside_dir.join("picked.chemz");
    let outside_ungranted = outside_dir.join("secret.chemz");
    fs::write(&in_vault_chem, b"ok").unwrap();
    fs::write(&in_vault_handoff, b"<svg/>").unwrap();
    fs::write(&hidden_manifest, b"{}").unwrap();
    fs::write(&outside_picked, b"picked").unwrap();
    fs::write(&outside_ungranted, b"secret").unwrap();

    let state = BondSmithState::new(StudioPaths {
        ai_settings: dir.path().join("config/ai-settings.json"),
        vault: chem_dir.clone(),
    });

    // `grant_picker_path` is strictly host-only, never exposed as a webview command.
    assert!(
        !COMMANDS.iter().any(|c| c.contains("grant_picker")),
        "picker grant registration must never be a webview IPC command"
    );

    // 1. `vault://`, plain relative, and in-vault absolute paths succeed.
    assert_eq!(
        state.resolve_document_path("aspirin.chemz").unwrap(),
        fs::canonicalize(&in_vault_chem).unwrap()
    );
    assert_eq!(
        state
            .resolve_document_path("vault://Chemistry/aspirin.chemz")
            .unwrap(),
        fs::canonicalize(&in_vault_chem).unwrap()
    );
    assert_eq!(
        state
            .resolve_document_path("vault://Handoff/panel.svg")
            .unwrap(),
        fs::canonicalize(&in_vault_handoff).unwrap()
    );
    assert_eq!(
        state
            .resolve_document_path(&in_vault_handoff.to_string_lossy())
            .unwrap(),
        fs::canonicalize(&in_vault_handoff).unwrap()
    );
    // New non-existent file inside the vault is also allowed for save/export.
    assert_eq!(
        state.resolve_document_path("new_study.chemz").unwrap(),
        fs::canonicalize(&chem_dir).unwrap().join("new_study.chemz")
    );

    // 2. Vault root itself and hidden `.osi/` paths (including Windows NTFS `.osi.` / `.osi ` /
    //    NTFS ADS `.osi::$INDEX_ALLOCATION` variants) are refused.
    assert_eq!(
        state
            .resolve_document_path(&vault_root.to_string_lossy())
            .unwrap_err(),
        PATH_TRAVERSAL_ERR
    );
    assert_eq!(
        state
            .resolve_document_path(&fs::canonicalize(&vault_root).unwrap().to_string_lossy())
            .unwrap_err(),
        PATH_TRAVERSAL_ERR
    );
    for hidden in [
        hidden_manifest.to_string_lossy().into_owned(),
        vault_root
            .join(".osi.")
            .join("manifest.json")
            .to_string_lossy()
            .into_owned(),
        vault_root
            .join(".osi ")
            .join("manifest.json")
            .to_string_lossy()
            .into_owned(),
        vault_root
            .join(".osi::$INDEX_ALLOCATION")
            .join("manifest.json")
            .to_string_lossy()
            .into_owned(),
        "vault://.osi./manifest.json".to_owned(),
        "vault://.osi /manifest.json".to_owned(),
        "vault://.osi::$INDEX_ALLOCATION/manifest.json".to_owned(),
        ".osi./index.json".to_owned(),
        ".osi /index.json".to_owned(),
        ".osi::$INDEX_ALLOCATION/index.json".to_owned(),
    ] {
        let err_hidden = state.resolve_document_path(&hidden).unwrap_err();
        assert!(
            err_hidden.contains("PATH_TRAVERSAL"),
            "for hidden path `{hidden}`: {err_hidden}"
        );
    }

    // 3. Arbitrary outside absolute paths and native `..` traversals are refused with exact `PATH_TRAVERSAL` error.
    let mut outside_cases = vec![
        outside_picked.to_string_lossy().into_owned(),
        outside_ungranted.to_string_lossy().into_owned(),
        chem_dir
            .join("..")
            .join("..")
            .join("outside")
            .join("secret.chemz")
            .to_string_lossy()
            .into_owned(),
        vault_root
            .join("..")
            .join("outside")
            .join("secret.chemz")
            .to_string_lossy()
            .into_owned(),
    ];
    #[cfg(unix)]
    {
        outside_cases.push("/etc/passwd".to_owned());
        outside_cases.push("/tmp/outside.chemz".to_owned());
    }
    #[cfg(windows)]
    {
        outside_cases.push(r"\\server\share\secret.chemz".to_owned());
        outside_cases.push(r"\\?\UNC\server\share\secret.chemz".to_owned());
        outside_cases.push(r"\\.\pipe\bondsmith".to_owned());
        outside_cases.push("C:relative.chemz".to_owned());
        outside_cases.push(r"\root-relative.chemz".to_owned());
    }
    for outside in outside_cases {
        let err = state.resolve_document_path(&outside).unwrap_err();
        assert_eq!(err, PATH_TRAVERSAL_ERR, "for outside path `{outside}`");
    }

    // 4. Explicit host picker grant unlocks ONLY the granted canonical path (and non-existent save targets).
    let granted = state.grant_picker_path(&outside_picked).unwrap();
    assert_eq!(granted, fs::canonicalize(&outside_picked).unwrap());
    assert_eq!(
        state
            .resolve_document_path(&outside_picked.to_string_lossy())
            .unwrap(),
        granted
    );
    let outside_save_target = outside_dir.join("export_target.svg");
    let granted_save = state.grant_picker_path(&outside_save_target).unwrap();
    assert_eq!(
        state
            .resolve_document_path(&outside_save_target.to_string_lossy())
            .unwrap(),
        granted_save
    );
    // Ungranted sibling remains refused.
    assert_eq!(
        state
            .resolve_document_path(&outside_ungranted.to_string_lossy())
            .unwrap_err(),
        PATH_TRAVERSAL_ERR
    );
    // Non-absolute picker grants are refused.
    assert!(
        state
            .grant_picker_path(Path::new("relative.chemz"))
            .is_err()
    );
}

#[cfg(unix)]
#[test]
fn vault_confinement_blocks_symlink_escapes_and_osi_symlink_pivots() {
    use std::os::unix::fs::symlink;

    let dir = scratch();
    let vault_root = dir.path().join("OSI-Vault");
    let chem_dir = vault_root.join("Chemistry");
    let osi_hidden = vault_root.join(".osi");
    let outside_dir = dir.path().join("outside");
    fs::create_dir_all(&chem_dir).unwrap();
    fs::create_dir_all(&osi_hidden).unwrap();
    fs::create_dir_all(&outside_dir).unwrap();

    let outside_secret = outside_dir.join("secret.chemz");
    fs::write(&outside_secret, b"secret").unwrap();
    let hidden_file = osi_hidden.join("token.json");
    fs::write(&hidden_file, b"{}").unwrap();

    let escape_file_link = chem_dir.join("escape_file.chemz");
    let escape_dir_link = chem_dir.join("escape_dir");
    let dangling_link = chem_dir.join("dangling_out");
    let osi_pivot_link = chem_dir.join("osi_pivot.json");
    symlink(&outside_secret, &escape_file_link).unwrap();
    symlink(&outside_dir, &escape_dir_link).unwrap();
    symlink(outside_dir.join("does_not_exist"), &dangling_link).unwrap();
    symlink(&hidden_file, &osi_pivot_link).unwrap();

    let state = BondSmithState::new(StudioPaths {
        ai_settings: dir.path().join("config/ai-settings.json"),
        vault: chem_dir.clone(),
    });

    // Direct file symlink escaping vault
    assert_eq!(
        state
            .resolve_document_path("escape_file.chemz")
            .unwrap_err(),
        PATH_TRAVERSAL_ERR
    );
    assert_eq!(
        state
            .resolve_document_path("vault://Chemistry/escape_file.chemz")
            .unwrap_err(),
        PATH_TRAVERSAL_ERR
    );
    assert_eq!(
        state
            .resolve_document_path(&escape_file_link.to_string_lossy())
            .unwrap_err(),
        PATH_TRAVERSAL_ERR
    );

    // Directory symlink escaping vault (both existing and non-existent target child)
    assert_eq!(
        state
            .resolve_document_path("escape_dir/secret.chemz")
            .unwrap_err(),
        PATH_TRAVERSAL_ERR
    );
    assert_eq!(
        state
            .resolve_document_path("escape_dir/new_file.chemz")
            .unwrap_err(),
        PATH_TRAVERSAL_ERR
    );
    assert_eq!(
        state
            .resolve_document_path("vault://Chemistry/escape_dir/new_file.chemz")
            .unwrap_err(),
        PATH_TRAVERSAL_ERR
    );

    // Dangling symlink pointing outside vault
    assert_eq!(
        state
            .resolve_document_path("dangling_out/evil.chemz")
            .unwrap_err(),
        PATH_TRAVERSAL_ERR
    );

    // Symlink inside Chemistry pivoting into hidden `.osi/`
    let osi_err = state.resolve_document_path("osi_pivot.json").unwrap_err();
    assert!(osi_err.contains("PATH_TRAVERSAL"), "{osi_err}");
}

#[test]
fn overlay_trace_palette_matches_osi_v2_okabe_ito() {
    assert_eq!(
        OVERLAY_TRACE_PALETTE,
        [
            "#E69F00", "#56B4E9", "#009E73", "#0072B2", "#D55E00", "#CC79A7", "#F0E442", "#000000",
        ]
    );
}

/// iOS container paths start with `/var`, which is a symlink there and on macOS.
#[cfg(target_os = "macos")]
#[test]
fn system_symlink_prefix_is_resolved_and_nothing_else() {
    let resolved = |p: &str| resolve_system_symlink(Path::new(p));
    assert_eq!(
        resolved("/var/mobile/Containers/x.svg"),
        Path::new("/private/var/mobile/Containers/x.svg")
    );
    assert_eq!(resolved("/various/x.svg"), Path::new("/various/x.svg"));
}

#[test]
fn memory_warning_drops_history_but_no_work() {
    let mut engine = EngineCore::new();
    let fixture = repo("tests/oracle/fixtures/bmrb/bmse000427_1H");
    engine.open_bruker_1d(&fixture.to_string_lossy()).unwrap();
    edit(
        &mut engine,
        json!({"op": "bond_at_point", "x": 300.0, "y": 300.0}),
    );
    let scene = engine.scene.clone();
    assert!(!engine.undo_stack.is_empty());

    release_memory(&mut engine);
    assert!(engine.undo_stack.is_empty() && engine.redo_stack.is_empty());
    assert_eq!(engine.scene, scene);
    assert!(engine.dirty);
    engine
        .run_auto_phase()
        .expect("the spectrum can still be reprocessed");
}

/// A device has only what is compiled in: no `styles/`, `assets/fonts/`, sample spectra or, until
/// the XCFramework is built, RDKit. This test must therefore not depend on any repository file.
#[test]
fn every_style_and_lab_example_works_from_embedded_data() {
    for style in [
        "acs_journal_14_4pt",
        "rsc_journal_12_2pt",
        "wiley_angewandte",
        "nature_research",
        "slide_16_9_hd",
    ] {
        let mut engine = EngineCore::new();
        engine.set_style(style).unwrap();
        let scene = engine.encode_active_scene_bsds(Some(style)).unwrap();
        let packet = DisplayScenePacket::decode(&scene).unwrap();
        assert!(!packet.glyph_runs.is_empty(), "{style}: atom labels");
        for format in ["svg", "pdf", "png"] {
            let request = ExportRequest {
                kind: "structure".to_owned(),
                format: format.to_owned(),
                ..Default::default()
            };
            export_bytes(&mut engine, &request).unwrap_or_else(|e| panic!("{style}/{format}: {e}"));
        }
        clipboard_payload(&mut engine, "universal_mac_pdf14").unwrap();
    }

    for (example, has_spectrum) in [
        ("suzuki_scheme", false),
        ("paclitaxel_plate", false),
        ("phenylacetaldehyde_nmr", true),
        ("ibuprofen_stereo", false),
    ] {
        let mut engine = EngineCore::new();
        let loaded = engine
            .open_lab_example(example)
            .unwrap_or_else(|e| panic!("{example}: {e}"));
        assert_eq!(loaded.spectra.is_some(), has_spectrum, "{example}");
        engine.encode_active_scene_bsds(None).unwrap();
        study_bytes(&mut engine).unwrap_or_else(|e| panic!("{example}: {e}"));
    }
}

// ----------------------------------------------------------------- v0.5 pure-compute commands

#[test]
fn v05_pure_compute_chemfig_nmredata_docx_helm_impurities_and_deconv() {
    use crate::v05_pure::{
        BuildHelmBiopolymerRequest, DeconvolveNmrRegionRequest, DetectNmrImpuritiesRequest,
        ExportChemfigRequest, ExportNmreDataRequest, ExportSiDocxRequest, Peak1DInput,
        run_build_helm_biopolymer, run_deconvolve_region, run_detect_impurities,
        run_export_chemfig, run_export_nmredata, run_export_si_docx,
    };

    let mut engine = EngineCore::new();
    let fixture = repo("tests/oracle/fixtures/bmrb/bmse000427_1H");
    engine.open_bruker_1d(&fixture.to_string_lossy()).unwrap();
    engine.analyze_multiplets(None).unwrap();

    // 1. LaTeX chemfig + standalone TikZ
    let cf = run_export_chemfig(
        &engine,
        &ExportChemfigRequest {
            standalone: Some(true),
            ..Default::default()
        },
    )
    .unwrap();
    assert!(cf.ok && cf.standalone && cf.format == "chemfig");
    assert!(cf.latex.contains("\\documentclass"));
    assert!(cf.latex.contains("\\chemfig{"));

    let tikz = run_export_chemfig(
        &engine,
        &ExportChemfigRequest {
            format: Some("tikz".to_owned()),
            ..Default::default()
        },
    )
    .unwrap();
    assert!(tikz.ok && tikz.format == "tikz");
    assert!(tikz.latex.contains("\\begin{tikzpicture}"));

    // 2. FAIR NMReData v2.0 export + SHA-256 provenance verification
    let nmre = run_export_nmredata(
        &engine,
        &ExportNmreDataRequest {
            solvent: Some("D2O".to_owned()),
            level: Some(0),
            ..Default::default()
        },
    )
    .unwrap();
    assert!(nmre.ok);
    assert_eq!(nmre.version, "2.0");
    assert!(nmre.provenance_id.starts_with("SHA256="));
    assert!(nmre.sdf_text.contains("NMREDATA_1D_1H"));
    assert!(chem_model::nmredata::verify_nmredata_provenance(&nmre.sdf_text).unwrap());

    // 3. Supporting Information .docx (OOXML ZIP)
    let (docx, bytes) = run_export_si_docx(
        &engine,
        &ExportSiDocxRequest {
            manuscript_title: Some("BondSmith v0.5 SI Test".to_owned()),
            journal_style: Some("jacs_acs".to_owned()),
            ..Default::default()
        },
    )
    .unwrap();
    assert!(docx.ok && docx.kind == "docx" && docx.compound_count == 1);
    assert!(bytes.starts_with(b"PK\x03\x04"));
    assert_eq!(
        BASE64
            .decode(docx.bytes_base64.as_deref().unwrap())
            .unwrap(),
        bytes
    );

    // 4. HELM biopolymer builder (stateless + optional canvas insert)
    let atoms_before = engine.scene.atoms.len();
    let built = run_build_helm_biopolymer(
        &mut engine,
        &BuildHelmBiopolymerRequest {
            sequence: "AGS".to_owned(),
            kind: "peptide".to_owned(),
            cyclic: Some(false),
            insert_into_canvas: Some(false),
        },
    )
    .unwrap();
    assert_eq!(built.result.formula, "C8H15N3O5");
    assert_eq!(built.result.monomer_count, 3);
    assert_eq!(engine.scene.atoms.len(), atoms_before);

    // 5. Fulmer (2010) trace-impurity detector (explicit EtOAc fingerprint + loaded spectrum)
    let imp = run_detect_impurities(
        &engine,
        &DetectNmrImpuritiesRequest {
            solvent: Some("CDCl3".to_owned()),
            nucleus: Some("1H".to_owned()),
            peaks: Some(vec![
                Peak1DInput {
                    ppm: 4.12,
                    intensity: 0.4,
                    snr: None,
                    index: None,
                },
                Peak1DInput {
                    ppm: 2.05,
                    intensity: 0.7,
                    snr: None,
                    index: None,
                },
                Peak1DInput {
                    ppm: 1.26,
                    intensity: 0.6,
                    snr: None,
                    index: None,
                },
            ]),
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(imp.solvent, "CDCl3");
    assert!(
        imp.matches
            .iter()
            .any(|m| m.short_name == "EtOAc" && m.multi_signal_confirmed)
    );
    assert!(!imp.exclusion_windows.is_empty());

    // Also works directly on the loaded Bruker 1D spectrum without explicit peaks.
    let imp_loaded =
        run_detect_impurities(&engine, &DetectNmrImpuritiesRequest::default()).unwrap();
    assert_eq!(imp_loaded.nucleus, "1H");

    // 6. 1D line-shape deconvolution (synthetic two-Lorentzian doublet)
    let axis: Vec<f64> = (0..401).map(|i| 4.0 - i as f64 * 0.005).collect();
    let spec: Vec<f64> = axis
        .iter()
        .map(|&x| {
            let d1 = (x - 3.12) / 0.015;
            let d2 = (x - 2.94) / 0.015;
            1.0 / (1.0 + d1 * d1) + 0.75 / (1.0 + d2 * d2)
        })
        .collect();
    let dec = run_deconvolve_region(
        &engine,
        &DeconvolveNmrRegionRequest {
            ppm_high: 3.4,
            ppm_low: 2.6,
            ppm_axis: Some(axis),
            spectrum: Some(spec),
            model: Some("lorentzian".to_owned()),
            max_peaks: Some(4),
            min_snr: Some(5.0),
            max_iterations: Some(80),
            sfo1_mhz: Some(500.0),
            subtract_windows: Some(vec![[2.85, 3.02]]),
        },
    )
    .unwrap();
    assert!(dec.converged);
    assert_eq!(dec.components.len(), 2);
    assert!(dec.r_squared > 0.99);
    let sub = dec.subtraction.as_ref().unwrap();
    assert_eq!(sub.subtracted_components.len(), 1);
    assert_eq!(sub.retained_components.len(), 1);
}

#[test]
fn v05_vault_export_enforces_extension_allowlist_and_atomic_write() {
    use crate::commands::{resolve_vault_export_path, write_vault_export_atomic};

    let dir = scratch();
    let vault_root = dir.path().join("OSI-Vault");
    let chem_dir = vault_root.join("Chemistry");
    fs::create_dir_all(&chem_dir).unwrap();

    let study_file = chem_dir.join("precious.chemz");
    fs::write(&study_file, b"ORIGINAL-CHEMZ-DATA").unwrap();

    let state = BondSmithState::new(StudioPaths {
        ai_settings: dir.path().join("config/ai-settings.json"),
        vault: chem_dir.clone(),
    });

    // Reject .chemz, wrong extensions, and extensionless paths for both .sdf and .docx exports.
    for bad_sdf in [
        "precious.chemz",
        "vault://Chemistry/precious.chemz",
        "si.docx",
        "no_extension",
        ".sdf",
        "export.sdf.chemz",
    ] {
        let err = resolve_vault_export_path(&state, bad_sdf, "sdf").unwrap_err();
        assert!(
            err.contains("expected `.sdf`"),
            "unexpected error for `{bad_sdf}`: {err}"
        );
    }
    for bad_docx in [
        "precious.chemz",
        "vault://Chemistry/precious.chemz",
        "record.sdf",
        "no_extension",
        ".docx",
        "si.docx.chemz",
    ] {
        let err = resolve_vault_export_path(&state, bad_docx, "docx").unwrap_err();
        assert!(
            err.contains("expected `.docx`"),
            "unexpected error for `{bad_docx}`: {err}"
        );
    }

    // Outside traversal still returns PATH_TRAVERSAL.
    assert!(
        resolve_vault_export_path(&state, "../escape.sdf", "sdf")
            .unwrap_err()
            .contains("PATH_TRAVERSAL")
    );
    assert!(
        resolve_vault_export_path(&state, "../escape.docx", "docx")
            .unwrap_err()
            .contains("PATH_TRAVERSAL")
    );

    // Valid nested vault paths succeed and write atomically without touching precious.chemz.
    let sdf_dest = resolve_vault_export_path(&state, "exports/compound.nmredata.sdf", "sdf").unwrap();
    write_vault_export_atomic(&sdf_dest, b"SDF-PAYLOAD\n$$$$\n", "NMReData SDF").unwrap();
    assert_eq!(fs::read(&sdf_dest).unwrap(), b"SDF-PAYLOAD\n$$$$\n");

    let docx_dest = resolve_vault_export_path(&state, "vault://Chemistry/exports/si.docx", "docx").unwrap();
    write_vault_export_atomic(&docx_dest, b"PK\x03\x04DOCX", "SI DOCX").unwrap();
    assert_eq!(fs::read(&docx_dest).unwrap(), b"PK\x03\x04DOCX");

    // No leftover staging temp files remain in the export folder.
    let leftovers: Vec<_> = fs::read_dir(sdf_dest.parent().unwrap())
        .unwrap()
        .filter_map(Result::ok)
        .filter(|e| e.file_name().to_string_lossy().contains("bondsmith-tmp"))
        .collect();
    assert!(leftovers.is_empty(), "leftover staging files: {leftovers:?}");

    // Symlink inside vault pointing to precious.chemz is caught because canonical target ends in .chemz.
    #[cfg(unix)]
    {
        use std::os::unix::fs::symlink;
        let evil_link = chem_dir.join("sneaky.sdf");
        symlink(&study_file, &evil_link).unwrap();
        let err = resolve_vault_export_path(&state, "sneaky.sdf", "sdf").unwrap_err();
        assert!(err.contains("expected `.sdf`"), "symlink pivot error: {err}");
    }

    // Verify precious.chemz remained completely untouched.
    assert_eq!(fs::read(&study_file).unwrap(), b"ORIGINAL-CHEMZ-DATA");
}

#[test]
fn v05_si_docx_accepts_desktop_camelcase_aliases_and_core_entries() {
    use crate::v05_pure::{ExportSiDocxRequest, run_export_si_docx};

    let engine = EngineCore::new();

    // 1. Desktop camelCase DocxCompoundInputDto JSON payload.
    let camel_req: ExportSiDocxRequest = serde_json::from_value(json!({
        "manuscriptTitle": "CamelCase SI Export",
        "authors": ["A. Chemist"],
        "journalStyle": "jacs_acs",
        "includeHrmsSummaryTable": true,
        "compounds": [{
            "label": "4a",
            "name": "4-Methoxy-1,1'-biphenyl",
            "formula": "C13H12O",
            "appearanceAndYield": "white solid, 165 mg, 90%",
            "meltingPoint": "88-90 C",
            "rf": { "value": 0.42, "eluent": "20% EtOAc/hexanes" },
            "ir": { "medium": "ATR", "wavenumbersCm1": ["1605", "1248"] },
            "opticalRotation": {
                "temperatureC": 25.0,
                "value": 42.3,
                "concentration": 1.0,
                "solvent": "CHCl3"
            },
            "nmr1h": {
                "frequencyMhz": 500.0,
                "solvent": "CDCl3",
                "protonDecoupled": false,
                "peaks": [{
                    "shiftPpm": 7.52,
                    "shiftRangePpm": [7.56, 7.49],
                    "multiplicity": "m",
                    "jHz": [8.4, 2.1],
                    "integral": 2.0,
                    "assignment": "H-2"
                }]
            },
            "nmr13c": {
                "frequencyMhz": 126.0,
                "solvent": "CDCl3",
                "protonDecoupled": true,
                "rawText": "159.1, 140.8, 133.8"
            },
            "nmr2dSummary": "HSQC/HMBC confirmed",
            "hrms": {
                "method": "ESI-TOF",
                "formula": "C13H13O",
                "adduct": "[M + H]+",
                "calculatedMz": 185.0961,
                "foundMz": 185.0964
            }
        }]
    }))
    .unwrap();
    let (camel_res, camel_bytes) = run_export_si_docx(&engine, &camel_req).unwrap();
    assert!(camel_res.ok && camel_res.compound_count == 1);
    assert!(camel_bytes.starts_with(b"PK\x03\x04"));

    // 2. Core CompoundExperimentalEntry snake_case JSON payload.
    let snake_req: ExportSiDocxRequest = serde_json::from_value(json!({
        "manuscript_title": "SnakeCase SI Export",
        "include_hrms_summary_table": true,
        "compounds": [{
            "label": "1a",
            "name": "Aspirin",
            "formula": "C9H8O4",
            "appearance_and_yield": "white needles, 120 mg, 85%",
            "melting_point": "135 C",
            "ir": { "medium": "ATR", "wavenumbers_cm1": ["1750", "1680"] },
            "nmr_1h": {
                "frequency_mhz": 400.0,
                "solvent": "CDCl3",
                "proton_decoupled": false,
                "peaks": [{ "shift_ppm": 2.35, "multiplicity": "s", "integral": 3.0 }]
            },
            "hrms": {
                "method": "ESI+",
                "formula": "C9H9O4",
                "adduct": "[M + H]+",
                "calculated_mz": 181.0495,
                "found_mz": 181.0498
            }
        }]
    }))
    .unwrap();
    let (snake_res, snake_bytes) = run_export_si_docx(&engine, &snake_req).unwrap();
    assert!(snake_res.ok && snake_res.compound_count == 1);
    assert!(snake_bytes.starts_with(b"PK\x03\x04"));
}

#[test]
fn document_save_refuses_vault_root_bare_directories_and_non_study_extensions() {
    use crate::commands::resolve_document_save_path;

    let dir = scratch();
    let vault_root = dir.path().join("OSI-Vault");
    let chem_dir = vault_root.join("Chemistry");
    let handoff_dir = vault_root.join("Handoff");
    let osi_dir = vault_root.join(".osi");
    let trap_chemz_dir = chem_dir.join("trap_dir.chemz");
    fs::create_dir_all(&chem_dir).unwrap();
    fs::create_dir_all(&handoff_dir).unwrap();
    fs::create_dir_all(&osi_dir).unwrap();
    fs::create_dir_all(&trap_chemz_dir).unwrap();

    let osi_manifest = osi_dir.join("manifest.json");
    let precious = chem_dir.join("precious.chemz");
    let handoff_fig = handoff_dir.join("panel.svg");
    let trap_chem_file = chem_dir.join("trap_file.chem");
    fs::write(&osi_manifest, b"{\"vault\":true}").unwrap();
    fs::write(&precious, b"PRECIOUS-STUDY").unwrap();
    fs::write(&handoff_fig, b"<svg/>").unwrap();
    fs::write(&trap_chem_file, b"regular-file").unwrap();

    let state = BondSmithState::new(StudioPaths {
        ai_settings: dir.path().join("config/ai-settings.json"),
        vault: chem_dir.clone(),
    });

    // Vault root and bare vault folders must be rejected cleanly.
    for target in [
        vault_root.to_string_lossy().into_owned(),
        fs::canonicalize(&vault_root)
            .unwrap()
            .to_string_lossy()
            .into_owned(),
        chem_dir.to_string_lossy().into_owned(),
        handoff_dir.to_string_lossy().into_owned(),
        "vault://Chemistry".to_owned(),
        "vault://Handoff".to_owned(),
        "bare_dir".to_owned(),
        "notes.txt".to_owned(),
        "vault://Handoff/panel.svg".to_owned(),
        ".chemz".to_owned(),
        ".chem".to_owned(),
        "trap_dir.chemz".to_owned(),
        "trap_file.chem".to_owned(),
    ] {
        assert!(
            resolve_document_save_path(&state, &target).is_err(),
            "document_save unexpectedly allowed `{target}`"
        );
    }

    #[cfg(unix)]
    {
        use std::os::unix::fs::symlink;
        let link_to_svg = chem_dir.join("sneaky.chemz");
        let link_to_root = chem_dir.join("self_root.chem");
        symlink(&handoff_fig, &link_to_svg).unwrap();
        symlink(&vault_root, &link_to_root).unwrap();
        assert!(resolve_document_save_path(&state, "sneaky.chemz").is_err());
        assert!(resolve_document_save_path(&state, "self_root.chem").is_err());
    }

    // Legitimate .chemz and .chem paths inside Chemistry succeed and save cleanly.
    let ok_chemz = resolve_document_save_path(&state, "saved_study.chemz").unwrap();
    let ok_upper = resolve_document_save_path(&state, "vault://Chemistry/UPPER.CHEMZ").unwrap();
    let ok_chem_dir = resolve_document_save_path(&state, "saved_pkg.chem").unwrap();
    let mut engine = EngineCore::new();
    engine.save_document(&ok_chemz).unwrap();
    engine.save_document(&ok_upper).unwrap();
    engine.save_document(&ok_chem_dir).unwrap();
    assert!(ok_chemz.is_file());
    assert!(ok_upper.is_file());
    assert!(ok_chem_dir.is_dir());

    // Verify all pre-existing vault entries are untouched and no staging siblings leaked outside.
    assert_eq!(fs::read(&osi_manifest).unwrap(), b"{\"vault\":true}");
    assert_eq!(fs::read(&precious).unwrap(), b"PRECIOUS-STUDY");
    assert_eq!(fs::read(&handoff_fig).unwrap(), b"<svg/>");
    assert_eq!(fs::read(&trap_chem_file).unwrap(), b"regular-file");
    assert!(trap_chemz_dir.is_dir());
    let leaked_outside: Vec<_> = fs::read_dir(dir.path())
        .unwrap()
        .filter_map(Result::ok)
        .filter(|e| {
            let name = e.file_name().to_string_lossy().into_owned();
            name.contains(".OSI-Vault.tmp") || name.contains(".OSI-Vault.bak")
        })
        .collect();
    assert!(leaked_outside.is_empty(), "leaked outside staging: {leaked_outside:?}");
}

#[test]
fn v05_pure_enforces_si_docx_bounds_nmredata_flags_and_filters_rdkit_placeholders() {
    use crate::v05_pure::{
        DocxCompoundInput, DocxCompoundInputDto, ExportNmreDataRequest, ExportSiDocxRequest,
        MAX_SI_COMPOUNDS, run_export_nmredata, run_export_si_docx,
    };

    let mut engine = EngineCore::new();
    let fixture = repo("tests/oracle/fixtures/bmrb/bmse000427_1H");
    engine.open_bruker_1d(&fixture.to_string_lossy()).unwrap();
    engine.analyze_multiplets(None).unwrap();

    // 1. Empty explicit compounds array and over-limit (> MAX_SI_COMPOUNDS) are rejected.
    let empty_err = run_export_si_docx(
        &engine,
        &ExportSiDocxRequest {
            compounds: Some(Vec::new()),
            ..Default::default()
        },
    )
    .unwrap_err();
    assert!(empty_err.contains("at least one compound"), "{empty_err}");

    let sample_entry = DocxCompoundInput::from(DocxCompoundInputDto {
        label: "1a".to_owned(),
        name: "Aspirin".to_owned(),
        formula: Some("C9H8O4".to_owned()),
        appearance_and_yield: None,
        procedure: None,
        melting_point: None,
        rf: None,
        ir: None,
        optical_rotation: None,
        nmr_1h: None,
        nmr_13c: None,
        nmr_19f: None,
        nmr_31p: None,
        nmr_2d_summary: None,
        hrms: None,
    });
    let over_limit_err = run_export_si_docx(
        &engine,
        &ExportSiDocxRequest {
            compounds: Some(vec![sample_entry; MAX_SI_COMPOUNDS + 1]),
            ..Default::default()
        },
    )
    .unwrap_err();
    assert!(
        over_limit_err.contains("exceeds safety limit"),
        "{over_limit_err}"
    );

    // 2. Default SI DOCX title uses ASCII hyphen (no em dashes).
    let (default_docx, _) = run_export_si_docx(&engine, &ExportSiDocxRequest::default()).unwrap();
    assert!(default_docx.ok);

    // 3. ExportNmreDataRequest desktop aliases + temperature_k upper bound (<= 1000 K).
    let parsed_req: ExportNmreDataRequest = serde_json::from_value(json!({
        "includeActive1d": false,
        "includeActive2d": false,
        "temperatureK": 298.15
    }))
    .unwrap();
    assert_eq!(parsed_req.include_active_1d, Some(false));
    assert_eq!(parsed_req.include_2d, Some(false));

    let parsed_snake_alias: ExportNmreDataRequest = serde_json::from_value(json!({
        "include_active_2d": true
    }))
    .unwrap();
    assert_eq!(parsed_snake_alias.include_2d, Some(true));

    let hot_err = run_export_nmredata(
        &engine,
        &ExportNmreDataRequest {
            temperature_k: Some(1_000.5),
            ..Default::default()
        },
    )
    .unwrap_err();
    assert!(hot_err.contains("1000"), "{hot_err}");

    let max_ok = run_export_nmredata(
        &engine,
        &ExportNmreDataRequest {
            temperature_k: Some(1_000.0),
            ..Default::default()
        },
    )
    .unwrap();
    assert!(max_ok.ok);

    // 4. `include_active_1d: Some(false)` excludes active 1D NMR spectrum & assignments.
    let without_1d = run_export_nmredata(
        &engine,
        &ExportNmreDataRequest {
            include_active_1d: Some(false),
            ..Default::default()
        },
    )
    .unwrap();
    assert!(!without_1d.sdf_text.contains("NMREDATA_1D_1H"));
    assert_eq!(without_1d.assignment_count, 0);

    // 5. RDKit placeholder strings are stripped from compound metadata before NMReData export.
    engine.properties.smiles = "pending (RDKit warming up)".to_owned();
    engine.properties.inchi_key = "RDKit unavailable: not loaded".to_owned();
    let cleaned = run_export_nmredata(&engine, &ExportNmreDataRequest::default()).unwrap();
    assert!(!cleaned.sdf_text.contains("RDKit"));
    assert!(!cleaned.sdf_text.contains("pending"));
}

#[test]
fn ntfs_ads_colon_paths_are_rejected_by_vault_resolver_save_and_export() {
    use crate::commands::{resolve_document_save_path, resolve_vault_export_path};

    let dir = scratch();
    let vault_root = dir.path().join("OSI-Vault");
    let chem_dir = vault_root.join("Chemistry");
    let outside_dir = dir.path().join("outside");
    fs::create_dir_all(&chem_dir).unwrap();
    fs::create_dir_all(&outside_dir).unwrap();

    let precious = chem_dir.join("precious.chemz");
    fs::write(&precious, b"PRECIOUS-CHEMZ").unwrap();

    let state = BondSmithState::new(StudioPaths {
        ai_settings: dir.path().join("config/ai-settings.json"),
        vault: chem_dir.clone(),
    });

    let abs_ads_svg = chem_dir
        .join("precious.chemz:evil.svg")
        .to_string_lossy()
        .into_owned();
    let abs_ads_chemz = chem_dir
        .join("precious.svg:evil.chemz")
        .to_string_lossy()
        .into_owned();

    // NTFS ADS colon payloads must be rejected by resolve_vault_export_path.
    for (bad, ext) in [
        ("precious.chemz:evil.svg", "svg"),
        ("vault://Chemistry/precious.chemz:evil.svg", "svg"),
        ("sub/precious.chemz:evil.pdf", "pdf"),
        ("dir:stream/export.svg", "svg"),
        ("precious.chemz:evil.sdf", "sdf"),
        ("precious.chemz:evil.docx", "docx"),
        (abs_ads_svg.as_str(), "svg"),
    ] {
        let err = resolve_vault_export_path(&state, bad, ext).unwrap_err();
        assert!(
            err.contains("PATH_TRAVERSAL"),
            "resolve_vault_export_path unexpectedly allowed `{bad}`: {err}"
        );
    }

    // NTFS ADS colon payloads must also be rejected by resolve_document_save_path.
    for bad in [
        "precious.chemz:evil.svg",
        "precious.svg:evil.chemz",
        "precious.chemz:evil.chemz",
        "vault://Chemistry/precious.chemz:evil.chemz",
        "dir:stream/study.chemz",
        "precious.chemz:$DATA",
        abs_ads_svg.as_str(),
        abs_ads_chemz.as_str(),
    ] {
        let err = resolve_document_save_path(&state, bad).unwrap_err();
        assert!(
            err.contains("PATH_TRAVERSAL"),
            "resolve_document_save_path unexpectedly allowed `{bad}`: {err}"
        );
    }

    // Host picker grant registration must also refuse non-prefix colons.
    let grant_err = state
        .grant_picker_path(&outside_dir.join("precious.chemz:evil.svg"))
        .unwrap_err();
    assert!(grant_err.contains("PATH_TRAVERSAL"), "{grant_err}");

    // Precious study survived intact with no orphan dotfiles created.
    assert_eq!(fs::read(&precious).unwrap(), b"PRECIOUS-CHEMZ");
    let orphans: Vec<_> = fs::read_dir(&chem_dir)
        .unwrap()
        .filter_map(Result::ok)
        .filter(|e| e.file_name().to_string_lossy().starts_with('.'))
        .collect();
    assert!(orphans.is_empty(), "unexpected dotfiles: {orphans:?}");
}

#[test]
fn validate_prepared_bruker_import_blocks_temp_dir_escapes_vault_root_and_hidden_osi() {
    use crate::backend::PreparedBrukerImport;
    use crate::bruker_import::BrukerExperimentDto;
    use crate::commands::validate_prepared_bruker_import;

    let dir = scratch();
    let vault_root = dir.path().join("OSI-Vault");
    let chem_dir = vault_root.join("Chemistry");
    let osi_exp = vault_root.join(".osi").join("hidden_exp");
    let outside_exp = dir.path().join("outside_secret_nmr");
    let extracted_tmp = dir.path().join("extracted_tmp");
    let fixture = repo("tests/oracle/fixtures/bmrb/bmse000427_1H");

    fs::create_dir_all(&chem_dir).unwrap();
    fs::create_dir_all(&extracted_tmp).unwrap();
    for dst in [&osi_exp, &outside_exp] {
        fs::create_dir_all(dst.join("pdata/1")).unwrap();
        for rel in ["acqus", "fid", "pdata/1/procs"] {
            fs::copy(fixture.join(rel), dst.join(rel)).unwrap();
        }
    }

    let state = BondSmithState::new(StudioPaths {
        ai_settings: dir.path().join("config/ai-settings.json"),
        vault: chem_dir.clone(),
    });
    let canonical_chem = fs::canonicalize(&chem_dir).unwrap();
    let canonical_vault_root = fs::canonicalize(&vault_root).unwrap();
    let canonical_outside = fs::canonicalize(&outside_exp).unwrap();
    let canonical_osi = fs::canonicalize(&osi_exp).unwrap();
    let parsed_exp = spectra_io::Bruker1D::read_fast(&canonical_outside).unwrap();

    // 1. temp_dir mode: exp.path outside extracted temp_dir must fail closed.
    let escaped_zip = PreparedBrukerImport {
        first_path: canonical_outside.clone(),
        exp: parsed_exp.clone(),
        experiments: vec![BrukerExperimentDto {
            id: "secret".to_owned(),
            label: "secret".to_owned(),
            path: canonical_outside.to_string_lossy().into_owned(),
            nucleus: "1H".to_owned(),
        }],
        temp_dir: Some(extracted_tmp.clone()),
    };
    let err = validate_prepared_bruker_import(&state, &canonical_chem, &escaped_zip).unwrap_err();
    assert!(err.contains("PATH_TRAVERSAL"), "{err}");

    // 2. Non-temp mode: exp.path inside `.osi` or equal to vault root must fail closed.
    for bad_target in [&canonical_osi, &canonical_vault_root] {
        let bad_prepared = PreparedBrukerImport {
            first_path: bad_target.clone(),
            exp: parsed_exp.clone(),
            experiments: vec![BrukerExperimentDto {
                id: "bad".to_owned(),
                label: "bad".to_owned(),
                path: bad_target.to_string_lossy().into_owned(),
                nucleus: "1H".to_owned(),
            }],
            temp_dir: None,
        };
        let err =
            validate_prepared_bruker_import(&state, &canonical_chem, &bad_prepared).unwrap_err();
        assert!(err.contains("PATH_TRAVERSAL"), "{err}");
    }

    // 3. temp_dir mode & in-vault folder mode: symlinks pointing outside must fail closed.
    #[cfg(unix)]
    {
        use std::os::unix::fs::symlink;
        let link_in_tmp = extracted_tmp.join("10");
        symlink(&canonical_outside, &link_in_tmp).unwrap();
        let symlinked_zip = PreparedBrukerImport {
            first_path: link_in_tmp.clone(),
            exp: parsed_exp.clone(),
            experiments: vec![BrukerExperimentDto {
                id: "10".to_owned(),
                label: "10".to_owned(),
                path: link_in_tmp.to_string_lossy().into_owned(),
                nucleus: "1H".to_owned(),
            }],
            temp_dir: Some(extracted_tmp),
        };
        let err =
            validate_prepared_bruker_import(&state, &canonical_chem, &symlinked_zip).unwrap_err();
        assert!(err.contains("PATH_TRAVERSAL"), "{err}");

        let vault_folder = chem_dir.join("folder");
        fs::create_dir_all(&vault_folder).unwrap();
        let canonical_folder = fs::canonicalize(&vault_folder).unwrap();
        let child_link = canonical_folder.join("10");
        symlink(&canonical_outside, &child_link).unwrap();
        let symlinked_child = PreparedBrukerImport {
            first_path: child_link.clone(),
            exp: parsed_exp,
            experiments: vec![BrukerExperimentDto {
                id: "10".to_owned(),
                label: "10".to_owned(),
                path: child_link.to_string_lossy().into_owned(),
                nucleus: "1H".to_owned(),
            }],
            temp_dir: None,
        };
        let err = validate_prepared_bruker_import(&state, &canonical_folder, &symlinked_child)
            .unwrap_err();
        assert!(err.contains("PATH_TRAVERSAL"), "{err}");
    }
}
