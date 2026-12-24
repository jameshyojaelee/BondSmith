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

/// Commands `client.ts` never sends inside the iOS host: native dialogs, the updater, the MCP hub
/// and Finder launches. Everything else it can invoke must be served by this plugin.
const DESKTOP_ONLY: &[&str] = &[
    "app_check_update",
    "app_consume_pending_open_paths",
    "app_download_and_open_update",
    "app_open_guide_book",
    "app_open_releases_page",
    "chem_export_format_dialog",
    "chem_export_xyz_dialog",
    "export_structure_dialog",
    "mcp_get_hub_info",
    "mcp_install_client_config",
    "mcp_toggle_live_bridge",
    "spectra_load_overlay_dialog",
    "spectra_open_multi_vendor_dialog",
    "spectra_pick_bruker_folder",
    "study_open_dialog",
    "study_save_dialog",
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
    let invoked: BTreeSet<&str> = client
        .split("studioInvoke")
        .skip(1)
        .filter_map(|call| {
            let args = call.split_once('(')?.1.trim_start();
            args.strip_prefix('"')?.split('"').next()
        })
        .collect();
    assert!(
        invoked.len() > 80,
        "client.ts parse found {}",
        invoked.len()
    );
    let missing: Vec<&&str> = invoked
        .iter()
        .filter(|c| !listed.contains(**c) && !DESKTOP_ONLY.contains(c))
        .collect();
    assert!(
        missing.is_empty(),
        "client.ts calls {missing:?}, not in this plugin"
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
        ("mol_v2000", "from chem draw.mol", vec!["from chem draw"]),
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
        "sub/.osi/secret.json",
        "sub/.osi./secret.json",
        "sub/.osi /secret.json",
        "vault://",
        "vault:///etc/passwd",
        "vault://../secret.chemz",
        "vault://Chemistry/../.osi/index.json",
        "vault://.osi/manifest.json",
        "vault://.osi./manifest.json",
        "vault://.osi /manifest.json",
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

    // 2. Hidden `.osi/` paths (including Windows NTFS `.osi.` / `.osi ` variants) are refused.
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
        "vault://.osi./manifest.json".to_owned(),
        "vault://.osi /manifest.json".to_owned(),
        ".osi./index.json".to_owned(),
        ".osi /index.json".to_owned(),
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
    assert!(state.grant_picker_path(Path::new("relative.chemz")).is_err());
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
        state.resolve_document_path("escape_file.chemz").unwrap_err(),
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
    let osi_err = state
        .resolve_document_path("osi_pivot.json")
        .unwrap_err();
    assert!(osi_err.contains("PATH_TRAVERSAL"), "{osi_err}");
}

#[test]
fn overlay_trace_palette_matches_osi_v2_okabe_ito() {
    assert_eq!(
        OVERLAY_TRACE_PALETTE,
        [
            "#E69F00",
            "#56B4E9",
            "#009E73",
            "#0072B2",
            "#D55E00",
            "#CC79A7",
            "#F0E442",
            "#000000",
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
