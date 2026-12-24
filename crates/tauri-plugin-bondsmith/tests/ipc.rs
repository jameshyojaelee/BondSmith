//! Drives the plugin through Tauri's mock IPC exactly as the host does: commands are addressed as
//! `plugin:bondsmith|<name>` with `client.ts`'s argument names, and the window is granted nothing
//! but `bondsmith:default`.
#![cfg(not(target_os = "ios"))]

use std::collections::BTreeMap;
use std::fs;
use std::io::Write as _;
use std::path::{Path, PathBuf};
use std::time::{Duration, Instant};

use serde_json::{Value, json};
use tauri::ipc::{CallbackFn, CapabilityBuilder, InvokeBody, InvokeResponseBody, RuntimeAuthority};
use tauri::test::{
    INVOKE_KEY, MockRuntime, get_ipc_response, mock_builder, mock_context, noop_assets,
};
use tauri::utils::acl::manifest::Manifest;
use tauri::utils::acl::{Permission, PermissionSet};
use tauri::webview::InvokeRequest;
use tauri::{App, Emitter, Manager, WebviewWindow, WebviewWindowBuilder};
use tauri_plugin_bondsmith::COMMANDS;
use tauri_plugin_bondsmith::backend::TempDirGuard;
use tauri_plugin_bondsmith::ipc_wire::{DisplayScenePacket, Nmr1Envelope};
use tauri_plugin_bondsmith::state::{BondSmithState, StudioPaths};
use uuid::Uuid;

/// `mock_context` has no plugin manifests, so register the one `build.rs` generates: an
/// `allow-<command>` per command plus the real `permissions/default.toml`.
fn context() -> tauri::Context<MockRuntime> {
    let permissions: BTreeMap<String, Permission> = COMMANDS
        .iter()
        .map(|command| {
            let id = format!("allow-{}", command.replace('_', "-"));
            let permission = json!({"identifier": id, "commands": {"allow": [command]}});
            (id, serde_json::from_value(permission).unwrap())
        })
        .collect();
    let default: toml::Value = toml::from_str(include_str!("../permissions/default.toml")).unwrap();
    let default: PermissionSet = serde_json::from_value(json!({
        "identifier": "default",
        "description": "default",
        "permissions": default["default"]["permissions"],
    }))
    .unwrap();
    let manifest = Manifest {
        default_permission: Some(default),
        permissions,
        permission_sets: BTreeMap::new(),
        global_scope_schema: None,
    };
    let mut context = mock_context(noop_assets());
    *context.runtime_authority_mut() = RuntimeAuthority::new(
        BTreeMap::from([("bondsmith".to_owned(), manifest)]),
        Default::default(),
    );
    context
}

fn host_with_paths(
    grant: bool,
    paths: StudioPaths,
) -> (App<MockRuntime>, WebviewWindow<MockRuntime>) {
    let app = mock_builder()
        .manage(BondSmithState::new(paths))
        .plugin(tauri_plugin_bondsmith::init())
        .build(context())
        .unwrap();
    if grant {
        app.add_capability(
            CapabilityBuilder::new("test")
                .window("main")
                .permission("bondsmith:default"),
        )
        .unwrap();
    }
    let window = WebviewWindowBuilder::new(&app, "main", Default::default())
        .build()
        .unwrap();
    (app, window)
}

fn scratch_vault() -> (TempDirGuard, PathBuf, PathBuf, StudioPaths) {
    let root = std::env::temp_dir().join(format!("bondsmith-ipc-vault-{}", Uuid::now_v7()));
    let vault_root = root.join("OSI-Vault");
    let chem_dir = vault_root.join("Chemistry");
    fs::create_dir_all(&chem_dir).unwrap();
    let paths = StudioPaths {
        ai_settings: root.join("config/ai-settings.json"),
        vault: chem_dir.clone(),
    };
    (TempDirGuard::new(root), vault_root, chem_dir, paths)
}

fn host(grant: bool) -> (App<MockRuntime>, WebviewWindow<MockRuntime>) {
    let app = mock_builder()
        .plugin(tauri_plugin_bondsmith::init())
        .build(context())
        .unwrap();
    if grant {
        app.add_capability(
            CapabilityBuilder::new("test")
                .window("main")
                .permission("bondsmith:default"),
        )
        .unwrap();
    }
    let window = WebviewWindowBuilder::new(&app, "main", Default::default())
        .build()
        .unwrap();
    (app, window)
}

fn call(
    window: &WebviewWindow<MockRuntime>,
    command: &str,
    args: Value,
) -> Result<InvokeResponseBody, Value> {
    get_ipc_response(
        window,
        InvokeRequest {
            cmd: format!("plugin:bondsmith|{command}"),
            callback: CallbackFn(0),
            error: CallbackFn(1),
            url: if cfg!(any(windows, target_os = "android")) {
                "http://tauri.localhost"
            } else {
                "tauri://localhost"
            }
            .parse()
            .unwrap(),
            body: InvokeBody::Json(args),
            headers: Default::default(),
            invoke_key: INVOKE_KEY.to_owned(),
        },
    )
}

fn json_reply(window: &WebviewWindow<MockRuntime>, command: &str, args: Value) -> Value {
    match call(window, command, args) {
        Ok(InvokeResponseBody::Json(body)) => serde_json::from_str(&body).unwrap(),
        Ok(InvokeResponseBody::Raw(_)) => panic!("{command}: expected JSON, got raw bytes"),
        Err(e) => panic!("{command}: {e}"),
    }
}

fn raw_reply(window: &WebviewWindow<MockRuntime>, command: &str, args: Value) -> Vec<u8> {
    match call(window, command, args) {
        Ok(InvokeResponseBody::Raw(bytes)) => bytes,
        Ok(InvokeResponseBody::Json(_)) => panic!("{command}: expected raw bytes, got JSON"),
        Err(e) => panic!("{command}: {e}"),
    }
}

#[test]
fn studio_session_over_plugin_ipc() {
    let (app, w) = host(true);

    let status = json_reply(&w, "get_runtime_status", json!({}));
    assert_eq!(status["app_name"], "BondSmith");
    assert_eq!(status["linux_guard"]["notice"], Value::Null);

    // Draw: binary scene, then an edit.
    let scene = raw_reply(
        &w,
        "draw_get_scene_binary",
        json!({"styleId": "acs_journal_14_4pt"}),
    );
    let before = DisplayScenePacket::decode(&scene)
        .unwrap()
        .hit_entries
        .len();
    let op = json!({"op": "bond_at_point", "x": 300.0, "y": 300.0});
    assert_eq!(
        json_reply(&w, "draw_apply_edit", json!({"op": op}))["ok"],
        true
    );
    let scene = raw_reply(&w, "draw_get_scene_binary", json!({"styleId": null}));
    assert_eq!(
        DisplayScenePacket::decode(&scene)
            .unwrap()
            .hit_entries
            .len(),
        before + 3
    );

    // NMR: Bruker folder import (outside OSI Vault) is refused until host-granted, then succeeds.
    let bruker = std::fs::canonicalize(
        Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../../tests/oracle/fixtures/bmrb/bmse000427_1H"),
    )
    .unwrap();
    let refused = call(&w, "spectra_import_path", json!({"path": bruker})).unwrap_err();
    assert!(refused.to_string().contains("PATH_TRAVERSAL"), "{refused}");
    app.state::<BondSmithState>()
        .grant_picker_path(&bruker)
        .unwrap();
    let loaded = json_reply(&w, "spectra_import_path", json!({"path": bruker}));
    assert_eq!(loaded["vendor"], "bruker");
    assert_eq!(loaded["experiments"].as_array().unwrap().len(), 1);
    let req = json!({
        "num_bins": 512, "ppm_left": 10.0, "ppm_right": 0.0, "ph0_deg": 15.0, "ph1_deg": 0.0,
        "pivot_ppm": 5.0, "arpls_enabled": true, "arpls_log10_lambda": 6.0,
        "solvent_ref_ppm": null, "dragging_phase": true
    });
    let frame = raw_reply(&w, "drag_phase_frame", json!({"req": req}));
    assert_eq!(Nmr1Envelope::decode(&frame).unwrap().num_bins(), 512);

    // Payloads for plugin:osi-platform, with the arguments client.ts sends.
    let clip = json_reply(
        &w,
        "clipboard_serialize_ios",
        json!({"profile": "universal_mac_pdf14"}),
    );
    assert!(clip["pdfBase64"].is_string() && clip["customDataBase64"].is_string());
    assert_eq!(
        clip,
        json_reply(
            &w,
            "clipboard_copy",
            json!({"profile": "universal_mac_pdf14"})
        )
    );
    let args = json!({
        "kind": "spectrum", "format": "svg", "transparentBg": true,
        "insetPpmHigh": null, "insetPpmLow": null
    });
    assert_eq!(
        json_reply(&w, "export_payload_bytes", args)["mime_type"],
        "image/svg+xml"
    );
    let svg = json_reply(&w, "export_open_in_figsmith", json!({}));
    assert_eq!(svg["mime_type"], "image/svg+xml");
    let study = json_reply(&w, "study_export_bytes", json!({"saveAs": true}));
    assert_eq!(study["study"], Value::Null);
    assert_eq!(json_reply(&w, "document_is_dirty", json!({})), true);
    json_reply(&w, "document_mark_clean", json!({}));
    assert_eq!(json_reply(&w, "document_is_dirty", json!({})), false);

    // The host's memory warning reaches the engine: nothing is left to undo.
    app.emit("osi:memory-warning", ()).unwrap();
    let undo = || {
        json_reply(
            &w,
            "draw_apply_action",
            json!({"action": "history.undo", "targetId": null}),
        )
    };
    let deadline = Instant::now() + Duration::from_secs(5);
    while undo()["ok"] == true {
        // The first poll may win the race and undo the one edit; redo it so the next can tell.
        json_reply(
            &w,
            "draw_apply_action",
            json!({"action": "history.redo", "targetId": null}),
        );
        assert!(
            Instant::now() < deadline,
            "undo history survived the memory warning"
        );
        std::thread::sleep(Duration::from_millis(20));
    }
}

#[test]
fn other_spectrum_formats_and_lab_examples_load() {
    let (app, w) = host(true);
    let path = std::env::temp_dir().join(format!("bondsmith-ipc-{}.csv", std::process::id()));
    let rows: String = (0..2000)
        .map(|i| {
            let ppm = 10.0 - f64::from(i) * 0.005;
            format!("{ppm},{}\n", 1.0 / (1.0 + ((ppm - 7.26) / 0.02).powi(2)))
        })
        .collect();
    std::fs::write(&path, format!("ppm,intensity\n{rows}")).unwrap();

    // Outside temp path requires an explicit host picker grant before IPC access.
    let refused = call(&w, "spectra_import_path", json!({"path": path})).unwrap_err();
    assert!(refused.to_string().contains("PATH_TRAVERSAL"), "{refused}");
    app.state::<BondSmithState>()
        .grant_picker_path(&path)
        .unwrap();

    let loaded = json_reply(&w, "spectra_import_path", json!({"path": path}));
    assert_eq!(loaded["vendor"], "csv_tsv");
    assert_eq!(loaded["experiments"], json!([]));
    let overlay = json_reply(&w, "spectra_load_overlay_path", json!({"path": path}));
    assert!(!overlay["ppmPoints"].as_array().unwrap().is_empty());
    std::fs::remove_file(&path).unwrap();

    let example = json_reply(
        &w,
        "study_open_lab_example",
        json!({"exampleId": "suzuki_scheme"}),
    );
    assert_eq!(example["id"], "suzuki_scheme");
    assert_eq!(example["study"]["dirty"], false);
}

#[test]
fn desktop_only_and_ungranted_commands_are_refused() {
    let (_app, granted) = host(true);
    for command in ["mcp_get_hub_info", "study_save_dialog", "app_check_update"] {
        assert!(call(&granted, command, json!({})).is_err(), "{command}");
    }
    let args = json!({"req": {"provider": "claude_cli"}});
    let refused = call(&granted, "ai_save_settings", args).unwrap_err();
    assert!(refused.to_string().contains("Desktop only"), "{refused}");

    let (_app, ungranted) = host(false);
    let denied = call(&ungranted, "study_state", json!({})).unwrap_err();
    assert!(denied.to_string().contains("not allowed"), "{denied}");
}

#[test]
fn v05_pure_compute_commands_work_over_plugin_ipc_and_preserve_vault_confinement() {
    let (_app, w) = host(true);

    // 1. LaTeX chemfig export
    let cf = json_reply(
        &w,
        "chem_export_chemfig",
        json!({"req": {"format": "chemfig", "standalone": false}}),
    );
    assert_eq!(cf["ok"], true);
    assert!(cf["latex"].as_str().unwrap().contains("\\chemfig{"));

    // 2. FAIR NMReData v2.0 export (in-memory) + outside path refused
    let nmre = json_reply(
        &w,
        "chem_export_nmredata",
        json!({"req": {"solvent": "CDCl3", "level": 0}}),
    );
    assert_eq!(nmre["ok"], true);
    assert!(
        nmre["sdf_text"]
            .as_str()
            .unwrap()
            .contains("NMREDATA_VERSION")
    );
    assert!(
        nmre["provenance_id"]
            .as_str()
            .unwrap()
            .starts_with("SHA256=")
    );

    let refused_nmre = call(
        &w,
        "chem_export_nmredata",
        json!({"req": {"path": "/tmp/outside-escape.sdf"}}),
    )
    .unwrap_err();
    assert!(
        refused_nmre.to_string().contains("PATH_TRAVERSAL"),
        "{refused_nmre}"
    );

    // 3. Supporting Information .docx (in-memory base64) + outside path refused
    let docx = json_reply(
        &w,
        "chem_export_si_docx",
        json!({"req": {
            "manuscript_title": "IPC SI Test",
            "authors": ["A. Chemist", "B. Spectroscopist"],
            "journal_style": "jacs_acs"
        }}),
    );
    assert_eq!(docx["ok"], true);
    assert_eq!(docx["kind"], "docx");
    assert!(docx["bytes_base64"].as_str().unwrap().len() > 100);

    let refused_docx = call(
        &w,
        "chem_export_si_docx",
        json!({"req": {
            "manuscript_title": "Escape Test",
            "output_path": "../escape.docx"
        }}),
    )
    .unwrap_err();
    assert!(
        refused_docx.to_string().contains("PATH_TRAVERSAL"),
        "{refused_docx}"
    );

    // 4. HELM biopolymer builder
    let helm = json_reply(
        &w,
        "chem_build_helm_biopolymer",
        json!({"req": {"sequence": "AGS", "kind": "peptide", "cyclic": false}}),
    );
    assert_eq!(helm["formula"], "C8H15N3O5");
    assert_eq!(helm["monomer_count"], 3);

    // 5. Fulmer (2010) trace-impurity detector
    let imp = json_reply(
        &w,
        "nmr_detect_impurities",
        json!({"req": {
            "solvent": "CDCl3",
            "nucleus": "1H",
            "peaks": [
                {"ppm": 4.12, "intensity": 0.4},
                {"ppm": 2.05, "intensity": 0.7},
                {"ppm": 1.26, "intensity": 0.6}
            ]
        }}),
    );
    assert_eq!(imp["solvent"], "CDCl3");
    assert!(
        imp["matches"]
            .as_array()
            .unwrap()
            .iter()
            .any(|m| m["short_name"] == "EtOAc" && m["multi_signal_confirmed"] == true)
    );

    // 6. 1D line-shape deconvolution
    let axis: Vec<f64> = (0..251).map(|i| 3.5 - i as f64 * 0.004).collect();
    let spec: Vec<f64> = axis
        .iter()
        .map(|&x| {
            let d = (x - 3.0) / 0.015;
            1.0 / (1.0 + d * d)
        })
        .collect();
    let dec = json_reply(
        &w,
        "nmr_deconvolve_region",
        json!({"req": {
            "ppm_axis": axis,
            "spectrum": spec,
            "ppm_high": 3.3,
            "ppm_low": 2.7,
            "model": "lorentzian",
            "sfo1_mhz": 500.0
        }}),
    );
    assert_eq!(dec["converged"], true);
    assert_eq!(dec["components"].as_array().unwrap().len(), 1);
    assert!(dec["r_squared"].as_f64().unwrap() > 0.99);

    // Ungranted window cannot invoke the new commands either.
    let (_app2, ungranted) = host(false);
    for cmd in [
        "chem_export_chemfig",
        "chem_export_nmredata",
        "chem_export_si_docx",
        "chem_build_helm_biopolymer",
        "nmr_detect_impurities",
        "nmr_deconvolve_region",
    ] {
        let denied = call(&ungranted, cmd, json!({})).unwrap_err();
        assert!(
            denied.to_string().contains("not allowed"),
            "{cmd}: {denied}"
        );
    }
}

#[test]
fn document_save_and_figure_exports_protect_vault_root_and_enforce_extensions_over_ipc() {
    let (guard, vault_root, chem_dir, paths) = scratch_vault();
    let handoff_dir = vault_root.join("Handoff");
    let osi_dir = vault_root.join(".osi");
    let trap_chemz_dir = chem_dir.join("trap_dir.chemz");
    fs::create_dir_all(&handoff_dir).unwrap();
    fs::create_dir_all(&osi_dir).unwrap();
    fs::create_dir_all(&trap_chemz_dir).unwrap();

    let osi_manifest = osi_dir.join("manifest.json");
    let precious = chem_dir.join("precious.chemz");
    let handoff_keep = handoff_dir.join("keep.svg");
    let trap_chem_file = chem_dir.join("trap_file.chem");
    fs::write(&osi_manifest, b"{\"vault\":\"intact\"}").unwrap();
    fs::write(&precious, b"PRECIOUS-CHEMZ-BYTES").unwrap();
    fs::write(&handoff_keep, b"<svg>keep</svg>").unwrap();
    fs::write(&trap_chem_file, b"not-a-dir").unwrap();

    let (app, w) = host_with_paths(true, paths);
    assert_eq!(app.state::<BondSmithState>().paths.vault, chem_dir);

    // Destructive document_save targets (vault root, bare vault dirs, wrong extensions, mismatched
    // file/dir types) must fail cleanly without touching any vault contents.
    for bad_path in [
        vault_root.to_string_lossy().into_owned(),
        fs::canonicalize(&vault_root)
            .unwrap()
            .to_string_lossy()
            .into_owned(),
        "vault://Chemistry".to_owned(),
        "vault://Handoff".to_owned(),
        "notes.txt".to_owned(),
        "trap_dir.chemz".to_owned(),
        "trap_file.chem".to_owned(),
    ] {
        assert!(
            call(&w, "document_save", json!({"path": bad_path})).is_err(),
            "document_save should refuse `{bad_path}`"
        );
    }

    // Export commands must refuse overwriting .chemz studies or mismatched extensions.
    let bad_struct = call(
        &w,
        "export_structure_with_options",
        json!({
            "format": "svg",
            "path": "precious.chemz",
            "transparentBg": true,
            "outlineText": false,
            "dpi": 300
        }),
    )
    .unwrap_err();
    assert!(bad_struct.to_string().contains("expected `.svg`"), "{bad_struct}");

    let bad_struct_png = call(
        &w,
        "export_structure_with_options",
        json!({
            "format": "png600",
            "path": "wrong.svg",
            "transparentBg": true,
            "outlineText": false,
            "dpi": 600
        }),
    )
    .unwrap_err();
    assert!(
        bad_struct_png.to_string().contains("expected `.png`"),
        "{bad_struct_png}"
    );

    // Load a 1D spectrum so spectra_export_figure reaches path validation and export.
    let bruker = fs::canonicalize(
        Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../../tests/oracle/fixtures/bmrb/bmse000427_1H"),
    )
    .unwrap();
    app.state::<BondSmithState>()
        .grant_picker_path(&bruker)
        .unwrap();
    json_reply(&w, "spectra_import_path", json!({"path": bruker}));

    let bad_spec = call(
        &w,
        "spectra_export_figure",
        json!({
            "format": "pdf",
            "path": "precious.chemz",
            "transparentBg": true,
            "insetPpmHigh": null,
            "insetPpmLow": null
        }),
    )
    .unwrap_err();
    assert!(bad_spec.to_string().contains("expected `.pdf`"), "{bad_spec}");

    // Valid saves and matching-extension figure exports succeed inside the vault.
    let saved_zip = json_reply(&w, "document_save", json!({"path": "ok_study.chemz"}));
    assert_eq!(saved_zip["ok"], true);
    assert!(chem_dir.join("ok_study.chemz").is_file());

    let saved_dir = json_reply(&w, "document_save", json!({"path": "ok_pkg.chem"}));
    assert_eq!(saved_dir["ok"], true);
    assert!(chem_dir.join("ok_pkg.chem").is_dir());

    let ok_svg = json_reply(
        &w,
        "export_structure_with_options",
        json!({
            "format": "svg",
            "path": "structure_ok.svg",
            "transparentBg": true,
            "outlineText": false,
            "dpi": 300
        }),
    );
    assert_eq!(ok_svg["ok"], true);
    assert!(
        fs::read_to_string(chem_dir.join("structure_ok.svg"))
            .unwrap()
            .contains("<svg")
    );

    let ok_spec_pdf = json_reply(
        &w,
        "spectra_export_figure",
        json!({
            "format": "pdf",
            "path": "spectrum_ok.pdf",
            "transparentBg": true,
            "insetPpmHigh": null,
            "insetPpmLow": null
        }),
    );
    assert_eq!(ok_spec_pdf["ok"], true);
    assert!(
        fs::read(chem_dir.join("spectrum_ok.pdf"))
            .unwrap()
            .starts_with(b"%PDF")
    );

    // Every pre-existing vault asset survived completely intact.
    assert_eq!(fs::read(&osi_manifest).unwrap(), b"{\"vault\":\"intact\"}");
    assert_eq!(fs::read(&precious).unwrap(), b"PRECIOUS-CHEMZ-BYTES");
    assert_eq!(fs::read(&handoff_keep).unwrap(), b"<svg>keep</svg>");
    assert_eq!(fs::read(&trap_chem_file).unwrap(), b"not-a-dir");
    assert!(trap_chemz_dir.is_dir());
    let leaked_outside: Vec<_> = fs::read_dir(guard.path())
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
fn spectra_import_bruker_zip_and_multi_exp_folder_allow_open_bruker_1d_over_ipc() {
    let (guard, _vault_root, chem_dir, paths) = scratch_vault();
    let fixtures = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/oracle/fixtures/bmrb");

    // 1. Build a multi-experiment Bruker .zip inside the OSI Vault (no picker grant needed).
    let zip_path = chem_dir.join("multi_run.zip");
    {
        let file = fs::File::create(&zip_path).unwrap();
        let mut writer = zip::ZipWriter::new(file);
        let opts = zip::write::SimpleFileOptions::default()
            .compression_method(zip::CompressionMethod::Stored);
        for exp in ["bmse000427_1H", "bmse000001_13C"] {
            for rel in ["acqus", "fid", "pdata/1/procs"] {
                let bytes = fs::read(fixtures.join(exp).join(rel)).unwrap();
                writer.start_file(format!("{exp}/{rel}"), opts).unwrap();
                writer.write_all(&bytes).unwrap();
            }
        }
        writer.finish().unwrap();
    }

    let (app, w) = host_with_paths(true, paths);
    let imported = json_reply(&w, "spectra_import_path", json!({"path": "multi_run.zip"}));
    assert_eq!(imported["vendor"], "bruker");
    let exps = imported["experiments"].as_array().unwrap();
    assert_eq!(exps.len(), 2);

    // Every extracted experiment directory in the temp folder must open cleanly via open_bruker_1d.
    let mut opened_nuclei = Vec::new();
    for exp in exps {
        let exp_path = exp["path"].as_str().unwrap();
        let opened = json_reply(
            &w,
            "open_bruker_1d",
            json!({"folderPath": exp_path, "markDirty": false}),
        );
        opened_nuclei.push(opened["nucleus"].as_str().unwrap().to_owned());

        // Least privilege: extracted Bruker temp grants must NOT unlock general document_open.
        let refused_doc = call(&w, "document_open", json!({"path": exp_path})).unwrap_err();
        assert!(
            refused_doc.to_string().contains("PATH_TRAVERSAL"),
            "{refused_doc}"
        );
    }
    opened_nuclei.sort();
    assert_eq!(opened_nuclei, vec!["13C".to_owned(), "1H".to_owned()]);

    // 2. Host-picked multi-experiment parent folder outside the vault unlocks its child
    //    experiment folders for open_bruker_1d without unlocking ungranted siblings.
    let outside_parent = guard.path().join("outside_sample");
    let ungranted_sibling = guard.path().join("outside_ungranted_99");
    for (dst, src_name) in [
        (outside_parent.join("10"), "bmse000427_1H"),
        (outside_parent.join("11"), "bmse000001_13C"),
        (ungranted_sibling.clone(), "bmse000427_1H"),
    ] {
        fs::create_dir_all(dst.join("pdata/1")).unwrap();
        for rel in ["acqus", "fid", "pdata/1/procs"] {
            fs::copy(fixtures.join(src_name).join(rel), dst.join(rel)).unwrap();
        }
    }

    app.state::<BondSmithState>()
        .grant_picker_path(&outside_parent)
        .unwrap();
    let folder_import = json_reply(
        &w,
        "spectra_import_path",
        json!({"path": outside_parent}),
    );
    let folder_exps = folder_import["experiments"].as_array().unwrap();
    assert_eq!(folder_exps.len(), 2);
    for exp in folder_exps {
        let exp_path = exp["path"].as_str().unwrap();
        let opened = json_reply(
            &w,
            "open_bruker_1d",
            json!({"folderPath": exp_path, "markDirty": false}),
        );
        assert!(
            matches!(opened["nucleus"].as_str(), Some("1H" | "13C")),
            "unexpected nucleus: {opened}"
        );
    }

    let refused_sibling = call(
        &w,
        "open_bruker_1d",
        json!({"folderPath": ungranted_sibling, "markDirty": false}),
    )
    .unwrap_err();
    assert!(
        refused_sibling.to_string().contains("PATH_TRAVERSAL"),
        "{refused_sibling}"
    );
}

#[test]
fn spectra_import_path_rejects_child_symlink_parent_climb_and_ntfs_ads_over_ipc() {
    let fixtures = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/oracle/fixtures/bmrb");
    let copy_bmrb_exp = |dst: &Path, src_name: &str| {
        fs::create_dir_all(dst.join("pdata/1")).unwrap();
        for rel in ["acqus", "fid", "pdata/1/procs"] {
            fs::copy(fixtures.join(src_name).join(rel), dst.join(rel)).unwrap();
        }
    };

    // 1. Child symlink `OSI-Vault/Chemistry/folder/10 -> /outside/secret_nmr` (and mixed folder
    //    or file-level symlink) must be rejected by `spectra_import_path` and NEVER granted.
    #[cfg(unix)]
    {
        use std::os::unix::fs::symlink;

        let (guard, _vault_root, chem_dir, paths) = scratch_vault();
        let outside_secret = guard.path().join("outside").join("secret_nmr");
        copy_bmrb_exp(&outside_secret, "bmse000427_1H");

        let folder = chem_dir.join("folder");
        fs::create_dir_all(&folder).unwrap();
        let child_link = folder.join("10");
        symlink(&outside_secret, &child_link).unwrap();

        let mixed = chem_dir.join("folder_mixed");
        copy_bmrb_exp(&mixed.join("11"), "bmse000001_13C");
        symlink(&outside_secret, mixed.join("10")).unwrap();

        let file_link_exp = chem_dir.join("folder_file_link").join("10");
        fs::create_dir_all(file_link_exp.join("pdata/1")).unwrap();
        fs::copy(
            fixtures.join("bmse000427_1H/acqus"),
            file_link_exp.join("acqus"),
        )
        .unwrap();
        fs::copy(
            fixtures.join("bmse000427_1H/pdata/1/procs"),
            file_link_exp.join("pdata/1/procs"),
        )
        .unwrap();
        symlink(outside_secret.join("fid"), file_link_exp.join("fid")).unwrap();

        let (app, w) = host_with_paths(true, paths);

        for target in ["folder", "vault://Chemistry/folder"] {
            assert!(
                call(&w, "spectra_import_path", json!({"path": target})).is_err(),
                "child symlink folder `{target}` must be rejected by spectra_import_path"
            );
        }

        for target in ["folder/10", "folder_file_link"] {
            let err = call(&w, "spectra_import_path", json!({"path": target})).unwrap_err();
            assert!(
                err.to_string().contains("PATH_TRAVERSAL"),
                "expected PATH_TRAVERSAL for `{target}`, got: {err}"
            );
        }

        // Direct open_bruker_1d must also reject Bruker experiment directories containing
        // file-level symlinks (acqus/fid/pdata/1/1r) so out-of-vault bytes cannot be read.
        let direct_open_err = call(
            &w,
            "open_bruker_1d",
            json!({"folderPath": "folder_file_link/10", "markDirty": false}),
        )
        .unwrap_err();
        assert!(
            direct_open_err.to_string().contains("PATH_TRAVERSAL"),
            "direct open_bruker_1d on file-symlink exp must fail with PATH_TRAVERSAL, got: {direct_open_err}"
        );

        let state = app.state::<BondSmithState>();
        assert!(
            state.bruker_experiment_grants.lock().unwrap().is_empty(),
            "rejected symlink imports must never grant any Bruker experiment path"
        );
        assert!(
            state.engine.lock().unwrap().bruker_summary().is_none(),
            "rejected symlink imports must never load a spectrum into EngineCore"
        );

        // Even in a mixed folder containing one legitimate sibling (`11`) and one escaping child
        // symlink (`10 -> /outside/secret_nmr`), the symlink target must NEVER be returned or granted.
        if let Ok(InvokeResponseBody::Json(body)) =
            call(&w, "spectra_import_path", json!({"path": "folder_mixed"}))
        {
            let loaded: Value = serde_json::from_str(&body).unwrap();
            let exps = loaded["experiments"].as_array().unwrap();
            assert_eq!(exps.len(), 1, "only legitimate sibling 11 may be discovered: {exps:?}");
            assert!(
                !exps[0]["path"].as_str().unwrap().ends_with("/10"),
                "symlink child 10 must never be listed: {exps:?}"
            );
        }
        let canon_outside = fs::canonicalize(&outside_secret).unwrap();
        assert!(
            !state
                .bruker_experiment_grants
                .lock()
                .unwrap()
                .contains(&canon_outside),
            "outside symlink target must never enter bruker_experiment_grants"
        );

        for target in [
            outside_secret.to_string_lossy().into_owned(),
            child_link.to_string_lossy().into_owned(),
            "folder/10".to_owned(),
            "folder_mixed/10".to_owned(),
        ] {
            let open_err = call(
                &w,
                "open_bruker_1d",
                json!({"folderPath": target, "markDirty": false}),
            )
            .unwrap_err();
            assert!(
                open_err.to_string().contains("PATH_TRAVERSAL"),
                "open_bruker_1d unexpectedly opened `{target}`: {open_err}"
            );
        }
    }

    // 2. Parent-climb out of `OSI-Vault` (Bruker files placed in the ancestor above OSI-Vault)
    //    must be rejected by `spectra_import_path` and NEVER granted.
    {
        let (guard, _vault_root, chem_dir, paths) = scratch_vault();
        copy_bmrb_exp(guard.path(), "bmse000427_1H");

        let sub_dir = chem_dir.join("sub");
        fs::create_dir_all(&sub_dir).unwrap();
        fs::write(chem_dir.join("dummy.txt"), b"placeholder").unwrap();

        let (app, w) = host_with_paths(true, paths);

        for target in ["sub", "vault://Chemistry/sub", "dummy.txt"] {
            let err = call(&w, "spectra_import_path", json!({"path": target})).unwrap_err();
            let err_str = err.to_string();
            assert!(
                err_str.contains("PATH_TRAVERSAL")
                    || err_str.contains("No Bruker 1D experiment found"),
                "parent-climb out of OSI-Vault for `{target}` must be blocked before reading outside files, got: {err_str}"
            );
            assert!(
                !err_str.contains("Bruker 1D read failed"),
                "parent-climb out of OSI-Vault for `{target}` must never attempt Bruker1D::read_fast outside vault: {err_str}"
            );
        }

        let state = app.state::<BondSmithState>();
        assert!(
            state.bruker_experiment_grants.lock().unwrap().is_empty(),
            "parent-climb out of OSI-Vault must never grant any Bruker experiment path"
        );
        assert!(
            state.engine.lock().unwrap().bruker_summary().is_none(),
            "parent-climb out of OSI-Vault must never load a spectrum into EngineCore"
        );

        let open_outside = call(
            &w,
            "open_bruker_1d",
            json!({"folderPath": guard.path(), "markDirty": false}),
        )
        .unwrap_err();
        assert!(
            open_outside.to_string().contains("PATH_TRAVERSAL"),
            "{open_outside}"
        );
    }

    // 3. Parent-climb up to `OSI-Vault` root itself must also be rejected and never granted.
    {
        let (_guard, vault_root, chem_dir, paths) = scratch_vault();
        copy_bmrb_exp(&vault_root, "bmse000427_1H");
        fs::create_dir_all(chem_dir.join("inner_sub")).unwrap();

        let (app, w) = host_with_paths(true, paths);
        let err = call(&w, "spectra_import_path", json!({"path": "inner_sub"})).unwrap_err();
        let err_str = err.to_string();
        assert!(
            err_str.contains("PATH_TRAVERSAL")
                || err_str.contains("No Bruker 1D experiment found"),
            "parent-climb to vault root must be blocked before reading vault root, got: {err_str}"
        );
        assert!(
            !err_str.contains("Bruker 1D read failed"),
            "parent-climb to vault root must never read vault root files: {err_str}"
        );
        assert!(
            app.state::<BondSmithState>()
                .bruker_experiment_grants
                .lock()
                .unwrap()
                .is_empty()
        );
    }

    // 4. NTFS ADS colon (`precious.chemz:evil.svg` etc.) must be rejected over IPC for save and
    //    export commands without touching `precious.chemz` or creating orphan dotfiles.
    {
        let (_guard, _vault_root, chem_dir, paths) = scratch_vault();
        let precious = chem_dir.join("precious.chemz");
        fs::write(&precious, b"PRECIOUS-CHEMZ-IPC").unwrap();

        let (_app, w) = host_with_paths(true, paths);

        let ads_struct = call(
            &w,
            "export_structure_with_options",
            json!({
                "format": "svg",
                "path": "precious.chemz:evil.svg",
                "transparentBg": true,
                "outlineText": false,
                "dpi": 300
            }),
        )
        .unwrap_err();
        assert!(ads_struct.to_string().contains("PATH_TRAVERSAL"), "{ads_struct}");

        for bad_save in ["precious.chemz:evil.svg", "precious.svg:evil.chemz"] {
            let ads_save = call(&w, "document_save", json!({"path": bad_save})).unwrap_err();
            assert!(ads_save.to_string().contains("PATH_TRAVERSAL"), "{ads_save}");
        }

        let ads_nmre = call(
            &w,
            "chem_export_nmredata",
            json!({"req": {"path": "precious.chemz:evil.sdf"}}),
        )
        .unwrap_err();
        assert!(ads_nmre.to_string().contains("PATH_TRAVERSAL"), "{ads_nmre}");

        let ads_docx = call(
            &w,
            "chem_export_si_docx",
            json!({"req": {"output_path": "precious.chemz:evil.docx"}}),
        )
        .unwrap_err();
        assert!(ads_docx.to_string().contains("PATH_TRAVERSAL"), "{ads_docx}");

        assert_eq!(fs::read(&precious).unwrap(), b"PRECIOUS-CHEMZ-IPC");
        let orphans: Vec<_> = fs::read_dir(&chem_dir)
            .unwrap()
            .filter_map(Result::ok)
            .filter(|e| e.file_name().to_string_lossy().starts_with('.'))
            .collect();
        assert!(orphans.is_empty(), "unexpected dotfiles: {orphans:?}");
    }
}
