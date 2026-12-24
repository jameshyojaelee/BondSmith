//! Drives the plugin through Tauri's mock IPC exactly as the host does: commands are addressed as
//! `plugin:bondsmith|<name>` with `client.ts`'s argument names, and the window is granted nothing
//! but `bondsmith:default`.
#![cfg(not(target_os = "ios"))]

use std::collections::BTreeMap;
use std::path::Path;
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
use tauri_plugin_bondsmith::ipc_wire::{DisplayScenePacket, Nmr1Envelope};
use tauri_plugin_bondsmith::state::BondSmithState;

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
