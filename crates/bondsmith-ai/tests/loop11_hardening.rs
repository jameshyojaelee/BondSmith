//! Loop 11 hardening regression tests for `bondsmith-ai`:
//! - P0-BS2-1: SSRF blocklist (RFC1918, CGNAT, AWS IMDSv2 IPv6, GCP metadata)
//! - P0-BS2-2: `PrivacyTier::StrictOffline` egress block & `SummaryOnly`/`StrictOffline` path redaction
//! - P1-BS2-5: strict recursive `UNKNOWN_ARGUMENT` rejection including `anyOf`/`oneOf` nullable objects
//! - P0-BS11-2: unified `OsiMoleculeV1` provenance sidecar from MCP `export_publication_figure`

use std::fs;
use std::sync::Arc;

use bondsmith_ai::async_stream::validate_http_endpoint_url;
use bondsmith_ai::{
    AiClient, AiSettings, ChatMessage, ChatRole, ChemRenderExporter, McpServer, PrivacyTier,
    ProviderKind, ToolContext, ToolEngine, enforce_privacy_egress,
};
use chem_model::OsiMoleculeV1;
use serde_json::{Value, json};
use uuid::Uuid;

#[test]
fn ssrf_guard_blocks_rfc1918_cgnat_imds_ipv6_and_metadata_hostnames() {
    let blocked = [
        "https://10.0.0.1/v1",
        "https://172.16.0.1/v1",
        "https://192.168.1.10/v1",
        "https://100.100.100.200/latest/meta-data",
        "https://169.254.169.254/latest/meta-data",
        "https://[fd00:ec2::254]/latest/meta-data",
        "https://[fe80::1]/v1",
        "https://metadata.google.internal/computeMetadata/v1",
        "http://api.openai.com/v1",
    ];
    for url in blocked {
        assert!(
            validate_http_endpoint_url(url, "test").is_err(),
            "SSRF URL must be blocked: {url}"
        );
    }

    assert!(validate_http_endpoint_url("https://api.openai.com/v1", "test").is_ok());
    assert!(validate_http_endpoint_url("http://127.0.0.1:11434", "test").is_ok());
    assert!(validate_http_endpoint_url("http://[::1]:11434", "test").is_ok());
}

#[test]
fn strict_offline_blocks_cloud_apis_clis_and_remote_ollama() {
    let client = AiClient::new();
    let msgs = vec![ChatMessage {
        role: ChatRole::User,
        content: "hello".to_owned(),
    }];

    for kind in [
        ProviderKind::AnthropicApi,
        ProviderKind::OpenAiCompatibleApi,
        ProviderKind::GeminiApi,
        ProviderKind::ClaudeCli,
        ProviderKind::CodexCli,
        ProviderKind::GeminiCli,
    ] {
        let settings = AiSettings {
            active_provider: kind,
            ..Default::default()
        };
        let mut ctx = ToolContext::new().with_privacy_tier(PrivacyTier::StrictOffline);
        let err = client
            .chat(&settings, &msgs, &mut ctx)
            .expect_err("StrictOffline must refuse cloud provider");
        assert!(
            err.to_string().contains("STRICT_OFFLINE_BLOCKED"),
            "expected STRICT_OFFLINE_BLOCKED for {kind:?}, got: {err}"
        );
    }

    // Remote Ollama is also blocked under StrictOffline; loopback Ollama is permitted.
    assert!(
        enforce_privacy_egress(
            ProviderKind::OllamaLocal,
            Some("https://ollama.remote.example.org"),
            Some(PrivacyTier::StrictOffline),
        )
        .is_err()
    );
    assert!(
        enforce_privacy_egress(
            ProviderKind::OllamaLocal,
            Some("http://127.0.0.1:11434"),
            Some(PrivacyTier::StrictOffline),
        )
        .is_ok()
    );
}

#[test]
fn active_study_resource_redacts_host_paths_under_summary_only_and_strict_offline() {
    for tier in [PrivacyTier::SummaryOnly, PrivacyTier::StrictOffline] {
        let mut ctx = ToolContext::new().with_privacy_tier(tier);
        ctx.active_study_summary = Some(json!({
            "document_name": "secret.chemz",
            "document_path": "/Users/alice/private_project/secret.chemz",
            "nmr_experiment": {
                "folder": "/Users/alice/private_project/nmr/exp10",
                "nucleus": "1H"
            }
        }));
        let mut server = McpServer::new(ctx);
        let req = json!({
            "jsonrpc": "2.0",
            "id": 1,
            "method": "resources/read",
            "params": { "uri": "bondsmith://active-study" }
        });
        let raw_resp = server.handle_line(&req.to_string()).expect("JSON-RPC response");
        let resp: Value = serde_json::from_str(&raw_resp).expect("valid JSON response");
        let text = resp["result"]["contents"][0]["text"].as_str().unwrap();
        assert!(
            !text.contains("/Users/alice"),
            "host path leaked under {tier:?}: {text}"
        );
        let parsed: Value = serde_json::from_str(text).unwrap();
        assert_eq!(parsed["active_study"]["document_path"], "secret.chemz");
        assert_eq!(parsed["active_study"]["nmr_experiment"]["folder"], "exp10");
    }
}

#[test]
fn mcp_tools_reject_unknown_top_level_and_nested_arguments_with_error_field() {
    let engine = ToolEngine::new();
    let mut ctx = ToolContext::new();

    // Top-level unknown argument must return UNKNOWN_ARGUMENT with both `code` and `error`.
    let err = engine
        .execute(
            "analyze_molecule",
            json!({ "smiles": "CCO", "bogus_key": 123 }),
            &mut ctx,
        )
        .expect_err("unknown top-level arg must be refused");
    let err_str = err.to_string();
    assert!(err_str.contains("UNKNOWN_ARGUMENT"), "{err_str}");
    assert!(err_str.contains("bogus_key"), "{err_str}");
    assert!(err_str.contains("\"error\":"), "top-level UNKNOWN_ARGUMENT must include `error`: {err_str}");

    // Nested unknown argument inside array-of-objects (`calculate_stoichiometry.rows[0]`).
    let nested_err = engine
        .execute(
            "calculate_stoichiometry",
            json!({
                "scale_mmol": 1.0,
                "rows": [{
                    "name": "A",
                    "role": "reactant",
                    "mw": 100.0,
                    "equivalents": 1.0,
                    "unexpected_nested_flag": true
                }]
            }),
            &mut ctx,
        )
        .expect_err("unknown nested arg must be refused");
    let nested_str = nested_err.to_string();
    assert!(nested_str.contains("UNKNOWN_ARGUMENT"), "{nested_str}");
    assert!(nested_str.contains("unexpected_nested_flag"), "{nested_str}");
}

#[test]
fn mcp_export_publication_figure_emits_canonical_osi_molecule_v1_sidecar() {
    let vault = std::env::temp_dir().join(format!("bondsmith-ai-l11-osi-{}", Uuid::new_v4()));
    fs::create_dir_all(&vault).unwrap();

    let engine = ToolEngine::new();
    let mut ctx = ToolContext::new()
        .with_exporter(Arc::new(ChemRenderExporter::new()))
        .with_workspace_root(vault.clone())
        .with_allowed_export_dir(vault.clone());

    let scene = chem_model::naming::scene_from_smiles("CCO", "acs_journal_14_4pt", 14.4)
        .expect("ethanol depiction")
        .scene;
    ctx.active_scene = Some(scene);

    let out_svg = vault.join("ethanol.svg");
    let res = engine
        .execute(
            "export_publication_figure",
            json!({
                "format": "svg",
                "output_path": out_svg.to_string_lossy(),
                "emit_osi_sidecar": true,
                "overwrite": true
            }),
            &mut ctx,
        )
        .expect("export with osi sidecar");
    assert_eq!(res.result["palette"], "okabe-ito");

    let sidecar_path = vault.join("ethanol.osi-molecule.json");
    let sidecar_bytes = fs::read(&sidecar_path).expect("read sidecar");
    let sidecar: OsiMoleculeV1 =
        serde_json::from_slice(&sidecar_bytes).expect("must deserialize into canonical OsiMoleculeV1");
    assert_eq!(sidecar.schema_version, "osi.molecule/1");
    assert_eq!(sidecar.palette, "okabe-ito");
    assert_eq!(sidecar.bond_length_pt, Some(14.4));
    assert_eq!(sidecar.style_id.as_deref(), Some("acs_journal_14_4pt"));
    assert_eq!(sidecar.formula.as_deref(), Some("C2H6O"));
    assert!(sidecar.smiles.is_some());
    assert_eq!(
        sidecar.raw_svg_sha256,
        chem_model::sha256_hex(&fs::read(&out_svg).unwrap())
    );

    let _ = fs::remove_dir_all(&vault);
}
