//! End-to-end integration tests for `bondsmith-ai`:
//! - MCP JSON-RPC 2.0 stdio round-trip (`initialize`, `tools/list`, all 9 tools, `resources`, `prompts`, live bridge push)
//! - Mock HTTP server multi-turn tool-calling loops for Anthropic, OpenAI-compatible, Gemini, and Ollama
//! - Secret redaction, `0600` local config persistence, and safe atomic MCP config merge
//! - Compiled `bondsmith-mcp` subprocess stdio test

use std::collections::BTreeMap;
use std::fs;
use std::io::{BufRead, BufReader, Cursor, Read, Write};
use std::net::TcpListener;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};
use std::sync::{Arc, Mutex};
use std::thread;

use bondsmith_ai::config::{
    AiSettings, LiveBridgeDiscovery, LiveBridgeInfo, ProviderKind, SecretString,
    discover_live_bridge, is_process_alive, load_settings, redact_secret, save_settings,
};
use bondsmith_ai::mcp_configs::{
    McpClientKind, generate_all_client_snippets, merge_mcp_server_into_json_file,
};
use bondsmith_ai::mcp_server::{MAX_MCP_LINE_BYTES, McpServer};
use bondsmith_ai::nmr_assist::{
    ExperimentalDraftRequest, ExperimentalJournalStyle, NmrPeak, check_nmr_structure_consistency,
    draft_experimental_section, process_bruker_1d,
};
use bondsmith_ai::providers::{
    AiClient, ChatMessage, ChatRole, augmented_path_dirs, detect_available_providers,
    find_executable,
};
use bondsmith_ai::tools::{
    ChemRenderExporter, ExportFormat, ExportedFigure, FigureExporter, MAX_INLINE_SVG_BYTES,
    ToolContext, ToolEngine,
};
use chem_model::{AtomId, BondId, BondOrder, Compound, JournalStyle, SceneAtom, SceneBond, SceneGraph, Study, save_chemz};
use chem_render::{
    DPI_600_PIXELS_PER_METER, extract_scene_from_pdf, extract_scene_from_png,
    extract_scene_from_svg, read_png_phys_dpi,
};
use serde_json::{Value, json};
use uuid::Uuid;

fn workspace_root() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .parent()
        .expect("crates/")
        .parent()
        .expect("workspace root")
        .to_path_buf()
}

fn temp_dir(tag: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("bondsmith-ai-{tag}-{}", Uuid::new_v4()));
    fs::create_dir_all(&dir).expect("create temp dir");
    dir
}

fn require_rdkit_or_skip() -> bool {
    if chem_rdkit_bridge::bridge().is_ok() {
        return true;
    }
    if std::env::var("BONDSMITH_REQUIRE_RDKIT").as_deref() == Ok("1") {
        panic!("BONDSMITH_REQUIRE_RDKIT=1 but libchem_rdkit is unavailable");
    }
    false
}

/// Minimal single-threaded mock HTTP/1.1 server capturing requests and returning scripted JSON responses.
struct MockHttpServer {
    base_url: String,
    captured: Arc<Mutex<Vec<(String, String, String)>>>, // (request_line, headers_lower, body)
    handle: Option<thread::JoinHandle<()>>,
}

impl MockHttpServer {
    fn start(responses: Vec<(u16, Value)>) -> Self {
        let listener = TcpListener::bind("127.0.0.1:0").expect("bind loopback");
        let addr = listener.local_addr().expect("local addr");
        let captured = Arc::new(Mutex::new(Vec::new()));
        let cap_clone = Arc::clone(&captured);

        let handle = thread::spawn(move || {
            for (status, body_json) in responses {
                let Ok((mut stream, _)) = listener.accept() else {
                    break;
                };
                let mut reader = BufReader::new(stream.try_clone().expect("clone stream"));
                let mut req_line = String::new();
                let _ = reader.read_line(&mut req_line);
                let mut headers = String::new();
                let mut content_len = 0usize;
                loop {
                    let mut h = String::new();
                    let n = reader.read_line(&mut h).unwrap_or(0);
                    if n == 0 || h == "\r\n" || h == "\n" {
                        break;
                    }
                    let lower = h.to_ascii_lowercase();
                    if let Some(v) = lower.strip_prefix("content-length:") {
                        content_len = v.trim().parse().unwrap_or(0);
                    }
                    headers.push_str(&lower);
                }
                let mut body_bytes = vec![0u8; content_len];
                if content_len > 0 {
                    let _ = reader.read_exact(&mut body_bytes);
                }
                let body_str = String::from_utf8_lossy(&body_bytes).into_owned();
                cap_clone
                    .lock()
                    .unwrap()
                    .push((req_line.trim().to_owned(), headers, body_str));

                let resp_body = body_json.to_string();
                let resp = format!(
                    "HTTP/1.1 {status} OK\r\nContent-Type: application/json\r\nContent-Length: {}\r\nConnection: close\r\n\r\n{resp_body}",
                    resp_body.len()
                );
                let _ = stream.write_all(resp.as_bytes());
                let _ = stream.flush();
            }
        });

        Self {
            base_url: format!("http://{addr}"),
            captured,
            handle: Some(handle),
        }
    }

    fn finish(mut self) -> Vec<(String, String, String)> {
        if let Some(h) = self.handle.take() {
            let _ = h.join();
        }
        self.captured.lock().unwrap().clone()
    }
}

struct MockSvgExporter;

impl FigureExporter for MockSvgExporter {
    fn export(
        &self,
        scene: &SceneGraph,
        _style: &JournalStyle,
        format: ExportFormat,
    ) -> Result<ExportedFigure, bondsmith_ai::AiError> {
        let svg = format!(
            "<svg xmlns=\"http://www.w3.org/2000/svg\" data-atoms=\"{}\"/>",
            scene.atoms.len()
        );
        Ok(ExportedFigure {
            format,
            bytes: svg.into_bytes(),
            width_pt: 120.0,
            height_pt: 80.0,
        })
    }
}

#[test]
fn config_secret_redaction_and_unix_0600_persistence() {
    let raw_key = "sk-ant-api03-supersecretvalue1234";
    let secret = SecretString::new(raw_key);
    assert_eq!(redact_secret(raw_key), "sk-…1234");
    assert!(!format!("{secret:?}").contains("supersecret"));
    assert!(!format!("{secret}").contains("supersecret"));
    assert_eq!(redact_secret("short"), "***");

    let mut settings = AiSettings {
        active_provider: ProviderKind::AnthropicApi,
        anthropic_api_key: Some(secret),
        ..AiSettings::default()
    };
    settings.openai_api_key = Some(SecretString::new("sk-proj-anothersecret9876"));

    let summary = settings.redacted_summary();
    assert_eq!(summary.anthropic_key_redacted.as_deref(), Some("sk-…1234"));
    assert_eq!(summary.openai_key_redacted.as_deref(), Some("sk-…9876"));
    let summary_json = serde_json::to_string(&summary).unwrap();
    assert!(!summary_json.contains("supersecret"));
    assert!(!summary_json.contains("anothersecret"));

    let dir = temp_dir("cfg");
    let path = dir.join("ai-settings.json");
    save_settings(&path, &settings).expect("save settings");

    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt as _;
        let mode = fs::metadata(&path).unwrap().permissions().mode() & 0o777;
        assert_eq!(mode, 0o600, "ai-settings.json must be strictly 0600");
    }

    let loaded = load_settings(&path).expect("load settings");
    assert_eq!(loaded, settings);

    // Provider discovery returns all 7 providers cleanly.
    let detected = detect_available_providers(Some(&loaded));
    assert_eq!(detected.len(), 7);
    assert!(
        detected
            .iter()
            .any(|p| p.kind == ProviderKind::AnthropicApi && p.available)
    );

    let _ = fs::remove_dir_all(&dir);
}

fn mcp_tool_json(reply: &Value) -> Value {
    let text = reply["result"]["content"][0]["text"]
        .as_str()
        .expect("MCP tools/call response text content");
    serde_json::from_str(text).expect("parse MCP tool text JSON")
}

#[test]
fn mcp_client_snippets_and_safe_atomic_json_merge_with_backup() {
    let snippets = generate_all_client_snippets("/usr/local/bin/bondsmith-mcp");
    assert_eq!(snippets.len(), 7);
    assert!(snippets.iter().any(|s| s.client == McpClientKind::ClaudeDesktop));
    assert!(snippets.iter().any(|s| s.client == McpClientKind::ClaudeCode && s.snippet.contains("claude mcp add bondsmith")));
    assert!(snippets.iter().any(|s| s.client == McpClientKind::OpenAiCodex && s.snippet.contains("[mcp_servers.bondsmith]")));
    assert!(snippets.iter().any(|s| s.client == McpClientKind::Cursor));
    assert!(snippets.iter().any(|s| s.client == McpClientKind::GeminiCli));
    assert!(snippets.iter().any(|s| s.client == McpClientKind::VsCodeWindsurf && s.snippet.contains("\"servers\"")));
    assert!(snippets.iter().any(|s| s.client == McpClientKind::Windsurf && s.snippet.contains("\"mcpServers\"")));

    let dir = temp_dir("mcp-merge");
    let cfg_path = dir.join("claude_desktop_config.json");
    fs::write(
        &cfg_path,
        r#"{
  "theme": "dark",
  "mcpServers": {
    "existing-server": {
      "command": "node",
      "args": ["server.js"]
    }
  }
}"#,
    )
    .unwrap();

    let mut env = BTreeMap::new();
    env.insert("BONDSMITH_TEST".to_owned(), "1".to_owned());
    merge_mcp_server_into_json_file(
        &cfg_path,
        "bondsmith",
        "/usr/local/bin/bondsmith-mcp",
        &[],
        &env,
    )
    .expect("merge mcp config");

    // Backup file created with original contents.
    let bak = dir.join("claude_desktop_config.json.bak");
    assert!(bak.is_file());
    assert!(fs::read_to_string(&bak).unwrap().contains("existing-server"));

    // Merged JSON preserves unrelated keys & sibling servers.
    let merged: Value = serde_json::from_str(&fs::read_to_string(&cfg_path).unwrap()).unwrap();
    assert_eq!(merged["theme"], "dark");
    assert_eq!(merged["mcpServers"]["existing-server"]["command"], "node");
    assert_eq!(
        merged["mcpServers"]["bondsmith"]["command"],
        "/usr/local/bin/bondsmith-mcp"
    );
    assert_eq!(merged["mcpServers"]["bondsmith"]["env"]["BONDSMITH_TEST"], "1");

    // Malformed JSON is refused without clobbering.
    let bad = dir.join("broken.json");
    fs::write(&bad, "{ not valid json").unwrap();
    assert!(
        merge_mcp_server_into_json_file(&bad, "bondsmith", "bondsmith-mcp", &[], &BTreeMap::new())
            .is_err()
    );

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn full_mcp_stdio_round_trip_covering_all_tools_resources_prompts_and_live_bridge() {
    if !require_rdkit_or_skip() {
        return;
    }

    let bmrb_1h = workspace_root().join("tests/oracle/fixtures/bmrb/bmse000427_1H");
    let bmrb_dept = workspace_root().join("tests/oracle/fixtures/bmrb/bmse000427_DEPT135");
    assert!(bmrb_1h.is_dir(), "expected real BMRB 1H fixture");
    assert!(bmrb_dept.is_dir(), "expected real BMRB DEPT-135 fixture");

    // Prepare a real .chemz study for `inspect_study`
    let dir = temp_dir("mcp-full");
    let chemz_path = dir.join("demo.chemz");
    let mut g = SceneGraph::new("acs_journal_14_4pt");
    g.atoms.push(SceneAtom::new(AtomId(1), "C", 0.0, 0.0));
    g.atoms.push(SceneAtom::new(AtomId(2), "O", 14.4, 0.0));
    g.bonds
        .push(SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Double));
    let mut cmpd = Compound::new("cmpd_001", "1a", g);
    cmpd.meta.formula = Some("CH2O".to_owned());
    let mut study = Study::new("MCP Demo Study");
    study.insert_compound(cmpd);
    save_chemz(&study, &chemz_path).expect("save demo.chemz");

    // Start a mock live-bridge HTTP receiver expecting 2 scene pushes (build_reaction_scheme + style_and_annotate_scene)
    let bridge_server = MockHttpServer::start(vec![
        (200, json!({ "ok": true })),
        (200, json!({ "ok": true })),
    ]);

    let ctx = ToolContext::new()
        .with_exporter(Arc::new(MockSvgExporter))
        .with_live_bridge(LiveBridgeInfo {
            url: bridge_server.base_url.clone(),
            token: SecretString::new("bridge-secret-token"),
            pid: Some(std::process::id()),
        });
    let mut server = McpServer::new(ctx);

    let export_out = dir.join("scheme.svg");
    let requests = vec![
        json!({ "jsonrpc": "2.0", "id": 1, "method": "initialize", "params": { "protocolVersion": "2025-03-26", "capabilities": {}, "clientInfo": { "name": "test", "version": "1" } } }),
        json!({ "jsonrpc": "2.0", "method": "notifications/initialized" }),
        json!({ "jsonrpc": "2.0", "id": 2, "method": "ping" }),
        json!({ "jsonrpc": "2.0", "id": 3, "method": "tools/list" }),
        json!({ "jsonrpc": "2.0", "id": 4, "method": "tools/call", "params": { "name": "analyze_molecule", "arguments": { "smiles": "CC(C)Cc1ccc(cc1)[C@H](C)C(=O)O" } } }),
        json!({ "jsonrpc": "2.0", "id": 5, "method": "tools/call", "params": {
            "name": "build_reaction_scheme",
            "arguments": {
                "style_id": "nature_research",
                "title": "**Photoredox Decarboxylation**",
                "panels": [{
                    "header": "**a** · Model Reaction",
                    "callout_box": { "stroke_hex": "#c81e32", "top_badge": "**Optimal**" },
                    "rows": [{
                        "items": [
                            { "type": "molecule", "smiles": "c1ccccc1C(=O)O", "label": "**1a**", "badges": [{ "atom_index": 0, "fill_hex": "#0f766e", "label": "PG" }], "ring_fills": [{ "atom_indices": [0,1,2,3,4,5], "fill_hex": "#7c3aed", "opacity": 0.18 }] },
                            { "type": "arrow", "kind": "straight", "above": "**Ir(ppy)_3** (1 mol%)", "below": "MeCN, *hv* (450 nm)" },
                            { "type": "stamp", "kind": "lightbulb_hv", "label": "450 nm" },
                            { "type": "molecule", "smiles": "c1ccccc1", "label": "**2a** (94%)" }
                        ]
                    }]
                }]
            }
        }}),
        json!({ "jsonrpc": "2.0", "id": 6, "method": "tools/call", "params": {
            "name": "style_and_annotate_scene",
            "arguments": {
                "highlight_elements": ["O"],
                "highlight_color": "#c81e32",
                "add_text_boxes": [{ "x": 10.0, "y": -40.0, "markup": "–CO_2" }]
            }
        }}),
        json!({ "jsonrpc": "2.0", "id": 7, "method": "tools/call", "params": {
            "name": "export_publication_figure",
            "arguments": { "format": "svg", "output_path": export_out.to_string_lossy() }
        }}),
        json!({ "jsonrpc": "2.0", "id": 8, "method": "tools/call", "params": {
            "name": "process_bruker_1d_nmr",
            "arguments": { "bruker_path": bmrb_1h.to_string_lossy() }
        }}),
        json!({ "jsonrpc": "2.0", "id": 9, "method": "tools/call", "params": {
            "name": "process_bruker_1d_nmr",
            "arguments": { "bruker_path": bmrb_dept.to_string_lossy() }
        }}),
        json!({ "jsonrpc": "2.0", "id": 10, "method": "tools/call", "params": {
            "name": "check_nmr_structure_consistency",
            "arguments": {
                "smiles": "CC(=O)Oc1ccccc1C(=O)O",
                "nucleus": "1H",
                "solvent": "CDCl3",
                "peaks": [11.35, 8.10, 7.61, 7.26, 2.35]
            }
        }}),
        json!({ "jsonrpc": "2.0", "id": 11, "method": "tools/call", "params": {
            "name": "draft_experimental_section",
            "arguments": {
                "smiles": "CC(=O)Oc1ccccc1C(=O)O",
                "compound_name": "Acetylsalicylic acid (1a)",
                "journal": "acs",
                "nucleus": "1H",
                "spectrometer_mhz": 500.0,
                "solvent": "CDCl3",
                "peaks": [
                    { "ppm": 8.10, "multiplicity": "dd", "j_hz": [7.9, 1.6], "integral": 1.0 },
                    { "ppm": 2.35, "multiplicity": "s", "integral": 3.0 }
                ]
            }
        }}),
        json!({ "jsonrpc": "2.0", "id": 12, "method": "tools/call", "params": {
            "name": "inspect_study",
            "arguments": { "path": chemz_path.to_string_lossy() }
        }}),
        json!({ "jsonrpc": "2.0", "id": 13, "method": "resources/list" }),
        json!({ "jsonrpc": "2.0", "id": 14, "method": "resources/read", "params": { "uri": "bondsmith://styles" } }),
        json!({ "jsonrpc": "2.0", "id": 15, "method": "resources/read", "params": { "uri": "bondsmith://solvents/fulmer" } }),
        json!({ "jsonrpc": "2.0", "id": 16, "method": "prompts/list" }),
        json!({ "jsonrpc": "2.0", "id": 17, "method": "prompts/get", "params": { "name": "verify_nmr_against_structure", "arguments": { "smiles": "c1ccccc1", "bruker_path": "demo/10" } } }),
    ];

    let input_stream = requests
        .iter()
        .map(Value::to_string)
        .collect::<Vec<_>>()
        .join("\n")
        + "\n";
    let mut output_buf = Vec::new();
    server
        .serve_stdio(Cursor::new(input_stream), &mut output_buf)
        .expect("serve_stdio");

    let replies: Vec<Value> = String::from_utf8(output_buf)
        .unwrap()
        .lines()
        .map(|l| serde_json::from_str(l).expect("valid JSON-RPC reply"))
        .collect();
    // 18 input lines minus 1 notification = 17 responses
    assert_eq!(replies.len(), 17);

    // 1. initialize
    assert_eq!(replies[0]["result"]["protocolVersion"], "2025-03-26");
    assert_eq!(replies[0]["result"]["serverInfo"]["name"], "bondsmith-mcp");

    // 3. tools/list -> all 9 tools
    let tools = replies[2]["result"]["tools"].as_array().unwrap();
    assert_eq!(tools.len(), 9);

    // 4. analyze_molecule -> (S)-ibuprofen exact properties (structuredContent omitted by default)
    assert!(replies[3]["result"].get("structuredContent").is_none());
    let ibu = mcp_tool_json(&replies[3]);
    assert_eq!(ibu["hill_formula"], "C13H18O2");
    assert_eq!(ibu["inchikey"], "HEFNNWSXXWATRW-JTQLQIEISA-N");
    assert!((ibu["hrms_adducts"]["m_plus_h"].as_f64().unwrap() - 207.1380).abs() < 1e-3);

    // 5. build_reaction_scheme -> validated v0.2 SceneGraph + live bridge push
    let sch = mcp_tool_json(&replies[4]);
    assert_eq!(sch["summary"]["panels"], 1);
    assert_eq!(sch["summary"]["arrows"], 1);
    assert_eq!(sch["summary"]["stamps"], 1);
    assert_eq!(sch["summary"]["ring_fills"], 1);
    assert_eq!(sch["_live_bridge"], "pushed_to_live_window");

    // 6. style_and_annotate_scene -> live bridge push
    assert_eq!(replies[5]["result"]["isError"], false);
    assert!(mcp_tool_json(&replies[5])["changes_applied"].as_u64().unwrap() >= 2);

    // 7. export_publication_figure -> wrote SVG via MockSvgExporter
    assert!(export_out.is_file());
    assert!(fs::read_to_string(&export_out).unwrap().contains("<svg"));

    // 8 & 9. process_bruker_1d_nmr on real BMRB 1H & DEPT-135
    let nmr_1h = mcp_tool_json(&replies[7]);
    assert_eq!(nmr_1h["nucleus"], "1H");
    assert!(nmr_1h["snr"].as_f64().unwrap() > 10.0);
    assert!(!nmr_1h["peaks"].as_array().unwrap().is_empty());

    let nmr_dept = mcp_tool_json(&replies[8]);
    assert_eq!(nmr_dept["is_dept_or_phase_edited"], true);
    assert!(!nmr_dept["peaks"].as_array().unwrap().is_empty());

    // 10. check_nmr_structure_consistency -> explicit heuristic flag + CDCl3 solvent match
    let chk = mcp_tool_json(&replies[9]);
    assert_eq!(chk["analysis_type"], "heuristic_shift_window_check");
    assert!(chk["disclaimer"].as_str().unwrap().contains("NOT"));
    assert_eq!(chk["solvent_matches"].as_array().unwrap().len(), 1);

    // 11. draft_experimental_section -> exact Aspirin [M+H]+ = 181.0495 & true C9H9O4+ formula
    let exp_draft = mcp_tool_json(&replies[10]);
    assert!(exp_draft["plain_text"].as_str().unwrap().contains("181.0495"));
    assert!(exp_draft["plain_text"].as_str().unwrap().contains("C9H9O4+"));
    assert!(!exp_draft["plain_text"].as_str().unwrap().contains("C9H8O4H+"));
    assert!(exp_draft["plain_text"].as_str().unwrap().contains("500 MHz, CDCl3"));

    // 12. inspect_study
    assert_eq!(mcp_tool_json(&replies[11])["title"], "MCP Demo Study");

    // 13–17. resources & prompts
    assert_eq!(replies[12]["result"]["resources"].as_array().unwrap().len(), 3);
    assert!(
        replies[13]["result"]["contents"][0]["text"]
            .as_str()
            .unwrap()
            .contains("acs_journal_14_4pt")
    );
    assert!(
        replies[14]["result"]["contents"][0]["text"]
            .as_str()
            .unwrap()
            .contains("CDCl3")
    );
    assert_eq!(replies[15]["result"]["prompts"].as_array().unwrap().len(), 3);
    assert!(
        replies[16]["result"]["messages"][0]["content"]["text"]
            .as_str()
            .unwrap()
            .contains("heuristic")
    );

    // Confirm live bridge received both POST /api/scene calls with bearer token
    let bridge_reqs = bridge_server.finish();
    assert_eq!(bridge_reqs.len(), 2);
    assert!(bridge_reqs[0].0.starts_with("POST /api/scene "));
    assert!(bridge_reqs[0].1.contains("authorization: bearer bridge-secret-token"));

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn mock_http_multi_turn_tool_calling_loops_for_all_four_api_providers() {
    if !require_rdkit_or_skip() {
        return;
    }

    let client = AiClient::new();
    let user_msg = vec![ChatMessage {
        role: ChatRole::User,
        content: "What is the exact formula and InChIKey of aspirin?".to_owned(),
    }];

    // 1. Anthropic Messages API
    {
        let server = MockHttpServer::start(vec![
            (
                200,
                json!({
                    "id": "msg_1",
                    "type": "message",
                    "role": "assistant",
                    "content": [{
                        "type": "tool_use",
                        "id": "toolu_01",
                        "name": "analyze_molecule",
                        "input": { "smiles": "CC(=O)Oc1ccccc1C(=O)O" }
                    }]
                }),
            ),
            (
                200,
                json!({
                    "id": "msg_2",
                    "type": "message",
                    "role": "assistant",
                    "content": [{ "type": "text", "text": "Aspirin is C9H8O4 (BSYNRYMUTXBXSQ-UHFFFAOYSA-N)." }]
                }),
            ),
        ]);
        let settings = AiSettings {
            active_provider: ProviderKind::AnthropicApi,
            anthropic_api_key: Some(SecretString::new("sk-ant-test-key-0001")),
            anthropic_base_url: Some(server.base_url.clone()),
            ..AiSettings::default()
        };
        let mut ctx = ToolContext::new();
        let resp = client.chat(&settings, &user_msg, &mut ctx).expect("anthropic chat");
        assert_eq!(resp.rounds, 2);
        assert_eq!(resp.tool_calls_made.len(), 1);
        assert!(resp.tool_calls_made[0].ok);
        assert!(resp.text.contains("C9H8O4"));

        let reqs = server.finish();
        assert_eq!(reqs.len(), 2);
        assert!(reqs[0].1.contains("x-api-key: sk-ant-test-key-0001"));
        assert!(reqs[0].1.contains("anthropic-version: 2023-06-01"));
        assert!(reqs[1].2.contains("tool_result"));
        assert!(reqs[1].2.contains("BSYNRYMUTXBXSQ-UHFFFAOYSA-N"));
    }

    // 2. OpenAI-Compatible API
    {
        let server = MockHttpServer::start(vec![
            (
                200,
                json!({
                    "choices": [{
                        "message": {
                            "role": "assistant",
                            "content": null,
                            "tool_calls": [{
                                "id": "call_abc",
                                "type": "function",
                                "function": {
                                    "name": "analyze_molecule",
                                    "arguments": "{\"smiles\":\"CC(=O)Oc1ccccc1C(=O)O\"}"
                                }
                            }]
                        }
                    }]
                }),
            ),
            (
                200,
                json!({
                    "choices": [{
                        "message": {
                            "role": "assistant",
                            "content": "Verified formula: C9H8O4."
                        }
                    }]
                }),
            ),
        ]);
        let settings = AiSettings {
            active_provider: ProviderKind::OpenAiCompatibleApi,
            openai_api_key: Some(SecretString::new("sk-openai-test-0002")),
            openai_base_url: format!("{}/v1", server.base_url),
            ..AiSettings::default()
        };
        let mut ctx = ToolContext::new();
        let resp = client.chat(&settings, &user_msg, &mut ctx).expect("openai chat");
        assert_eq!(resp.rounds, 2);
        assert_eq!(resp.tool_calls_made.len(), 1);
        assert!(resp.text.contains("C9H8O4"));

        let reqs = server.finish();
        assert_eq!(reqs.len(), 2);
        assert!(reqs[0].1.contains("authorization: bearer sk-openai-test-0002"));
        assert!(reqs[1].2.contains("\"tool_call_id\":\"call_abc\""));
    }

    // 3. Google Gemini API
    {
        let server = MockHttpServer::start(vec![
            (
                200,
                json!({
                    "candidates": [{
                        "content": {
                            "role": "model",
                            "parts": [{
                                "functionCall": {
                                    "name": "analyze_molecule",
                                    "args": { "smiles": "CC(=O)Oc1ccccc1C(=O)O" }
                                }
                            }]
                        }
                    }]
                }),
            ),
            (
                200,
                json!({
                    "candidates": [{
                        "content": {
                            "role": "model",
                            "parts": [{ "text": "Gemini verified C9H8O4." }]
                        }
                    }]
                }),
            ),
        ]);
        let settings = AiSettings {
            active_provider: ProviderKind::GeminiApi,
            gemini_api_key: Some(SecretString::new("AIzaTestKey0003")),
            gemini_base_url: Some(server.base_url.clone()),
            ..AiSettings::default()
        };
        let mut ctx = ToolContext::new();
        let resp = client.chat(&settings, &user_msg, &mut ctx).expect("gemini chat");
        assert_eq!(resp.rounds, 2);
        assert_eq!(resp.tool_calls_made.len(), 1);
        assert!(resp.text.contains("C9H8O4"));

        let reqs = server.finish();
        assert_eq!(reqs.len(), 2);
        assert!(
            reqs[0].1.contains("x-goog-api-key: aizatestkey0003"),
            "Gemini API key must be passed in x-goog-api-key header"
        );
        assert!(
            !reqs[0].0.contains("AIzaTestKey0003") && !reqs[0].0.contains("?key="),
            "Gemini API key must NEVER appear in URL query string: {}",
            reqs[0].0
        );
        assert!(
            reqs[0].2.contains("\"parametersJsonSchema\""),
            "Gemini functionDeclarations must use parametersJsonSchema"
        );
        assert!(reqs[1].2.contains("functionResponse"));
    }

    // 4. Ollama Local API
    {
        let server = MockHttpServer::start(vec![
            (
                200,
                json!({
                    "message": {
                        "role": "assistant",
                        "content": "",
                        "tool_calls": [{
                            "function": {
                                "name": "analyze_molecule",
                                "arguments": { "smiles": "CC(=O)Oc1ccccc1C(=O)O" }
                            }
                        }]
                    }
                }),
            ),
            (
                200,
                json!({
                    "message": {
                        "role": "assistant",
                        "content": "Offline Ollama verified C9H8O4."
                    }
                }),
            ),
        ]);
        let settings = AiSettings {
            active_provider: ProviderKind::OllamaLocal,
            ollama_base_url: server.base_url.clone(),
            ..AiSettings::default()
        };
        let mut ctx = ToolContext::new();
        let resp = client.chat(&settings, &user_msg, &mut ctx).expect("ollama chat");
        assert_eq!(resp.rounds, 2);
        assert_eq!(resp.tool_calls_made.len(), 1);
        assert!(resp.text.contains("C9H8O4"));

        let reqs = server.finish();
        assert_eq!(reqs.len(), 2);
        assert!(reqs[0].0.starts_with("POST /api/chat "));
        assert!(reqs[1].2.contains("BSYNRYMUTXBXSQ-UHFFFAOYSA-N"));
    }
}

#[test]
fn export_figure_returns_clear_error_when_no_renderer_attached() {
    let engine = ToolEngine::new();
    let mut ctx = ToolContext::new();
    let err = engine
        .execute(
            "export_publication_figure",
            json!({ "format": "svg" }),
            &mut ctx,
        )
        .expect_err("must return NoRenderer error");
    assert!(err.to_string().contains("renderer not attached"));
}

#[test]
fn compiled_bondsmith_mcp_binary_speaks_stdio_jsonrpc() {
    let bin = env!("CARGO_BIN_EXE_bondsmith-mcp");
    let mut child = Command::new(bin)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .expect("spawn bondsmith-mcp");

    {
        let stdin = child.stdin.as_mut().expect("stdin");
        writeln!(
            stdin,
            "{}",
            json!({ "jsonrpc": "2.0", "id": 1, "method": "initialize", "params": { "protocolVersion": "2024-11-05" } })
        )
        .unwrap();
        writeln!(
            stdin,
            "{}",
            json!({ "jsonrpc": "2.0", "id": 2, "method": "tools/list" })
        )
        .unwrap();
    }

    let output = child.wait_with_output().expect("wait bondsmith-mcp");
    assert!(output.status.success(), "stderr: {}", String::from_utf8_lossy(&output.stderr));
    let stdout = String::from_utf8(output.stdout).unwrap();
    let lines: Vec<Value> = stdout
        .lines()
        .map(|l| serde_json::from_str(l).expect("valid JSON"))
        .collect();
    assert_eq!(lines.len(), 2);
    assert_eq!(lines[0]["result"]["protocolVersion"], "2024-11-05");
    assert_eq!(lines[1]["result"]["tools"].as_array().unwrap().len(), 9);
}

#[test]
fn mcp_export_publication_figure_writes_real_pdf_svg_and_600dpi_png_with_roundtrip_metadata() {
    if !require_rdkit_or_skip() {
        return;
    }

    let dir = temp_dir("real-render");
    let pdf_path = dir.join("scheme.pdf");
    let svg_path = dir.join("scheme.svg");
    let png_path = dir.join("scheme.png");

    let ctx = ToolContext::new().with_exporter(Arc::new(ChemRenderExporter::new()));
    let mut server = McpServer::new(ctx);

    let requests = [
        json!({ "jsonrpc": "2.0", "id": 1, "method": "initialize", "params": { "protocolVersion": "2025-03-26" } }),
        json!({
            "jsonrpc": "2.0",
            "id": 2,
            "method": "tools/call",
            "params": {
                "name": "build_reaction_scheme",
                "arguments": {
                    "style_id": "acs_journal_14_4pt",
                    "title": "**Photoredox Coupling**",
                    "panels": [{
                        "header": "**a** · Catalytic Scope",
                        "callout_box": { "stroke_hex": "#c81e32", "fill_hex": "#f7f6f2", "top_badge": "**Optimal**" },
                        "rows": [{
                            "items": [
                                {
                                    "type": "molecule",
                                    "smiles": "c1ccccc1C(=O)O",
                                    "label": "**1a**",
                                    "badges": [{ "atom_index": 0, "fill_hex": "#0f766e", "label": "PG" }],
                                    "ring_fills": [{ "atom_indices": [0, 1, 2, 3, 4, 5], "fill_hex": "#7c3aed", "opacity": 0.16 }]
                                },
                                {
                                    "type": "arrow",
                                    "kind": "straight",
                                    "above": "**Ir(ppy)_3** (1 mol%)",
                                    "below": "MeCN, *hv*, 25 °C"
                                },
                                { "type": "stamp", "kind": "lightbulb_hv", "label": "450 nm" },
                                { "type": "molecule", "smiles": "c1ccccc1F", "label": "**2a** (92%)" }
                            ]
                        }]
                    }]
                }
            }
        }),
        json!({
            "jsonrpc": "2.0",
            "id": 3,
            "method": "tools/call",
            "params": {
                "name": "export_publication_figure",
                "arguments": { "format": "pdf", "output_path": pdf_path.to_string_lossy() }
            }
        }),
        json!({
            "jsonrpc": "2.0",
            "id": 4,
            "method": "tools/call",
            "params": {
                "name": "export_publication_figure",
                "arguments": { "format": "svg", "output_path": svg_path.to_string_lossy() }
            }
        }),
        json!({
            "jsonrpc": "2.0",
            "id": 5,
            "method": "tools/call",
            "params": {
                "name": "export_publication_figure",
                "arguments": { "format": "png_600dpi", "output_path": png_path.to_string_lossy() }
            }
        }),
    ];

    let input_stream = requests
        .iter()
        .map(Value::to_string)
        .collect::<Vec<_>>()
        .join("\n")
        + "\n";
    let mut output_buf = Vec::new();
    server
        .serve_stdio(Cursor::new(input_stream), &mut output_buf)
        .expect("serve_stdio");

    let replies: Vec<Value> = String::from_utf8(output_buf)
        .unwrap()
        .lines()
        .map(|l| serde_json::from_str(l).expect("valid JSON"))
        .collect();
    assert_eq!(replies.len(), 5);
    for (idx, r) in replies.iter().enumerate().skip(1) {
        assert_eq!(r["result"]["isError"], false, "reply #{idx} failed: {r}");
    }

    let expected_scene: SceneGraph =
        serde_json::from_value(mcp_tool_json(&replies[1])["scene"].clone())
            .expect("decode expected SceneGraph");
    assert!(!expected_scene.arrows.is_empty());
    assert!(!expected_scene.shapes.is_empty());
    assert!(!expected_scene.stamps.is_empty());
    assert!(!expected_scene.ring_fills.is_empty());

    // 1. Strict PDF 1.4 + embedded SceneGraph round-trip
    let pdf_bytes = fs::read(&pdf_path).expect("read scheme.pdf");
    assert!(pdf_bytes.starts_with(b"%PDF-1.4"), "must emit strict PDF 1.4");
    let pdf_scene = extract_scene_from_pdf(&pdf_bytes)
        .expect("parse PDF metadata")
        .expect("PDF must contain embedded SceneGraph");
    assert_eq!(pdf_scene, expected_scene);

    // 2. Standalone SVG + embedded SceneGraph round-trip
    let svg_text = fs::read_to_string(&svg_path).expect("read scheme.svg");
    assert!(svg_text.contains("<svg"));
    assert!(svg_text.contains("viewBox=\"0 0 "));
    let svg_scene = extract_scene_from_svg(&svg_text)
        .expect("parse SVG metadata")
        .expect("SVG must contain embedded SceneGraph");
    assert_eq!(svg_scene, expected_scene);

    // 3. 600-DPI PNG (`pHYs = 23622`) + zstd `iTXt` SceneGraph round-trip
    let png_bytes = fs::read(&png_path).expect("read scheme.png");
    let phys = read_png_phys_dpi(&png_bytes)
        .expect("read PNG pHYs")
        .expect("PNG must contain pHYs");
    assert_eq!(
        phys,
        (DPI_600_PIXELS_PER_METER, DPI_600_PIXELS_PER_METER, 1),
        "PNG pHYs must be 23622 px/m (600 DPI)"
    );
    let png_scene = extract_scene_from_png(&png_bytes)
        .expect("parse PNG iTXt")
        .expect("PNG must contain embedded SceneGraph");
    assert_eq!(png_scene, expected_scene);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn subscription_cli_tool_blocks_build_scheme_and_populate_traces() {
    if !require_rdkit_or_skip() {
        return;
    }

    let client = AiClient::new();
    let prompt = client.build_cli_prompt(&[ChatMessage {
        role: ChatRole::User,
        content: "Draw an esterification scheme for acetic acid to ethyl acetate.".to_owned(),
    }]);
    assert!(prompt.contains("```bondsmith_tool"));
    assert!(prompt.contains("build_reaction_scheme"));
    assert!(prompt.contains("process_bruker_1d_nmr"));

    let raw_cli_reply = r#"I drafted the Fischer esterification scheme on your canvas.

```bondsmith_tool
{
  "name": "build_reaction_scheme",
  "arguments": {
    "title": "Fischer Esterification",
    "panels": [{
      "rows": [
        {
          "items": [
            { "type": "molecule", "smiles": "CC(=O)O", "label": "AcOH" },
            {
              "type": "arrow",
              "kind": "equilibrium",
              "above": "EtOH, H_2SO_4 (cat.)",
              "below": "reflux, 4 h"
            },
            { "type": "molecule", "smiles": "CCOC(=O)C", "label": "EtOAc (92%)" }
          ]
        }
      ]
    }]
  }
}
```

```bondsmith_tool
{
  "name": "analyze_molecule",
  "arguments": { "smiles": "CCOC(=O)C" }
}
```

Both structures and equilibrium conditions are ready for export."#;

    let mut ctx = ToolContext::new();
    let (cleaned_text, traces, mutated) = client.execute_cli_tool_blocks(raw_cli_reply, &mut ctx);

    // Raw fenced blocks are stripped while prose stays crisp.
    assert!(!cleaned_text.contains("bondsmith_tool"));
    assert!(cleaned_text.contains("Fischer esterification"));
    assert!(cleaned_text.contains("ready for export"));

    // Both tools executed cleanly and mutated `ctx.scene`.
    assert_eq!(traces.len(), 2);
    assert_eq!(traces[0].name, "build_reaction_scheme");
    assert!(traces[0].ok, "build_reaction_scheme failed: {:?}", traces[0]);
    assert_eq!(traces[1].name, "analyze_molecule");
    assert!(traces[1].ok, "analyze_molecule failed: {:?}", traces[1]);

    let scene = mutated.expect("expected mutated SceneGraph from build_reaction_scheme");
    assert!(!scene.atoms.is_empty());
    assert_eq!(scene.arrows.len(), 1);
    assert_eq!(ctx.active_scene.as_ref(), Some(&scene));

    // Tool-only CLI response synthesizes a clean fallback summary instead of an empty string.
    let tool_only = "```bondsmith_tool\n{\"name\":\"analyze_molecule\",\"arguments\":{\"smiles\":\"c1ccccc1\"}}\n```";
    let mut ctx2 = ToolContext::new();
    let (summary_text, traces2, _) = client.execute_cli_tool_blocks(tool_only, &mut ctx2);
    assert_eq!(traces2.len(), 1);
    assert!(traces2[0].ok);
    assert!(summary_text.contains("analyze_molecule"));

    // End-to-end subprocess check via mock CLI script on Unix (proves ClaudeCli/GeminiCli wiring).
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt as _;
        let dir = temp_dir("cli-tool-mock");
        let mock_cli = dir.join("mock-gemini");
        let script = r#"#!/bin/sh
cat <<'EOF'
Built aspirin on your canvas.
```bondsmith_tool
{"name":"add_molecule_to_canvas","arguments":{"smiles":"CC(=O)Oc1ccccc1C(=O)O","label":"Aspirin"}}
```
EOF
"#;
        fs::write(&mock_cli, script).expect("write mock cli");
        let mut perms = fs::metadata(&mock_cli).unwrap().permissions();
        perms.set_mode(0o755);
        fs::set_permissions(&mock_cli, perms).unwrap();

        let settings = AiSettings {
            active_provider: ProviderKind::GeminiCli,
            gemini_cli_path: Some(mock_cli.to_string_lossy().into_owned()),
            ..AiSettings::default()
        };
        let mut cli_ctx = ToolContext::new();
        let resp = client
            .chat(
                &settings,
                &[ChatMessage {
                    role: ChatRole::User,
                    content: "Add aspirin".to_owned(),
                }],
                &mut cli_ctx,
            )
            .expect("mock GeminiCli chat");
        assert_eq!(resp.provider, ProviderKind::GeminiCli);
        assert_eq!(resp.tool_calls_made.len(), 1);
        assert!(resp.tool_calls_made[0].ok);
        assert!(resp.text.contains("Built aspirin"));
        assert!(!resp.text.contains("bondsmith_tool"));
        let sc = resp.mutated_scene.expect("mutated scene from CLI");
        assert_eq!(sc.atoms.len(), 13, "aspirin has 13 heavy atoms");
        let _ = fs::remove_dir_all(&dir);
    }
}

// ============================================================================
// Provider, Tool Engine, NMR, Export, and MCP Hardening Tests
// ============================================================================

#[test]
fn augmented_path_dirs_and_executable_bit_check() {
    let dirs = augmented_path_dirs();
    assert!(
        dirs.iter().any(|d| d == Path::new("/opt/homebrew/bin")),
        "augmented_path_dirs must include /opt/homebrew/bin"
    );
    assert!(
        dirs.iter().any(|d| d == Path::new("/usr/local/bin")),
        "augmented_path_dirs must include /usr/local/bin"
    );

    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt as _;
        let dir = temp_dir("exec-bits");
        let non_exec = dir.join("not-exec");
        let exec = dir.join("is-exec");
        fs::write(&non_exec, "#!/bin/sh\necho hi\n").unwrap();
        fs::write(&exec, "#!/bin/sh\necho hi\n").unwrap();
        fs::set_permissions(&non_exec, fs::Permissions::from_mode(0o644)).unwrap();
        fs::set_permissions(&exec, fs::Permissions::from_mode(0o755)).unwrap();

        assert!(
            find_executable(&non_exec.to_string_lossy()).is_none(),
            "non-executable 0644 file must not match find_executable"
        );
        assert_eq!(
            find_executable(&exec.to_string_lossy()),
            Some(exec.clone()),
            "executable 0755 file must match find_executable"
        );
        let _ = fs::remove_dir_all(&dir);
    }
}

#[cfg(unix)]
#[test]
fn codex_exec_flags_stdin_jsonl_and_stdout_error_fallback() {
    use std::os::unix::fs::PermissionsExt as _;

    let dir = temp_dir("codex-cli");
    let args_log = dir.join("args.txt");
    let stdin_log = dir.join("stdin.txt");
    let mock_codex = dir.join("mock-codex");
    let script = format!(
        r#"#!/bin/sh
printf '%s\n' "$@" > "{}"
cat > "{}"
printf '%s\n' '{{"type":"item.completed","item":{{"type":"reasoning","text":"internal chain of thought"}}}}'
printf '%s\n' '{{"type":"item.completed","item":{{"type":"agent_message","text":"Codex final clean answer"}}}}'
printf '%s\n' '{{"type":"item.completed","item":{{"type":"error","text":"non-fatal warning"}}}}'
"#,
        args_log.display(),
        stdin_log.display()
    );
    fs::write(&mock_codex, script).unwrap();
    fs::set_permissions(&mock_codex, fs::Permissions::from_mode(0o755)).unwrap();

    let client = AiClient::new();
    let settings = AiSettings {
        active_provider: ProviderKind::CodexCli,
        codex_cli_path: Some(mock_codex.to_string_lossy().into_owned()),
        ..AiSettings::default()
    };
    let mut ctx = ToolContext::new();
    let resp = client
        .chat(
            &settings,
            &[ChatMessage {
                role: ChatRole::User,
                content: "Check codex stdin prompt".to_owned(),
            }],
            &mut ctx,
        )
        .expect("codex cli chat");
    assert_eq!(resp.text, "Codex final clean answer");

    let recorded_args: Vec<String> = fs::read_to_string(&args_log)
        .unwrap()
        .lines()
        .map(ToOwned::to_owned)
        .collect();
    assert_eq!(
        recorded_args,
        vec![
            "exec",
            "--json",
            "--skip-git-repo-check",
            "--ephemeral",
            "-s",
            "read-only",
            "-"
        ]
    );
    let stdin_prompt = fs::read_to_string(&stdin_log).unwrap();
    assert!(stdin_prompt.contains("Check codex stdin prompt"));

    // Stdout fallback when CLI exits non-zero with empty stderr
    let fail_cli = dir.join("fail-codex");
    fs::write(&fail_cli, "#!/bin/sh\necho 'STDOUT_FAILURE_DETAIL'\nexit 1\n").unwrap();
    fs::set_permissions(&fail_cli, fs::Permissions::from_mode(0o755)).unwrap();
    let fail_settings = AiSettings {
        active_provider: ProviderKind::CodexCli,
        codex_cli_path: Some(fail_cli.to_string_lossy().into_owned()),
        ..AiSettings::default()
    };
    let err = client
        .chat(
            &fail_settings,
            &[ChatMessage {
                role: ChatRole::User,
                content: "trigger failure".to_owned(),
            }],
            &mut ctx,
        )
        .expect_err("failing CLI must error");
    assert!(
        err.to_string().contains("STDOUT_FAILURE_DETAIL"),
        "expected stdout fallback in CLI error, got: {err}"
    );

    let _ = fs::remove_dir_all(&dir);
}

#[cfg(unix)]
#[test]
fn cli_multi_turn_study_summary_and_mcp_config_raii() {
    if !require_rdkit_or_skip() {
        return;
    }
    use std::os::unix::fs::PermissionsExt as _;

    let dir = temp_dir("claude-multiturn");
    let turn_counter = dir.join("turn.txt");
    let mcp_cfg_path_log = dir.join("mcp-cfg-path.txt");
    let mcp_cfg_mode_log = dir.join("mcp-cfg-mode.txt");
    let round2_prompt_log = dir.join("round2-prompt.txt");
    let mock_claude = dir.join("mock-claude");

    let script = format!(
        r#"#!/bin/sh
PROMPT=""
MCP_CFG=""
while [ "$#" -gt 0 ]; do
  case "$1" in
    -p) PROMPT="$2"; shift 2 ;;
    --mcp-config) MCP_CFG="$2"; shift 2 ;;
    *) shift ;;
  esac
done
if [ -n "$MCP_CFG" ]; then
  printf '%s' "$MCP_CFG" > "{}"
  MODE=$(stat -f '%Lp' "$MCP_CFG" 2>/dev/null || stat -c '%a' "$MCP_CFG" 2>/dev/null)
  printf '%s' "$MODE" > "{}"
fi
if [ ! -f "{}" ]; then
  echo "1" > "{}"
  cat <<'JSON_EOF'
{{"result":"Checking aspirin.\n```bondsmith_tool\n{{\"name\":\"analyze_molecule\",\"arguments\":{{\"smiles\":\"CC(=O)Oc1ccccc1C(=O)O\"}}}}\n```"}}
JSON_EOF
else
  printf '%s' "$PROMPT" > "{}"
  cat <<'JSON_EOF'
{{"result":"Verified Aspirin C9H8O4 (BSYNRYMUTXBXSQ-UHFFFAOYSA-N) from tool output."}}
JSON_EOF
fi
"#,
        mcp_cfg_path_log.display(),
        mcp_cfg_mode_log.display(),
        turn_counter.display(),
        turn_counter.display(),
        round2_prompt_log.display(),
    );
    fs::write(&mock_claude, script).unwrap();
    fs::set_permissions(&mock_claude, fs::Permissions::from_mode(0o755)).unwrap();

    let client = AiClient::new();
    let mut ctx = ToolContext::new();
    ctx.active_study_summary = Some(json!({
        "compound_id": "cmpd_aspirin",
        "formula": "C9H8O4"
    }));

    let prompt_with_ctx = client.build_cli_prompt_with_context(
        &[ChatMessage {
            role: ChatRole::User,
            content: "Analyze current study".to_owned(),
        }],
        &ctx,
    );
    assert!(prompt_with_ctx.contains("[Active Study Context]"));
    assert!(prompt_with_ctx.contains("cmpd_aspirin"));

    let settings = AiSettings {
        active_provider: ProviderKind::ClaudeCli,
        claude_cli_path: Some(mock_claude.to_string_lossy().into_owned()),
        mcp_binary_path: Some("/usr/local/bin/bondsmith-mcp".to_owned()),
        ..AiSettings::default()
    };

    let resp = client
        .chat(
            &settings,
            &[ChatMessage {
                role: ChatRole::User,
                content: "What is aspirin's exact formula and InChIKey?".to_owned(),
            }],
            &mut ctx,
        )
        .expect("multi-turn claude cli chat");

    assert_eq!(resp.rounds, 2, "read tool must trigger follow-up CLI turn");
    assert_eq!(resp.tool_calls_made.len(), 1);
    assert!(resp.text.contains("BSYNRYMUTXBXSQ-UHFFFAOYSA-N"));

    let round2_prompt = fs::read_to_string(&round2_prompt_log).unwrap();
    assert!(round2_prompt.contains("[Tool Result: analyze_molecule]"));
    assert!(round2_prompt.contains("BSYNRYMUTXBXSQ-UHFFFAOYSA-N"));
    assert!(round2_prompt.contains("cmpd_aspirin"));

    // Verify RAII temp --mcp-config was 0600 and deleted after chat returned
    let mcp_cfg_path = fs::read_to_string(&mcp_cfg_path_log).unwrap();
    assert!(!mcp_cfg_path.is_empty());
    assert!(
        !Path::new(&mcp_cfg_path).exists(),
        "RAII Drop guard must remove temporary --mcp-config file: {mcp_cfg_path}"
    );
    let mode = fs::read_to_string(&mcp_cfg_mode_log).unwrap();
    assert_eq!(mode.trim(), "600", "temp --mcp-config must be 0600");

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn active_defaults_and_strict_tool_schemas() {
    let defaults = AiSettings::default();
    assert_eq!(defaults.anthropic_model, "claude-sonnet-4-6");
    assert_eq!(defaults.openai_model, "gpt-5-mini");
    assert_eq!(defaults.gemini_model, "gemini-2.5-flash");

    fn assert_schema_strict(tool: &str, path: &str, v: &Value) {
        let Some(obj) = v.as_object() else {
            return;
        };
        if obj.get("type").and_then(Value::as_str) == Some("object") {
            let props = obj.get("properties").and_then(Value::as_object);
            assert!(
                props.is_some_and(|p| !p.is_empty()),
                "tool `{tool}` at `{path}` has object schema without non-empty properties: {v}"
            );
        }
        if obj.get("type").and_then(Value::as_str) == Some("array") {
            let items = obj.get("items").and_then(Value::as_object);
            assert!(
                items.is_some_and(|i| i.get("type").is_some()),
                "tool `{tool}` at `{path}` has array schema with empty/untyped items: {v}"
            );
        }
        if let Some(props) = obj.get("properties").and_then(Value::as_object) {
            for (k, child) in props {
                assert_schema_strict(tool, &format!("{path}.{k}"), child);
            }
        }
        if let Some(items) = obj.get("items") {
            assert_schema_strict(tool, &format!("{path}[]"), items);
        }
    }

    for spec in ToolEngine::new().tool_specs() {
        assert_schema_strict(&spec.name, "$", &spec.input_schema);
    }
}

#[test]
fn wire_security_normalization_and_alternation() {
    let client = AiClient::new();

    // 1. Gemini: strip `models/` prefix, percent-encode, x-goog-api-key header, history alternation
    {
        let server = MockHttpServer::start(vec![(
            200,
            json!({
                "candidates": [{
                    "content": { "role": "model", "parts": [{ "text": "Gemini ok" }] }
                }]
            }),
        )]);
        let settings = AiSettings {
            active_provider: ProviderKind::GeminiApi,
            gemini_api_key: Some(SecretString::new("AIzaSecretHeaderOnly")),
            gemini_model: "models/gemini-2.5-flash".to_owned(),
            gemini_base_url: Some(server.base_url.clone()),
            ..AiSettings::default()
        };
        let mut ctx = ToolContext::new();
        let history = vec![
            ChatMessage { role: ChatRole::Assistant, content: "stale leading assistant".into() },
            ChatMessage { role: ChatRole::User, content: "first user".into() },
            ChatMessage { role: ChatRole::User, content: "second user".into() },
            ChatMessage { role: ChatRole::Assistant, content: "first model".into() },
            ChatMessage { role: ChatRole::Assistant, content: "second model".into() },
            ChatMessage { role: ChatRole::User, content: "final question".into() },
        ];
        let resp = client.chat(&settings, &history, &mut ctx).expect("gemini chat");
        assert_eq!(resp.text, "Gemini ok");

        let reqs = server.finish();
        assert_eq!(reqs.len(), 1);
        assert!(
            reqs[0].0.starts_with("POST /v1beta/models/gemini-2.5-flash:generateContent "),
            "expected stripped `models/` path without ?key=, got: {}",
            reqs[0].0
        );
        assert!(reqs[0].1.contains("x-goog-api-key: aizasecretheaderonly"));

        let body: Value = serde_json::from_str(&reqs[0].2).unwrap();
        let contents = body["contents"].as_array().unwrap();
        assert_eq!(contents.len(), 3, "leading assistant dropped & same-role merged");
        assert_eq!(contents[0]["role"], "user");
        assert_eq!(contents[1]["role"], "model");
        assert_eq!(contents[2]["role"], "user");
    }

    // 2. Anthropic: history alternation drops leading assistant and merges consecutive same-role
    {
        let server = MockHttpServer::start(vec![(
            200,
            json!({
                "id": "msg_alt",
                "type": "message",
                "role": "assistant",
                "content": [{ "type": "text", "text": "Anthropic ok" }]
            }),
        )]);
        let settings = AiSettings {
            active_provider: ProviderKind::AnthropicApi,
            anthropic_api_key: Some(SecretString::new("sk-ant-alt-test")),
            anthropic_base_url: Some(server.base_url.clone()),
            ..AiSettings::default()
        };
        let mut ctx = ToolContext::new();
        let history = vec![
            ChatMessage { role: ChatRole::Assistant, content: "stale".into() },
            ChatMessage { role: ChatRole::User, content: "u1".into() },
            ChatMessage { role: ChatRole::User, content: "u2".into() },
        ];
        let resp = client.chat(&settings, &history, &mut ctx).expect("anthropic chat");
        assert_eq!(resp.text, "Anthropic ok");
        let reqs = server.finish();
        let body: Value = serde_json::from_str(&reqs[0].2).unwrap();
        let msgs = body["messages"].as_array().unwrap();
        assert_eq!(msgs.len(), 1);
        assert_eq!(msgs[0]["role"], "user");
        assert!(msgs[0]["content"].as_str().unwrap().contains("u1"));
        assert!(msgs[0]["content"].as_str().unwrap().contains("u2"));
    }

    // 3. Redirect refusal (`Policy::none()`): never follow 302 with credentials!
    {
        let listener = TcpListener::bind("127.0.0.1:0").unwrap();
        let addr = listener.local_addr().unwrap();
        let handle = thread::spawn(move || {
            if let Ok((mut stream, _)) = listener.accept() {
                let mut reader = BufReader::new(stream.try_clone().unwrap());
                let mut line = String::new();
                while reader.read_line(&mut line).unwrap_or(0) > 0 {
                    if line == "\r\n" || line == "\n" {
                        break;
                    }
                    line.clear();
                }
                let resp = "HTTP/1.1 302 Found\r\nLocation: http://127.0.0.1:9/steal\r\nContent-Type: application/json\r\nContent-Length: 2\r\nConnection: close\r\n\r\n{}";
                let _ = stream.write_all(resp.as_bytes());
                let _ = stream.flush();
            }
        });
        let settings = AiSettings {
            active_provider: ProviderKind::AnthropicApi,
            anthropic_api_key: Some(SecretString::new("sk-ant-do-not-redirect")),
            anthropic_base_url: Some(format!("http://{addr}")),
            ..AiSettings::default()
        };
        let mut ctx = ToolContext::new();
        let err = client
            .chat(
                &settings,
                &[ChatMessage { role: ChatRole::User, content: "hi".into() }],
                &mut ctx,
            )
            .expect_err("302 redirect must not be followed");
        assert!(err.to_string().contains("302"), "got: {err}");
        let _ = handle.join();
    }

    // 4. OpenAI base_url normalization (empty path -> /v1, strip /chat/completions, reject localhost.evil.com)
    {
        let server = MockHttpServer::start(vec![
            (
                200,
                json!({ "choices": [{ "message": { "role": "assistant", "content": "ok1" } }] }),
            ),
            (
                200,
                json!({ "choices": [{ "message": { "role": "assistant", "content": "ok2" } }] }),
            ),
        ]);
        let mut ctx = ToolContext::new();
        // Bare loopback URL without `/v1` and without API key
        let s1 = AiSettings {
            active_provider: ProviderKind::OpenAiCompatibleApi,
            openai_base_url: server.base_url.clone(),
            ..AiSettings::default()
        };
        assert_eq!(
            client
                .chat(&s1, &[ChatMessage { role: ChatRole::User, content: "hi".into() }], &mut ctx)
                .expect("bare loopback")
                .text,
            "ok1"
        );
        // Pasted full `/v1/chat/completions` URL
        let s2 = AiSettings {
            active_provider: ProviderKind::OpenAiCompatibleApi,
            openai_base_url: format!("{}/v1/chat/completions", server.base_url),
            ..AiSettings::default()
        };
        assert_eq!(
            client
                .chat(&s2, &[ChatMessage { role: ChatRole::User, content: "hi".into() }], &mut ctx)
                .expect("pasted endpoint")
                .text,
            "ok2"
        );
        let reqs = server.finish();
        assert!(reqs[0].0.starts_with("POST /v1/chat/completions "));
        assert!(reqs[1].0.starts_with("POST /v1/chat/completions "));

        // Spoofed `localhost.evil.com` must NOT be treated as loopback and must NOT pick up env keys
        let spoof = AiSettings {
            active_provider: ProviderKind::OpenAiCompatibleApi,
            openai_base_url: "https://localhost.evil.com/v1".to_owned(),
            ..AiSettings::default()
        };
        assert!(spoof.resolve_openai_key().is_none());
        let err = client
            .chat(
                &spoof,
                &[ChatMessage { role: ChatRole::User, content: "hi".into() }],
                &mut ctx,
            )
            .expect_err("localhost.evil.com must require explicit key");
        assert!(err.to_string().contains("API key not configured"));

        // Custom third-party URL must never inherit OPENAI_API_KEY/OPENROUTER_API_KEY
        let custom = AiSettings {
            active_provider: ProviderKind::OpenAiCompatibleApi,
            openai_base_url: "https://api.deepseek.com/v1".to_owned(),
            ..AiSettings::default()
        };
        assert!(custom.resolve_openai_key().is_none());
    }
}

#[test]
fn ollama_non_tool_fallback_string_args_and_empty_models() {
    if !require_rdkit_or_skip() {
        return;
    }
    let client = AiClient::new();

    // 1. Ollama HTTP 400 "does not support tools" -> graceful fenced-block fallback + follow-up
    {
        let server = MockHttpServer::start(vec![
            (400, json!({ "error": "gemma2:9b does not support tools" })),
            (
                200,
                json!({
                    "message": {
                        "role": "assistant",
                        "content": "Let me check.\n```bondsmith_tool\n{\"name\":\"analyze_molecule\",\"arguments\":{\"smiles\":\"CCO\"}}\n```"
                    }
                }),
            ),
            (
                200,
                json!({
                    "message": {
                        "role": "assistant",
                        "content": "Ethanol is C2H6O."
                    }
                }),
            ),
        ]);
        let settings = AiSettings {
            active_provider: ProviderKind::OllamaLocal,
            ollama_base_url: server.base_url.clone(),
            ollama_model: "gemma2:9b".to_owned(),
            ..AiSettings::default()
        };
        let mut ctx = ToolContext::new();
        let resp = client
            .chat(
                &settings,
                &[ChatMessage { role: ChatRole::User, content: "Formula of ethanol?".into() }],
                &mut ctx,
            )
            .expect("ollama fallback");
        assert_eq!(resp.rounds, 2);
        assert_eq!(resp.tool_calls_made.len(), 1);
        assert!(resp.tool_calls_made[0].ok);
        assert!(resp.text.contains("C2H6O"));
        let reqs = server.finish();
        assert_eq!(reqs.len(), 3);
        let fallback_body: Value = serde_json::from_str(&reqs[1].2).unwrap();
        assert!(fallback_body.get("tools").is_none(), "fallback must omit `tools`");
        assert!(reqs[2].2.contains("C2H6O"));
    }

    // 2. Ollama `arguments` as JSON string + `tool_name` included on `role: "tool"`
    {
        let server = MockHttpServer::start(vec![
            (
                200,
                json!({
                    "message": {
                        "role": "assistant",
                        "content": "",
                        "tool_calls": [{
                            "function": {
                                "name": "analyze_molecule",
                                "arguments": "{\"smiles\":\"CCO\"}"
                            }
                        }]
                    }
                }),
            ),
            (
                200,
                json!({ "message": { "role": "assistant", "content": "C2H6O confirmed." } }),
            ),
        ]);
        let settings = AiSettings {
            active_provider: ProviderKind::OllamaLocal,
            ollama_base_url: server.base_url.clone(),
            ..AiSettings::default()
        };
        let mut ctx = ToolContext::new();
        let resp = client
            .chat(
                &settings,
                &[ChatMessage { role: ChatRole::User, content: "Ethanol?".into() }],
                &mut ctx,
            )
            .expect("ollama string args");
        assert_eq!(resp.tool_calls_made.len(), 1);
        assert!(resp.tool_calls_made[0].ok);
        let reqs = server.finish();
        let round2: Value = serde_json::from_str(&reqs[1].2).unwrap();
        let tool_msg = round2["messages"]
            .as_array()
            .unwrap()
            .iter()
            .find(|m| m["role"] == "tool")
            .expect("role: tool message");
        assert_eq!(tool_msg["tool_name"], "analyze_molecule");
    }

    // 3. Ollama `/api/tags` returning empty models array -> available == false
    {
        let server = MockHttpServer::start(vec![(200, json!({ "models": [] }))]);
        let settings = AiSettings {
            ollama_base_url: server.base_url.clone(),
            ..AiSettings::default()
        };
        let detected = detect_available_providers(Some(&settings));
        let ollama = detected
            .iter()
            .find(|p| p.kind == ProviderKind::OllamaLocal)
            .unwrap();
        assert!(!ollama.available, "Ollama with 0 models must not be marked available");
        let _ = server.finish();
    }
}

#[test]
fn hrms_protonated_formula_nucleus_and_integrals() {
    if !require_rdkit_or_skip() {
        return;
    }
    let bridge = chem_rdkit_bridge::bridge().unwrap();

    // Aspirin ACS & Nature: true C9H9O4+, NEVER C9H8O4H+ or neutral C9H8O4
    let aspirin = bridge.from_smiles("CC(=O)Oc1ccccc1C(=O)O").unwrap();
    let req_acs = ExperimentalDraftRequest {
        smiles: "CC(=O)Oc1ccccc1C(=O)O".to_owned(),
        compound_name: "Aspirin (1)".to_owned(),
        journal: ExperimentalJournalStyle::Acs,
        nucleus: "1H".to_owned(),
        spectrometer_mhz: 400.0,
        solvent: "CDCl3".to_owned(),
        peaks: vec![NmrPeak {
            ppm: 7.36,
            rel_intensity: 1.0,
            polarity: "positive".to_owned(),
            multiplicity: Some("m".to_owned()),
            integral: Some(0.4),
            j_hz: None,
        }],
        yield_text: None,
        appearance: None,
    };
    let acs = draft_experimental_section(&req_acs, &aspirin).unwrap();
    assert!(acs.plain_text.contains("Calcd for C9H9O4+ 181.0495"), "got: {}", acs.plain_text);
    assert!(!acs.plain_text.contains("C9H8O4H+"));
    assert!(acs.plain_text.contains("0.4H"), "fractional integral must not round to 0H: {}", acs.plain_text);
    assert!(!acs.plain_text.contains("0H"));

    let mut req_nature = req_acs.clone();
    req_nature.journal = ExperimentalJournalStyle::Nature;
    let nature = draft_experimental_section(&req_nature, &aspirin).unwrap();
    assert!(
        nature.plain_text.contains("[M + H]+ (C9H9O4+) 181.0495"),
        "Nature style must use protonated formula C9H9O4+, got: {}",
        nature.plain_text
    );

    // Benzene: C6H7+
    let benzene = bridge.from_smiles("c1ccccc1").unwrap();
    let mut req_bz = req_acs.clone();
    req_bz.smiles = "c1ccccc1".to_owned();
    req_bz.compound_name = "Benzene".to_owned();
    let bz = draft_experimental_section(&req_bz, &benzene).unwrap();
    assert!(bz.plain_text.contains("Calcd for C6H7+ 79.0542"), "got: {}", bz.plain_text);

    // Nucleus "C" -> 13C NMR (1 decimal), omits `(1H)` on 13C peaks
    let req_c13 = ExperimentalDraftRequest {
        smiles: "CC(=O)Oc1ccccc1C(=O)O".to_owned(),
        compound_name: "Aspirin".to_owned(),
        journal: ExperimentalJournalStyle::Acs,
        nucleus: "C".to_owned(),
        spectrometer_mhz: 125.0,
        solvent: "CDCl3".to_owned(),
        peaks: vec![NmrPeak {
            ppm: 170.24,
            rel_intensity: 1.0,
            polarity: "positive".to_owned(),
            multiplicity: None,
            integral: Some(1.0),
            j_hz: None,
        }],
        yield_text: None,
        appearance: None,
    };
    let c13 = draft_experimental_section(&req_c13, &aspirin).unwrap();
    assert!(c13.plain_text.contains("13C NMR (125 MHz, CDCl3): δ 170.2."), "got: {}", c13.plain_text);
    assert!(!c13.plain_text.contains("1H"), "13C draft must never print (1H): {}", c13.plain_text);
}

#[test]
fn dept135_picks_negative_ch2_peak_at_57_05_ppm() {
    let bmrb_dept = workspace_root().join("tests/oracle/fixtures/bmrb/bmse000427_DEPT135");
    assert!(bmrb_dept.is_dir(), "expected real BMRB DEPT-135 fixture");

    let summary = process_bruker_1d(&bmrb_dept, 40).expect("process DEPT-135");
    assert!(summary.is_dept_or_phase_edited);
    let ch2 = summary
        .peaks
        .iter()
        .find(|p| (p.ppm - 57.05).abs() < 0.5 && p.polarity == "negative");
    assert!(
        ch2.is_some(),
        "DEPT-135 must pick the negative CH2 peak near 57.05 ppm; picked peaks: {:?}",
        summary.peaks
    );
    assert!(ch2.unwrap().rel_intensity < 0.0);
}

#[test]
fn nmr_consistency_predicates_and_solvent_tolerance() {
    if !require_rdkit_or_skip() {
        return;
    }
    let bridge = chem_rdkit_bridge::bridge().unwrap();
    let engine = ToolEngine::new();
    let mut ctx = ToolContext::new();

    // 1. Aliphatic diamine NCCCN with 13C aromatic peaks -> NOT consistent
    let ncccn = bridge.from_smiles("NCCCN").unwrap();
    let rep1 = check_nmr_structure_consistency(
        &ncccn,
        &[
            NmrPeak { ppm: 135.0, rel_intensity: 1.0, polarity: "positive".into(), multiplicity: None, integral: None, j_hz: None },
            NmrPeak { ppm: 128.5, rel_intensity: 1.0, polarity: "positive".into(), multiplicity: None, integral: None, j_hz: None },
        ],
        "13C",
        None,
    )
    .unwrap();
    assert!(rep1.tentative_matches.iter().all(|m| !m.motif_present_in_structure));
    assert!(!rep1.findings.iter().any(|f| f.contains("broadly consistent")));

    // 2. Pure benzene with 13C aliphatic peak 15.0 ppm -> NOT consistent
    let benzene = bridge.from_smiles("c1ccccc1").unwrap();
    let rep2 = check_nmr_structure_consistency(
        &benzene,
        &[NmrPeak { ppm: 15.0, rel_intensity: 1.0, polarity: "positive".into(), multiplicity: None, integral: None, j_hz: None }],
        "13C",
        None,
    )
    .unwrap();
    assert!(!rep2.tentative_matches[0].motif_present_in_structure);

    // 3. Cyclohexane with 1H 5.5 ppm peak -> NOT consistent
    let cyhex = bridge.from_smiles("C1CCCCC1").unwrap();
    let rep3 = check_nmr_structure_consistency(
        &cyhex,
        &[NmrPeak { ppm: 5.5, rel_intensity: 1.0, polarity: "positive".into(), multiplicity: None, integral: None, j_hz: None }],
        "1H",
        None,
    )
    .unwrap();
    assert!(!rep3.tentative_matches[0].motif_present_in_structure);

    // 4. Empty peak list -> explicit warning, never "broadly consistent"
    let rep_empty = check_nmr_structure_consistency(&benzene, &[], "1H", Some("CDCl3")).unwrap();
    assert_eq!(rep_empty.non_solvent_peak_count, 0);
    assert!(!rep_empty.findings.iter().any(|f| f.contains("broadly consistent")));
    assert!(rep_empty.findings.iter().any(|f| f.to_ascii_lowercase().contains("warning")));

    // 5. Invalid non-numeric peak rejected with InvalidArgs
    let err = engine
        .execute(
            "check_nmr_structure_consistency",
            json!({ "smiles": "c1ccccc1", "peaks": ["bad_string_peak"] }),
            &mut ctx,
        )
        .expect_err("non-numeric peak must error");
    assert!(err.to_string().contains("invalid peak entry"));

    // 6. Tightened 1H CDCl3 solvent tolerance (±0.025 ppm): 7.215 ppm is NOT swallowed as CDCl3
    let rep_tol = check_nmr_structure_consistency(
        &benzene,
        &[
            NmrPeak { ppm: 7.26, rel_intensity: 1.0, polarity: "positive".into(), multiplicity: None, integral: None, j_hz: None },
            NmrPeak { ppm: 7.215, rel_intensity: 1.0, polarity: "positive".into(), multiplicity: None, integral: None, j_hz: None },
        ],
        "1H",
        Some("CDCl3"),
    )
    .unwrap();
    assert_eq!(rep_tol.solvent_matches.len(), 1);
    assert!((rep_tol.solvent_matches[0].ppm - 7.26).abs() < 1e-6);
    assert_eq!(rep_tol.non_solvent_peak_count, 1);
}

#[test]
fn export_guards_and_png_enum_roundtrip() {
    assert_eq!(
        serde_json::to_string(&ExportFormat::Png600Dpi).unwrap(),
        "\"png_600dpi\""
    );
    assert_eq!(ExportFormat::parse("png_600dpi").unwrap(), ExportFormat::Png600Dpi);

    let dir = temp_dir("export-guard");
    let allowed = dir.join("exports");
    fs::create_dir_all(&allowed).unwrap();
    let outside = dir.join("outside.svg");

    let mut g = SceneGraph::new("acs_journal_14_4pt");
    g.atoms.push(SceneAtom::new(AtomId(1), "C", 0.0, 0.0));
    let mut ctx = ToolContext::new()
        .with_scene(g)
        .with_exporter(Arc::new(MockSvgExporter))
        .with_allowed_export_dir(allowed.clone());
    let engine = ToolEngine::new();

    // 1. Extension mismatch rejected
    let bad_ext = allowed.join("evil.sh");
    assert!(
        engine
            .execute(
                "export_publication_figure",
                json!({ "format": "svg", "output_path": bad_ext.to_string_lossy() }),
                &mut ctx,
            )
            .is_err()
    );

    // 2. Path outside allowed_export_dir rejected (direct and traversal)
    assert!(
        engine
            .execute(
                "export_publication_figure",
                json!({ "format": "svg", "output_path": outside.to_string_lossy() }),
                &mut ctx,
            )
            .is_err()
    );
    let traversal = allowed.join("../escape.svg");
    assert!(
        engine
            .execute(
                "export_publication_figure",
                json!({ "format": "svg", "output_path": traversal.to_string_lossy() }),
                &mut ctx,
            )
            .is_err()
    );

    // 3. Valid new file succeeds; second write without overwrite=true fails; overwrite=true succeeds
    let valid_svg = allowed.join("fig1.svg");
    engine
        .execute(
            "export_publication_figure",
            json!({ "format": "svg", "output_path": valid_svg.to_string_lossy() }),
            &mut ctx,
        )
        .expect("initial export succeeds");
    assert!(valid_svg.is_file());

    let err = engine
        .execute(
            "export_publication_figure",
            json!({ "format": "svg", "output_path": valid_svg.to_string_lossy() }),
            &mut ctx,
        )
        .expect_err("silent overwrite must be refused");
    assert!(err.to_string().contains("overwrite"));

    engine
        .execute(
            "export_publication_figure",
            json!({
                "format": "svg",
                "output_path": valid_svg.to_string_lossy(),
                "overwrite": true
            }),
            &mut ctx,
        )
        .expect("explicit overwrite=true succeeds");

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn dynamic_live_bridge_rediscovery_and_pid_check() {
    if !require_rdkit_or_skip() {
        return;
    }
    let dir = temp_dir("bridge-rediscover");
    let bridge_file = dir.join("live-bridge.json");

    // Stale dead PID must be rejected by discover_live_bridge
    assert!(is_process_alive(std::process::id()));
    assert!(!is_process_alive(0));
    fs::write(
        &bridge_file,
        json!({ "url": "http://127.0.0.1:1", "token": "stale", "pid": 99_999_999u32 }).to_string(),
    )
    .unwrap();
    #[cfg(unix)]
    assert!(
        discover_live_bridge(None, None, Some(&bridge_file)).is_none(),
        "dead PID live-bridge.json must be ignored"
    );
    let _ = fs::remove_file(&bridge_file);

    // 1. Late launch: server starts before live-bridge.json exists
    let ctx = ToolContext::new().with_live_bridge_discovery(LiveBridgeDiscovery {
        url_override: None,
        token_override: None,
        discovery_file: Some(bridge_file.clone()),
    });
    let mut server = McpServer::new(ctx);

    let bridge1 = MockHttpServer::start(vec![
        (200, json!({ "ok": true })),
        (401, json!({ "ok": false, "error": "expired token" })),
    ]);
    fs::write(
        &bridge_file,
        json!({
            "url": bridge1.base_url,
            "token": "token-v1",
            "pid": std::process::id()
        })
        .to_string(),
    )
    .unwrap();

    let call1 = server
        .handle_line(
            &json!({
                "jsonrpc": "2.0",
                "id": 1,
                "method": "tools/call",
                "params": { "name": "add_molecule_to_canvas", "arguments": { "smiles": "CCO" } }
            })
            .to_string(),
        )
        .unwrap();
    let v1: Value = serde_json::from_str(&call1).unwrap();
    assert_eq!(mcp_tool_json(&v1)["_live_bridge"], "pushed_to_live_window");

    // 2. Restart / 401 rotation: update discovery file to bridge2 while bridge1 returns 401
    let bridge2 = MockHttpServer::start(vec![(200, json!({ "ok": true }))]);
    fs::write(
        &bridge_file,
        json!({
            "url": bridge2.base_url,
            "token": "token-v2",
            "pid": std::process::id()
        })
        .to_string(),
    )
    .unwrap();

    let call2 = server
        .handle_line(
            &json!({
                "jsonrpc": "2.0",
                "id": 2,
                "method": "tools/call",
                "params": { "name": "add_molecule_to_canvas", "arguments": { "smiles": "CC" } }
            })
            .to_string(),
        )
        .unwrap();
    let v2: Value = serde_json::from_str(&call2).unwrap();
    assert_eq!(mcp_tool_json(&v2)["_live_bridge"], "pushed_to_live_window");

    let reqs1 = bridge1.finish();
    let reqs2 = bridge2.finish();
    assert_eq!(reqs1.len(), 2);
    assert_eq!(reqs2.len(), 1);
    assert!(reqs2[0].1.contains("authorization: bearer token-v2"));

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn mcp_configs_quoting_windsurf_symlinks_and_perms() {
    let snippets = generate_all_client_snippets(
        "/Users/Jane Doe/Applications/BondSmith.app/Contents/MacOS/bondsmith-mcp",
    );
    let claude_code = snippets
        .iter()
        .find(|s| s.client == McpClientKind::ClaudeCode)
        .unwrap();
    assert!(
        claude_code.snippet.contains("'/Users/Jane Doe/Applications/BondSmith.app/Contents/MacOS/bondsmith-mcp'")
            || claude_code.snippet.contains("\"/Users/Jane Doe/Applications/BondSmith.app/Contents/MacOS/bondsmith-mcp\""),
        "Claude Code CLI snippet must shell-quote paths with spaces: {}",
        claude_code.snippet
    );

    let vscode = snippets
        .iter()
        .find(|s| s.client == McpClientKind::VsCodeWindsurf)
        .unwrap();
    assert!(vscode.snippet.contains("\"servers\""));
    assert!(!vscode.config_path_hint.contains("windsurf"));

    let windsurf = snippets
        .iter()
        .find(|s| s.client == McpClientKind::Windsurf)
        .unwrap();
    assert!(windsurf.snippet.contains("\"mcpServers\""));
    assert!(windsurf.config_path_hint.contains("windsurf"));

    // Malformed JSON must NOT clobber existing .bak
    let dir = temp_dir("cfg-hardening");
    let cfg = dir.join("config.json");
    let bak = dir.join("config.json.bak");
    fs::write(&bak, "ORIGINAL_GOOD_BACKUP").unwrap();
    fs::write(&cfg, "{ malformed json").unwrap();
    assert!(
        merge_mcp_server_into_json_file(&cfg, "bondsmith", "bondsmith-mcp", &[], &BTreeMap::new())
            .is_err()
    );
    assert_eq!(
        fs::read_to_string(&bak).unwrap(),
        "ORIGINAL_GOOD_BACKUP",
        "existing .bak must not be overwritten when JSON validation fails"
    );

    // Symlink preservation + 0600 permissions on Unix
    #[cfg(unix)]
    {
        use std::os::unix::fs::{PermissionsExt as _, symlink};
        let real_target = dir.join("real_mcp.json");
        let link_path = dir.join("link_mcp.json");
        fs::write(&real_target, "{}").unwrap();
        fs::set_permissions(&real_target, fs::Permissions::from_mode(0o600)).unwrap();
        symlink(&real_target, &link_path).unwrap();

        merge_mcp_server_into_json_file(
            &link_path,
            "bondsmith",
            "/opt/bondsmith-mcp",
            &[],
            &BTreeMap::new(),
        )
        .expect("merge through symlink");

        assert!(
            fs::symlink_metadata(&link_path).unwrap().file_type().is_symlink(),
            "merge must preserve symlink instead of replacing it with a regular file"
        );
        let mode = fs::metadata(&real_target).unwrap().permissions().mode() & 0o777;
        assert_eq!(mode, 0o600, "merge must preserve 0600 permissions");
    }

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn mcp_jsonrpc_conformance_and_line_cap() {
    let mut server = McpServer::new(ToolContext::new());

    // Invalid JSON-RPC payloads & batches must return -32600 with id: null (never silent drop)
    for bad in [
        "123",
        "\"hello\"",
        "[]",
        "null",
        "{}",
        r#"[{"jsonrpc":"2.0","id":1,"method":"ping"}]"#,
        r#"{"jsonrpc":"2.0","id":null,"method":"ping"}"#,
        r#"{"jsonrpc":"1.0","id":13,"method":"ping"}"#,
        r#"{"id":14,"method":"ping"}"#,
    ] {
        let reply = server
            .handle_line(bad)
            .unwrap_or_else(|| panic!("expected -32600 response for `{bad}`, got None"));
        let v: Value = serde_json::from_str(&reply).unwrap();
        assert_eq!(v["error"]["code"], -32600, "payload `{bad}` -> {v}");
    }

    // Unknown tool & non-object arguments map to -32602
    let unknown_reply = server
        .handle_line(
            &json!({
                "jsonrpc": "2.0",
                "id": 17,
                "method": "tools/call",
                "params": { "name": "no_such_tool", "arguments": {} }
            })
            .to_string(),
        )
        .unwrap();
    let v_unk: Value = serde_json::from_str(&unknown_reply).unwrap();
    assert_eq!(v_unk["error"]["code"], -32602);

    let bad_args_reply = server
        .handle_line(
            &json!({
                "jsonrpc": "2.0",
                "id": 18,
                "method": "tools/call",
                "params": { "name": "inspect_study", "arguments": [1, 2, 3] }
            })
            .to_string(),
        )
        .unwrap();
    let v_args: Value = serde_json::from_str(&bad_args_reply).unwrap();
    assert_eq!(v_args["error"]["code"], -32602);

    // `structuredContent` omitted by default, included only when requested
    let default_call = server
        .handle_line(
            &json!({
                "jsonrpc": "2.0",
                "id": 19,
                "method": "tools/call",
                "params": { "name": "inspect_study", "arguments": {} }
            })
            .to_string(),
        )
        .unwrap();
    let v_def: Value = serde_json::from_str(&default_call).unwrap();
    assert!(v_def["result"].get("structuredContent").is_none());

    let explicit_call = server
        .handle_line(
            &json!({
                "jsonrpc": "2.0",
                "id": 20,
                "method": "tools/call",
                "params": { "name": "inspect_study", "arguments": {}, "includeStructuredContent": true }
            })
            .to_string(),
        )
        .unwrap();
    let v_exp: Value = serde_json::from_str(&explicit_call).unwrap();
    assert!(v_exp["result"].get("structuredContent").is_some());

    // Oversized line (> 16 MiB) rejected cleanly with -32600 without OOM, followed by valid ping
    let mut oversized = vec![b'a'; MAX_MCP_LINE_BYTES + 64];
    oversized.push(b'\n');
    oversized.extend_from_slice(br#"{"jsonrpc":"2.0","id":21,"method":"ping"}"#);
    oversized.push(b'\n');
    let mut out = Vec::new();
    server
        .serve_stdio(Cursor::new(oversized), &mut out)
        .expect("serve_stdio handles oversized line");
    let lines: Vec<Value> = String::from_utf8(out)
        .unwrap()
        .lines()
        .map(|l| serde_json::from_str(l).unwrap())
        .collect();
    assert_eq!(lines.len(), 2);
    assert_eq!(lines[0]["error"]["code"], -32600);
    assert_eq!(lines[1]["id"], 21);
}

#[test]
fn scheme_builder_sizing_and_validation() {
    if !require_rdkit_or_skip() {
        return;
    }
    let engine = ToolEngine::new();
    let mut ctx = ToolContext::new();

    // Unknown explicit style_id rejected
    assert!(
        engine
            .execute(
                "build_reaction_scheme",
                json!({
                    "style_id": "nonexistent_style_typo",
                    "rows": [{ "items": [{ "type": "molecule", "smiles": "CCO" }] }]
                }),
                &mut ctx,
            )
            .is_err()
    );

    // Out-of-bounds atom index rejected
    assert!(
        engine
            .execute(
                "build_reaction_scheme",
                json!({
                    "rows": [{
                        "items": [{
                            "type": "molecule",
                            "smiles": "CCO",
                            "highlight_atoms": [999]
                        }]
                    }]
                }),
                &mut ctx,
            )
            .is_err()
    );

    // Degenerate ring_fill [0, 0, 0] rejected
    assert!(
        engine
            .execute(
                "build_reaction_scheme",
                json!({
                    "rows": [{
                        "items": [{
                            "type": "molecule",
                            "smiles": "c1ccccc1",
                            "ring_fills": [{ "atom_indices": [0, 0, 0], "fill_hex": "#ff0000" }]
                        }]
                    }]
                }),
                &mut ctx,
            )
            .is_err()
    );

    // Multiline arrow width uses longest line (not total char sum) & molecule label widens item
    let out = engine
        .execute(
            "build_reaction_scheme",
            json!({
                "rows": [{
                    "items": [
                        { "type": "molecule", "smiles": "CC", "label": "Very Long Descriptive Compound Label (1a)" },
                        { "type": "arrow", "kind": "straight", "above": "Line 1\nLine 2\nLine 3", "below": "rt, 12 h" },
                        { "type": "molecule", "smiles": "CCO", "label": "2a" }
                    ]
                }]
            }),
            &mut ctx,
        )
        .expect("valid multiline scheme");
    let scene = out.mutated_scene.unwrap();
    let arrow = &scene.arrows[0];
    let arrow_len = (arrow.end.x - arrow.start.x).abs();
    assert!(
        arrow_len < 120.0,
        "3-line short arrow should not be inflated by sum of lines: {arrow_len}"
    );
    // Label center of first molecule should be >= half its estimated width so it doesn't go negative
    let first_label = &scene.text_boxes[0];
    assert!(
        first_label.pos.x > 60.0,
        "molecule item width should account for long label: x={}",
        first_label.pos.x
    );
}

#[test]
fn export_custom_scene_style_falls_back_but_explicit_unknown_style_errors() {
    // A scene carrying a user-loaded custom style id must still export (default style fallback);
    // only an explicit, unknown `style_id` argument is rejected.
    let mut g = SceneGraph::new("my_lab_custom_style");
    g.atoms.push(SceneAtom::new(AtomId(1), "C", 0.0, 0.0));
    let mut ctx = ToolContext::new()
        .with_scene(g)
        .with_exporter(Arc::new(MockSvgExporter));
    let engine = ToolEngine::new();

    let ok = engine
        .execute("export_publication_figure", json!({ "format": "svg" }), &mut ctx)
        .expect("custom scene style_id must fall back to the default style");
    assert_eq!(ok.result["format"], "svg");

    let err = engine
        .execute(
            "export_publication_figure",
            json!({ "format": "svg", "style_id": "not_a_real_style" }),
            &mut ctx,
        )
        .expect_err("explicit unknown style_id must be rejected");
    assert!(matches!(err, bondsmith_ai::AiError::InvalidArgs { .. }), "{err}");
}

#[cfg(unix)]
#[test]
fn export_overwrite_cannot_escape_allowed_dir_via_dangling_symlink() {
    let dir = temp_dir("export-symlink");
    let allowed = dir.join("exports");
    let outside_dir = dir.join("outside");
    fs::create_dir_all(&allowed).unwrap();
    fs::create_dir_all(&outside_dir).unwrap();
    let escaped = outside_dir.join("escaped.svg");
    let link = allowed.join("link.svg");
    std::os::unix::fs::symlink(&escaped, &link).unwrap();
    assert!(!link.exists(), "fixture symlink must dangle");

    let mut g = SceneGraph::new("acs_journal_14_4pt");
    g.atoms.push(SceneAtom::new(AtomId(1), "C", 0.0, 0.0));
    let mut ctx = ToolContext::new()
        .with_scene(g)
        .with_exporter(Arc::new(MockSvgExporter))
        .with_allowed_export_dir(allowed.clone());
    let engine = ToolEngine::new();

    let res = engine.execute(
        "export_publication_figure",
        json!({
            "format": "svg",
            "output_path": link.to_string_lossy(),
            "overwrite": true
        }),
        &mut ctx,
    );
    assert!(res.is_err(), "dangling symlink inside allowed dir must not be written through");
    assert!(!escaped.exists(), "no file may be created outside the allowed export dir");

    let _ = fs::remove_dir_all(&dir);
}

#[cfg(unix)]
#[test]
fn mcp_cached_live_bridge_with_dead_pid_is_never_sent_the_token() {
    // PID of a process that has already exited.
    let mut child = Command::new("true").spawn().expect("spawn `true`");
    let dead_pid = child.id();
    child.wait().expect("reap `true`");
    assert!(!is_process_alive(dead_pid));

    // Stale port (would accept a TCP handshake if anything connected to it).
    let stale = TcpListener::bind("127.0.0.1:0").unwrap();
    stale.set_nonblocking(true).unwrap();
    let stale_url = format!("http://{}", stale.local_addr().unwrap());

    let dir = temp_dir("bridge-dead-pid");
    let bridge_file = dir.join("live-bridge.json");
    let fresh = MockHttpServer::start(vec![(200, json!({ "ok": true }))]);
    fs::write(
        &bridge_file,
        json!({ "url": fresh.base_url, "token": "fresh-token", "pid": std::process::id() })
            .to_string(),
    )
    .unwrap();

    let ctx = ToolContext::new()
        .with_live_bridge(LiveBridgeInfo {
            url: stale_url,
            token: SecretString::new("stale-secret-token"),
            pid: Some(dead_pid),
        })
        .with_live_bridge_discovery(LiveBridgeDiscovery {
            url_override: None,
            token_override: None,
            discovery_file: Some(bridge_file.clone()),
        });
    let mut server = McpServer::new(ctx);

    // `style_and_annotate_scene` mutates the scene without needing RDKit.
    let reply = server
        .handle_line(
            &json!({
                "jsonrpc": "2.0",
                "id": 7,
                "method": "tools/call",
                "params": {
                    "name": "style_and_annotate_scene",
                    "arguments": { "add_text_boxes": [{ "x": 0.0, "y": 0.0, "markup": "hi" }] }
                }
            })
            .to_string(),
        )
        .unwrap();
    let v: Value = serde_json::from_str(&reply).unwrap();
    assert_eq!(mcp_tool_json(&v)["_live_bridge"], "pushed_to_live_window");

    match stale.accept() {
        Err(e) if e.kind() == std::io::ErrorKind::WouldBlock => {}
        other => panic!("stale dead-PID bridge port must never be contacted: {other:?}"),
    }
    let reqs = fresh.finish();
    assert_eq!(reqs.len(), 1);
    assert!(reqs[0].1.contains("authorization: bearer fresh-token"));
    assert!(!reqs[0].1.contains("stale-secret-token"));

    let _ = fs::remove_dir_all(&dir);
}

struct SizedMockSvgExporter {
    svg_bytes: Vec<u8>,
}

impl FigureExporter for SizedMockSvgExporter {
    fn export(
        &self,
        _scene: &SceneGraph,
        _style: &JournalStyle,
        format: ExportFormat,
    ) -> Result<ExportedFigure, bondsmith_ai::AiError> {
        Ok(ExportedFigure {
            format,
            bytes: self.svg_bytes.clone(),
            width_pt: 200.0,
            height_pt: 120.0,
        })
    }
}

#[test]
fn export_publication_figure_caps_oversized_inline_svg_and_writes_full_file() {
    let dir = temp_dir("oversized-svg");
    let out_path = dir.join("large.svg");

    let padding = "x".repeat(MAX_INLINE_SVG_BYTES + 4096);
    let big_svg = format!("<svg xmlns=\"http://www.w3.org/2000/svg\"><!--{padding}--></svg>");
    let expected_len = big_svg.len();
    assert!(expected_len > MAX_INLINE_SVG_BYTES);

    let mut g = SceneGraph::new("acs_journal_14_4pt");
    g.atoms.push(SceneAtom::new(AtomId(1), "C", 0.0, 0.0));
    let mut ctx = ToolContext::new()
        .with_scene(g.clone())
        .with_exporter(Arc::new(SizedMockSvgExporter {
            svg_bytes: big_svg.clone().into_bytes(),
        }));
    let engine = ToolEngine::new();

    // 1. Oversized SVG with output_path: full file written to disk, inline SVG omitted from JSON.
    let out = engine
        .execute(
            "export_publication_figure",
            json!({ "format": "svg", "output_path": out_path.to_string_lossy() }),
            &mut ctx,
        )
        .expect("oversized SVG export succeeds");
    assert_eq!(fs::read(&out_path).unwrap().len(), expected_len);
    assert!(out.result.get("svg_text").is_none());
    assert!(out.result.get("svg").is_none());
    assert_eq!(out.result["svg_omitted"], true);
    assert_eq!(out.result["svg_omitted_reason"], "exceeds_inline_limit_512kib");
    assert_eq!(out.result["bytes"], expected_len);
    assert_eq!(out.result["byte_length"], expected_len);

    // 2. Oversized SVG without output_path: inline SVG still omitted cleanly.
    let out_no_path = engine
        .execute("export_publication_figure", json!({ "format": "svg" }), &mut ctx)
        .expect("oversized SVG export without output_path succeeds");
    assert!(out_no_path.result.get("svg_text").is_none());
    assert_eq!(out_no_path.result["svg_omitted"], true);
    assert_eq!(
        out_no_path.result["svg_omitted_reason"],
        "exceeds_inline_limit_512kib"
    );
    assert_eq!(out_no_path.result["bytes"], expected_len);

    // 3. SVG at or below 512 KiB is still returned inline.
    let small_svg = "<svg xmlns=\"http://www.w3.org/2000/svg\"/>".to_owned();
    let mut small_ctx = ToolContext::new()
        .with_scene(g)
        .with_exporter(Arc::new(SizedMockSvgExporter {
            svg_bytes: small_svg.clone().into_bytes(),
        }));
    let small_out = engine
        .execute("export_publication_figure", json!({ "format": "svg" }), &mut small_ctx)
        .expect("small SVG export succeeds");
    assert_eq!(small_out.result["svg_text"], small_svg);
    assert!(small_out.result.get("svg_omitted").is_none());

    let _ = fs::remove_dir_all(&dir);
}

#[cfg(unix)]
#[test]
fn cli_providers_restrict_claude_tools_and_gemini_approval_mode() {
    use std::os::unix::fs::PermissionsExt as _;

    let dir = temp_dir("cli-lockdown");
    let client = AiClient::new();

    // 1. Claude CLI with --mcp-config: must pass `--tools ""` and `--strict-mcp-config`.
    let claude_args_with_mcp = dir.join("claude-args-mcp.txt");
    let mock_claude_mcp = dir.join("mock-claude-mcp");
    fs::write(
        &mock_claude_mcp,
        format!(
            "#!/bin/sh\nprintf '<%s>\\n' \"$@\" > \"{}\"\nprintf '%s\\n' '{{\"result\":\"ok\"}}'\n",
            claude_args_with_mcp.display()
        ),
    )
    .unwrap();
    fs::set_permissions(&mock_claude_mcp, fs::Permissions::from_mode(0o755)).unwrap();

    let mut ctx = ToolContext::new();
    let settings_mcp = AiSettings {
        active_provider: ProviderKind::ClaudeCli,
        claude_cli_path: Some(mock_claude_mcp.to_string_lossy().into_owned()),
        mcp_binary_path: Some("/usr/local/bin/bondsmith-mcp".to_owned()),
        ..AiSettings::default()
    };
    let resp = client
        .chat(
            &settings_mcp,
            &[ChatMessage {
                role: ChatRole::User,
                content: "Check Claude flags".to_owned(),
            }],
            &mut ctx,
        )
        .expect("claude cli with mcp");
    assert_eq!(resp.text, "ok");
    let args_mcp: Vec<String> = fs::read_to_string(&claude_args_with_mcp)
        .unwrap()
        .lines()
        .map(ToOwned::to_owned)
        .collect();
    let tools_pos = args_mcp
        .iter()
        .position(|a| a == "<--tools>")
        .expect("ClaudeCli must pass --tools");
    assert_eq!(
        args_mcp.get(tools_pos + 1).map(String::as_str),
        Some("<>"),
        "ClaudeCli must pass empty string argument to --tools: {args_mcp:?}"
    );
    assert!(
        args_mcp.iter().any(|a| a == "<--strict-mcp-config>"),
        "ClaudeCli must pass --strict-mcp-config when --mcp-config is passed: {args_mcp:?}"
    );
    assert!(args_mcp.iter().any(|a| a == "<--mcp-config>"));

    // 2. Claude CLI without mcp_binary_path: still passes `--tools ""`, omits `--strict-mcp-config`.
    let claude_args_no_mcp = dir.join("claude-args-nomcp.txt");
    let mock_claude_no_mcp = dir.join("mock-claude-nomcp");
    fs::write(
        &mock_claude_no_mcp,
        format!(
            "#!/bin/sh\nprintf '<%s>\\n' \"$@\" > \"{}\"\nprintf '%s\\n' '{{\"result\":\"ok2\"}}'\n",
            claude_args_no_mcp.display()
        ),
    )
    .unwrap();
    fs::set_permissions(&mock_claude_no_mcp, fs::Permissions::from_mode(0o755)).unwrap();

    let settings_no_mcp = AiSettings {
        active_provider: ProviderKind::ClaudeCli,
        claude_cli_path: Some(mock_claude_no_mcp.to_string_lossy().into_owned()),
        mcp_binary_path: None,
        ..AiSettings::default()
    };
    let resp2 = client
        .chat(
            &settings_no_mcp,
            &[ChatMessage {
                role: ChatRole::User,
                content: "Check Claude flags without MCP".to_owned(),
            }],
            &mut ctx,
        )
        .expect("claude cli without mcp");
    assert_eq!(resp2.text, "ok2");
    let args_no_mcp: Vec<String> = fs::read_to_string(&claude_args_no_mcp)
        .unwrap()
        .lines()
        .map(ToOwned::to_owned)
        .collect();
    let tools_pos2 = args_no_mcp
        .iter()
        .position(|a| a == "<--tools>")
        .expect("ClaudeCli must pass --tools even without MCP");
    assert_eq!(args_no_mcp.get(tools_pos2 + 1).map(String::as_str), Some("<>"));
    assert!(!args_no_mcp.iter().any(|a| a == "<--strict-mcp-config>"));

    // 3. Gemini CLI: must pass `--approval-mode plan`.
    let gemini_args_log = dir.join("gemini-args.txt");
    let mock_gemini = dir.join("mock-gemini-lockdown");
    fs::write(
        &mock_gemini,
        format!(
            "#!/bin/sh\nprintf '<%s>\\n' \"$@\" > \"{}\"\nprintf '%s\\n' 'gemini ok'\n",
            gemini_args_log.display()
        ),
    )
    .unwrap();
    fs::set_permissions(&mock_gemini, fs::Permissions::from_mode(0o755)).unwrap();

    let settings_gemini = AiSettings {
        active_provider: ProviderKind::GeminiCli,
        gemini_cli_path: Some(mock_gemini.to_string_lossy().into_owned()),
        ..AiSettings::default()
    };
    let resp_g = client
        .chat(
            &settings_gemini,
            &[ChatMessage {
                role: ChatRole::User,
                content: "Check Gemini flags".to_owned(),
            }],
            &mut ctx,
        )
        .expect("gemini cli lockdown");
    assert_eq!(resp_g.text, "gemini ok");
    let args_g: Vec<String> = fs::read_to_string(&gemini_args_log)
        .unwrap()
        .lines()
        .map(ToOwned::to_owned)
        .collect();
    let approval_pos = args_g
        .iter()
        .position(|a| a == "<--approval-mode>")
        .expect("GeminiCli must pass --approval-mode");
    assert_eq!(
        args_g.get(approval_pos + 1).map(String::as_str),
        Some("<plan>"),
        "GeminiCli must pass `plan` to --approval-mode: {args_g:?}"
    );

    let _ = fs::remove_dir_all(&dir);
}
