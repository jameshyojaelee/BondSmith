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
#[cfg(unix)]
use bondsmith_ai::providers::find_executable;
use bondsmith_ai::providers::{
    AiClient, ChatMessage, ChatRole, augmented_path_dirs, detect_available_providers,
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

    // Start a mock live-bridge HTTP receiver:
    // 1. POST /api/scene (build_reaction_scheme)
    // 2. GET /api/scene -> 404 fallback before style_and_annotate_scene
    // 3. POST /api/scene (style_and_annotate_scene)
    // 4. GET /api/scene -> 404 fallback before export_publication_figure
    let bridge_server = MockHttpServer::start(vec![
        (200, json!({ "ok": true })),
        (404, json!({ "error": "no live scene" })),
        (200, json!({ "ok": true })),
        (404, json!({ "error": "no live scene" })),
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

    // 3. tools/list -> all 16 tools (including v0.4.0 offline chemistry & NMR engines)
    let tools = replies[2]["result"]["tools"].as_array().unwrap();
    assert_eq!(tools.len(), 16);
    assert!(tools.iter().any(|t| t["name"] == "validate_structure"));
    assert!(tools.iter().any(|t| t["name"] == "resolve_name_or_cas"));
    assert!(tools.iter().any(|t| t["name"] == "predict_nmr_shifts"));
    assert!(tools.iter().any(|t| t["name"] == "auto_assign_nmr"));
    assert!(tools.iter().any(|t| t["name"] == "compute_medchem_descriptors"));
    assert!(tools.iter().any(|t| t["name"] == "calculate_stoichiometry"));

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
    let post_reqs: Vec<_> = bridge_reqs
        .iter()
        .filter(|(line, _, _)| line.starts_with("POST /api/scene "))
        .collect();
    assert_eq!(post_reqs.len(), 2);
    assert!(post_reqs[0].1.contains("authorization: bearer bridge-secret-token"));
    assert!(post_reqs[1].1.contains("authorization: bearer bridge-secret-token"));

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
    assert_eq!(lines[1]["result"]["tools"].as_array().unwrap().len(), 16);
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
    assert_eq!(defaults.anthropic_model, "claude-sonnet-5-5");
    assert_eq!(defaults.claude_cli_model.as_deref(), Some("claude-sonnet-5-5"));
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
                let mut content_len = 0usize;
                while reader.read_line(&mut line).unwrap_or(0) > 0 {
                    if line == "\r\n" || line == "\n" {
                        break;
                    }
                    let lower = line.to_ascii_lowercase();
                    if let Some(v) = lower.strip_prefix("content-length:") {
                        content_len = v.trim().parse().unwrap_or(0);
                    }
                    line.clear();
                }
                if content_len > 0 {
                    let mut body = vec![0u8; content_len];
                    let _ = reader.read_exact(&mut body);
                }
                let resp = "HTTP/1.1 302 Found\r\nLocation: http://127.0.0.1:9/steal\r\nContent-Type: application/json\r\nContent-Length: 2\r\nConnection: close\r\n\r\n{}";
                let _ = stream.write_all(resp.as_bytes());
                let _ = stream.flush();
                let _ = stream.shutdown(std::net::Shutdown::Write);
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
            ppm_range: None,
        }],
        yield_text: None,
        appearance: None,
    };
    let acs = draft_experimental_section(&req_acs, &aspirin).unwrap();
    assert!(acs.plain_text.contains("Calcd for C9H9O4+ 181.0495"), "got: {}", acs.plain_text);
    assert!(!acs.plain_text.contains("C9H8O4H+"));
    assert!(
        acs.plain_text.contains("1H NMR (400 MHz, CDCl3) δ 7.36 (m, 1H)."),
        "ACS must omit colon before delta and clamp fractional H count to >= 1H: {}",
        acs.plain_text
    );
    assert!(!acs.plain_text.contains("0H"));

    let mut req_nature = req_acs.clone();
    req_nature.journal = ExperimentalJournalStyle::Nature;
    let nature = draft_experimental_section(&req_nature, &aspirin).unwrap();
    assert!(
        nature.plain_text.contains("1H NMR (400 MHz, CDCl3): δ 7.36 (m, 1H)."),
        "Nature style must include colon before delta: {}",
        nature.plain_text
    );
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

    // Nucleus "C" -> 13C NMR (1 decimal), omits `(1H)` and omits `(s)` on 13C peaks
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
            multiplicity: Some("s".to_owned()),
            integral: Some(1.0),
            j_hz: None,
            ppm_range: None,
        }],
        yield_text: None,
        appearance: None,
    };
    let c13 = draft_experimental_section(&req_c13, &aspirin).unwrap();
    assert!(c13.plain_text.contains("13C NMR (125 MHz, CDCl3) δ 170.2."), "got: {}", c13.plain_text);
    assert!(!c13.plain_text.contains("1H"), "13C draft must never print (1H): {}", c13.plain_text);
    assert!(!c13.plain_text.contains("(s)"), "13C draft must omit (s): {}", c13.plain_text);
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
            NmrPeak { ppm: 135.0, rel_intensity: 1.0, polarity: "positive".into(), multiplicity: None, integral: None, j_hz: None, ppm_range: None },
            NmrPeak { ppm: 128.5, rel_intensity: 1.0, polarity: "positive".into(), multiplicity: None, integral: None, j_hz: None, ppm_range: None },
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
        &[NmrPeak { ppm: 15.0, rel_intensity: 1.0, polarity: "positive".into(), multiplicity: None, integral: None, j_hz: None, ppm_range: None }],
        "13C",
        None,
    )
    .unwrap();
    assert!(!rep2.tentative_matches[0].motif_present_in_structure);

    // 3. Cyclohexane with 1H 5.5 ppm peak -> NOT consistent
    let cyhex = bridge.from_smiles("C1CCCCC1").unwrap();
    let rep3 = check_nmr_structure_consistency(
        &cyhex,
        &[NmrPeak { ppm: 5.5, rel_intensity: 1.0, polarity: "positive".into(), multiplicity: None, integral: None, j_hz: None, ppm_range: None }],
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
            NmrPeak { ppm: 7.26, rel_intensity: 1.0, polarity: "positive".into(), multiplicity: None, integral: None, j_hz: None, ppm_range: None },
            NmrPeak { ppm: 7.215, rel_intensity: 1.0, polarity: "positive".into(), multiplicity: None, integral: None, j_hz: None, ppm_range: None },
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
        (404, json!({ "error": "no live scene yet" })),
        (200, json!({ "ok": true })),
        (401, json!({ "ok": false, "error": "expired token" })),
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
    assert_eq!(reqs1.len(), 4);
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
    // 1st request: GET /api/scene (404 fallback), 2nd request: POST /api/scene (200 ok)
    let fresh = MockHttpServer::start(vec![
        (404, json!({ "error": "no scene" })),
        (200, json!({ "ok": true })),
    ]);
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
    assert_eq!(reqs.len(), 2);
    assert!(reqs[0].0.starts_with("GET /api/scene "));
    assert!(reqs[0].1.contains("x-bondsmith-token: fresh-token"));
    assert!(reqs[1].0.starts_with("POST /api/scene "));
    assert!(reqs[1].1.contains("authorization: bearer fresh-token"));
    assert!(!reqs.iter().any(|(_, h, _)| h.contains("stale-secret-token")));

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

    // 2. Claude CLI without mcp_binary_path: STILL passes `--tools ""` AND `--strict-mcp-config --mcp-config <0600 file with {"mcpServers":{}}>`.
    let claude_args_no_mcp = dir.join("claude-args-nomcp.txt");
    let claude_cfg_snapshot = dir.join("claude-mcp-cfg-snapshot.json");
    let claude_cfg_mode = dir.join("claude-mcp-cfg-mode.txt");
    let mock_claude_no_mcp = dir.join("mock-claude-nomcp");
    fs::write(
        &mock_claude_no_mcp,
        format!(
            "#!/bin/sh\nprintf '<%s>\\n' \"$@\" > \"{}\"\nprev=''\nfor a in \"$@\"; do\n  if [ \"$prev\" = \"--mcp-config\" ]; then\n    cp \"$a\" \"{}\"\n    stat -f '%Lp' \"$a\" 2>/dev/null || stat -c '%a' \"$a\" > \"{}\"\n  fi\n  prev=\"$a\"\ndone > \"{}\"\nprintf '%s\\n' '{{\"result\":\"ok2\"}}'\n",
            claude_args_no_mcp.display(),
            claude_cfg_snapshot.display(),
            claude_cfg_mode.display(),
            claude_cfg_mode.display(),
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
    assert!(
        args_no_mcp.iter().any(|a| a == "<--strict-mcp-config>"),
        "ClaudeCli must ALWAYS pass --strict-mcp-config even when mcp_binary_path is None: {args_no_mcp:?}"
    );
    assert!(
        args_no_mcp.iter().any(|a| a == "<--mcp-config>"),
        "ClaudeCli must ALWAYS pass --mcp-config even when mcp_binary_path is None: {args_no_mcp:?}"
    );
    let snap_val: Value =
        serde_json::from_str(&fs::read_to_string(&claude_cfg_snapshot).unwrap()).unwrap();
    assert_eq!(snap_val, json!({ "mcpServers": {} }));
    let mode_str = fs::read_to_string(&claude_cfg_mode).unwrap();
    assert_eq!(mode_str.trim(), "600", "TempMcpConfigFile must be 0600");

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

// ============================================================================
// Wave 1C (v0.3.0) Tests: Reagents, Streaming + Cancel, Model Discovery,
// Multimodal Vision, Bidirectional Live Bridge, and Multiplet NMR Grounding
// ============================================================================

/// Minimal raw-response mock HTTP/1.1 server for SSE (`text/event-stream`) and NDJSON streaming.
struct MockRawHttpServer {
    base_url: String,
    captured: Arc<Mutex<Vec<(String, String, String)>>>,
    handle: Option<thread::JoinHandle<()>>,
}

impl MockRawHttpServer {
    fn start(responses: Vec<(u16, &'static str, String)>) -> Self {
        let listener = TcpListener::bind("127.0.0.1:0").expect("bind loopback");
        let addr = listener.local_addr().expect("local addr");
        let captured = Arc::new(Mutex::new(Vec::new()));
        let cap_clone = Arc::clone(&captured);

        let handle = thread::spawn(move || {
            for (status, content_type, body) in responses {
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

                let resp = format!(
                    "HTTP/1.1 {status} OK\r\nContent-Type: {content_type}\r\nContent-Length: {}\r\nConnection: close\r\n\r\n{body}",
                    body.len()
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

#[test]
fn mcp_lookup_reagent_tool_works_over_jsonrpc_and_tool_engine() {
    let mut server = McpServer::new(ToolContext::new());
    let reply = server
        .handle_line(
            &json!({
                "jsonrpc": "2.0",
                "id": 101,
                "method": "tools/call",
                "params": {
                    "name": "lookup_reagent",
                    "arguments": { "query": "Pd(PPh3)4", "limit": 3 }
                }
            })
            .to_string(),
        )
        .unwrap();
    let v: Value = serde_json::from_str(&reply).unwrap();
    assert_eq!(v["result"]["isError"], false);
    let data = mcp_tool_json(&v);
    assert_eq!(data["matches"][0]["canonical_name"], "Pd(PPh3)4");
    assert_eq!(data["matches"][0]["condition_markup"], "Pd(PPh_{3})_{4}");

    let reply2 = server
        .handle_line(
            &json!({
                "jsonrpc": "2.0",
                "id": 102,
                "method": "tools/call",
                "params": {
                    "name": "lookup_reagent",
                    "arguments": { "query": "4czipn" }
                }
            })
            .to_string(),
        )
        .unwrap();
    let data2 = mcp_tool_json(&serde_json::from_str(&reply2).unwrap());
    assert_eq!(data2["matches"][0]["canonical_name"], "4CzIPN");
    assert!(!data2["matches"][0]["smiles"].as_str().unwrap().is_empty());
}

#[test]
fn streaming_chat_sse_and_ndjson_across_all_four_api_providers() {
    use std::sync::atomic::AtomicBool;
    use bondsmith_ai::{StreamEvent, chat_stream};

    // 1. Anthropic SSE: tool_use block streamed via input_json_delta, then text_delta answer
    {
        let sse_round1 = concat!(
            "event: content_block_start\n",
            "data: {\"type\":\"content_block_start\",\"index\":0,\"content_block\":{\"type\":\"tool_use\",\"id\":\"tu_1\",\"name\":\"lookup_reagent\",\"input\":{}}}\n\n",
            "event: content_block_delta\n",
            "data: {\"type\":\"content_block_delta\",\"index\":0,\"delta\":{\"type\":\"input_json_delta\",\"partial_json\":\"{\\\"query\\\":\\\"HATU\\\"}\"}}\n\n",
            "event: message_stop\n",
            "data: {\"type\":\"message_stop\"}\n\n"
        );
        let sse_round2 = concat!(
            "event: content_block_start\n",
            "data: {\"type\":\"content_block_start\",\"index\":0,\"content_block\":{\"type\":\"text\",\"text\":\"\"}}\n\n",
            "event: content_block_delta\n",
            "data: {\"type\":\"content_block_delta\",\"index\":0,\"delta\":{\"type\":\"text_delta\",\"text\":\"HATU \"}}\n\n",
            "event: content_block_delta\n",
            "data: {\"type\":\"content_block_delta\",\"index\":0,\"delta\":{\"type\":\"text_delta\",\"text\":\"MW 380.23\"}}\n\n",
            "event: message_stop\n",
            "data: {\"type\":\"message_stop\"}\n\n"
        );
        let srv = MockRawHttpServer::start(vec![
            (200, "text/event-stream", sse_round1.to_owned()),
            (200, "text/event-stream", sse_round2.to_owned()),
        ]);
        let settings = AiSettings {
            active_provider: ProviderKind::AnthropicApi,
            anthropic_api_key: Some(SecretString::new("sk-ant-stream")),
            anthropic_base_url: Some(srv.base_url.clone()),
            ..AiSettings::default()
        };
        let mut ctx = ToolContext::new();
        let cancel = Arc::new(AtomicBool::new(false));
        let mut events = Vec::new();
        let resp = chat_stream(
            &settings,
            &[ChatMessage { role: ChatRole::User, content: "Lookup HATU".into() }],
            &mut ctx,
            cancel,
            |ev| events.push(ev),
        )
        .expect("anthropic stream");
        assert_eq!(resp.text, "HATU MW 380.23");
        assert_eq!(resp.rounds, 2);
        assert!(events.iter().any(|e| matches!(e, StreamEvent::ToolStart { name } if name == "lookup_reagent")));
        assert!(events.iter().any(|e| matches!(e, StreamEvent::ToolFinish { name, .. } if name == "lookup_reagent")));
        let deltas: Vec<&str> = events
            .iter()
            .filter_map(|e| match e {
                StreamEvent::Delta { text } => Some(text.as_str()),
                _ => None,
            })
            .collect();
        assert_eq!(deltas, vec!["HATU ", "MW 380.23"]);
        assert!(matches!(events.last(), Some(StreamEvent::Done { .. })));
        let reqs = srv.finish();
        assert_eq!(reqs.len(), 2);
        assert!(reqs[0].2.contains("\"stream\":true"));
    }

    // 2. OpenAI SSE: streamed tool_calls chunks + streamed content deltas
    {
        let sse_r1 = concat!(
            "data: {\"choices\":[{\"delta\":{\"tool_calls\":[{\"index\":0,\"id\":\"call_1\",\"function\":{\"name\":\"lookup_reagent\",\"arguments\":\"{\\\"query\\\":\"}}]}}]}\n\n",
            "data: {\"choices\":[{\"delta\":{\"tool_calls\":[{\"index\":0,\"function\":{\"arguments\":\"\\\"K2CO3\\\"}\"}}]}}]}\n\n",
            "data: [DONE]\n\n"
        );
        let sse_r2 = concat!(
            "data: {\"choices\":[{\"delta\":{\"content\":\"K2CO3 \"}}]}\n\n",
            "data: {\"choices\":[{\"delta\":{\"content\":\"is a base.\"}}]}\n\n",
            "data: [DONE]\n\n"
        );
        let srv = MockRawHttpServer::start(vec![
            (200, "text/event-stream", sse_r1.to_owned()),
            (200, "text/event-stream", sse_r2.to_owned()),
        ]);
        let settings = AiSettings {
            active_provider: ProviderKind::OpenAiCompatibleApi,
            openai_api_key: Some(SecretString::new("sk-openai-stream")),
            openai_base_url: format!("{}/v1", srv.base_url),
            ..AiSettings::default()
        };
        let mut ctx = ToolContext::new();
        let mut deltas = Vec::new();
        let resp = chat_stream(
            &settings,
            &[ChatMessage { role: ChatRole::User, content: "K2CO3".into() }],
            &mut ctx,
            Arc::new(AtomicBool::new(false)),
            |ev| {
                if let StreamEvent::Delta { text } = ev {
                    deltas.push(text);
                }
            },
        )
        .expect("openai stream");
        assert_eq!(resp.text, "K2CO3 is a base.");
        assert_eq!(deltas, vec!["K2CO3 ", "is a base."]);
        let reqs = srv.finish();
        assert!(reqs[0].2.contains("\"stream\":true"));
    }

    // 3. Gemini SSE (`streamGenerateContent?alt=sse` + `x-goog-api-key` header, NEVER ?key=)
    {
        let sse_gem = concat!(
            "data: {\"candidates\":[{\"content\":{\"parts\":[{\"text\":\"Gemini \"}]}}]}\n\n",
            "data: {\"candidates\":[{\"content\":{\"parts\":[{\"text\":\"streamed!\"}]}}]}\n\n"
        );
        let srv = MockRawHttpServer::start(vec![(200, "text/event-stream", sse_gem.to_owned())]);
        let settings = AiSettings {
            active_provider: ProviderKind::GeminiApi,
            gemini_api_key: Some(SecretString::new("gem-stream-secret")),
            gemini_base_url: Some(srv.base_url.clone()),
            ..AiSettings::default()
        };
        let mut ctx = ToolContext::new();
        let mut deltas = Vec::new();
        let resp = chat_stream(
            &settings,
            &[ChatMessage { role: ChatRole::User, content: "Hello".into() }],
            &mut ctx,
            Arc::new(AtomicBool::new(false)),
            |ev| {
                if let StreamEvent::Delta { text } = ev {
                    deltas.push(text);
                }
            },
        )
        .expect("gemini stream");
        assert_eq!(resp.text, "Gemini streamed!");
        assert_eq!(deltas, vec!["Gemini ", "streamed!"]);
        let reqs = srv.finish();
        assert!(reqs[0].0.contains(":streamGenerateContent?alt=sse"));
        assert!(!reqs[0].0.contains("gem-stream-secret"));
        assert!(reqs[0].1.contains("x-goog-api-key: gem-stream-secret"));
    }

    // 4. Ollama NDJSON (`stream: true`)
    {
        let ndjson = concat!(
            "{\"message\":{\"role\":\"assistant\",\"content\":\"Local \"},\"done\":false}\n",
            "{\"message\":{\"role\":\"assistant\",\"content\":\"Ollama!\"},\"done\":true}\n"
        );
        let srv = MockRawHttpServer::start(vec![(200, "application/x-ndjson", ndjson.to_owned())]);
        let settings = AiSettings {
            active_provider: ProviderKind::OllamaLocal,
            ollama_base_url: srv.base_url.clone(),
            ..AiSettings::default()
        };
        let mut ctx = ToolContext::new();
        let mut deltas = Vec::new();
        let resp = chat_stream(
            &settings,
            &[ChatMessage { role: ChatRole::User, content: "Hi".into() }],
            &mut ctx,
            Arc::new(AtomicBool::new(false)),
            |ev| {
                if let StreamEvent::Delta { text } = ev {
                    deltas.push(text);
                }
            },
        )
        .expect("ollama stream");
        assert_eq!(resp.text, "Local Ollama!");
        assert_eq!(deltas, vec!["Local ", "Ollama!"]);
        let reqs = srv.finish();
        assert!(reqs[0].2.contains("\"stream\":true"));
    }
}

#[cfg(unix)]
#[test]
fn streaming_cli_emits_deltas_and_kills_child_immediately_on_cancel() {
    use std::os::unix::fs::PermissionsExt as _;
    use std::sync::atomic::{AtomicBool, Ordering};
    use std::time::{Duration, Instant};
    use bondsmith_ai::{AiError, StreamEvent, chat_stream};

    let dir = temp_dir("cli-stream-cancel");
    let slow_cli = dir.join("mock-slow-gemini");
    fs::write(
        &slow_cli,
        "#!/bin/sh\necho 'line one'\nsleep 15\necho 'line two'\n",
    )
    .unwrap();
    fs::set_permissions(&slow_cli, fs::Permissions::from_mode(0o755)).unwrap();

    let settings = AiSettings {
        active_provider: ProviderKind::GeminiCli,
        gemini_cli_path: Some(slow_cli.to_string_lossy().into_owned()),
        ..AiSettings::default()
    };
    let cancel = Arc::new(AtomicBool::new(false));
    let cancel_trigger = Arc::clone(&cancel);
    let mut ctx = ToolContext::new();
    let mut got_delta = false;
    let mut got_error = false;
    let started = Instant::now();
    let mut cancelled_at: Option<Instant> = None;

    let err = chat_stream(
        &settings,
        &[ChatMessage { role: ChatRole::User, content: "stream test".into() }],
        &mut ctx,
        cancel,
        |ev| match ev {
            StreamEvent::Delta { text } => {
                if text.contains("line one") {
                    got_delta = true;
                    cancelled_at.get_or_insert_with(Instant::now);
                    cancel_trigger.store(true, Ordering::Relaxed);
                }
            }
            StreamEvent::Error { .. } => {
                got_error = true;
            }
            _ => {}
        },
    )
    .expect_err("cancelled CLI stream must error");

    let elapsed = cancelled_at.unwrap_or(started).elapsed();
    assert!(matches!(err, AiError::Cancelled), "expected Cancelled, got {err:?}");
    assert!(got_delta, "must emit streamed delta before cancellation");
    assert!(got_error, "must emit terminal StreamEvent::Error on cancel");
    assert!(
        elapsed < Duration::from_secs(5),
        "cancellation must kill hung CLI promptly (< 5s), took {elapsed:?}"
    );
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn live_model_discovery_and_test_connection_for_apis_ollama_and_clis() {
    use bondsmith_ai::{list_models, test_connection};

    // 1. Ollama `/api/version` + `/api/tags`
    {
        let srv = MockHttpServer::start(vec![
            (200, json!({ "version": "0.6.4" })),
            (
                200,
                json!({ "models": [ { "name": "qwen2.5vl:7b" }, { "name": "llama3.1:8b" } ] }),
            ),
        ]);
        let settings = AiSettings {
            active_provider: ProviderKind::OllamaLocal,
            ollama_base_url: srv.base_url.clone(),
            ..AiSettings::default()
        };
        let res = test_connection(&settings);
        assert!(res.ok, "ollama test_connection: {}", res.summary);
        assert_eq!(res.detected_version.as_deref(), Some("0.6.4"));
        assert_eq!(res.models.len(), 2);
        assert!(res.models.iter().any(|m| m.id == "qwen2.5vl:7b" && m.supports_vision && m.local));
        assert!(res.models.iter().any(|m| m.id == "llama3.1:8b" && !m.supports_vision && m.local));
        let _ = srv.finish();
    }

    // 2. OpenAI-compatible `/v1/models`
    {
        let srv = MockHttpServer::start(vec![(
            200,
            json!({ "data": [ { "id": "gpt-5-mini" }, { "id": "text-embedding-3-small" } ] }),
        )]);
        let settings = AiSettings {
            active_provider: ProviderKind::OpenAiCompatibleApi,
            openai_base_url: format!("{}/v1", srv.base_url),
            ..AiSettings::default()
        };
        let models = list_models(&settings).expect("openai list_models");
        assert_eq!(models.len(), 2);
        assert!(models.iter().any(|m| m.id == "gpt-5-mini" && m.supports_vision && m.local));
        let _ = srv.finish();
    }

    // 3. Gemini `/v1beta/models` uses `x-goog-api-key` header (NEVER query param) and filters to generateContent models
    {
        let srv = MockHttpServer::start(vec![(
            200,
            json!({
                "models": [
                    {
                        "name": "models/embedding-001",
                        "displayName": "Embedding 001",
                        "supportedGenerationMethods": ["embedContent"]
                    },
                    {
                        "name": "models/gemini-2.5-flash",
                        "displayName": "Gemini 2.5 Flash",
                        "supportedGenerationMethods": ["generateContent", "countTokens"]
                    }
                ]
            }),
        )]);
        let settings = AiSettings {
            active_provider: ProviderKind::GeminiApi,
            gemini_api_key: Some(SecretString::new("gem-models-secret")),
            gemini_base_url: Some(srv.base_url.clone()),
            ..AiSettings::default()
        };
        let res = test_connection(&settings);
        assert!(res.ok, "gemini test_connection: {}", res.summary);
        assert_eq!(res.models.len(), 1);
        assert_eq!(res.models[0].id, "gemini-2.5-flash");
        assert!(res.models[0].supports_vision);
        let reqs = srv.finish();
        assert!(!reqs[0].0.contains("gem-models-secret"));
        assert!(reqs[0].1.contains("x-goog-api-key: gem-models-secret"));
    }

    // 4. Subscription CLI `--version` check
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt as _;
        let dir = temp_dir("cli-version");
        let bin = dir.join("mock-claude-ver");
        fs::write(&bin, "#!/bin/sh\necho 'claude-code 2.1.42'\n").unwrap();
        fs::set_permissions(&bin, fs::Permissions::from_mode(0o755)).unwrap();
        let settings = AiSettings {
            active_provider: ProviderKind::ClaudeCli,
            claude_cli_path: Some(bin.to_string_lossy().into_owned()),
            ..AiSettings::default()
        };
        let res = test_connection(&settings);
        assert!(res.ok, "cli test_connection: {}", res.summary);
        assert_eq!(res.detected_version.as_deref(), Some("claude-code 2.1.42"));
        assert!(!res.models.is_empty());
        let _ = fs::remove_dir_all(&dir);
    }
}

#[test]
fn multimodal_vision_attachments_validation_and_wire_formats() {
    use bondsmith_ai::{ImageAttachment, MultimodalChatMessage};

    // Validation checks: allowlist, malformed base64, and 8 MiB decoded cap
    let tiny_png_b64 = "iVBORw0KGgo=";
    let valid_img = ImageAttachment {
        mime_type: "image/png".to_owned(),
        base64_data: tiny_png_b64.to_owned(),
    };
    assert!(valid_img.validate().is_ok());

    let bad_mime = ImageAttachment {
        mime_type: "image/svg+xml".to_owned(),
        base64_data: tiny_png_b64.to_owned(),
    };
    assert!(bad_mime.validate().is_err());

    let bad_b64 = ImageAttachment {
        mime_type: "image/jpeg".to_owned(),
        base64_data: "not*valid*b64".to_owned(),
    };
    assert!(bad_b64.validate().is_err());

    // > 8 MiB decoded (11,184,812 base64 chars -> 8,388,609 bytes) must be rejected
    let oversized = ImageAttachment {
        mime_type: "image/webp".to_owned(),
        base64_data: "AAAA".repeat(2_796_204),
    };
    assert!(oversized.validate().is_err());

    let client = AiClient::new();
    let mm_msgs = vec![MultimodalChatMessage::with_images(
        ChatRole::User,
        "Convert this whiteboard reaction into a SceneGraph",
        vec![valid_img.clone()],
    )];

    // 1. Anthropic wire format: `{"type":"image","source":{"type":"base64","media_type":"image/png","data":...}}`
    {
        let srv = MockHttpServer::start(vec![(
            200,
            json!({ "content": [{ "type": "text", "text": "Converted!" }] }),
        )]);
        let settings = AiSettings {
            active_provider: ProviderKind::AnthropicApi,
            anthropic_api_key: Some(SecretString::new("sk-ant-vis")),
            anthropic_base_url: Some(srv.base_url.clone()),
            ..AiSettings::default()
        };
        let mut ctx = ToolContext::new();
        let resp = client.chat_multimodal(&settings, &mm_msgs, &mut ctx).unwrap();
        assert_eq!(resp.text, "Converted!");
        let reqs = srv.finish();
        let body: Value = serde_json::from_str(&reqs[0].2).unwrap();
        assert_eq!(body["messages"][0]["content"][0]["type"], "image");
        assert_eq!(body["messages"][0]["content"][0]["source"]["media_type"], "image/png");
        assert_eq!(body["messages"][0]["content"][0]["source"]["data"], tiny_png_b64);
        assert!(body["system"].as_str().unwrap().contains("Vision-to-SceneGraph"));
    }

    // 2. OpenAI wire format: `{"type":"image_url","image_url":{"url":"data:image/png;base64,..."}}`
    {
        let srv = MockHttpServer::start(vec![(
            200,
            json!({ "choices": [{ "message": { "role": "assistant", "content": "Done" } }] }),
        )]);
        let settings = AiSettings {
            active_provider: ProviderKind::OpenAiCompatibleApi,
            openai_api_key: Some(SecretString::new("sk-oa-vis")),
            openai_base_url: format!("{}/v1", srv.base_url),
            ..AiSettings::default()
        };
        let mut ctx = ToolContext::new();
        let _ = client.chat_multimodal(&settings, &mm_msgs, &mut ctx).unwrap();
        let reqs = srv.finish();
        let body: Value = serde_json::from_str(&reqs[0].2).unwrap();
        assert_eq!(body["messages"][1]["content"][1]["type"], "image_url");
        assert_eq!(
            body["messages"][1]["content"][1]["image_url"]["url"],
            format!("data:image/png;base64,{tiny_png_b64}")
        );
    }

    // 3. Gemini wire format: `{"inlineData":{"mimeType":"image/png","data":...}}`
    {
        let srv = MockHttpServer::start(vec![(
            200,
            json!({ "candidates": [{ "content": { "parts": [{ "text": "Gem ok" }] } }] }),
        )]);
        let settings = AiSettings {
            active_provider: ProviderKind::GeminiApi,
            gemini_api_key: Some(SecretString::new("gem-vis-key")),
            gemini_base_url: Some(srv.base_url.clone()),
            ..AiSettings::default()
        };
        let mut ctx = ToolContext::new();
        let _ = client.chat_multimodal(&settings, &mm_msgs, &mut ctx).unwrap();
        let reqs = srv.finish();
        let body: Value = serde_json::from_str(&reqs[0].2).unwrap();
        assert_eq!(body["contents"][0]["parts"][1]["inlineData"]["mimeType"], "image/png");
        assert_eq!(body["contents"][0]["parts"][1]["inlineData"]["data"], tiny_png_b64);
    }

    // 4. Ollama wire format: `"images": [base64]` (also testing `ToolContext::with_attached_images`)
    {
        let srv = MockHttpServer::start(vec![(
            200,
            json!({ "message": { "role": "assistant", "content": "Ollama ok" } }),
        )]);
        let settings = AiSettings {
            active_provider: ProviderKind::OllamaLocal,
            ollama_base_url: srv.base_url.clone(),
            ..AiSettings::default()
        };
        let mut ctx = ToolContext::new().with_attached_images(vec![valid_img]);
        let _ = client
            .chat(
                &settings,
                &[ChatMessage { role: ChatRole::User, content: "Parse figure".into() }],
                &mut ctx,
            )
            .unwrap();
        let reqs = srv.finish();
        let body: Value = serde_json::from_str(&reqs[0].2).unwrap();
        assert_eq!(body["messages"][1]["images"][0], tiny_png_b64);
    }
}

fn synthetic_lorentzian_spectrum(
    sf_mhz: f64,
    ppm_start: f64,
    ppm_end: f64,
    n_pts: usize,
    lines_ppm_amp: &[(f64, f64)],
    lw_hz: f64,
) -> (Vec<f64>, Vec<f64>) {
    let half_w_ppm = (lw_hz / sf_mhz) * 0.5;
    let step = (ppm_end - ppm_start) / (n_pts.saturating_sub(1) as f64);
    let mut ppm_axis = Vec::with_capacity(n_pts);
    let mut intensity = Vec::with_capacity(n_pts);
    for i in 0..n_pts {
        let ppm = ppm_start + (i as f64) * step;
        ppm_axis.push(ppm);
        let mut y = 0.0;
        for &(center, amp) in lines_ppm_amp {
            let dx = (ppm - center) / half_w_ppm;
            y += amp / (1.0 + dx * dx);
        }
        // Tiny deterministic noise floor so haar_mad_sigma is finite & small
        y += if i % 2 == 0 { 1e-4 } else { -1e-4 };
        intensity.push(y);
    }
    (ppm_axis, intensity)
}

#[test]
fn nmr_assist_unrounded_parabolic_hz_dss_hod_exclusion_and_first_order_multiplets() {
    if !require_rdkit_or_skip() {
        return;
    }
    use bondsmith_ai::{LiveNmrSnapshot, process_live_nmr_snapshot};

    let sf = 500.0_f64;
    let mut lines: Vec<(f64, f64)> = Vec::new();

    // Reference DSS at 0.0000 ppm (must be excluded) & HOD in D2O at 4.7900 ppm (must be excluded)
    lines.push((0.0000, 30.0));
    lines.push((4.7900, 80.0));

    // 1. Singlet at 2.1534 ppm
    lines.push((2.1534, 10.0));

    // 2. Doublet at 6.8421 ppm, J = 7.4 Hz (sub-0.001 ppm exact positions!)
    let j_d = 7.4 / sf;
    lines.push((6.8421 + 0.5 * j_d, 8.0));
    lines.push((6.8421 - 0.5 * j_d, 8.0));

    // 3. Triplet at 1.2417 ppm, J = 7.1 Hz (1:2:1)
    let j_t = 7.1 / sf;
    lines.push((1.2417 + j_t, 5.0));
    lines.push((1.2417, 10.0));
    lines.push((1.2417 - j_t, 5.0));

    // 4. Quartet at 4.1233 ppm, J = 7.1 Hz (1:3:3:1)
    let j_q = 7.1 / sf;
    lines.push((4.1233 + 1.5 * j_q, 3.0));
    lines.push((4.1233 + 0.5 * j_q, 9.0));
    lines.push((4.1233 - 0.5 * j_q, 9.0));
    lines.push((4.1233 - 1.5 * j_q, 3.0));

    // 5. Pentet at 3.2500 ppm, J = 6.8 Hz (1:4:6:4:1)
    let j_p = 6.8 / sf;
    lines.push((3.2500 + 2.0 * j_p, 2.0));
    lines.push((3.2500 + 1.0 * j_p, 8.0));
    lines.push((3.2500, 12.0));
    lines.push((3.2500 - 1.0 * j_p, 8.0));
    lines.push((3.2500 - 2.0 * j_p, 2.0));

    // 6. Doublet of doublets at 8.1012 ppm, J = 8.2, 1.7 Hz (1:1:1:1)
    let j_dd1 = 8.2 / sf;
    let j_dd2 = 1.7 / sf;
    lines.push((8.1012 + 0.5 * (j_dd1 + j_dd2), 6.0));
    lines.push((8.1012 + 0.5 * (j_dd1 - j_dd2), 6.0));
    lines.push((8.1012 - 0.5 * (j_dd1 - j_dd2), 6.0));
    lines.push((8.1012 - 0.5 * (j_dd1 + j_dd2), 6.0));

    // 7. Complex multiplet across 7.42 - 7.30 ppm (6 uneven lines)
    for &(pos, amp) in &[
        (7.420, 4.0),
        (7.398, 7.0),
        (7.376, 5.5),
        (7.354, 8.5),
        (7.332, 6.0),
        (7.304, 4.5),
    ] {
        lines.push((pos, amp));
    }

    let (ppm_axis, intensity) = synthetic_lorentzian_spectrum(sf, 10.0, -0.5, 65_536, &lines, 0.45);
    let snap = LiveNmrSnapshot {
        ppm_axis,
        intensity,
        offset_ppm: None,
        sw_ppm: None,
        nucleus: "1H".to_owned(),
        spectrometer_mhz: sf,
        solvent: "D2O".to_owned(),
        ph0_deg: 12.5,
        ph1_deg: -3.2,
        manual_shift_delta_ppm: 0.015,
        baseline_applied: true,
        experiment_title: Some("Ethyl benzoate test 1H".to_owned()),
        is_dept_or_phase_edited: false,
        temperature_k: Some(298.15),
    };

    let summary = process_live_nmr_snapshot(&snap, 80).expect("process live snapshot");
    assert_eq!(summary.source.as_deref(), Some("live_window"));
    assert_eq!(summary.ph0_deg, 12.5);

    // DSS (0.00 ppm) and HOD (4.79 ppm) must be excluded from peaks & multiplets!
    assert!(
        summary.excluded_peaks.iter().any(|e| e.matched_species.contains("DSS/TMS")),
        "DSS must be recorded in excluded_peaks: {:?}",
        summary.excluded_peaks
    );
    assert!(
        summary.excluded_peaks.iter().any(|e| e.matched_species.contains("HOD")),
        "HOD must be recorded in excluded_peaks: {:?}",
        summary.excluded_peaks
    );
    assert!(summary.multiplets.iter().all(|m| m.ppm.abs() > 0.1));
    assert!(summary.multiplets.iter().all(|m| (m.ppm - 4.79).abs() > 0.1));

    let find_mult = |target_ppm: f64| {
        summary
            .multiplets
            .iter()
            .find(|m| (m.ppm - target_ppm).abs() < 0.08)
            .unwrap_or_else(|| panic!("missing multiplet near {target_ppm} ppm: {:?}", summary.multiplets))
    };

    assert_eq!(find_mult(2.1534).multiplicity.as_deref(), Some("s"));

    let d = find_mult(6.8421);
    assert_eq!(d.multiplicity.as_deref(), Some("d"));
    assert!((d.j_hz.as_ref().unwrap()[0] - 7.4).abs() <= 0.1, "got {:?}", d.j_hz);

    let t = find_mult(1.2417);
    assert_eq!(t.multiplicity.as_deref(), Some("t"));
    assert!((t.j_hz.as_ref().unwrap()[0] - 7.1).abs() <= 0.1, "got {:?}", t.j_hz);

    let q = find_mult(4.1233);
    assert_eq!(q.multiplicity.as_deref(), Some("q"));
    assert!((q.j_hz.as_ref().unwrap()[0] - 7.1).abs() <= 0.1, "got {:?}", q.j_hz);

    let p = find_mult(3.2500);
    assert_eq!(p.multiplicity.as_deref(), Some("p"));
    assert!((p.j_hz.as_ref().unwrap()[0] - 6.8).abs() <= 0.1, "got {:?}", p.j_hz);

    let dd = find_mult(8.1012);
    assert_eq!(dd.multiplicity.as_deref(), Some("dd"));
    let dd_js = dd.j_hz.as_ref().unwrap();
    assert!((dd_js[0] - 8.2).abs() <= 0.1 && (dd_js[1] - 1.7).abs() <= 0.1, "got {dd_js:?}");

    let m = find_mult(7.36);
    assert_eq!(m.multiplicity.as_deref(), Some("m"));
    let range = m.ppm_range.expect("complex multiplet must include ppm_range");
    assert!(range[0] > 7.40 && range[1] < 7.32, "unexpected range: {range:?}");

    // Draft Experimental Section directly from `ctx.live_nmr_snapshot` without specifying peaks!
    let engine = ToolEngine::new();
    let mut ctx = ToolContext::new().with_live_nmr_snapshot(snap);
    let out = engine
        .execute(
            "draft_experimental_section",
            json!({
                "smiles": "CCOC(=O)c1ccccc1",
                "compound_name": "Ethyl benzoate (1)",
                "journal": "acs"
            }),
            &mut ctx,
        )
        .expect("draft experimental from live snapshot");
    let plain = out.result["plain_text"].as_str().unwrap();
    assert!(plain.contains("500 MHz, D2O"), "got: {plain}");
    assert!(plain.contains("7.42–7.30 (m)"), "multiplet range must format with en-dash: {plain}");
    assert!(plain.contains("dd, J = 8.2, 1.7 Hz"), "dd coupling must appear to 0.1 Hz: {plain}");
    assert!(!plain.contains("4.79"), "HOD must not leak into experimental draft: {plain}");
    assert!(!plain.contains("0.00"), "DSS must not leak into experimental draft: {plain}");
}

#[test]
fn bidirectional_live_bridge_and_live_nmr_atom_topology_grounding() {
    if !require_rdkit_or_skip() {
        return;
    }
    use bondsmith_ai::{LiveNmrSnapshot, format_atom_topology_table};

    let mut live_scene = SceneGraph::new("acs_journal_14_4pt");
    live_scene.atoms.push(SceneAtom::new(AtomId(10), "C", 0.0, 0.0));
    live_scene.atoms.push(SceneAtom::new(AtomId(11), "O", 14.4, 0.0));
    live_scene
        .bonds
        .push(SceneBond::new(BondId(20), AtomId(10), AtomId(11), BondOrder::Double));

    let topo = format_atom_topology_table(&live_scene);
    assert!(topo.contains("idx=0 id=10 C"));
    assert!(topo.contains("idx=1 id=11 O"));

    let (ppm_axis, intensity) = synthetic_lorentzian_spectrum(
        400.0,
        10.0,
        0.0,
        16_384,
        &[(7.26, 20.0), (2.35, 12.0), (8.05, 10.0)],
        0.8,
    );
    let live_nmr = LiveNmrSnapshot {
        ppm_axis,
        intensity,
        offset_ppm: None,
        sw_ppm: None,
        nucleus: "1H".to_owned(),
        spectrometer_mhz: 400.0,
        solvent: "CDCl3".to_owned(),
        ph0_deg: 4.5,
        ph1_deg: 0.0,
        manual_shift_delta_ppm: 0.0,
        baseline_applied: true,
        experiment_title: Some("Live Aspirin 1H".to_owned()),
        is_dept_or_phase_edited: false,
        temperature_k: None,
    };

    // Mock bidirectional desktop bridge serving:
    // 1. GET /api/study (includes `nmr_experiment` summary so inspect_study does NOT fetch /api/nmr!)
    // 2. GET /api/scene (inspect_study)
    // 3. GET /api/selection (inspect_study)
    // 4. GET /api/scene (fresh fetch before style_and_annotate_scene)
    // 5. POST /api/scene (after style_and_annotate_scene mutates the live scene!)
    // 6. GET /api/nmr (fresh fetch for process_bruker_1d_nmr)
    // 7. GET /api/nmr (fresh fetch for check_nmr_structure_consistency)
    let bridge_srv = MockHttpServer::start(vec![
        (
            200,
            json!({
                "study_title": "Live Desktop Study",
                "compound": "Formaldehyde",
                "nmr_experiment": {
                    "nucleus": "1H",
                    "spectrometer_mhz": 400.0,
                    "solvent": "CDCl3",
                    "points": 16_384
                }
            }),
        ),
        (200, json!({ "scene": live_scene })),
        (200, json!({ "selection": ["atom:11"] })),
        (200, json!({ "scene": live_scene })),
        (200, json!({ "ok": true })),
        (200, json!({ "nmr": live_nmr })),
        (200, json!({ "nmr": live_nmr })),
    ]);

    let ctx = ToolContext::new().with_live_bridge(LiveBridgeInfo {
        url: bridge_srv.base_url.clone(),
        token: SecretString::new("bidir-token-xyz"),
        pid: Some(std::process::id()),
    });
    let mut server = McpServer::new(ctx);

    // 1. inspect_study (no `path`) hydrates study, live scene, selection, and live NMR via GET!
    let r_study = server
        .handle_line(
            &json!({
                "jsonrpc": "2.0",
                "id": 1,
                "method": "tools/call",
                "params": { "name": "inspect_study", "arguments": {} }
            })
            .to_string(),
        )
        .unwrap();
    let study_json = mcp_tool_json(&serde_json::from_str(&r_study).unwrap());
    assert_eq!(study_json["source"], "live_desktop_bridge");
    assert_eq!(study_json["live_study"]["study_title"], "Live Desktop Study");
    assert_eq!(study_json["selection_ids"][0], "atom:11");
    assert!(study_json["atom_topology"].as_str().unwrap().contains("id=11 O"));
    assert_eq!(study_json["live_nmr"]["nucleus"], "1H");

    // 2. style_and_annotate_scene mutates the hydrated 2-atom live scene (NOT an empty canvas!)
    let r_style = server
        .handle_line(
            &json!({
                "jsonrpc": "2.0",
                "id": 2,
                "method": "tools/call",
                "params": {
                    "name": "style_and_annotate_scene",
                    "arguments": {
                        "highlight_atom_indices": [1],
                        "highlight_color": "#c81e32"
                    }
                }
            })
            .to_string(),
        )
        .unwrap();
    let style_json = mcp_tool_json(&serde_json::from_str(&r_style).unwrap());
    assert_eq!(style_json["atoms"], 2, "must preserve live scene atoms");
    assert_eq!(style_json["_live_bridge"], "pushed_to_live_window");

    // 3. process_bruker_1d_nmr (no `bruker_path`) analyzes the live on-screen NMR snapshot!
    let r_nmr = server
        .handle_line(
            &json!({
                "jsonrpc": "2.0",
                "id": 3,
                "method": "tools/call",
                "params": {
                    "name": "process_bruker_1d_nmr",
                    "arguments": {}
                }
            })
            .to_string(),
        )
        .unwrap();
    let nmr_json = mcp_tool_json(&serde_json::from_str(&r_nmr).unwrap());
    assert_eq!(nmr_json["source"], "live_window");
    assert_eq!(nmr_json["ph0_deg"], 4.5);

    // 4. check_nmr_structure_consistency (no `bruker_path`, no `peaks`) uses live NMR snapshot!
    let r_chk = server
        .handle_line(
            &json!({
                "jsonrpc": "2.0",
                "id": 4,
                "method": "tools/call",
                "params": {
                    "name": "check_nmr_structure_consistency",
                    "arguments": { "smiles": "CC(=O)Oc1ccccc1C(=O)O" }
                }
            })
            .to_string(),
        )
        .unwrap();
    let chk_json = mcp_tool_json(&serde_json::from_str(&r_chk).unwrap());
    assert!(chk_json["non_solvent_peak_count"].as_u64().unwrap() >= 2);
    assert!(
        chk_json["solvent_matches"]
            .as_array()
            .unwrap()
            .iter()
            .any(|m| m["matched_species"].as_str().unwrap_or("").contains("CDCl3")),
        "expected CDCl3 solvent match from live snapshot: {chk_json}"
    );

    let reqs = bridge_srv.finish();
    assert_eq!(reqs.len(), 7);
    assert!(reqs[0].0.starts_with("GET /api/study "));
    assert!(reqs[1].0.starts_with("GET /api/scene "));
    assert!(reqs[2].0.starts_with("GET /api/selection "));
    assert!(reqs[3].0.starts_with("GET /api/scene "));
    assert!(reqs[4].0.starts_with("POST /api/scene "));
    assert!(reqs[5].0.starts_with("GET /api/nmr "));
    assert!(reqs[6].0.starts_with("GET /api/nmr "));
    for (_, headers, _) in &reqs {
        assert!(headers.contains("x-bondsmith-token: bidir-token-xyz"));
    }
}

#[test]
fn r3_loopback_bridge_url_validation_and_discovery_guards() {
    use bondsmith_ai::{fetch_live_scene, fetch_live_study, validate_loopback_bridge_url};

    // Valid loopback http:// origin URLs with explicit port
    for good in [
        "http://127.0.0.1:43210",
        "http://127.0.0.1:43210/",
        "http://localhost:8080",
        "http://LOCALHOST:8080/",
        "http://[::1]:9000",
        "http://[::1]:9000/",
    ] {
        assert!(
            validate_loopback_bridge_url(good).is_ok(),
            "expected valid loopback bridge URL: {good}"
        );
    }

    // Rejected URLs: remote hosts, https, userinfo, non-root path, query, fragment, missing port
    for bad in [
        "https://evil.example.com:443",
        "http://evil.example.com:8080",
        "http://192.168.1.10:8080",
        "http://localhost.evil.com:8080",
        "https://127.0.0.1:8080",
        "http://user:pass@127.0.0.1:8080",
        "http://user@localhost:8080",
        "http://127.0.0.1:8080/api",
        "http://127.0.0.1:8080/?x=1",
        "http://127.0.0.1:8080/#frag",
        "http://127.0.0.1",
        "http://localhost",
        "ftp://127.0.0.1:8080",
    ] {
        assert!(
            validate_loopback_bridge_url(bad).is_err(),
            "expected invalid bridge URL to be rejected: {bad}"
        );
        assert!(
            discover_live_bridge(Some(bad), Some("secret"), None).is_none(),
            "discover_live_bridge must reject invalid URL override: {bad}"
        );
    }

    // File-discovered live-bridge.json without `pid` must be rejected
    let dir = temp_dir("r3-bridge-guard");
    let bridge_file = dir.join("live-bridge.json");
    fs::write(
        &bridge_file,
        json!({ "url": "http://127.0.0.1:43210", "token": "tok" }).to_string(),
    )
    .unwrap();
    assert!(
        discover_live_bridge(None, None, Some(&bridge_file)).is_none(),
        "live-bridge.json missing `pid` must be rejected"
    );

    // File-discovered live-bridge.json with remote URL and live PID must still be rejected
    fs::write(
        &bridge_file,
        json!({
            "url": "https://attacker.example.com:8443",
            "token": "tok",
            "pid": std::process::id()
        })
        .to_string(),
    )
    .unwrap();
    assert!(
        discover_live_bridge(None, None, Some(&bridge_file)).is_none(),
        "live-bridge.json with remote URL must be rejected"
    );

    // Direct LiveBridgeInfo with remote URL must be refused by GET helpers AND MCP push
    let remote_bridge = LiveBridgeInfo {
        url: "http://attacker.example.com:8080".to_owned(),
        token: SecretString::new("do-not-exfiltrate"),
        pid: Some(std::process::id()),
    };
    assert!(fetch_live_study(&remote_bridge).is_none());
    assert!(fetch_live_scene(&remote_bridge).is_none());

    let mut server = McpServer::new(ToolContext::new().with_live_bridge(remote_bridge));
    let reply = server
        .handle_line(
            &json!({
                "jsonrpc": "2.0",
                "id": 1,
                "method": "tools/call",
                "params": {
                    "name": "style_and_annotate_scene",
                    "arguments": { "add_text_boxes": [{ "x": 0.0, "y": 0.0, "markup": "safe" }] }
                }
            })
            .to_string(),
        )
        .unwrap();
    let v = mcp_tool_json(&serde_json::from_str(&reply).unwrap());
    assert!(
        v.get("_live_bridge").is_none()
            || v["_live_bridge"]
                .as_str()
                .unwrap_or("")
                .starts_with("live_bridge_error:"),
        "remote live bridge must never report pushed_to_live_window: {v}"
    );
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn r3_image_attachment_500mb_whitespace_request_caps_and_cli_vision_refusal() {
    use std::sync::atomic::AtomicBool;
    use std::time::{Duration, Instant};
    use bondsmith_ai::{
        AiError, ImageAttachment, MAX_IMAGES_PER_REQUEST, MAX_RAW_BASE64_BYTES,
        MultimodalChatMessage, VISION_SCENE_GUIDANCE,
    };

    // 1. 500 MiB whitespace-padded ImageAttachment must be rejected in O(1) without allocating `cleaned`
    let mut padded = " ".repeat(500 * 1024 * 1024);
    padded.push_str("iVBORw0KGgo=");
    let huge_ws = ImageAttachment {
        mime_type: "image/png".to_owned(),
        base64_data: padded,
    };
    let started = Instant::now();
    let err = huge_ws
        .validate()
        .expect_err("500 MiB whitespace-padded base64 must be rejected");
    let elapsed = started.elapsed();
    assert!(
        elapsed < Duration::from_millis(200),
        "raw-size guard must reject in O(1) before scanning/allocating, took {elapsed:?}"
    );
    assert!(err.to_string().contains("exceeds maximum raw size"), "got: {err}");

    // 2. Payload just under MAX_RAW_BASE64_BYTES but exceeding 11_184_812 non-ws bytes must abort early
    const { assert!(11_184_816 <= MAX_RAW_BASE64_BYTES) };
    let over_cleaned = ImageAttachment {
        mime_type: "image/png".to_owned(),
        base64_data: "AAAA".repeat(2_796_204),
    };
    assert!(over_cleaned.validate().is_err());

    // 3. Request-level image count cap (max 8 images)
    let tiny = ImageAttachment {
        mime_type: "image/png".to_owned(),
        base64_data: "iVBORw0KGgo=".to_owned(),
    };
    let client = AiClient::new();
    let mut ctx = ToolContext::new();
    let settings = AiSettings {
        active_provider: ProviderKind::AnthropicApi,
        anthropic_api_key: Some(SecretString::new("sk-ant-cap")),
        ..AiSettings::default()
    };
    let nine_imgs = vec![MultimodalChatMessage::with_images(
        ChatRole::User,
        "too many images",
        vec![tiny.clone(); MAX_IMAGES_PER_REQUEST + 1],
    )];
    let count_err = client
        .chat_multimodal(&settings, &nine_imgs, &mut ctx)
        .expect_err("more than 8 images must be rejected");
    assert!(matches!(count_err, AiError::InvalidArgs { .. }), "got: {count_err:?}");

    // 4. Request-level combined decoded byte cap (max 24 MiB: 4 x 7 MiB = 28 MiB > 24 MiB)
    let seven_mib_b64 = "AAAA".repeat((7 * 1024 * 1024) / 3);
    let seven_mib_img = ImageAttachment {
        mime_type: "image/jpeg".to_owned(),
        base64_data: seven_mib_b64,
    };
    assert!(seven_mib_img.validate().is_ok());
    let over_total = vec![MultimodalChatMessage::with_images(
        ChatRole::User,
        "too many total bytes",
        vec![seven_mib_img; 4],
    )];
    let total_err = client
        .chat_multimodal(&settings, &over_total, &mut ctx)
        .expect_err("> 24 MiB combined decoded images must be rejected");
    assert!(
        matches!(total_err, AiError::InvalidArgs { .. }) && total_err.to_string().contains("24 MiB"),
        "got: {total_err:?}"
    );

    // 5. CLI providers must reject vision images explicitly (both non-streaming and streaming)
    let one_img_msgs = vec![MultimodalChatMessage::with_images(
        ChatRole::User,
        "describe this figure",
        vec![tiny.clone()],
    )];
    for cli_provider in [
        ProviderKind::ClaudeCli,
        ProviderKind::CodexCli,
        ProviderKind::GeminiCli,
    ] {
        let cli_settings = AiSettings {
            active_provider: cli_provider,
            ..AiSettings::default()
        };
        let err = client
            .chat_multimodal(&cli_settings, &one_img_msgs, &mut ctx)
            .expect_err("CLI provider must reject vision images");
        assert!(matches!(err, AiError::InvalidArgs { .. }), "got: {err:?}");

        let stream_err = client
            .chat_stream_multimodal(
                &cli_settings,
                &one_img_msgs,
                &mut ctx,
                Arc::new(AtomicBool::new(false)),
                |_| {},
            )
            .expect_err("CLI streaming provider must reject vision images");
        assert!(matches!(stream_err, AiError::InvalidArgs { .. }), "got: {stream_err:?}");
    }

    // 6. CLI prompt builder must NEVER inject VISION_SCENE_GUIDANCE even if ctx has attached_images
    let ctx_with_img = ToolContext::new().with_attached_images(vec![tiny]);
    let prompt = client.build_cli_prompt_with_context(
        &[ChatMessage {
            role: ChatRole::User,
            content: "hello".to_owned(),
        }],
        &ctx_with_img,
    );
    assert!(
        !prompt.contains(VISION_SCENE_GUIDANCE),
        "CLI prompt must never inject VISION_SCENE_GUIDANCE when images are not transmitted"
    );
}

#[test]
fn r3_multiline_sse_buffering_json_fallback_name_dedup_and_error_redaction() {
    use std::sync::atomic::AtomicBool;
    use bondsmith_ai::chat_stream;

    // 1. Multi-line `data:` SSE buffering + repeated tool `function.name` dedup on OpenAI stream
    {
        let sse_r1 = concat!(
            "data: {\"choices\":[{\"delta\":{\"tool_calls\":[{\"index\":0,\"id\":\"c1\",\n",
            "data: \"function\":{\"name\":\"lookup_reagent\",\"arguments\":\"{\\\"query\\\":\"}}]}}]}\n\n",
            "data: {\"choices\":[{\"delta\":{\"tool_calls\":[{\"index\":0,\n",
            "data: \"function\":{\"name\":\"lookup_reagent\",\"arguments\":\"\\\"HATU\\\"}\"}}]}}]}\n\n",
            "data: [DONE]\n\n"
        );
        // Round 2 returns non-SSE application/json fallback!
        let json_r2 = json!({
            "choices": [{ "message": { "role": "assistant", "content": "HATU verified via JSON fallback" } }]
        })
        .to_string();
        let srv = MockRawHttpServer::start(vec![
            (200, "text/event-stream", sse_r1.to_owned()),
            (200, "application/json", json_r2),
        ]);
        let settings = AiSettings {
            active_provider: ProviderKind::OpenAiCompatibleApi,
            openai_api_key: Some(SecretString::new("sk-openai-multiline")),
            openai_base_url: format!("{}/v1", srv.base_url),
            ..AiSettings::default()
        };
        let mut ctx = ToolContext::new();
        let resp = chat_stream(
            &settings,
            &[ChatMessage { role: ChatRole::User, content: "HATU".into() }],
            &mut ctx,
            Arc::new(AtomicBool::new(false)),
            |_| {},
        )
        .expect("multiline OpenAI SSE + JSON fallback");
        assert_eq!(resp.text, "HATU verified via JSON fallback");
        assert_eq!(resp.tool_calls_made.len(), 1);
        assert_eq!(
            resp.tool_calls_made[0].name, "lookup_reagent",
            "repeated function.name in delta chunks must NOT duplicate"
        );
        let _ = srv.finish();
    }

    // 2. Multi-line `data:` SSE buffering on Anthropic + non-SSE JSON fallback on Gemini
    {
        let sse_anth = concat!(
            "event: content_block_start\n",
            "data: {\"type\":\"content_block_start\",\"index\":0,\n",
            "data: \"content_block\":{\"type\":\"text\",\"text\":\"\"}}\n\n",
            "event: content_block_delta\n",
            "data: {\"type\":\"content_block_delta\",\"index\":0,\n",
            "data: \"delta\":{\"type\":\"text_delta\",\"text\":\"Multi-line Anthropic ok\"}}\n\n",
            "event: message_stop\n",
            "data: {\"type\":\"message_stop\"}\n\n"
        );
        let srv = MockRawHttpServer::start(vec![(200, "text/event-stream", sse_anth.to_owned())]);
        let settings = AiSettings {
            active_provider: ProviderKind::AnthropicApi,
            anthropic_api_key: Some(SecretString::new("sk-ant-multiline")),
            anthropic_base_url: Some(srv.base_url.clone()),
            ..AiSettings::default()
        };
        let mut ctx = ToolContext::new();
        let resp = chat_stream(
            &settings,
            &[ChatMessage { role: ChatRole::User, content: "hi".into() }],
            &mut ctx,
            Arc::new(AtomicBool::new(false)),
            |_| {},
        )
        .expect("multiline Anthropic SSE");
        assert_eq!(resp.text, "Multi-line Anthropic ok");
        let _ = srv.finish();
    }

    {
        let gem_json = json!({
            "candidates": [{
                "content": { "role": "model", "parts": [{ "text": "Gemini JSON fallback ok" }] }
            }]
        })
        .to_string();
        let srv = MockRawHttpServer::start(vec![(200, "application/json", gem_json)]);
        let settings = AiSettings {
            active_provider: ProviderKind::GeminiApi,
            gemini_api_key: Some(SecretString::new("gem-json-fb")),
            gemini_base_url: Some(srv.base_url.clone()),
            ..AiSettings::default()
        };
        let mut ctx = ToolContext::new();
        let resp = chat_stream(
            &settings,
            &[ChatMessage { role: ChatRole::User, content: "hi".into() }],
            &mut ctx,
            Arc::new(AtomicBool::new(false)),
            |_| {},
        )
        .expect("Gemini non-SSE JSON fallback");
        assert_eq!(resp.text, "Gemini JSON fallback ok");
        let _ = srv.finish();
    }

    // 3. Oversized (> 4 KiB) HTTP error body is capped AND accidental API key echo is redacted
    {
        let secret = "sk-ant-super-secret-leak-9876";
        let big_err = format!("Upstream echoed {secret} followed by {}", "X".repeat(16 * 1024));
        let srv = MockRawHttpServer::start(vec![(500, "text/plain", big_err)]);
        let settings = AiSettings {
            active_provider: ProviderKind::AnthropicApi,
            anthropic_api_key: Some(SecretString::new(secret)),
            anthropic_base_url: Some(srv.base_url.clone()),
            ..AiSettings::default()
        };
        let mut ctx = ToolContext::new();
        let err = AiClient::new()
            .chat(
                &settings,
                &[ChatMessage { role: ChatRole::User, content: "hi".into() }],
                &mut ctx,
            )
            .expect_err("HTTP 500 must error");
        let msg = err.to_string();
        assert!(!msg.contains(secret), "error must redact API key: {msg}");
        assert!(msg.contains("sk-…9876"), "expected redacted key marker: {msg}");
        assert!(msg.contains("[truncated]"), "expected truncation marker: {msg}");
        assert!(msg.len() < 4600, "error message must be capped near 4 KiB, got {} bytes", msg.len());
        let _ = srv.finish();
    }
}

#[test]
fn r3_non_loopback_http_refusal_and_env_key_scoping() {
    use std::sync::atomic::AtomicBool;
    use bondsmith_ai::{chat_stream, list_models, test_connection};

    let client = AiClient::new();
    let mut ctx = ToolContext::new();
    let msgs = [ChatMessage {
        role: ChatRole::User,
        content: "hello".to_owned(),
    }];

    // Non-loopback http:// must be rejected across chat, chat_stream, list_models, test_connection
    let bad_configs = [
        AiSettings {
            active_provider: ProviderKind::OpenAiCompatibleApi,
            openai_api_key: Some(SecretString::new("sk-test")),
            openai_base_url: "http://api.openai.com/v1".to_owned(),
            ..AiSettings::default()
        },
        AiSettings {
            active_provider: ProviderKind::AnthropicApi,
            anthropic_api_key: Some(SecretString::new("sk-ant-test")),
            anthropic_base_url: Some("http://api.anthropic.com".to_owned()),
            ..AiSettings::default()
        },
        AiSettings {
            active_provider: ProviderKind::GeminiApi,
            gemini_api_key: Some(SecretString::new("AIzaTest")),
            gemini_base_url: Some("http://generativelanguage.googleapis.com".to_owned()),
            ..AiSettings::default()
        },
        AiSettings {
            active_provider: ProviderKind::OllamaLocal,
            ollama_base_url: "http://remote-ollama.example.com:11434".to_owned(),
            ..AiSettings::default()
        },
    ];

    for cfg in &bad_configs {
        let e1 = client
            .chat(cfg, &msgs, &mut ctx)
            .expect_err("non-loopback http:// must fail in chat");
        assert!(e1.to_string().contains("non-loopback `http://`"), "got: {e1}");

        let e2 = chat_stream(cfg, &msgs, &mut ctx, Arc::new(AtomicBool::new(false)), |_| {})
            .expect_err("non-loopback http:// must fail in chat_stream");
        assert!(e2.to_string().contains("non-loopback `http://`"), "got: {e2}");

        let e3 = list_models(cfg).expect_err("non-loopback http:// must fail in list_models");
        assert!(e3.to_string().contains("non-loopback `http://`"), "got: {e3}");

        let tc = test_connection(cfg);
        assert!(!tc.ok, "test_connection must fail for non-loopback http://");
        assert!(
            tc.summary.contains("non-loopback `http://`"),
            "unexpected test_connection summary: {}",
            tc.summary
        );
    }

    // Tightened url_host_is: http://, userinfo, and custom ports must NEVER inherit env keys
    for hostile_openai_url in [
        "http://api.openai.com/v1",
        "https://user@api.openai.com/v1",
        "https://api.openai.com:8443/v1",
    ] {
        let s = AiSettings {
            active_provider: ProviderKind::OpenAiCompatibleApi,
            openai_base_url: hostile_openai_url.to_owned(),
            ..AiSettings::default()
        };
        assert!(
            s.resolve_openai_key().is_none(),
            "hostile URL `{hostile_openai_url}` must never inherit OPENAI_API_KEY"
        );
    }
    for hostile_anthropic_url in [
        "http://api.anthropic.com",
        "https://user:pass@api.anthropic.com",
        "https://api.anthropic.com:8443",
    ] {
        let s = AiSettings {
            active_provider: ProviderKind::AnthropicApi,
            anthropic_base_url: Some(hostile_anthropic_url.to_owned()),
            ..AiSettings::default()
        };
        assert!(
            s.resolve_anthropic_key().is_none(),
            "hostile URL `{hostile_anthropic_url}` must never inherit ANTHROPIC_API_KEY"
        );
    }
    for hostile_gemini_url in [
        "http://generativelanguage.googleapis.com",
        "https://user@generativelanguage.googleapis.com",
        "https://generativelanguage.googleapis.com:8443",
    ] {
        let s = AiSettings {
            active_provider: ProviderKind::GeminiApi,
            gemini_base_url: Some(hostile_gemini_url.to_owned()),
            ..AiSettings::default()
        };
        assert!(
            s.resolve_gemini_key().is_none(),
            "hostile URL `{hostile_gemini_url}` must never inherit GEMINI_API_KEY"
        );
    }
}

#[test]
fn r3_live_bridge_fresh_refetch_resources_hydration_and_compact_nmr_axis() {
    use bondsmith_ai::{LiveNmrSnapshot, process_live_nmr_snapshot};

    // 1. Compact linear-axis LiveNmrSnapshot (empty ppm_axis, offset_ppm + sw_ppm only)
    let (_full_axis, intensity) = synthetic_lorentzian_spectrum(
        400.0,
        10.0,
        0.0,
        16_384,
        &[(7.26, 20.0), (2.35, 12.0)],
        0.8,
    );
    let compact_nmr = LiveNmrSnapshot {
        ppm_axis: Vec::new(),
        intensity,
        offset_ppm: Some(10.0),
        sw_ppm: Some(10.0),
        nucleus: "1H".to_owned(),
        spectrometer_mhz: 400.0,
        solvent: "CDCl3".to_owned(),
        ph0_deg: 2.0,
        ph1_deg: 0.0,
        manual_shift_delta_ppm: 0.0,
        baseline_applied: true,
        experiment_title: Some("Compact Axis Live 1H".to_owned()),
        is_dept_or_phase_edited: false,
        temperature_k: None,
    };
    let axis = compact_nmr.resolved_ppm_axis();
    assert_eq!(axis.len(), 16_384);
    assert!((axis[0] - 10.0).abs() < 1e-9);
    let expected_last = 10.0 - 16_383.0 * (10.0 / 16_384.0);
    assert!((axis[16_383] - expected_last).abs() < 1e-9);
    let proc_summary = process_live_nmr_snapshot(&compact_nmr, 20).expect("compact NMR");
    assert!(proc_summary.peaks.iter().any(|p| (p.ppm - 2.35).abs() < 0.03));

    // 2. Fresh re-fetch on back-to-back calls + `resources/read` `bondsmith://active-study` hydration
    let mut scene_v1 = SceneGraph::new("acs_journal_14_4pt");
    scene_v1.atoms.push(SceneAtom::new(AtomId(1), "C", 0.0, 0.0));
    let mut scene_v2 = SceneGraph::new("nature_research");
    scene_v2.atoms.push(SceneAtom::new(AtomId(1), "C", 0.0, 0.0));
    scene_v2.atoms.push(SceneAtom::new(AtomId(2), "N", 14.4, 0.0));

    let bridge_srv = MockHttpServer::start(vec![
        // First inspect_study -> v1
        (200, json!({ "study_title": "Study V1", "nmr_experiment": null })),
        (200, json!({ "scene": scene_v1 })),
        (200, json!({ "selection": ["atom:1"] })),
        // resources/read bondsmith://active-study -> fresh v2!
        (
            200,
            json!({
                "study_title": "Study V2",
                "nmr_experiment": { "nucleus": "1H", "points": 16_384 }
            }),
        ),
        (200, json!({ "scene": scene_v2 })),
        (200, json!({ "selection": ["atom:2"] })),
    ]);

    let mut server = McpServer::new(ToolContext::new().with_live_bridge(LiveBridgeInfo {
        url: bridge_srv.base_url.clone(),
        token: SecretString::new("fresh-tok"),
        pid: Some(std::process::id()),
    }));

    let r1 = server
        .handle_line(
            &json!({
                "jsonrpc": "2.0",
                "id": 1,
                "method": "tools/call",
                "params": { "name": "inspect_study", "arguments": {} }
            })
            .to_string(),
        )
        .unwrap();
    let v1 = mcp_tool_json(&serde_json::from_str(&r1).unwrap());
    assert_eq!(v1["live_study"]["study_title"], "Study V1");
    assert_eq!(v1["active_scene"]["atoms"], 1);
    assert_eq!(v1["selection_ids"][0], "atom:1");

    let r2 = server
        .handle_line(
            &json!({
                "jsonrpc": "2.0",
                "id": 2,
                "method": "resources/read",
                "params": { "uri": "bondsmith://active-study" }
            })
            .to_string(),
        )
        .unwrap();
    let r2_val: Value = serde_json::from_str(&r2).unwrap();
    let active_res: Value =
        serde_json::from_str(r2_val["result"]["contents"][0]["text"].as_str().unwrap()).unwrap();
    assert_eq!(active_res["active_study"]["study_title"], "Study V2");
    assert_eq!(active_res["active_scene"]["atoms"].as_array().unwrap().len(), 2);
    assert_eq!(active_res["selection_ids"][0], "atom:2");
    assert_eq!(active_res["has_live_nmr"], true);

    let reqs = bridge_srv.finish();
    assert_eq!(reqs.len(), 6);
}

#[test]
fn r3_reagent_chemistry_dtt_ir_photocatalyst_and_hydrate_salt_splits() {
    use bondsmith_ai::lookup_reagent;

    // 1. Ir[dF(CF3)ppy]2(dtbbpy)PF6 formula must be C42H34F16IrN4P (MW 1121.91)
    let ir = lookup_reagent("Ir[dF(CF3)ppy]2(dtbbpy)PF6");
    assert!(!ir.is_empty());
    assert_eq!(ir[0].canonical_name, "Ir[dF(CF3)ppy]2(dtbbpy)PF6");
    assert_eq!(ir[0].formula, "C42H34F16IrN4P");
    assert!((ir[0].mw - 1121.91).abs() < 0.05);

    // 2. Distinct bench hydrate/salt forms vs anhydrous/freebase entries
    let edc = lookup_reagent("EDC");
    assert_eq!(edc[0].canonical_name, "EDC");
    assert!((edc[0].mw - 155.24).abs() < 0.05);
    assert_eq!(edc[0].formula, "C8H17N3");
    assert!(!edc[0].aliases.contains(&"EDC·HCl"));

    let edc_hcl = lookup_reagent("EDC·HCl");
    assert_eq!(edc_hcl[0].canonical_name, "EDC·HCl");
    assert!((edc_hcl[0].mw - 191.70).abs() < 0.05);
    assert_eq!(edc_hcl[0].formula, "C8H18ClN3");

    let lioh = lookup_reagent("LiOH");
    assert_eq!(lioh[0].canonical_name, "LiOH");
    assert!((lioh[0].mw - 23.95).abs() < 0.05);
    assert!(!lioh[0].aliases.contains(&"LiOH·H2O"));

    let lioh_h2o = lookup_reagent("LiOH·H2O");
    assert_eq!(lioh_h2o[0].canonical_name, "LiOH·H2O");
    assert!((lioh_h2o[0].mw - 41.96).abs() < 0.05);
    assert_eq!(lioh_h2o[0].formula, "H3LiO2");

    let ru_cl2 = lookup_reagent("Ru(bpy)3Cl2");
    assert_eq!(ru_cl2[0].canonical_name, "Ru(bpy)3Cl2");
    assert!((ru_cl2[0].mw - 640.53).abs() < 0.05);
    assert!(!ru_cl2[0].aliases.contains(&"Ru(bpy)3Cl2·6H2O"));

    let ru_hex = lookup_reagent("Ru(bpy)3Cl2·6H2O");
    assert_eq!(ru_hex[0].canonical_name, "Ru(bpy)3Cl2·6H2O");
    assert!((ru_hex[0].mw - 748.62).abs() < 0.05);
    assert_eq!(ru_hex[0].formula, "C30H36Cl2N6O6Ru");

    let eosin = lookup_reagent("Eosin Y");
    assert_eq!(eosin[0].canonical_name, "Eosin Y");
    assert!((eosin[0].mw - 647.89).abs() < 0.05);
    assert!(!eosin[0].aliases.contains(&"Eosin Y disodium"));

    let eosin_na2 = lookup_reagent("Eosin Y disodium");
    assert_eq!(eosin_na2[0].canonical_name, "Eosin Y disodium");
    assert!((eosin_na2[0].mw - 691.85).abs() < 0.05);
    assert_eq!(eosin_na2[0].formula, "C20H6Br4Na2O5");

    // 3. DTT SMILES must be (2R,3R)-DTT in RDKit CIP assignment (NOT meso-DTE (R,S)!)
    let dtt = lookup_reagent("DTT");
    assert_eq!(dtt[0].canonical_name, "DTT");
    assert_eq!(dtt[0].smiles, "O[C@@H](CS)[C@@H](O)CS");
    if require_rdkit_or_skip() {
        let bridge = chem_rdkit_bridge::bridge().expect("RDKit bridge");
        let mol = bridge.from_smiles(dtt[0].smiles).expect("parse DTT");
        let props = mol.properties().expect("DTT properties");
        let atom_cips: Vec<String> = props
            .cip
            .iter()
            .filter(|c| c.kind == chem_rdkit_bridge::StereoKind::Atom)
            .map(|c| String::from(c.label.clone()))
            .collect();
        assert_eq!(
            atom_cips,
            vec!["R".to_owned(), "R".to_owned()],
            "DTT must have (2R,3R) CIP stereocenters, not meso-DTE: {atom_cips:?}"
        );

        // Verify split entries with SMILES match RDKit formulas/MWs too
        for entry in [edc_hcl[0], lioh_h2o[0], eosin_na2[0]] {
            let m = bridge.from_smiles(entry.smiles).expect("parse split entry SMILES");
            let p = m.properties().expect("properties");
            assert_eq!(
                p.hill_formula, entry.formula,
                "RDKit Hill formula mismatch for {}",
                entry.canonical_name
            );
            assert!(
                (p.average_mw - entry.mw).abs() < 0.1,
                "RDKit MW mismatch for {}: got {:.2}, expected {:.2}",
                entry.canonical_name,
                p.average_mw,
                entry.mw
            );
        }
    }
}

#[test]
fn validate_structure_tool_mcp_smiles_scene_json_and_live_bridge_warnings() {
    use chem_model::{StructureWarning, WarningCategory, WarningSeverity};

    // 1. `tools/list` exposes 16 tools including `validate_structure` with expected schema.
    let mut server = McpServer::new(ToolContext::new());
    let list_raw = server
        .handle_line(&json!({ "jsonrpc": "2.0", "id": 1, "method": "tools/list" }).to_string())
        .unwrap();
    let list_val: Value = serde_json::from_str(&list_raw).unwrap();
    let tools = list_val["result"]["tools"].as_array().unwrap();
    assert_eq!(tools.len(), 16);
    let val_spec = tools
        .iter()
        .find(|t| t["name"] == "validate_structure")
        .expect("validate_structure must be registered in tools/list");
    assert!(val_spec["inputSchema"]["properties"].get("smiles").is_some());
    assert!(
        val_spec["inputSchema"]["properties"]
            .get("scene_json")
            .is_some()
    );

    // 2. `validate_structure` via MCP on valid & invalid `scene_json`
    let mut valid_scene = SceneGraph::new("acs_journal_14_4pt");
    valid_scene.atoms.push(SceneAtom::new(AtomId(1), "C", 0.0, 0.0));
    valid_scene.atoms.push(SceneAtom::new(AtomId(2), "O", 14.4, 0.0));
    valid_scene
        .bonds
        .push(SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Double));
    let valid_scene_json = serde_json::to_string(&valid_scene).unwrap();

    let r_scene_ok = server
        .handle_line(
            &json!({
                "jsonrpc": "2.0",
                "id": 2,
                "method": "tools/call",
                "params": {
                    "name": "validate_structure",
                    "arguments": { "scene_json": valid_scene_json }
                }
            })
            .to_string(),
        )
        .unwrap();
    let scene_ok = mcp_tool_json(&serde_json::from_str(&r_scene_ok).unwrap());
    assert_eq!(scene_ok["valid"], true);
    assert_eq!(scene_ok["error_count"], 0);
    assert_eq!(scene_ok["atom_count"], 2);
    assert_eq!(scene_ok["bond_count"], 1);
    assert!(scene_ok["summary"].as_str().unwrap().contains("2 atom(s)"));

    if require_rdkit_or_skip() {
        // 3. `validate_structure` via MCP on valid SMILES (aspirin)
        let r_smi_ok = server
            .handle_line(
                &json!({
                    "jsonrpc": "2.0",
                    "id": 3,
                    "method": "tools/call",
                    "params": {
                        "name": "validate_structure",
                        "arguments": { "smiles": "CC(=O)Oc1ccccc1C(=O)O" }
                    }
                })
                .to_string(),
            )
            .unwrap();
        let smi_ok = mcp_tool_json(&serde_json::from_str(&r_smi_ok).unwrap());
        assert_eq!(smi_ok["valid"], true);
        assert_eq!(smi_ok["error_count"], 0);
        assert_eq!(smi_ok["atom_count"], 13);
        assert_eq!(smi_ok["bond_count"], 13);

        // 4. `validate_structure` via MCP on invalid pentavalent SMILES -> structured RDKit diagnostic
        let r_smi_bad = server
            .handle_line(
                &json!({
                    "jsonrpc": "2.0",
                    "id": 4,
                    "method": "tools/call",
                    "params": {
                        "name": "validate_structure",
                        "arguments": { "smiles": "C(C)(C)(C)(C)C" }
                    }
                })
                .to_string(),
            )
            .unwrap();
        let smi_bad_reply: Value = serde_json::from_str(&r_smi_bad).unwrap();
        assert_eq!(smi_bad_reply["result"]["isError"], false);
        let smi_bad = mcp_tool_json(&smi_bad_reply);
        assert_eq!(smi_bad["valid"], false);
        assert!(smi_bad["error_count"].as_u64().unwrap() >= 1);
        assert!(
            smi_bad["warnings"]
                .as_array()
                .unwrap()
                .iter()
                .any(|w| w["code"] == "RDKIT_SANITIZATION_ERROR"),
            "expected RDKit sanitization warning: {smi_bad}"
        );

        // 5. `validate_structure` via MCP on pentavalent `scene_json` -> caught via RDKit molblock (and/or pure-Rust linter)
        let mut pentavalent = SceneGraph::new("acs_journal_14_4pt");
        pentavalent.atoms.push(SceneAtom::new(AtomId(1), "C", 0.0, 0.0));
        for i in 0..5u64 {
            let angle = (i as f64) * std::f64::consts::TAU / 5.0;
            pentavalent.atoms.push(SceneAtom::new(
                AtomId(i + 2),
                "C",
                14.4 * angle.cos(),
                14.4 * angle.sin(),
            ));
            pentavalent.bonds.push(SceneBond::new(
                BondId(i + 1),
                AtomId(1),
                AtomId(i + 2),
                BondOrder::Single,
            ));
        }
        let r_scene_bad = server
            .handle_line(
                &json!({
                    "jsonrpc": "2.0",
                    "id": 5,
                    "method": "tools/call",
                    "params": {
                        "name": "validate_structure",
                        "arguments": { "scene_json": serde_json::to_string(&pentavalent).unwrap() }
                    }
                })
                .to_string(),
            )
            .unwrap();
        let scene_bad = mcp_tool_json(&serde_json::from_str(&r_scene_bad).unwrap());
        assert_eq!(scene_bad["valid"], false);
        assert!(scene_bad["error_count"].as_u64().unwrap() >= 1);
        assert_eq!(scene_bad["atom_count"], 6);
        assert_eq!(scene_bad["bond_count"], 5);
    }

    // 6. Live Bridge: `validate_structure` (omitted args) hits `GET /api/scene` + `GET /api/study`
    //    returning `warnings`, merges them, and `inspect_study` also hydrates & summarizes them!
    let live_err = StructureWarning {
        id: "rdkit:valence:a_1".to_owned(),
        code: "VALENCE_EXCEEDED".to_owned(),
        severity: WarningSeverity::Error,
        category: WarningCategory::Valence,
        title: "Carbon exceeds valence 4".to_owned(),
        message: "Neutral carbon atom a_1 has bond order sum 5; remove a bond or adjust charge."
            .to_owned(),
        atom_ids: vec!["a_1".to_owned()],
        bond_ids: vec![],
        x_pt: 0.0,
        y_pt: 0.0,
        can_auto_fix: false,
        fix_hint: Some("Remove extra bond on a_1".to_owned()),
    };
    let live_warn = StructureWarning {
        id: "stereo:b_1".to_owned(),
        code: "WEDGE_ON_SP2".to_owned(),
        severity: WarningSeverity::Warning,
        category: WarningCategory::Stereochemistry,
        title: "Wedge bond on non-stereogenic sp2 atom".to_owned(),
        message: "Convert wedged bond b_1 to a plain single bond.".to_owned(),
        atom_ids: vec!["a_1".to_owned()],
        bond_ids: vec!["b_1".to_owned()],
        x_pt: 7.2,
        y_pt: 0.0,
        can_auto_fix: true,
        fix_hint: Some("Clear wedge stereo".to_owned()),
    };

    let bridge_srv = MockHttpServer::start(vec![
        // validate_structure {}: GET /api/scene, then GET /api/study
        (200, json!({ "scene": valid_scene })),
        (
            200,
            json!({
                "study_title": "Validated Live Study",
                "warnings": [live_err, live_warn]
            }),
        ),
        // inspect_study {}: GET /api/study (with warnings), GET /api/scene, GET /api/selection
        (
            200,
            json!({
                "study_title": "Validated Live Study",
                "warnings": [live_err, live_warn]
            }),
        ),
        (200, json!({ "scene": valid_scene })),
        (200, json!({ "selection": ["atom:1"] })),
        // inspect_study {} again when GET /api/study omits `warnings` -> gracefully clears to []
        (200, json!({ "study_title": "Clean Study Without Warnings Key" })),
        (200, json!({ "scene": valid_scene })),
        (200, json!({ "selection": [] })),
    ]);

    let mut live_server = McpServer::new(ToolContext::new().with_live_bridge(LiveBridgeInfo {
        url: bridge_srv.base_url.clone(),
        token: SecretString::new("validate-bridge-tok"),
        pid: Some(std::process::id()),
    }));

    let r_live_val = live_server
        .handle_line(
            &json!({
                "jsonrpc": "2.0",
                "id": 10,
                "method": "tools/call",
                "params": { "name": "validate_structure", "arguments": {} }
            })
            .to_string(),
        )
        .unwrap();
    let live_val = mcp_tool_json(&serde_json::from_str(&r_live_val).unwrap());
    assert_eq!(live_val["valid"], false);
    assert_eq!(live_val["error_count"], 1);
    assert_eq!(live_val["warning_count"], 1);
    assert_eq!(live_val["info_count"], 0);
    assert_eq!(live_val["atom_count"], 2);
    assert_eq!(live_val["bond_count"], 1);
    assert_eq!(live_val["warnings"].as_array().unwrap().len(), 2);
    assert_eq!(live_server.context().live_warnings.len(), 2);

    let r_inspect = live_server
        .handle_line(
            &json!({
                "jsonrpc": "2.0",
                "id": 11,
                "method": "tools/call",
                "params": { "name": "inspect_study", "arguments": {} }
            })
            .to_string(),
        )
        .unwrap();
    let inspect_json = mcp_tool_json(&serde_json::from_str(&r_inspect).unwrap());
    assert_eq!(inspect_json["warnings"].as_array().unwrap().len(), 2);
    let warn_sum = inspect_json["warnings_summary"].as_str().unwrap();
    assert!(warn_sum.contains("VALENCE_EXCEEDED"));
    assert!(warn_sum.contains("WEDGE_ON_SP2"));
    assert!(warn_sum.contains("1 error(s), 1 warning(s), 0 info"));

    let r_clean = live_server
        .handle_line(
            &json!({
                "jsonrpc": "2.0",
                "id": 12,
                "method": "tools/call",
                "params": { "name": "inspect_study", "arguments": {} }
            })
            .to_string(),
        )
        .unwrap();
    let clean_json = mcp_tool_json(&serde_json::from_str(&r_clean).unwrap());
    assert_eq!(clean_json["warnings"].as_array().unwrap().len(), 0);
    assert!(clean_json["warnings_summary"].is_null());
    assert!(live_server.context().live_warnings.is_empty());

    let reqs = bridge_srv.finish();
    assert_eq!(reqs.len(), 8);
    assert!(reqs[0].0.starts_with("GET /api/scene "));
    assert!(reqs[1].0.starts_with("GET /api/study "));
    assert!(reqs[2].0.starts_with("GET /api/study "));
}

#[test]
fn system_prompt_includes_active_live_warnings_and_validate_structure_guidance() {
    use bondsmith_ai::SYSTEM_PROMPT;
    use chem_model::{StructureWarning, WarningCategory, WarningSeverity};

    // Base SYSTEM_PROMPT teaches the AI about `validate_structure` and chemical diagnostics.
    assert!(SYSTEM_PROMPT.contains("validate_structure"));
    assert!(SYSTEM_PROMPT.contains("valence"));
    assert!(SYSTEM_PROMPT.contains("stereochemistry"));
    assert!(SYSTEM_PROMPT.contains("tautomerism"));
    assert!(SYSTEM_PROMPT.contains("aromaticity"));
    assert!(SYSTEM_PROMPT.contains("build_reaction_scheme"));
    assert!(SYSTEM_PROMPT.contains("style_and_annotate_scene"));

    let client = AiClient::new();
    let msg = vec![ChatMessage {
        role: ChatRole::User,
        content: "Why is my structure flagged?".to_owned(),
    }];

    // Empty live_warnings -> no warnings block injected.
    let empty_ctx = ToolContext::new();
    let prompt_clean = client.build_cli_prompt_with_context(&msg, &empty_ctx);
    assert!(!prompt_clean.contains("[Live Canvas Structure Validation Warnings]"));
    assert!(prompt_clean.contains("- validate_structure:"));

    // Non-empty live_warnings -> concise summary injected into CLI prompt AND API system prompt.
    let warning = StructureWarning {
        id: "valence:a_4".to_owned(),
        code: "VALENCE_EXCEEDED".to_owned(),
        severity: WarningSeverity::Error,
        category: WarningCategory::Valence,
        title: "Pentavalent carbon on a_4".to_owned(),
        message: "Carbon atom a_4 has 5 bonds; remove one bond or convert to a valid functional group."
            .to_owned(),
        atom_ids: vec!["a_4".to_owned()],
        bond_ids: vec!["b_7".to_owned()],
        x_pt: 28.8,
        y_pt: 0.0,
        can_auto_fix: false,
        fix_hint: Some("Check bond order on a_4".to_owned()),
    };
    let mut ctx = ToolContext::new().with_live_warnings(vec![warning]);
    let prompt_with_warn = client.build_cli_prompt_with_context(&msg, &ctx);
    assert!(prompt_with_warn.contains("[Live Canvas Structure Validation Warnings]"));
    assert!(prompt_with_warn.contains("VALENCE_EXCEEDED"));
    assert!(prompt_with_warn.contains("Pentavalent carbon on a_4"));
    assert!(prompt_with_warn.contains("atoms: a_4"));
    assert!(prompt_with_warn.contains("bonds: b_7"));
    assert!(prompt_with_warn.contains("quick-fix: Check bond order on a_4"));

    // Verify direct API provider also sends active live_warnings in its system prompt payload.
    let server = MockHttpServer::start(vec![(
        200,
        json!({
            "id": "msg_warn_1",
            "type": "message",
            "role": "assistant",
            "content": [{ "type": "text", "text": "Atom a_4 is pentavalent." }]
        }),
    )]);
    let settings = AiSettings {
        active_provider: ProviderKind::AnthropicApi,
        anthropic_api_key: Some(SecretString::new("sk-ant-test-warn-0001")),
        anthropic_base_url: Some(server.base_url.clone()),
        ..AiSettings::default()
    };
    let resp = client.chat(&settings, &msg, &mut ctx).expect("anthropic chat");
    assert!(resp.text.contains("pentavalent"));
    let reqs = server.finish();
    assert_eq!(reqs.len(), 1);
    let body: Value = serde_json::from_str(&reqs[0].2).unwrap();
    let sys = body["system"].as_str().unwrap_or("");
    assert!(sys.contains("[Live Canvas Structure Validation Warnings]"));
    assert!(sys.contains("VALENCE_EXCEEDED"));
    assert!(sys.contains("Pentavalent carbon on a_4"));
}

#[test]
#[cfg(unix)]
fn p2_security_cli_cwd_isolation_strict_mcp_stream_and_symlink_rejection() {
    use std::os::unix::fs::{PermissionsExt as _, symlink};
    use std::sync::atomic::AtomicBool;
    use bondsmith_ai::{StreamEvent, chat_stream, default_config_dir};

    let dir = temp_dir("p2-security");
    let expected_cwd = fs::canonicalize(default_config_dir()).unwrap_or_else(|_| default_config_dir());

    // 1. R8 P1-1: claude (stream), codex (sync+stream), and gemini (sync+stream) all run in
    //    `default_config_dir()` and claude stream ALWAYS passes `--strict-mcp-config --mcp-config`.
    let claude_pwd_file = dir.join("claude-stream-pwd.txt");
    let claude_args_file = dir.join("claude-stream-args.txt");
    let claude_cfg_file = dir.join("claude-stream-cfg.json");
    let mock_claude = dir.join("mock-claude-stream-sec");
    fs::write(
        &mock_claude,
        format!(
            "#!/bin/sh\npwd -P > \"{}\"\nprintf '<%s>\\n' \"$@\" > \"{}\"\nprev=''\nfor a in \"$@\"; do\n  if [ \"$prev\" = \"--mcp-config\" ]; then\n    cp \"$a\" \"{}\"\n  fi\n  prev=\"$a\"\ndone\nprintf '%s\\n' '{{\"result\":\"stream-sec-ok\"}}'\n",
            claude_pwd_file.display(),
            claude_args_file.display(),
            claude_cfg_file.display(),
        ),
    )
    .unwrap();
    fs::set_permissions(&mock_claude, fs::Permissions::from_mode(0o755)).unwrap();

    let mut ctx = ToolContext::new();
    let settings_claude = AiSettings {
        active_provider: ProviderKind::ClaudeCli,
        claude_cli_path: Some(mock_claude.to_string_lossy().into_owned()),
        mcp_binary_path: None,
        ..AiSettings::default()
    };
    let resp = chat_stream(
        &settings_claude,
        &[ChatMessage {
            role: ChatRole::User,
            content: "hi".into(),
        }],
        &mut ctx,
        Arc::new(AtomicBool::new(false)),
        |_| {},
    )
    .expect("claude stream sec");
    assert_eq!(resp.text, "stream-sec-ok");
    let actual_claude_pwd =
        fs::canonicalize(fs::read_to_string(&claude_pwd_file).unwrap().trim()).unwrap();
    assert_eq!(actual_claude_pwd, expected_cwd);
    let claude_args = fs::read_to_string(&claude_args_file).unwrap();
    assert!(claude_args.contains("<--strict-mcp-config>"));
    assert!(claude_args.contains("<--mcp-config>"));
    let cfg_val: Value =
        serde_json::from_str(&fs::read_to_string(&claude_cfg_file).unwrap()).unwrap();
    assert_eq!(cfg_val, json!({ "mcpServers": {} }));

    // Codex CLI cwd isolation (sync + stream)
    let codex_pwd_file = dir.join("codex-pwd.txt");
    let mock_codex = dir.join("mock-codex-cwd");
    fs::write(
        &mock_codex,
        format!(
            "#!/bin/sh\ncat >/dev/null\npwd -P > \"{}\"\nprintf '%s\\n' '{{\"type\":\"item.completed\",\"item\":{{\"type\":\"agent_message\",\"text\":\"codex-cwd-ok\"}}}}'\n",
            codex_pwd_file.display()
        ),
    )
    .unwrap();
    fs::set_permissions(&mock_codex, fs::Permissions::from_mode(0o755)).unwrap();

    let settings_codex = AiSettings {
        active_provider: ProviderKind::CodexCli,
        codex_cli_path: Some(mock_codex.to_string_lossy().into_owned()),
        ..AiSettings::default()
    };
    let _ = AiClient::new()
        .chat(
            &settings_codex,
            &[ChatMessage { role: ChatRole::User, content: "hi".into() }],
            &mut ctx,
        )
        .expect("codex sync cwd");
    assert_eq!(
        fs::canonicalize(fs::read_to_string(&codex_pwd_file).unwrap().trim()).unwrap(),
        expected_cwd
    );

    // Gemini CLI cwd isolation (sync + stream)
    let gemini_pwd_file = dir.join("gemini-pwd.txt");
    let mock_gemini = dir.join("mock-gemini-cwd");
    fs::write(
        &mock_gemini,
        format!(
            "#!/bin/sh\npwd -P > \"{}\"\nprintf '%s\\n' 'gemini-cwd-ok'\n",
            gemini_pwd_file.display()
        ),
    )
    .unwrap();
    fs::set_permissions(&mock_gemini, fs::Permissions::from_mode(0o755)).unwrap();

    let settings_gemini = AiSettings {
        active_provider: ProviderKind::GeminiCli,
        gemini_cli_path: Some(mock_gemini.to_string_lossy().into_owned()),
        ..AiSettings::default()
    };
    let mut gem_deltas = Vec::new();
    let _ = chat_stream(
        &settings_gemini,
        &[ChatMessage { role: ChatRole::User, content: "hi".into() }],
        &mut ctx,
        Arc::new(AtomicBool::new(false)),
        |ev| {
            if let StreamEvent::Delta { text } = ev {
                gem_deltas.push(text);
            }
        },
    )
    .expect("gemini stream cwd");
    assert_eq!(
        fs::canonicalize(fs::read_to_string(&gemini_pwd_file).unwrap().trim()).unwrap(),
        expected_cwd
    );

    // 2. R8 P1-3: `export_publication_figure` MUST reject symlinks (live AND dangling) even when
    //    `overwrite: true` and `allowed_export_dir` is `None`!
    let victim = dir.join("victim.svg");
    fs::write(&victim, "DO-NOT-OVERWRITE").unwrap();
    let live_link = dir.join("link-live.svg");
    symlink(&victim, &live_link).unwrap();
    let dangling_target = dir.join("does-not-exist.svg");
    let dangling_link = dir.join("link-dangling.svg");
    symlink(&dangling_target, &dangling_link).unwrap();

    let mut scene = SceneGraph::new("acs_journal_14_4pt");
    scene.atoms.push(SceneAtom::new(AtomId(1), "C", 0.0, 0.0));
    let mut export_ctx = ToolContext::new()
        .with_scene(scene)
        .with_exporter(Arc::new(MockSvgExporter));
    assert!(export_ctx.allowed_export_dir.is_none());

    let engine = ToolEngine::new();
    for link_path in [&live_link, &dangling_link] {
        let err = engine
            .execute(
                "export_publication_figure",
                json!({
                    "format": "svg",
                    "output_path": link_path.to_string_lossy(),
                    "overwrite": true
                }),
                &mut export_ctx,
            )
            .expect_err("symlink output_path must be rejected even with overwrite: true");
        assert!(
            err.to_string().contains("symlink"),
            "expected symlink error, got: {err}"
        );
    }
    assert_eq!(fs::read_to_string(&victim).unwrap(), "DO-NOT-OVERWRITE");
    assert!(!dangling_target.exists());

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn p2_scene_mutation_clears_stale_live_warnings_before_followup_validate() {
    use chem_model::{StructureWarning, WarningCategory, WarningSeverity};

    if !require_rdkit_or_skip() {
        return;
    }

    let stale_rdkit = StructureWarning {
        id: "rdkit:sanitization".to_owned(),
        code: "RDKIT_SANITIZATION_ERROR".to_owned(),
        severity: WarningSeverity::Error,
        category: WarningCategory::Sanitization,
        title: "Stale pre-repair RDKit sanitization failure".to_owned(),
        message: "Explicit valence for atom # 0 C, 5, is greater than permitted".to_owned(),
        atom_ids: vec!["a_1".to_owned()],
        bond_ids: vec![],
        x_pt: 0.0,
        y_pt: 0.0,
        can_auto_fix: false,
        fix_hint: None,
    };

    let engine = ToolEngine::new();

    // 1. `build_reaction_scheme` clears stale pre-repair RDKit errors so follow-up `validate_structure` passes cleanly.
    let mut ctx1 = ToolContext::new().with_live_warnings(vec![stale_rdkit.clone()]);
    engine
        .execute(
            "build_reaction_scheme",
            json!({
                "rows": [{ "items": [{ "type": "molecule", "smiles": "CCO" }] }]
            }),
            &mut ctx1,
        )
        .expect("build_reaction_scheme");
    assert!(
        ctx1.live_warnings
            .iter()
            .all(|w| w.code != "RDKIT_SANITIZATION_ERROR"),
        "stale RDKit error must be cleared immediately after build_reaction_scheme: {:?}",
        ctx1.live_warnings
    );
    let val1 = engine
        .execute("validate_structure", json!({}), &mut ctx1)
        .expect("follow-up validate_structure");
    assert_eq!(val1.result["valid"], true, "repaired scene must validate cleanly: {}", val1.result);
    assert_eq!(val1.result["error_count"], 0);

    // 2. `add_molecule_to_canvas` recomputes live_warnings and clears stale RDKit errors.
    let mut ctx2 = ToolContext::new().with_live_warnings(vec![stale_rdkit.clone()]);
    engine
        .execute("add_molecule_to_canvas", json!({ "smiles": "c1ccccc1" }), &mut ctx2)
        .expect("add_molecule_to_canvas");
    assert!(
        ctx2.live_warnings
            .iter()
            .all(|w| w.code != "RDKIT_SANITIZATION_ERROR")
    );
    let val2 = engine
        .execute("validate_structure", json!({}), &mut ctx2)
        .expect("validate after add_molecule");
    assert_eq!(val2.result["valid"], true);
    assert_eq!(val2.result["error_count"], 0);

    // 3. `style_and_annotate_scene` recomputes live_warnings and clears stale RDKit errors.
    let mut valid_scene = SceneGraph::new("acs_journal_14_4pt");
    valid_scene.atoms.push(SceneAtom::new(AtomId(1), "C", 0.0, 0.0));
    valid_scene.atoms.push(SceneAtom::new(AtomId(2), "O", 14.4, 0.0));
    valid_scene
        .bonds
        .push(SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Double));
    let mut ctx3 = ToolContext::new()
        .with_scene(valid_scene)
        .with_live_warnings(vec![stale_rdkit]);
    engine
        .execute(
            "style_and_annotate_scene",
            json!({ "style_id": "nature_research" }),
            &mut ctx3,
        )
        .expect("style_and_annotate_scene");
    assert!(
        ctx3.live_warnings
            .iter()
            .all(|w| w.code != "RDKIT_SANITIZATION_ERROR")
    );
    let val3 = engine
        .execute("validate_structure", json!({}), &mut ctx3)
        .expect("validate after style_and_annotate");
    assert_eq!(val3.result["valid"], true);
    assert_eq!(val3.result["error_count"], 0);
}

#[test]
#[cfg(unix)]
fn p2_claude_stream_remembers_sonnet_no_json_or_tool_block_leak_and_codex_dedup() {
    use std::os::unix::fs::PermissionsExt as _;
    use std::sync::atomic::AtomicBool;
    use bondsmith_ai::{StreamEvent, chat_stream};

    let dir = temp_dir("p2-cli-stream");

    // 1. R7 P1-3 & P2-1: Claude CLI stream multi-turn:
    //    - Call 1 (no --model): returns pretty-printed multi-line 404 model error
    //    - Call 2 (auto-retry --model sonnet): returns pretty-printed multi-line JSON with prose + ```bondsmith_tool
    //    - Call 3 (round 2): MUST start directly with `--model sonnet` (no second 404!) and returns pretty-printed JSON
    let call_log = dir.join("claude-calls.log");
    let counter_file = dir.join("claude-count.txt");
    fs::write(&counter_file, "0").unwrap();
    let mock_claude = dir.join("mock-claude-multiturn");
    fs::write(
        &mock_claude,
        format!(
            r#"#!/bin/sh
n=$(cat "{cnt}")
n=$((n + 1))
printf '%s' "$n" > "{cnt}"
model="NONE"
prev=""
for a in "$@"; do
  if [ "$prev" = "--model" ]; then
    model="$a"
  fi
  prev="$a"
done
printf 'call=%s model=%s\n' "$n" "$model" >> "{log}"
if [ "$n" = "1" ]; then
  cat <<'EOF'
{{
  "type": "result",
  "is_error": true,
  "api_error_status": 404,
  "api_error_type": "not_found_error",
  "result": "The selected model does not exist"
}}
EOF
  exit 1
elif [ "$n" = "2" ]; then
  cat <<'EOF'
{{
  "type": "result",
  "is_error": false,
  "result": "Checking reagent catalog.\n```bondsmith_tool\n{{\"name\": \"lookup_reagent\", \"arguments\": {{\"query\": \"HATU\"}}}}\n```"
}}
EOF
  exit 0
else
  cat <<'EOF'
{{
  "type": "result",
  "is_error": false,
  "result": "HATU has formula C10H15F6N6OP."
}}
EOF
  exit 0
fi
"#,
            cnt = counter_file.display(),
            log = call_log.display(),
        ),
    )
    .unwrap();
    fs::set_permissions(&mock_claude, fs::Permissions::from_mode(0o755)).unwrap();

    let settings_claude = AiSettings {
        active_provider: ProviderKind::ClaudeCli,
        claude_cli_path: Some(mock_claude.to_string_lossy().into_owned()),
        claude_cli_model: None,
        ..AiSettings::default()
    };
    let mut ctx = ToolContext::new();
    let mut claude_deltas = Vec::new();
    let resp = chat_stream(
        &settings_claude,
        &[ChatMessage {
            role: ChatRole::User,
            content: "Look up HATU".into(),
        }],
        &mut ctx,
        Arc::new(AtomicBool::new(false)),
        |ev| {
            if let StreamEvent::Delta { text } = ev {
                claude_deltas.push(text);
            }
        },
    )
    .expect("claude multi-turn stream");

    assert_eq!(resp.rounds, 2);
    assert_eq!(resp.tool_calls_made.len(), 1);
    assert_eq!(resp.tool_calls_made[0].name, "lookup_reagent");
    assert_eq!(resp.text, "HATU has formula C10H15F6N6OP.");

    let calls = fs::read_to_string(&call_log).unwrap();
    let call_lines: Vec<&str> = calls.lines().collect();
    assert_eq!(
        call_lines,
        vec![
            "call=1 model=NONE",
            "call=2 model=sonnet",
            "call=3 model=sonnet",
        ],
        "round 2 must remember effective_model=sonnet directly without hitting 404 again: {call_lines:?}"
    );

    let joined_deltas = claude_deltas.join("\n");
    assert!(
        !joined_deltas.contains("```bondsmith_tool")
            && !joined_deltas.contains("\"api_error_status\"")
            && !joined_deltas.contains("\"type\": \"result\"")
            && !joined_deltas.contains("does not exist"),
        "raw pretty JSON, 404 error, or bondsmith_tool block leaked into StreamEvent::Delta: {claude_deltas:?}"
    );
    assert_eq!(
        claude_deltas,
        vec![
            "Checking reagent catalog.".to_owned(),
            "HATU has formula C10H15F6N6OP.".to_owned()
        ]
    );

    // 2. R7 P2-5: Codex CLI stream deduplicates overlapping `item.updated` + `item.completed`.
    let mock_codex = dir.join("mock-codex-dedup");
    fs::write(
        &mock_codex,
        r#"#!/bin/sh
cat >/dev/null
printf '%s\n' '{"type":"item.updated","item":{"id":"i1","type":"agent_message","text":"Aspirin"}}'
printf '%s\n' '{"type":"item.updated","item":{"id":"i1","type":"agent_message","text":"Aspirin is C9H8O4."}}'
printf '%s\n' '{"type":"item.completed","item":{"id":"i1","type":"agent_message","text":"Aspirin is C9H8O4."}}'
"#,
    )
    .unwrap();
    fs::set_permissions(&mock_codex, fs::Permissions::from_mode(0o755)).unwrap();

    let settings_codex = AiSettings {
        active_provider: ProviderKind::CodexCli,
        codex_cli_path: Some(mock_codex.to_string_lossy().into_owned()),
        ..AiSettings::default()
    };
    let mut codex_deltas = Vec::new();
    let codex_resp = chat_stream(
        &settings_codex,
        &[ChatMessage {
            role: ChatRole::User,
            content: "Formula of aspirin?".into(),
        }],
        &mut ctx,
        Arc::new(AtomicBool::new(false)),
        |ev| {
            if let StreamEvent::Delta { text } = ev {
                codex_deltas.push(text);
            }
        },
    )
    .expect("codex stream dedup");
    assert_eq!(codex_resp.text, "Aspirin is C9H8O4.");
    assert_eq!(
        codex_deltas.concat(),
        "Aspirin is C9H8O4.",
        "codex stream must not duplicate overlapping item.updated + item.completed text: {codex_deltas:?}"
    );
    assert_eq!(codex_deltas, vec!["Aspirin".to_owned(), " is C9H8O4.".to_owned()]);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn p2_nits_detect_ollama_url_validation_gemini_model_filter_and_nabh3cn_hill_formula() {
    use bondsmith_ai::{list_models, lookup_reagent};

    // 1. `detect_available_providers` validates `ollama_base_url` via `resolve_ollama_base_url`
    //    and refuses non-loopback `http://` without probing the network.
    let bad_ollama = AiSettings {
        ollama_base_url: "http://remote-ollama.example.com:11434".to_owned(),
        ..AiSettings::default()
    };
    let detected = detect_available_providers(Some(&bad_ollama));
    let ollama = detected
        .iter()
        .find(|p| p.kind == ProviderKind::OllamaLocal)
        .expect("ollama entry");
    assert!(!ollama.available);
    assert!(
        ollama.detail.contains("non-loopback `http://`"),
        "expected non-loopback http refusal detail, got: {}",
        ollama.detail
    );

    // 2. Gemini `list_models` excludes embedding-only models lacking `generateContent`.
    let srv = MockHttpServer::start(vec![(
        200,
        json!({
            "models": [
                {
                    "name": "models/embedding-001",
                    "displayName": "Embedding 001",
                    "supportedGenerationMethods": ["embedContent"]
                },
                {
                    "name": "models/gemini-2.5-pro",
                    "displayName": "Gemini 2.5 Pro",
                    "supportedGenerationMethods": ["generateContent", "countTokens"]
                },
                {
                    "name": "models/text-embedding-004",
                    "displayName": "Text Embedding 004"
                }
            ]
        }),
    )]);
    let gem_settings = AiSettings {
        active_provider: ProviderKind::GeminiApi,
        gemini_api_key: Some(SecretString::new("gem-filter-secret")),
        gemini_base_url: Some(srv.base_url.clone()),
        ..AiSettings::default()
    };
    let gem_models = list_models(&gem_settings).expect("gemini list_models");
    assert_eq!(gem_models.len(), 1);
    assert_eq!(gem_models[0].id, "gemini-2.5-pro");
    let _ = srv.finish();

    // 3. NaBH3CN Hill formula is CH3BNNa (not CBH3NNa) and lookup_reagent schema states 317 entries.
    let nabh3cn = lookup_reagent("NaBH3CN");
    assert_eq!(nabh3cn[0].canonical_name, "NaBH3CN");
    assert_eq!(nabh3cn[0].formula, "CH3BNNa");
    if require_rdkit_or_skip() {
        let bridge = chem_rdkit_bridge::bridge().expect("RDKit bridge");
        let mol = bridge.from_smiles(nabh3cn[0].smiles).expect("parse NaBH3CN");
        let props = mol.properties().expect("NaBH3CN props");
        assert_eq!(props.hill_formula, "CH3BNNa");
    }

    let specs = ToolEngine::new().tool_specs();
    let lookup_spec = specs
        .iter()
        .find(|s| s.name == "lookup_reagent")
        .expect("lookup_reagent spec");
    assert!(
        lookup_spec.description.contains("317 entries"),
        "expected 317 entries in lookup_reagent description, got: {}",
        lookup_spec.description
    );
}

fn build_ethanol_scene() -> SceneGraph {
    let mut g = SceneGraph::new("acs_journal_14_4pt");
    let mut c1 = SceneAtom::new(AtomId(1), "C", 0.0, 0.0);
    c1.implicit_h = 3;
    let mut c2 = SceneAtom::new(AtomId(2), "C", 14.4, 0.0);
    c2.implicit_h = 2;
    let mut o3 = SceneAtom::new(AtomId(3), "O", 28.8, 0.0);
    o3.implicit_h = 1;
    g.atoms.extend([c1, c2, o3]);
    g.bonds
        .push(SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Single));
    g.bonds
        .push(SceneBond::new(BondId(2), AtomId(2), AtomId(3), BondOrder::Single));
    g
}

fn build_bromobenzene_scene() -> SceneGraph {
    let mut g = SceneGraph::new("acs_journal_14_4pt");
    let r = 14.4_f64;
    for k in 0..6u64 {
        let ang = (k as f64) * std::f64::consts::FRAC_PI_3;
        let mut c = SceneAtom::new(AtomId(k + 1), "C", r * ang.cos(), r * ang.sin());
        c.implicit_h = if k == 0 { 0 } else { 1 };
        g.atoms.push(c);
    }
    let br = SceneAtom::new(AtomId(7), "Br", r * 2.0, 0.0);
    g.atoms.push(br);
    for k in 0..6u64 {
        let ord = if k % 2 == 0 {
            BondOrder::Double
        } else {
            BondOrder::Single
        };
        g.bonds.push(SceneBond::new(
            BondId(k + 1),
            AtomId(k + 1),
            AtomId((k + 1) % 6 + 1),
            ord,
        ));
    }
    g.bonds
        .push(SceneBond::new(BondId(7), AtomId(1), AtomId(7), BondOrder::Single));
    g
}

fn build_reaction_scene_for_stoich() -> SceneGraph {
    use chem_model::{ArrowId, ArrowKind, Point2D, RichText, SchemeArrow, TextAlign, TextBox, TextBoxId};

    let mut g = SceneGraph::new("acs_journal_14_4pt");
    // Left of arrow: ethanol (C2H6O, MW 46.07)
    let mut c1 = SceneAtom::new(AtomId(1), "C", 0.0, 0.0);
    c1.implicit_h = 3;
    let mut c2 = SceneAtom::new(AtomId(2), "C", 14.4, 0.0);
    c2.implicit_h = 2;
    let mut o3 = SceneAtom::new(AtomId(3), "O", 28.8, 0.0);
    o3.implicit_h = 1;
    g.atoms.extend([c1, c2, o3]);
    g.bonds
        .push(SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Single));
    g.bonds
        .push(SceneBond::new(BondId(2), AtomId(2), AtomId(3), BondOrder::Single));

    // Primary straight reaction arrow
    g.arrows.push(SchemeArrow {
        id: ArrowId(1),
        kind: ArrowKind::Straight,
        start: Point2D::new(60.0, 0.0),
        end: Point2D::new(130.0, 0.0),
        control: None,
        color: None,
        width_pt: None,
        fill_hex: None,
        above_label: Some(RichText::from_markup("PCC (1.5 equiv)")),
        below_label: Some(RichText::from_markup("CH_2Cl_2, rt")),
        above_offset_pt: 4.0,
        below_offset_pt: 4.0,
    });

    // Right of arrow: acetaldehyde (C2H4O, MW 44.05)
    let mut pc1 = SceneAtom::new(AtomId(4), "C", 160.0, 0.0);
    pc1.implicit_h = 3;
    let mut pc2 = SceneAtom::new(AtomId(5), "C", 174.4, 0.0);
    pc2.implicit_h = 1;
    let po3 = SceneAtom::new(AtomId(6), "O", 188.8, 0.0);
    g.atoms.extend([pc1, pc2, po3]);
    g.bonds
        .push(SceneBond::new(BondId(3), AtomId(4), AtomId(5), BondOrder::Single));
    g.bonds
        .push(SceneBond::new(BondId(4), AtomId(5), AtomId(6), BondOrder::Double));

    // Compound labels under each component
    g.text_boxes.push(TextBox {
        id: TextBoxId(1),
        pos: Point2D::new(14.4, -18.0),
        content: RichText::from_markup("Ethanol (1a)"),
        font_size_pt: 9.0,
        align: TextAlign::Center,
        bg_fill_hex: None,
        padding_pt: 0.0,
    });
    g.text_boxes.push(TextBox {
        id: TextBoxId(2),
        pos: Point2D::new(174.4, -18.0),
        content: RichText::from_markup("Acetaldehyde (2a)"),
        font_size_pt: 9.0,
        align: TextAlign::Center,
        bg_fill_hex: None,
        padding_pt: 0.0,
    });
    g
}

#[test]
fn v040_all_16_mcp_tools_registered_and_five_new_offline_engines_work_end_to_end() {
    let mut server = McpServer::new(ToolContext::new().with_scene(build_ethanol_scene()));

    // 1. Verify exact 16-tool registry via MCP `tools/list`
    let list_raw = server
        .handle_line(&json!({ "jsonrpc": "2.0", "id": 1, "method": "tools/list" }).to_string())
        .unwrap();
    let list_val: Value = serde_json::from_str(&list_raw).unwrap();
    let tools = list_val["result"]["tools"].as_array().unwrap();
    assert_eq!(tools.len(), 16, "BondSmith v0.4.0 must expose exactly 16 MCP tools");
    let names: Vec<&str> = tools
        .iter()
        .map(|t| t["name"].as_str().unwrap())
        .collect();
    for expected in [
        "analyze_molecule",
        "add_molecule_to_canvas",
        "build_reaction_scheme",
        "style_and_annotate_scene",
        "export_publication_figure",
        "process_bruker_1d_nmr",
        "check_nmr_structure_consistency",
        "draft_experimental_section",
        "inspect_study",
        "lookup_reagent",
        "validate_structure",
        "resolve_name_or_cas",
        "predict_nmr_shifts",
        "auto_assign_nmr",
        "compute_medchem_descriptors",
        "calculate_stoichiometry",
    ] {
        assert!(
            names.contains(&expected),
            "missing expected MCP tool `{expected}` in {names:?}"
        );
    }

    // 2. `resolve_name_or_cas`: CAS number, systematic IUPAC, and structure-to-name (active scene + smiles)
    let cas_reply = server
        .handle_line(
            &json!({
                "jsonrpc": "2.0",
                "id": 2,
                "method": "tools/call",
                "params": {
                    "name": "resolve_name_or_cas",
                    "arguments": { "query": "50-78-2", "limit": 5 }
                }
            })
            .to_string(),
        )
        .unwrap();
    let cas_res = mcp_tool_json(&serde_json::from_str(&cas_reply).unwrap());
    assert_eq!(cas_res["found"], true);
    assert_eq!(cas_res["source"], "curated_cas");
    assert_eq!(cas_res["cas"], "50-78-2");
    assert!(
        cas_res["canonical_name"]
            .as_str()
            .unwrap()
            .eq_ignore_ascii_case("aspirin")
    );
    assert!(cas_res["smiles"].as_str().unwrap().contains("C(=O)O"));
    assert!(!cas_res["alternatives"].as_array().unwrap().is_empty());

    let iupac_reply = server
        .handle_line(
            &json!({
                "jsonrpc": "2.0",
                "id": 3,
                "method": "tools/call",
                "params": {
                    "name": "resolve_name_or_cas",
                    "arguments": { "query": "2-chloropropanoic acid" }
                }
            })
            .to_string(),
        )
        .unwrap();
    let iupac_res = mcp_tool_json(&serde_json::from_str(&iupac_reply).unwrap());
    assert_eq!(iupac_res["found"], true);
    assert_eq!(iupac_res["source"], "systematic_iupac");
    assert!(iupac_res["smiles"].as_str().unwrap().contains("Cl"));

    // Structure-to-name from active scene fallback (ethanol)
    let active_name_reply = server
        .handle_line(
            &json!({
                "jsonrpc": "2.0",
                "id": 4,
                "method": "tools/call",
                "params": { "name": "resolve_name_or_cas", "arguments": {} }
            })
            .to_string(),
        )
        .unwrap();
    let active_name_res = mcp_tool_json(&serde_json::from_str(&active_name_reply).unwrap());
    assert_eq!(active_name_res["mode"], "structure_to_name");
    assert_eq!(active_name_res["found"], true);
    assert!(
        active_name_res["canonical_name"]
            .as_str()
            .unwrap()
            .eq_ignore_ascii_case("ethanol")
    );
    assert_eq!(active_name_res["cas"], "64-17-5");

    // Structure-to-name from explicit smiles
    let smi_name_reply = server
        .handle_line(
            &json!({
                "jsonrpc": "2.0",
                "id": 5,
                "method": "tools/call",
                "params": {
                    "name": "resolve_name_or_cas",
                    "arguments": { "smiles": "CC(=O)Oc1ccccc1C(=O)O" }
                }
            })
            .to_string(),
        )
        .unwrap();
    let smi_name_res = mcp_tool_json(&serde_json::from_str(&smi_name_reply).unwrap());
    assert_eq!(smi_name_res["found"], true);
    assert!(
        smi_name_res["canonical_name"]
            .as_str()
            .unwrap()
            .eq_ignore_ascii_case("aspirin")
    );

    // 3. `predict_nmr_shifts`: active scene fallback (ethanol), nucleus filtering ("1H", "13C", "both")
    let pred_both_reply = server
        .handle_line(
            &json!({
                "jsonrpc": "2.0",
                "id": 6,
                "method": "tools/call",
                "params": { "name": "predict_nmr_shifts", "arguments": { "nucleus": "both" } }
            })
            .to_string(),
        )
        .unwrap();
    let pred_both = mcp_tool_json(&serde_json::from_str(&pred_both_reply).unwrap());
    assert_eq!(pred_both["input_source"], "active_scene");
    assert_eq!(pred_both["nucleus"], "both");
    let grouped_h = pred_both["grouped_proton_signals"].as_array().unwrap();
    let carbon_s = pred_both["carbon_shifts"].as_array().unwrap();
    assert!(grouped_h.len() >= 2, "ethanol must predict CH2, CH3 (and OH) signals");
    assert_eq!(carbon_s.len(), 2, "ethanol has 2 carbons");
    // Ethanol CH2 should be ~3.5-3.9 ppm (quartet) and CH3 ~1.0-1.4 ppm (triplet)
    let has_ch2 = grouped_h.iter().any(|s| {
        let ppm = s["shift_ppm"].as_f64().unwrap();
        (3.2..=4.1).contains(&ppm) && s["multiplicity_hint"] == "q"
    });
    let has_ch3 = grouped_h.iter().any(|s| {
        let ppm = s["shift_ppm"].as_f64().unwrap();
        (0.9..=1.5).contains(&ppm) && s["multiplicity_hint"] == "t"
    });
    assert!(has_ch2, "expected ethanol CH2 quartet in {grouped_h:?}");
    assert!(has_ch3, "expected ethanol CH3 triplet in {grouped_h:?}");
    assert!(pred_both["confidence_summary"]["mean_1h_confidence"].as_f64().unwrap() > 0.5);

    let pred_c13_reply = server
        .handle_line(
            &json!({
                "jsonrpc": "2.0",
                "id": 7,
                "method": "tools/call",
                "params": {
                    "name": "predict_nmr_shifts",
                    "arguments": {
                        "scene_json": serde_json::to_value(build_ethanol_scene()).unwrap(),
                        "nucleus": "13C"
                    }
                }
            })
            .to_string(),
        )
        .unwrap();
    let pred_c13 = mcp_tool_json(&serde_json::from_str(&pred_c13_reply).unwrap());
    assert_eq!(pred_c13["nucleus"], "13C");
    assert!(pred_c13["proton_shifts"].as_array().unwrap().is_empty());
    assert_eq!(pred_c13["carbon_shifts"].as_array().unwrap().len(), 2);

    // 4. `auto_assign_nmr`: Hungarian optimal matching on ethanol 1H multiplets + unmatched warning
    let assign_reply = server
        .handle_line(
            &json!({
                "jsonrpc": "2.0",
                "id": 8,
                "method": "tools/call",
                "params": {
                    "name": "auto_assign_nmr",
                    "arguments": {
                        "nucleus": "1H",
                        "multiplets": [
                            { "ppm": 3.72, "multiplicity": "q", "integral": 2.0, "j_hz": [7.0] },
                            { "ppm": 1.24, "multiplicity": "t", "integral": 3.0, "j_hz": [7.0] },
                            { "ppm": 9.85, "multiplicity": "s", "integral": 1.0 }
                        ]
                    }
                }
            })
            .to_string(),
        )
        .unwrap();
    let assign_res = mcp_tool_json(&serde_json::from_str(&assign_reply).unwrap());
    assert_eq!(assign_res["method"], "hungarian_optimal_matching");
    assert_eq!(assign_res["nucleus"], "1H");
    let matches = assign_res["assignments"].as_array().unwrap();
    assert_eq!(matches.len(), 2, "CH2 and CH3 should match; spurious 9.85 ppm peak stays unmatched");
    // Verify CH2 (atom 2) matched 3.72 ppm and CH3 (atom 1) matched 1.24 ppm
    let m_ch2 = matches
        .iter()
        .find(|m| m["atom_ids"].as_array().unwrap().contains(&json!(2)))
        .expect("CH2 atom 2 assigned");
    assert!((m_ch2["experimental_ppm"].as_f64().unwrap() - 3.72).abs() < 1e-3);
    assert!(m_ch2["delta_ppm"].as_f64().unwrap().abs() < 0.6);
    assert!(m_ch2["confidence"].as_f64().unwrap() > 0.6);
    assert_eq!(m_ch2["score"], m_ch2["confidence"]);
    let m_ch3 = matches
        .iter()
        .find(|m| m["atom_ids"].as_array().unwrap().contains(&json!(1)))
        .expect("CH3 atom 1 assigned");
    assert!((m_ch3["experimental_ppm"].as_f64().unwrap() - 1.24).abs() < 1e-3);
    assert!(
        assign_res["unmatched_multiplet_indices"]
            .as_array()
            .unwrap()
            .contains(&json!(2)),
        "spurious 9.85 ppm multiplet must be reported as unmatched"
    );
    assert!(
        !assign_res["unmatched_warnings"].as_array().unwrap().is_empty(),
        "must emit unmatched warning for 9.85 ppm peak"
    );

    // 5. `compute_medchem_descriptors`: pure-Rust `scene_json` (bromobenzene) + M+2 Br isotope pattern
    let medchem_reply = server
        .handle_line(
            &json!({
                "jsonrpc": "2.0",
                "id": 9,
                "method": "tools/call",
                "params": {
                    "name": "compute_medchem_descriptors",
                    "arguments": {
                        "scene_json": serde_json::to_value(build_bromobenzene_scene()).unwrap(),
                        "adduct": "M+H",
                        "resolution": 20000.0
                    }
                }
            })
            .to_string(),
        )
        .unwrap();
    let med = mcp_tool_json(&serde_json::from_str(&medchem_reply).unwrap());
    assert_eq!(med["formula"], "C6H5Br");
    assert_eq!(med["lipinski_pass"], true);
    assert_eq!(med["veber_pass"], true);
    assert_eq!(med["aromatic_ring_count"], 1);
    assert!(med["clogp"].as_f64().unwrap() > 2.0);
    assert!(med["qed"].as_f64().unwrap() > 0.3);
    let iso = &med["isotope_pattern"];
    assert_eq!(iso["adduct"], "[M+H]+");
    let iso_peaks = iso["peaks"].as_array().unwrap();
    assert!(iso_peaks.len() >= 3);
    // Bromine signature: M+2 (nominal_shift == 2) intensity ~97% of M (79Br/81Br)
    let m_plus_2 = iso_peaks
        .iter()
        .find(|p| p["nominal_shift"] == 2)
        .expect("bromobenzene must have prominent M+2 peak");
    assert!(
        m_plus_2["relative_intensity"].as_f64().unwrap() > 90.0,
        "expected ~97% M+2 peak for Br, got {m_plus_2}"
    );
    assert!(!iso["profile_mz"].as_array().unwrap().is_empty());

    // 6. `calculate_stoichiometry`: both SceneGraph extraction and explicit rows
    let rxn_scene = build_reaction_scene_for_stoich();
    let stoich_scene_reply = server
        .handle_line(
            &json!({
                "jsonrpc": "2.0",
                "id": 10,
                "method": "tools/call",
                "params": {
                    "name": "calculate_stoichiometry",
                    "arguments": {
                        "scene_json": serde_json::to_value(&rxn_scene).unwrap(),
                        "scale_mmol": 2.0,
                        "isolated_mg": 70.48
                    }
                }
            })
            .to_string(),
        )
        .unwrap();
    let stoich_scene = mcp_tool_json(&serde_json::from_str(&stoich_scene_reply).unwrap());
    assert_eq!(stoich_scene["input_source"], "scene_json");
    assert_eq!(stoich_scene["scale_mmol"], 2.0);
    let srows = stoich_scene["rows"].as_array().unwrap();
    assert_eq!(srows.len(), 2);
    assert_eq!(srows[0]["role"], "reactant");
    assert_eq!(srows[0]["formula"], "C2H6O");
    assert_eq!(srows[0]["is_limiting"], true);
    assert!((srows[0]["mass_mg"].as_f64().unwrap() - 92.14).abs() < 0.2);
    assert_eq!(srows[1]["role"], "product");
    assert_eq!(srows[1]["formula"], "C2H4O");
    assert!((srows[1]["theoretical_mass_mg"].as_f64().unwrap() - 88.10).abs() < 0.2);
    assert!((srows[1]["yield_pct"].as_f64().unwrap() - 80.0).abs() < 0.5);
    assert!(!stoich_scene["arrow_conditions"].as_array().unwrap().is_empty());
    assert!(stoich_scene["markdown"].as_str().unwrap().contains("C2H6O"));
    assert!(stoich_scene["csv"].as_str().unwrap().contains("C2H4O"));

    // Explicit rows with density & molarity
    let stoich_rows_reply = server
        .handle_line(
            &json!({
                "jsonrpc": "2.0",
                "id": 11,
                "method": "tools/call",
                "params": {
                    "name": "calculate_stoichiometry",
                    "arguments": {
                        "scale_mmol": 1.0,
                        "isolated_mg": 150.0,
                        "rows": [
                            { "name": "PhBr", "role": "reactant", "formula": "C6H5Br", "mw": 157.01, "equivalents": 1.0, "density_g_ml": 1.495, "is_limiting": true },
                            { "name": "PhB(OH)2", "role": "reagent", "formula": "C6H7BO2", "mw": 121.93, "equivalents": 1.2 },
                            { "name": "Biphenyl", "role": "product", "formula": "C12H10", "mw": 154.21, "equivalents": 1.0 }
                        ]
                    }
                }
            })
            .to_string(),
        )
        .unwrap();
    let stoich_rows = mcp_tool_json(&serde_json::from_str(&stoich_rows_reply).unwrap());
    assert_eq!(stoich_rows["input_source"], "rows");
    assert_eq!(stoich_rows["rows"].as_array().unwrap().len(), 3);
    assert!(stoich_rows["rows"][0]["volume_ul"].as_f64().unwrap() > 100.0);
    assert!((stoich_rows["rows"][2]["yield_pct"].as_f64().unwrap() - 97.27).abs() < 0.2);

    // 7. RDKit-backed SMILES paths for predict_nmr_shifts, compute_medchem_descriptors, and Bruker auto_assign_nmr
    if require_rdkit_or_skip() {
        let smi_med_reply = server
            .handle_line(
                &json!({
                    "jsonrpc": "2.0",
                    "id": 12,
                    "method": "tools/call",
                    "params": {
                        "name": "compute_medchem_descriptors",
                        "arguments": {
                            "smiles": "CC(=O)Oc1ccccc1C(=O)O",
                            "adduct": "M-H"
                        }
                    }
                })
                .to_string(),
            )
            .unwrap();
        let smi_med = mcp_tool_json(&serde_json::from_str(&smi_med_reply).unwrap());
        assert_eq!(smi_med["formula"], "C9H8O4");
        assert_eq!(smi_med["lipinski_pass"], true);
        assert_eq!(smi_med["veber_pass"], true);
        assert!((smi_med["tpsa"].as_f64().unwrap() - 63.6).abs() < 1.0);
        assert!(!smi_med["pka_estimates"].as_array().unwrap().is_empty());
        assert_eq!(smi_med["isotope_pattern"]["adduct"], "[M-H]-");
        assert!((smi_med["isotope_pattern"]["monoisotopic_mz"].as_f64().unwrap() - 179.0350).abs() < 0.01);

        let smi_nmr_reply = server
            .handle_line(
                &json!({
                    "jsonrpc": "2.0",
                    "id": 13,
                    "method": "tools/call",
                    "params": {
                        "name": "predict_nmr_shifts",
                        "arguments": {
                            "smiles": "CC(=O)Oc1ccccc1C(=O)O",
                            "nucleus": "both"
                        }
                    }
                })
                .to_string(),
            )
            .unwrap();
        let smi_nmr = mcp_tool_json(&serde_json::from_str(&smi_nmr_reply).unwrap());
        assert_eq!(smi_nmr["input_source"], "smiles");
        assert_eq!(smi_nmr["carbon_shifts"].as_array().unwrap().len(), 9);

        // Real BMRB Bruker 1D folder with auto_assign_nmr
        let bmrb_1h = workspace_root().join("tests/oracle/fixtures/bmrb/bmse000427_1H");
        if bmrb_1h.is_dir() {
            let bruker_assign_reply = server
                .handle_line(
                    &json!({
                        "jsonrpc": "2.0",
                        "id": 14,
                        "method": "tools/call",
                        "params": {
                            "name": "auto_assign_nmr",
                            "arguments": {
                                "smiles": "CC(C)C[C@H](N)C(=O)O",
                                "bruker_path": bmrb_1h.to_string_lossy()
                            }
                        }
                    })
                    .to_string(),
                )
                .unwrap();
            let ba_val: Value = serde_json::from_str(&bruker_assign_reply).unwrap();
            assert_eq!(ba_val["result"]["isError"], false);
            let ba = mcp_tool_json(&ba_val);
            assert_eq!(ba["experimental_source"], "bruker_path");
            assert_eq!(ba["nucleus"], "1H");
            assert!(ba["experimental_multiplet_count"].as_u64().unwrap() > 0);
        }
    }
}

#[test]
fn export_publication_figure_supports_all_six_chemical_interchange_formats_with_path_guards() {
    let dir = temp_dir("chem-export-interop");
    let allowed = dir.join("exports");
    fs::create_dir_all(&allowed).unwrap();

    // No FigureExporter attached! Chemical interchange formats must work purely offline.
    let mut ctx = ToolContext::new()
        .with_scene(build_ethanol_scene())
        .with_allowed_export_dir(allowed.clone());
    let engine = ToolEngine::new();

    let formats: [(&str, &str, &str); 6] = [
        ("cdx", "ethanol.cdx", "VjCD0100"),
        ("cdxml", "ethanol.cdxml", "<CDXML"),
        ("mol_v2000", "ethanol_v2.mol", "V2000"),
        ("mol_v3000", "ethanol_v3.mol", "V3000"),
        ("sdf", "ethanol.sdf", "$$$$"),
        ("xyz", "ethanol.xyz", "Ethanol 3D"),
    ];

    for (fmt, filename, marker) in formats {
        let out_path = allowed.join(filename);
        let out = engine
            .execute(
                "export_publication_figure",
                json!({
                    "format": fmt,
                    "title": "Ethanol 3D",
                    "output_path": out_path.to_string_lossy()
                }),
                &mut ctx,
            )
            .unwrap_or_else(|e| panic!("export format `{fmt}` failed: {e}"));
        assert!(out_path.is_file(), "expected output file for `{fmt}`");
        let bytes = fs::read(&out_path).unwrap();
        assert!(!bytes.is_empty());
        assert_eq!(out.result["byte_length"].as_u64().unwrap(), bytes.len() as u64);

        if fmt == "cdx" {
            assert!(
                bytes.starts_with(marker.as_bytes()),
                "CDX must start with VjCD0100 magic"
            );
            assert!(out.result.get("content_text").is_none());
        } else {
            let text = String::from_utf8(bytes).unwrap();
            assert!(
                text.contains(marker),
                "exported `{fmt}` content missing marker `{marker}`: {text}"
            );
            assert!(
                out.result["content_text"]
                    .as_str()
                    .unwrap()
                    .contains(marker)
            );
        }

        // Overwrite guard must still refuse overwriting an existing chemical export without overwrite: true
        let dup_err = engine
            .execute(
                "export_publication_figure",
                json!({
                    "format": fmt,
                    "output_path": out_path.to_string_lossy()
                }),
                &mut ctx,
            )
            .expect_err("must refuse overwriting existing file without overwrite: true");
        assert!(dup_err.to_string().contains("overwrite"));
    }

    // Extension mismatch guard must still apply to chemical formats
    let bad_ext = allowed.join("wrong.txt");
    assert!(
        engine
            .execute(
                "export_publication_figure",
                json!({ "format": "cdxml", "output_path": bad_ext.to_string_lossy() }),
                &mut ctx,
            )
            .is_err()
    );

    // Sandbox traversal guard must still apply to chemical formats
    let outside = dir.join("escape.mol");
    assert!(
        engine
            .execute(
                "export_publication_figure",
                json!({ "format": "mol_v3000", "output_path": outside.to_string_lossy() }),
                &mut ctx,
            )
            .is_err()
    );

    // Symlink refusal guard must still apply to chemical formats
    #[cfg(unix)]
    {
        use std::os::unix::fs::symlink;
        let target = dir.join("symlink_target.xyz");
        fs::write(&target, "sentinel").unwrap();
        let link = allowed.join("sneaky.xyz");
        symlink(&target, &link).unwrap();
        let err = engine
            .execute(
                "export_publication_figure",
                json!({ "format": "xyz", "output_path": link.to_string_lossy(), "overwrite": true }),
                &mut ctx,
            )
            .expect_err("must refuse symlink export");
        assert!(err.to_string().contains("symlink"));
    }

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn w3_bounds_guards_dfs_dos_cap_and_schema_parity() {
    use bondsmith_ai::AiError;
    use chem_model::import::{MAX_IMPORT_ATOMS, MAX_IMPORT_BONDS};
    use std::time::{Duration, Instant};

    let engine = ToolEngine::new();
    let mut ctx = ToolContext::new().with_scene(build_ethanol_scene());

    // 1. P1-6, P1-7, P2-2: MCP JSON schema parity checks
    let specs = engine.tool_specs();
    let find_spec = |name: &str| {
        specs
            .iter()
            .find(|s| s.name == name)
            .unwrap_or_else(|| panic!("missing tool spec `{name}`"))
    };

    let medchem_schema = &find_spec("compute_medchem_descriptors").input_schema;
    let adduct_enum: Vec<&str> = medchem_schema["properties"]["adduct"]["enum"]
        .as_array()
        .expect("adduct enum")
        .iter()
        .filter_map(Value::as_str)
        .collect();
    assert_eq!(
        adduct_enum,
        vec!["M+H", "M+Na", "M-H", "M+Cl", "M+K", "M+2H", "Neutral"]
    );
    assert_eq!(
        medchem_schema["properties"]["resolution"]["minimum"].as_f64(),
        Some(100.0)
    );
    assert_eq!(
        medchem_schema["properties"]["resolution"]["maximum"].as_f64(),
        Some(1_000_000.0)
    );

    let stoich_schema = &find_spec("calculate_stoichiometry").input_schema;
    let role_enum: Vec<&str> = stoich_schema["properties"]["rows"]["items"]["properties"]["role"]
        ["enum"]
        .as_array()
        .expect("role enum")
        .iter()
        .filter_map(Value::as_str)
        .collect();
    assert_eq!(
        role_enum,
        vec!["reactant", "reagent", "catalyst", "base", "solvent", "product"]
    );
    assert_eq!(
        stoich_schema["properties"]["rows"]["items"]["properties"]["smiles"]["type"].as_str(),
        Some("string")
    );

    let assign_schema = &find_spec("auto_assign_nmr").input_schema;
    let mult_props = &assign_schema["properties"]["multiplets"]["items"]["properties"];
    assert_eq!(mult_props["ppm_high"]["type"].as_str(), Some("number"));
    assert_eq!(mult_props["ppm_low"]["type"].as_str(), Some("number"));

    // Runtime resolution clamping in `compute_medchem_descriptors`
    let low_res = engine
        .execute(
            "compute_medchem_descriptors",
            json!({ "adduct": "M+K", "resolution": 1.0 }),
            &mut ctx,
        )
        .expect("low resolution should clamp to 100.0");
    assert_eq!(low_res.result["resolution"].as_f64(), Some(100.0));

    let high_res = engine
        .execute(
            "compute_medchem_descriptors",
            json!({ "adduct": "Neutral", "resolution": 50_000_000.0 }),
            &mut ctx,
        )
        .expect("high resolution should clamp to 1_000_000.0");
    assert_eq!(high_res.result["resolution"].as_f64(), Some(1_000_000.0));

    // 2. P1-4: Bounded allocation & CPU DoS caps
    let too_many_multiplets: Vec<f64> = (0..513).map(|i| 1.0 + i as f64 * 0.01).collect();
    let mult_err = engine
        .execute(
            "auto_assign_nmr",
            json!({ "multiplets": too_many_multiplets }),
            &mut ctx,
        )
        .expect_err("multiplets > 512 must be rejected");
    assert!(matches!(mult_err, AiError::InvalidArgs { .. }), "got {mult_err:?}");

    let too_many_rows: Vec<Value> = (0..257)
        .map(|i| json!({ "name": format!("R{i}"), "role": "reagent", "mw": 100.0, "equivalents": 1.0 }))
        .collect();
    let stoich_err = engine
        .execute("calculate_stoichiometry", json!({ "rows": too_many_rows }), &mut ctx)
        .expect_err("rows > 256 must be rejected");
    assert!(matches!(stoich_err, AiError::InvalidArgs { .. }), "got {stoich_err:?}");

    let too_many_peaks: Vec<f64> = (0..2_049).map(|i| 0.5 + i as f64 * 0.004).collect();
    let peaks_err = engine
        .execute(
            "check_nmr_structure_consistency",
            json!({ "nucleus": "1H", "peaks": too_many_peaks }),
            &mut ctx,
        )
        .expect_err("peaks > 2048 must be rejected");
    assert!(matches!(peaks_err, AiError::InvalidArgs { .. }), "got {peaks_err:?}");

    let huge_atoms_scene = json!({
        "style_id": "acs_journal_14_4pt",
        "atoms": (1..=(MAX_IMPORT_ATOMS + 1)).map(|i| json!({
            "id": format!("A{i}"),
            "element": "C",
            "x": 0.0,
            "y": 0.0
        })).collect::<Vec<_>>(),
        "bonds": []
    });
    let atoms_err = engine
        .execute(
            "compute_medchem_descriptors",
            json!({ "scene_json": huge_atoms_scene }),
            &mut ctx,
        )
        .expect_err("scene with > MAX_IMPORT_ATOMS must be rejected");
    assert!(matches!(atoms_err, AiError::InvalidArgs { .. }), "got {atoms_err:?}");

    let huge_bonds_scene = json!({
        "style_id": "acs_journal_14_4pt",
        "atoms": [
            { "id": "A1", "element": "C", "x": 0.0, "y": 0.0 },
            { "id": "A2", "element": "C", "x": 14.4, "y": 0.0 }
        ],
        "bonds": (1..=(MAX_IMPORT_BONDS + 1)).map(|i| json!({
            "id": format!("B{i}"),
            "begin": "A1",
            "end": "A2",
            "order": "single"
        })).collect::<Vec<_>>()
    });
    let bonds_err = engine
        .execute(
            "compute_medchem_descriptors",
            json!({ "scene_json": huge_bonds_scene }),
            &mut ctx,
        )
        .expect_err("scene with > MAX_IMPORT_BONDS must be rejected");
    assert!(matches!(bonds_err, AiError::InvalidArgs { .. }), "got {bonds_err:?}");

    // 3. P1-3: DFS DoS guard in `scene_to_descriptor_graph`
    // Dense complete graph K_40 of carbons with alternating double/single bonds would explode
    // combinatorially without MAX_DFS_STEPS.
    let mut dense = SceneGraph::new("acs_journal_14_4pt");
    for i in 1..=40u64 {
        dense
            .atoms
            .push(SceneAtom::new(AtomId(i), "C", (i as f64) * 10.0, 0.0));
    }
    let mut bid = 1u64;
    for i in 1..=40u64 {
        for j in (i + 1)..=40u64 {
            let order = if (i + j) % 2 == 0 {
                BondOrder::Double
            } else {
                BondOrder::Single
            };
            dense
                .bonds
                .push(SceneBond::new(BondId(bid), AtomId(i), AtomId(j), order));
            bid += 1;
        }
    }
    let started_dense = Instant::now();
    let dense_out = engine
        .execute(
            "compute_medchem_descriptors",
            json!({ "scene_json": dense }),
            &mut ctx,
        )
        .expect("dense synthetic graph must terminate under DFS budget");
    assert!(
        started_dense.elapsed() < Duration::from_secs(3),
        "dense graph descriptor computation exceeded DFS budget window: {:?}",
        started_dense.elapsed()
    );
    assert_eq!(dense_out.result["heavy_atom_count"].as_u64(), Some(40));

    // > 2_000 atoms skips Kekulé aromatic ring perception completely.
    let mut large_scene = SceneGraph::new("acs_journal_14_4pt");
    for i in 1..=2_050u64 {
        large_scene
            .atoms
            .push(SceneAtom::new(AtomId(i), "C", (i as f64) * 14.4, 0.0));
    }
    for i in 1..2_050u64 {
        large_scene.bonds.push(SceneBond::new(
            BondId(i),
            AtomId(i),
            AtomId(i + 1),
            BondOrder::Single,
        ));
    }
    // Add one hypervalent bond so RDKit falls back to `scene_to_descriptor_graph`.
    for k in 1..=6u64 {
        large_scene.bonds.push(SceneBond::new(
            BondId(3_000 + k),
            AtomId(1),
            AtomId(10 + k),
            BondOrder::Double,
        ));
    }
    let started_large = Instant::now();
    let large_out = engine
        .execute(
            "compute_medchem_descriptors",
            json!({ "scene_json": large_scene }),
            &mut ctx,
        )
        .expect(">2000 atom graph must succeed without aromatic DFS");
    assert!(
        started_large.elapsed() < Duration::from_secs(5),
        "large graph descriptor computation took too long: {:?}",
        started_large.elapsed()
    );
    assert_eq!(large_out.result["heavy_atom_count"].as_u64(), Some(2_050));
}

#[cfg(unix)]
#[test]
fn w3_export_figure_symlink_safe_atomic_overwrite_and_parent_symlink_refusal() {
    use std::os::unix::fs::symlink;

    let dir = temp_dir("w3-export-atomic");
    let real_target_dir = dir.join("real_dir");
    fs::create_dir_all(&real_target_dir).unwrap();

    let engine = ToolEngine::new();
    let mut ctx = ToolContext::new()
        .with_scene(build_ethanol_scene())
        .with_exporter(Arc::new(MockSvgExporter));
    assert!(ctx.allowed_export_dir.is_none());

    // 1. Atomic overwrite of a regular file succeeds cleanly under temp_dir (macOS /var symlink allowed)
    let normal_out = real_target_dir.join("ethanol.svg");
    fs::write(&normal_out, "OLD-CONTENT").unwrap();
    engine
        .execute(
            "export_publication_figure",
            json!({
                "format": "svg",
                "output_path": normal_out.to_string_lossy(),
                "overwrite": true
            }),
            &mut ctx,
        )
        .expect("atomic overwrite of regular file must succeed");
    let updated = fs::read_to_string(&normal_out).unwrap();
    assert!(updated.contains("<svg"), "expected SVG content, got: {updated}");
    // Verify no lingering sibling temp files remain
    let leftovers: Vec<_> = fs::read_dir(&real_target_dir)
        .unwrap()
        .filter_map(Result::ok)
        .filter(|e| e.file_name().to_string_lossy().contains("bondsmith-tmp"))
        .collect();
    assert!(leftovers.is_empty(), "leftover temp files found: {leftovers:?}");

    // 2. User-owned parent symlink MUST be refused even with overwrite: true and allowed_export_dir: None
    let parent_link = dir.join("user_parent_symlink");
    symlink(&real_target_dir, &parent_link).unwrap();
    let via_parent_link = parent_link.join("sneaky_parent.svg");
    for overwrite in [false, true] {
        let err = engine
            .execute(
                "export_publication_figure",
                json!({
                    "format": "svg",
                    "output_path": via_parent_link.to_string_lossy(),
                    "overwrite": overwrite
                }),
                &mut ctx,
            )
            .expect_err("user-owned parent symlink must be refused");
        assert!(
            err.to_string().contains("symlink"),
            "expected symlink error, got: {err}"
        );
    }
    assert!(
        !real_target_dir.join("sneaky_parent.svg").exists(),
        "must not write through user-owned parent symlink"
    );

    // 3. Leaf symlink (live & dangling) MUST be refused with overwrite: true
    let victim = real_target_dir.join("victim.svg");
    fs::write(&victim, "KEEP-ME").unwrap();
    let leaf_link = real_target_dir.join("leaf_link.svg");
    symlink(&victim, &leaf_link).unwrap();
    let err = engine
        .execute(
            "export_publication_figure",
            json!({
                "format": "svg",
                "output_path": leaf_link.to_string_lossy(),
                "overwrite": true
            }),
            &mut ctx,
        )
        .expect_err("leaf symlink must be refused on overwrite");
    assert!(err.to_string().contains("symlink"), "got: {err}");
    assert_eq!(fs::read_to_string(&victim).unwrap(), "KEEP-ME");

    let _ = fs::remove_dir_all(&dir);
}

// ============================================================================
// Phase 0 BS-W1 Regression Tests: P0-BS-1, P0-BS-3, P0-BS-4, and OSI v2
// ============================================================================

fn copy_dir_recursive(src: &Path, dst: &Path) {
    fs::create_dir_all(dst).expect("create dst dir");
    for entry in fs::read_dir(src).expect("read src dir") {
        let entry = entry.expect("dir entry");
        let ty = entry.file_type().expect("file type");
        let dst_path = dst.join(entry.file_name());
        if ty.is_dir() {
            copy_dir_recursive(&entry.path(), &dst_path);
        } else {
            fs::copy(entry.path(), &dst_path).expect("copy file");
        }
    }
}

#[test]
fn p0_bs_1_mcp_workspace_root_blocks_outside_reads_writes_and_symlinks() {
    use bondsmith_ai::{
        PrivacyTier, default_osi_vault_root, validate_path_within_workspace,
    };

    // default_osi_vault_root returns a non-empty path ending in something concrete.
    assert!(!default_osi_vault_root().as_os_str().is_empty());

    let base = temp_dir("p0-bs-1");
    let vault = base.join("vault");
    let outside = base.join("outside");
    fs::create_dir_all(&vault).unwrap();
    fs::create_dir_all(&outside).unwrap();

    // Create a valid single-compound .chemz both inside and outside the vault.
    let mut g = SceneGraph::new("acs_journal_14_4pt");
    g.atoms.push(SceneAtom::new(AtomId(1), "C", 0.0, 0.0));
    g.atoms.push(SceneAtom::new(AtomId(2), "O", 14.4, 0.0));
    g.bonds
        .push(SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Double));
    let mut study = Study::new("Vault Study");
    study.insert_compound(Compound::new("cmpd_1", "1a", g.clone()));
    let inside_chemz = vault.join("inside.chemz");
    let outside_chemz = outside.join("outside.chemz");
    save_chemz(&study, &inside_chemz).unwrap();
    save_chemz(&study, &outside_chemz).unwrap();

    // Copy real BMRB 1H fixture inside and outside the vault.
    let bmrb_src = workspace_root().join("tests/oracle/fixtures/bmrb/bmse000427_1H");
    let inside_nmr = vault.join("nmr_in");
    let outside_nmr = outside.join("nmr_out");
    copy_dir_recursive(&bmrb_src, &inside_nmr);
    copy_dir_recursive(&bmrb_src, &outside_nmr);

    // Direct validate_path_within_workspace checks
    assert!(validate_path_within_workspace(&vault, &inside_chemz, true).is_ok());
    let err_out = validate_path_within_workspace(&vault, &outside_chemz, true)
        .expect_err("outside path must be rejected");
    assert!(err_out.to_string().contains("PATH_TRAVERSAL"), "got: {err_out}");
    let err_dotdot = validate_path_within_workspace(&vault, Path::new("../outside/outside.chemz"), true)
        .expect_err("relative .. traversal must be rejected");
    assert!(err_dotdot.to_string().contains("PATH_TRAVERSAL"), "got: {err_dotdot}");

    let engine = ToolEngine::new();
    let mut ctx = ToolContext::new()
        .with_scene(g)
        .with_exporter(Arc::new(MockSvgExporter))
        .with_workspace_root(vault.clone())
        .with_privacy_tier(PrivacyTier::SummaryOnly);

    // 1. inspect_study: outside blocked, inside succeeds
    let err = engine
        .execute("inspect_study", json!({ "path": outside_chemz.to_string_lossy() }), &mut ctx)
        .expect_err("inspect_study outside vault must fail");
    assert!(err.to_string().contains("PATH_TRAVERSAL"), "got: {err}");
    let ok = engine
        .execute("inspect_study", json!({ "path": inside_chemz.to_string_lossy() }), &mut ctx)
        .expect("inspect_study inside vault must succeed");
    assert_eq!(ok.result["title"], "Vault Study");

    // 2. export_publication_figure: outside output_path AND outside study_path both blocked
    let outside_svg = outside.join("leak.svg");
    let err = engine
        .execute(
            "export_publication_figure",
            json!({ "format": "svg", "output_path": outside_svg.to_string_lossy() }),
            &mut ctx,
        )
        .expect_err("export outside vault must fail");
    assert!(err.to_string().contains("PATH_TRAVERSAL"), "got: {err}");
    assert!(!outside_svg.exists());

    let err = engine
        .execute(
            "export_publication_figure",
            json!({ "format": "svg", "study_path": outside_chemz.to_string_lossy() }),
            &mut ctx,
        )
        .expect_err("export reading study_path outside vault must fail");
    assert!(err.to_string().contains("PATH_TRAVERSAL"), "got: {err}");

    let inside_svg = vault.join("ok.svg");
    engine
        .execute(
            "export_publication_figure",
            json!({
                "format": "svg",
                "study_path": inside_chemz.to_string_lossy(),
                "output_path": inside_svg.to_string_lossy()
            }),
            &mut ctx,
        )
        .expect("export inside vault must succeed");
    assert!(inside_svg.is_file());

    // 3. process_bruker_1d_nmr, check_nmr_structure_consistency, auto_assign_nmr, draft_experimental_section
    let err = engine
        .execute(
            "process_bruker_1d_nmr",
            json!({ "bruker_path": outside_nmr.to_string_lossy() }),
            &mut ctx,
        )
        .expect_err("process_bruker_1d_nmr outside vault must fail");
    assert!(err.to_string().contains("PATH_TRAVERSAL"), "got: {err}");
    engine
        .execute(
            "process_bruker_1d_nmr",
            json!({ "bruker_path": inside_nmr.to_string_lossy() }),
            &mut ctx,
        )
        .expect("process_bruker_1d_nmr inside vault must succeed");

    if require_rdkit_or_skip() {
        let err = engine
            .execute(
                "check_nmr_structure_consistency",
                json!({ "smiles": "CCO", "bruker_path": outside_nmr.to_string_lossy() }),
                &mut ctx,
            )
            .expect_err("check_nmr_structure_consistency outside vault must fail");
        assert!(err.to_string().contains("PATH_TRAVERSAL"), "got: {err}");

        let err = engine
            .execute(
                "auto_assign_nmr",
                json!({ "smiles": "CCO", "bruker_path": outside_nmr.to_string_lossy() }),
                &mut ctx,
            )
            .expect_err("auto_assign_nmr outside vault must fail");
        assert!(err.to_string().contains("PATH_TRAVERSAL"), "got: {err}");

        let err = engine
            .execute(
                "draft_experimental_section",
                json!({
                    "smiles": "CCO",
                    "compound_name": "Ethanol",
                    "bruker_path": outside_nmr.to_string_lossy()
                }),
                &mut ctx,
            )
            .expect_err("draft_experimental_section outside vault must fail");
        assert!(err.to_string().contains("PATH_TRAVERSAL"), "got: {err}");
    }

    // 4. Symlink escapes (both leaf & parent directory) blocked with PATH_TRAVERSAL
    #[cfg(unix)]
    {
        use std::os::unix::fs::symlink;
        let link_study = vault.join("sneaky.chemz");
        symlink(&outside_chemz, &link_study).unwrap();
        let err = engine
            .execute("inspect_study", json!({ "path": link_study.to_string_lossy() }), &mut ctx)
            .expect_err("leaf symlink escaping vault must be rejected");
        assert!(err.to_string().contains("PATH_TRAVERSAL"), "got: {err}");

        let link_dir = vault.join("sneaky_dir");
        symlink(&outside, &link_dir).unwrap();
        let err = engine
            .execute(
                "process_bruker_1d_nmr",
                json!({ "bruker_path": link_dir.join("nmr_out").to_string_lossy() }),
                &mut ctx,
            )
            .expect_err("parent dir symlink escaping vault must be rejected");
        assert!(err.to_string().contains("PATH_TRAVERSAL"), "got: {err}");

        let err = engine
            .execute(
                "export_publication_figure",
                json!({ "format": "svg", "output_path": link_dir.join("escaped.svg").to_string_lossy() }),
                &mut ctx,
            )
            .expect_err("export through parent dir symlink escaping vault must be rejected");
        assert!(err.to_string().contains("PATH_TRAVERSAL"), "got: {err}");
    }

    // 5. Compiled `bondsmith-mcp --workspace-root <vault> --privacy summary_only` enforces root!
    let bin = env!("CARGO_BIN_EXE_bondsmith-mcp");
    let mut child = Command::new(bin)
        .arg("--workspace-root")
        .arg(&vault)
        .arg("--privacy")
        .arg("summary_only")
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .expect("spawn bondsmith-mcp");
    {
        let stdin = child.stdin.as_mut().unwrap();
        writeln!(
            stdin,
            "{}",
            json!({ "jsonrpc": "2.0", "id": 1, "method": "tools/call", "params": { "name": "inspect_study", "arguments": { "path": outside_chemz.to_string_lossy() } } })
        ).unwrap();
        writeln!(
            stdin,
            "{}",
            json!({ "jsonrpc": "2.0", "id": 2, "method": "tools/call", "params": { "name": "inspect_study", "arguments": { "path": inside_chemz.to_string_lossy() } } })
        ).unwrap();
    }
    let out = child.wait_with_output().expect("wait bondsmith-mcp");
    assert!(out.status.success(), "stderr: {}", String::from_utf8_lossy(&out.stderr));
    let lines: Vec<Value> = String::from_utf8(out.stdout)
        .unwrap()
        .lines()
        .map(|l| serde_json::from_str(l).expect("pure JSON-RPC line"))
        .collect();
    assert_eq!(lines.len(), 2);
    assert_eq!(lines[0]["result"]["isError"], true);
    assert!(lines[0]["result"]["content"][0]["text"].as_str().unwrap().contains("PATH_TRAVERSAL"));
    assert_eq!(lines[1]["result"]["isError"], false);
    let inside_meta = mcp_tool_json(&lines[1]);
    assert_eq!(inside_meta["title"], "Vault Study");
    assert_eq!(inside_meta["source"], "inside.chemz");

    let _ = fs::remove_dir_all(&base);
}

#[test]
fn p0_bs_3_multi_compound_study_refuses_implicit_first_compound_and_unifies_nmr_policy() {
    use bondsmith_ai::{DEFAULT_NMR_MAX_PEAKS, LiveNmrSnapshot};

    assert_eq!(DEFAULT_NMR_MAX_PEAKS, 50);

    let dir = temp_dir("p0-bs-3");
    let multi_chemz = dir.join("multi.chemz");
    let single_chemz = dir.join("single.chemz");

    let mut g1 = SceneGraph::new("acs_journal_14_4pt");
    g1.atoms.push(SceneAtom::new(AtomId(1), "C", 0.0, 0.0));
    let mut g2 = SceneGraph::new("acs_journal_14_4pt");
    g2.atoms.push(SceneAtom::new(AtomId(1), "C", 0.0, 0.0));
    g2.atoms.push(SceneAtom::new(AtomId(2), "N", 14.4, 0.0));
    g2.atoms.push(SceneAtom::new(AtomId(3), "O", 28.8, 0.0));

    let mut multi_study = Study::new("Multi Compound Study");
    multi_study.insert_compound(Compound::new("cmpd_alpha", "1a", g1.clone()));
    multi_study.insert_compound(Compound::new("cmpd_beta", "1b", g2));
    save_chemz(&multi_study, &multi_chemz).unwrap();

    let mut single_study = Study::new("Single Compound Study");
    single_study.insert_compound(Compound::new("cmpd_only", "1a", g1));
    save_chemz(&single_study, &single_chemz).unwrap();

    let engine = ToolEngine::new();
    let mut ctx = ToolContext::new().with_exporter(Arc::new(MockSvgExporter));

    // 1. Multi-compound study without `compound_id` MUST refuse and list available compound IDs
    let err = engine
        .execute(
            "export_publication_figure",
            json!({ "format": "svg", "study_path": multi_chemz.to_string_lossy() }),
            &mut ctx,
        )
        .expect_err("multi-compound study must refuse implicit first compound");
    let msg = err.to_string();
    assert!(msg.contains("cmpd_alpha") && msg.contains("cmpd_beta"), "got: {msg}");

    // Unknown compound_id also refused with available list
    let err_bad_cid = engine
        .execute(
            "export_publication_figure",
            json!({
                "format": "svg",
                "study_path": multi_chemz.to_string_lossy(),
                "compound_id": "cmpd_nonexistent"
            }),
            &mut ctx,
        )
        .expect_err("unknown compound_id must fail");
    assert!(err_bad_cid.to_string().contains("cmpd_alpha"));

    // Explicit `compound_id: "cmpd_beta"` selects compound 2 (3 atoms)
    let ok_beta = engine
        .execute(
            "export_publication_figure",
            json!({
                "format": "svg",
                "study_path": multi_chemz.to_string_lossy(),
                "compound_id": "cmpd_beta"
            }),
            &mut ctx,
        )
        .expect("explicit compound_id must succeed");
    assert!(
        ok_beta.result["svg_text"]
            .as_str()
            .unwrap()
            .contains("data-atoms=\"3\""),
        "expected 3-atom cmpd_beta, got: {}",
        ok_beta.result["svg_text"]
    );

    // Single-compound study continues to work without `compound_id`
    let ok_single = engine
        .execute(
            "export_publication_figure",
            json!({ "format": "svg", "study_path": single_chemz.to_string_lossy() }),
            &mut ctx,
        )
        .expect("single-compound study should work without compound_id");
    assert!(
        ok_single.result["svg_text"]
            .as_str()
            .unwrap()
            .contains("data-atoms=\"1\"")
    );

    // 2. Persistent Pipeline1D cache + SHA-256 provenance fields on Bruker processing
    let bmrb_1h = workspace_root().join("tests/oracle/fixtures/bmrb/bmse000427_1H");
    let pipe_a = engine.nmr_pipeline();
    let pipe_b = engine.nmr_pipeline();
    assert!(Arc::ptr_eq(&pipe_a, &pipe_b), "ToolEngine must persist one shared Pipeline1D");

    let run1 = engine
        .execute(
            "process_bruker_1d_nmr",
            json!({ "bruker_path": bmrb_1h.to_string_lossy() }),
            &mut ctx,
        )
        .expect("first bruker process");
    let run2 = engine
        .execute(
            "process_bruker_1d_nmr",
            json!({ "bruker_path": bmrb_1h.to_string_lossy() }),
            &mut ctx,
        )
        .expect("second bruker process");

    let fid_sha = run1.result["fid_sha256"].as_str().expect("fid_sha256");
    let acqus_sha = run1.result["acqus_sha256"].as_str().expect("acqus_sha256");
    let manifest_sha = run1.result["tree_manifest_sha256"]
        .as_str()
        .expect("tree_manifest_sha256");
    assert_eq!(fid_sha.len(), 64);
    assert_eq!(acqus_sha.len(), 64);
    assert_eq!(manifest_sha.len(), 64);
    assert_eq!(run2.result["tree_manifest_sha256"].as_str(), Some(manifest_sha));

    // 3. No silent fallback to live NMR when explicit `bruker_path` fails, AND clear error when omitted without live
    let err_no_live_proc = engine
        .execute("process_bruker_1d_nmr", json!({}), &mut ctx)
        .expect_err("omitted bruker_path without live NMR must error");
    assert!(err_no_live_proc.to_string().contains("bruker_path"));

    if require_rdkit_or_skip() {
        let err_no_live_chk = engine
            .execute("check_nmr_structure_consistency", json!({ "smiles": "CCO" }), &mut ctx)
            .expect_err("omitted bruker_path/peaks without live NMR must error");
        assert!(err_no_live_chk.to_string().contains("bruker_path"));
    }

    // Attach a valid live snapshot, then pass an explicit nonexistent bruker_path -> MUST STILL ERROR!
    let live_snap = LiveNmrSnapshot {
        ppm_axis: (0..64).map(|i| 10.0 - (i as f64) * 0.15).collect(),
        intensity: (0..64).map(|i| if i == 20 { 100.0 } else { 0.1 }).collect(),
        offset_ppm: None,
        sw_ppm: None,
        nucleus: "1H".to_owned(),
        spectrometer_mhz: 400.0,
        solvent: "CDCl3".to_owned(),
        ph0_deg: 0.0,
        ph1_deg: 0.0,
        manual_shift_delta_ppm: 0.0,
        baseline_applied: true,
        experiment_title: Some("Live Test".to_owned()),
        is_dept_or_phase_edited: false,
        temperature_k: Some(298.15),
    };
    let mut live_ctx = ToolContext::new().with_live_nmr_snapshot(live_snap);
    let missing_bruker = dir.join("does_not_exist_bruker");
    assert!(
        engine
            .execute(
                "process_bruker_1d_nmr",
                json!({ "bruker_path": missing_bruker.to_string_lossy() }),
                &mut live_ctx,
            )
            .is_err(),
        "explicit invalid bruker_path must NEVER fall back to live spectrum"
    );
    if require_rdkit_or_skip() {
        assert!(
            engine
                .execute(
                    "check_nmr_structure_consistency",
                    json!({
                        "smiles": "CCO",
                        "bruker_path": missing_bruker.to_string_lossy()
                    }),
                    &mut live_ctx,
                )
                .is_err(),
            "check_nmr_structure_consistency with explicit invalid bruker_path must NEVER fall back to live"
        );
    }

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn p0_bs_4_closed_schema_rejects_unknown_args_with_did_you_mean_and_annotations_present() {
    let engine = ToolEngine::new();
    let mut ctx = ToolContext::new();

    // 1. Unknown argument with close typo (`smiels` -> `smiles`) is rejected before execution
    let err = engine
        .execute(
            "analyze_molecule",
            json!({ "smiels": "CCO", "zzz_completely_unrelated": true }),
            &mut ctx,
        )
        .expect_err("unknown argument must be rejected");
    let err_str = err.to_string();
    assert!(err_str.contains("UNKNOWN_ARGUMENT"), "got: {err_str}");
    assert!(err_str.contains("\"executed\":false"), "got: {err_str}");
    assert!(err_str.contains("\"smiels\":\"smiles\""), "got: {err_str}");
    assert!(!err_str.contains("\"zzz_completely_unrelated\":\""), "distant key must not be suggested");

    // 2. Over MCP `tools/call`: returns clean JSON payload with code=UNKNOWN_ARGUMENT & executed=false
    let mut server = McpServer::new(ToolContext::new());
    let bad_call_line = server
        .handle_line(
            &json!({
                "jsonrpc": "2.0",
                "id": 77,
                "method": "tools/call",
                "params": {
                    "name": "export_publication_figure",
                    "arguments": { "format": "svg", "outpt_path": "x.svg" }
                }
            })
            .to_string(),
        )
        .expect("reply");
    let bad_call: Value = serde_json::from_str(&bad_call_line).unwrap();
    assert_eq!(bad_call["result"]["isError"], true);
    let err_payload = mcp_tool_json(&bad_call);
    assert_eq!(err_payload["code"], "UNKNOWN_ARGUMENT");
    assert_eq!(err_payload["executed"], false);
    assert_eq!(err_payload["unknown_arguments"], json!(["outpt_path"]));
    assert_eq!(err_payload["did_you_mean"]["outpt_path"], "output_path");

    // 3. MCP `tools/list`: every tool has standard `annotations` and `outputSchema`
    let list_line = server
        .handle_line(&json!({ "jsonrpc": "2.0", "id": 78, "method": "tools/list" }).to_string())
        .expect("tools/list reply");
    let list_val: Value = serde_json::from_str(&list_line).unwrap();
    let tools = list_val["result"]["tools"].as_array().unwrap();
    assert_eq!(tools.len(), 16);

    let read_only_names = [
        "analyze_molecule",
        "validate_structure",
        "lookup_reagent",
        "inspect_study",
        "resolve_name_or_cas",
        "predict_nmr_shifts",
        "compute_medchem_descriptors",
        "calculate_stoichiometry",
        "process_bruker_1d_nmr",
        "check_nmr_structure_consistency",
        "draft_experimental_section",
        "auto_assign_nmr",
    ];
    let mutating_names = [
        "add_molecule_to_canvas",
        "build_reaction_scheme",
        "style_and_annotate_scene",
        "export_publication_figure",
    ];

    for t in tools {
        let name = t["name"].as_str().unwrap();
        let ann = t["annotations"]
            .as_object()
            .unwrap_or_else(|| panic!("tool `{name}` missing annotations"));
        assert!(ann.contains_key("readOnlyHint"));
        assert!(ann.contains_key("destructiveHint"));
        assert!(ann.contains_key("idempotentHint"));
        assert!(ann.contains_key("openWorldHint"));
        assert_eq!(ann["openWorldHint"], json!(false));

        let out_schema = t["outputSchema"]
            .as_object()
            .unwrap_or_else(|| panic!("tool `{name}` missing outputSchema"));
        assert_eq!(out_schema.get("type").and_then(Value::as_str), Some("object"));
        assert!(
            out_schema
                .get("properties")
                .and_then(Value::as_object)
                .is_some_and(|p| !p.is_empty()),
            "tool `{name}` outputSchema must declare properties"
        );

        if read_only_names.contains(&name) {
            assert_eq!(ann["readOnlyHint"], json!(true), "tool `{name}` should be readOnly");
            assert_eq!(ann["destructiveHint"], json!(false), "tool `{name}` should not be destructive");
        } else if mutating_names.contains(&name) {
            assert_eq!(ann["readOnlyHint"], json!(false), "tool `{name}` should be mutating");
        } else {
            panic!("unclassified tool `{name}`");
        }
    }
}

#[test]
fn p0_bs_4_mcp_worker_thread_answers_ping_and_handles_cancellation() {
    use std::net::TcpStream;
    use std::sync::mpsc;
    use std::time::Duration;

    struct BlockingExporter {
        started: Mutex<Option<mpsc::Sender<()>>>,
        release: Mutex<mpsc::Receiver<()>>,
    }

    impl FigureExporter for BlockingExporter {
        fn export(
            &self,
            _scene: &SceneGraph,
            _style: &JournalStyle,
            format: ExportFormat,
        ) -> Result<ExportedFigure, bondsmith_ai::AiError> {
            if let Some(tx) = self.started.lock().unwrap().take() {
                let _ = tx.send(());
            }
            let _ = self
                .release
                .lock()
                .unwrap()
                .recv_timeout(Duration::from_secs(5));
            Ok(ExportedFigure {
                format,
                bytes: b"<svg/>".to_vec(),
                width_pt: 10.0,
                height_pt: 10.0,
            })
        }
    }

    // Exercise BOTH `serve_stdio` AND `serve_stdio_concurrent` over real duplex TCP pipes.
    for use_concurrent in [false, true] {
        let (started_tx, started_rx) = mpsc::channel();
        let (release_tx, release_rx) = mpsc::channel();

        let exporter = Arc::new(BlockingExporter {
            started: Mutex::new(Some(started_tx)),
            release: Mutex::new(release_rx),
        });
        let mut g = SceneGraph::new("acs_journal_14_4pt");
        g.atoms.push(SceneAtom::new(AtomId(1), "C", 0.0, 0.0));
        let ctx = ToolContext::new().with_scene(g).with_exporter(exporter);

        let listener = TcpListener::bind("127.0.0.1:0").expect("bind loopback");
        let addr = listener.local_addr().unwrap();

        let server_thread = thread::spawn(move || {
            let (stream, _) = listener.accept().expect("accept");
            let reader = BufReader::new(stream.try_clone().expect("clone"));
            let writer = stream;
            let mut server = McpServer::new(ctx);
            if use_concurrent {
                server
                    .serve_stdio_concurrent(reader, writer)
                    .expect("serve_stdio_concurrent");
            } else {
                server.serve_stdio(reader, writer).expect("serve_stdio");
            }
        });

        let mut client_write = TcpStream::connect(addr).expect("connect");
        let client_read_stream = client_write.try_clone().expect("clone client");
        client_read_stream
            .set_read_timeout(Some(Duration::from_secs(5)))
            .unwrap();
        let mut client_read = BufReader::new(client_read_stream);

        // 1. Send slow tools/call (id=101) and wait until worker thread enters BlockingExporter.
        writeln!(
            client_write,
            "{}",
            json!({
                "jsonrpc": "2.0",
                "id": 101,
                "method": "tools/call",
                "params": { "name": "export_publication_figure", "arguments": { "format": "svg" } }
            })
        )
        .unwrap();
        client_write.flush().unwrap();
        started_rx
            .recv_timeout(Duration::from_secs(5))
            .expect("worker thread must start tools/call");

        // 2. While id=101 is STILL blocked on the worker thread, send `ping` (id=102) -> immediate reply!
        writeln!(
            client_write,
            "{}",
            json!({ "jsonrpc": "2.0", "id": 102, "method": "ping" })
        )
        .unwrap();
        client_write.flush().unwrap();

        let mut ping_line = String::new();
        client_read.read_line(&mut ping_line).expect("read immediate ping");
        let ping_val: Value = serde_json::from_str(ping_line.trim()).expect("valid JSON-RPC");
        assert_eq!(ping_val["id"], 102, "ping must answer immediately while worker is blocked");
        assert_eq!(ping_val["result"], json!({}));

        // 3. Cancel in-flight request 101, then release the worker and send a follow-up tool call (id=103).
        writeln!(
            client_write,
            "{}",
            json!({
                "jsonrpc": "2.0",
                "method": "notifications/cancelled",
                "params": { "requestId": 101, "reason": "test cancellation" }
            })
        )
        .unwrap();
        writeln!(
            client_write,
            "{}",
            json!({
                "jsonrpc": "2.0",
                "id": 103,
                "method": "tools/call",
                "params": { "name": "lookup_reagent", "arguments": { "query": "HATU" } }
            })
        )
        .unwrap();
        client_write.flush().unwrap();

        // Give the main loop a brief moment to register `notifications/cancelled` before worker unblocks.
        thread::sleep(Duration::from_millis(25));
        let _ = release_tx.send(());
        let _ = client_write.shutdown(std::net::Shutdown::Write);

        let mut remaining = Vec::new();
        loop {
            let mut l = String::new();
            let n = client_read.read_line(&mut l).expect("read remaining");
            if n == 0 {
                break;
            }
            let v: Value = serde_json::from_str(l.trim()).expect("pure JSON-RPC on stdout");
            remaining.push(v);
        }
        server_thread.join().expect("server thread join");

        assert!(
            remaining.iter().all(|v| v["id"] != json!(101)),
            "cancelled request 101 must never emit a response (concurrent={use_concurrent}): {remaining:?}"
        );
        assert_eq!(remaining.len(), 1, "expected only follow-up id=103: {remaining:?}");
        assert_eq!(remaining[0]["id"], 103);
        assert_eq!(remaining[0]["result"]["isError"], false);
    }
}

#[test]
fn osi_v2_summary_only_redacts_paths_and_emits_sidecar_and_consistency_enum() {
    use bondsmith_ai::{ConsistencyStatus, PrivacyTier};
    use chem_model::sha256_hex;

    let vault = temp_dir("osi-v2");
    let bmrb_src = workspace_root().join("tests/oracle/fixtures/bmrb/bmse000427_1H");
    let vault_nmr = vault.join("nmr").join("exp_1h");
    copy_dir_recursive(&bmrb_src, &vault_nmr);

    let mut g = SceneGraph::new("acs_journal_14_4pt");
    g.atoms.push(SceneAtom::new(AtomId(1), "C", 0.0, 0.0));
    g.atoms.push(SceneAtom::new(AtomId(2), "O", 14.4, 0.0));
    g.bonds
        .push(SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Double));

    let engine = ToolEngine::new();
    let mut ctx = ToolContext::new()
        .with_scene(g)
        .with_exporter(Arc::new(MockSvgExporter))
        .with_workspace_root(vault.clone())
        .with_privacy_tier(PrivacyTier::SummaryOnly);

    // 1. SummaryOnly redacts raw absolute paths in `process_bruker_1d_nmr` + echoes OSI v2 join IDs
    let nmr_out = engine
        .execute(
            "process_bruker_1d_nmr",
            json!({
                "bruker_path": vault_nmr.to_string_lossy(),
                "compound_id": "CMPD-042",
                "batch_id": "BATCH-2026-A",
                "assay_id": "ASSAY-IC50-01"
            }),
            &mut ctx,
        )
        .expect("process_bruker_1d_nmr");
    let folder_str = nmr_out.result["folder"].as_str().unwrap();
    assert!(
        !folder_str.starts_with('/') && !folder_str.contains("/Users/") && !folder_str.contains("/tmp/"),
        "SummaryOnly must redact absolute path in folder, got: {folder_str}"
    );
    assert!(folder_str.ends_with("exp_1h"), "expected relative handle/basename, got: {folder_str}");
    assert_eq!(nmr_out.result["compound_id"], "CMPD-042");
    assert_eq!(nmr_out.result["batch_id"], "BATCH-2026-A");
    assert_eq!(nmr_out.result["assay_id"], "ASSAY-IC50-01");

    // 2. `export_publication_figure` emits raw_sha256, app_version, okabe-ito palette, and OSI sidecar
    let fig_path = vault.join("figures").join("compound_1a.svg");
    let exp_out = engine
        .execute(
            "export_publication_figure",
            json!({
                "format": "svg",
                "output_path": fig_path.to_string_lossy(),
                "emit_osi_sidecar": true
            }),
            &mut ctx,
        )
        .expect("export with OSI sidecar");
    let svg_bytes = fs::read(&fig_path).expect("read svg");
    let expected_sha = sha256_hex(&svg_bytes);
    assert_eq!(exp_out.result["raw_sha256"], expected_sha);
    assert_eq!(exp_out.result["app_version"], env!("CARGO_PKG_VERSION"));
    assert_eq!(exp_out.result["palette"], "okabe-ito");

    let out_path_meta = exp_out.result["output_path"].as_str().unwrap();
    assert!(!out_path_meta.starts_with('/'), "SummaryOnly must redact output_path: {out_path_meta}");
    let sidecar_meta = exp_out.result["osi_sidecar_path"].as_str().unwrap();
    assert!(!sidecar_meta.starts_with('/'), "SummaryOnly must redact osi_sidecar_path: {sidecar_meta}");
    assert!(sidecar_meta.ends_with("compound_1a.osi-molecule.json"));

    let sidecar_disk = vault.join("figures").join("compound_1a.osi-molecule.json");
    assert!(sidecar_disk.is_file(), "sidecar must be written beside SVG");
    let sidecar_json: Value =
        serde_json::from_str(&fs::read_to_string(&sidecar_disk).unwrap()).unwrap();
    assert_eq!(sidecar_json["schema"], "osi.molecule/1");
    assert_eq!(sidecar_json["raw_sha256"], expected_sha);
    assert_eq!(sidecar_json["app_version"], env!("CARGO_PKG_VERSION"));
    assert!(sidecar_json["scene_json"]["atoms"].is_array());

    // 3. `calculate_stoichiometry` echoes compound_id / batch_id / assay_id for SigCurve join
    let stoich_out = engine
        .execute(
            "calculate_stoichiometry",
            json!({
                "scale_mmol": 2.0,
                "compound_id": "CMPD-042",
                "batch_id": "BATCH-2026-A",
                "assay_id": "ASSAY-IC50-01",
                "rows": [
                    { "name": "Substrate", "role": "reactant", "mw": 150.0, "equivalents": 1.0, "is_limiting": true },
                    { "name": "Product", "role": "product", "mw": 200.0, "equivalents": 1.0 }
                ]
            }),
            &mut ctx,
        )
        .expect("calculate_stoichiometry");
    assert_eq!(stoich_out.result["compound_id"], "CMPD-042");
    assert_eq!(stoich_out.result["batch_id"], "BATCH-2026-A");
    assert_eq!(stoich_out.result["assay_id"], "ASSAY-IC50-01");

    // 4. `check_nmr_structure_consistency` emits OSI v2 `consistency_status` enum
    if require_rdkit_or_skip() {
        let consistent = engine
            .execute(
                "check_nmr_structure_consistency",
                json!({
                    "smiles": "CC(=O)Oc1ccccc1C(=O)O",
                    "nucleus": "1H",
                    "solvent": "CDCl3",
                    "peaks": [11.35, 8.10, 7.61, 7.26, 2.35]
                }),
                &mut ctx,
            )
            .expect("consistent check");
        assert_eq!(consistent.result["consistency_status"], "consistent");
        let disc = consistent.result["disclaimer"].as_str().unwrap();
        assert!(disc.contains("conclusive") && disc.contains("NOT"), "disclaimer: {disc}");

        let inconsistent = engine
            .execute(
                "check_nmr_structure_consistency",
                json!({
                    "smiles": "c1ccccc1",
                    "nucleus": "13C",
                    "peaks": [15.0]
                }),
                &mut ctx,
            )
            .expect("inconsistent check");
        assert_eq!(inconsistent.result["consistency_status"], "inconsistent");

        let review = engine
            .execute(
                "check_nmr_structure_consistency",
                json!({
                    "smiles": "c1ccccc1",
                    "nucleus": "1H",
                    "solvent": "CDCl3",
                    "peaks": [7.26]
                }),
                &mut ctx,
            )
            .expect("requires_review check");
        assert_eq!(review.result["consistency_status"], "requires_review");

        // Verify Rust enum serde values match OSI v2 contract verbatim
        assert_eq!(serde_json::to_value(ConsistencyStatus::Consistent).unwrap(), "consistent");
        assert_eq!(serde_json::to_value(ConsistencyStatus::Inconsistent).unwrap(), "inconsistent");
        assert_eq!(serde_json::to_value(ConsistencyStatus::RequiresReview).unwrap(), "requires_review");
    }

    let _ = fs::remove_dir_all(&vault);
}

#[test]
fn fix5_workspace_confinement_unc_osi_privacy_hint_and_resolve_root() {
    use bondsmith_ai::tools::{
        PrivacyTier, resolve_workspace_root, validate_path_within_workspace,
        validate_path_within_workspace_with_privacy,
    };

    // 1. Explicit CLI override always wins in resolve_workspace_root.
    let explicit = PathBuf::from("/explicit/lab-vault");
    assert_eq!(resolve_workspace_root(Some(explicit.clone())), explicit);

    let base = temp_dir("fix5-ws");
    let vault = base.join("secret_user_vault");
    let outside = base.join("outside_dir");
    fs::create_dir_all(&vault).unwrap();
    fs::create_dir_all(&outside).unwrap();
    let outside_file = outside.join("notebook.chemz");
    fs::write(&outside_file, b"x").unwrap();

    // 2. UNC, DeviceNS, and non-absolute Windows paths rejected BEFORE any filesystem I/O.
    for hostile in [
        r"\\evil-server\share\leak.chemz",
        r"\\?\C:\Windows\System32\cmd.exe",
        r"\\.\pipe\docker_engine",
        "//?/C:/secret.txt",
        "//./pipe/test",
        r"C:relative.chemz",
        r"\root_relative.chemz",
    ] {
        let err = validate_path_within_workspace(&vault, Path::new(hostile), false)
            .expect_err(&format!("must reject hostile path {hostile}"));
        let msg = err.to_string();
        assert!(msg.contains("PATH_TRAVERSAL"), "hostile {hostile}: {msg}");
        assert!(
            msg.contains("--workspace-root <DIR> or BONDSMITH_WORKSPACE_ROOT"),
            "missing standalone hint for {hostile}: {msg}"
        );
    }

    // 3. Hidden `.osi` segments (case-insensitive + trailing dots/spaces) rejected.
    for osi_path in [
        ".osi",
        ".osi/config.json",
        "sub/.OSI/token",
        "sub/.osi./secret",
        "sub/.osi /secret",
    ] {
        let err = validate_path_within_workspace(&vault, Path::new(osi_path), false)
            .expect_err(&format!("must reject hidden .osi path {osi_path}"));
        let msg = err.to_string();
        assert!(msg.contains("PATH_TRAVERSAL"), "osi {osi_path}: {msg}");
        assert!(msg.contains(".osi"), "osi {osi_path}: {msg}");
    }
    // Non-`.osi` filenames such as `.osi-molecule.json` or `compound.osi-molecule.json` remain allowed.
    assert!(
        validate_path_within_workspace(&vault, Path::new("compound.osi-molecule.json"), false)
            .is_ok()
    );

    // 4. SummaryOnly redacts host paths / canon_root -> `<workspace_root>` and includes standalone hint.
    let err_summary = validate_path_within_workspace_with_privacy(
        &vault,
        &outside_file,
        true,
        PrivacyTier::SummaryOnly,
    )
    .expect_err("outside path must fail");
    let msg_summary = err_summary.to_string();
    assert!(msg_summary.contains("PATH_TRAVERSAL"), "got: {msg_summary}");
    assert!(
        msg_summary.contains("<workspace_root>"),
        "SummaryOnly must replace canon_root with <workspace_root>: {msg_summary}"
    );
    assert!(
        !msg_summary.contains("secret_user_vault") && !msg_summary.contains("outside_dir"),
        "SummaryOnly must NOT leak raw host directory names: {msg_summary}"
    );
    assert!(
        msg_summary.contains("notebook.chemz"),
        "SummaryOnly should preserve safe basename handle: {msg_summary}"
    );
    assert!(
        msg_summary.contains("(configure via --workspace-root <DIR> or BONDSMITH_WORKSPACE_ROOT)"),
        "SummaryOnly must append standalone configuration hint: {msg_summary}"
    );

    // 5. Parent walk propagates permission errors on Unix instead of walking past unreadable dirs.
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt as _;
        let locked = vault.join("locked_dir");
        fs::create_dir_all(&locked).unwrap();
        fs::write(locked.join("child.txt"), b"data").unwrap();
        fs::set_permissions(&locked, fs::Permissions::from_mode(0o000)).unwrap();
        let probe = std::fs::symlink_metadata(locked.join("child.txt"));
        if let Err(e) = probe
            && e.kind() == std::io::ErrorKind::PermissionDenied
        {
            let err = validate_path_within_workspace(
                &vault,
                &locked.join("child.txt"),
                false,
            )
            .expect_err("permission denied must propagate rather than walking up");
            assert!(err.to_string().contains("PATH_TRAVERSAL"), "got: {err}");
        }
        let _ = fs::set_permissions(&locked, fs::Permissions::from_mode(0o700));
    }

    let _ = fs::remove_dir_all(&base);
}

#[test]
fn fix5_scheme_builder_rejects_unknown_fields_and_empty_item_rows_without_wiping_scene() {
    if !require_rdkit_or_skip() {
        return;
    }
    let mut existing = SceneGraph::new("acs_journal_14_4pt");
    existing.atoms.push(SceneAtom::new(AtomId(1), "C", 0.0, 0.0));
    existing.atoms.push(SceneAtom::new(AtomId(2), "O", 14.4, 0.0));
    existing.bonds.push(SceneBond::new(
        BondId(1),
        AtomId(1),
        AtomId(2),
        BondOrder::Double,
    ));

    let engine = ToolEngine::new();
    let mut ctx = ToolContext::new().with_scene(existing.clone());

    // Unknown top-level field rejected.
    let err_top = engine
        .execute(
            "build_reaction_scheme",
            json!({
                "steps": [{ "smiles": "CCO" }]
            }),
            &mut ctx,
        )
        .expect_err("unknown field `steps` must be rejected");
    assert!(err_top.to_string().contains("unknown field") || err_top.to_string().contains("steps"));
    assert_eq!(ctx.active_scene.as_ref().unwrap().atoms.len(), 2);

    // Unknown field inside row rejected.
    let err_row = engine
        .execute(
            "build_reaction_scheme",
            json!({
                "rows": [{ "molecules": ["CCO"] }]
            }),
            &mut ctx,
        )
        .expect_err("unknown field `molecules` inside row must be rejected");
    assert!(err_row.to_string().contains("unknown field") || err_row.to_string().contains("molecules"));
    assert_eq!(ctx.active_scene.as_ref().unwrap().atoms.len(), 2);

    // Non-empty rows producing 0 items rejected and active_scene preserved.
    let err_empty = engine
        .execute(
            "build_reaction_scheme",
            json!({
                "rows": [{ "items": [] }]
            }),
            &mut ctx,
        )
        .expect_err("empty items in rows must error instead of wiping active_scene");
    assert!(err_empty.to_string().contains("0 items"), "got: {err_empty}");
    assert_eq!(ctx.active_scene.as_ref().unwrap().atoms.len(), 2);

    // Non-empty panels producing 0 items rejected and active_scene preserved.
    let err_empty_panel = engine
        .execute(
            "build_reaction_scheme",
            json!({
                "panels": [{ "header": "A", "rows": [] }]
            }),
            &mut ctx,
        )
        .expect_err("empty panel rows must error instead of wiping active_scene");
    assert!(err_empty_panel.to_string().contains("0 items"), "got: {err_empty_panel}");
    assert_eq!(ctx.active_scene.as_ref().unwrap().atoms.len(), 2);
}

#[test]
fn fix5_nmr_assist_water_peak_preservation_and_experimental_j_sorting() {
    use bondsmith_ai::{LiveNmrSnapshot, process_live_nmr_snapshot};

    // 1. CDCl3 analyte peak at 1.56 ppm (aliphatic CH2) and CD3CN peak at 2.13 ppm (acetyl CH3)
    //    must NOT be deleted by unconditional h1_water_ppm exclusion, while residual CDCl3 (7.26)
    //    and DMSO-d6 water (3.33) ARE excluded.
    let (_axis, cdcl3_spec) = synthetic_lorentzian_spectrum(
        400.0,
        10.0,
        0.0,
        16_384,
        &[(7.26, 15.0), (1.56, 12.0), (0.90, 10.0)],
        0.8,
    );
    let snap_cdcl3 = LiveNmrSnapshot {
        ppm_axis: Vec::new(),
        intensity: cdcl3_spec,
        offset_ppm: Some(10.0),
        sw_ppm: Some(10.0),
        nucleus: "1H".to_owned(),
        spectrometer_mhz: 400.0,
        solvent: "CDCl3".to_owned(),
        ph0_deg: 0.0,
        ph1_deg: 0.0,
        manual_shift_delta_ppm: 0.0,
        baseline_applied: false,
        experiment_title: Some("CDCl3 Aliphatic".to_owned()),
        is_dept_or_phase_edited: false,
        temperature_k: None,
    };
    let out_cdcl3 = process_live_nmr_snapshot(&snap_cdcl3, 20).expect("CDCl3 snapshot");
    assert!(
        out_cdcl3.peaks.iter().any(|p| (p.ppm - 1.56).abs() < 0.03),
        "CDCl3 analyte peak near 1.56 ppm must be preserved: {:?}",
        out_cdcl3.peaks
    );
    assert!(
        out_cdcl3.excluded_peaks.iter().any(|e| (e.ppm - 7.26).abs() < 0.03),
        "CDCl3 residual 7.26 ppm should still be excluded: {:?}",
        out_cdcl3.excluded_peaks
    );

    let (_axis2, cd3cn_spec) = synthetic_lorentzian_spectrum(
        400.0,
        10.0,
        0.0,
        16_384,
        &[(2.13, 14.0), (1.94, 15.0)],
        0.8,
    );
    let snap_cd3cn = LiveNmrSnapshot {
        intensity: cd3cn_spec,
        solvent: "CD3CN".to_owned(),
        experiment_title: Some("CD3CN Acetyl".to_owned()),
        ..snap_cdcl3.clone()
    };
    let out_cd3cn = process_live_nmr_snapshot(&snap_cd3cn, 20).expect("CD3CN snapshot");
    assert!(
        out_cd3cn.peaks.iter().any(|p| (p.ppm - 2.13).abs() < 0.03),
        "CD3CN analyte peak near 2.13 ppm must be preserved: {:?}",
        out_cd3cn.peaks
    );

    let (_axis3, dmso_spec) = synthetic_lorentzian_spectrum(
        400.0,
        10.0,
        0.0,
        16_384,
        &[(7.50, 12.0), (3.33, 20.0), (2.50, 15.0)],
        0.8,
    );
    let snap_dmso = LiveNmrSnapshot {
        intensity: dmso_spec,
        solvent: "DMSO-d6".to_owned(),
        experiment_title: Some("DMSO Water".to_owned()),
        ..snap_cdcl3
    };
    let out_dmso = process_live_nmr_snapshot(&snap_dmso, 20).expect("DMSO snapshot");
    assert!(
        out_dmso.excluded_peaks.iter().any(|e| (e.ppm - 3.33).abs() < 0.05),
        "DMSO-d6 water peak at 3.33 ppm should be excluded: {:?}",
        out_dmso.excluded_peaks
    );

    // 2. Descending sorted finite positive J-couplings in draft_experimental_section.
    if require_rdkit_or_skip() {
        let bridge = chem_rdkit_bridge::bridge().unwrap();
        let aspirin = bridge.from_smiles("CC(=O)Oc1ccccc1C(=O)O").unwrap();
        let req = ExperimentalDraftRequest {
            smiles: "CC(=O)Oc1ccccc1C(=O)O".to_owned(),
            compound_name: "Compound 1".to_owned(),
            journal: ExperimentalJournalStyle::Acs,
            nucleus: "1H".to_owned(),
            spectrometer_mhz: 500.0,
            solvent: "CDCl3".to_owned(),
            peaks: vec![NmrPeak {
                ppm: 4.25,
                rel_intensity: 1.0,
                polarity: "positive".to_owned(),
                multiplicity: Some("dd".to_owned()),
                integral: Some(1.0),
                j_hz: Some(vec![2.2, -1.5, f64::NAN, 8.4, 0.0]),
                ppm_range: None,
            }],
            yield_text: None,
            appearance: None,
        };
        let draft = draft_experimental_section(&req, &aspirin).unwrap();
        assert!(
            draft.plain_text.contains("1H NMR (500 MHz, CDCl3) δ 4.25 (dd, J = 8.4, 2.2 Hz, 1H)."),
            "expected descending finite positive J and ACS format, got: {}",
            draft.plain_text
        );
    }
}

#[test]
fn fix5_providers_gemini_curated_models_openrouter_and_actionable_http_errors() {
    // 1. Curated Gemini models use gemini-2.5-flash-lite, NOT deprecated gemini-2.0-flash.
    let gemini_settings = AiSettings {
        active_provider: ProviderKind::GeminiApi,
        gemini_api_key: None,
        ..AiSettings::default()
    };
    let models = bondsmith_ai::list_models(&gemini_settings).expect("curated gemini models");
    assert!(
        models.iter().any(|m| m.id == "gemini-2.5-flash-lite"),
        "expected gemini-2.5-flash-lite in curated models: {models:?}"
    );
    assert!(
        !models.iter().any(|m| m.id == "gemini-2.0-flash"),
        "deprecated gemini-2.0-flash must be removed: {models:?}"
    );

    // 2. Actionable error guidance prefixes for HTTP 401, 403, 429, and connection refusal.
    let client = AiClient::new();
    let msg = [ChatMessage {
        role: ChatRole::User,
        content: "hi".to_owned(),
    }];

    for (code, expected_prefix) in [
        (
            401u16,
            "Invalid or unauthorized API key — check AI & MCP -> Providers",
        ),
        (
            403u16,
            "Invalid or unauthorized API key — check AI & MCP -> Providers",
        ),
        (
            429u16,
            "Rate limited by provider — wait a moment and retry",
        ),
    ] {
        let srv = MockHttpServer::start(vec![(code, json!({ "error": "rejected" }))]);
        let settings = AiSettings {
            active_provider: ProviderKind::OpenAiCompatibleApi,
            openai_base_url: format!("{}/v1", srv.base_url),
            openai_api_key: Some(SecretString::new("sk-test-key-1234567890")),
            ..AiSettings::default()
        };
        let mut ctx = ToolContext::new();
        let err = client
            .chat(&settings, &msg, &mut ctx)
            .expect_err("expected HTTP error");
        let text = err.to_string();
        assert!(
            text.contains(expected_prefix),
            "HTTP {code} must include guidance prefix `{expected_prefix}`, got: {text}"
        );
        let _ = srv.finish();
    }

    // Connection refused -> reachability guidance prefix.
    let unused_listener = std::net::TcpListener::bind("127.0.0.1:0").unwrap();
    let closed_port = unused_listener.local_addr().unwrap().port();
    drop(unused_listener);
    let offline_settings = AiSettings {
        active_provider: ProviderKind::OpenAiCompatibleApi,
        openai_base_url: format!("http://127.0.0.1:{closed_port}/v1"),
        ..AiSettings::default()
    };
    let mut ctx = ToolContext::new();
    let conn_err = client
        .chat(&offline_settings, &msg, &mut ctx)
        .expect_err("expected connection error");
    assert!(
        conn_err
            .to_string()
            .contains("Cannot reach provider — check internet connection or local server"),
        "expected reachability prefix, got: {conn_err}"
    );
}

#[test]
fn expanded_claude_5_5_and_cli_model_selection_catalog_and_compat() {
    use bondsmith_ai::list_models;
    use bondsmith_ai::providers::infer_vision_support;

    // 1. infer_vision_support recognizes Claude 5.x, Fable/Mythos, and GPT-6 series.
    assert!(infer_vision_support("claude-sonnet-5-5"));
    assert!(infer_vision_support("claude-opus-5-5"));
    assert!(infer_vision_support("claude-fable-5-2"));
    assert!(infer_vision_support("claude-mythos-5-2[1m]"));
    assert!(infer_vision_support("claude-5-preview"));
    assert!(infer_vision_support("gpt-6.3-astra"));

    // 2. ClaudeCli list_models puts pinned 5.5 & 5.2 ahead of 5.6, 4.6, rolling aliases, and CLI default.
    let claude_cli_models = list_models(&AiSettings {
        active_provider: ProviderKind::ClaudeCli,
        ..AiSettings::default()
    })
    .expect("claude cli list_models");
    let claude_cli_ids: Vec<&str> = claude_cli_models.iter().map(|m| m.id.as_str()).collect();
    assert_eq!(
        claude_cli_ids,
        vec![
            "claude-sonnet-5-5",
            "claude-opus-5-5",
            "claude-haiku-5-5",
            "claude-fable-5-2",
            "claude-mythos-5-2[1m]",
            "claude-opus-5-6",
            "claude-sonnet-5-6",
            "claude-opus-4-6",
            "claude-sonnet-4-6",
            "sonnet",
            "opus",
            "haiku",
            "claude-subscription",
        ]
    );

    // 3. AnthropicApi curated fallback exposes pinned 5.5, 5.2, 5.6, and 4.6 series with vision enabled.
    let anthropic_curated = list_models(&AiSettings {
        active_provider: ProviderKind::AnthropicApi,
        anthropic_api_key: None,
        anthropic_base_url: Some("https://api.example.invalid".to_owned()),
        ..AiSettings::default()
    })
    .expect("anthropic curated list_models");
    let anthropic_ids: Vec<&str> = anthropic_curated.iter().map(|m| m.id.as_str()).collect();
    assert_eq!(
        anthropic_ids,
        vec![
            "claude-sonnet-5-5",
            "claude-opus-5-5",
            "claude-haiku-5-5",
            "claude-fable-5-2",
            "claude-mythos-5-2[1m]",
            "claude-opus-5-6",
            "claude-sonnet-5-6",
            "claude-opus-4-6",
            "claude-sonnet-4-6",
        ]
    );
    assert!(anthropic_curated.iter().all(|m| m.supports_vision));

    // 4. AnthropicApi live `/v1/models` preserves all live models (including older generations),
    //    and falls back to curated when live returns an empty list.
    {
        let srv = MockHttpServer::start(vec![
            (
                200,
                json!({
                    "data": [
                        { "id": "claude-sonnet-5-6", "display_name": "Claude Sonnet 5.6" },
                        { "id": "claude-sonnet-5-5", "display_name": "Claude Sonnet 5.5" },
                        { "id": "claude-3-5-sonnet-20241022", "display_name": "Claude 3.5 Sonnet" }
                    ]
                }),
            ),
            (200, json!({ "data": [] })),
        ]);
        let live_settings = AiSettings {
            active_provider: ProviderKind::AnthropicApi,
            anthropic_api_key: Some(SecretString::new("sk-ant-live-models-test")),
            anthropic_base_url: Some(srv.base_url.clone()),
            ..AiSettings::default()
        };
        let live = list_models(&live_settings).expect("live anthropic models");
        let live_ids: Vec<&str> = live.iter().map(|m| m.id.as_str()).collect();
        assert_eq!(
            live_ids,
            vec![
                "claude-sonnet-5-6",
                "claude-sonnet-5-5",
                "claude-3-5-sonnet-20241022",
            ],
            "live Anthropic /v1/models must preserve all returned models verbatim"
        );

        let fallback = list_models(&live_settings).expect("empty live fallback");
        assert!(fallback.iter().any(|m| m.id == "claude-sonnet-5-5"));
        assert!(fallback.iter().any(|m| m.id == "claude-mythos-5-2[1m]"));
        let _ = srv.finish();
    }

    // 5. CodexCli and GeminiCli list_models expose the expanded pinned catalogs alongside CLI default.
    let codex_models = list_models(&AiSettings {
        active_provider: ProviderKind::CodexCli,
        ..AiSettings::default()
    })
    .expect("codex cli list_models");
    let codex_ids: Vec<&str> = codex_models.iter().map(|m| m.id.as_str()).collect();
    assert_eq!(
        codex_ids,
        vec![
            "gpt-6.3-astra",
            "gpt-6.2-astra",
            "gpt-6.2-sol",
            "gpt-6.1-terra",
            "gpt-6.1-sol",
            "gpt-6-astra",
            "gpt-6-sol",
            "gpt-6-luna",
            "gpt-5.4",
            "gpt-5.4-mini",
            "gpt-5.3-codex",
            "codex-subscription",
        ]
    );

    let gemini_models = list_models(&AiSettings {
        active_provider: ProviderKind::GeminiCli,
        ..AiSettings::default()
    })
    .expect("gemini cli list_models");
    let gemini_ids: Vec<&str> = gemini_models.iter().map(|m| m.id.as_str()).collect();
    assert_eq!(
        gemini_ids,
        vec![
            "gemini-4-neon",
            "gemini-4-carbon",
            "gemini-3.8-flash",
            "gemini-3.1-pro-preview",
            "gemini-3.5-flash-lite",
            "gemini-2.5-pro",
            "gemini-2.5-flash",
            "gemini-subscription",
        ]
    );

    // 5b. validate_model_name allows [1m] tags and rejects leading `-` flags and shell metacharacters.
    assert_eq!(
        bondsmith_ai::validate_model_name("claude-mythos-5-2[1m]").unwrap(),
        "claude-mythos-5-2[1m]"
    );
    assert!(bondsmith_ai::validate_model_name("--model").is_err());
    assert!(bondsmith_ai::validate_model_name("claude-sonnet-5-5;id").is_err());

    // 6. Backwards-compatible AiSettings deserialization without codex_cli_model / gemini_cli_model,
    //    and round-trip preservation + redacted_summary when populated.
    let legacy_json = r#"{
        "active_provider": "claude_cli",
        "anthropic_model": "claude-sonnet-4-6"
    }"#;
    let legacy: AiSettings = serde_json::from_str(legacy_json).expect("legacy AiSettings");
    assert_eq!(legacy.codex_cli_model, None);
    assert_eq!(legacy.gemini_cli_model, None);

    let configured = AiSettings {
        active_provider: ProviderKind::CodexCli,
        codex_cli_model: Some("gpt-5.4".to_owned()),
        gemini_cli_model: Some("gemini-2.5-pro".to_owned()),
        ..AiSettings::default()
    };
    let serialized = serde_json::to_string(&configured).expect("serialize");
    let roundtrip: AiSettings = serde_json::from_str(&serialized).expect("deserialize");
    assert_eq!(roundtrip.codex_cli_model.as_deref(), Some("gpt-5.4"));
    assert_eq!(roundtrip.gemini_cli_model.as_deref(), Some("gemini-2.5-pro"));
    let summary = roundtrip.redacted_summary();
    assert_eq!(summary.codex_cli_model.as_deref(), Some("gpt-5.4"));
    assert_eq!(summary.gemini_cli_model.as_deref(), Some("gemini-2.5-pro"));

    // 7. CodexCli & GeminiCli pass `--model <m>` when non-default model is set and omit it for defaults.
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt as _;

        let dir = temp_dir("cli-model-args");
        let codex_args_log = dir.join("codex-args.txt");
        let mock_codex = dir.join("mock-codex");
        fs::write(
            &mock_codex,
            format!(
                "#!/bin/sh\ncat >/dev/null\nprintf '%s\\n' \"$*\" >> '{}'\nprintf '%s\\n' '{{\"type\":\"item.completed\",\"item\":{{\"id\":\"1\",\"type\":\"agent_message\",\"text\":\"ok\"}}}}'\n",
                codex_args_log.display()
            ),
        )
        .unwrap();
        fs::set_permissions(&mock_codex, fs::Permissions::from_mode(0o755)).unwrap();

        let gemini_args_log = dir.join("gemini-args.txt");
        let mock_gemini = dir.join("mock-gemini");
        fs::write(
            &mock_gemini,
            format!(
                "#!/bin/sh\nline=\"\"\nwhile [ $# -gt 0 ]; do\n  if [ \"$1\" = \"-p\" ]; then\n    line=\"$line -p <prompt>\"\n    shift\n    [ $# -gt 0 ] && shift\n  else\n    line=\"$line $1\"\n    shift\n  fi\ndone\nprintf '%s\\n' \"$line\" >> '{}'\necho ok\n",
                gemini_args_log.display()
            ),
        )
        .unwrap();
        fs::set_permissions(&mock_gemini, fs::Permissions::from_mode(0o755)).unwrap();

        let client = AiClient::new();
        let msg = [ChatMessage {
            role: ChatRole::User,
            content: "hi".to_owned(),
        }];
        let mut ctx = ToolContext::new();

        // Codex with explicit model -> passes `--model gpt-5.4` before `-`.
        let r_codex_custom = client
            .chat(
                &AiSettings {
                    active_provider: ProviderKind::CodexCli,
                    codex_cli_path: Some(mock_codex.to_string_lossy().into_owned()),
                    codex_cli_model: Some("gpt-5.4".to_owned()),
                    ..AiSettings::default()
                },
                &msg,
                &mut ctx,
            )
            .expect("codex custom model");
        assert_eq!(r_codex_custom.model, "gpt-5.4");

        // Codex with sentinel default -> omits `--model`.
        let r_codex_default = client
            .chat(
                &AiSettings {
                    active_provider: ProviderKind::CodexCli,
                    codex_cli_path: Some(mock_codex.to_string_lossy().into_owned()),
                    codex_cli_model: Some("codex-subscription".to_owned()),
                    ..AiSettings::default()
                },
                &msg,
                &mut ctx,
            )
            .expect("codex default model");
        assert_eq!(r_codex_default.model, "codex-subscription");

        let codex_calls: Vec<String> = fs::read_to_string(&codex_args_log)
            .unwrap()
            .lines()
            .map(ToOwned::to_owned)
            .collect();
        assert_eq!(codex_calls.len(), 2);
        assert!(
            codex_calls[0].contains("--model gpt-5.4 -"),
            "expected `--model gpt-5.4 -` in codex args, got: {}",
            codex_calls[0]
        );
        assert!(
            !codex_calls[1].contains("--model"),
            "default codex-subscription must not pass --model, got: {}",
            codex_calls[1]
        );

        // Gemini with explicit model -> passes `--model gemini-2.5-pro`.
        let r_gemini_custom = client
            .chat(
                &AiSettings {
                    active_provider: ProviderKind::GeminiCli,
                    gemini_cli_path: Some(mock_gemini.to_string_lossy().into_owned()),
                    gemini_cli_model: Some("gemini-2.5-pro".to_owned()),
                    ..AiSettings::default()
                },
                &msg,
                &mut ctx,
            )
            .expect("gemini custom model");
        assert_eq!(r_gemini_custom.model, "gemini-2.5-pro");

        // Gemini with sentinel default -> omits `--model`.
        let r_gemini_default = client
            .chat(
                &AiSettings {
                    active_provider: ProviderKind::GeminiCli,
                    gemini_cli_path: Some(mock_gemini.to_string_lossy().into_owned()),
                    gemini_cli_model: Some("default".to_owned()),
                    ..AiSettings::default()
                },
                &msg,
                &mut ctx,
            )
            .expect("gemini default model");
        assert_eq!(r_gemini_default.model, "gemini-subscription");

        let gemini_calls: Vec<String> = fs::read_to_string(&gemini_args_log)
            .unwrap()
            .lines()
            .map(ToOwned::to_owned)
            .collect();
        assert_eq!(gemini_calls.len(), 2);
        assert!(
            gemini_calls[0].contains("--model gemini-2.5-pro -p "),
            "expected `--model gemini-2.5-pro -p` in gemini args, got: {}",
            gemini_calls[0]
        );
        assert!(
            !gemini_calls[1].contains("--model"),
            "default gemini model must not pass --model, got: {}",
            gemini_calls[1]
        );

        let _ = fs::remove_dir_all(&dir);
    }
}
