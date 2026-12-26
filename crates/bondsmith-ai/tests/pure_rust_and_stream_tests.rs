//! Regression tests for:
//! 1. Pure-Rust fallback on AI chemistry/drawing tools (`add_molecule_to_canvas`,
//!    `analyze_molecule`, `build_reaction_scheme`, `draft_experimental_section`,
//!    `compute_medchem_descriptors`) when the optional native RDKit C++ bridge is absent
//!    (including cubane `C12C3C4C1C5C2C3C45`).
//! 2. Real-time `claude` CLI `stream-json` NDJSON streaming (`thinking_delta`, partial
//!    `text_delta`, chunk-split ```` ```bondsmith_tool ```` suppression, live `Status` /
//!    `ToolStart` / `ToolFinish` ordering, and `mutated_scene` commit).

use std::sync::Arc;
use std::sync::atomic::AtomicBool;

use bondsmith_ai::tools::ToolEngine;
use bondsmith_ai::{
    AiSettings, ChatMessage, ChatRole, ProviderKind, StreamEvent, ToolContext, chat_stream,
};
use serde_json::json;

#[test]
fn pure_rust_ai_tools_draw_and_analyze_cubane_and_reaction_scheme() {
    let engine = ToolEngine::new();
    let mut ctx = ToolContext::new();

    // 1. add_molecule_to_canvas draws cubane (C8H8, 8 atoms, 12 bonds) even without RDKit.
    let add_out = engine
        .execute(
            "add_molecule_to_canvas",
            json!({
                "smiles": "C12C3C4C1C5C2C3C45",
                "label": "Cubane"
            }),
            &mut ctx,
        )
        .expect("add_molecule_to_canvas must succeed for cubane in pure Rust");
    let scene = add_out
        .mutated_scene
        .as_ref()
        .expect("add_molecule_to_canvas must return mutated_scene");
    assert_eq!(scene.atoms.len(), 8, "cubane must have 8 carbons");
    assert_eq!(scene.bonds.len(), 12, "cubane must have 12 C-C bonds");
    assert_eq!(add_out.result["formula"], "C8H8");
    for a in &scene.atoms {
        assert!(a.position.x.is_finite() && a.position.y.is_finite());
    }

    // 2. analyze_molecule returns exact monoisotopic mass & HRMS adducts for cubane.
    let an_out = engine
        .execute(
            "analyze_molecule",
            json!({ "smiles": "C12C3C4C1C5C2C3C45" }),
            &mut ctx,
        )
        .expect("analyze_molecule must succeed for cubane");
    assert_eq!(an_out.result["hill_formula"], "C8H8");
    let mono = an_out.result["monoisotopic_mass"]
        .as_f64()
        .expect("monoisotopic_mass");
    assert!((mono - 104.0626).abs() < 0.002, "cubane exact mass got {mono}");
    let mh = an_out.result["hrms_adducts"]["m_plus_h"]
        .as_f64()
        .expect("[M+H]+");
    assert!((mh - 105.0699).abs() < 0.002, "cubane [M+H]+ got {mh}");

    // 3. build_reaction_scheme compiles cleanly without RDKit.
    let scheme_out = engine
        .execute(
            "build_reaction_scheme",
            json!({
                "rows": [{
                    "items": [
                        { "type": "molecule", "smiles": "c1ccccc1Br", "label": "1" },
                        { "type": "arrow", "above": "Pd(PPh3)4, K2CO3", "below": "THF/H2O, 80 °C" },
                        { "type": "molecule", "smiles": "c1ccc(-c2ccccc2)cc1", "label": "2" }
                    ]
                }]
            }),
            &mut ctx,
        )
        .expect("build_reaction_scheme must succeed without RDKit");
    let scheme_scene = scheme_out
        .mutated_scene
        .as_ref()
        .expect("scheme mutated_scene");
    assert_eq!(scheme_scene.atoms.len(), 19);
    assert_eq!(scheme_scene.arrows.len(), 1);

    // 4. draft_experimental_section and compute_medchem_descriptors work from SMILES.
    let exp_out = engine
        .execute(
            "draft_experimental_section",
            json!({
                "compound_name": "Cubane",
                "smiles": "C12C3C4C1C5C2C3C45",
                "journal": "acs"
            }),
            &mut ctx,
        )
        .expect("draft_experimental_section must succeed");
    assert_eq!(exp_out.result["formula"], "C8H8");

    let desc_out = engine
        .execute(
            "compute_medchem_descriptors",
            json!({ "smiles": "CC(=O)Oc1ccccc1C(=O)O" }),
            &mut ctx,
        )
        .expect("compute_medchem_descriptors must succeed");
    assert!(desc_out.result["qed"].as_f64().is_some());
    assert_eq!(desc_out.result["formula"], "C9H8O4");
}

#[cfg(unix)]
#[test]
fn claude_cli_stream_json_streams_deltas_suppresses_tool_fence_and_draws_cubane() {
    use std::fs;
    use std::os::unix::fs::PermissionsExt as _;

    let dir = std::env::temp_dir().join(format!(
        "bondsmith-claude-stream-json-{}",
        std::process::id()
    ));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();

    let mock_claude = dir.join("mock-claude-stream");
    fs::write(
        &mock_claude,
        r#"#!/bin/sh
printf '%s\n' '{"type":"stream_event","event":{"type":"content_block_delta","delta":{"type":"thinking_delta","thinking":"Choosing cubane..."}}}'
printf '%s\n' '{"type":"stream_event","event":{"type":"content_block_delta","delta":{"type":"text_delta","text":"Drawing cubane (C8H8) "}}}'
printf '%s\n' '{"type":"stream_event","event":{"type":"content_block_delta","delta":{"type":"text_delta","text":"onto your canvas now.\n``"}}}'
printf '%s\n' '{"type":"stream_event","event":{"type":"content_block_delta","delta":{"type":"text_delta","text":"`bondsmith_tool\n{\"name\":\"add_molecule_to_canvas\",\"arguments\":{\"smiles\":\"C12C3C4C1C5C2C3C45\",\"label\":\"Cubane\"}}\n```\n"}}}'
printf '%s\n' '{"type":"stream_event","event":{"type":"content_block_delta","delta":{"type":"text_delta","text":"Done!"}}}'
printf '%s\n' '{"type":"result","subtype":"success","is_error":false,"result":"Drawing cubane (C8H8) onto your canvas now.\n```bondsmith_tool\n{\"name\":\"add_molecule_to_canvas\",\"arguments\":{\"smiles\":\"C12C3C4C1C5C2C3C45\",\"label\":\"Cubane\"}}\n```\nDone!"}'
exit 0
"#,
    )
    .unwrap();
    fs::set_permissions(&mock_claude, fs::Permissions::from_mode(0o755)).unwrap();

    let settings = AiSettings {
        active_provider: ProviderKind::ClaudeCli,
        claude_cli_path: Some(mock_claude.to_string_lossy().into_owned()),
        claude_cli_model: Some("claude-sonnet-5-5".to_owned()),
        ..AiSettings::default()
    };

    let mut ctx = ToolContext::new();
    let mut deltas: Vec<String> = Vec::new();
    let mut thinking_deltas: Vec<String> = Vec::new();
    let mut statuses: Vec<String> = Vec::new();
    let mut tool_events: Vec<String> = Vec::new();

    let resp = chat_stream(
        &settings,
        &[ChatMessage {
            role: ChatRole::User,
            content: "Draw cubane".to_owned(),
        }],
        &mut ctx,
        Arc::new(AtomicBool::new(false)),
        |ev| match ev {
            StreamEvent::Delta { text } => deltas.push(text),
            StreamEvent::ThinkingDelta { text } => thinking_deltas.push(text),
            StreamEvent::Status { phase } => statuses.push(phase),
            StreamEvent::ToolStart { name } => tool_events.push(format!("start:{name}")),
            StreamEvent::ToolFinish { name, .. } => tool_events.push(format!("finish:{name}")),
            _ => {}
        },
    )
    .expect("claude stream-json chat_stream must succeed");

    assert_eq!(
        thinking_deltas,
        vec!["Choosing cubane...".to_owned()],
        "expected live ThinkingDelta stream from thinking_delta"
    );

    assert!(
        statuses.iter().any(|s| s.contains("Thinking")),
        "expected Thinking status event, got {statuses:?}"
    );
    assert!(
        statuses.iter().any(|s| s.contains("Reasoning")),
        "expected Reasoning status event from thinking_delta, got {statuses:?}"
    );
    assert!(
        deltas.len() >= 2,
        "expected incremental streaming deltas (not one buffered dump), got {deltas:?}"
    );
    let combined = deltas.concat();
    assert!(combined.contains("Drawing cubane (C8H8) onto your canvas now."));
    assert!(combined.contains("Done!"));
    assert!(
        !combined.contains("bondsmith_tool") && !combined.contains("add_molecule_to_canvas"),
        "tool fence leaked into streamed deltas: {combined:?}"
    );
    assert_eq!(
        tool_events,
        vec![
            "start:add_molecule_to_canvas".to_owned(),
            "finish:add_molecule_to_canvas".to_owned()
        ]
    );
    assert_eq!(resp.tool_calls_made.len(), 1);
    assert!(resp.tool_calls_made[0].ok);
    let scene = resp
        .mutated_scene
        .as_ref()
        .expect("mutated_scene must contain cubane");
    assert_eq!(scene.atoms.len(), 8);
    assert_eq!(scene.bonds.len(), 12);

    let _ = fs::remove_dir_all(&dir);
}
