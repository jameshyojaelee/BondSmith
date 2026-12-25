use std::collections::BTreeMap;
use std::fs;
use std::path::PathBuf;
use std::sync::atomic::{AtomicU64, Ordering};

use bondsmith_ai::config::discover_live_bridge;
use bondsmith_ai::mcp_configs::merge_mcp_server_into_json_file_returning_backup;
use bondsmith_ai::nmr_assist::{LiveNmrSnapshot, process_live_nmr_snapshot};
use bondsmith_ai::tools::{ToolContext, ToolEngine};
use chem_model::package::{load_chem_dir, save_chem_dir};
use chem_model::study::Study;
use chem_model::{AtomId, BondId, BondOrder, SceneAtom, SceneBond, SceneGraph};
use serde_json::{Value, json};

static NEXT_TEST_ID: AtomicU64 = AtomicU64::new(1);

struct ScratchDir(PathBuf);

impl ScratchDir {
    fn new(label: &str) -> Self {
        let id = NEXT_TEST_ID.fetch_add(1, Ordering::Relaxed);
        let dir = std::env::temp_dir().join(format!(
            "osi-loop-feat-studios-bs-ai-{label}-{}-{id}",
            std::process::id()
        ));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).expect("create scratch dir");
        Self(dir)
    }
}

impl Drop for ScratchDir {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

#[cfg(unix)]
#[test]
fn p0_bs_1_mcp_installer_refuses_symlinks_enforces_0600_and_rotates_backups() {
    use std::os::unix::fs::{PermissionsExt as _, symlink};

    let scratch = ScratchDir::new("mcp-installer");

    // 1. Live symlink target MUST be rejected without modifying victim file.
    let victim = scratch.0.join("victim.json");
    fs::write(&victim, "{\"untouched\":true}\n").unwrap();
    let sym_cfg = scratch.0.join("sym_mcp.json");
    symlink(&victim, &sym_cfg).unwrap();
    assert!(
        merge_mcp_server_into_json_file_returning_backup(
            &sym_cfg,
            "bondsmith",
            "/usr/local/bin/bondsmith-mcp",
            &[],
            &BTreeMap::new(),
        )
        .is_err()
    );
    assert_eq!(fs::read_to_string(&victim).unwrap(), "{\"untouched\":true}\n");

    // 2. Dangling symlink target MUST ALSO be rejected without creating target.
    let dangling_target = scratch.0.join("should_never_exist.json");
    let dangling_sym = scratch.0.join("dangling_mcp.json");
    symlink(&dangling_target, &dangling_sym).unwrap();
    assert!(
        merge_mcp_server_into_json_file_returning_backup(
            &dangling_sym,
            "bondsmith",
            "/usr/local/bin/bondsmith-mcp",
            &[],
            &BTreeMap::new(),
        )
        .is_err()
    );
    assert!(!dangling_target.exists());

    // 3. Pre-existing 0644 config is tightened to 0600 even with empty `env`, and repeat
    //    installs preserve `.bak` while creating `.1.bak` (both 0600).
    let cfg_path = scratch.0.join("mcp.json");
    let original = "{\"mcpServers\":{\"other\":{\"command\":\"npx\",\"args\":[]}}}\n";
    fs::write(&cfg_path, original).unwrap();
    fs::set_permissions(&cfg_path, fs::Permissions::from_mode(0o644)).unwrap();

    let bak1 = merge_mcp_server_into_json_file_returning_backup(
        &cfg_path,
        "bondsmith",
        "/opt/bondsmith-v1",
        &[],
        &BTreeMap::new(),
    )
    .expect("first merge")
    .expect("backup 1 path");
    assert_eq!(bak1, scratch.0.join("mcp.json.bak"));
    assert_eq!(fs::read_to_string(&bak1).unwrap(), original);
    assert_eq!(fs::metadata(&cfg_path).unwrap().permissions().mode() & 0o777, 0o600);
    assert_eq!(fs::metadata(&bak1).unwrap().permissions().mode() & 0o777, 0o600);

    let bak2 = merge_mcp_server_into_json_file_returning_backup(
        &cfg_path,
        "bondsmith",
        "/opt/bondsmith-v2",
        &[],
        &BTreeMap::new(),
    )
    .expect("second merge")
    .expect("backup 2 path");
    assert_eq!(bak2, scratch.0.join("mcp.json.1.bak"));
    // Original pre-BondSmith backup `.bak` MUST remain intact!
    assert_eq!(fs::read_to_string(&bak1).unwrap(), original);
    assert!(fs::read_to_string(&bak2).unwrap().contains("/opt/bondsmith-v1"));
    assert!(fs::read_to_string(&cfg_path).unwrap().contains("/opt/bondsmith-v2"));
    assert_eq!(fs::metadata(&bak2).unwrap().permissions().mode() & 0o777, 0o600);

    // 4. Symlinked `.2.bak` slot MUST abort immediately rather than following symlink.
    let sym_bak = scratch.0.join("mcp.json.2.bak");
    symlink(&victim, &sym_bak).unwrap();
    assert!(
        merge_mcp_server_into_json_file_returning_backup(
            &cfg_path,
            "bondsmith",
            "/opt/bondsmith-v3",
            &[],
            &BTreeMap::new(),
        )
        .is_err()
    );
    assert_eq!(fs::read_to_string(&victim).unwrap(), "{\"untouched\":true}\n");
}

#[cfg(unix)]
#[test]
fn p0_bs_2_discover_live_bridge_enforces_0600_owner_and_rejects_symlinks() {
    use std::os::unix::fs::{PermissionsExt as _, symlink};

    let scratch = ScratchDir::new("live-bridge");
    let bridge_path = scratch.0.join("live-bridge.json");
    let payload = json!({
        "url": "http://127.0.0.1:49152",
        "token": "0123456789abcdef0123456789abcdef",
        "pid": std::process::id(),
    })
    .to_string();

    // 1. Valid 0600 regular file owned by current user succeeds
    fs::write(&bridge_path, &payload).unwrap();
    fs::set_permissions(&bridge_path, fs::Permissions::from_mode(0o600)).unwrap();
    let discovered = discover_live_bridge(None, None, Some(&bridge_path));
    assert!(discovered.is_some(), "expected 0600 live-bridge.json to be accepted");

    // 2. Group/world-readable 0644 `live-bridge.json` MUST be rejected
    fs::set_permissions(&bridge_path, fs::Permissions::from_mode(0o644)).unwrap();
    assert!(
        discover_live_bridge(None, None, Some(&bridge_path)).is_none(),
        "0644 live-bridge.json must be rejected"
    );

    // 3. Symlinked `live-bridge.json` pointing to a 0600 file MUST be rejected
    fs::set_permissions(&bridge_path, fs::Permissions::from_mode(0o600)).unwrap();
    let sym_bridge = scratch.0.join("sym-live-bridge.json");
    symlink(&bridge_path, &sym_bridge).unwrap();
    assert!(
        discover_live_bridge(None, None, Some(&sym_bridge)).is_none(),
        "symlinked live-bridge.json must be rejected"
    );
}

#[test]
fn p2_bs_1_and_feature_mcp_nested_unknown_args_and_multiplet_qc_in_outputs() {
    // 1. Nested unknown key inside an MCP tool schema with `additionalProperties: false`
    //    must emit structured `UNKNOWN_ARGUMENT` JSON with `did_you_mean`.
    let engine = ToolEngine::new();
    let mut ctx = ToolContext::default();
    let bad = engine.execute(
        "generate_dft_giao_deck",
        json!({
            "engine": "orca",
            "atoms": [
                { "element": "C", "x": 0.0, "y": 0.0, "z": 0.0, "scene_atom": "a1" }
            ]
        }),
        &mut ctx,
    );
    let err = bad.expect_err("nested typo `scene_atom` must be rejected");
    let err_str = err.to_string();
    assert!(
        err_str.contains("UNKNOWN_ARGUMENT"),
        "expected structured UNKNOWN_ARGUMENT error, got: {err_str}"
    );
    assert!(
        err_str.contains("scene_atom_id"),
        "expected did_you_mean suggestion `scene_atom_id`, got: {err_str}"
    );

    // 2. `auto_assign_nmr` surfaces `multiplet_qc` and flags overlapping integration windows
    //    (use a pure-Rust ethanol SceneGraph so this test runs cleanly even without libchem_rdkit).
    let mut ethanol = SceneGraph::new("acs_journal_14_4pt");
    let mut c1 = SceneAtom::new(AtomId(1), "C", 0.0, 0.0);
    c1.implicit_h = 3;
    let mut c2 = SceneAtom::new(AtomId(2), "C", 14.4, 0.0);
    c2.implicit_h = 2;
    let mut o3 = SceneAtom::new(AtomId(3), "O", 28.8, 0.0);
    o3.implicit_h = 1;
    ethanol.atoms.extend([c1, c2, o3]);
    ethanol.bonds.extend([
        SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Single),
        SceneBond::new(BondId(2), AtomId(2), AtomId(3), BondOrder::Single),
    ]);
    ctx.active_scene = Some(ethanol);
    let assign_out = engine
        .execute(
            "auto_assign_nmr",
            json!({
                "nucleus": "1H",
                "multiplets": [
                    { "id": "M1", "ppm_center": 3.68, "ppm_range": [3.78, 3.55], "multiplicity": "q", "integral": 2.0 },
                    { "id": "M2", "ppm_center": 3.60, "ppm_range": [3.65, 3.50], "multiplicity": "s", "integral": 1.0 },
                    { "id": "M3", "ppm_center": 1.22, "ppm_range": [1.28, 1.16], "multiplicity": "t", "integral": 3.0 }
                ]
            }),
            &mut ctx,
        )
        .expect("auto_assign_nmr succeeds and reports multiplet_qc");
    let qc = &assign_out.result["multiplet_qc"];
    assert!(qc.is_object(), "expected multiplet_qc object in auto_assign_nmr output");
    assert_eq!(qc["overlapping_pairs"].as_u64(), Some(1));

    // 3. `process_live_nmr_snapshot` attaches `multiplet_qc` and finite `snr`
    let n = 2048;
    let ppm_axis: Vec<f64> = (0..n).map(|i| 10.0 - (i as f64 / n as f64) * 10.0).collect();
    let intensity: Vec<f64> = ppm_axis
        .iter()
        .map(|&p| {
            let d1 = (p - 7.20) / 0.004;
            let d2 = (p - 2.35) / 0.004;
            80.0 / (1.0 + d1 * d1) + 120.0 / (1.0 + d2 * d2)
        })
        .collect();
    let snap = LiveNmrSnapshot {
        experiment_title: Some("Clean Toluene".to_owned()),
        nucleus: "1H".to_owned(),
        solvent: "CD3OD".to_owned(),
        spectrometer_mhz: 500.0,
        temperature_k: Some(298.15),
        is_dept_or_phase_edited: false,
        ph0_deg: 0.0,
        ph1_deg: 0.0,
        manual_shift_delta_ppm: 0.0,
        baseline_applied: true,
        ppm_axis,
        offset_ppm: Some(10.0),
        sw_ppm: Some(10.0),
        intensity,
    };
    let summary = process_live_nmr_snapshot(&snap, 50).expect("live snapshot");
    assert!(summary.snr.is_finite());
    assert!(summary.multiplet_qc.is_some());
    let serialized: Value = serde_json::to_value(&summary).unwrap();
    assert!(serialized["snr"].is_number());
    assert!(serialized["multiplet_qc"].is_object());
}

#[test]
fn p2_bs_2_chem_package_rejects_active_preview_svg_and_symlinked_chem_dir() {
    let scratch = ScratchDir::new("chem-pkg");
    let pkg_dir = scratch.0.join("study.chem");

    let mut study = Study::new("Safety Study");
    study.preview_svg = Some("<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 10 10\"><rect width=\"5\" height=\"5\"/></svg>".to_owned());
    save_chem_dir(&study, &pkg_dir).expect("save clean .chem dir");
    assert!(load_chem_dir(&pkg_dir).is_ok());

    // Tamper preview.svg with active XSS payloads -> MUST fail closed
    for malicious_svg in [
        "<svg xmlns=\"http://www.w3.org/2000/svg\"><script>alert(1)</script></svg>",
        "<svg xmlns=\"http://www.w3.org/2000/svg\"><svg:script>alert(1)</svg:script></svg>",
        "<svg xmlns=\"http://www.w3.org/2000/svg\" onload=\"alert(1)\"></svg>",
        "<svg xmlns=\"http://www.w3.org/2000/svg\"><foreignObject><div>x</div></foreignObject></svg>",
        "<svg xmlns=\"http://www.w3.org/2000/svg\"><image href=\"https://evil.example/x.png\"/></svg>",
    ] {
        fs::write(pkg_dir.join("preview.svg"), malicious_svg).unwrap();
        assert!(
            load_chem_dir(&pkg_dir).is_err(),
            "malicious preview.svg must be rejected: {malicious_svg}"
        );
    }

    // Restore safe preview.svg and verify symlinked `.chem` root directory is refused
    fs::write(
        pkg_dir.join("preview.svg"),
        "<svg xmlns=\"http://www.w3.org/2000/svg\"></svg>",
    )
    .unwrap();
    assert!(load_chem_dir(&pkg_dir).is_ok());

    #[cfg(unix)]
    {
        let sym_pkg = scratch.0.join("sym.chem");
        std::os::unix::fs::symlink(&pkg_dir, &sym_pkg).unwrap();
        assert!(load_chem_dir(&sym_pkg).is_err());
    }
}
