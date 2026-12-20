//! Unified Multi-Oracle Verification Test Suite (`V1`, `V4`, `V5`, `V6`, `V7`, `V8`).

use verify_oracle::{
    run_all_suites, v1_chemistry, v4_v5_nmr, v6_synthetic, v7_layout_render, v8_perf,
    workspace_root,
};

fn rdkit_required() -> bool {
    std::env::var("BONDSMITH_REQUIRE_RDKIT").as_deref() == Ok("1")
}

fn rdkit_available() -> bool {
    chem_rdkit_bridge::RdkitBridge::discover().is_ok()
}

fn live_python_available(root: &std::path::Path) -> bool {
    root.join(".venv-oracle/bin/python").is_file()
}

#[test]
fn v1_chemistry_oracle_all_601_molecules() {
    if !rdkit_available() && !rdkit_required() {
        eprintln!("Skipping V1 RDKit oracle (libchem_rdkit not present; set BONDSMITH_REQUIRE_RDKIT=1 to enforce)");
        return;
    }
    let oracle_root = workspace_root().join("tests/oracle");
    let report = v1_chemistry::run_v1_chemistry(&oracle_root).expect("run V1");
    eprintln!("V1 report: {} assertions | {:?}", report.assertions, report.metrics);
    for f in report.failures.iter().take(10) {
        eprintln!("  V1 FAIL: {f}");
    }
    assert!(report.passed, "V1 had {} failures", report.failures.len());
    assert!(
        report.assertions >= 5000,
        "expected >= 5000 V1 assertions, got {}",
        report.assertions
    );
}

#[test]
fn v4_nmrglue_golden_and_live_python() {
    let root = workspace_root();
    let oracle_root = root.join("tests/oracle");

    let golden = v4_v5_nmr::run_v4_nmrglue_golden(&oracle_root).expect("run V4 golden");
    eprintln!("V4 golden: {} assertions | {:?}", golden.assertions, golden.metrics);
    assert!(golden.passed, "V4 golden failures: {:?}", golden.failures);
    assert!(golden.assertions >= 1000);

    if !live_python_available(&root)
        && std::env::var("BONDSMITH_REQUIRE_LIVE_PYTHON").as_deref() != Ok("1")
    {
        eprintln!("Skipping V4 live Python nmrglue (.venv-oracle not present on stock CI runner)");
        return;
    }
    let live = v4_v5_nmr::run_v4_live_python_nmrglue(&root).expect("run V4 live Python nmrglue");
    eprintln!("V4 live Python nmrglue: {} assertions | {:?}", live.assertions, live.metrics);
    assert!(live.passed, "V4 live failures: {:?}", live.failures);
    assert!(live.assertions >= 40);
}

#[test]
fn v5_bmrb_topspin_1r_parity() {
    let oracle_root = workspace_root().join("tests/oracle");
    let report = v4_v5_nmr::run_v5_bmrb_topspin(&oracle_root).expect("run V5");
    eprintln!("V5 BMRB TopSpin 1r: {} assertions | {:?}", report.assertions, report.metrics);
    assert!(report.passed, "V5 failures: {:?}", report.failures);
}

#[test]
fn v6_synthetic_120_cases() {
    let oracle_root = workspace_root().join("tests/oracle");
    let report = v6_synthetic::run_v6_synthetic_nmr(&oracle_root).expect("run V6");
    eprintln!("V6 synthetic: {} assertions | {:?}", report.assertions, report.metrics);
    assert!(report.passed, "V6 failures: {:?}", report.failures);
    assert!(report.assertions >= 2000);
}

#[test]
fn v7_layout_render_and_clipboard_parity() {
    if !rdkit_available() && !rdkit_required() {
        eprintln!("Skipping V7 RDKit layout/render oracle (libchem_rdkit not present; set BONDSMITH_REQUIRE_RDKIT=1 to enforce)");
        return;
    }
    let root = workspace_root();
    let report = v7_layout_render::run_v7_layout_render(&root).expect("run V7");
    eprintln!("V7 layout/render/clipboard: {} assertions | {:?}", report.assertions, report.metrics);
    for f in report.failures.iter().take(10) {
        eprintln!("  V7 FAIL: {f}");
    }
    assert!(report.passed, "V7 failures: {:?}", report.failures);
    assert!(
        report.assertions >= 120,
        "expected >= 120 V7 assertions, got {}",
        report.assertions
    );
}

#[test]
fn v8_latency_gate_smoke() {
    let report = v8_perf::run_v8_latency_gates();
    eprintln!("V8 latency gates: {:?}", report.metrics);
    assert!(report.passed, "V8 failures: {:?}", report.failures);
}

#[test]
fn unified_scorecard_exceeds_13000_assertions() {
    let root = workspace_root();
    if !rdkit_available() && !rdkit_required() {
        eprintln!("Skipping full unified RDKit scorecard (libchem_rdkit not present; V4/V5/V6/V8 verified above)");
        return;
    }
    let include_live_python = live_python_available(&root);
    let summary = run_all_suites(&root, include_live_python).expect("run all suites");
    eprintln!(
        "=== UNIFIED VERIFY-ORACLE SCORECARD: {} ({} total assertions) ===",
        if summary.all_passed { "PASS" } else { "FAIL" },
        summary.total_assertions
    );
    for s in &summary.suites {
        eprintln!(
            "  [{}] {:24} {:5} assertions | {:?}",
            if s.passed { "PASS" } else { "FAIL" },
            s.suite,
            s.assertions,
            s.metrics
        );
    }
    assert!(summary.all_passed);
    assert!(
        summary.total_assertions >= 13_000,
        "expected >= 13,000 unified assertions, got {}",
        summary.total_assertions
    );
}
