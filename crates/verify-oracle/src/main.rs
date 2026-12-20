//! `verify-oracle` CLI binary: runs V1, V4 (golden + live Python `nmrglue`), V5, V6, V7, and V8
//! and prints a concise summary scorecard (or `--json` for machine-readable CI artifacts, or
//! `--export-figures <dir>` to dump raw 600-DPI `chem-render` PNGs and Rust `nmr-dsp` parity data).

use std::path::PathBuf;
use std::process::ExitCode;

use verify_oracle::{figure_export, run_all_suites, workspace_root};

fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().collect();
    let json_mode = args.iter().any(|a| a == "--json");
    let skip_live = args.iter().any(|a| a == "--offline");

    let root = workspace_root();

    if let Some(pos) = args.iter().position(|a| a == "--export-figures") {
        let Some(dir) = args.get(pos + 1) else {
            eprintln!("usage: verify-oracle --export-figures <output_dir>");
            return ExitCode::from(1);
        };
        let out_dir = PathBuf::from(dir);
        return match figure_export::export_verification_artifacts(&root, &out_dir) {
            Ok(()) => {
                println!("exported verification artifacts to {}", out_dir.display());
                ExitCode::SUCCESS
            }
            Err(err) => {
                eprintln!("verify-oracle --export-figures error: {err}");
                ExitCode::from(1)
            }
        };
    }

    match run_all_suites(&root, !skip_live) {
        Ok(summary) => {
            if json_mode {
                println!(
                    "{}",
                    serde_json::to_string_pretty(&summary).expect("serialize summary")
                );
            } else {
                println!(
                    "BondSmith verify-oracle: {} ({} total assertions)",
                    if summary.all_passed { "PASS" } else { "FAIL" },
                    summary.total_assertions
                );
                for s in &summary.suites {
                    let status = if s.passed { "PASS" } else { "FAIL" };
                    println!(
                        "  [{status}] {:24} {:5} assertions | {:?}",
                        s.suite, s.assertions, s.metrics
                    );
                    for err in s.failures.iter().take(10) {
                        println!("         ! {err}");
                    }
                }
            }
            if summary.all_passed {
                ExitCode::SUCCESS
            } else {
                ExitCode::from(2)
            }
        }
        Err(err) => {
            eprintln!("verify-oracle error: {err}");
            ExitCode::from(1)
        }
    }
}
