#![cfg_attr(not(debug_assertions), windows_subsystem = "windows")]

use std::time::Instant;

fn main() {
    let launched_at = Instant::now();

    // CRITICAL: Must execute while single-threaded BEFORE GTK/Tauri initialization.
    let linux_guard_report = bondsmith_desktop_lib::linux_guard::configure_linux_webkit_quirks();

    // Fast headless cold-start benchmark flag (measures pure-Rust startup + initial ACS BSDS compile
    // without blocking on lazy background RDKit initialization).
    if std::env::args().any(|a| a == "--benchmark-startup") {
        let mut core = bondsmith_desktop_lib::backend::EngineCore::new();
        let bsds = core
            .encode_active_scene_bsds(None)
            .expect("initial pure-Rust ACS BSDS compile");
        let _bg = chem_rdkit_bridge::init_in_background();
        let elapsed_ms = launched_at.elapsed().as_secs_f64() * 1000.0;
        println!(
            "BONDSMITH_COLD_START_CORE_MS={elapsed_ms:.2} BSDS_BYTES={} RDKIT_BLOCKED=false",
            bsds.len()
        );
        return;
    }

    bondsmith_desktop_lib::run(linux_guard_report, launched_at);
}
