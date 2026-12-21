#![cfg_attr(not(debug_assertions), windows_subsystem = "windows")]

use std::io::{self, BufReader};
use std::path::PathBuf;
use std::sync::Arc;
use std::time::Instant;

fn run_mcp_mode() {
    let mut bridge_url: Option<String> = None;
    let mut bridge_token: Option<String> = None;
    let mut discovery_file: Option<PathBuf> = None;

    let mut args = std::env::args().skip(2);
    while let Some(arg) = args.next() {
        match arg.as_str() {
            "--live-bridge-url" => match args.next() {
                Some(v) => bridge_url = Some(v),
                None => {
                    eprintln!("bondsmith --mcp: --live-bridge-url requires a value");
                    std::process::exit(2);
                }
            },
            "--live-bridge-token" => match args.next() {
                Some(v) => bridge_token = Some(v),
                None => {
                    eprintln!("bondsmith --mcp: --live-bridge-token requires a value");
                    std::process::exit(2);
                }
            },
            "--bridge-file" => match args.next() {
                Some(v) => discovery_file = Some(PathBuf::from(v)),
                None => {
                    eprintln!("bondsmith --mcp: --bridge-file requires a value");
                    std::process::exit(2);
                }
            },
            "--version" | "-V" => {
                println!("bondsmith-mcp {}", env!("CARGO_PKG_VERSION"));
                return;
            }
            "--help" | "-h" => {
                println!(
                    "bondsmith-desktop --mcp {}\n\
                     BondSmith Model Context Protocol (MCP) stdio server.\n\n\
                     OPTIONS:\n\
                       --live-bridge-url <URL>     Loopback URL of running BondSmith desktop window\n\
                       --live-bridge-token <TOKEN> Bearer token for live bridge updates\n\
                       --bridge-file <PATH>        Custom live-bridge.json discovery file\n\
                       -V, --version               Print version\n\
                       -h, --help                  Print help",
                    env!("CARGO_PKG_VERSION")
                );
                return;
            }
            other => {
                eprintln!("bondsmith --mcp: unknown argument `{other}` (run with --help)");
                std::process::exit(2);
            }
        }
    }

    let discovery = bondsmith_ai::config::LiveBridgeDiscovery {
        url_override: bridge_url,
        token_override: bridge_token,
        discovery_file,
    };
    let mut ctx = bondsmith_ai::tools::ToolContext::new()
        .with_exporter(Arc::new(bondsmith_ai::tools::ChemRenderExporter::new()))
        .with_live_bridge_discovery(discovery.clone());
    if let Some(info) = bondsmith_ai::config::discover_live_bridge(
        discovery.url_override.as_deref(),
        discovery.token_override.as_deref(),
        discovery.discovery_file.as_deref(),
    ) {
        ctx = ctx.with_live_bridge(info);
    }

    let mut server = bondsmith_ai::mcp_server::McpServer::new(ctx);
    let stdin = io::stdin();
    let stdout = io::stdout();
    if let Err(err) = server.serve_stdio(BufReader::new(stdin.lock()), stdout.lock()) {
        eprintln!("bondsmith --mcp I/O error: {err}");
        std::process::exit(1);
    }
}

fn main() {
    // Multi-call binary: `--mcp` runs the stdio MCP server directly without initializing GUI/Tauri.
    if std::env::args().nth(1).as_deref() == Some("--mcp") {
        run_mcp_mode();
        return;
    }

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
