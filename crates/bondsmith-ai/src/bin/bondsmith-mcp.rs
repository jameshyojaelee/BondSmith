//! `bondsmith-mcp`: Standards-compliant stdio MCP server (`2024-11-05` & `2025-03-26`)
//! exposing BondSmith's chemistry, reaction-scheme, and pure-Rust Bruker 1D NMR tools
//! to Claude Desktop, Claude Code, OpenAI Codex, Cursor, Gemini CLI, and VS Code / Windsurf.

use std::io::{self, BufReader};
use std::path::PathBuf;
use std::sync::Arc;

use bondsmith_ai::config::{LiveBridgeDiscovery, discover_live_bridge};
use bondsmith_ai::mcp_server::McpServer;
use bondsmith_ai::tools::{ChemRenderExporter, ToolContext};

fn main() {
    let mut bridge_url: Option<String> = None;
    let mut bridge_token: Option<String> = None;
    let mut discovery_file: Option<PathBuf> = None;

    let mut args = std::env::args().skip(1);
    while let Some(arg) = args.next() {
        match arg.as_str() {
            "--live-bridge-url" => match args.next() {
                Some(v) => bridge_url = Some(v),
                None => {
                    eprintln!("bondsmith-mcp: --live-bridge-url requires a value");
                    std::process::exit(2);
                }
            },
            "--live-bridge-token" => match args.next() {
                Some(v) => bridge_token = Some(v),
                None => {
                    eprintln!("bondsmith-mcp: --live-bridge-token requires a value");
                    std::process::exit(2);
                }
            },
            "--bridge-file" => match args.next() {
                Some(v) => discovery_file = Some(PathBuf::from(v)),
                None => {
                    eprintln!("bondsmith-mcp: --bridge-file requires a value");
                    std::process::exit(2);
                }
            },
            "--version" | "-V" => {
                println!("bondsmith-mcp {}", env!("CARGO_PKG_VERSION"));
                return;
            }
            "--help" | "-h" => {
                println!(
                    "bondsmith-mcp {}\n\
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
                eprintln!("bondsmith-mcp: unknown argument `{other}` (run with --help)");
                std::process::exit(2);
            }
        }
    }

    let discovery = LiveBridgeDiscovery {
        url_override: bridge_url,
        token_override: bridge_token,
        discovery_file,
    };
    let mut ctx = ToolContext::new()
        .with_exporter(Arc::new(ChemRenderExporter::new()))
        .with_live_bridge_discovery(discovery.clone());
    if let Some(info) = discover_live_bridge(
        discovery.url_override.as_deref(),
        discovery.token_override.as_deref(),
        discovery.discovery_file.as_deref(),
    ) {
        ctx = ctx.with_live_bridge(info);
    }

    let mut server = McpServer::new(ctx);
    let stdin = io::stdin();
    let stdout = io::stdout();
    if let Err(err) = server.serve_stdio(BufReader::new(stdin.lock()), stdout.lock()) {
        eprintln!("bondsmith-mcp I/O error: {err}");
        std::process::exit(1);
    }
}
