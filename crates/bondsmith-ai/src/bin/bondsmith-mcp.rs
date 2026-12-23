//! `bondsmith-mcp`: Standards-compliant stdio MCP server (`2024-11-05` & `2025-03-26`)
//! exposing BondSmith's chemistry, reaction-scheme, and pure-Rust Bruker 1D NMR tools
//! to Claude Desktop, Claude Code, OpenAI Codex, Cursor, Gemini CLI, and VS Code / Windsurf.

use std::io::{self, BufReader};
use std::path::PathBuf;
use std::sync::Arc;

use bondsmith_ai::config::{LiveBridgeDiscovery, discover_live_bridge};
use bondsmith_ai::mcp_server::McpServer;
use bondsmith_ai::tools::{
    ChemRenderExporter, PrivacyTier, ToolContext, default_osi_vault_root,
};

fn resolve_workspace_root(cli_root: Option<PathBuf>) -> PathBuf {
    if let Some(root) = cli_root {
        return root;
    }
    if let Ok(v) = std::env::var("BONDSMITH_WORKSPACE_ROOT")
        && !v.trim().is_empty()
    {
        return PathBuf::from(v.trim());
    }
    if let Ok(v) = std::env::var("OSI_VAULT_ROOT")
        && !v.trim().is_empty()
    {
        return PathBuf::from(v.trim());
    }
    default_osi_vault_root()
}

fn main() {
    let mut bridge_url: Option<String> = None;
    let mut bridge_token: Option<String> = None;
    let mut discovery_file: Option<PathBuf> = None;
    let mut cli_workspace_root: Option<PathBuf> = None;
    let mut privacy_tier = PrivacyTier::SummaryOnly;

    let mut args = std::env::args().skip(1);
    while let Some(arg) = args.next() {
        match arg.as_str() {
            "--workspace-root" | "--root" => match args.next() {
                Some(v) if !v.trim().is_empty() => cli_workspace_root = Some(PathBuf::from(v)),
                _ => {
                    eprintln!("bondsmith-mcp: {arg} requires a directory path");
                    std::process::exit(2);
                }
            },
            "--privacy" => match args.next() {
                Some(v) => match PrivacyTier::parse(&v) {
                    Ok(tier) => privacy_tier = tier,
                    Err(err) => {
                        eprintln!("bondsmith-mcp: {err}");
                        std::process::exit(2);
                    }
                },
                None => {
                    eprintln!("bondsmith-mcp: --privacy requires a value");
                    std::process::exit(2);
                }
            },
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
                       --workspace-root <DIR>      Confine all file reads & exports to DIR (alias: --root)\n\
                       --privacy <TIER>            summary_only (default) | strict_offline | open_local_default\n\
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

    let workspace_root = resolve_workspace_root(cli_workspace_root);
    if let Err(err) = std::fs::create_dir_all(&workspace_root) {
        eprintln!(
            "bondsmith-mcp: failed to prepare workspace root `{}`: {err}",
            workspace_root.display()
        );
        std::process::exit(1);
    }

    let discovery = LiveBridgeDiscovery {
        url_override: bridge_url,
        token_override: bridge_token,
        discovery_file,
    };
    let mut ctx = ToolContext::new()
        .with_exporter(Arc::new(ChemRenderExporter::new()))
        .with_workspace_root(workspace_root)
        .with_privacy_tier(privacy_tier)
        .with_live_bridge_discovery(discovery.clone());
    if let Some(info) = discover_live_bridge(
        discovery.url_override.as_deref(),
        discovery.token_override.as_deref(),
        discovery.discovery_file.as_deref(),
    ) {
        ctx = ctx.with_live_bridge(info);
    }

    let mut server = McpServer::new(ctx);
    if let Err(err) = server.serve_stdio_concurrent(BufReader::new(io::stdin()), io::stdout()) {
        eprintln!("bondsmith-mcp I/O error: {err}");
        std::process::exit(1);
    }
}
