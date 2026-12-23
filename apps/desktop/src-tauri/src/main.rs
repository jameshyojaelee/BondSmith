#![cfg_attr(not(debug_assertions), windows_subsystem = "windows")]

use std::io::{self, BufReader};
use std::path::PathBuf;
use std::sync::Arc;
use std::time::Instant;

use bondsmith_ai::tools::{PrivacyTier, default_osi_vault_root};

/// Resolves the workspace root for `--mcp` confinement:
/// explicit `--workspace-root` / `--root` flag, otherwise `bondsmith_ai::tools::default_osi_vault_root()`
/// (`$OSI_VAULT_ROOT` -> `$BONDSMITH_WORKSPACE_ROOT` -> `$HOME/OSI-Vault` -> `<temp>/OSI-Vault`).
fn resolve_mcp_workspace_root(cli_override: Option<PathBuf>) -> PathBuf {
    cli_override.unwrap_or_else(default_osi_vault_root)
}

fn run_mcp_mode() {
    let mut bridge_url: Option<String> = None;
    let mut bridge_token: Option<String> = None;
    let mut discovery_file: Option<PathBuf> = None;
    let mut workspace_root_arg: Option<PathBuf> = None;
    let mut privacy_tier = PrivacyTier::SummaryOnly;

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
            "--workspace-root" | "--root" => match args.next() {
                Some(v) if !v.trim().is_empty() => workspace_root_arg = Some(PathBuf::from(v)),
                _ => {
                    eprintln!("bondsmith --mcp: {arg} requires a directory path");
                    std::process::exit(2);
                }
            },
            "--privacy" => match args.next() {
                Some(v) => match PrivacyTier::parse(&v) {
                    Ok(tier) => privacy_tier = tier,
                    Err(err) => {
                        eprintln!("bondsmith --mcp: {err}");
                        std::process::exit(2);
                    }
                },
                None => {
                    eprintln!("bondsmith --mcp: --privacy requires a value");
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
                       --workspace-root <DIR>      Confine file tools to this workspace root (alias: --root)\n\
                       --privacy <MODE>            Privacy policy: summary_only | strict_offline | open_local_default\n\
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

    let workspace_root = resolve_mcp_workspace_root(workspace_root_arg);
    let _ = std::fs::create_dir_all(&workspace_root);

    let discovery = bondsmith_ai::config::LiveBridgeDiscovery {
        url_override: bridge_url,
        token_override: bridge_token,
        discovery_file,
    };
    let mut ctx = bondsmith_ai::tools::ToolContext::new()
        .with_exporter(Arc::new(bondsmith_ai::tools::ChemRenderExporter::new()))
        .with_workspace_root(workspace_root.clone())
        .with_allowed_export_dir(workspace_root)
        .with_privacy_tier(privacy_tier)
        .with_live_bridge_discovery(discovery.clone());
    if let Some(info) = bondsmith_ai::config::discover_live_bridge(
        discovery.url_override.as_deref(),
        discovery.token_override.as_deref(),
        discovery.discovery_file.as_deref(),
    ) {
        ctx = ctx.with_live_bridge(info);
    }

    let mut server = bondsmith_ai::mcp_server::McpServer::new(ctx);
    if let Err(err) = server.serve_stdio_concurrent(BufReader::new(io::stdin()), io::stdout()) {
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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mcp_privacy_tier_parses_all_variants_and_rejects_unknown() {
        assert_eq!(
            PrivacyTier::parse("summary_only").unwrap(),
            PrivacyTier::SummaryOnly
        );
        assert_eq!(
            PrivacyTier::parse("strict_offline").unwrap(),
            PrivacyTier::StrictOffline
        );
        assert_eq!(
            PrivacyTier::parse("open_local_default").unwrap(),
            PrivacyTier::OpenLocalDefault
        );
        assert!(PrivacyTier::parse("unrestricted").is_err());
    }

    #[test]
    fn resolve_mcp_workspace_root_honors_explicit_cli_override() {
        let explicit = PathBuf::from("/custom/osi-workspace");
        assert_eq!(
            resolve_mcp_workspace_root(Some(explicit.clone())),
            explicit
        );
        let default_root = resolve_mcp_workspace_root(None);
        assert!(
            default_root.ends_with("OSI-Vault")
                || std::env::var_os("BONDSMITH_WORKSPACE_ROOT").is_some()
                || std::env::var_os("OSI_VAULT_ROOT").is_some(),
            "expected OSI-Vault default root, got {}",
            default_root.display()
        );
    }
}
