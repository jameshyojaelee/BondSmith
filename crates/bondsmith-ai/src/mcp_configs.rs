//! Copy-ready MCP client setup snippets and safe atomic JSON-merge installer for
//! Claude Desktop, Claude Code, OpenAI Codex, Cursor, Gemini CLI, and VS Code / Windsurf.

use std::collections::BTreeMap;
use std::fs::{self, OpenOptions};
use std::io::Write as _;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};

use serde::{Deserialize, Serialize};
use serde_json::{Map, Value, json};

use crate::error::AiError;

static NEXT_CFG_TMP_SEQ: AtomicU64 = AtomicU64::new(0);

/// Supported external MCP host clients.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum McpClientKind {
    ClaudeDesktop,
    ClaudeCode,
    OpenAiCodex,
    Cursor,
    GeminiCli,
    VsCodeWindsurf,
    Windsurf,
}

/// Generated setup snippet for a specific external MCP client.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct McpClientSnippet {
    pub client: McpClientKind,
    pub display_name: String,
    pub format: String,
    pub config_path_hint: String,
    pub snippet: String,
}

fn shell_quote_cli_arg(arg: &str) -> String {
    if !arg.is_empty()
        && arg.bytes().all(|b| {
            b.is_ascii_alphanumeric() || matches!(b, b'/' | b'.' | b'_' | b'-' | b':')
        })
    {
        return arg.to_owned();
    }
    #[cfg(windows)]
    {
        format!("\"{}\"", arg.replace('"', "\\\""))
    }
    #[cfg(not(windows))]
    {
        format!("'{}'", arg.replace('\'', "'\\''"))
    }
}

/// Generates copy-ready MCP setup snippets for all major clients (Claude Desktop, Claude Code,
/// OpenAI Codex, Cursor, Gemini CLI, VS Code, and Windsurf).
#[must_use]
pub fn generate_all_client_snippets(mcp_binary_path: &str) -> Vec<McpClientSnippet> {
    let bin = if mcp_binary_path.trim().is_empty() {
        "bondsmith-mcp"
    } else {
        mcp_binary_path.trim()
    };

    let standard_mcp_json = serde_json::to_string_pretty(&json!({
        "mcpServers": {
            "bondsmith": {
                "command": bin,
                "args": []
            }
        }
    }))
    .unwrap_or_default();

    let vscode_json = serde_json::to_string_pretty(&json!({
        "servers": {
            "bondsmith": {
                "type": "stdio",
                "command": bin,
                "args": []
            }
        }
    }))
    .unwrap_or_default();

    let codex_toml = format!(
        "[mcp_servers.bondsmith]\ncommand = {}\nargs = []\n",
        serde_json::to_string(bin).unwrap_or_else(|_| "\"bondsmith-mcp\"".to_owned())
    );

    let quoted_bin = shell_quote_cli_arg(bin);
    let claude_code_cli = format!("claude mcp add bondsmith -- {quoted_bin}");

    vec![
        McpClientSnippet {
            client: McpClientKind::ClaudeDesktop,
            display_name: "Claude Desktop".to_owned(),
            format: "json".to_owned(),
            config_path_hint:
                "~/Library/Application Support/Claude/claude_desktop_config.json (macOS) | %APPDATA%\\Claude\\claude_desktop_config.json (Windows)"
                    .to_owned(),
            snippet: standard_mcp_json.clone(),
        },
        McpClientSnippet {
            client: McpClientKind::ClaudeCode,
            display_name: "Claude Code CLI".to_owned(),
            format: "shell".to_owned(),
            config_path_hint: "Run in terminal (or ~/.claude.json)".to_owned(),
            snippet: claude_code_cli,
        },
        McpClientSnippet {
            client: McpClientKind::OpenAiCodex,
            display_name: "OpenAI Codex CLI".to_owned(),
            format: "toml".to_owned(),
            config_path_hint: "~/.codex/config.toml".to_owned(),
            snippet: codex_toml,
        },
        McpClientSnippet {
            client: McpClientKind::Cursor,
            display_name: "Cursor".to_owned(),
            format: "json".to_owned(),
            config_path_hint: "~/.cursor/mcp.json".to_owned(),
            snippet: standard_mcp_json.clone(),
        },
        McpClientSnippet {
            client: McpClientKind::GeminiCli,
            display_name: "Gemini CLI".to_owned(),
            format: "json".to_owned(),
            config_path_hint: "~/.gemini/settings.json".to_owned(),
            snippet: standard_mcp_json.clone(),
        },
        McpClientSnippet {
            client: McpClientKind::VsCodeWindsurf,
            display_name: "VS Code".to_owned(),
            format: "json".to_owned(),
            config_path_hint: ".vscode/mcp.json".to_owned(),
            snippet: vscode_json,
        },
        McpClientSnippet {
            client: McpClientKind::Windsurf,
            display_name: "Windsurf".to_owned(),
            format: "json".to_owned(),
            config_path_hint: "~/.codeium/windsurf/mcp_config.json".to_owned(),
            snippet: standard_mcp_json,
        },
    ]
}

/// Safely merges `mcpServers.<server_name>` into an existing Claude Desktop / Cursor / Gemini CLI
/// / Windsurf JSON config file without clobbering unrelated keys or sibling servers.
///
/// Validates JSON before writing `<path>.bak`, preserves symlinks by resolving the target file,
/// preserves existing file permissions (or enforces `0600` on new files / configs with `env`),
/// and writes atomically via a unique `O_CREAT | O_EXCL` temporary file + rename.
pub fn merge_mcp_server_into_json_file(
    path: &Path,
    server_name: &str,
    command: &str,
    args: &[String],
    env: &BTreeMap<String, String>,
) -> Result<(), AiError> {
    if server_name.trim().is_empty() || command.trim().is_empty() {
        return Err(AiError::Config(
            "server_name and command must be non-empty".to_owned(),
        ));
    }

    // Resolve symlinks so writing replaces the symlink target rather than breaking the symlink.
    let target_path: PathBuf = if path.exists() {
        fs::canonicalize(path).unwrap_or_else(|_| path.to_path_buf())
    } else if path.symlink_metadata().is_ok() {
        // Dangling symlink: resolve relative to symlink parent so we create the intended target.
        match fs::read_link(path) {
            Ok(link_target) if link_target.is_absolute() => link_target,
            Ok(link_target) => path
                .parent()
                .map(|p| p.join(&link_target))
                .unwrap_or(link_target),
            Err(_) => path.to_path_buf(),
        }
    } else {
        path.to_path_buf()
    };

    let existed = target_path.exists();
    #[cfg(unix)]
    let existing_mode: Option<u32> = if existed {
        use std::os::unix::fs::PermissionsExt as _;
        Some(fs::metadata(&target_path)?.permissions().mode() & 0o777)
    } else {
        None
    };

    let (existing_raw, mut root): (Option<String>, Value) = if existed {
        let existing = fs::read_to_string(&target_path)?;
        let parsed = if existing.trim().is_empty() {
            Value::Object(Map::new())
        } else {
            serde_json::from_str(&existing).map_err(|e| {
                AiError::Config(format!(
                    "refusing to overwrite malformed JSON at {}: {e}",
                    target_path.display()
                ))
            })?
        };
        (Some(existing), parsed)
    } else {
        (None, Value::Object(Map::new()))
    };

    // Validate top-level object and `mcpServers` BEFORE touching `<file>.bak`.
    let root_obj = root.as_object_mut().ok_or_else(|| {
        AiError::Config(format!(
            "expected top-level JSON object in {}",
            target_path.display()
        ))
    })?;

    let servers = root_obj
        .entry("mcpServers")
        .or_insert_with(|| Value::Object(Map::new()))
        .as_object_mut()
        .ok_or_else(|| {
            AiError::Config(format!(
                "`mcpServers` in {} is not a JSON object",
                target_path.display()
            ))
        })?;

    let mut entry = Map::new();
    entry.insert("command".to_owned(), Value::String(command.to_owned()));
    entry.insert(
        "args".to_owned(),
        Value::Array(args.iter().cloned().map(Value::String).collect()),
    );
    if !env.is_empty() {
        let env_map: Map<String, Value> = env
            .iter()
            .map(|(k, v)| (k.clone(), Value::String(v.clone())))
            .collect();
        entry.insert("env".to_owned(), Value::Object(env_map));
    }
    servers.insert(server_name.to_owned(), Value::Object(entry));

    if let Some(parent) = target_path.parent()
        && !parent.as_os_str().is_empty()
    {
        fs::create_dir_all(parent)?;
    }

    #[cfg(unix)]
    let target_mode: u32 = match existing_mode {
        Some(m) if !env.is_empty() => m & 0o600,
        Some(m) => m,
        None => 0o600,
    };

    // Write backup only AFTER all JSON/schema validations have passed.
    if let Some(ref existing) = existing_raw {
        let backup = target_path.with_file_name(format!(
            "{}.bak",
            target_path
                .file_name()
                .and_then(|n| n.to_str())
                .unwrap_or("mcp_config.json")
        ));
        write_file_with_mode(&backup, existing.as_bytes(), {
            #[cfg(unix)]
            {
                existing_mode.unwrap_or(0o600)
            }
            #[cfg(not(unix))]
            {
                0o600
            }
        })?;
    }

    let rendered = format!("{}\n", serde_json::to_string_pretty(&root)?);
    let seq = NEXT_CFG_TMP_SEQ.fetch_add(1, Ordering::Relaxed);
    let tmp_name = format!(
        "{}.tmp-{}-{seq}",
        target_path
            .file_name()
            .and_then(|n| n.to_str())
            .unwrap_or("mcp_config.json"),
        std::process::id()
    );
    let tmp = target_path.with_file_name(tmp_name);

    let write_and_swap = || -> std::io::Result<()> {
        #[cfg(unix)]
        let mut f = {
            use std::os::unix::fs::OpenOptionsExt as _;
            OpenOptions::new()
                .write(true)
                .create_new(true)
                .mode(target_mode)
                .open(&tmp)?
        };
        #[cfg(not(unix))]
        let mut f = OpenOptions::new().write(true).create_new(true).open(&tmp)?;
        f.write_all(rendered.as_bytes())?;
        f.sync_all()?;
        drop(f);
        fs::rename(&tmp, &target_path)
    };
    if let Err(e) = write_and_swap() {
        // Never leave a stray `<name>.tmp-<pid>-<seq>` next to the user's config on failure.
        let _ = fs::remove_file(&tmp);
        return Err(AiError::Io(e));
    }
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt as _;
        fs::set_permissions(&target_path, fs::Permissions::from_mode(target_mode))?;
    }
    Ok(())
}

fn write_file_with_mode(path: &Path, bytes: &[u8], mode: u32) -> Result<(), AiError> {
    #[cfg(unix)]
    {
        use std::os::unix::fs::{OpenOptionsExt as _, PermissionsExt as _};
        let mut f = OpenOptions::new()
            .create(true)
            .write(true)
            .truncate(true)
            .mode(mode)
            .open(path)?;
        f.write_all(bytes)?;
        f.sync_all()?;
        fs::set_permissions(path, fs::Permissions::from_mode(mode))?;
        Ok(())
    }
    #[cfg(not(unix))]
    {
        let _ = mode;
        fs::write(path, bytes)?;
        Ok(())
    }
}
