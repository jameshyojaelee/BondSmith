//! Copy-ready MCP client setup snippets and safe atomic JSON-merge installer for
//! Claude Desktop, Claude Code, OpenAI Codex, Cursor, Gemini CLI, and VS Code / Windsurf.

use std::collections::BTreeMap;
use std::fs::{self, OpenOptions};
use std::io::{Read as _, Write as _};
use std::path::{Component, Path, PathBuf};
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

/// Maximum existing MCP JSON config size read during merge (`4 MiB`).
const MAX_MCP_CONFIG_BYTES: u64 = 4 * 1024 * 1024;

/// Maximum numbered `.bak` slots scanned before refusing to overwrite backups.
const MAX_BACKUP_SLOTS: u32 = 1024;

#[cfg(unix)]
fn is_allowed_os_root_symlink(path: &Path, meta: &fs::Metadata) -> bool {
    use std::os::unix::fs::MetadataExt as _;
    meta.uid() == 0 && path.parent() == Some(Path::new("/"))
}

#[cfg(not(unix))]
fn is_allowed_os_root_symlink(_path: &Path, _meta: &fs::Metadata) -> bool {
    false
}

/// Rejects parent-directory traversals (`..`) and any leaf or non-system ancestor symlink.
pub(crate) fn reject_config_symlinks(target: &Path) -> Result<(), AiError> {
    if target
        .components()
        .any(|c| matches!(c, Component::ParentDir))
    {
        return Err(AiError::Config(format!(
            "refusing to access config path with parent-directory traversal: {}",
            target.display()
        )));
    }
    let absolute = if target.is_absolute() {
        target.to_path_buf()
    } else {
        std::env::current_dir()?.join(target)
    };
    let comps: Vec<_> = absolute.components().collect();
    if comps.iter().any(|c| matches!(c, Component::ParentDir)) {
        return Err(AiError::Config(format!(
            "refusing to access config path with parent-directory traversal: {}",
            target.display()
        )));
    }
    let mut cur = PathBuf::new();
    for (idx, comp) in comps.iter().enumerate() {
        cur.push(comp);
        if matches!(comp, Component::Prefix(_) | Component::RootDir) {
            continue;
        }
        match fs::symlink_metadata(&cur) {
            Ok(meta) if meta.file_type().is_symlink() => {
                let is_ancestor = idx + 1 < comps.len();
                if !(is_ancestor && is_allowed_os_root_symlink(&cur, &meta)) {
                    return Err(AiError::Config(format!(
                        "refusing to follow symbolic link at {}",
                        cur.display()
                    )));
                }
            }
            Ok(_) => {}
            Err(err) if err.kind() == std::io::ErrorKind::NotFound => break,
            Err(err) => return Err(AiError::Io(err)),
        }
    }
    Ok(())
}

fn read_existing_config_nofollow(path: &Path) -> Result<Option<String>, AiError> {
    match fs::symlink_metadata(path) {
        Ok(sym) => {
            if sym.file_type().is_symlink() {
                return Err(AiError::Config(format!(
                    "refusing to follow symbolic link at {}",
                    path.display()
                )));
            }
            if !sym.is_file() {
                return Err(AiError::Config(format!(
                    "refusing to read non-regular config file at {}",
                    path.display()
                )));
            }
        }
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => return Ok(None),
        Err(e) => return Err(AiError::Io(e)),
    }

    #[cfg(unix)]
    let file = {
        use std::os::unix::fs::OpenOptionsExt as _;
        OpenOptions::new()
            .read(true)
            .custom_flags(libc::O_NOFOLLOW | libc::O_NONBLOCK)
            .open(path)?
    };
    #[cfg(not(unix))]
    let file = OpenOptions::new().read(true).open(path)?;

    let md = file.metadata()?;
    if !md.is_file() {
        return Err(AiError::Config(format!(
            "refusing to read non-regular config file at {}",
            path.display()
        )));
    }
    if md.len() > MAX_MCP_CONFIG_BYTES {
        return Err(AiError::Config(format!(
            "config file {} exceeds maximum size ({MAX_MCP_CONFIG_BYTES} bytes)",
            path.display()
        )));
    }
    let mut buf = Vec::new();
    file.take(MAX_MCP_CONFIG_BYTES + 1).read_to_end(&mut buf)?;
    if buf.len() as u64 > MAX_MCP_CONFIG_BYTES {
        return Err(AiError::Config(format!(
            "config file {} exceeds maximum size ({MAX_MCP_CONFIG_BYTES} bytes)",
            path.display()
        )));
    }
    let text = String::from_utf8(buf).map_err(|e| {
        AiError::Config(format!(
            "config file {} is not valid UTF-8: {e}",
            path.display()
        ))
    })?;
    Ok(Some(text))
}

fn write_non_clobbering_private_backup(target_path: &Path, bytes: &[u8]) -> Result<PathBuf, AiError> {
    let base_name = target_path
        .file_name()
        .and_then(|n| n.to_str())
        .unwrap_or("mcp_config.json");

    for slot in 0..=MAX_BACKUP_SLOTS {
        let candidate_name = if slot == 0 {
            format!("{base_name}.bak")
        } else {
            format!("{base_name}.{slot}.bak")
        };
        let candidate = target_path.with_file_name(candidate_name);
        if let Ok(sym) = fs::symlink_metadata(&candidate) {
            if sym.file_type().is_symlink() {
                return Err(AiError::Config(format!(
                    "refusing to write backup through symbolic link at {}",
                    candidate.display()
                )));
            }
            continue;
        }
        let mut opts = OpenOptions::new();
        opts.write(true).create_new(true);
        #[cfg(unix)]
        {
            use std::os::unix::fs::OpenOptionsExt as _;
            opts.mode(0o600).custom_flags(libc::O_NOFOLLOW);
        }
        match opts.open(&candidate) {
            Ok(mut f) => {
                f.write_all(bytes)?;
                f.sync_all()?;
                drop(f);
                #[cfg(unix)]
                {
                    use std::os::unix::fs::PermissionsExt as _;
                    fs::set_permissions(&candidate, fs::Permissions::from_mode(0o600))?;
                }
                return Ok(candidate);
            }
            Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => continue,
            Err(e) => return Err(AiError::Io(e)),
        }
    }

    Err(AiError::Config(format!(
        "exhausted backup slots ({MAX_BACKUP_SLOTS}) for {}",
        target_path.display()
    )))
}

/// Safely merges `mcpServers.<server_name>` into an existing Claude Desktop / Cursor / Gemini CLI
/// / Windsurf JSON config file without clobbering unrelated keys or sibling servers.
///
/// Refuses symlinks (live or dangling) on the config path, ancestor directories, and backup paths;
/// creates a non-clobbering `0600` backup (`.bak`, `.1.bak`, ...); and writes atomically with
/// owner-only `0600` permissions via a unique `O_CREAT | O_EXCL` temporary file + rename.
pub fn merge_mcp_server_into_json_file(
    path: &Path,
    server_name: &str,
    command: &str,
    args: &[String],
    env: &BTreeMap<String, String>,
) -> Result<(), AiError> {
    let _ = merge_mcp_server_into_json_file_returning_backup(path, server_name, command, args, env)?;
    Ok(())
}

/// Identical to [`merge_mcp_server_into_json_file`], additionally returning the created
/// non-clobbering backup file path (`Some(<file>.bak)` / `Some(<file>.1.bak)`) when `path`
/// previously existed.
pub fn merge_mcp_server_into_json_file_returning_backup(
    path: &Path,
    server_name: &str,
    command: &str,
    args: &[String],
    env: &BTreeMap<String, String>,
) -> Result<Option<PathBuf>, AiError> {
    if server_name.trim().is_empty() || command.trim().is_empty() {
        return Err(AiError::Config(
            "server_name and command must be non-empty".to_owned(),
        ));
    }

    reject_config_symlinks(path)?;
    let target_path = path.to_path_buf();

    let (existing_raw, mut root): (Option<String>, Value) =
        match read_existing_config_nofollow(&target_path)? {
            Some(existing) => {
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
            }
            None => (None, Value::Object(Map::new())),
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
    // Re-check symlinks after creating any missing parent directories.
    reject_config_symlinks(&target_path)?;

    // Always tighten MCP client configs to owner-only `0600` (even when `env` is empty).
    #[cfg(unix)]
    let target_mode: u32 = 0o600;

    // Write non-clobbering private backup only AFTER all JSON/schema validations have passed.
    let backup_path = if let Some(ref existing) = existing_raw {
        Some(write_non_clobbering_private_backup(
            &target_path,
            existing.as_bytes(),
        )?)
    } else {
        None
    };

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
                .custom_flags(libc::O_NOFOLLOW)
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
    Ok(backup_path)
}
