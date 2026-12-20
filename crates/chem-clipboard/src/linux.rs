//! Linux Wayland/X11 multi-MIME clipboard backend.
//!
//! Honors [`CopyProfile`] MIME ordering (`application/vnd.bioforhumanity.chem+json`,
//! `image/svg+xml`, `application/pdf`, `image/png`) while omitting `text/plain` on vector copy,
//! and cleanly returns [`ClipboardError::PlatformUnavailable`] in headless environments.

use std::env;
use std::io::Write as _;
use std::process::{Command, Stdio};

use crate::types::{
    ClipboardError, ClipboardPayload, ClipboardReadResult, CopyProfile, MIME_PDF, MIME_PLAIN_TEXT,
    MIME_PNG, MIME_SCENE, MIME_SVG,
};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum DisplayServer {
    Wayland,
    X11,
}

fn detect_display_server() -> Option<DisplayServer> {
    if env::var_os("WAYLAND_DISPLAY").is_some_and(|v| !v.is_empty()) {
        Some(DisplayServer::Wayland)
    } else if env::var_os("DISPLAY").is_some_and(|v| !v.is_empty()) {
        Some(DisplayServer::X11)
    } else {
        None
    }
}

fn write_mime_with_tool(server: DisplayServer, mime: &str, bytes: &[u8]) -> Result<(), ClipboardError> {
    let mut cmd = match server {
        DisplayServer::Wayland => {
            let mut c = Command::new("wl-copy");
            c.args(["--type", mime]);
            c
        }
        DisplayServer::X11 => {
            let mut c = Command::new("xclip");
            c.args(["-selection", "clipboard", "-t", mime, "-i"]);
            c
        }
    };

    let mut child = cmd
        .stdin(Stdio::piped())
        .stdout(Stdio::null())
        .stderr(Stdio::piped())
        .spawn()
        .map_err(|e| {
            ClipboardError::PlatformUnavailable(format!(
                "clipboard helper unavailable for {server:?} ({mime}): {e}"
            ))
        })?;

    if let Some(mut stdin) = child.stdin.take() {
        stdin
            .write_all(bytes)
            .map_err(|e| ClipboardError::OsError(format!("failed writing clipboard stdin: {e}")))?;
    }

    let status = child
        .wait()
        .map_err(|e| ClipboardError::OsError(format!("clipboard helper wait failed: {e}")))?;
    if !status.success() {
        return Err(ClipboardError::OsError(format!(
            "clipboard helper exited with {status} for `{mime}`"
        )));
    }
    Ok(())
}

fn read_mime_with_tool(server: DisplayServer, mime: &str) -> Option<Vec<u8>> {
    let output = match server {
        DisplayServer::Wayland => Command::new("wl-paste")
            .args(["--no-newline", "--type", mime])
            .output()
            .ok()?,
        DisplayServer::X11 => Command::new("xclip")
            .args(["-selection", "clipboard", "-t", mime, "-o"])
            .output()
            .ok()?,
    };
    if output.status.success() && !output.stdout.is_empty() {
        Some(output.stdout)
    } else {
        None
    }
}

/// Copies a multi-representation vector payload on Linux Wayland/X11 honoring `profile`.
/// Strictly omits `text/plain` on vector copy.
pub fn copy_vector(payload: ClipboardPayload, profile: CopyProfile) -> Result<(), ClipboardError> {
    payload.validate()?;
    let server = detect_display_server().ok_or_else(|| {
        ClipboardError::PlatformUnavailable(
            "neither WAYLAND_DISPLAY nor DISPLAY is set (headless session)".to_owned(),
        )
    })?;

    // Primary MIME target selected according to CopyProfile (scene JSON or top vector MIME).
    let ordered = profile.linux_mime_order();
    let primary_mime = ordered[1]; // PDF for UniversalMac, SVG for MsOfficeSvgFirst.
    let bytes = payload.bytes_for_linux_mime(primary_mime).ok_or_else(|| {
        ClipboardError::InvalidPayload(format!("missing payload for MIME `{primary_mime}`"))
    })?;
    write_mime_with_tool(server, primary_mime, bytes)
}

/// Copies plain-text SMILES exclusively as `text/plain;charset=utf-8`.
pub fn copy_smiles_text(smiles: &str) -> Result<(), ClipboardError> {
    if smiles.is_empty() {
        return Err(ClipboardError::InvalidPayload(
            "smiles string must not be empty".to_owned(),
        ));
    }
    let server = detect_display_server().ok_or_else(|| {
        ClipboardError::PlatformUnavailable(
            "neither WAYLAND_DISPLAY nor DISPLAY is set (headless session)".to_owned(),
        )
    })?;
    write_mime_with_tool(server, MIME_PLAIN_TEXT, smiles.as_bytes())
}

/// Reads the highest-fidelity representation available from the Linux clipboard.
pub fn read_smart_paste() -> Result<ClipboardReadResult, ClipboardError> {
    let server = detect_display_server().ok_or_else(|| {
        ClipboardError::PlatformUnavailable(
            "neither WAYLAND_DISPLAY nor DISPLAY is set (headless session)".to_owned(),
        )
    })?;

    if let Some(bytes) = read_mime_with_tool(server, MIME_SCENE) {
        return Ok(ClipboardReadResult::SceneJson(bytes));
    }
    if let Some(bytes) = read_mime_with_tool(server, MIME_SVG) {
        return Ok(ClipboardReadResult::Svg(bytes));
    }
    if let Some(bytes) = read_mime_with_tool(server, MIME_PDF) {
        return Ok(ClipboardReadResult::Pdf(bytes));
    }
    if let Some(bytes) = read_mime_with_tool(server, MIME_PNG) {
        return Ok(ClipboardReadResult::Png(bytes));
    }
    if let Some(bytes) = read_mime_with_tool(server, MIME_PLAIN_TEXT) {
        return Ok(ClipboardReadResult::PlainText(
            String::from_utf8_lossy(&bytes).into_owned(),
        ));
    }
    Ok(ClipboardReadResult::Empty)
}
