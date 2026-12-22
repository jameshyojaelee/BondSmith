//! Byte payloads handed to `plugin:osi-platform|*`: share sheet, multi-UTI clipboard, handoff.

use std::fs;
use std::io::{BufRead as _, BufReader, Read as _};
use std::path::Path;
use std::time::Instant;

use base64::Engine as _;
use base64::engine::general_purpose::STANDARD as BASE64;
use chem_clipboard::{UTI_SCENE, serialize_ios_clipboard};
use chem_model::SceneGraph;
use serde::Serialize;
use uuid::Uuid;

use crate::backend::{EngineCore, StudyStateDto, TempDirGuard};
use crate::commands::is_valid_inchikey;
use crate::scheme_ops::fragment_is_empty;
use crate::state::resolve_system_symlink;

/// Mirror of `MultiUtiClipboardPayload` in `osiBridge.ts` and `tauri-plugin-osi-platform`.
///
/// Every field is optional on the host side, so a misspelled key would not be an error there but
/// an empty pasteboard: keep the camelCase names in sync.
#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct MultiUtiClipboardPayload {
    #[serde(skip_serializing_if = "Option::is_none")]
    pub pdf_base64: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub svg_string: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub png_base64: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub plain_text: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub custom_uti: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub custom_data_base64: Option<String>,
}

/// Mirror of `ExportPayloadBytesDto` in `client.ts`.
#[derive(Debug, Clone, Serialize)]
pub struct ExportPayloadBytesDto {
    pub suggested_name: String,
    pub bytes_base64: String,
    pub mime_type: String,
    pub elapsed_ms: f64,
    pub study: Option<StudyStateDto>,
}

impl ExportPayloadBytesDto {
    fn new(suggested_name: String, extension: &str, bytes: &[u8], started: Instant) -> Self {
        Self {
            suggested_name,
            bytes_base64: BASE64.encode(bytes),
            mime_type: mime_for_extension(extension).to_owned(),
            elapsed_ms: started.elapsed().as_secs_f64() * 1000.0,
            study: None,
        }
    }
}

fn mime_for_extension(extension: &str) -> &'static str {
    match extension {
        "svg" => "image/svg+xml",
        "pdf" => "application/pdf",
        "png" => "image/png",
        "chemz" => "application/zip",
        "cdxml" => "chemical/x-cdxml",
        "cdx" => "chemical/x-cdx",
        "mol" => "chemical/x-mdl-molfile",
        "sdf" => "chemical/x-mdl-sdfile",
        "xyz" => "chemical/x-xyz",
        _ => "application/octet-stream",
    }
}

fn file_stem_from_label(label: &str, fallback: &str) -> String {
    let clean: String = label
        .chars()
        .map(|c| {
            if c.is_ascii_alphanumeric() || c == '-' || c == '_' {
                c
            } else {
                '_'
            }
        })
        .take(64)
        .collect();
    match clean.trim_matches('_') {
        "" => fallback.to_owned(),
        stem => stem.to_owned(),
    }
}

/// Lets an engine function that writes a file produce bytes, via a private temp directory that is
/// removed again even when the export fails.
fn bytes_via_temp_file<T>(
    file_name: &str,
    write: impl FnOnce(&Path) -> Result<T, String>,
) -> Result<Vec<u8>, String> {
    let dir = resolve_system_symlink(&std::env::temp_dir())
        .join(format!("bondsmith-export-{}", Uuid::now_v7()));
    fs::create_dir_all(&dir).map_err(|e| format!("cannot create export folder: {e}"))?;
    let dir = TempDirGuard::new(dir);
    let path = dir.path().join(file_name);
    write(&path)?;
    fs::read(&path).map_err(|e| format!("cannot read exported file: {e}"))
}

/// What `export_payload_bytes` renders, plus the options that apply to it.
#[derive(Debug, Clone, Default)]
pub struct ExportRequest {
    pub kind: String,
    pub format: String,
    pub transparent_bg: Option<bool>,
    pub outline_text: Option<bool>,
    pub dpi: Option<u32>,
    pub inset_ppm_high: Option<f64>,
    pub inset_ppm_low: Option<f64>,
    pub include_hydrogens: Option<bool>,
}

/// Renders the active structure, spectrum, interchange file or 3D conformer.
pub fn export_bytes(
    engine: &mut EngineCore,
    req: &ExportRequest,
) -> Result<ExportPayloadBytesDto, String> {
    let started = Instant::now();
    let format = req.format.trim().to_ascii_lowercase();
    let label = engine.properties.label.clone();
    match req.kind.as_str() {
        "structure" => {
            let ext = match format.as_str() {
                "pdf" | "pdf14" => "pdf",
                "png" | "png600" => "png",
                "svg" => "svg",
                _ => return Err(format!("unsupported structure export format `{format}`")),
            };
            let name = format!("{}.{ext}", file_stem_from_label(&label, "structure"));
            let bytes = bytes_via_temp_file(&name, |path| {
                engine.export_structure_with_options(
                    ext,
                    path,
                    req.transparent_bg.unwrap_or(true),
                    req.outline_text.unwrap_or(ext != "svg"),
                    req.dpi.unwrap_or(600),
                )
            })?;
            Ok(ExportPayloadBytesDto::new(name, ext, &bytes, started))
        }
        "spectrum" => {
            let ext = match format.as_str() {
                "pdf" => "pdf",
                "svg" => "svg",
                _ => return Err(format!("unsupported spectrum export format `{format}`")),
            };
            let name = format!("{}_NMR.{ext}", file_stem_from_label(&label, "spectrum"));
            let bytes = bytes_via_temp_file(&name, |path| {
                engine.export_spectrum_figure(
                    ext,
                    path,
                    req.transparent_bg.unwrap_or(true),
                    req.inset_ppm_high,
                    req.inset_ppm_low,
                )
            })?;
            Ok(ExportPayloadBytesDto::new(name, ext, &bytes, started))
        }
        "chemical" => {
            let (bytes, ext, _) = engine.export_chemical_format_bytes(&format)?;
            let name = format!("{}.{ext}", file_stem_from_label(&label, "structure"));
            Ok(ExportPayloadBytesDto::new(name, ext, &bytes, started))
        }
        "conformer_xyz" => {
            let name = format!("{}.xyz", file_stem_from_label(&label, "conformer"));
            let bytes = bytes_via_temp_file(&name, |path| {
                engine.export_conformer_xyz_to_path(req.include_hydrogens.unwrap_or(true), path)
            })?;
            Ok(ExportPayloadBytesDto::new(name, "xyz", &bytes, started))
        }
        other => Err(format!(
            "unknown export kind `{other}` (expected structure, spectrum, chemical or conformer_xyz)"
        )),
    }
}

/// Serializes the whole study as `.chemz` bytes for the share sheet.
///
/// The study is not saved until the user picks a destination, so the unsaved-changes flag and the
/// bound path are left as they were; the frontend calls `document_mark_clean` on success. `study`
/// stays empty for the same reason: a snapshot taken here would still say "unsaved".
pub fn study_bytes(engine: &mut EngineCore) -> Result<ExportPayloadBytesDto, String> {
    let started = Instant::now();
    let name = Path::new(&engine.document_name())
        .with_extension("chemz")
        .to_string_lossy()
        .into_owned();
    let (path_before, dirty_before) = (engine.document_path.clone(), engine.dirty);
    let bytes = bytes_via_temp_file(&name, |path| engine.save_document(path));
    engine.document_path = path_before;
    engine.dirty = dirty_before;
    Ok(ExportPayloadBytesDto::new(name, "chemz", &bytes?, started))
}

/// Opens a picked file as the current study: `.chemz` / `.chem` / `.cdx` directly, single
/// structure files (`.mol`, `.sdf`, `.cdxml`, …) as a new study. A file that fails to load leaves
/// the current study untouched.
pub fn open_study(engine: &mut EngineCore, path: &Path) -> Result<StudyStateDto, String> {
    let ext = path
        .extension()
        .map(|e| e.to_string_lossy().to_ascii_lowercase())
        .unwrap_or_default();
    if path.is_dir() || matches!(ext.as_str(), "chemz" | "chem" | "cdx") {
        engine.open_document(path)?;
    } else {
        import_as_new_study(engine, path, &ext)?;
    }
    let count = engine.slots.len();
    let name = path
        .file_name()
        .map(|n| n.to_string_lossy().into_owned())
        .unwrap_or_else(|| engine.document_name());
    Ok(engine.study_state(format!(
        "Opened {name} ({count} compound{})",
        if count == 1 { "" } else { "s" }
    )))
}

fn import_as_new_study(engine: &mut EngineCore, path: &Path, ext: &str) -> Result<(), String> {
    let mut fresh = EngineCore::new();
    fresh.active_style_id = engine.active_style_id.clone();
    fresh.scene = SceneGraph::new(&fresh.active_style_id);
    fresh.import_file(path, true)?;

    // `import_file` keeps the label of the compound it replaces, here the start-up aspirin.
    let stem = path
        .file_stem()
        .map(|s| s.to_string_lossy().trim().to_owned())
        .filter(|s| !s.is_empty())
        .unwrap_or_else(|| "Imported structure".to_owned());
    let label = (ext == "sdf")
        .then(|| first_line(path))
        .flatten()
        .unwrap_or(stem);
    let id = fresh.active_compound_id().to_owned();
    fresh.rename_compound(&id, &label)?;

    fresh.undo_stack.clear();
    fresh.redo_stack.clear();
    fresh.dirty = false;
    fresh.canvas_clipboard = engine.canvas_clipboard.take();
    fresh.last_os_copy_scene_hash = engine.last_os_copy_scene_hash;
    *engine = fresh;
    Ok(())
}

/// The title line of a CTfile record, if it has one.
fn first_line(path: &Path) -> Option<String> {
    let file = fs::File::open(path).ok()?;
    let mut line = Vec::new();
    BufReader::new(file.take(1024))
        .read_until(b'\n', &mut line)
        .ok()?;
    let line = String::from_utf8_lossy(&line).trim().to_owned();
    (!line.is_empty()).then_some(line)
}

/// Builds the pasteboard contents for a copy profile: the two vector profiles, or one of the
/// text formats (`canonical_smiles` / `smiles`, `inchikey_text`, `mol_v2000`, `cdxml`).
pub fn clipboard_payload(
    engine: &mut EngineCore,
    profile: &str,
) -> Result<MultiUtiClipboardPayload, String> {
    if fragment_is_empty(&engine.scene) {
        return Err("Canvas is empty: nothing to copy".to_owned());
    }
    let text = match profile {
        "canonical_smiles" | "smiles" => Some(engine.generate_chemical_copy_text("smiles")?),
        "mol_v2000" | "mol" | "cdxml" => Some(engine.generate_chemical_copy_text(profile)?),
        "inchikey_text" => {
            engine.refresh_properties(true);
            let key = engine.properties.inchi_key.trim();
            if !is_valid_inchikey(key) {
                return Err(format!("Could not derive InChIKey: {key}"));
            }
            Some(key.to_owned())
        }
        _ => None,
    };
    if let Some(text) = text {
        engine.record_os_text_copy();
        return Ok(MultiUtiClipboardPayload {
            plain_text: Some(text),
            ..Default::default()
        });
    }

    if EngineCore::parse_copy_profile(profile).is_none() {
        return Err(format!("unknown clipboard profile `{profile}`"));
    }
    engine.active_copy_profile = profile.to_owned();
    let payload = engine.build_clipboard_payload()?;
    let ios = serialize_ios_clipboard(&payload).map_err(|e| e.to_string())?;

    engine.record_os_vector_copy(&payload.scene_json);
    // The desktop app pastes its own copies back from the OS pasteboard. The host has no command
    // to read the iOS one, so keep the copied structure for `draw_smart_paste`.
    engine.canvas_clipboard = Some(engine.scene.clone());

    Ok(MultiUtiClipboardPayload {
        pdf_base64: Some(ios.pdf_base64),
        svg_string: Some(ios.svg_string),
        png_base64: Some(ios.png_base64),
        plain_text: None,
        custom_uti: Some(UTI_SCENE.to_owned()),
        custom_data_base64: Some(BASE64.encode(ios.scene_json)),
    })
}
