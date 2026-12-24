//! Shared Chemistry & NMR Tool Engine used identically by in-app BYO AI providers and
//! the `bondsmith-mcp` stdio server.

use std::collections::{BTreeMap, BTreeSet};
use std::fs::OpenOptions;
use std::io::{Read as _, Write as _};
use std::path::{Component, Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::{Arc, Mutex, OnceLock};
use std::time::{Duration, SystemTime, UNIX_EPOCH};

use chem_layout::{FontRegistry, LayoutOptions, compile_scene};
use chem_model::{
    AtomId, BondId, BondOrder, BondStereo, DEFAULT_STYLE_ID, JournalStyle, LintReport, SceneBond,
    SceneGraph, StructureWarning, Study, SuperatomGroup, WarningCategory, WarningSeverity,
    cdx::export_cdx,
    conformer::{export_xyz, generate_conformer_3d},
    export::{export_cdxml, export_mol_v2000, export_mol_v3000, export_sdf},
    import::{MAX_IMPORT_ATOMS, MAX_IMPORT_BONDS},
    load_chem_dir, load_chemz, load_styles_dir,
    naming::{
        parse_iupac_to_smiles, resolve_name_or_cas as naming_resolve_name_or_cas, search_chemicals,
        structure_to_name,
    },
    sha256_hex,
    stoich::{
        StoichRole, StoichRowInput, compute_stoichiometry, extract_arrow_conditions,
        extract_reaction_components,
    },
};
use chem_rdkit_bridge::{
    BondKind, Composition, Molecule2D,
    descriptors::{
        DescriptorAtom, DescriptorBond, DescriptorGraph, compute_descriptors,
        compute_descriptors_from_graph,
    },
    isotope::{IsotopeAdduct, simulate_isotope_pattern},
};
use chem_render::{SvgOptions, render_pdf_1_4, render_png_600dpi, render_svg};
use nmr_dsp::{
    Multiplet1D, Pipeline1D,
    predict::{
        PredictAtom, PredictBond, PredictBondOrder, PredictMolecule, auto_assign_multiplets,
        infer_implicit_h, predict_nmr_1d,
    },
};
use reqwest::redirect::Policy;
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};

use crate::config::{
    LiveBridgeDiscovery, LiveBridgeInfo, discover_live_bridge, is_process_alive,
    validate_loopback_bridge_url,
};
use crate::error::AiError;
use crate::nmr_assist::{
    DEFAULT_NMR_MAX_PEAKS, ExperimentalDraftRequest, LiveNmrSnapshot, NmrPeak,
    check_nmr_structure_consistency_with_temp, draft_experimental_section,
    process_bruker_1d_with_pipeline, process_live_nmr_snapshot,
};
use crate::providers::ImageAttachment;
use crate::reagents::lookup_reagent;
use crate::scheme_builder::{
    ReactionSchemeSpec, StyleAnnotateSpec, add_molecule_to_scene, build_reaction_scheme,
    molecule_to_fragment, style_and_annotate_scene,
};

/// Maximum inline SVG size returned directly in JSON tool outputs (512 KiB).
/// Larger SVGs are still written in full to `output_path` when provided, while the inline
/// string is omitted to prevent oversized JSON-RPC frames.
pub const MAX_INLINE_SVG_BYTES: usize = 512 * 1024;

/// Output format requested from [`FigureExporter`] or chemical interchange exporters.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ExportFormat {
    Svg,
    Pdf,
    #[serde(rename = "png_600dpi")]
    Png600Dpi,
    Cdx,
    Cdxml,
    #[serde(rename = "mol_v2000")]
    MolV2000,
    #[serde(rename = "mol_v3000")]
    MolV3000,
    Sdf,
    Xyz,
}

impl ExportFormat {
    pub fn parse(raw: &str) -> Result<Self, AiError> {
        match raw.trim().to_ascii_lowercase().as_str() {
            "svg" => Ok(Self::Svg),
            "pdf" | "pdf_1_4" => Ok(Self::Pdf),
            "png" | "png_600dpi" | "png600" => Ok(Self::Png600Dpi),
            "cdx" => Ok(Self::Cdx),
            "cdxml" => Ok(Self::Cdxml),
            "mol" | "mol_v2000" | "v2000" => Ok(Self::MolV2000),
            "mol_v3000" | "v3000" => Ok(Self::MolV3000),
            "sdf" => Ok(Self::Sdf),
            "xyz" => Ok(Self::Xyz),
            other => Err(AiError::InvalidArgs {
                tool: "export_publication_figure".to_owned(),
                message: format!(
                    "unsupported format `{other}` (expected svg, pdf, png_600dpi, cdx, cdxml, mol_v2000, mol_v3000, sdf, or xyz)"
                ),
            }),
        }
    }

    #[must_use]
    pub const fn is_chemical_interchange(self) -> bool {
        matches!(
            self,
            Self::Cdx | Self::Cdxml | Self::MolV2000 | Self::MolV3000 | Self::Sdf | Self::Xyz
        )
    }

    #[must_use]
    pub const fn is_text_interchange(self) -> bool {
        matches!(
            self,
            Self::Cdxml | Self::MolV2000 | Self::MolV3000 | Self::Sdf | Self::Xyz
        )
    }

    #[must_use]
    pub const fn mime_type(self) -> &'static str {
        match self {
            Self::Svg => "image/svg+xml",
            Self::Pdf => "application/pdf",
            Self::Png600Dpi => "image/png",
            Self::Cdx => "chemical/x-cdx",
            Self::Cdxml => "chemical/x-cdxml",
            Self::MolV2000 | Self::MolV3000 => "chemical/x-mdl-molfile",
            Self::Sdf => "chemical/x-mdl-sdfile",
            Self::Xyz => "chemical/x-xyz",
        }
    }

    #[must_use]
    pub const fn extension(self) -> &'static str {
        match self {
            Self::Svg => "svg",
            Self::Pdf => "pdf",
            Self::Png600Dpi => "png",
            Self::Cdx => "cdx",
            Self::Cdxml => "cdxml",
            Self::MolV2000 | Self::MolV3000 => "mol",
            Self::Sdf => "sdf",
            Self::Xyz => "xyz",
        }
    }
}

/// Exported publication figure payload returned by a [`FigureExporter`].
#[derive(Clone, Debug)]
pub struct ExportedFigure {
    pub format: ExportFormat,
    pub bytes: Vec<u8>,
    pub width_pt: f64,
    pub height_pt: f64,
}

/// Pluggable figure exporter trait so `chem-render` wires into `bondsmith-ai` cleanly.
pub trait FigureExporter: Send + Sync {
    fn export(
        &self,
        scene: &SceneGraph,
        style: &JournalStyle,
        format: ExportFormat,
    ) -> Result<ExportedFigure, AiError>;
}

/// Built-in publication renderer powered by `chem-layout` + `chem-render`, producing
/// strict PDF 1.4, standalone SVG, and 600-DPI PNG (`pHYs = 23622`) with round-trippable
/// embedded `SceneGraph` metadata.
pub struct ChemRenderExporter {
    fonts: Mutex<FontRegistry>,
}

impl std::fmt::Debug for ChemRenderExporter {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("ChemRenderExporter").finish_non_exhaustive()
    }
}

impl Default for ChemRenderExporter {
    fn default() -> Self {
        Self::new()
    }
}

impl ChemRenderExporter {
    /// Creates a new exporter with bundled permissive `OFL-1.1` fonts pre-registered.
    #[must_use]
    pub fn new() -> Self {
        Self {
            fonts: Mutex::new(FontRegistry::new()),
        }
    }
}

impl FigureExporter for ChemRenderExporter {
    fn export(
        &self,
        scene: &SceneGraph,
        style: &JournalStyle,
        format: ExportFormat,
    ) -> Result<ExportedFigure, AiError> {
        if format.is_chemical_interchange() {
            return export_chemical_interchange(scene, format, None, true);
        }
        let mut fonts = self
            .fonts
            .lock()
            .map_err(|_| AiError::Scene("font registry lock poisoned".to_owned()))?;
        let display = compile_scene(scene, style, &mut fonts, LayoutOptions::default())
            .map_err(|e| AiError::Scene(format!("layout compile failed: {e}")))?;
        let b = display.bounds;
        let width_pt = f64::from(b.max_x - b.min_x).max(0.0);
        let height_pt = f64::from(b.max_y - b.min_y).max(0.0);

        let bytes = match format {
            ExportFormat::Svg => render_svg(&display, scene, &SvgOptions::default())
                .map_err(|e| AiError::Scene(format!("SVG render failed: {e}")))?
                .into_bytes(),
            ExportFormat::Pdf => render_pdf_1_4(&display, scene)
                .map_err(|e| AiError::Scene(format!("PDF 1.4 render failed: {e}")))?,
            ExportFormat::Png600Dpi => render_png_600dpi(&display, scene)
                .map_err(|e| AiError::Scene(format!("600-DPI PNG render failed: {e}")))?,
            ExportFormat::Cdx
            | ExportFormat::Cdxml
            | ExportFormat::MolV2000
            | ExportFormat::MolV3000
            | ExportFormat::Sdf
            | ExportFormat::Xyz => unreachable!("handled above"),
        };

        Ok(ExportedFigure {
            format,
            bytes,
            width_pt,
            height_pt,
        })
    }
}

/// Privacy posture controlling metadata redaction in MCP and AI tool responses.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum PrivacyTier {
    /// Default OSI v2 privacy posture: redact raw absolute filesystem paths in returned JSON
    /// metadata (emitting vault-relative handles or basenames instead of `/Users/...`).
    #[default]
    SummaryOnly,
    /// Strictly offline mode; retains full local paths when explicitly permitted.
    StrictOffline,
    /// Local developer mode; retains full local paths in tool metadata.
    OpenLocalDefault,
}

impl PrivacyTier {
    pub fn parse(raw: &str) -> Result<Self, AiError> {
        match raw.trim().to_ascii_lowercase().replace('-', "_").as_str() {
            "summary_only" => Ok(Self::SummaryOnly),
            "strict_offline" => Ok(Self::StrictOffline),
            "open_local_default" => Ok(Self::OpenLocalDefault),
            other => Err(AiError::Config(format!(
                "invalid privacy tier `{other}` (expected summary_only, strict_offline, or open_local_default)"
            ))),
        }
    }
}

/// Resolves the workspace root directory with unified precedence across `bondsmith-mcp`,
/// `bondsmith-desktop --mcp`, and the in-app AI drawer:
/// explicit CLI `--workspace-root` -> `$BONDSMITH_WORKSPACE_ROOT` -> `$OSI_VAULT_ROOT` ->
/// `$HOME/OSI-Vault` (or `$USERPROFILE/OSI-Vault`) -> `<temp>/OSI-Vault`.
#[must_use]
pub fn resolve_workspace_root(explicit: Option<PathBuf>) -> PathBuf {
    if let Some(root) = explicit
        && !root.as_os_str().is_empty()
        && !root.to_string_lossy().trim().is_empty()
    {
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
    if let Some(home) = std::env::var_os("HOME")
        .or_else(|| std::env::var_os("USERPROFILE"))
        .filter(|h| !h.is_empty())
    {
        return PathBuf::from(home).join("OSI-Vault");
    }
    std::env::temp_dir().join("OSI-Vault")
}

/// Resolves the default OSI vault root directory:
/// `$OSI_VAULT_ROOT` -> `$BONDSMITH_WORKSPACE_ROOT` -> `$HOME/OSI-Vault` -> `<temp>/OSI-Vault`.
#[must_use]
pub fn default_osi_vault_root() -> PathBuf {
    if let Ok(v) = std::env::var("OSI_VAULT_ROOT")
        && !v.trim().is_empty()
    {
        return PathBuf::from(v.trim());
    }
    if let Ok(v) = std::env::var("BONDSMITH_WORKSPACE_ROOT")
        && !v.trim().is_empty()
    {
        return PathBuf::from(v.trim());
    }
    if let Some(home) = std::env::var_os("HOME")
        .or_else(|| std::env::var_os("USERPROFILE"))
        .filter(|h| !h.is_empty())
    {
        return PathBuf::from(home).join("OSI-Vault");
    }
    std::env::temp_dir().join("OSI-Vault")
}

const WORKSPACE_ROOT_HINT: &str =
    "(configure via --workspace-root <DIR> or BONDSMITH_WORKSPACE_ROOT)";

fn is_verbatim_local_drive(raw: &str) -> bool {
    let bytes = raw.as_bytes();
    bytes.len() >= 7
        && (raw.starts_with(r"\\?\") || raw.starts_with("//?/"))
        && bytes[4].is_ascii_alphabetic()
        && bytes[5] == b':'
        && matches!(bytes[6], b'\\' | b'/')
}

fn detect_forbidden_unc_or_windows_path(path: &Path) -> Option<&'static str> {
    let raw = path.to_string_lossy();
    let allow_verbatim_local_drive = cfg!(windows) && is_verbatim_local_drive(&raw);
    if !allow_verbatim_local_drive {
        if raw.starts_with(r"\\") || raw.starts_with("//?/") || raw.starts_with("//./") {
            return Some("UNC or device namespace path");
        }
        if raw.starts_with('\\') {
            return Some("non-absolute Windows root-relative path");
        }
    }
    let bytes = raw.as_bytes();
    if bytes.len() >= 2
        && bytes[0].is_ascii_alphabetic()
        && bytes[1] == b':'
        && (bytes.len() == 2 || !matches!(bytes[2], b'/' | b'\\'))
    {
        return Some("non-absolute Windows drive-relative path");
    }
    #[cfg(windows)]
    {
        use std::path::Prefix;
        let mut has_prefix = false;
        let mut has_root = false;
        for comp in path.components() {
            match comp {
                Component::Prefix(p) => {
                    has_prefix = true;
                    if matches!(
                        p.kind(),
                        Prefix::UNC(..) | Prefix::VerbatimUNC(..) | Prefix::DeviceNS(..)
                    ) {
                        return Some("UNC or device namespace path");
                    }
                }
                Component::RootDir => has_root = true,
                _ => {}
            }
        }
        if has_prefix != has_root {
            return Some("non-absolute Windows path");
        }
    }
    None
}

fn is_hidden_osi_segment(seg: &std::ffi::OsStr) -> bool {
    seg.to_string_lossy()
        .trim_end_matches(['.', ' '])
        .eq_ignore_ascii_case(".osi")
}

fn format_path_for_traversal_error(
    path: &Path,
    canon_root: Option<&Path>,
    raw_root: Option<&Path>,
    privacy_tier: PrivacyTier,
) -> String {
    if privacy_tier != PrivacyTier::SummaryOnly {
        return path.display().to_string();
    }
    if let Some(cr) = canon_root
        && let Ok(rel) = path.strip_prefix(cr)
        && !rel.as_os_str().is_empty()
    {
        return rel.display().to_string();
    }
    if let Some(rr) = raw_root
        && let Ok(rel) = path.strip_prefix(rr)
        && !rel.as_os_str().is_empty()
    {
        return rel.display().to_string();
    }
    let raw = path.to_string_lossy();
    let looks_host_prefixed = path.is_absolute()
        || raw.starts_with(r"\\")
        || raw.starts_with('\\')
        || (raw.len() >= 2 && raw.as_bytes()[0].is_ascii_alphabetic() && raw.as_bytes()[1] == b':');
    if !looks_host_prefixed
        && !path
            .components()
            .any(|c| matches!(c, Component::ParentDir))
    {
        let s = path.display().to_string();
        if !s.is_empty() {
            return s;
        }
    }
    path.file_name()
        .map(|n| n.to_string_lossy().into_owned())
        .filter(|s| !s.is_empty())
        .unwrap_or_else(|| "<redacted>".to_owned())
}

fn format_workspace_root_label(root: &Path, privacy_tier: PrivacyTier) -> String {
    if privacy_tier == PrivacyTier::SummaryOnly {
        "<workspace_root>".to_owned()
    } else {
        root.display().to_string()
    }
}

/// Strictly confines `path` within `root` for both reads and writes:
/// - Rejects UNC / DeviceNS prefixes and non-absolute Windows `C:foo` / `\foo` paths BEFORE any I/O
/// - Rejects hidden `.osi` path segments (including trailing dots/spaces and mixed case)
/// - Rejects leaf or non-system parent directory symlinks escaping `root`
/// - Walks parent ancestors strictly on `ErrorKind::NotFound` (propagating permission/IO errors)
/// - Canonicalizes the deepest existing ancestor and verifies `starts_with(canonical_root)`
/// - Returns `AiError::InvalidArgs` containing `PATH_TRAVERSAL` whenever outside `root`
///   (redacting raw host paths under `PrivacyTier::SummaryOnly`).
pub fn validate_path_within_workspace(
    root: &Path,
    path: &Path,
    must_exist: bool,
) -> Result<PathBuf, AiError> {
    validate_path_within_workspace_with_privacy(root, path, must_exist, PrivacyTier::SummaryOnly)
}

/// Strictly confines `path` within `root`, applying `privacy_tier` redaction to error diagnostics.
pub fn validate_path_within_workspace_with_privacy(
    root: &Path,
    path: &Path,
    must_exist: bool,
    privacy_tier: PrivacyTier,
) -> Result<PathBuf, AiError> {
    // Reject UNC / DeviceNS prefixes and non-absolute Windows paths BEFORE any filesystem metadata/canonicalize call.
    if let Some(reason) = detect_forbidden_unc_or_windows_path(path) {
        let disp = format_path_for_traversal_error(path, None, Some(root), privacy_tier);
        return Err(AiError::InvalidArgs {
            tool: "workspace_root".to_owned(),
            message: format!(
                "PATH_TRAVERSAL: refusing {reason} `{disp}` {WORKSPACE_ROOT_HINT}"
            ),
        });
    }

    let canon_root = std::fs::canonicalize(root).map_err(|e| AiError::InvalidArgs {
        tool: "workspace_root".to_owned(),
        message: format!(
            "PATH_TRAVERSAL: workspace root `{}` is not accessible: {e} {WORKSPACE_ROOT_HINT}",
            format_workspace_root_label(root, privacy_tier)
        ),
    })?;

    let display_path = format_path_for_traversal_error(path, Some(&canon_root), Some(root), privacy_tier);
    let display_root = format_workspace_root_label(&canon_root, privacy_tier);

    // Reject any hidden `.osi` path segment in the user-supplied path (before resolving `..`).
    let check_input_segments: &Path = path
        .strip_prefix(&canon_root)
        .or_else(|_| path.strip_prefix(root))
        .unwrap_or(path);
    for comp in check_input_segments.components() {
        if let Component::Normal(part) = comp
            && is_hidden_osi_segment(part)
        {
            return Err(AiError::InvalidArgs {
                tool: "workspace_root".to_owned(),
                message: format!(
                    "PATH_TRAVERSAL: refusing access to hidden `.osi` path `{display_path}` {WORKSPACE_ROOT_HINT}"
                ),
            });
        }
    }

    let abs_target = if path.is_absolute() {
        path.to_path_buf()
    } else {
        canon_root.join(path)
    };

    // Walk components incrementally to reject any user/leaf symlink (live or dangling) before
    // collapsing `..`, while tolerating root-owned OS links (e.g. `/tmp -> /private/tmp`) and
    // ancestors of `root` itself.
    let mut normalized = PathBuf::new();
    for comp in abs_target.components() {
        match comp {
            Component::Prefix(p) => normalized.push(p.as_os_str()),
            Component::RootDir => normalized.push(Component::RootDir.as_os_str()),
            Component::CurDir => {}
            Component::ParentDir => {
                normalized.pop();
            }
            Component::Normal(part) => {
                normalized.push(part);
                if !root.starts_with(&normalized)
                    && !canon_root.starts_with(&normalized)
                    && is_hidden_osi_segment(part)
                {
                    return Err(AiError::InvalidArgs {
                        tool: "workspace_root".to_owned(),
                        message: format!(
                            "PATH_TRAVERSAL: refusing access to hidden `.osi` path `{display_path}` {WORKSPACE_ROOT_HINT}"
                        ),
                    });
                }
                if let Ok(meta) = std::fs::symlink_metadata(&normalized)
                    && meta.file_type().is_symlink()
                    && !is_allowed_system_parent_symlink(&normalized, &meta)
                    && !root.starts_with(&normalized)
                    && !canon_root.starts_with(&normalized)
                {
                    let disp_norm = format_path_for_traversal_error(
                        &normalized,
                        Some(&canon_root),
                        Some(root),
                        privacy_tier,
                    );
                    return Err(AiError::InvalidArgs {
                        tool: "workspace_root".to_owned(),
                        message: format!(
                            "PATH_TRAVERSAL: refusing symlink `{disp_norm}` while accessing `{display_path}` {WORKSPACE_ROOT_HINT}"
                        ),
                    });
                }
            }
        }
    }

    // Check leaf symlink explicitly as well (covers any trailing separator edge case).
    if let Ok(meta) = std::fs::symlink_metadata(&normalized)
        && meta.file_type().is_symlink()
        && !is_allowed_system_parent_symlink(&normalized, &meta)
        && !root.starts_with(&normalized)
        && !canon_root.starts_with(&normalized)
    {
        return Err(AiError::InvalidArgs {
            tool: "workspace_root".to_owned(),
            message: format!(
                "PATH_TRAVERSAL: refusing symlink `{display_path}` {WORKSPACE_ROOT_HINT}"
            ),
        });
    }

    // Canonicalize the deepest existing ancestor of `normalized` and append any non-existent tail.
    // Only walk upward on `ErrorKind::NotFound`; propagate permission and other I/O errors!
    let mut existing = normalized.as_path();
    let mut tail: Vec<std::ffi::OsString> = Vec::new();
    loop {
        match existing.symlink_metadata() {
            Ok(_) => break,
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => {
                let Some(name) = existing.file_name() else {
                    break;
                };
                tail.push(name.to_os_string());
                let Some(parent) = existing.parent() else {
                    break;
                };
                existing = parent;
            }
            Err(e) => {
                return Err(AiError::InvalidArgs {
                    tool: "workspace_root".to_owned(),
                    message: format!(
                        "PATH_TRAVERSAL: cannot inspect path `{display_path}` within `{display_root}`: {e} {WORKSPACE_ROOT_HINT}"
                    ),
                });
            }
        }
    }

    if let Ok(meta) = std::fs::symlink_metadata(existing)
        && meta.file_type().is_symlink()
        && !is_allowed_system_parent_symlink(existing, &meta)
        && !root.starts_with(existing)
        && !canon_root.starts_with(existing)
    {
        let disp_existing = format_path_for_traversal_error(
            existing,
            Some(&canon_root),
            Some(root),
            privacy_tier,
        );
        return Err(AiError::InvalidArgs {
            tool: "workspace_root".to_owned(),
            message: format!(
                "PATH_TRAVERSAL: refusing symlink ancestor `{disp_existing}` {WORKSPACE_ROOT_HINT}"
            ),
        });
    }

    let mut resolved = std::fs::canonicalize(existing).map_err(|e| AiError::InvalidArgs {
        tool: "workspace_root".to_owned(),
        message: format!(
            "PATH_TRAVERSAL: cannot resolve path `{display_path}` within `{display_root}`: {e} {WORKSPACE_ROOT_HINT}"
        ),
    })?;
    for part in tail.into_iter().rev() {
        resolved.push(part);
    }

    if !resolved.starts_with(&canon_root) {
        return Err(AiError::InvalidArgs {
            tool: "workspace_root".to_owned(),
            message: format!(
                "PATH_TRAVERSAL: path `{display_path}` is outside allowed workspace root `{display_root}` {WORKSPACE_ROOT_HINT}"
            ),
        });
    }

    if let Ok(rel) = resolved.strip_prefix(&canon_root)
        && rel.components().any(|c| match c {
            Component::Normal(seg) => is_hidden_osi_segment(seg),
            _ => false,
        })
    {
        return Err(AiError::InvalidArgs {
            tool: "workspace_root".to_owned(),
            message: format!(
                "PATH_TRAVERSAL: refusing access to hidden `.osi` path `{display_path}` {WORKSPACE_ROOT_HINT}"
            ),
        });
    }

    if must_exist && !resolved.exists() {
        return Err(AiError::InvalidArgs {
            tool: "workspace_root".to_owned(),
            message: format!("path `{display_path}` does not exist"),
        });
    }

    Ok(resolved)
}

fn resolve_workspace_path(
    ctx: &ToolContext,
    path: &Path,
    must_exist: bool,
) -> Result<PathBuf, AiError> {
    if let Some(ref root) = ctx.allowed_workspace_root {
        validate_path_within_workspace_with_privacy(root, path, must_exist, ctx.privacy_tier)
    } else {
        Ok(path.to_path_buf())
    }
}

pub(crate) fn redact_path_for_privacy(path: &Path, ctx: &ToolContext) -> String {
    if ctx.privacy_tier != PrivacyTier::SummaryOnly {
        return path.display().to_string();
    }
    if let Some(ref root) = ctx.allowed_workspace_root {
        let canon_root = std::fs::canonicalize(root).unwrap_or_else(|_| root.clone());
        let canon_path = std::fs::canonicalize(path).unwrap_or_else(|_| path.to_path_buf());
        if let Ok(rel) = canon_path.strip_prefix(&canon_root)
            && !rel.as_os_str().is_empty()
        {
            return rel.display().to_string();
        }
        if let Ok(rel) = path.strip_prefix(root)
            && !rel.as_os_str().is_empty()
        {
            return rel.display().to_string();
        }
    }
    path.file_name()
        .map(|n| n.to_string_lossy().into_owned())
        .filter(|s| !s.is_empty())
        .unwrap_or_else(|| "redacted".to_owned())
}

/// Standard MCP tool annotations (`2025-03-26`).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct ToolAnnotations {
    pub read_only_hint: bool,
    pub destructive_hint: bool,
    pub idempotent_hint: bool,
    pub open_world_hint: bool,
}

impl ToolAnnotations {
    #[must_use]
    pub const fn read_only_local() -> Self {
        Self {
            read_only_hint: true,
            destructive_hint: false,
            idempotent_hint: true,
            open_world_hint: false,
        }
    }

    #[must_use]
    pub const fn mutating_local(destructive_hint: bool, idempotent_hint: bool) -> Self {
        Self {
            read_only_hint: false,
            destructive_hint,
            idempotent_hint,
            open_world_hint: false,
        }
    }
}

/// JSON-Schema tool descriptor shared by Anthropic, OpenAI, Gemini, Ollama, and MCP `tools/list`.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct ToolSpec {
    pub name: String,
    pub description: String,
    pub input_schema: Value,
    pub output_schema: Value,
    pub annotations: ToolAnnotations,
}

/// Structured result of executing a BondSmith tool.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct ToolExecutionOutput {
    pub result: Value,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub mutated_scene: Option<SceneGraph>,
    pub summary: String,
}

/// Mutable session context passed to [`ToolEngine::execute`].
pub struct ToolContext {
    pub active_scene: Option<SceneGraph>,
    pub active_study_summary: Option<Value>,
    pub styles: BTreeMap<String, JournalStyle>,
    pub exporter: Option<Arc<dyn FigureExporter>>,
    pub live_bridge: Option<LiveBridgeInfo>,
    /// Optional dynamic discovery settings for re-reading `live-bridge.json` on demand.
    pub live_bridge_discovery: Option<LiveBridgeDiscovery>,
    /// Optional directory sandbox for `export_publication_figure` (`None` = unrestricted for MCP CLI).
    pub allowed_export_dir: Option<PathBuf>,
    /// Mandatory workspace/vault root confinement applied to ALL filesystem reads & writes when set.
    pub allowed_workspace_root: Option<PathBuf>,
    /// Privacy posture controlling metadata redaction (`SummaryOnly` default).
    pub privacy_tier: PrivacyTier,
    /// Optional live open-canvas `SceneGraph` JSON (in-app or fetched from the live bridge).
    pub live_scene_json: Option<String>,
    /// Currently selected atom/bond/arrow/shape IDs in the desktop canvas.
    pub live_selection_ids: Vec<String>,
    /// Compact atom-ID -> element/neighbors/(x, y) table grounding AI edits to exact real atoms.
    pub live_atom_topology: Option<String>,
    /// Live processed 1D NMR spectrum snapshot currently displayed on screen.
    pub live_nmr_snapshot: Option<LiveNmrSnapshot>,
    /// Active scientific structure validation warnings on the live canvas (including RDKit
    /// sanitization diagnostics hydrated from the desktop app or Live Bridge `GET /api/study`).
    pub live_warnings: Vec<StructureWarning>,
    /// Optional validated image attachments applied to the latest user turn in `AiClient::chat*`.
    pub attached_images: Vec<ImageAttachment>,
}

impl std::fmt::Debug for ToolContext {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("ToolContext")
            .field("has_active_scene", &self.active_scene.is_some())
            .field("styles", &self.styles.keys().collect::<Vec<_>>())
            .field("has_exporter", &self.exporter.is_some())
            .field("live_bridge", &self.live_bridge)
            .field("live_bridge_discovery", &self.live_bridge_discovery)
            .field("allowed_export_dir", &self.allowed_export_dir)
            .field("allowed_workspace_root", &self.allowed_workspace_root)
            .field("privacy_tier", &self.privacy_tier)
            .field("has_live_scene_json", &self.live_scene_json.is_some())
            .field("live_selection_count", &self.live_selection_ids.len())
            .field("has_live_atom_topology", &self.live_atom_topology.is_some())
            .field("has_live_nmr_snapshot", &self.live_nmr_snapshot.is_some())
            .field("live_warning_count", &self.live_warnings.len())
            .field("attached_image_count", &self.attached_images.len())
            .finish()
    }
}

impl Default for ToolContext {
    fn default() -> Self {
        Self::new()
    }
}

impl ToolContext {
    /// Creates a new context preloaded with BondSmith's 5 canonical publisher styles.
    #[must_use]
    pub fn new() -> Self {
        Self {
            active_scene: None,
            active_study_summary: None,
            styles: load_embedded_canonical_styles(),
            exporter: None,
            live_bridge: None,
            live_bridge_discovery: None,
            allowed_export_dir: None,
            allowed_workspace_root: None,
            privacy_tier: PrivacyTier::SummaryOnly,
            live_scene_json: None,
            live_selection_ids: Vec::new(),
            live_atom_topology: None,
            live_nmr_snapshot: None,
            live_warnings: Vec::new(),
            attached_images: Vec::new(),
        }
    }

    #[must_use]
    pub fn with_scene(mut self, scene: SceneGraph) -> Self {
        self.active_scene = Some(scene);
        self
    }

    #[must_use]
    pub fn with_exporter(mut self, exporter: Arc<dyn FigureExporter>) -> Self {
        self.exporter = Some(exporter);
        self
    }

    #[must_use]
    pub fn with_live_bridge(mut self, bridge: LiveBridgeInfo) -> Self {
        self.live_bridge = Some(bridge);
        self
    }

    #[must_use]
    pub fn with_live_bridge_discovery(mut self, discovery: LiveBridgeDiscovery) -> Self {
        self.live_bridge_discovery = Some(discovery);
        self
    }

    #[must_use]
    pub fn with_allowed_export_dir(mut self, dir: PathBuf) -> Self {
        self.allowed_export_dir = Some(dir);
        self
    }

    #[must_use]
    pub fn with_workspace_root(mut self, path: PathBuf) -> Self {
        self.allowed_workspace_root = Some(path);
        self
    }

    #[must_use]
    pub fn with_privacy_tier(mut self, tier: PrivacyTier) -> Self {
        self.privacy_tier = tier;
        self
    }

    #[must_use]
    pub fn with_live_scene_json(mut self, scene_json: impl Into<String>) -> Self {
        self.live_scene_json = Some(scene_json.into());
        self
    }

    #[must_use]
    pub fn with_live_selection_ids(mut self, ids: Vec<String>) -> Self {
        self.live_selection_ids = ids;
        self
    }

    #[must_use]
    pub fn with_live_atom_topology(mut self, topology: impl Into<String>) -> Self {
        self.live_atom_topology = Some(topology.into());
        self
    }

    #[must_use]
    pub fn with_live_nmr_snapshot(mut self, snapshot: LiveNmrSnapshot) -> Self {
        self.live_nmr_snapshot = Some(snapshot);
        self
    }

    #[must_use]
    pub fn with_live_warnings(mut self, warnings: Vec<StructureWarning>) -> Self {
        self.live_warnings = warnings;
        self
    }

    #[must_use]
    pub fn with_attached_images(mut self, images: Vec<ImageAttachment>) -> Self {
        self.attached_images = images;
        self
    }

    /// Returns a compact atom-ID -> element/neighbors/(x, y) topology table from
    /// `live_atom_topology`, `active_scene`, or `live_scene_json`.
    #[must_use]
    pub fn resolved_atom_topology(&self) -> Option<String> {
        if let Some(ref topo) = self.live_atom_topology
            && !topo.trim().is_empty()
        {
            return Some(topo.clone());
        }
        if let Some(ref scene) = self.active_scene
            && !scene.atoms.is_empty()
        {
            return Some(format_atom_topology_table(scene));
        }
        if let Some(ref raw) = self.live_scene_json
            && let Ok(scene) = serde_json::from_str::<SceneGraph>(raw)
            && !scene.atoms.is_empty()
        {
            return Some(format_atom_topology_table(&scene));
        }
        None
    }

    /// Resolves a style ID, failing on an unknown explicit `style_id` and defaulting to
    /// `acs_journal_14_4pt` when `style_id` is `None`.
    pub fn resolve_style(&self, style_id: Option<&str>) -> Result<JournalStyle, AiError> {
        if let Some(explicit) = style_id.map(str::trim).filter(|s| !s.is_empty()) {
            return self.styles.get(explicit).cloned().ok_or_else(|| {
                let known: Vec<&str> = self.styles.keys().map(String::as_str).collect();
                AiError::InvalidArgs {
                    tool: "style_id".to_owned(),
                    message: format!(
                        "unknown style_id `{explicit}` (available: {})",
                        known.join(", ")
                    ),
                }
            });
        }
        self.styles
            .get(DEFAULT_STYLE_ID)
            .or_else(|| self.styles.values().next())
            .cloned()
            .ok_or_else(|| AiError::Config(format!("style `{DEFAULT_STYLE_ID}` not available")))
    }
}

/// Loads all 5 canonical publisher styles from disk if found, falling back to compile-time TOMLs.
#[must_use]
pub fn load_embedded_canonical_styles() -> BTreeMap<String, JournalStyle> {
    if let Ok(raw_exe) = std::env::current_exe() {
        let exe = std::fs::canonicalize(&raw_exe).unwrap_or(raw_exe);
        if let Some(dir) = exe.parent() {
            for rel in [
                "../Resources/styles",
                "styles",
                "../lib/BondSmith/styles",
                "../share/bondsmith/styles",
            ] {
                if let Ok(styles) = load_styles_dir(&dir.join(rel))
                    && !styles.is_empty()
                {
                    return styles;
                }
            }
        }
    }
    if let Some(appdir) = std::env::var_os("APPDIR") {
        let base = PathBuf::from(appdir);
        for rel in ["usr/lib/BondSmith/styles", "usr/share/bondsmith/styles"] {
            if let Ok(styles) = load_styles_dir(&base.join(rel))
                && !styles.is_empty()
            {
                return styles;
            }
        }
    }
    let embedded: [(&str, &str); 5] = [
        (
            "acs_journal_14_4pt.toml",
            include_str!("../../../styles/acs_journal_14_4pt.toml"),
        ),
        (
            "rsc_journal_12_2pt.toml",
            include_str!("../../../styles/rsc_journal_12_2pt.toml"),
        ),
        (
            "wiley_angewandte.toml",
            include_str!("../../../styles/wiley_angewandte.toml"),
        ),
        (
            "nature_research.toml",
            include_str!("../../../styles/nature_research.toml"),
        ),
        (
            "slide_16_9_hd.toml",
            include_str!("../../../styles/slide_16_9_hd.toml"),
        ),
    ];
    let mut map = BTreeMap::new();
    for (name, src) in embedded {
        if let Ok(s) = JournalStyle::from_toml_str(name, src) {
            map.insert(s.id.clone(), s);
        }
    }
    map
}

/// Shared tool execution engine holding one persistent [`Pipeline1D`] DSP cache.
#[derive(Clone, Debug)]
pub struct ToolEngine {
    nmr_pipeline: Arc<Mutex<Pipeline1D>>,
}

impl Default for ToolEngine {
    fn default() -> Self {
        Self::new()
    }
}

impl ToolEngine {
    #[must_use]
    pub fn new() -> Self {
        Self {
            nmr_pipeline: Arc::new(Mutex::new(Pipeline1D::new())),
        }
    }

    /// Returns a clone of the shared persistent 1D NMR DSP pipeline cache.
    #[must_use]
    pub fn nmr_pipeline(&self) -> Arc<Mutex<Pipeline1D>> {
        Arc::clone(&self.nmr_pipeline)
    }

    /// Returns the canonical JSON-Schema registry of all 16 BondSmith chemistry & NMR tools.
    #[must_use]
    pub fn tool_specs(&self) -> Vec<ToolSpec> {
        vec![
            ToolSpec {
                name: "analyze_molecule".to_owned(),
                description: "Parse a SMILES string or V2000/V3000 Molblock with RDKit + InChI 1.07 and return canonical SMILES, InChI, InChIKey, Hill formula, monoisotopic & average mass, calculated ESI HRMS adducts ([M+H]+, [M+Na]+, [M-H]-), and stereocenter/ring/heavy-atom counts.".to_owned(),
                input_schema: json!({
                    "type": "object",
                    "properties": {
                        "smiles": { "type": "string", "description": "SMILES string to analyze" },
                        "molblock": { "type": "string", "description": "Optional V2000/V3000 molblock (used if smiles omitted)" }
                    }
                }),
                output_schema: json!({
                    "type": "object",
                    "properties": {
                        "canonical_smiles": { "type": "string" },
                        "inchi": { "type": ["string", "null"] },
                        "inchikey": { "type": ["string", "null"] },
                        "hill_formula": { "type": "string" },
                        "monoisotopic_mass": { "type": "number" },
                        "average_mw": { "type": "number" },
                        "net_charge": { "type": "integer" },
                        "hrms_adducts": { "type": ["object", "null"] },
                        "heavy_atom_count": { "type": "integer" },
                        "bond_count": { "type": "integer" },
                        "ring_count_cyclomatic": { "type": "integer" },
                        "stereocenter_count": { "type": "integer" },
                        "num_fragments": { "type": "integer" },
                        "cip_labels": { "type": "array", "items": { "type": "string" } }
                    }
                }),
                annotations: ToolAnnotations::read_only_local(),
            },
            ToolSpec {
                name: "add_molecule_to_canvas".to_owned(),
                description: "Generate a clean CoordGen 2D layout from SMILES and place it into the active BondSmith SceneGraph without overlapping existing molecules.".to_owned(),
                input_schema: json!({
                    "type": "object",
                    "required": ["smiles"],
                    "properties": {
                        "smiles": { "type": "string", "description": "SMILES string of the molecule to add" },
                        "x": { "type": "number", "description": "Optional X placement coordinate in pt" },
                        "y": { "type": "number", "description": "Optional Y placement coordinate in pt" },
                        "label": { "type": "string", "description": "Optional caption/compound label (supports **bold**, _2, ^+, {#hex|text})" },
                        "color": { "type": "string", "description": "Optional hex highlight color (e.g. #c81e32)" },
                        "style_id": { "type": "string", "description": "Optional canonical style id (acs_journal_14_4pt, rsc_journal_12_2pt, wiley_angewandte, nature_research, slide_16_9_hd)" }
                    }
                }),
                output_schema: json!({
                    "type": "object",
                    "properties": {
                        "added_atom_ids": { "type": "array", "items": { "type": "integer" } },
                        "placed_center_pt": { "type": "object" },
                        "formula": { "type": "string" },
                        "canonical_smiles": { "type": "string" },
                        "inchikey": { "type": ["string", "null"] },
                        "total_scene_atoms": { "type": "integer" },
                        "total_scene_bonds": { "type": "integer" }
                    }
                }),
                annotations: ToolAnnotations::mutating_local(false, false),
            },
            ToolSpec {
                name: "build_reaction_scheme".to_owned(),
                description: "Compile a declarative multi-panel reaction scheme JSON specification (molecules from SMILES, straight/equilibrium/resonance/retrosynthetic/block/curved arrows with rich-text conditions above/below, photoredox/hν/radical/Δ stamps, circular PG/R badges, ring fills, callout boxes, header bars) into an auto-spaced, zero-overlap BondSmith v0.2 SceneGraph.".to_owned(),
                input_schema: json!({
                    "type": "object",
                    "properties": {
                        "style_id": { "type": "string" },
                        "title": { "type": "string" },
                        "title_bar_fill_hex": { "type": "string" },
                        "panels": {
                            "type": "array",
                            "items": {
                                "type": "object",
                                "properties": {
                                    "header": { "type": "string" },
                                    "header_fill_hex": { "type": "string" },
                                    "caption": { "type": "string" },
                                    "callout_box": {
                                        "type": "object",
                                        "properties": {
                                            "stroke_hex": { "type": "string" },
                                            "fill_hex": { "type": "string" },
                                            "stroke_width_pt": { "type": "number" },
                                            "corner_radius_pt": { "type": "number" },
                                            "top_badge": { "type": "string" }
                                        }
                                    },
                                    "rows": {
                                        "type": "array",
                                        "items": {
                                            "type": "object",
                                            "properties": {
                                                "item_gap_pt": { "type": "number" },
                                                "items": {
                                                    "type": "array",
                                                    "items": {
                                                        "type": "object",
                                                        "properties": {
                                                            "type": { "type": "string", "enum": ["molecule", "arrow", "stamp", "text"] },
                                                            "smiles": { "type": "string" },
                                                            "label": { "type": "string" },
                                                            "kind": { "type": "string" },
                                                            "above": { "type": "string" },
                                                            "below": { "type": "string" },
                                                            "markup": { "type": "string" },
                                                            "color": { "type": "string" }
                                                        },
                                                        "required": ["type"]
                                                    }
                                                }
                                            }
                                        }
                                    }
                                }
                            }
                        },
                        "rows": {
                            "type": "array",
                            "items": {
                                "type": "object",
                                "properties": {
                                    "item_gap_pt": { "type": "number" },
                                    "items": {
                                        "type": "array",
                                        "items": {
                                            "type": "object",
                                            "properties": {
                                                "type": { "type": "string", "enum": ["molecule", "arrow", "stamp", "text"] },
                                                "smiles": { "type": "string" },
                                                "label": { "type": "string" },
                                                "kind": { "type": "string" },
                                                "above": { "type": "string" },
                                                "below": { "type": "string" },
                                                "markup": { "type": "string" },
                                                "color": { "type": "string" }
                                            },
                                            "required": ["type"]
                                        }
                                    }
                                }
                            }
                        },
                        "caption": { "type": "string" }
                    }
                }),
                output_schema: json!({
                    "type": "object",
                    "properties": {
                        "summary": { "type": "object" },
                        "scene": { "type": "object" }
                    }
                }),
                annotations: ToolAnnotations::mutating_local(true, true),
            },
            ToolSpec {
                name: "style_and_annotate_scene".to_owned(),
                description: "Mutate the active BondSmith SceneGraph: highlight atoms/bonds by index or element, attach circular badges, add translucent ring fills, add rich-text boxes/arrows/stamps/callout boxes, switch journal style, or horizontally align connected components.".to_owned(),
                input_schema: json!({
                    "type": "object",
                    "properties": {
                        "style_id": { "type": "string" },
                        "highlight_atom_indices": { "type": "array", "items": { "type": "integer" } },
                        "highlight_elements": { "type": "array", "items": { "type": "string" } },
                        "highlight_bond_indices": { "type": "array", "items": { "type": "integer" } },
                        "highlight_color": { "type": "string" },
                        "bold_bond_indices": { "type": "array", "items": { "type": "integer" } },
                        "dashed_bond_indices": { "type": "array", "items": { "type": "integer" } },
                        "badges": {
                            "type": "array",
                            "items": {
                                "type": "object",
                                "properties": {
                                    "atom_index": { "type": "integer" },
                                    "radius_pt": { "type": "number" },
                                    "fill_hex": { "type": "string" },
                                    "stroke_hex": { "type": "string" },
                                    "label": { "type": "string" },
                                    "label_color_hex": { "type": "string" }
                                },
                                "required": ["atom_index", "fill_hex"]
                            }
                        },
                        "ring_fills": {
                            "type": "array",
                            "items": {
                                "type": "object",
                                "properties": {
                                    "atom_indices": { "type": "array", "items": { "type": "integer" } },
                                    "fill_hex": { "type": "string" },
                                    "opacity": { "type": "number" }
                                },
                                "required": ["atom_indices", "fill_hex"]
                            }
                        },
                        "add_text_boxes": {
                            "type": "array",
                            "items": {
                                "type": "object",
                                "properties": {
                                    "x": { "type": "number" },
                                    "y": { "type": "number" },
                                    "markup": { "type": "string" },
                                    "font_size_pt": { "type": "number" },
                                    "bg_fill_hex": { "type": "string" },
                                    "padding_pt": { "type": "number" }
                                },
                                "required": ["x", "y", "markup"]
                            }
                        },
                        "add_arrows": {
                            "type": "array",
                            "items": {
                                "type": "object",
                                "properties": {
                                    "kind": { "type": "string" },
                                    "start": { "type": "object", "properties": { "x": { "type": "number" }, "y": { "type": "number" } }, "required": ["x", "y"] },
                                    "end": { "type": "object", "properties": { "x": { "type": "number" }, "y": { "type": "number" } }, "required": ["x", "y"] },
                                    "above": { "type": "string" },
                                    "below": { "type": "string" },
                                    "color": { "type": "string" }
                                },
                                "required": ["start", "end"]
                            }
                        },
                        "add_stamps": {
                            "type": "array",
                            "items": {
                                "type": "object",
                                "properties": {
                                    "kind": { "type": "string" },
                                    "x": { "type": "number" },
                                    "y": { "type": "number" },
                                    "scale": { "type": "number" },
                                    "color": { "type": "string" },
                                    "fill_hex": { "type": "string" },
                                    "label": { "type": "string" }
                                },
                                "required": ["kind", "x", "y"]
                            }
                        },
                        "add_callout_box": {
                            "type": "object",
                            "properties": {
                                "stroke_hex": { "type": "string" },
                                "fill_hex": { "type": "string" },
                                "stroke_width_pt": { "type": "number" },
                                "corner_radius_pt": { "type": "number" },
                                "top_badge": { "type": "string" }
                            }
                        },
                        "align_components_horizontal_gap_pt": { "type": "number" }
                    }
                }),
                output_schema: json!({
                    "type": "object",
                    "properties": {
                        "changes_applied": { "type": "integer" },
                        "style_id": { "type": "string" },
                        "atoms": { "type": "integer" },
                        "bonds": { "type": "integer" },
                        "arrows": { "type": "integer" },
                        "text_boxes": { "type": "integer" },
                        "stamps": { "type": "integer" },
                        "shapes": { "type": "integer" },
                        "ring_fills": { "type": "integer" }
                    }
                }),
                annotations: ToolAnnotations::mutating_local(false, false),
            },
            ToolSpec {
                name: "export_publication_figure".to_owned(),
                description: "Export the active SceneGraph (or a supplied SceneGraph / .chem / .chemz path) to publication-grade SVG, PDF 1.4, or 600-DPI PNG (using the attached renderer), or to chemical interchange formats CDX, CDXML, MOL V2000, MOL V3000, SDF, or 3D conformer XYZ.".to_owned(),
                input_schema: json!({
                    "type": "object",
                    "required": ["format"],
                    "properties": {
                        "format": { "type": "string", "enum": ["svg", "pdf", "png_600dpi", "cdx", "cdxml", "mol_v2000", "mol_v3000", "sdf", "xyz"] },
                        "style_id": { "type": "string" },
                        "study_path": { "type": "string", "description": "Optional path to .chem or .chemz file" },
                        "compound_id": { "type": "string", "description": "Explicit compound ID to export when study_path contains multiple compounds" },
                        "output_path": { "type": "string", "description": "Optional destination path (extension must match format: .svg, .pdf, .png, .cdx, .cdxml, .mol, .sdf, or .xyz)" },
                        "overwrite": { "type": "boolean", "description": "Explicitly allow overwriting an existing file at output_path (default false)" },
                        "emit_osi_sidecar": { "type": "boolean", "description": "When exporting SVG to output_path, also write a <stem>.osi-molecule.json OSI v2 sidecar (default false)" },
                        "title": { "type": "string", "description": "Optional record title for SDF or XYZ chemical exports" },
                        "include_hydrogens": { "type": "boolean", "description": "For XYZ 3D conformer export: sprout explicit 3D implicit hydrogens (default true)" },
                        "scene": {
                            "type": "object",
                            "description": "Optional explicit SceneGraph JSON",
                            "properties": {
                                "style_id": { "type": "string" },
                                "atoms": { "type": "array", "items": { "type": "object", "properties": { "element": { "type": "string" } } } },
                                "bonds": { "type": "array", "items": { "type": "object", "properties": { "order": { "type": "string" } } } }
                            }
                        },
                        "scene_json": scene_graph_schema("Optional alias for explicit SceneGraph JSON")
                    }
                }),
                output_schema: json!({
                    "type": "object",
                    "properties": {
                        "format": { "type": "string" },
                        "mime_type": { "type": "string" },
                        "extension": { "type": "string" },
                        "byte_length": { "type": "integer" },
                        "width_pt": { "type": "number" },
                        "height_pt": { "type": "number" },
                        "output_path": { "type": ["string", "null"] },
                        "osi_sidecar_path": { "type": ["string", "null"] },
                        "raw_sha256": { "type": "string" },
                        "app_version": { "type": "string" },
                        "palette": { "type": "string" },
                        "svg_text": { "type": ["string", "null"] },
                        "content_text": { "type": ["string", "null"] }
                    }
                }),
                annotations: ToolAnnotations::mutating_local(true, false),
            },
            ToolSpec {
                name: "process_bruker_1d_nmr".to_owned(),
                description: "Read and process a Bruker 1D experiment folder (fid + acqus) using pure-Rust spectra-io and nmr-dsp (digital filter correction, FFT, auto-phase, arPLS baseline, Fulmer solvent referencing) OR analyze the live on-screen NMR spectrum when `bruker_path` is omitted or `\"live\"`, returning metadata, diagnostics, SNR, unrounded parabolic peaks, and clustered first-order multiplets.".to_owned(),
                input_schema: json!({
                    "type": "object",
                    "properties": {
                        "bruker_path": { "type": "string", "description": "Optional filesystem path to Bruker 1D experiment folder containing fid and acqus (omit or pass \"live\" to analyze the live desktop NMR spectrum)" },
                        "max_peaks": { "type": "integer", "description": "Maximum peaks to return (default 50)" },
                        "compound_id": { "type": "string", "description": "Optional OSI v2 compound identifier echoed for cross-app SigCurve joins" },
                        "batch_id": { "type": "string", "description": "Optional OSI v2 synthesis batch identifier echoed for cross-app joins" },
                        "assay_id": { "type": "string", "description": "Optional OSI v2 assay identifier echoed for cross-app SigCurve joins" }
                    }
                }),
                output_schema: json!({
                    "type": "object",
                    "properties": {
                        "folder": { "type": "string" },
                        "nucleus": { "type": "string" },
                        "spectrometer_mhz": { "type": "number" },
                        "pulse_program": { "type": "string" },
                        "is_dept_or_phase_edited": { "type": "boolean" },
                        "solvent": { "type": "string" },
                        "num_points": { "type": "integer" },
                        "snr": { "type": "number" },
                        "fid_sha256": { "type": ["string", "null"] },
                        "acqus_sha256": { "type": ["string", "null"] },
                        "tree_manifest_sha256": { "type": ["string", "null"] },
                        "peaks": { "type": "array", "items": { "type": "object" } },
                        "multiplets": { "type": "array", "items": { "type": "object" } },
                        "excluded_peaks": { "type": "array", "items": { "type": "object" } },
                        "source": { "type": ["string", "null"] },
                        "compound_id": { "type": ["string", "null"] },
                        "batch_id": { "type": ["string", "null"] },
                        "assay_id": { "type": ["string", "null"] }
                    }
                }),
                annotations: ToolAnnotations::read_only_local(),
            },
            ToolSpec {
                name: "check_nmr_structure_consistency".to_owned(),
                description: "Perform a heuristic literature shift-window consistency check between a SMILES structure and observed 1H or 13C NMR peaks (or a Bruker 1D folder), cross-checking Fulmer (2010) residual solvent/water peaks. Explicitly heuristic — NOT DFT shift prediction.".to_owned(),
                input_schema: json!({
                    "type": "object",
                    "required": ["smiles"],
                    "properties": {
                        "smiles": { "type": "string" },
                        "nucleus": { "type": "string", "description": "1H or 13C (inferred from Bruker folder if omitted)" },
                        "solvent": { "type": "string", "description": "Solvent name (e.g. CDCl3, DMSO-d6, D2O, CD3OD)" },
                        "bruker_path": { "type": "string", "description": "Optional Bruker 1D folder to process & pick peaks from" },
                        "peaks": {
                            "type": "array",
                            "description": "Peak list (objects with {ppm, rel_intensity, polarity}; bare numeric ppm values also accepted)",
                            "items": {
                                "type": "object",
                                "required": ["ppm"],
                                "properties": {
                                    "ppm": { "type": "number" },
                                    "rel_intensity": { "type": "number" },
                                    "polarity": { "type": "string" }
                                }
                            }
                        }
                    }
                }),
                output_schema: json!({
                    "type": "object",
                    "properties": {
                        "analysis_type": { "type": "string" },
                        "consistency_status": { "type": "string", "enum": ["consistent", "inconsistent", "requires_review"] },
                        "disclaimer": { "type": "string" },
                        "canonical_smiles": { "type": "string" },
                        "formula": { "type": "string" },
                        "nucleus": { "type": "string" },
                        "observed_peak_count": { "type": "integer" },
                        "non_solvent_peak_count": { "type": "integer" },
                        "solvent_matches": { "type": "array", "items": { "type": "object" } },
                        "tentative_matches": { "type": "array", "items": { "type": "object" } },
                        "findings": { "type": "array", "items": { "type": "string" } }
                    }
                }),
                annotations: ToolAnnotations::read_only_local(),
            },
            ToolSpec {
                name: "draft_experimental_section".to_owned(),
                description: "Draft a copy-ready publication Experimental Section NMR + calculated HRMS paragraph in ACS, RSC, or Nature house style from SMILES, compound name, and NMR peak metadata (or directly from a Bruker folder / live on-screen NMR spectrum).".to_owned(),
                input_schema: json!({
                    "type": "object",
                    "required": ["smiles", "compound_name"],
                    "properties": {
                        "smiles": { "type": "string" },
                        "compound_name": { "type": "string" },
                        "journal": { "type": "string", "enum": ["acs", "rsc", "nature"] },
                        "nucleus": { "type": "string" },
                        "spectrometer_mhz": { "type": "number" },
                        "solvent": { "type": "string" },
                        "bruker_path": { "type": "string", "description": "Optional Bruker 1D folder to extract clustered multiplets from when `peaks` is omitted" },
                        "peaks": {
                            "type": "array",
                            "description": "Peak list (objects with {ppm, multiplicity, integral, j_hz, ppm_range}; bare numeric ppm values also accepted)",
                            "items": {
                                "type": "object",
                                "required": ["ppm"],
                                "properties": {
                                    "ppm": { "type": "number" },
                                    "multiplicity": { "type": "string" },
                                    "integral": { "type": "number" },
                                    "j_hz": { "type": "array", "items": { "type": "number" } },
                                    "ppm_range": { "type": "array", "items": { "type": "number" } }
                                }
                            }
                        },
                        "yield_text": { "type": "string" },
                        "appearance": { "type": "string" }
                    }
                }),
                output_schema: json!({
                    "type": "object",
                    "properties": {
                        "journal": { "type": "string" },
                        "compound_name": { "type": "string" },
                        "formula": { "type": "string" },
                        "inchikey": { "type": ["string", "null"] },
                        "hrms_m_plus_h": { "type": ["number", "null"] },
                        "plain_text": { "type": "string" },
                        "markdown": { "type": "string" }
                    }
                }),
                annotations: ToolAnnotations::read_only_local(),
            },
            ToolSpec {
                name: "inspect_study".to_owned(),
                description: "Inspect a .chemz archive, .chem package directory, or the active study session (including live desktop scene, selection IDs, atom topology, and live NMR snapshot over the Live Bridge).".to_owned(),
                input_schema: json!({
                    "type": "object",
                    "properties": {
                        "path": { "type": "string", "description": "Optional path to .chemz archive or .chem directory" }
                    }
                }),
                output_schema: json!({
                    "type": "object",
                    "properties": {
                        "source": { "type": "string" },
                        "study_id": { "type": ["string", "null"] },
                        "title": { "type": ["string", "null"] },
                        "compound_count": { "type": ["integer", "null"] },
                        "compounds": { "type": ["array", "null"] }
                    }
                }),
                annotations: ToolAnnotations::read_only_local(),
            },
            ToolSpec {
                name: "lookup_reagent".to_owned(),
                description: "Fuzzy, case-insensitive offline lookup in BondSmith's curated synthetic, medicinal, and photoredox reagent/catalyst/ligand/solvent library (317 entries), returning canonical name, aliases, formula, MW, role, RDKit-parseable SMILES, and journal condition markup.".to_owned(),
                input_schema: json!({
                    "type": "object",
                    "required": ["query"],
                    "properties": {
                        "query": { "type": "string", "description": "Reagent name, abbreviation, alias, formula, or role (e.g. HATU, Pd(PPh3)4, 4CzIPN, Dess-Martin, K2CO3, photocatalyst)" },
                        "limit": { "type": "integer", "description": "Maximum matches to return (default 8, max 25)" }
                    }
                }),
                output_schema: json!({
                    "type": "object",
                    "properties": {
                        "query": { "type": "string" },
                        "total_matches": { "type": "integer" },
                        "matches": { "type": "array", "items": { "type": "object" } }
                    }
                }),
                annotations: ToolAnnotations::read_only_local(),
            },
            ToolSpec {
                name: "validate_structure".to_owned(),
                description: "Run deterministic scientific chemical structure validation (valence, formal charge, stereochemistry/wedge orientation, aromaticity, 2D drawing geometry, plus RDKit sanitization when loaded) on a SMILES string, a serialized BondSmith SceneGraph JSON, or the live open canvas when both are omitted.".to_owned(),
                input_schema: json!({
                    "type": "object",
                    "properties": {
                        "smiles": { "type": "string", "description": "Optional SMILES string to validate" },
                        "scene_json": { "type": "string", "description": "Optional serialized BondSmith SceneGraph JSON string to validate (omit both `smiles` and `scene_json` to validate the live open canvas)" }
                    }
                }),
                output_schema: json!({
                    "type": "object",
                    "properties": {
                        "valid": { "type": "boolean" },
                        "error_count": { "type": "integer" },
                        "warning_count": { "type": "integer" },
                        "info_count": { "type": "integer" },
                        "warnings": { "type": "array", "items": { "type": "object" } },
                        "atom_count": { "type": "integer" },
                        "bond_count": { "type": "integer" },
                        "summary": { "type": "string" }
                    }
                }),
                annotations: ToolAnnotations::read_only_local(),
            },
            ToolSpec {
                name: "resolve_name_or_cas".to_owned(),
                description: "Offline chemical name/CAS resolver and structure-to-name engine (pure Rust, zero network). Resolves CAS numbers, drug/trivial names, abbreviations, and systematic IUPAC names to SMILES with ranked curated alternatives, OR names a provided `smiles`, `scene_json`, or the active live canvas structure.".to_owned(),
                input_schema: json!({
                    "type": "object",
                    "properties": {
                        "query": { "type": "string", "description": "Chemical name, synonym, abbreviation, systematic IUPAC name, or CAS Registry Number (e.g. \"50-78-2\", \"aspirin\", \"4-bromophenol\")" },
                        "limit": { "type": "integer", "description": "Maximum ranked curated alternatives to return (default 8, max 25)" },
                        "smiles": { "type": "string", "description": "Optional SMILES string for structure-to-name lookup when `query` is omitted" },
                        "scene_json": scene_graph_schema("Optional BondSmith SceneGraph JSON object for structure-to-name lookup when `query` is omitted")
                    }
                }),
                output_schema: json!({
                    "type": "object",
                    "properties": {
                        "mode": { "type": "string" },
                        "found": { "type": "boolean" },
                        "canonical_name": { "type": ["string", "null"] },
                        "cas": { "type": ["string", "null"] },
                        "smiles": { "type": ["string", "null"] },
                        "source": { "type": "string" },
                        "alternatives": { "type": "array", "items": { "type": "object" } }
                    }
                }),
                annotations: ToolAnnotations::read_only_local(),
            },
            ToolSpec {
                name: "predict_nmr_shifts".to_owned(),
                description: "Predict 1D 1H and 13C NMR chemical shifts offline from a SMILES string, a BondSmith SceneGraph (`scene_json`), or the active live canvas using deterministic empirical additive increment tables (Pretsch/Shoolery/Grant-Paul/Lindeman-Adams) and topological symmetry perception, returning per-atom shifts, grouped proton signals, multiplicities, and uncertainty/confidence estimates.".to_owned(),
                input_schema: json!({
                    "type": "object",
                    "properties": {
                        "smiles": { "type": "string", "description": "Optional SMILES string to predict NMR shifts for" },
                        "scene_json": scene_graph_schema("Optional BondSmith SceneGraph JSON object; falls back to the active live canvas when both `smiles` and `scene_json` are omitted"),
                        "nucleus": { "type": "string", "enum": ["1H", "13C", "both"], "description": "Nucleus to predict: \"1H\", \"13C\", or \"both\" (default \"both\")" }
                    }
                }),
                output_schema: json!({
                    "type": "object",
                    "properties": {
                        "method": { "type": "string" },
                        "disclaimer": { "type": "string" },
                        "nucleus": { "type": "string" },
                        "proton_shifts": { "type": "array", "items": { "type": "object" } },
                        "grouped_proton_signals": { "type": "array", "items": { "type": "object" } },
                        "carbon_shifts": { "type": "array", "items": { "type": "object" } },
                        "confidence_summary": { "type": "object" }
                    }
                }),
                annotations: ToolAnnotations::read_only_local(),
            },
            ToolSpec {
                name: "auto_assign_nmr".to_owned(),
                description: "Optimally assign experimental 1D 1H or 13C/DEPT-135 NMR multiplets (from a Bruker folder, the live on-screen NMR spectrum, or a supplied `multiplets` array) to atoms of a SMILES, `scene_json`, or active canvas structure using offline shift prediction paired with exact O(N^3) Hungarian optimal matching.".to_owned(),
                input_schema: json!({
                    "type": "object",
                    "properties": {
                        "smiles": { "type": "string", "description": "Optional SMILES string of the target structure" },
                        "scene_json": scene_graph_schema("Optional BondSmith SceneGraph JSON object; falls back to active live canvas if omitted"),
                        "bruker_path": { "type": "string", "description": "Optional Bruker 1D experiment folder path containing fid and acqus" },
                        "multiplets": {
                            "type": "array",
                            "description": "Optional experimental multiplets (objects with {ppm or ppm_center, ppm_high, ppm_low, multiplicity, integral or normalized_h, polarity, j_hz, ppm_range}; bare numeric ppm values also accepted)",
                            "items": {
                                "type": "object",
                                "properties": {
                                    "id": { "type": "string" },
                                    "ppm": { "type": "number" },
                                    "ppm_center": { "type": "number" },
                                    "ppm_high": { "type": "number", "description": "Optional downfield multiplet boundary in ppm" },
                                    "ppm_low": { "type": "number", "description": "Optional upfield multiplet boundary in ppm" },
                                    "multiplicity": { "type": "string" },
                                    "integral": { "type": "number" },
                                    "normalized_h": { "type": "number" },
                                    "raw_area": { "type": "number" },
                                    "polarity": { "type": "string" },
                                    "j_hz": { "type": "array", "items": { "type": "number" } },
                                    "ppm_range": { "type": "array", "items": { "type": "number" } }
                                }
                            }
                        },
                        "nucleus": { "type": "string", "enum": ["1H", "13C"], "description": "Observed nucleus: \"1H\" or \"13C\" (inferred from Bruker/live spectrum if omitted, else \"1H\")" },
                        "is_dept135": { "type": "boolean", "description": "Optional flag indicating DEPT-135 phase-edited 13C multiplets (inferred from Bruker/live spectrum if omitted)" }
                    }
                }),
                output_schema: json!({
                    "type": "object",
                    "properties": {
                        "method": { "type": "string" },
                        "nucleus": { "type": "string" },
                        "is_dept135": { "type": "boolean" },
                        "matched_count": { "type": "integer" },
                        "assignments": { "type": "array", "items": { "type": "object" } },
                        "unmatched_multiplet_indices": { "type": "array", "items": { "type": "integer" } },
                        "unmatched_atom_ids": { "type": "array", "items": { "type": "integer" } },
                        "unmatched_warnings": { "type": "array", "items": { "type": "string" } }
                    }
                }),
                annotations: ToolAnnotations::read_only_local(),
            },
            ToolSpec {
                name: "compute_medchem_descriptors".to_owned(),
                description: "Compute offline medicinal chemistry physicochemical descriptors (Wildman-Crippen cLogP, Ertl TPSA, Bickerton QED, Lipinski/Veber compliance, Fsp3, molar refractivity, aqueous pKa estimates, clean-room structural alerts) AND a high-resolution CIAAW/AME2020 ESI isotope pattern envelope from SMILES, `scene_json`, or the active live canvas.".to_owned(),
                input_schema: json!({
                    "type": "object",
                    "properties": {
                        "smiles": { "type": "string", "description": "Optional SMILES string to analyze" },
                        "scene_json": scene_graph_schema("Optional BondSmith SceneGraph JSON object; falls back to active live canvas when omitted"),
                        "adduct": { "type": "string", "enum": ["M+H", "M+Na", "M-H", "M+Cl", "M+K", "M+2H", "Neutral"], "description": "ESI ionization adduct for isotope envelope simulation (default \"M+H\")" },
                        "resolution": { "type": "number", "minimum": 100.0, "maximum": 1000000.0, "description": "Mass spectrometer resolving power R = m/Δm for Gaussian envelope broadening (default 10000, clamped to 100..=1000000)" }
                    }
                }),
                output_schema: json!({
                    "type": "object",
                    "properties": {
                        "formula": { "type": "string" },
                        "molecular_weight": { "type": "number" },
                        "exact_mass": { "type": "number" },
                        "clogp": { "type": "number" },
                        "tpsa": { "type": "number" },
                        "qed": { "type": "number" },
                        "lipinski_pass": { "type": "boolean" },
                        "veber_pass": { "type": "boolean" },
                        "structural_alerts": { "type": "array", "items": { "type": "object" } },
                        "isotope_pattern": { "type": "object" }
                    }
                }),
                annotations: ToolAnnotations::read_only_local(),
            },
            ToolSpec {
                name: "calculate_stoichiometry".to_owned(),
                description: "Extract reaction components (reactants, reagents, products) from a BondSmith reaction SceneGraph (supplied `scene_json` or active live canvas) or use explicit `rows` to compute a complete lab-notebook stoichiometry table (MW, Hill formula, equivalents, mmol, mass mg, volume uL, limiting reagent, theoretical & isolated % yield, plus Markdown/CSV/TSV exports).".to_owned(),
                input_schema: json!({
                    "type": "object",
                    "properties": {
                        "scene_json": scene_graph_schema("Optional BondSmith reaction SceneGraph JSON object; falls back to active live canvas when both `rows` and `scene_json` are omitted"),
                        "scale_mmol": { "type": "number", "description": "Limiting reagent reaction scale in mmol (default 1.0)" },
                        "isolated_mg": { "type": "number", "description": "Optional isolated mass of primary product in mg to compute % yield" },
                        "compound_id": { "type": "string", "description": "Optional OSI v2 compound identifier echoed for cross-app SigCurve joins" },
                        "batch_id": { "type": "string", "description": "Optional OSI v2 synthesis batch identifier echoed for cross-app joins" },
                        "assay_id": { "type": "string", "description": "Optional OSI v2 assay identifier echoed for cross-app SigCurve joins" },
                        "rows": {
                            "type": "array",
                            "description": "Optional explicit stoichiometry rows (overrides automatic SceneGraph extraction)",
                            "items": {
                                "type": "object",
                                "properties": {
                                    "component_id": { "type": "string" },
                                    "name": { "type": "string" },
                                    "role": { "type": "string", "enum": ["reactant", "reagent", "catalyst", "base", "solvent", "product"] },
                                    "smiles": { "type": "string" },
                                    "formula": { "type": "string" },
                                    "mw": { "type": "number" },
                                    "equivalents": { "type": "number" },
                                    "density_g_ml": { "type": "number" },
                                    "molarity_m": { "type": "number" },
                                    "purity_pct": { "type": "number" },
                                    "is_limiting": { "type": "boolean" }
                                }
                            }
                        }
                    }
                }),
                output_schema: json!({
                    "type": "object",
                    "properties": {
                        "scale_mmol": { "type": "number" },
                        "limiting_id": { "type": "string" },
                        "rows": { "type": "array", "items": { "type": "object" } },
                        "input_source": { "type": "string" },
                        "arrow_conditions": { "type": "array", "items": { "type": "string" } },
                        "compound_id": { "type": ["string", "null"] },
                        "batch_id": { "type": ["string", "null"] },
                        "assay_id": { "type": ["string", "null"] }
                    }
                }),
                annotations: ToolAnnotations::read_only_local(),
            },
        ]
    }

    /// Executes a named tool against `ctx`, enforcing strict closed-schema validation
    /// before execution and returning structured JSON plus any mutated [`SceneGraph`].
    pub fn execute(
        &self,
        name: &str,
        args: Value,
        ctx: &mut ToolContext,
    ) -> Result<ToolExecutionOutput, AiError> {
        let specs = self.tool_specs();
        let Some(spec) = specs.iter().find(|s| s.name == name) else {
            return Err(AiError::UnknownTool(name.to_owned()));
        };
        let args = validate_closed_tool_args(name, &spec.input_schema, args)?;

        match name {
            "analyze_molecule" => exec_analyze_molecule(args),
            "add_molecule_to_canvas" => exec_add_molecule(args, ctx),
            "build_reaction_scheme" => exec_build_reaction_scheme(args, ctx),
            "style_and_annotate_scene" => exec_style_and_annotate(args, ctx),
            "export_publication_figure" => exec_export_figure(args, ctx),
            "process_bruker_1d_nmr" => exec_process_bruker(args, ctx, &self.nmr_pipeline),
            "check_nmr_structure_consistency" => {
                exec_check_consistency(args, ctx, &self.nmr_pipeline)
            }
            "draft_experimental_section" => exec_draft_experimental(args, ctx, &self.nmr_pipeline),
            "inspect_study" => exec_inspect_study(args, ctx),
            "lookup_reagent" => exec_lookup_reagent(args),
            "validate_structure" => exec_validate_structure(args, ctx),
            "resolve_name_or_cas" => exec_resolve_name_or_cas(args, ctx),
            "predict_nmr_shifts" => exec_predict_nmr_shifts(args, ctx),
            "auto_assign_nmr" => exec_auto_assign_nmr(args, ctx, &self.nmr_pipeline),
            "compute_medchem_descriptors" => exec_compute_medchem_descriptors(args, ctx),
            "calculate_stoichiometry" => exec_calculate_stoichiometry(args, ctx),
            other => Err(AiError::UnknownTool(other.to_owned())),
        }
    }
}

fn damerau_levenshtein(a: &str, b: &str) -> usize {
    let a: Vec<char> = a.chars().collect();
    let b: Vec<char> = b.chars().collect();
    let m = a.len();
    let n = b.len();
    if m == 0 {
        return n;
    }
    if n == 0 {
        return m;
    }
    let mut d = vec![vec![0usize; n + 1]; m + 1];
    for (i, row) in d.iter_mut().enumerate().take(m + 1) {
        row[0] = i;
    }
    for (j, cell) in d[0].iter_mut().enumerate().take(n + 1) {
        *cell = j;
    }
    for i in 1..=m {
        for j in 1..=n {
            let cost = usize::from(a[i - 1] != b[j - 1]);
            let mut best = (d[i - 1][j] + 1)
                .min(d[i][j - 1] + 1)
                .min(d[i - 1][j - 1] + cost);
            if i > 1 && j > 1 && a[i - 1] == b[j - 2] && a[i - 2] == b[j - 1] {
                best = best.min(d[i - 2][j - 2] + 1);
            }
            d[i][j] = best;
        }
    }
    d[m][n]
}

fn validate_closed_tool_args(
    tool_name: &str,
    input_schema: &Value,
    args: Value,
) -> Result<Value, AiError> {
    let normalized = match args {
        Value::Null => json!({}),
        Value::Object(map) => Value::Object(map),
        _ => {
            return Err(AiError::InvalidArgs {
                tool: tool_name.to_owned(),
                message: "tool arguments must be a JSON object or null".to_owned(),
            });
        }
    };

    let valid_keys: BTreeSet<&str> = input_schema
        .get("properties")
        .and_then(Value::as_object)
        .map(|props| props.keys().map(String::as_str).collect())
        .unwrap_or_default();

    let mut unknown_arguments: Vec<String> = normalized
        .as_object()
        .expect("object")
        .keys()
        .filter(|k| !valid_keys.contains(k.as_str()))
        .cloned()
        .collect();

    if unknown_arguments.is_empty() {
        return Ok(normalized);
    }

    unknown_arguments.sort();
    let mut did_you_mean: BTreeMap<String, String> = BTreeMap::new();
    for bad in &unknown_arguments {
        let bad_lower = bad.to_ascii_lowercase();
        let mut best: Option<(usize, &str)> = None;
        for &valid in &valid_keys {
            let dist = damerau_levenshtein(&bad_lower, &valid.to_ascii_lowercase());
            if dist <= 3 {
                match best {
                    None => best = Some((dist, valid)),
                    Some((best_dist, best_key))
                        if dist < best_dist || (dist == best_dist && valid < best_key) =>
                    {
                        best = Some((dist, valid));
                    }
                    _ => {}
                }
            }
        }
        if let Some((_, suggestion)) = best {
            did_you_mean.insert(bad.clone(), suggestion.to_owned());
        }
    }

    let payload = json!({
        "code": "UNKNOWN_ARGUMENT",
        "tool": tool_name,
        "executed": false,
        "unknown_arguments": unknown_arguments,
        "did_you_mean": did_you_mean,
    });
    Err(AiError::InvalidArgs {
        tool: tool_name.to_owned(),
        message: payload.to_string(),
    })
}

fn extract_design_join_metadata(args: &Value) -> BTreeMap<&'static str, String> {
    let mut out = BTreeMap::new();
    for key in ["compound_id", "batch_id", "assay_id"] {
        if let Some(val) = args
            .get(key)
            .and_then(Value::as_str)
            .map(str::trim)
            .filter(|s| !s.is_empty())
        {
            out.insert(key, val.to_owned());
        }
    }
    out
}

/// Formats a compact, deterministic atom topology table for grounding AI atom-targeted edits
/// (`"Highlight Reactive Site"`, circular badges, ring fills) to exact real atom indices & IDs.
#[must_use]
pub fn format_atom_topology_table(scene: &SceneGraph) -> String {
    let mut id_to_idx: BTreeMap<u64, usize> = BTreeMap::new();
    let mut id_to_elem: BTreeMap<u64, &str> = BTreeMap::new();
    for (idx, a) in scene.atoms.iter().enumerate() {
        id_to_idx.insert(a.id.0, idx);
        id_to_elem.insert(a.id.0, a.element.as_str());
    }
    let mut adj: BTreeMap<u64, Vec<String>> = BTreeMap::new();
    for b in &scene.bonds {
        let ord = format!("{:?}", b.order).to_ascii_lowercase();
        let e_end = id_to_elem.get(&b.end.0).copied().unwrap_or("?");
        let i_end = id_to_idx.get(&b.end.0).copied().unwrap_or(0);
        adj.entry(b.begin.0)
            .or_default()
            .push(format!("idx={i_end}(id={},{}[{ord}])", b.end.0, e_end));

        let e_beg = id_to_elem.get(&b.begin.0).copied().unwrap_or("?");
        let i_beg = id_to_idx.get(&b.begin.0).copied().unwrap_or(0);
        adj.entry(b.end.0)
            .or_default()
            .push(format!("idx={i_beg}(id={},{}[{ord}])", b.begin.0, e_beg));
    }

    let mut lines = Vec::with_capacity(scene.atoms.len() + 1);
    lines.push(format!(
        "Atom Topology ({} atoms, {} bonds; style={}):",
        scene.atoms.len(),
        scene.bonds.len(),
        scene.style_id
    ));
    for (idx, a) in scene.atoms.iter().enumerate() {
        let chg = if a.formal_charge > 0 {
            format!("+{}", a.formal_charge)
        } else if a.formal_charge < 0 {
            format!("{}", a.formal_charge)
        } else {
            "0".to_owned()
        };
        let nbs = adj
            .get(&a.id.0)
            .map(|v| v.join(", "))
            .unwrap_or_default();
        lines.push(format!(
            "idx={idx} id={} {} q={chg} H={} ({:.1}, {:.1}) -> [{nbs}]",
            a.id.0, a.element, a.implicit_h, a.position.x, a.position.y
        ));
    }
    lines.join("\n")
}

// ============================================================================
// Bidirectional Live Bridge GET Client Helpers (1.5s timeout, PID & loopback verified)
// ============================================================================

/// Maximum HTTP response payload accepted from the local desktop Live Bridge (32 MiB).
const MAX_BRIDGE_RESPONSE_BYTES: u64 = 32 * 1024 * 1024;

fn live_bridge_http_client() -> Option<&'static reqwest::blocking::Client> {
    static CLIENT: OnceLock<Option<reqwest::blocking::Client>> = OnceLock::new();
    CLIENT
        .get_or_init(|| {
            reqwest::blocking::Client::builder()
                .timeout(Duration::from_millis(1500))
                .redirect(Policy::none())
                .build()
                .ok()
        })
        .as_ref()
}

pub(crate) fn resolve_live_bridge_info(ctx: &mut ToolContext) -> Option<LiveBridgeInfo> {
    let stale_or_invalid = ctx.live_bridge.as_ref().is_some_and(|b| {
        b.pid.is_some_and(|pid| !is_process_alive(pid))
            || validate_loopback_bridge_url(&b.url).is_err()
    });
    if stale_or_invalid {
        ctx.live_bridge = None;
    }
    if ctx.live_bridge.is_none()
        && let Some(ref cfg) = ctx.live_bridge_discovery
    {
        ctx.live_bridge = discover_live_bridge(
            cfg.url_override.as_deref(),
            cfg.token_override.as_deref(),
            cfg.discovery_file.as_deref(),
        );
    }
    ctx.live_bridge.clone()
}

fn live_bridge_get_json<T: serde::de::DeserializeOwned>(
    bridge: &LiveBridgeInfo,
    path: &str,
) -> Option<T> {
    if let Some(pid) = bridge.pid
        && !is_process_alive(pid)
    {
        return None;
    }
    let base_url = validate_loopback_bridge_url(&bridge.url).ok()?;
    let client = live_bridge_http_client()?;
    let url = format!("{}{path}", base_url.as_str().trim_end_matches('/'));
    let mut req = client.get(&url);
    if !bridge.token.is_empty() {
        req = req
            .header("X-BondSmith-Token", bridge.token.expose())
            .bearer_auth(bridge.token.expose());
    }
    let resp = req.send().ok()?;
    if !resp.status().is_success() {
        return None;
    }
    let mut buf = Vec::new();
    resp.take(MAX_BRIDGE_RESPONSE_BYTES + 1)
        .read_to_end(&mut buf)
        .ok()?;
    if (buf.len() as u64) > MAX_BRIDGE_RESPONSE_BYTES {
        return None;
    }
    serde_json::from_slice::<T>(&buf).ok()
}

#[derive(Deserialize)]
#[serde(untagged)]
enum LiveScenePayload {
    Wrapped { scene: SceneGraph },
    Direct(SceneGraph),
}

#[derive(Deserialize)]
#[serde(untagged)]
enum SelectionIdItem {
    Str(String),
    Num(u64),
}

impl SelectionIdItem {
    fn into_string(self) -> String {
        match self {
            Self::Str(s) => s,
            Self::Num(n) => n.to_string(),
        }
    }
}

#[derive(Deserialize)]
#[serde(untagged)]
enum LiveSelectionPayload {
    Selection { selection: Vec<SelectionIdItem> },
    SelectionIds { selection_ids: Vec<SelectionIdItem> },
    Ids { ids: Vec<SelectionIdItem> },
    Direct(Vec<SelectionIdItem>),
}

#[derive(Deserialize)]
#[serde(untagged)]
enum LiveNmrPayload {
    Nmr { nmr: LiveNmrSnapshot },
    Snapshot { snapshot: LiveNmrSnapshot },
    Direct(LiveNmrSnapshot),
}

/// Fetches `GET /api/study` from a live BondSmith desktop instance (gracefully returning `None`
/// if unavailable, dead PID, non-loopback URL, 404, oversized > 32 MiB, or timeout > 1.5s).
#[must_use]
pub fn fetch_live_study(bridge: &LiveBridgeInfo) -> Option<Value> {
    live_bridge_get_json::<Value>(bridge, "/api/study")
}

/// Fetches `GET /api/scene` from a live BondSmith desktop instance.
#[must_use]
pub fn fetch_live_scene(bridge: &LiveBridgeInfo) -> Option<SceneGraph> {
    match live_bridge_get_json::<LiveScenePayload>(bridge, "/api/scene")? {
        LiveScenePayload::Wrapped { scene } | LiveScenePayload::Direct(scene) => Some(scene),
    }
}

/// Fetches `GET /api/selection` from a live BondSmith desktop instance.
#[must_use]
pub fn fetch_live_selection(bridge: &LiveBridgeInfo) -> Option<Vec<String>> {
    let items = match live_bridge_get_json::<LiveSelectionPayload>(bridge, "/api/selection")? {
        LiveSelectionPayload::Selection { selection } => selection,
        LiveSelectionPayload::SelectionIds { selection_ids } => selection_ids,
        LiveSelectionPayload::Ids { ids } => ids,
        LiveSelectionPayload::Direct(v) => v,
    };
    Some(items.into_iter().map(SelectionIdItem::into_string).collect())
}

/// Fetches `GET /api/nmr` from a live BondSmith desktop instance.
#[must_use]
pub fn fetch_live_nmr(bridge: &LiveBridgeInfo) -> Option<LiveNmrSnapshot> {
    match live_bridge_get_json::<LiveNmrPayload>(bridge, "/api/nmr")? {
        LiveNmrPayload::Nmr { nmr }
        | LiveNmrPayload::Snapshot { snapshot: nmr }
        | LiveNmrPayload::Direct(nmr) => Some(nmr),
    }
}

fn resolve_live_nmr_snapshot(ctx: &mut ToolContext) -> Option<LiveNmrSnapshot> {
    if let Some(bridge) = resolve_live_bridge_info(ctx) {
        if let Some(fetched) = fetch_live_nmr(&bridge) {
            ctx.live_nmr_snapshot = Some(fetched.clone());
            return Some(fetched);
        }
        return None;
    }
    ctx.live_nmr_snapshot.clone()
}

fn exec_lookup_reagent(args: Value) -> Result<ToolExecutionOutput, AiError> {
    let query = args
        .get("query")
        .and_then(Value::as_str)
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .ok_or_else(|| AiError::InvalidArgs {
            tool: "lookup_reagent".to_owned(),
            message: "`query` is required and must be non-empty".to_owned(),
        })?;
    let limit = args
        .get("limit")
        .and_then(Value::as_u64)
        .unwrap_or(8)
        .clamp(1, 25) as usize;
    let all_matches = lookup_reagent(query);
    let total_matches = all_matches.len();
    let shown: Vec<Value> = all_matches
        .into_iter()
        .take(limit)
        .map(|entry| serde_json::to_value(entry).unwrap_or_else(|_| json!({})))
        .collect();

    let summary = if let Some(first) = shown.first() {
        format!(
            "Found {total_matches} reagent match(es) for `{query}` (top: {}, MW {})",
            first
                .get("canonical_name")
                .and_then(Value::as_str)
                .unwrap_or("?"),
            first
                .get("mw")
                .and_then(Value::as_f64)
                .map(|m| format!("{m:.2}"))
                .unwrap_or_else(|| "?".to_owned())
        )
    } else {
        format!("No offline reagent catalog matches for `{query}`")
    };

    Ok(ToolExecutionOutput {
        result: json!({
            "query": query,
            "total_matches": total_matches,
            "matches": shown,
        }),
        mutated_scene: None,
        summary,
    })
}

fn exec_analyze_molecule(args: Value) -> Result<ToolExecutionOutput, AiError> {
    let bridge = chem_rdkit_bridge::bridge().map_err(|e| AiError::Chemistry(e.to_string()))?;
    let mol = if let Some(smiles) = args
        .get("smiles")
        .and_then(Value::as_str)
        .map(str::trim)
        .filter(|s| !s.is_empty())
    {
        bridge
            .from_smiles(smiles)
            .map_err(|e| AiError::Chemistry(format!("RDKit SMILES parse failed: {e}")))?
    } else if let Some(mb) = args
        .get("molblock")
        .and_then(Value::as_str)
        .filter(|s| !s.trim().is_empty())
    {
        bridge
            .properties_from_molblock(mb)
            .map_err(|e| AiError::Chemistry(format!("RDKit molblock parse failed: {e}")))?
    } else {
        return Err(AiError::InvalidArgs {
            tool: "analyze_molecule".to_owned(),
            message: "expected non-empty `smiles` or `molblock`".to_owned(),
        });
    };

    let props = mol
        .properties()
        .map_err(|e| AiError::Chemistry(e.to_string()))?;

    let heavy_atoms = mol.atoms.iter().filter(|a| a.atomic_num > 1).count();
    let ring_count = mol
        .bonds
        .len()
        .saturating_add(mol.num_fragments as usize)
        .saturating_sub(mol.atoms.len());
    let stereocenters = mol
        .stereo
        .iter()
        .filter(|s| s.kind == chem_rdkit_bridge::StereoKind::Atom)
        .count();

    let adducts = props.adducts.as_ref().map(|a| {
        json!({
            "m_plus_h": round4(a.m_plus_h),
            "m_plus_na": round4(a.m_plus_na),
            "m_plus_k": round4(a.m_plus_k),
            "m_minus_h": round4(a.m_minus_h),
            "m_plus_cl": round4(a.m_plus_cl),
        })
    });

    let result = json!({
        "canonical_smiles": props.canonical_smiles,
        "inchi": props.inchi,
        "inchikey": props.inchikey,
        "hill_formula": props.hill_formula,
        "monoisotopic_mass": props.monoisotopic_mass,
        "average_mw": props.average_mw,
        "net_charge": props.net_charge,
        "hrms_adducts": adducts,
        "heavy_atom_count": heavy_atoms,
        "bond_count": mol.bonds.len(),
        "ring_count_cyclomatic": ring_count,
        "stereocenter_count": stereocenters,
        "num_fragments": mol.num_fragments,
        "cip_labels": props.cip.iter().map(|c| format!("{:?}#{}={}", c.kind, c.index, String::from(c.label.clone()))).collect::<Vec<_>>(),
    });

    let summary = format!(
        "Analyzed {} ({}, exact mass {:.4} Da, InChIKey {})",
        props.hill_formula,
        props.canonical_smiles,
        props.monoisotopic_mass,
        props.inchikey.as_deref().unwrap_or("N/A")
    );
    Ok(ToolExecutionOutput {
        result,
        mutated_scene: None,
        summary,
    })
}

fn exec_add_molecule(args: Value, ctx: &mut ToolContext) -> Result<ToolExecutionOutput, AiError> {
    let smiles = args
        .get("smiles")
        .and_then(Value::as_str)
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .ok_or_else(|| AiError::InvalidArgs {
            tool: "add_molecule_to_canvas".to_owned(),
            message: "`smiles` is required".to_owned(),
        })?;
    let style_id = args.get("style_id").and_then(Value::as_str);
    let style = ctx.resolve_style(style_id)?;
    let bridge = chem_rdkit_bridge::bridge().map_err(|e| AiError::Chemistry(e.to_string()))?;
    let mol = bridge
        .from_smiles(smiles)
        .map_err(|e| AiError::Chemistry(e.to_string()))?;

    let mut scene = if let Some(bridge) = resolve_live_bridge_info(ctx)
        && let Some(live_scene) = fetch_live_scene(&bridge)
    {
        live_scene
    } else if let Some(ref active) = ctx.active_scene {
        active.clone()
    } else {
        SceneGraph::new(&style.id)
    };

    let x_val = args.get("x").filter(|v| !v.is_null());
    let y_val = args.get("y").filter(|v| !v.is_null());
    let pos = match (x_val, y_val) {
        (Some(xv), Some(yv)) => {
            let x = xv.as_f64().filter(|v| v.is_finite()).ok_or_else(|| AiError::InvalidArgs {
                tool: "add_molecule_to_canvas".to_owned(),
                message: "`x` must be a finite number".to_owned(),
            })?;
            let y = yv.as_f64().filter(|v| v.is_finite()).ok_or_else(|| AiError::InvalidArgs {
                tool: "add_molecule_to_canvas".to_owned(),
                message: "`y` must be a finite number".to_owned(),
            })?;
            Some((x, y))
        }
        (None, None) => None,
        _ => {
            return Err(AiError::InvalidArgs {
                tool: "add_molecule_to_canvas".to_owned(),
                message: "provide both `x` and `y`, or omit both for automatic placement".to_owned(),
            });
        }
    };
    let label = args.get("label").and_then(Value::as_str);
    let color = args.get("color").and_then(Value::as_str);

    let (added_ids, center) = add_molecule_to_scene(&mut scene, &mol, pos, label, color, &style)?;
    refresh_context_after_scene_mutation(ctx, &scene);

    let props = mol
        .properties()
        .map_err(|e| AiError::Chemistry(e.to_string()))?;
    let result = json!({
        "added_atom_ids": added_ids,
        "placed_center_pt": { "x": center.x, "y": center.y },
        "formula": props.hill_formula,
        "canonical_smiles": props.canonical_smiles,
        "inchikey": props.inchikey,
        "total_scene_atoms": scene.atoms.len(),
        "total_scene_bonds": scene.bonds.len(),
    });
    let summary = format!(
        "Added {} ({} atoms) at ({:.1}, {:.1}) pt",
        props.hill_formula,
        added_ids.len(),
        center.x,
        center.y
    );
    Ok(ToolExecutionOutput {
        result,
        mutated_scene: Some(scene),
        summary,
    })
}

fn exec_build_reaction_scheme(
    args: Value,
    ctx: &mut ToolContext,
) -> Result<ToolExecutionOutput, AiError> {
    let spec: ReactionSchemeSpec = serde_json::from_value(args).map_err(|e| {
        AiError::InvalidArgs {
            tool: "build_reaction_scheme".to_owned(),
            message: e.to_string(),
        }
    })?;
    let style = ctx.resolve_style(spec.style_id.as_deref())?;
    let (scene, summary_dto) = build_reaction_scheme(&spec, &style)?;
    refresh_context_after_scene_mutation(ctx, &scene);

    let summary = format!(
        "Built {}-panel reaction scheme in {} ({} atoms, {} bonds, {} arrows, {} shapes, {:.1}x{:.1} pt)",
        summary_dto.panels,
        summary_dto.style_id,
        summary_dto.atoms,
        summary_dto.bonds,
        summary_dto.arrows,
        summary_dto.shapes,
        summary_dto.width_pt,
        summary_dto.height_pt
    );
    let result = json!({
        "summary": summary_dto,
        "scene": scene,
    });
    Ok(ToolExecutionOutput {
        result,
        mutated_scene: Some(scene),
        summary,
    })
}

fn exec_style_and_annotate(
    args: Value,
    ctx: &mut ToolContext,
) -> Result<ToolExecutionOutput, AiError> {
    let spec: StyleAnnotateSpec = serde_json::from_value(args).map_err(|e| {
        AiError::InvalidArgs {
            tool: "style_and_annotate_scene".to_owned(),
            message: e.to_string(),
        }
    })?;
    if let Some(ref sid) = spec.style_id {
        let _ = ctx.resolve_style(Some(sid))?;
    }
    let mut scene = if let Some(bridge) = resolve_live_bridge_info(ctx)
        && let Some(live_scene) = fetch_live_scene(&bridge)
    {
        live_scene
    } else if let Some(ref active) = ctx.active_scene {
        active.clone()
    } else if let Some(ref raw_json) = ctx.live_scene_json
        && let Ok(parsed) = serde_json::from_str::<SceneGraph>(raw_json)
    {
        parsed
    } else {
        SceneGraph::new(DEFAULT_STYLE_ID)
    };

    let changes = style_and_annotate_scene(&mut scene, &spec)?;
    refresh_context_after_scene_mutation(ctx, &scene);

    let result = json!({
        "changes_applied": changes,
        "style_id": scene.style_id,
        "atoms": scene.atoms.len(),
        "bonds": scene.bonds.len(),
        "arrows": scene.arrows.len(),
        "text_boxes": scene.text_boxes.len(),
        "stamps": scene.stamps.len(),
        "shapes": scene.shapes.len(),
        "ring_fills": scene.ring_fills.len(),
    });
    Ok(ToolExecutionOutput {
        result,
        mutated_scene: Some(scene),
        summary: format!("Applied {changes} style/annotation mutation(s) to SceneGraph"),
    })
}

fn export_chemical_interchange(
    scene: &SceneGraph,
    format: ExportFormat,
    title: Option<&str>,
    include_hydrogens: bool,
) -> Result<ExportedFigure, AiError> {
    let (width_pt, height_pt) = scene
        .bounding_box()
        .map(|(min, max)| ((max.x - min.x).max(0.0), (max.y - min.y).max(0.0)))
        .unwrap_or((0.0, 0.0));
    let clean_title = title
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .unwrap_or("BondSmith");

    let bytes = match format {
        ExportFormat::Cdx => export_cdx(scene)
            .map_err(|e| AiError::Scene(format!("CDX export failed: {e}")))?,
        ExportFormat::Cdxml => export_cdxml(scene)
            .map_err(|e| AiError::Scene(format!("CDXML export failed: {e}")))?
            .into_bytes(),
        ExportFormat::MolV2000 => export_mol_v2000(scene)
            .map_err(|e| AiError::Scene(format!("MOL V2000 export failed: {e}")))?
            .into_bytes(),
        ExportFormat::MolV3000 => export_mol_v3000(scene)
            .map_err(|e| AiError::Scene(format!("MOL V3000 export failed: {e}")))?
            .into_bytes(),
        ExportFormat::Sdf => export_sdf(&[(scene, clean_title, &[])])
            .map_err(|e| AiError::Scene(format!("SDF export failed: {e}")))?
            .into_bytes(),
        ExportFormat::Xyz => {
            scene
                .validate()
                .map_err(|e| AiError::Scene(format!("scene validation failed: {e}")))?;
            let conf = generate_conformer_3d(scene, include_hydrogens);
            export_xyz(&conf, clean_title).into_bytes()
        }
        ExportFormat::Svg | ExportFormat::Pdf | ExportFormat::Png600Dpi => {
            return Err(AiError::InvalidArgs {
                tool: "export_publication_figure".to_owned(),
                message: "internal error: figure format routed to chemical exporter".to_owned(),
            });
        }
    };

    Ok(ExportedFigure {
        format,
        bytes,
        width_pt,
        height_pt,
    })
}

fn exec_export_figure(args: Value, ctx: &mut ToolContext) -> Result<ToolExecutionOutput, AiError> {
    let fmt_str = args
        .get("format")
        .and_then(Value::as_str)
        .ok_or_else(|| AiError::InvalidArgs {
            tool: "export_publication_figure".to_owned(),
            message: "`format` is required (svg, pdf, png_600dpi, cdx, cdxml, mol_v2000, mol_v3000, sdf, or xyz)".to_owned(),
        })?;
    let format = ExportFormat::parse(fmt_str)?;
    let exporter = if format.is_chemical_interchange() {
        None
    } else {
        Some(ctx.exporter.clone().ok_or_else(|| {
            AiError::NoRenderer(
                "no FigureExporter is attached in this host context; connect chem-render to export vector/raster figures"
                    .to_owned(),
            )
        })?)
    };

    let scene = if let Some(scene_val) = args
        .get("scene")
        .filter(|v| !v.is_null())
        .or_else(|| args.get("scene_json").filter(|v| !v.is_null()))
    {
        parse_scene_value(scene_val, "export_publication_figure", "scene")?
    } else if let Some(path_str) = args
        .get("study_path")
        .and_then(Value::as_str)
        .map(str::trim)
        .filter(|s| !s.is_empty())
    {
        let resolved_study = resolve_workspace_path(ctx, Path::new(path_str), true)?;
        let study = load_study_path(&resolved_study)?;
        if study.compounds.is_empty() {
            return Err(AiError::Scene("study contains no compounds".to_owned()));
        }
        let available_ids: Vec<String> = study.compounds.keys().cloned().collect();
        let requested_compound_id = args
            .get("compound_id")
            .and_then(Value::as_str)
            .map(str::trim)
            .filter(|s| !s.is_empty());
        if let Some(cid) = requested_compound_id {
            study
                .compounds
                .get(cid)
                .or_else(|| study.compounds.values().find(|c| c.meta.id == cid))
                .map(|c| c.structure.clone())
                .ok_or_else(|| AiError::InvalidArgs {
                    tool: "export_publication_figure".to_owned(),
                    message: format!(
                        "unknown `compound_id` `{cid}` in study (available: {})",
                        available_ids.join(", ")
                    ),
                })?
        } else if study.compounds.len() > 1 {
            return Err(AiError::InvalidArgs {
                tool: "export_publication_figure".to_owned(),
                message: format!(
                    "study contains {} compounds; specify `compound_id` explicitly (available: {})",
                    study.compounds.len(),
                    available_ids.join(", ")
                ),
            });
        } else {
            study
                .compounds
                .into_values()
                .next()
                .map(|c| c.structure)
                .ok_or_else(|| AiError::Scene("study contains no compounds".to_owned()))?
        }
    } else if let Some(live_or_active) = resolve_active_or_live_scene(ctx) {
        live_or_active
    } else {
        return Err(AiError::InvalidArgs {
            tool: "export_publication_figure".to_owned(),
            message: "no active SceneGraph, `scene`, or `study_path` supplied".to_owned(),
        });
    };

    let exported = if let Some(exporter) = exporter {
        // An explicit `style_id` argument is validated strictly; a scene's own (possibly custom,
        // user-loaded) `style_id` falls back to the default style instead of failing the export.
        let style = match args
            .get("style_id")
            .and_then(Value::as_str)
            .map(str::trim)
            .filter(|s| !s.is_empty())
        {
            Some(explicit) => ctx.resolve_style(Some(explicit))?,
            None => match ctx.styles.get(scene.style_id.as_str()) {
                Some(s) => s.clone(),
                None => ctx.resolve_style(None)?,
            },
        };
        exporter.export(&scene, &style, format)?
    } else {
        let title = args.get("title").and_then(Value::as_str);
        let include_h = args
            .get("include_hydrogens")
            .and_then(Value::as_bool)
            .unwrap_or(true);
        export_chemical_interchange(&scene, format, title, include_h)?
    };

    let raw_sha256 = sha256_hex(&exported.bytes);
    let app_version = env!("CARGO_PKG_VERSION");

    let overwrite = args
        .get("overwrite")
        .and_then(Value::as_bool)
        .unwrap_or(false);
    let emit_osi_sidecar = args
        .get("emit_osi_sidecar")
        .and_then(Value::as_bool)
        .unwrap_or(false);

    let mut written_path: Option<String> = None;
    let mut osi_sidecar_path: Option<String> = None;
    if let Some(out) = args
        .get("output_path")
        .and_then(Value::as_str)
        .map(str::trim)
        .filter(|s| !s.is_empty())
    {
        let p = Path::new(out);
        let expected_ext = format.extension();
        let actual_ext = p.extension().and_then(|e| e.to_str()).unwrap_or("");
        if !actual_ext.eq_ignore_ascii_case(expected_ext) {
            return Err(AiError::InvalidArgs {
                tool: "export_publication_figure".to_owned(),
                message: format!(
                    "output_path `{out}` must end with `.{expected_ext}` for format `{}`",
                    fmt_str
                ),
            });
        }
        let resolved_out = resolve_workspace_path(ctx, p, false)?;
        validate_export_path_no_symlinks(&resolved_out, out)?;
        if let Some(ref allowed_dir) = ctx.allowed_export_dir {
            ensure_path_within_dir(&resolved_out, allowed_dir)?;
        }
        write_export_file_safely(&resolved_out, out, &exported.bytes, overwrite)?;
        written_path = Some(redact_path_for_privacy(&resolved_out, ctx));

        if exported.format == ExportFormat::Svg && emit_osi_sidecar {
            let stem = resolved_out
                .file_stem()
                .and_then(|s| s.to_str())
                .filter(|s| !s.is_empty())
                .unwrap_or("figure");
            let sidecar_file = resolved_out.with_file_name(format!("{stem}.osi-molecule.json"));
            let resolved_sidecar = resolve_workspace_path(ctx, &sidecar_file, false)?;
            let sidecar_display = resolved_sidecar.display().to_string();
            validate_export_path_no_symlinks(&resolved_sidecar, &sidecar_display)?;
            if let Some(ref allowed_dir) = ctx.allowed_export_dir {
                ensure_path_within_dir(&resolved_sidecar, allowed_dir)?;
            }
            let sidecar_payload = json!({
                "schema": "osi.molecule/1",
                "raw_sha256": raw_sha256,
                "scene_json": scene,
                "app_version": app_version,
                "palette": "okabe-ito",
            });
            let sidecar_bytes = serde_json::to_vec_pretty(&sidecar_payload)?;
            write_export_file_safely(&resolved_sidecar, &sidecar_display, &sidecar_bytes, overwrite)?;
            osi_sidecar_path = Some(redact_path_for_privacy(&resolved_sidecar, ctx));
        }
    }

    let mut inline_omitted = false;
    let mut result = json!({
        "format": exported.format,
        "mime_type": exported.format.mime_type(),
        "extension": exported.format.extension(),
        "byte_length": exported.bytes.len(),
        "width_pt": exported.width_pt,
        "height_pt": exported.height_pt,
        "output_path": written_path,
        "osi_sidecar_path": osi_sidecar_path,
        "raw_sha256": raw_sha256,
        "app_version": app_version,
        "palette": "okabe-ito",
    });
    if let Some(obj) = result.as_object_mut() {
        if exported.format == ExportFormat::Svg {
            if exported.bytes.len() > MAX_INLINE_SVG_BYTES {
                inline_omitted = true;
                obj.insert("svg_omitted".to_owned(), Value::Bool(true));
                obj.insert(
                    "svg_omitted_reason".to_owned(),
                    Value::String("exceeds_inline_limit_512kib".to_owned()),
                );
                obj.insert("bytes".to_owned(), json!(exported.bytes.len()));
            } else {
                let svg_val = match String::from_utf8(exported.bytes.clone()) {
                    Ok(s) => Value::String(s),
                    Err(_) => Value::Null,
                };
                obj.insert("svg_text".to_owned(), svg_val);
            }
        } else if exported.format.is_text_interchange() {
            obj.insert("svg_text".to_owned(), Value::Null);
            if exported.bytes.len() > MAX_INLINE_SVG_BYTES {
                inline_omitted = true;
                obj.insert("content_omitted".to_owned(), Value::Bool(true));
                obj.insert(
                    "content_omitted_reason".to_owned(),
                    Value::String("exceeds_inline_limit_512kib".to_owned()),
                );
                obj.insert("bytes".to_owned(), json!(exported.bytes.len()));
            } else {
                let text_val = match String::from_utf8(exported.bytes.clone()) {
                    Ok(s) => Value::String(s),
                    Err(_) => Value::Null,
                };
                obj.insert("content_text".to_owned(), text_val);
            }
        } else {
            obj.insert("svg_text".to_owned(), Value::Null);
        }
    }
    Ok(ToolExecutionOutput {
        result,
        mutated_scene: None,
        summary: if inline_omitted {
            format!(
                "Exported {} ({} bytes, {:.1}x{:.1} pt; inline content omitted > {} bytes)",
                exported.format.extension().to_uppercase(),
                exported.bytes.len(),
                exported.width_pt,
                exported.height_pt,
                MAX_INLINE_SVG_BYTES
            )
        } else {
            format!(
                "Exported {} ({} bytes, {:.1}x{:.1} pt)",
                exported.format.extension().to_uppercase(),
                exported.bytes.len(),
                exported.width_pt,
                exported.height_pt
            )
        },
    })
}

fn exec_process_bruker(
    args: Value,
    ctx: &mut ToolContext,
    nmr_pipeline: &Arc<Mutex<Pipeline1D>>,
) -> Result<ToolExecutionOutput, AiError> {
    let max_peaks = args
        .get("max_peaks")
        .and_then(Value::as_u64)
        .map(|v| v as usize)
        .unwrap_or(DEFAULT_NMR_MAX_PEAKS);
    let design_meta = extract_design_join_metadata(&args);

    let mut summary_dto = match args.get("bruker_path") {
        Some(v) if !v.is_null() => {
            let p = v
                .as_str()
                .map(str::trim)
                .filter(|s| !s.is_empty())
                .ok_or_else(|| AiError::InvalidArgs {
                    tool: "process_bruker_1d_nmr".to_owned(),
                    message: "`bruker_path` must be a non-empty path string or \"live\"".to_owned(),
                })?;
            if p.eq_ignore_ascii_case("live") {
                if let Some(snap) = resolve_live_nmr_snapshot(ctx) {
                    process_live_nmr_snapshot(&snap, max_peaks)?
                } else {
                    return Err(AiError::InvalidArgs {
                        tool: "process_bruker_1d_nmr".to_owned(),
                        message: "no live NMR spectrum is attached for `bruker_path: \"live\"`"
                            .to_owned(),
                    });
                }
            } else {
                // Explicit filesystem path: enforce workspace root and NEVER silently fall back to live!
                let resolved = resolve_workspace_path(ctx, Path::new(p), true)?;
                let mut pipe = nmr_pipeline
                    .lock()
                    .map_err(|_| AiError::Nmr("NMR DSP pipeline lock poisoned".to_owned()))?;
                let mut processed = process_bruker_1d_with_pipeline(&resolved, max_peaks, &mut pipe)?;
                processed.folder = redact_path_for_privacy(&resolved, ctx);
                processed
            }
        }
        _ => {
            if let Some(snap) = resolve_live_nmr_snapshot(ctx) {
                process_live_nmr_snapshot(&snap, max_peaks)?
            } else {
                return Err(AiError::InvalidArgs {
                    tool: "process_bruker_1d_nmr".to_owned(),
                    message: "`bruker_path` is required when no live NMR spectrum is active"
                        .to_owned(),
                });
            }
        }
    };

    if summary_dto.source.as_deref() == Some("bruker_disk") {
        let p = Path::new(&summary_dto.folder);
        if p.is_absolute() {
            summary_dto.folder = redact_path_for_privacy(p, ctx);
        }
    }

    let summary = format!(
        "Processed {} {} ({:.1} MHz, {}): {} peaks, {} multiplets, SNR {:.1}, PH0 {:.1}°",
        summary_dto.nucleus,
        summary_dto.pulse_program,
        summary_dto.spectrometer_mhz,
        summary_dto.solvent,
        summary_dto.peaks.len(),
        summary_dto.multiplets.len(),
        summary_dto.snr,
        summary_dto.ph0_deg
    );
    let mut result = serde_json::to_value(&summary_dto)?;
    if let Some(obj) = result.as_object_mut() {
        for (k, v) in design_meta {
            obj.insert(k.to_owned(), Value::String(v));
        }
    }
    Ok(ToolExecutionOutput {
        result,
        mutated_scene: None,
        summary,
    })
}

fn exec_check_consistency(
    args: Value,
    ctx: &mut ToolContext,
    nmr_pipeline: &Arc<Mutex<Pipeline1D>>,
) -> Result<ToolExecutionOutput, AiError> {
    let smiles = args
        .get("smiles")
        .and_then(Value::as_str)
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .ok_or_else(|| AiError::InvalidArgs {
            tool: "check_nmr_structure_consistency".to_owned(),
            message: "`smiles` is required".to_owned(),
        })?;

    let bridge = chem_rdkit_bridge::bridge().map_err(|e| AiError::Chemistry(e.to_string()))?;
    let mol = bridge
        .from_smiles(smiles)
        .map_err(|e| AiError::Chemistry(e.to_string()))?;

    let (peaks, inferred_nuc, inferred_solvent, temp_k, pre_excluded) = match args.get("bruker_path") {
        Some(v) if !v.is_null() => {
            let bpath = v
                .as_str()
                .map(str::trim)
                .filter(|s| !s.is_empty())
                .ok_or_else(|| AiError::InvalidArgs {
                    tool: "check_nmr_structure_consistency".to_owned(),
                    message: "`bruker_path` must be a non-empty path string or \"live\"".to_owned(),
                })?;
            if bpath.eq_ignore_ascii_case("live") {
                if let Some(snap) = resolve_live_nmr_snapshot(ctx) {
                    let proc = process_live_nmr_snapshot(&snap, DEFAULT_NMR_MAX_PEAKS)?;
                    (
                        proc.peaks,
                        Some(proc.nucleus),
                        Some(proc.solvent),
                        proc.temperature_k,
                        proc.excluded_peaks,
                    )
                } else {
                    return Err(AiError::InvalidArgs {
                        tool: "check_nmr_structure_consistency".to_owned(),
                        message: "no live NMR spectrum is attached for `bruker_path: \"live\"`"
                            .to_owned(),
                    });
                }
            } else {
                // Explicit `bruker_path`: enforce workspace root and NEVER silently fall back to live!
                let resolved = resolve_workspace_path(ctx, Path::new(bpath), true)?;
                let mut pipe = nmr_pipeline
                    .lock()
                    .map_err(|_| AiError::Nmr("NMR DSP pipeline lock poisoned".to_owned()))?;
                let proc =
                    process_bruker_1d_with_pipeline(&resolved, DEFAULT_NMR_MAX_PEAKS, &mut pipe)?;
                (
                    proc.peaks,
                    Some(proc.nucleus),
                    Some(proc.solvent),
                    proc.temperature_k,
                    proc.excluded_peaks,
                )
            }
        }
        _ if args.get("peaks").is_some_and(|v| !v.is_null()) => {
            let pks = parse_flexible_peaks(args.get("peaks"))?;
            (pks, None, None, None, Vec::new())
        }
        _ => {
            if let Some(snap) = resolve_live_nmr_snapshot(ctx) {
                let proc = process_live_nmr_snapshot(&snap, DEFAULT_NMR_MAX_PEAKS)?;
                (
                    proc.peaks,
                    Some(proc.nucleus),
                    Some(proc.solvent),
                    proc.temperature_k,
                    proc.excluded_peaks,
                )
            } else {
                return Err(AiError::InvalidArgs {
                    tool: "check_nmr_structure_consistency".to_owned(),
                    message: "supply `bruker_path`, `peaks`, or attach a live NMR spectrum"
                        .to_owned(),
                });
            }
        }
    };

    let nucleus = args
        .get("nucleus")
        .and_then(Value::as_str)
        .map(ToOwned::to_owned)
        .or(inferred_nuc)
        .unwrap_or_else(|| "1H".to_owned());
    let solvent = args
        .get("solvent")
        .and_then(Value::as_str)
        .map(ToOwned::to_owned)
        .or(inferred_solvent);

    let mut report = check_nmr_structure_consistency_with_temp(
        &mol,
        &peaks,
        &nucleus,
        solvent.as_deref(),
        temp_k,
    )?;
    if !pre_excluded.is_empty() {
        for m in pre_excluded {
            if !report
                .solvent_matches
                .iter()
                .any(|e| (e.ppm - m.ppm).abs() < 1e-4)
            {
                report.solvent_matches.push(m);
            }
        }
    }
    let summary = format!(
        "Heuristic {} consistency check for {}: {} non-solvent peaks, {} solvent matches, {} finding(s)",
        report.nucleus,
        report.formula,
        report.non_solvent_peak_count,
        report.solvent_matches.len(),
        report.findings.len()
    );
    Ok(ToolExecutionOutput {
        result: serde_json::to_value(&report)?,
        mutated_scene: None,
        summary,
    })
}

fn exec_draft_experimental(
    args: Value,
    ctx: &mut ToolContext,
    nmr_pipeline: &Arc<Mutex<Pipeline1D>>,
) -> Result<ToolExecutionOutput, AiError> {
    // Allow flexible `peaks` (bare ppm floats or full NmrPeak objects)
    let mut normalized = args.clone();
    let has_explicit_peaks = if let Some(obj) = normalized.as_object_mut()
        && let Some(pks_val) = obj.get("peaks").cloned()
    {
        let parsed = parse_flexible_peaks(Some(&pks_val))?;
        let non_empty = !parsed.is_empty();
        obj.insert("peaks".to_owned(), serde_json::to_value(parsed)?);
        non_empty
    } else {
        false
    };

    if !has_explicit_peaks {
        let maybe_proc = if let Some(bpath) = args
            .get("bruker_path")
            .and_then(Value::as_str)
            .map(str::trim)
            .filter(|s| !s.is_empty() && !s.eq_ignore_ascii_case("live"))
        {
            let resolved = resolve_workspace_path(ctx, Path::new(bpath), true)?;
            let mut pipe = nmr_pipeline
                .lock()
                .map_err(|_| AiError::Nmr("NMR DSP pipeline lock poisoned".to_owned()))?;
            Some(process_bruker_1d_with_pipeline(
                &resolved,
                DEFAULT_NMR_MAX_PEAKS,
                &mut pipe,
            )?)
        } else if let Some(snap) = resolve_live_nmr_snapshot(ctx) {
            Some(process_live_nmr_snapshot(&snap, DEFAULT_NMR_MAX_PEAKS)?)
        } else {
            None
        };

        if let Some(proc) = maybe_proc
            && let Some(obj) = normalized.as_object_mut()
        {
            let chosen = if !proc.multiplets.is_empty() {
                proc.multiplets
            } else {
                proc.peaks
            };
            obj.insert("peaks".to_owned(), serde_json::to_value(chosen)?);
            if obj.get("nucleus").and_then(Value::as_str).is_none() {
                obj.insert("nucleus".to_owned(), json!(proc.nucleus));
            }
            if obj.get("spectrometer_mhz").and_then(Value::as_f64).is_none()
                && proc.spectrometer_mhz.is_finite()
                && proc.spectrometer_mhz > 0.0
            {
                obj.insert("spectrometer_mhz".to_owned(), json!(proc.spectrometer_mhz));
            }
            if obj.get("solvent").and_then(Value::as_str).is_none()
                && !proc.solvent.trim().is_empty()
            {
                obj.insert("solvent".to_owned(), json!(proc.solvent));
            }
        }
    }

    let req: ExperimentalDraftRequest =
        serde_json::from_value(normalized).map_err(|e| AiError::InvalidArgs {
            tool: "draft_experimental_section".to_owned(),
            message: e.to_string(),
        })?;
    let bridge = chem_rdkit_bridge::bridge().map_err(|e| AiError::Chemistry(e.to_string()))?;
    let mol = bridge
        .from_smiles(req.smiles.trim())
        .map_err(|e| AiError::Chemistry(e.to_string()))?;
    let draft = draft_experimental_section(&req, &mol)?;
    let summary = format!(
        "Drafted {:?} Experimental Section for {} ({})",
        draft.journal, draft.compound_name, draft.formula
    );
    Ok(ToolExecutionOutput {
        result: serde_json::to_value(&draft)?,
        mutated_scene: None,
        summary,
    })
}

fn exec_inspect_study(args: Value, ctx: &mut ToolContext) -> Result<ToolExecutionOutput, AiError> {
    if let Some(path_str) = args
        .get("path")
        .and_then(Value::as_str)
        .map(str::trim)
        .filter(|s| !s.is_empty())
    {
        let resolved = resolve_workspace_path(ctx, Path::new(path_str), true)?;
        let study = load_study_path(&resolved)?;
        let compounds: Vec<Value> = study
            .compounds
            .values()
            .map(|c| {
                json!({
                    "id": c.meta.id,
                    "label": c.meta.display_label,
                    "name": c.meta.name,
                    "smiles": c.meta.smiles,
                    "formula": c.meta.formula,
                    "inchikey": c.meta.inchi_key,
                    "atoms": c.structure.atoms.len(),
                    "bonds": c.structure.bonds.len(),
                    "spectra": c.spectra.values().map(|s| json!({
                        "id": s.meta.id,
                        "nucleus": s.meta.nucleus,
                        "mhz": s.meta.spectrometer_mhz,
                        "solvent": s.meta.solvent,
                        "vendor": s.meta.vendor,
                    })).collect::<Vec<_>>(),
                })
            })
            .collect();
        let redacted_source = redact_path_for_privacy(&resolved, ctx);
        let result = json!({
            "source": redacted_source,
            "study_id": study.manifest.study_id,
            "title": study.manifest.title,
            "active_style_id": study.style.active_style_id,
            "compound_count": compounds.len(),
            "compounds": compounds,
        });
        return Ok(ToolExecutionOutput {
            result,
            mutated_scene: None,
            summary: format!(
                "Inspected study `{}` ({} compound(s))",
                study.manifest.title,
                study.compounds.len()
            ),
        });
    }

    // Always re-fetch fresh live state when connected to a desktop Live Bridge (never serve
    // stale cached fields from an earlier tool call, and do NOT call GET /api/nmr here — use
    // `/api/study`'s existing `nmr_experiment` summary instead).
    let live_bridge = resolve_live_bridge_info(ctx);
    if live_bridge.is_none()
        && let Some(ref active_summary) = ctx.active_study_summary
    {
        let mut enriched = active_summary.clone();
        let effective_warnings: Vec<StructureWarning> = if !ctx.live_warnings.is_empty() {
            ctx.live_warnings.clone()
        } else {
            parse_live_study_warnings(active_summary)
        };
        if let Some(obj) = enriched.as_object_mut() {
            if !ctx.live_selection_ids.is_empty() && !obj.contains_key("selection_ids") {
                obj.insert("selection_ids".to_owned(), json!(ctx.live_selection_ids));
            }
            if let Some(topo) = ctx.resolved_atom_topology()
                && !obj.contains_key("atom_topology")
            {
                obj.insert("atom_topology".to_owned(), Value::String(topo));
            }
            if !effective_warnings.is_empty() {
                if !obj.contains_key("warnings") {
                    obj.insert("warnings".to_owned(), json!(effective_warnings));
                }
                if !obj.contains_key("warnings_summary") {
                    obj.insert(
                        "warnings_summary".to_owned(),
                        Value::String(format_structure_warnings_summary(&effective_warnings)),
                    );
                }
            }
            if let Some(ref nmr) = ctx.live_nmr_snapshot
                && !obj.contains_key("live_nmr")
            {
                obj.insert(
                    "live_nmr".to_owned(),
                    json!({
                        "nucleus": nmr.nucleus,
                        "spectrometer_mhz": nmr.spectrometer_mhz,
                        "solvent": nmr.solvent,
                        "points": nmr.intensity.len(),
                        "ph0_deg": nmr.ph0_deg,
                        "ph1_deg": nmr.ph1_deg,
                        "manual_shift_delta_ppm": nmr.manual_shift_delta_ppm,
                        "baseline_applied": nmr.baseline_applied,
                        "experiment_title": nmr.experiment_title,
                    }),
                );
            }
        }
        let summary = if effective_warnings.is_empty() {
            "Returned active study summary".to_owned()
        } else {
            format!(
                "Returned active study summary ({} active structure validation warning(s))",
                effective_warnings.len()
            )
        };
        return Ok(ToolExecutionOutput {
            result: enriched,
            mutated_scene: None,
            summary,
        });
    }

    let mut live_study: Option<Value> = None;
    if let Some(bridge) = live_bridge {
        live_study = fetch_live_study(&bridge);
        if let Some(ref st) = live_study {
            ctx.live_warnings = parse_live_study_warnings(st);
        }
        if let Some(sc) = fetch_live_scene(&bridge) {
            ctx.live_atom_topology = Some(format_atom_topology_table(&sc));
            ctx.active_scene = Some(sc);
        }
        if let Some(sel) = fetch_live_selection(&bridge) {
            ctx.live_selection_ids = sel;
        }
    }

    if ctx.active_scene.is_none()
        && let Some(ref raw) = ctx.live_scene_json
        && let Ok(sc) = serde_json::from_str::<SceneGraph>(raw)
    {
        ctx.live_atom_topology = Some(format_atom_topology_table(&sc));
        ctx.active_scene = Some(sc);
    }

    let scene_summary = ctx.active_scene.as_ref().map(|s| {
        json!({
            "style_id": s.style_id,
            "atoms": s.atoms.len(),
            "bonds": s.bonds.len(),
            "arrows": s.arrows.len(),
            "text_boxes": s.text_boxes.len(),
            "shapes": s.shapes.len(),
            "stamps": s.stamps.len(),
        })
    });
    let nmr_summary = live_study
        .as_ref()
        .and_then(|v| v.get("nmr_experiment"))
        .filter(|v| !v.is_null())
        .cloned()
        .or_else(|| {
            ctx.live_nmr_snapshot.as_ref().map(|nmr| {
                json!({
                    "nucleus": nmr.nucleus,
                    "spectrometer_mhz": nmr.spectrometer_mhz,
                    "solvent": nmr.solvent,
                    "points": nmr.intensity.len(),
                    "ph0_deg": nmr.ph0_deg,
                    "ph1_deg": nmr.ph1_deg,
                    "manual_shift_delta_ppm": nmr.manual_shift_delta_ppm,
                    "baseline_applied": nmr.baseline_applied,
                    "experiment_title": nmr.experiment_title,
                })
            })
        });
    let warnings_summary = (!ctx.live_warnings.is_empty())
        .then(|| format_structure_warnings_summary(&ctx.live_warnings));
    let base_summary = if live_study.is_some() {
        "Inspected live BondSmith desktop study via bidirectional bridge"
    } else {
        "Inspected active session"
    };
    let summary = if ctx.live_warnings.is_empty() {
        base_summary.to_owned()
    } else {
        format!(
            "{base_summary} ({} active structure validation warning(s))",
            ctx.live_warnings.len()
        )
    };
    Ok(ToolExecutionOutput {
        result: json!({
            "source": if live_study.is_some() { "live_desktop_bridge" } else { "active_session" },
            "live_study": live_study,
            "active_scene": scene_summary,
            "selection_ids": ctx.live_selection_ids,
            "atom_topology": ctx.resolved_atom_topology(),
            "live_nmr": nmr_summary,
            "warnings": ctx.live_warnings,
            "warnings_summary": warnings_summary,
        }),
        mutated_scene: None,
        summary,
    })
}

/// Extracts any optional `"warnings"` array from a Live Bridge `GET /api/study` JSON payload,
/// gracefully defaulting to an empty `Vec` when absent or non-array.
#[must_use]
pub fn parse_live_study_warnings(study: &Value) -> Vec<StructureWarning> {
    let Some(arr) = study.get("warnings").and_then(Value::as_array) else {
        return Vec::new();
    };
    arr.iter()
        .filter_map(|item| serde_json::from_value::<StructureWarning>(item.clone()).ok())
        .collect()
}

/// Formats a concise plain-text summary of active [`StructureWarning`] diagnostics for AI
/// system prompts and `inspect_study` outputs.
#[must_use]
pub fn format_structure_warnings_summary(warnings: &[StructureWarning]) -> String {
    if warnings.is_empty() {
        return "No active structure validation warnings.".to_owned();
    }
    let mut errors = 0usize;
    let mut warns = 0usize;
    let mut infos = 0usize;
    for w in warnings {
        match w.severity {
            WarningSeverity::Error => errors += 1,
            WarningSeverity::Warning => warns += 1,
            WarningSeverity::Info => infos += 1,
        }
    }
    const MAX_SHOWN: usize = 20;
    let mut lines = Vec::with_capacity(warnings.len().min(MAX_SHOWN) + 2);
    lines.push(format!(
        "Active structure validation diagnostics ({errors} error(s), {warns} warning(s), {infos} info):"
    ));
    for w in warnings.iter().take(MAX_SHOWN) {
        let sev = match w.severity {
            WarningSeverity::Error => "ERROR",
            WarningSeverity::Warning => "WARNING",
            WarningSeverity::Info => "INFO",
        };
        let cat = match w.category {
            WarningCategory::Valence => "valence",
            WarningCategory::Stereochemistry => "stereochemistry",
            WarningCategory::Geometry => "geometry",
            WarningCategory::Sanitization => "sanitization",
            WarningCategory::Aromaticity => "aromaticity",
            WarningCategory::Charge => "charge",
        };
        let mut target_parts = Vec::new();
        if !w.atom_ids.is_empty() {
            target_parts.push(format!("atoms: {}", w.atom_ids.join(", ")));
        }
        if !w.bond_ids.is_empty() {
            target_parts.push(format!("bonds: {}", w.bond_ids.join(", ")));
        }
        let target_suffix = if target_parts.is_empty() {
            String::new()
        } else {
            format!(" [{}]", target_parts.join("; "))
        };
        let fix_suffix = w
            .fix_hint
            .as_deref()
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .map(|hint| format!(" (quick-fix: {hint})"))
            .unwrap_or_default();
        lines.push(format!(
            "- [{sev}] {cat}/{}: {} — {}{target_suffix}{fix_suffix}",
            w.code, w.title, w.message
        ));
    }
    if warnings.len() > MAX_SHOWN {
        lines.push(format!(
            "... (+{} additional diagnostic(s))",
            warnings.len() - MAX_SHOWN
        ));
    }
    lines.join("\n")
}

fn scene_centroid(scene: &SceneGraph) -> (f64, f64) {
    if scene.atoms.is_empty() {
        return (0.0, 0.0);
    }
    let mut sx = 0.0;
    let mut sy = 0.0;
    for a in &scene.atoms {
        sx += a.position.x;
        sy += a.position.y;
    }
    let n = scene.atoms.len() as f64;
    (sx / n, sy / n)
}

fn rdkit_sanitization_warning(err_msg: &str, x_pt: f64, y_pt: f64) -> StructureWarning {
    StructureWarning {
        id: "rdkit:sanitization".to_owned(),
        code: "RDKIT_SANITIZATION_ERROR".to_owned(),
        severity: WarningSeverity::Error,
        category: WarningCategory::Sanitization,
        title: "RDKit structure sanitization failed".to_owned(),
        message: err_msg.trim().to_owned(),
        atom_ids: Vec::new(),
        bond_ids: Vec::new(),
        x_pt,
        y_pt,
        can_auto_fix: false,
        fix_hint: None,
    }
}

fn flatten_collapsed_superatoms(g: &SceneGraph) -> SceneGraph {
    let collapsed: BTreeMap<AtomId, &SuperatomGroup> = g
        .superatoms
        .iter()
        .filter(|s| s.collapsed)
        .map(|s| (s.attachment_atom, s))
        .collect();
    if collapsed.is_empty() {
        return g.clone();
    }
    let mut out = SceneGraph::new(&g.style_id);
    let mut next = g.atoms.iter().map(|a| a.id.0).max().unwrap_or(0) + 1;
    let mut remap: BTreeMap<AtomId, AtomId> = BTreeMap::new();
    let mut internal_bonds: Vec<(AtomId, AtomId, BondOrder)> = Vec::new();

    for a in &g.atoms {
        if let Some(sup) = collapsed.get(&a.id) {
            let mut local: BTreeMap<AtomId, AtomId> = BTreeMap::new();
            for ia in &sup.internal_subgraph.atoms {
                let mut na = ia.clone();
                na.id = AtomId(next);
                next += 1;
                na.position.x += a.position.x;
                na.position.y += a.position.y;
                local.insert(ia.id, na.id);
                out.atoms.push(na);
            }
            for ib in &sup.internal_subgraph.bonds {
                if let (Some(&u), Some(&v)) = (local.get(&ib.begin), local.get(&ib.end)) {
                    internal_bonds.push((u, v, ib.order));
                }
            }
            if let Some(&att) = local.get(&sup.internal_subgraph.internal_attachment_atom) {
                remap.insert(a.id, att);
            }
        } else {
            out.atoms.push(a.clone());
        }
    }
    let mut bid = 1u64;
    for b in &g.bonds {
        let mut nb = b.clone();
        nb.id = BondId(bid);
        bid += 1;
        nb.begin = remap.get(&b.begin).copied().unwrap_or(b.begin);
        nb.end = remap.get(&b.end).copied().unwrap_or(b.end);
        out.bonds.push(nb);
    }
    for (u, v, o) in internal_bonds {
        out.bonds.push(SceneBond::new(BondId(bid), u, v, o));
        bid += 1;
    }
    out
}

fn scene_to_v3000_molblock(scene: &SceneGraph) -> String {
    use std::fmt::Write as _;
    let g = flatten_collapsed_superatoms(scene);
    let index: BTreeMap<AtomId, usize> = g
        .atoms
        .iter()
        .enumerate()
        .map(|(i, a)| (a.id, i + 1))
        .collect();
    let mut s = String::new();
    s.push_str("\n  BondSmith\n\n");
    s.push_str("  0  0  0     0  0            999 V3000\n");
    s.push_str("M  V30 BEGIN CTAB\n");
    let _ = writeln!(s, "M  V30 COUNTS {} {} 0 0 0", g.atoms.len(), g.bonds.len());
    s.push_str("M  V30 BEGIN ATOM\n");
    for (i, a) in g.atoms.iter().enumerate() {
        let (sym, iso) = match a.element.as_str() {
            "D" => ("H", Some(2u16)),
            "T" => ("H", Some(3u16)),
            other => (other, a.isotope),
        };
        let _ = write!(
            s,
            "M  V30 {} {} {:.4} {:.4} 0 0",
            i + 1,
            sym,
            a.position.x / 14.4,
            a.position.y / 14.4
        );
        if a.formal_charge != 0 {
            let _ = write!(s, " CHG={}", a.formal_charge);
        }
        if a.radical_electrons > 0 {
            let rad = if a.radical_electrons == 1 { 2 } else { 3 };
            let _ = write!(s, " RAD={rad}");
        }
        if let Some(m) = iso {
            let _ = write!(s, " MASS={m}");
        }
        s.push('\n');
    }
    s.push_str("M  V30 END ATOM\n");
    s.push_str("M  V30 BEGIN BOND\n");
    for (i, b) in g.bonds.iter().enumerate() {
        let ty = match b.order {
            BondOrder::Single | BondOrder::Quadruple => 1,
            BondOrder::Double => 2,
            BondOrder::Triple => 3,
            BondOrder::Aromatic => 4,
        };
        let (Some(u), Some(v)) = (index.get(&b.begin), index.get(&b.end)) else {
            continue;
        };
        let _ = write!(s, "M  V30 {} {ty} {u} {v}", i + 1);
        match b.stereo {
            BondStereo::SolidWedge if ty == 1 => s.push_str(" CFG=1"),
            BondStereo::HashedWedge if ty == 1 => s.push_str(" CFG=3"),
            BondStereo::Wavy if ty == 1 => s.push_str(" CFG=2"),
            _ => {}
        }
        s.push('\n');
    }
    s.push_str("M  V30 END BOND\n");
    s.push_str("M  V30 END CTAB\n");
    s.push_str("M  END\n");
    s
}

fn exec_validate_structure(
    args: Value,
    ctx: &mut ToolContext,
) -> Result<ToolExecutionOutput, AiError> {
    let smiles_opt = args
        .get("smiles")
        .and_then(Value::as_str)
        .map(str::trim)
        .filter(|s| !s.is_empty());

    let scene_json_opt: Option<SceneGraph> = match args.get("scene_json") {
        None | Some(Value::Null) => None,
        Some(Value::String(raw)) => {
            let trimmed = raw.trim();
            if trimmed.is_empty() {
                None
            } else {
                let parsed: SceneGraph = serde_json::from_str(trimmed).map_err(|e| {
                    AiError::InvalidArgs {
                        tool: "validate_structure".to_owned(),
                        message: format!("invalid `scene_json`: {e}"),
                    }
                })?;
                Some(parsed)
            }
        }
        Some(obj) if obj.is_object() => {
            let parsed: SceneGraph = serde_json::from_value(obj.clone()).map_err(|e| {
                AiError::InvalidArgs {
                    tool: "validate_structure".to_owned(),
                    message: format!("invalid `scene_json` object: {e}"),
                }
            })?;
            Some(parsed)
        }
        Some(_) => {
            return Err(AiError::InvalidArgs {
                tool: "validate_structure".to_owned(),
                message: "`scene_json` must be a serialized SceneGraph JSON string".to_owned(),
            });
        }
    };

    let (warnings, atom_count, bond_count) = if let Some(smiles) = smiles_opt {
        let rd = chem_rdkit_bridge::bridge().map_err(|e| AiError::Chemistry(e.to_string()))?;
        match rd.from_smiles(smiles) {
            Ok(mol) => {
                let style = ctx.resolve_style(None)?;
                let mut next_atom_id = 1u64;
                let mut next_bond_id = 1u64;
                let (atoms, bonds, _) =
                    molecule_to_fragment(&mol, &style, &mut next_atom_id, &mut next_bond_id, None);
                let mut scene = SceneGraph::new(&style.id);
                scene.atoms = atoms;
                scene.bonds = bonds;
                let lint = chem_model::lint::lint_scene(&scene);
                (lint.warnings, scene.atoms.len(), scene.bonds.len())
            }
            Err(err) => (
                vec![rdkit_sanitization_warning(&err.to_string(), 0.0, 0.0)],
                0,
                0,
            ),
        }
    } else if let Some(scene) = scene_json_opt {
        let mut warnings = chem_model::lint::lint_scene(&scene).warnings;
        if !scene.atoms.is_empty()
            && let Ok(rd) = chem_rdkit_bridge::bridge()
        {
            let molblock = scene_to_v3000_molblock(&scene);
            if let Err(err) = rd.properties_from_molblock(&molblock) {
                let (cx, cy) = scene_centroid(&scene);
                if !warnings
                    .iter()
                    .any(|w| w.id == "rdkit:sanitization" || w.code == "RDKIT_SANITIZATION_ERROR")
                {
                    warnings.push(rdkit_sanitization_warning(&err.to_string(), cx, cy));
                }
            }
        }
        (warnings, scene.atoms.len(), scene.bonds.len())
    } else {
        // Validate live open canvas: hydrate fresh scene + live desktop warnings when connected.
        let mut live_scene: Option<SceneGraph> = None;
        if let Some(bridge) = resolve_live_bridge_info(ctx) {
            if let Some(sc) = fetch_live_scene(&bridge) {
                ctx.live_atom_topology = Some(format_atom_topology_table(&sc));
                ctx.active_scene = Some(sc.clone());
                live_scene = Some(sc);
            }
            if let Some(st) = fetch_live_study(&bridge) {
                ctx.live_warnings = parse_live_study_warnings(&st);
            }
        }
        let scene = if let Some(sc) = live_scene {
            sc
        } else if let Some(ref active) = ctx.active_scene {
            active.clone()
        } else if let Some(ref raw) = ctx.live_scene_json
            && let Ok(parsed) = serde_json::from_str::<SceneGraph>(raw)
        {
            ctx.live_atom_topology = Some(format_atom_topology_table(&parsed));
            ctx.active_scene = Some(parsed.clone());
            parsed
        } else {
            return Err(AiError::InvalidArgs {
                tool: "validate_structure".to_owned(),
                message: "no active SceneGraph on canvas; supply `smiles`, `scene_json`, or connect to a live BondSmith canvas".to_owned(),
            });
        };

        let mut warnings = chem_model::lint::lint_scene(&scene).warnings;
        for lw in &ctx.live_warnings {
            if !warnings.iter().any(|w| w.id == lw.id) {
                warnings.push(lw.clone());
            }
        }
        let has_sanitization_warning = warnings
            .iter()
            .any(|w| w.category == WarningCategory::Sanitization || w.code == "RDKIT_SANITIZATION_ERROR");
        if !has_sanitization_warning
            && !scene.atoms.is_empty()
            && let Ok(rd) = chem_rdkit_bridge::bridge()
        {
            let molblock = scene_to_v3000_molblock(&scene);
            if let Err(err) = rd.properties_from_molblock(&molblock) {
                let (cx, cy) = scene_centroid(&scene);
                warnings.push(rdkit_sanitization_warning(&err.to_string(), cx, cy));
            }
        }
        (warnings, scene.atoms.len(), scene.bonds.len())
    };

    let report = LintReport::from_warnings(warnings);
    let valid = report.error_count == 0;
    let summary = if report.warnings.is_empty() {
        format!(
            "Structure valid ({atom_count} atom(s), {bond_count} bond(s)): 0 errors, 0 warnings, 0 info."
        )
    } else {
        let status = if valid {
            "Structure valid with advisories"
        } else {
            "Structure invalid"
        };
        let headline: Vec<&str> = report
            .warnings
            .iter()
            .take(3)
            .map(|w| w.title.as_str())
            .collect();
        format!(
            "{status} ({atom_count} atom(s), {bond_count} bond(s)): {} error(s), {} warning(s), {} info — {}",
            report.error_count,
            report.warning_count,
            report.info_count,
            headline.join("; ")
        )
    };

    let result = json!({
        "valid": valid,
        "error_count": report.error_count,
        "warning_count": report.warning_count,
        "info_count": report.info_count,
        "warnings": report.warnings,
        "atom_count": atom_count,
        "bond_count": bond_count,
        "summary": summary,
    });
    Ok(ToolExecutionOutput {
        result,
        mutated_scene: None,
        summary,
    })
}

fn load_study_path(path: &Path) -> Result<Study, AiError> {
    let is_zip = path
        .extension()
        .and_then(|e| e.to_str())
        .is_some_and(|e| e.eq_ignore_ascii_case("chemz"));
    if is_zip {
        load_chemz(path).map_err(|e| AiError::Scene(format!("load_chemz failed: {e}")))
    } else {
        load_chem_dir(path).map_err(|e| AiError::Scene(format!("load_chem_dir failed: {e}")))
    }
}

fn ensure_path_within_dir(target: &Path, allowed_dir: &Path) -> Result<(), AiError> {
    let canon_allowed = std::fs::canonicalize(allowed_dir).map_err(|e| AiError::InvalidArgs {
        tool: "export_publication_figure".to_owned(),
        message: format!(
            "allowed export directory `{}` is not accessible: {e}",
            allowed_dir.display()
        ),
    })?;

    // Resolve the deepest existing ancestor of `target` so symlinks and `..` cannot escape.
    let abs_target = if target.is_absolute() {
        target.to_path_buf()
    } else {
        std::env::current_dir()?.join(target)
    };

    // `symlink_metadata` (not `exists`) so a dangling symlink counts as existing: canonicalizing
    // it then fails (or resolves outside) instead of letting `overwrite: true` write through it.
    let mut existing = abs_target.as_path();
    let mut tail: Vec<std::ffi::OsString> = Vec::new();
    while existing.symlink_metadata().is_err() {
        let Some(name) = existing.file_name() else {
            break;
        };
        tail.push(name.to_os_string());
        let Some(parent) = existing.parent() else {
            break;
        };
        existing = parent;
    }

    let mut resolved = std::fs::canonicalize(existing).map_err(|e| AiError::InvalidArgs {
        tool: "export_publication_figure".to_owned(),
        message: format!("cannot resolve export path `{}`: {e}", target.display()),
    })?;
    for part in tail.into_iter().rev() {
        let p = Path::new(&part);
        if p.components().any(|c| matches!(c, Component::ParentDir)) {
            return Err(AiError::InvalidArgs {
                tool: "export_publication_figure".to_owned(),
                message: format!(
                    "export path `{}` escapes allowed directory `{}`",
                    target.display(),
                    allowed_dir.display()
                ),
            });
        }
        resolved.push(part);
    }

    if !resolved.starts_with(&canon_allowed) {
        return Err(AiError::InvalidArgs {
            tool: "export_publication_figure".to_owned(),
            message: format!(
                "export path `{}` is outside allowed directory `{}`",
                target.display(),
                allowed_dir.display()
            ),
        });
    }
    Ok(())
}

/// Returns `true` only for root-owned OS-level directory symlinks (such as macOS `/tmp -> private/tmp`
/// and `/var -> private/var`) so temp-directory exports work cleanly while user-owned parent symlinks
/// are always rejected.
fn is_allowed_system_parent_symlink(path: &Path, meta: &std::fs::Metadata) -> bool {
    #[cfg(unix)]
    {
        use std::os::unix::fs::MetadataExt as _;
        let is_known_system_link = matches!(
            path.to_str(),
            Some("/tmp" | "/var" | "/etc" | "/var/run" | "/var/tmp")
        );
        is_known_system_link && meta.uid() == 0
    }
    #[cfg(not(unix))]
    {
        let _ = (path, meta);
        false
    }
}

/// Rejects any leaf symlink (live or dangling) and any non-system parent directory symlink
/// along `target`, even when `allowed_export_dir` is `None`.
fn validate_export_path_no_symlinks(target: &Path, display_out: &str) -> Result<(), AiError> {
    if let Ok(meta) = std::fs::symlink_metadata(target)
        && meta.file_type().is_symlink()
    {
        return Err(AiError::InvalidArgs {
            tool: "export_publication_figure".to_owned(),
            message: format!("refusing to export through symlink `{display_out}`"),
        });
    }

    let abs_target = if target.is_absolute() {
        target.to_path_buf()
    } else {
        std::env::current_dir()?.join(target)
    };

    if let Some(parent) = abs_target.parent() {
        let mut acc = PathBuf::new();
        for comp in parent.components() {
            acc.push(comp.as_os_str());
            if matches!(
                comp,
                Component::RootDir | Component::Prefix(_) | Component::CurDir
            ) {
                continue;
            }
            if let Ok(meta) = std::fs::symlink_metadata(&acc)
                && meta.file_type().is_symlink()
                && !is_allowed_system_parent_symlink(&acc, &meta)
            {
                return Err(AiError::InvalidArgs {
                    tool: "export_publication_figure".to_owned(),
                    message: format!(
                        "refusing to export through symlinked parent directory `{}` for `{display_out}`",
                        acc.display()
                    ),
                });
            }
        }
    }

    Ok(())
}

/// Writes `bytes` to `target` using a symlink-safe sibling temp file (`create_new(true)` +
/// `sync_all()` + leaf symlink re-verification + atomic `fs::rename`) when `overwrite` is true,
/// or atomic exclusive creation (`create_new(true)` + `sync_all()`) when `overwrite` is false.
fn write_export_file_safely(
    target: &Path,
    display_out: &str,
    bytes: &[u8],
    overwrite: bool,
) -> Result<(), AiError> {
    static TMP_SEQ: AtomicU64 = AtomicU64::new(0);

    let file_name = target.file_name().ok_or_else(|| AiError::InvalidArgs {
        tool: "export_publication_figure".to_owned(),
        message: format!("output_path `{display_out}` must include a file name"),
    })?;

    let parent_dir = match target.parent() {
        Some(parent) if !parent.as_os_str().is_empty() => {
            std::fs::create_dir_all(parent)?;
            parent.to_path_buf()
        }
        _ => PathBuf::from("."),
    };

    // Re-verify after `create_dir_all` and operate inside the canonical parent directory so
    // parent-directory symlink swaps cannot redirect temp-file creation or atomic rename.
    validate_export_path_no_symlinks(target, display_out)?;
    let canon_parent = std::fs::canonicalize(&parent_dir)?;
    let canon_target = canon_parent.join(file_name);

    if let Ok(meta) = std::fs::symlink_metadata(&canon_target)
        && meta.file_type().is_symlink()
    {
        return Err(AiError::InvalidArgs {
            tool: "export_publication_figure".to_owned(),
            message: format!("refusing to export through symlink `{display_out}`"),
        });
    }

    if !overwrite {
        match OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(&canon_target)
        {
            Ok(mut f) => {
                if let Err(e) = f.write_all(bytes).and_then(|()| f.sync_all()) {
                    drop(f);
                    let _ = std::fs::remove_file(&canon_target);
                    return Err(AiError::Io(e));
                }
                return Ok(());
            }
            Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => {
                return Err(AiError::InvalidArgs {
                    tool: "export_publication_figure".to_owned(),
                    message: format!(
                        "refusing to overwrite existing file `{display_out}` without explicit `overwrite: true`"
                    ),
                });
            }
            Err(e) => return Err(AiError::Io(e)),
        }
    }

    // Overwrite path: write to a fresh sibling temp file with `create_new(true)`, flush to disk,
    // re-verify the leaf target is not a symlink, and rename atomically into place.
    let pid = std::process::id();
    let nanos = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .unwrap_or_default()
        .as_nanos();
    let leaf_label = file_name.to_string_lossy();
    let mut created_tmp: Option<(PathBuf, std::fs::File)> = None;
    for _ in 0..32 {
        let seq = TMP_SEQ.fetch_add(1, Ordering::Relaxed);
        let candidate = canon_parent.join(format!(".{leaf_label}.bondsmith-tmp-{pid}-{nanos}-{seq}"));
        match OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(&candidate)
        {
            Ok(f) => {
                created_tmp = Some((candidate, f));
                break;
            }
            Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => continue,
            Err(e) => return Err(AiError::Io(e)),
        }
    }
    let (tmp_path, mut tmp_file) = created_tmp.ok_or_else(|| {
        AiError::Io(std::io::Error::new(
            std::io::ErrorKind::AlreadyExists,
            "failed to allocate unique sibling temp file for atomic export",
        ))
    })?;

    if let Err(e) = tmp_file.write_all(bytes).and_then(|()| tmp_file.sync_all()) {
        drop(tmp_file);
        let _ = std::fs::remove_file(&tmp_path);
        return Err(AiError::Io(e));
    }
    drop(tmp_file);

    if let Ok(meta) = std::fs::symlink_metadata(&canon_target)
        && meta.file_type().is_symlink()
    {
        let _ = std::fs::remove_file(&tmp_path);
        return Err(AiError::InvalidArgs {
            tool: "export_publication_figure".to_owned(),
            message: format!("refusing to export through symlink `{display_out}`"),
        });
    }
    if let Err(e) = validate_export_path_no_symlinks(target, display_out) {
        let _ = std::fs::remove_file(&tmp_path);
        return Err(e);
    }

    if let Err(e) = std::fs::rename(&tmp_path, &canon_target) {
        let _ = std::fs::remove_file(&tmp_path);
        return Err(AiError::Io(e));
    }
    Ok(())
}

const MAX_FLEXIBLE_PEAKS: usize = 2_048;

fn parse_flexible_peaks(val: Option<&Value>) -> Result<Vec<NmrPeak>, AiError> {
    let items = match val {
        None | Some(Value::Null) => return Ok(Vec::new()),
        Some(Value::Array(arr)) => arr,
        Some(other) => {
            return Err(AiError::InvalidArgs {
                tool: "nmr_peaks".to_owned(),
                message: format!("`peaks` must be an array, got {other}"),
            });
        }
    };
    if items.len() > MAX_FLEXIBLE_PEAKS {
        return Err(AiError::InvalidArgs {
            tool: "nmr_peaks".to_owned(),
            message: format!(
                "`peaks` count {} exceeds maximum allowed ({MAX_FLEXIBLE_PEAKS})",
                items.len()
            ),
        });
    }
    let mut out = Vec::with_capacity(items.len());
    for item in items {
        if let Some(ppm) = item.as_f64().filter(|v| v.is_finite()) {
            out.push(NmrPeak {
                ppm,
                rel_intensity: 1.0,
                polarity: "positive".to_owned(),
                multiplicity: None,
                integral: None,
                j_hz: None,
                ppm_range: None,
            });
        } else if item.is_object() {
            let ppm = item
                .get("ppm")
                .and_then(Value::as_f64)
                .filter(|v| v.is_finite())
                .ok_or_else(|| AiError::InvalidArgs {
                    tool: "nmr_peaks".to_owned(),
                    message: "peak object missing finite numeric `ppm`".to_owned(),
                })?;
            let rel_intensity = item
                .get("rel_intensity")
                .and_then(Value::as_f64)
                .filter(|v| v.is_finite())
                .unwrap_or(1.0);
            let polarity = item
                .get("polarity")
                .and_then(Value::as_str)
                .unwrap_or("positive")
                .to_owned();
            let multiplicity = item
                .get("multiplicity")
                .and_then(Value::as_str)
                .map(ToOwned::to_owned);
            let integral = item
                .get("integral")
                .and_then(Value::as_f64)
                .filter(|v| v.is_finite());
            let j_hz = item.get("j_hz").and_then(Value::as_array).map(|arr| {
                arr.iter()
                    .filter_map(Value::as_f64)
                    .filter(|v| v.is_finite())
                    .collect::<Vec<f64>>()
            });
            let ppm_range = item
                .get("ppm_range")
                .and_then(Value::as_array)
                .and_then(|arr| {
                    if arr.len() == 2 {
                        let a = arr[0].as_f64().filter(|v| v.is_finite())?;
                        let b = arr[1].as_f64().filter(|v| v.is_finite())?;
                        Some([a, b])
                    } else {
                        None
                    }
                });
            out.push(NmrPeak {
                ppm,
                rel_intensity,
                polarity,
                multiplicity,
                integral,
                j_hz,
                ppm_range,
            });
        } else {
            return Err(AiError::InvalidArgs {
                tool: "nmr_peaks".to_owned(),
                message: format!(
                    "invalid peak entry {item}: expected finite number (ppm) or peak object"
                ),
            });
        }
    }
    Ok(out)
}

fn refresh_context_after_scene_mutation(ctx: &mut ToolContext, scene: &SceneGraph) {
    ctx.active_scene = Some(scene.clone());
    if ctx.live_scene_json.is_some()
        && let Ok(serialized) = serde_json::to_string(scene)
    {
        ctx.live_scene_json = Some(serialized);
    }
    ctx.live_atom_topology = Some(format_atom_topology_table(scene));
    // Recompute deterministic warnings immediately and clear any stale pre-repair RDKit errors
    // so a follow-up `validate_structure` call in the same turn reflects the repaired structure.
    ctx.live_warnings = chem_model::lint::lint_scene(scene).warnings;
}

fn round3(v: f64) -> f64 {
    (v * 1_000.0).round() / 1_000.0
}

fn round4(v: f64) -> f64 {
    (v * 10_000.0).round() / 10_000.0
}

// ============================================================================
// v0.4.0 Deterministic Offline Chemistry & NMR Engines (Tools 12–16)
// ============================================================================

fn scene_graph_schema(description: &str) -> Value {
    json!({
        "type": "object",
        "description": description,
        "properties": {
            "style_id": { "type": "string" },
            "atoms": {
                "type": "array",
                "items": {
                    "type": "object",
                    "properties": {
                        "id": { "type": "string" },
                        "element": { "type": "string" }
                    }
                }
            },
            "bonds": {
                "type": "array",
                "items": {
                    "type": "object",
                    "properties": {
                        "id": { "type": "string" },
                        "order": { "type": "string" }
                    }
                }
            },
            "arrows": {
                "type": "array",
                "items": {
                    "type": "object",
                    "properties": {
                        "id": { "type": "string" },
                        "kind": { "type": "string" }
                    }
                }
            }
        }
    })
}

fn parse_scene_value(val: &Value, tool: &str, field: &str) -> Result<SceneGraph, AiError> {
    let scene = match val {
        Value::String(raw) => {
            let trimmed = raw.trim();
            if trimmed.is_empty() {
                return Err(AiError::InvalidArgs {
                    tool: tool.to_owned(),
                    message: format!("`{field}` string must not be empty"),
                });
            }
            serde_json::from_str::<SceneGraph>(trimmed).map_err(|e| AiError::InvalidArgs {
                tool: tool.to_owned(),
                message: format!("invalid `{field}` JSON string: {e}"),
            })?
        }
        obj if obj.is_object() => {
            if let Some(n_atoms) = obj.get("atoms").and_then(Value::as_array).map(Vec::len)
                && n_atoms > MAX_IMPORT_ATOMS
            {
                return Err(AiError::InvalidArgs {
                    tool: tool.to_owned(),
                    message: format!(
                        "`{field}` atom count {n_atoms} exceeds maximum allowed ({MAX_IMPORT_ATOMS})"
                    ),
                });
            }
            if let Some(n_bonds) = obj.get("bonds").and_then(Value::as_array).map(Vec::len)
                && n_bonds > MAX_IMPORT_BONDS
            {
                return Err(AiError::InvalidArgs {
                    tool: tool.to_owned(),
                    message: format!(
                        "`{field}` bond count {n_bonds} exceeds maximum allowed ({MAX_IMPORT_BONDS})"
                    ),
                });
            }
            serde_json::from_value::<SceneGraph>(obj.clone()).map_err(|e| AiError::InvalidArgs {
                tool: tool.to_owned(),
                message: format!("invalid `{field}` object: {e}"),
            })?
        }
        _ => {
            return Err(AiError::InvalidArgs {
                tool: tool.to_owned(),
                message: format!(
                    "`{field}` must be a SceneGraph JSON object or serialized JSON string"
                ),
            });
        }
    };
    if scene.atoms.len() > MAX_IMPORT_ATOMS || scene.bonds.len() > MAX_IMPORT_BONDS {
        return Err(AiError::InvalidArgs {
            tool: tool.to_owned(),
            message: format!(
                "`{field}` exceeds scene size limits (atoms: {}/{MAX_IMPORT_ATOMS}, bonds: {}/{MAX_IMPORT_BONDS})",
                scene.atoms.len(),
                scene.bonds.len()
            ),
        });
    }
    Ok(scene)
}

fn parse_optional_scene_arg(args: &Value, tool: &str) -> Result<Option<SceneGraph>, AiError> {
    match args.get("scene_json") {
        None | Some(Value::Null) => Ok(None),
        Some(Value::String(s)) if s.trim().is_empty() => Ok(None),
        Some(v) => Ok(Some(parse_scene_value(v, tool, "scene_json")?)),
    }
}

fn resolve_active_or_live_scene(ctx: &mut ToolContext) -> Option<SceneGraph> {
    if let Some(bridge) = resolve_live_bridge_info(ctx)
        && let Some(live_scene) = fetch_live_scene(&bridge)
    {
        ctx.live_atom_topology = Some(format_atom_topology_table(&live_scene));
        ctx.active_scene = Some(live_scene.clone());
        return Some(live_scene);
    }
    if let Some(ref active) = ctx.active_scene {
        return Some(active.clone());
    }
    if let Some(ref raw) = ctx.live_scene_json
        && let Ok(parsed) = serde_json::from_str::<SceneGraph>(raw)
    {
        ctx.live_atom_topology = Some(format_atom_topology_table(&parsed));
        ctx.active_scene = Some(parsed.clone());
        return Some(parsed);
    }
    None
}

fn element_symbol_to_atomic_num(raw: &str) -> (u8, u16) {
    const SYMBOLS: [&str; 118] = [
        "H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne", "Na", "Mg", "Al", "Si", "P", "S",
        "Cl", "Ar", "K", "Ca", "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn", "Ga",
        "Ge", "As", "Se", "Br", "Kr", "Rb", "Sr", "Y", "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd",
        "Ag", "Cd", "In", "Sn", "Sb", "Te", "I", "Xe", "Cs", "Ba", "La", "Ce", "Pr", "Nd", "Pm",
        "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm", "Yb", "Lu", "Hf", "Ta", "W", "Re", "Os",
        "Ir", "Pt", "Au", "Hg", "Tl", "Pb", "Bi", "Po", "At", "Rn", "Fr", "Ra", "Ac", "Th", "Pa",
        "U", "Np", "Pu", "Am", "Cm", "Bk", "Cf", "Es", "Fm", "Md", "No", "Lr", "Rf", "Db", "Sg",
        "Bh", "Hs", "Mt", "Ds", "Rg", "Cn", "Nh", "Fl", "Mc", "Lv", "Ts", "Og",
    ];
    let trimmed = raw.trim();
    if trimmed == "D" {
        return (1, 2);
    }
    if trimmed == "T" {
        return (1, 3);
    }
    if let Some(pos) = SYMBOLS.iter().position(|&s| s.eq_ignore_ascii_case(trimmed)) {
        ((pos + 1) as u8, 0)
    } else {
        (0, 0)
    }
}

fn molecule2d_to_predict_molecule(mol: &Molecule2D) -> PredictMolecule {
    let atoms = mol
        .atoms
        .iter()
        .map(|a| PredictAtom {
            id: u64::from(a.idx) + 1,
            element: a.symbol.clone(),
            formal_charge: a.formal_charge.clamp(i8::MIN as i32, i8::MAX as i32) as i8,
            implicit_h: a.num_hs.min(u8::MAX as u32) as u8,
            explicit_h_count: 0,
            is_aromatic: a.aromatic,
        })
        .collect();
    let bonds = mol
        .bonds
        .iter()
        .filter_map(|b| {
            if b.begin == b.end {
                return None;
            }
            let order = if b.aromatic || b.kind == BondKind::Aromatic {
                PredictBondOrder::Aromatic
            } else {
                match b.kind {
                    BondKind::Double => PredictBondOrder::Double,
                    BondKind::Triple | BondKind::Quadruple => PredictBondOrder::Triple,
                    _ => PredictBondOrder::Single,
                }
            };
            Some(PredictBond {
                begin: u64::from(b.begin) + 1,
                end: u64::from(b.end) + 1,
                order,
            })
        })
        .collect();
    PredictMolecule { atoms, bonds }
}

fn scene_to_predict_molecule(scene: &SceneGraph) -> PredictMolecule {
    let g = flatten_collapsed_superatoms(scene);
    let mut arom_atoms = std::collections::BTreeSet::new();
    for b in &g.bonds {
        if b.order == BondOrder::Aromatic {
            arom_atoms.insert(b.begin);
            arom_atoms.insert(b.end);
        }
    }
    let atoms = g
        .atoms
        .iter()
        .map(|a| PredictAtom {
            id: a.id.0,
            element: a.element.clone(),
            formal_charge: a.formal_charge,
            implicit_h: a.implicit_h,
            explicit_h_count: a.explicit_h,
            is_aromatic: arom_atoms.contains(&a.id),
        })
        .collect();
    let bonds = g
        .bonds
        .iter()
        .filter_map(|b| {
            if b.begin == b.end {
                return None;
            }
            let order = match b.order {
                BondOrder::Single => PredictBondOrder::Single,
                BondOrder::Double => PredictBondOrder::Double,
                BondOrder::Triple | BondOrder::Quadruple => PredictBondOrder::Triple,
                BondOrder::Aromatic => PredictBondOrder::Aromatic,
            };
            Some(PredictBond {
                begin: b.begin.0,
                end: b.end.0,
                order,
            })
        })
        .collect();
    PredictMolecule { atoms, bonds }
}

fn scene_to_descriptor_graph(scene: &SceneGraph) -> DescriptorGraph {
    let g = flatten_collapsed_superatoms(scene);
    let pred = scene_to_predict_molecule(&g);
    let has_any_h_spec = g
        .atoms
        .iter()
        .any(|a| a.implicit_h > 0 || a.explicit_h > 0 || a.element.trim().eq_ignore_ascii_case("H"));

    let mut id_to_idx: BTreeMap<AtomId, usize> = BTreeMap::new();
    let mut arom_atoms = std::collections::BTreeSet::new();
    for b in &g.bonds {
        if b.order == BondOrder::Aromatic {
            arom_atoms.insert(b.begin);
            arom_atoms.insert(b.end);
        }
    }

    let mut graph = DescriptorGraph::new();
    for a in &g.atoms {
        let (z, default_iso) = element_symbol_to_atomic_num(&a.element);
        let iso = a.isotope.unwrap_or(default_iso);
        let num_hs = if has_any_h_spec {
            u32::from(a.implicit_h) + u32::from(a.explicit_h)
        } else {
            u32::from(infer_implicit_h(&pred, a.id.0))
        };
        let idx = graph.add_atom(DescriptorAtom {
            atomic_num: z,
            isotope: iso,
            formal_charge: i32::from(a.formal_charge),
            num_hs,
            aromatic: arom_atoms.contains(&a.id),
        });
        id_to_idx.insert(a.id, idx);
    }

    for b in &g.bonds {
        if b.begin == b.end {
            continue;
        }
        let (Some(&u), Some(&v)) = (id_to_idx.get(&b.begin), id_to_idx.get(&b.end)) else {
            continue;
        };
        let (kind, aromatic) = match b.order {
            BondOrder::Single => (BondKind::Single, false),
            BondOrder::Double => (BondKind::Double, false),
            BondOrder::Triple => (BondKind::Triple, false),
            BondOrder::Quadruple => (BondKind::Quadruple, false),
            BondOrder::Aromatic => (BondKind::Aromatic, true),
        };
        graph.bonds.push(DescriptorBond {
            begin: u,
            end: v,
            kind,
            aromatic,
        });
    }

    // Mark alternating Kekulé 6-membered rings as aromatic so pure-Rust descriptor
    // calculations match RDKit aromaticity even when RDKit is unavailable.
    // Guard against combinatorial DFS blowup on huge or dense synthetic graphs.
    const MAX_AROMATIC_PERCEPTION_ATOMS: usize = 2_000;
    const MAX_DFS_STEPS: usize = 50_000;
    let n = graph.atoms.len();
    if scene.atoms.len() <= MAX_AROMATIC_PERCEPTION_ATOMS && n <= MAX_AROMATIC_PERCEPTION_ATOMS {
        let mut adj: Vec<Vec<(usize, usize)>> = vec![Vec::new(); n];
        for (bi, b) in graph.bonds.iter().enumerate() {
            adj[b.begin].push((b.end, bi));
            adj[b.end].push((b.begin, bi));
        }
        let mut kekule_arom_atoms = vec![false; n];
        let mut kekule_arom_bonds = vec![false; graph.bonds.len()];
        let mut dfs_steps = 0usize;
        'outer: for start in 0..n {
            if !matches!(graph.atoms[start].atomic_num, 6 | 7) {
                continue;
            }
            let mut stack: Vec<(usize, Vec<usize>, Vec<usize>)> =
                vec![(start, vec![start], Vec::new())];
            while let Some((curr, path, bpath)) = stack.pop() {
                dfs_steps += 1;
                if dfs_steps > MAX_DFS_STEPS {
                    break 'outer;
                }
                if path.len() == 6 {
                    if let Some(&(_, close_bi)) = adj[curr].iter().find(|&&(nb, _)| nb == start) {
                        let mut all_bonds = bpath.clone();
                        all_bonds.push(close_bi);
                        let dbl = all_bonds
                            .iter()
                            .filter(|&&bi| graph.bonds[bi].kind == BondKind::Double)
                            .count();
                        let all_cn = path
                            .iter()
                            .all(|&u| matches!(graph.atoms[u].atomic_num, 6 | 7));
                        let all_have_dbl = path.iter().all(|&u| {
                            adj[u]
                                .iter()
                                .any(|&(_, bi)| graph.bonds[bi].kind == BondKind::Double)
                        });
                        if all_cn && dbl == 3 && all_have_dbl {
                            for &u in &path {
                                kekule_arom_atoms[u] = true;
                            }
                            for &bi in &all_bonds {
                                kekule_arom_bonds[bi] = true;
                            }
                        }
                    }
                    continue;
                }
                for &(nxt, bi) in &adj[curr] {
                    if nxt <= start || path.contains(&nxt) {
                        continue;
                    }
                    if !matches!(graph.atoms[nxt].atomic_num, 6 | 7) {
                        continue;
                    }
                    dfs_steps += 1;
                    if dfs_steps > MAX_DFS_STEPS {
                        break 'outer;
                    }
                    let mut np = path.clone();
                    np.push(nxt);
                    let mut nb = bpath.clone();
                    nb.push(bi);
                    stack.push((nxt, np, nb));
                }
            }
        }
        for (i, &flag) in kekule_arom_atoms.iter().enumerate() {
            if flag {
                graph.atoms[i].aromatic = true;
            }
        }
        for (bi, &flag) in kekule_arom_bonds.iter().enumerate() {
            if flag {
                graph.bonds[bi].aromatic = true;
            }
        }
    }

    graph
}

fn resolve_predict_molecule(
    args: &Value,
    ctx: &mut ToolContext,
    tool: &str,
) -> Result<(PredictMolecule, &'static str, Option<String>), AiError> {
    if let Some(scene) = parse_optional_scene_arg(args, tool)? {
        if scene.atoms.is_empty() {
            return Err(AiError::InvalidArgs {
                tool: tool.to_owned(),
                message: "`scene_json` contains no atoms".to_owned(),
            });
        }
        return Ok((scene_to_predict_molecule(&scene), "scene_json", None));
    }

    if let Some(smiles) = args
        .get("smiles")
        .and_then(Value::as_str)
        .map(str::trim)
        .filter(|s| !s.is_empty())
    {
        let rd = chem_rdkit_bridge::bridge().map_err(|e| AiError::Chemistry(e.to_string()))?;
        let mol = rd
            .from_smiles(smiles)
            .map_err(|e| AiError::Chemistry(format!("RDKit SMILES parse failed: {e}")))?;
        let canonical = mol.canonical_smiles.clone();
        return Ok((
            molecule2d_to_predict_molecule(&mol),
            "smiles",
            Some(canonical),
        ));
    }

    if let Some(scene) = resolve_active_or_live_scene(ctx) {
        if scene.atoms.is_empty() {
            return Err(AiError::InvalidArgs {
                tool: tool.to_owned(),
                message: "active canvas SceneGraph contains no atoms".to_owned(),
            });
        }
        return Ok((scene_to_predict_molecule(&scene), "active_scene", None));
    }

    Err(AiError::InvalidArgs {
        tool: tool.to_owned(),
        message: "supply `smiles`, `scene_json`, or open a structure on the active canvas"
            .to_owned(),
    })
}

fn exec_resolve_name_or_cas(
    args: Value,
    ctx: &mut ToolContext,
) -> Result<ToolExecutionOutput, AiError> {
    let limit = args
        .get("limit")
        .and_then(Value::as_u64)
        .unwrap_or(8)
        .clamp(1, 25) as usize;

    let query_opt = args
        .get("query")
        .and_then(Value::as_str)
        .map(str::trim)
        .filter(|s| !s.is_empty());
    let smiles_opt = args
        .get("smiles")
        .and_then(Value::as_str)
        .map(str::trim)
        .filter(|s| !s.is_empty());
    let scene_opt = parse_optional_scene_arg(&args, "resolve_name_or_cas")?;

    if let Some(query) = query_opt {
        let resolved = naming_resolve_name_or_cas(query).or_else(|| {
            parse_iupac_to_smiles(query).map(|smiles| chem_model::naming::NameResolution {
                canonical_name: query.split_whitespace().collect::<Vec<_>>().join(" "),
                cas: None,
                smiles,
                source: "systematic_iupac".to_owned(),
                category: None,
            })
        });
        let alternatives = search_chemicals(query, limit);
        let found = resolved.is_some();

        let (canonical_name, cas, smiles, source, category) = match resolved {
            Some(r) => (
                Some(r.canonical_name),
                r.cas,
                Some(r.smiles),
                r.source,
                r.category,
            ),
            None => (None, None, None, "not_found".to_owned(), None),
        };

        let summary = if let Some(ref cname) = canonical_name {
            let cas_part = cas
                .as_deref()
                .map(|c| format!(", CAS {c}"))
                .unwrap_or_default();
            format!(
                "Resolved `{query}` -> {cname}{cas_part} (SMILES: {}, source: {source})",
                smiles.as_deref().unwrap_or("N/A")
            )
        } else {
            format!(
                "Could not directly resolve `{query}` ({} ranked curated alternative(s) found)",
                alternatives.len()
            )
        };

        return Ok(ToolExecutionOutput {
            result: json!({
                "mode": "name_to_structure",
                "query": query,
                "found": found,
                "canonical_name": canonical_name,
                "cas": cas,
                "smiles": smiles,
                "source": source,
                "category": category,
                "alternatives": alternatives,
            }),
            mutated_scene: None,
            summary,
        });
    }

    // Structure-to-name path: explicit `scene_json`, explicit `smiles`, or active scene fallback.
    let (scene, input_smiles, mode_source) = if let Some(sc) = scene_opt {
        (sc, smiles_opt.map(ToOwned::to_owned), "scene_json")
    } else if let Some(smi) = smiles_opt {
        (SceneGraph::default(), Some(smi.to_owned()), "smiles")
    } else if let Some(sc) = resolve_active_or_live_scene(ctx) {
        (sc, None, "active_scene")
    } else {
        return Err(AiError::InvalidArgs {
            tool: "resolve_name_or_cas".to_owned(),
            message: "supply `query`, `smiles`, `scene_json`, or open a structure on the active canvas".to_owned(),
        });
    };

    if scene.atoms.is_empty() && input_smiles.is_none() {
        return Err(AiError::InvalidArgs {
            tool: "resolve_name_or_cas".to_owned(),
            message: "supplied SceneGraph contains no atoms".to_owned(),
        });
    }

    // Optionally enrich canonical SMILES and InChIKey via RDKit if loaded (pure-Rust fallback works without it).
    let (canonical_smiles_hint, inchikey_hint) = if let Some(ref smi) = input_smiles {
        if let Ok(rd) = chem_rdkit_bridge::bridge()
            && let Ok(mol) = rd.from_smiles(smi)
        {
            (Some(mol.canonical_smiles), mol.inchikey)
        } else {
            (Some(smi.clone()), None)
        }
    } else if !scene.atoms.is_empty()
        && let Ok(rd) = chem_rdkit_bridge::bridge()
        && let Ok(mol) = rd.properties_from_molblock(&scene_to_v3000_molblock(&scene))
    {
        (Some(mol.canonical_smiles), mol.inchikey)
    } else {
        (None, None)
    };

    let named = structure_to_name(
        &scene,
        canonical_smiles_hint.as_deref(),
        inchikey_hint.as_deref(),
    );

    if let Some(name) = named {
        let lookup = naming_resolve_name_or_cas(&name);
        let alternatives = search_chemicals(&name, limit);
        let cas = lookup.as_ref().and_then(|r| r.cas.clone());
        let resolved_smiles = lookup
            .as_ref()
            .map(|r| r.smiles.clone())
            .or(canonical_smiles_hint)
            .or(input_smiles);
        let source = lookup
            .as_ref()
            .map(|r| r.source.clone())
            .unwrap_or_else(|| "structure_to_name".to_owned());
        let category = lookup.and_then(|r| r.category);

        let cas_part = cas
            .as_deref()
            .map(|c| format!(", CAS {c}"))
            .unwrap_or_default();
        let summary = format!("Named structure ({mode_source}) -> {name}{cas_part} ({source})");
        Ok(ToolExecutionOutput {
            result: json!({
                "mode": "structure_to_name",
                "input_source": mode_source,
                "found": true,
                "canonical_name": name,
                "cas": cas,
                "smiles": resolved_smiles,
                "source": source,
                "category": category,
                "alternatives": alternatives,
            }),
            mutated_scene: None,
            summary,
        })
    } else {
        Ok(ToolExecutionOutput {
            result: json!({
                "mode": "structure_to_name",
                "input_source": mode_source,
                "found": false,
                "canonical_name": Value::Null,
                "cas": Value::Null,
                "smiles": canonical_smiles_hint.or(input_smiles),
                "source": "not_found",
                "category": Value::Null,
                "alternatives": [],
            }),
            mutated_scene: None,
            summary: format!("Structure ({mode_source}) is outside offline naming coverage"),
        })
    }
}

fn shift_confidence(uncertainty_ppm: f64, is_c13: bool) -> f64 {
    let scale = if is_c13 { 15.0 } else { 1.5 };
    round3((1.0 - (uncertainty_ppm.max(0.0) / scale)).clamp(0.35, 0.98))
}

fn exec_predict_nmr_shifts(
    args: Value,
    ctx: &mut ToolContext,
) -> Result<ToolExecutionOutput, AiError> {
    let nucleus_raw = args
        .get("nucleus")
        .and_then(Value::as_str)
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .unwrap_or("both");
    let nucleus = match nucleus_raw.to_ascii_lowercase().as_str() {
        "1h" | "h" | "h1" => "1H",
        "13c" | "c" | "c13" => "13C",
        "both" | "all" => "both",
        other => {
            return Err(AiError::InvalidArgs {
                tool: "predict_nmr_shifts".to_owned(),
                message: format!("unsupported `nucleus` `{other}` (expected \"1H\", \"13C\", or \"both\")"),
            });
        }
    };

    let (pred_mol, input_source, canonical_smiles) =
        resolve_predict_molecule(&args, ctx, "predict_nmr_shifts")?;
    let report = predict_nmr_1d(&pred_mol);

    let include_1h = nucleus == "1H" || nucleus == "both";
    let include_13c = nucleus == "13C" || nucleus == "both";

    let proton_shifts: Vec<Value> = if include_1h {
        report
            .proton_shifts
            .iter()
            .map(|s| {
                json!({
                    "atom_id": s.atom_id,
                    "nucleus": s.nucleus,
                    "shift_ppm": s.shift_ppm,
                    "uncertainty_ppm": s.uncertainty_ppm,
                    "confidence": shift_confidence(s.uncertainty_ppm, false),
                    "h_count": s.h_count,
                    "multiplicity_hint": s.multiplicity_hint,
                    "environment": s.environment,
                    "equivalent_group": s.equivalent_group,
                })
            })
            .collect()
    } else {
        Vec::new()
    };

    let grouped_proton_signals: Vec<Value> = if include_1h {
        report
            .grouped_proton_signals
            .iter()
            .map(|g| {
                json!({
                    "equivalent_group": g.equivalent_group,
                    "atom_ids": g.atom_ids,
                    "total_h": g.total_h,
                    "shift_ppm": g.shift_ppm,
                    "uncertainty_ppm": g.uncertainty_ppm,
                    "confidence": shift_confidence(g.uncertainty_ppm, false),
                    "multiplicity_hint": g.multiplicity_hint,
                    "environment": g.environment,
                })
            })
            .collect()
    } else {
        Vec::new()
    };

    let carbon_shifts: Vec<Value> = if include_13c {
        report
            .carbon_shifts
            .iter()
            .map(|s| {
                json!({
                    "atom_id": s.atom_id,
                    "nucleus": s.nucleus,
                    "shift_ppm": s.shift_ppm,
                    "uncertainty_ppm": s.uncertainty_ppm,
                    "confidence": shift_confidence(s.uncertainty_ppm, true),
                    "h_count": s.h_count,
                    "multiplicity_hint": s.multiplicity_hint,
                    "environment": s.environment,
                    "equivalent_group": s.equivalent_group,
                })
            })
            .collect()
    } else {
        Vec::new()
    };

    let mean_h_conf = if include_1h && !report.grouped_proton_signals.is_empty() {
        let sum: f64 = report
            .grouped_proton_signals
            .iter()
            .map(|g| shift_confidence(g.uncertainty_ppm, false))
            .sum();
        Some(round3(sum / report.grouped_proton_signals.len() as f64))
    } else {
        None
    };
    let mean_c_conf = if include_13c && !report.carbon_shifts.is_empty() {
        let sum: f64 = report
            .carbon_shifts
            .iter()
            .map(|s| shift_confidence(s.uncertainty_ppm, true))
            .sum();
        Some(round3(sum / report.carbon_shifts.len() as f64))
    } else {
        None
    };

    let summary = format!(
        "Predicted {nucleus} NMR shifts ({input_source}): {} grouped 1H signal(s), {} 13C site(s)",
        grouped_proton_signals.len(),
        carbon_shifts.len()
    );

    Ok(ToolExecutionOutput {
        result: json!({
            "method": "empirical_additive_increment",
            "disclaimer": "Offline empirical additive increment prediction (Pretsch/Shoolery/Grant-Paul/Lindeman-Adams) — NOT DFT quantum-chemical shift prediction.",
            "input_source": input_source,
            "canonical_smiles": canonical_smiles,
            "nucleus": nucleus,
            "proton_shifts": proton_shifts,
            "grouped_proton_signals": grouped_proton_signals,
            "carbon_shifts": carbon_shifts,
            "confidence_summary": {
                "mean_1h_confidence": mean_h_conf,
                "mean_13c_confidence": mean_c_conf,
            },
        }),
        mutated_scene: None,
        summary,
    })
}

const MAX_FLEXIBLE_MULTIPLETS: usize = 512;

fn parse_flexible_multiplets(val: &Value) -> Result<Vec<Multiplet1D>, AiError> {
    let Some(items) = val.as_array() else {
        return Err(AiError::InvalidArgs {
            tool: "auto_assign_nmr".to_owned(),
            message: "`multiplets` must be an array".to_owned(),
        });
    };
    if items.len() > MAX_FLEXIBLE_MULTIPLETS {
        return Err(AiError::InvalidArgs {
            tool: "auto_assign_nmr".to_owned(),
            message: format!(
                "`multiplets` count {} exceeds maximum allowed ({MAX_FLEXIBLE_MULTIPLETS})",
                items.len()
            ),
        });
    }
    let mut out = Vec::with_capacity(items.len());
    for (idx, item) in items.iter().enumerate() {
        let default_id = format!("M{}", idx + 1);
        if let Some(ppm) = item.as_f64().filter(|v| v.is_finite()) {
            out.push(Multiplet1D {
                id: default_id,
                k_start: 0,
                k_end: 0,
                ppm_center: ppm,
                ppm_high: ppm,
                ppm_low: ppm,
                raw_area: 1.0,
                normalized_h: None,
                lines_hz: Vec::new(),
                multiplicity: String::new(),
                j_hz: Vec::new(),
            });
        } else if item.is_object() {
            let ppm = item
                .get("ppm_center")
                .or_else(|| item.get("ppm"))
                .and_then(Value::as_f64)
                .filter(|v| v.is_finite())
                .ok_or_else(|| AiError::InvalidArgs {
                    tool: "auto_assign_nmr".to_owned(),
                    message: format!("multiplet[{idx}] missing finite numeric `ppm` or `ppm_center`"),
                })?;
            let id = item
                .get("id")
                .and_then(Value::as_str)
                .map(str::trim)
                .filter(|s| !s.is_empty())
                .map(ToOwned::to_owned)
                .unwrap_or(default_id);
            let multiplicity = item
                .get("multiplicity")
                .and_then(Value::as_str)
                .unwrap_or("")
                .to_owned();
            let normalized_h = item
                .get("normalized_h")
                .or_else(|| item.get("integral"))
                .and_then(Value::as_f64)
                .filter(|v| v.is_finite() && *v > 0.0);
            let is_neg = item
                .get("polarity")
                .and_then(Value::as_str)
                .is_some_and(|p| p.eq_ignore_ascii_case("negative") || p.eq_ignore_ascii_case("inverted"));
            let raw_area = item
                .get("raw_area")
                .and_then(Value::as_f64)
                .filter(|v| v.is_finite())
                .unwrap_or_else(|| {
                    let mag = normalized_h.unwrap_or(1.0);
                    if is_neg { -mag } else { mag }
                });
            let (ppm_high, ppm_low) = if let Some(arr) =
                item.get("ppm_range").and_then(Value::as_array)
                && arr.len() == 2
                && let (Some(a), Some(b)) = (arr[0].as_f64(), arr[1].as_f64())
                && a.is_finite()
                && b.is_finite()
            {
                (a.max(b), a.min(b))
            } else {
                let hi = item
                    .get("ppm_high")
                    .and_then(Value::as_f64)
                    .filter(|v| v.is_finite())
                    .unwrap_or(ppm);
                let lo = item
                    .get("ppm_low")
                    .and_then(Value::as_f64)
                    .filter(|v| v.is_finite())
                    .unwrap_or(ppm);
                (hi.max(lo), hi.min(lo))
            };
            let j_hz = item
                .get("j_hz")
                .and_then(Value::as_array)
                .map(|arr| {
                    arr.iter()
                        .filter_map(Value::as_f64)
                        .filter(|v| v.is_finite())
                        .collect::<Vec<f64>>()
                })
                .unwrap_or_default();
            out.push(Multiplet1D {
                id,
                k_start: 0,
                k_end: 0,
                ppm_center: ppm,
                ppm_high,
                ppm_low,
                raw_area,
                normalized_h,
                lines_hz: Vec::new(),
                multiplicity,
                j_hz,
            });
        } else {
            return Err(AiError::InvalidArgs {
                tool: "auto_assign_nmr".to_owned(),
                message: format!(
                    "multiplet[{idx}] must be a numeric ppm value or multiplet object"
                ),
            });
        }
    }
    Ok(out)
}

fn nmr_peaks_to_multiplets(peaks: &[NmrPeak]) -> Vec<Multiplet1D> {
    peaks
        .iter()
        .enumerate()
        .map(|(idx, p)| {
            let (ppm_high, ppm_low) = match p.ppm_range {
                Some([a, b]) => (a.max(b), a.min(b)),
                None => (p.ppm, p.ppm),
            };
            let is_neg = p.polarity.eq_ignore_ascii_case("negative");
            let mag = p.integral.unwrap_or_else(|| p.rel_intensity.abs().max(0.01));
            Multiplet1D {
                id: format!("M{}", idx + 1),
                k_start: 0,
                k_end: 0,
                ppm_center: p.ppm,
                ppm_high,
                ppm_low,
                raw_area: if is_neg { -mag } else { mag },
                normalized_h: p.integral,
                lines_hz: Vec::new(),
                multiplicity: p.multiplicity.clone().unwrap_or_default(),
                j_hz: p.j_hz.clone().unwrap_or_default(),
            }
        })
        .collect()
}

fn exec_auto_assign_nmr(
    args: Value,
    ctx: &mut ToolContext,
    nmr_pipeline: &Arc<Mutex<Pipeline1D>>,
) -> Result<ToolExecutionOutput, AiError> {
    let (pred_mol, structure_source, canonical_smiles) =
        resolve_predict_molecule(&args, ctx, "auto_assign_nmr")?;

    let (exp_multiplets, exp_source, inferred_nucleus, inferred_dept) =
        if let Some(m_val) = args.get("multiplets").filter(|v| !v.is_null()) {
            let parsed = parse_flexible_multiplets(m_val)?;
            (parsed, "supplied_multiplets", None, None)
        } else if let Some(bpath) = args
            .get("bruker_path")
            .and_then(Value::as_str)
            .map(str::trim)
            .filter(|s| !s.is_empty() && !s.eq_ignore_ascii_case("live"))
        {
            let resolved = resolve_workspace_path(ctx, Path::new(bpath), true)?;
            let mut pipe = nmr_pipeline
                .lock()
                .map_err(|_| AiError::Nmr("NMR DSP pipeline lock poisoned".to_owned()))?;
            let proc = process_bruker_1d_with_pipeline(&resolved, 80, &mut pipe)?;
            let src_peaks = if !proc.multiplets.is_empty() {
                &proc.multiplets
            } else {
                &proc.peaks
            };
            (
                nmr_peaks_to_multiplets(src_peaks),
                "bruker_path",
                Some(proc.nucleus),
                Some(proc.is_dept_or_phase_edited),
            )
        } else if let Some(snap) = resolve_live_nmr_snapshot(ctx) {
            let proc = process_live_nmr_snapshot(&snap, 80)?;
            let src_peaks = if !proc.multiplets.is_empty() {
                &proc.multiplets
            } else {
                &proc.peaks
            };
            (
                nmr_peaks_to_multiplets(src_peaks),
                "live_nmr_snapshot",
                Some(proc.nucleus),
                Some(proc.is_dept_or_phase_edited),
            )
        } else {
            return Err(AiError::InvalidArgs {
                tool: "auto_assign_nmr".to_owned(),
                message: "supply `multiplets`, `bruker_path`, or connect to a live NMR spectrum"
                    .to_owned(),
            });
        };

    if exp_multiplets.is_empty() {
        return Err(AiError::InvalidArgs {
            tool: "auto_assign_nmr".to_owned(),
            message: "no experimental multiplets available for auto-assignment".to_owned(),
        });
    }

    let raw_nuc = args
        .get("nucleus")
        .and_then(Value::as_str)
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .map(ToOwned::to_owned)
        .or(inferred_nucleus)
        .unwrap_or_else(|| "1H".to_owned());
    let nucleus = match raw_nuc
        .trim()
        .trim_matches(['<', '>'])
        .to_ascii_lowercase()
        .as_str()
    {
        "1h" | "h" | "h1" => "1H",
        "13c" | "c" | "c13" => "13C",
        other => {
            return Err(AiError::InvalidArgs {
                tool: "auto_assign_nmr".to_owned(),
                message: format!("unsupported `nucleus` `{other}` (expected \"1H\" or \"13C\")"),
            });
        }
    };
    let is_dept135 = args
        .get("is_dept135")
        .and_then(Value::as_bool)
        .or(inferred_dept)
        .unwrap_or(false);

    let prediction = predict_nmr_1d(&pred_mol);
    let mut suggestions =
        auto_assign_multiplets(&prediction, &exp_multiplets, nucleus, is_dept135);

    // Rank best-confidence matches first (tie-broken by smallest |delta_ppm|, then index).
    suggestions.sort_by(|a, b| {
        b.confidence
            .total_cmp(&a.confidence)
            .then_with(|| a.delta_ppm.abs().total_cmp(&b.delta_ppm.abs()))
            .then_with(|| a.multiplet_index.cmp(&b.multiplet_index))
    });

    let matched_multiplet_indices: std::collections::BTreeSet<usize> =
        suggestions.iter().map(|s| s.multiplet_index).collect();
    let matched_atom_ids: std::collections::BTreeSet<u64> = suggestions
        .iter()
        .flat_map(|s| s.atom_ids.iter().copied())
        .collect();

    let mut unmatched_warnings: Vec<String> = Vec::new();
    let mut unmatched_multiplet_indices: Vec<usize> = Vec::new();
    for (idx, m) in exp_multiplets.iter().enumerate() {
        if !matched_multiplet_indices.contains(&idx) {
            unmatched_multiplet_indices.push(idx);
            unmatched_warnings.push(format!(
                "Experimental multiplet {} at {:.2} ppm could not be matched to any predicted {nucleus} signal",
                m.id, m.ppm_center
            ));
        }
    }

    let mut unmatched_atom_ids: Vec<u64> = Vec::new();
    let predicted_signal_count: usize;
    if nucleus == "13C" {
        let mut seen_groups = std::collections::BTreeSet::new();
        let mut count = 0usize;
        for c in &prediction.carbon_shifts {
            if is_dept135 && c.h_count == 0 {
                continue;
            }
            if c.equivalent_group != 0 && !seen_groups.insert(c.equivalent_group) {
                continue;
            }
            count += 1;
            if !matched_atom_ids.contains(&c.atom_id) {
                unmatched_atom_ids.push(c.atom_id);
                unmatched_warnings.push(format!(
                    "Predicted 13C signal at {:.1} ppm ({}, atom {}) has no matched experimental peak",
                    c.shift_ppm, c.environment, c.atom_id
                ));
            }
        }
        predicted_signal_count = count;
    } else {
        predicted_signal_count = prediction.grouped_proton_signals.len();
        for g in &prediction.grouped_proton_signals {
            if !g.atom_ids.iter().any(|id| matched_atom_ids.contains(id)) {
                unmatched_atom_ids.extend(g.atom_ids.iter().copied());
                unmatched_warnings.push(format!(
                    "Predicted 1H signal at {:.2} ppm ({}H, {}, atoms {:?}) has no matched experimental multiplet",
                    g.shift_ppm, g.total_h, g.environment, g.atom_ids
                ));
            }
        }
    }

    let assignments: Vec<Value> = suggestions
        .iter()
        .enumerate()
        .map(|(rank_idx, s)| {
            let mult_id = exp_multiplets
                .get(s.multiplet_index)
                .map(|m| m.id.as_str())
                .unwrap_or("?");
            json!({
                "rank": rank_idx + 1,
                "multiplet_index": s.multiplet_index,
                "multiplet_id": mult_id,
                "atom_ids": s.atom_ids,
                "predicted_ppm": s.predicted_ppm,
                "experimental_ppm": round3(s.multiplet_center_ppm),
                "delta_ppm": s.delta_ppm,
                "confidence": s.confidence,
                "score": s.confidence,
                "rationale": s.rationale,
            })
        })
        .collect();

    let summary = format!(
        "Auto-assigned {}/{} experimental {nucleus} multiplet(s) ({} predicted signal(s), {} unmatched warning(s))",
        assignments.len(),
        exp_multiplets.len(),
        predicted_signal_count,
        unmatched_warnings.len()
    );

    Ok(ToolExecutionOutput {
        result: json!({
            "method": "hungarian_optimal_matching",
            "structure_source": structure_source,
            "experimental_source": exp_source,
            "canonical_smiles": canonical_smiles,
            "nucleus": nucleus,
            "is_dept135": is_dept135,
            "matched_count": assignments.len(),
            "experimental_multiplet_count": exp_multiplets.len(),
            "predicted_signal_count": predicted_signal_count,
            "assignments": assignments,
            "unmatched_multiplet_indices": unmatched_multiplet_indices,
            "unmatched_atom_ids": unmatched_atom_ids,
            "unmatched_warnings": unmatched_warnings,
        }),
        mutated_scene: None,
        summary,
    })
}

fn parse_isotope_adduct(raw: &str) -> Result<IsotopeAdduct, AiError> {
    let cleaned = raw
        .trim()
        .trim_matches(['[', ']'])
        .trim_end_matches(['+', '-'])
        .to_ascii_lowercase()
        .replace(' ', "");
    match raw.trim().to_ascii_lowercase().replace(' ', "").as_str() {
        "m+h" | "[m+h]+" | "m_plus_h" => Ok(IsotopeAdduct::MPlusH),
        "m+na" | "[m+na]+" | "m_plus_na" => Ok(IsotopeAdduct::MPlusNa),
        "m+k" | "[m+k]+" | "m_plus_k" => Ok(IsotopeAdduct::MPlusK),
        "m-h" | "[m-h]-" | "m_minus_h" => Ok(IsotopeAdduct::MMinusH),
        "m+cl" | "[m+cl]-" | "m_plus_cl" => Ok(IsotopeAdduct::MPlusCl),
        "m+2h" | "[m+2h]2+" | "m_plus_2h" => Ok(IsotopeAdduct::MPlus2H),
        "m" | "neutral" => Ok(IsotopeAdduct::Neutral),
        _ => match cleaned.as_str() {
            "m+h" => Ok(IsotopeAdduct::MPlusH),
            "m+na" => Ok(IsotopeAdduct::MPlusNa),
            "m+k" => Ok(IsotopeAdduct::MPlusK),
            "m-h" => Ok(IsotopeAdduct::MMinusH),
            "m+cl" => Ok(IsotopeAdduct::MPlusCl),
            _ => Err(AiError::InvalidArgs {
                tool: "compute_medchem_descriptors".to_owned(),
                message: format!(
                    "unsupported `adduct` `{raw}` (expected M+H, M+Na, M-H, M+Cl, M+K, M+2H, or Neutral)"
                ),
            }),
        },
    }
}

fn exec_compute_medchem_descriptors(
    args: Value,
    ctx: &mut ToolContext,
) -> Result<ToolExecutionOutput, AiError> {
    let adduct_str = args
        .get("adduct")
        .and_then(Value::as_str)
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .unwrap_or("M+H");
    let adduct = parse_isotope_adduct(adduct_str)?;

    let resolution = match args.get("resolution").filter(|v| !v.is_null()) {
        None => 10_000.0,
        Some(v) => v
            .as_f64()
            .filter(|r| r.is_finite() && *r > 0.0)
            .map(|r| r.clamp(100.0, 1_000_000.0))
            .ok_or_else(|| AiError::InvalidArgs {
                tool: "compute_medchem_descriptors".to_owned(),
                message: "`resolution` must be a positive finite number".to_owned(),
            })?,
    };

    let (descriptors, composition, input_source, canonical_smiles): (
        chem_rdkit_bridge::descriptors::PhyschemDescriptors,
        Composition,
        &'static str,
        Option<String>,
    ) = if let Some(scene) = parse_optional_scene_arg(&args, "compute_medchem_descriptors")? {
        if scene.atoms.is_empty() {
            return Err(AiError::InvalidArgs {
                tool: "compute_medchem_descriptors".to_owned(),
                message: "`scene_json` contains no atoms".to_owned(),
            });
        }
        if let Ok(rd) = chem_rdkit_bridge::bridge()
            && let Ok(mol) = rd.properties_from_molblock(&scene_to_v3000_molblock(&scene))
        {
            let desc = compute_descriptors(&mol);
            let comp = mol.composition();
            (desc, comp, "scene_json", Some(mol.canonical_smiles))
        } else {
            let graph = scene_to_descriptor_graph(&scene);
            let desc = compute_descriptors_from_graph(&graph);
            let comp = graph.composition();
            (desc, comp, "scene_json", None)
        }
    } else if let Some(smiles) = args
        .get("smiles")
        .and_then(Value::as_str)
        .map(str::trim)
        .filter(|s| !s.is_empty())
    {
        let rd = chem_rdkit_bridge::bridge().map_err(|e| AiError::Chemistry(e.to_string()))?;
        let mol = rd
            .from_smiles(smiles)
            .map_err(|e| AiError::Chemistry(format!("RDKit SMILES parse failed: {e}")))?;
        let desc = compute_descriptors(&mol);
        let comp = mol.composition();
        (desc, comp, "smiles", Some(mol.canonical_smiles))
    } else if let Some(scene) = resolve_active_or_live_scene(ctx) {
        if scene.atoms.is_empty() {
            return Err(AiError::InvalidArgs {
                tool: "compute_medchem_descriptors".to_owned(),
                message: "active canvas SceneGraph contains no atoms".to_owned(),
            });
        }
        if let Ok(rd) = chem_rdkit_bridge::bridge()
            && let Ok(mol) = rd.properties_from_molblock(&scene_to_v3000_molblock(&scene))
        {
            let desc = compute_descriptors(&mol);
            let comp = mol.composition();
            (desc, comp, "active_scene", Some(mol.canonical_smiles))
        } else {
            let graph = scene_to_descriptor_graph(&scene);
            let desc = compute_descriptors_from_graph(&graph);
            let comp = graph.composition();
            (desc, comp, "active_scene", None)
        }
    } else {
        return Err(AiError::InvalidArgs {
            tool: "compute_medchem_descriptors".to_owned(),
            message: "supply `smiles`, `scene_json`, or open a structure on the active canvas"
                .to_owned(),
        });
    };

    let formula = composition.hill_formula();
    let isotope_pattern = simulate_isotope_pattern(&composition, adduct, resolution);

    let summary = format!(
        "MedChem descriptors for {formula} ({input_source}): MW {:.2}, cLogP {:.2}, TPSA {:.1} Å², QED {:.3}, Lipinski {}, Veber {}, {} alert(s); {} m/z {:.4}",
        descriptors.molecular_weight,
        descriptors.clogp,
        descriptors.tpsa,
        descriptors.qed,
        if descriptors.lipinski_pass { "pass" } else { "fail" },
        if descriptors.veber_pass { "pass" } else { "fail" },
        descriptors.structural_alerts.len(),
        isotope_pattern.adduct,
        isotope_pattern.monoisotopic_mz
    );

    Ok(ToolExecutionOutput {
        result: json!({
            "input_source": input_source,
            "formula": formula,
            "canonical_smiles": canonical_smiles,
            "molecular_weight": round4(descriptors.molecular_weight),
            "exact_mass": round4(descriptors.exact_mass),
            "clogp": round3(descriptors.clogp),
            "tpsa": round3(descriptors.tpsa),
            "hbd": descriptors.hbd,
            "hba": descriptors.hba,
            "rotatable_bonds": descriptors.rotatable_bonds,
            "heavy_atom_count": descriptors.heavy_atom_count,
            "ring_count": descriptors.ring_count,
            "aromatic_ring_count": descriptors.aromatic_ring_count,
            "fsp3": round3(descriptors.fsp3),
            "molar_refractivity": round3(descriptors.molar_refractivity),
            "lipinski_violations": descriptors.lipinski_violations,
            "lipinski_pass": descriptors.lipinski_pass,
            "veber_pass": descriptors.veber_pass,
            "qed": round3(descriptors.qed),
            "pka_estimates": descriptors.pka_estimates,
            "structural_alerts": descriptors.structural_alerts,
            "resolution": resolution,
            "isotope_pattern": isotope_pattern,
        }),
        mutated_scene: None,
        summary,
    })
}

const MAX_FLEXIBLE_STOICH_ROWS: usize = 256;

fn parse_flexible_stoich_rows(val: &Value) -> Result<Vec<StoichRowInput>, AiError> {
    let Some(items) = val.as_array() else {
        return Err(AiError::InvalidArgs {
            tool: "calculate_stoichiometry".to_owned(),
            message: "`rows` must be an array of stoichiometry row objects".to_owned(),
        });
    };
    if items.len() > MAX_FLEXIBLE_STOICH_ROWS {
        return Err(AiError::InvalidArgs {
            tool: "calculate_stoichiometry".to_owned(),
            message: format!(
                "`rows` count {} exceeds maximum allowed ({MAX_FLEXIBLE_STOICH_ROWS})",
                items.len()
            ),
        });
    }
    let mut rows = Vec::with_capacity(items.len());
    for (idx, item) in items.iter().enumerate() {
        let Some(obj) = item.as_object() else {
            return Err(AiError::InvalidArgs {
                tool: "calculate_stoichiometry".to_owned(),
                message: format!("rows[{idx}] must be an object"),
            });
        };
        let role = match obj
            .get("role")
            .and_then(Value::as_str)
            .map(str::trim)
            .unwrap_or("reactant")
            .to_ascii_lowercase()
            .as_str()
        {
            "reactant" => StoichRole::Reactant,
            "reagent" | "catalyst" | "base" | "solvent" => StoichRole::Reagent,
            "product" => StoichRole::Product,
            other => {
                return Err(AiError::InvalidArgs {
                    tool: "calculate_stoichiometry".to_owned(),
                    message: format!(
                        "rows[{idx}] invalid `role` `{other}` (expected reactant, reagent, catalyst, base, solvent, or product)"
                    ),
                });
            }
        };
        let component_id = obj
            .get("component_id")
            .and_then(Value::as_str)
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .map(ToOwned::to_owned)
            .unwrap_or_else(|| format!("{}_{}", role.as_str().to_ascii_lowercase(), idx + 1));
        let mut formula = obj
            .get("formula")
            .and_then(Value::as_str)
            .map(str::trim)
            .unwrap_or("")
            .to_owned();
        let mut mw = obj
            .get("mw")
            .and_then(Value::as_f64)
            .filter(|v| v.is_finite() && *v >= 0.0)
            .unwrap_or(0.0);

        // If `mw` was omitted or zero and a `smiles` is provided on the row, compute exact average MW.
        if mw <= 0.0
            && let Some(smi) = obj
                .get("smiles")
                .and_then(Value::as_str)
                .map(str::trim)
                .filter(|s| !s.is_empty())
            && let Ok(rd) = chem_rdkit_bridge::bridge()
            && let Ok(mol) = rd.from_smiles(smi)
            && let Ok(props) = mol.properties()
        {
            mw = round4(props.average_mw);
            if formula.is_empty() {
                formula = props.hill_formula;
            }
        }

        let name = obj
            .get("name")
            .and_then(Value::as_str)
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .map(ToOwned::to_owned)
            .unwrap_or_else(|| {
                if !formula.is_empty() {
                    formula.clone()
                } else {
                    component_id.clone()
                }
            });
        let equivalents = obj
            .get("equivalents")
            .and_then(Value::as_f64)
            .filter(|v| v.is_finite() && *v >= 0.0)
            .unwrap_or(1.0);
        let density_g_ml = obj
            .get("density_g_ml")
            .and_then(Value::as_f64)
            .filter(|v| v.is_finite() && *v > 0.0);
        let molarity_m = obj
            .get("molarity_m")
            .and_then(Value::as_f64)
            .filter(|v| v.is_finite() && *v > 0.0);
        let purity_pct = obj
            .get("purity_pct")
            .and_then(Value::as_f64)
            .filter(|v| v.is_finite() && *v > 0.0)
            .unwrap_or(100.0);
        let is_limiting = obj
            .get("is_limiting")
            .and_then(Value::as_bool)
            .unwrap_or(false);

        rows.push(StoichRowInput {
            component_id,
            name,
            role,
            formula,
            mw,
            equivalents,
            density_g_ml,
            molarity_m,
            purity_pct,
            is_limiting,
        });
    }
    Ok(rows)
}

fn exec_calculate_stoichiometry(
    args: Value,
    ctx: &mut ToolContext,
) -> Result<ToolExecutionOutput, AiError> {
    let scale_mmol = match args.get("scale_mmol").filter(|v| !v.is_null()) {
        None => 1.0,
        Some(v) => v
            .as_f64()
            .filter(|s| s.is_finite() && *s >= 0.0)
            .ok_or_else(|| AiError::InvalidArgs {
                tool: "calculate_stoichiometry".to_owned(),
                message: "`scale_mmol` must be a non-negative finite number".to_owned(),
            })?,
    };
    let isolated_mg = match args.get("isolated_mg").filter(|v| !v.is_null()) {
        None => None,
        Some(v) => Some(
            v.as_f64()
                .filter(|m| m.is_finite() && *m >= 0.0)
                .ok_or_else(|| AiError::InvalidArgs {
                    tool: "calculate_stoichiometry".to_owned(),
                    message: "`isolated_mg` must be a non-negative finite number".to_owned(),
                })?,
        ),
    };

    let (rows, input_source, arrow_conditions) =
        if let Some(rows_val) = args.get("rows").filter(|v| !v.is_null()) {
            let parsed = parse_flexible_stoich_rows(rows_val)?;
            (parsed, "rows", Vec::new())
        } else if let Some(scene) = parse_optional_scene_arg(&args, "calculate_stoichiometry")? {
            let extracted = extract_reaction_components(&scene);
            let conds = extract_arrow_conditions(&scene);
            (extracted, "scene_json", conds)
        } else if let Some(scene) = resolve_active_or_live_scene(ctx) {
            let extracted = extract_reaction_components(&scene);
            let conds = extract_arrow_conditions(&scene);
            (extracted, "active_scene", conds)
        } else {
            return Err(AiError::InvalidArgs {
                tool: "calculate_stoichiometry".to_owned(),
                message: "supply `rows`, `scene_json`, or open a reaction scheme on the active canvas"
                    .to_owned(),
            });
        };

    if rows.is_empty() {
        return Err(AiError::InvalidArgs {
            tool: "calculate_stoichiometry".to_owned(),
            message: "no reaction components or stoichiometry rows found".to_owned(),
        });
    }

    let design_meta = extract_design_join_metadata(&args);
    let table = compute_stoichiometry(&rows, scale_mmol, isolated_mg);
    let yield_note = table
        .rows
        .iter()
        .find_map(|r| r.yield_pct.map(|y| format!(", isolated yield {y:.1}%")))
        .unwrap_or_default();
    let summary = format!(
        "Computed stoichiometry ({input_source}, scale {:.3} mmol, limiting `{}`): {} component(s){yield_note}",
        table.scale_mmol,
        table.limiting_id,
        table.rows.len()
    );

    let mut result = serde_json::to_value(&table)?;
    if let Some(obj) = result.as_object_mut() {
        obj.insert("input_source".to_owned(), json!(input_source));
        obj.insert("arrow_conditions".to_owned(), json!(arrow_conditions));
        for (k, v) in design_meta {
            obj.insert(k.to_owned(), Value::String(v));
        }
    }

    Ok(ToolExecutionOutput {
        result,
        mutated_scene: None,
        summary,
    })
}
