//! `chem-render`: Unified BondSmith vector & raster rendering engine:
//! - Strict **PDF 1.4** (`%PDF-1.4`) via `krilla` ONLY (zero direct `pdf-writer`)
//! - Standalone SVG 1.1/2.0 (outlined `<path>` or editable `<text>`, explicit `pt`, `<metadata>`) + `< 30 KB` `.chem/preview.svg`
//! - 600-DPI PNG via `resvg` + `tiny-skia` with exact `pHYs` (`23,622 px/m`) + zstd `iTXt` (`BioForHumanityChemScene`)

pub mod audit;
pub mod chemfig;
pub mod metadata;
pub mod pdf;
pub mod pdf_capture;
pub mod png;
pub mod si_pdf;
pub mod spectrum;
pub mod spectrum2d;
pub mod svg;

use chem_layout::{DisplayScene, FontRegistry, LayoutError, LayoutOptions, compile_scene};
use chem_model::{JournalStyle, SceneGraph, to_canonical_json_string};
use thiserror::Error;

pub use audit::{
    AdvisoryOverride, AuditCompoundInput, AuditMultiplet, AuditSpectrumInput, CoupledMultipletPair,
    DUPLICATE_FID_COSINE_THRESHOLD, FULMER_TRACE_IMPURITY_THRESHOLD_H, FidProvenanceRecord,
    HardBlocker, HardBlockerKind, MAX_HRMS_ERROR_PPM, MIN_QNMR_REPETITION_T1_MULTIPLE,
    PhysicsAdvisory, PhysicsAdvisoryKind, QnmrAcquisitionClaim, StudyAuditInput, StudyAuditReport,
    masked_spectral_cosine, parse_molecular_formula_counts, run_pre_submission_audit,
};
pub use chemfig::{
    ChemfigOptions, LatexCompoundMacro, escape_latex, export_chemfig, export_tikz_standalone,
    generate_overleaf_compounds_sty,
};
pub use metadata::{
    PDF_SCENE_MARKER, PNG_SCENE_ITXT_KEYWORD, decode_scene_zstd_b64, encode_scene_zstd_b64,
};
pub use pdf::{extract_scene_from_pdf, render_pdf_1_4, render_pdf_with_options};
pub use pdf_capture::{
    CaptureConfidence, CaptureError, CaptureFlag, CaptureFlagKind, CapturedStructure,
    DEFAULT_ACS_BOND_LENGTH_PT, DigitizedSpectrum, MAX_PDF_STREAM_DECOMPRESSED_BYTES,
    MAX_PDF_TOTAL_DECOMPRESSED_BYTES, SPECTRUM_PROVENANCE_WATERMARK, STEREO_CERTAINTY_THRESHOLD,
    VecPt, VectorPolygon, VectorPolyline, VectorPrimitives, VectorSegment, VectorText,
    digitize_spectrum_from_pdf, digitize_spectrum_from_primitives, digitize_spectrum_from_svg,
    extract_pdf_primitives, extract_svg_primitives, reconstruct_structure_from_pdf,
    reconstruct_structure_from_primitives, reconstruct_structure_from_svg,
};
pub use png::{
    DPI_600_PIXELS_PER_METER, MAX_PNG_DIMENSION, MAX_PNG_PIXELS, SCALE_600_DPI_PER_PT,
    extract_scene_from_png, read_png_phys_dpi, render_png_600dpi, render_png_with_options,
};
pub use si_pdf::{
    SiCompoundEntry, SiJournalPreset, SiPdfOptions, SupportingInfoDocument,
    compile_supporting_info_pdf, compile_supporting_info_pdf_with_options, validate_si_doi_url,
};
pub use spectrum::{
    SpectrumExportSpec, SpectrumImpurityMark, SpectrumInsetSpec, SpectrumIntegralMark,
    SpectrumOverlayExportTrace, SpectrumPeakMark, SpectrumPlateStamp, SpectrumStackExportMode,
    render_spectrum_pdf, render_spectrum_plate_pdf, render_spectrum_plate_svg, render_spectrum_svg,
};
pub use spectrum2d::{
    ContourLevelPlot, CrossPeakLabel, Spectrum2DExperiment, Spectrum2DExportSpec,
    extract_external_1d_trace, render_spectrum_2d_pdf, render_spectrum_2d_plate_pdf,
    render_spectrum_2d_plate_svg, render_spectrum_2d_svg, skyline_projections_from_matrix,
};
pub use svg::{
    SvgOptions, extract_scene_from_svg, render_preview_svg, render_svg, render_svg_with_options,
};

/// Unified export options shared by SVG, PDF 1.4, and PNG export entry points.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ExportOptions {
    /// Omit opaque background rectangle (transparent canvas).
    pub transparent_bg: bool,
    /// Render text glyphs as vector `<path>` outlines (`true`, font-independent) vs editable
    /// `<text>` elements (`false`, default).
    pub outline_text: bool,
    /// Target raster resolution in dots per inch (default `600`).
    pub dpi: u32,
}

impl Default for ExportOptions {
    fn default() -> Self {
        Self {
            transparent_bg: false,
            outline_text: false,
            dpi: 600,
        }
    }
}

/// Errors returned by `chem-render` PDF, SVG, PNG, or metadata pipelines.
#[derive(Debug, Error)]
pub enum RenderError {
    #[error("layout error: {0}")]
    Layout(#[from] LayoutError),
    #[error("JSON serialization error: {0}")]
    Json(#[from] serde_json::Error),
    #[error("PDF 1.4 rendering error: {0}")]
    Pdf(String),
    #[error("SVG rendering error: {0}")]
    Svg(String),
    #[error("PNG rendering error: {0}")]
    Png(String),
    #[error("embedded SceneIR metadata decode error: {0}")]
    MetadataDecode(String),
}

/// Complete multi-representation rendered bundle ready to feed into `chem-clipboard::ClipboardPayload`
/// or document exporters.
#[derive(Clone, Debug)]
pub struct RenderedBundle {
    pub display_scene: DisplayScene,
    pub scene_json: Vec<u8>,
    pub pdf_1_4: Vec<u8>,
    pub svg: Vec<u8>,
    pub png_600dpi: Vec<u8>,
}

/// Compiles `scene` once under `style` and lowers the single authoritative `DisplayScene` to
/// canonical JSON, strict PDF 1.4, standalone SVG, and 600-DPI `pHYs`+`iTXt` PNG.
pub fn render_bundle(
    scene: &SceneGraph,
    style: &JournalStyle,
    fonts: &mut FontRegistry,
) -> Result<RenderedBundle, RenderError> {
    let display_scene = compile_scene(scene, style, fonts, LayoutOptions::default())?;
    let scene_json = to_canonical_json_string(scene)?.into_bytes();
    let pdf_1_4 = render_pdf_1_4(&display_scene, scene)?;
    let svg = render_svg(&display_scene, scene, &SvgOptions::default())?.into_bytes();
    let png_600dpi = render_png_600dpi(&display_scene, scene)?;
    Ok(RenderedBundle {
        display_scene,
        scene_json,
        pdf_1_4,
        svg,
        png_600dpi,
    })
}

#[cfg(test)]
mod tests {
    use std::path::PathBuf;

    use chem_layout::{
        FontRegistry, LayoutOptions, compile_scene, decode_bsds_binary, encode_bsds_binary,
        median_bond_length_pt, scene_from_molecule_2d,
    };
    use chem_model::{JournalStyle, MAX_PREVIEW_SVG_BYTES, load_styles_dir};
    use chem_rdkit_bridge::RdkitBridge;

    use super::*;

    fn acs_style() -> JournalStyle {
        let root = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../..");
        let styles = load_styles_dir(&root.join("styles")).expect("load styles");
        styles["acs_journal_14_4pt"].clone()
    }

    #[test]
    fn full_vector_and_600dpi_png_pipeline_with_metadata_round_trip_on_rdkit_molecules() {
        let bridge = match RdkitBridge::discover() {
            Ok(b) => b,
            Err(e) if std::env::var("BONDSMITH_REQUIRE_RDKIT").as_deref() == Ok("1") => {
                panic!("BONDSMITH_REQUIRE_RDKIT=1 but libchem_rdkit failed to load: {e}");
            }
            Err(_) => return,
        };

        let style = acs_style();
        let mut fonts = FontRegistry::new();

        let cases = [
            ("Benzene", "c1ccccc1"),
            ("Aspirin", "CC(=O)Oc1ccccc1C(=O)O"),
            ("Ibuprofen", "CC(C)Cc1ccc(C(C)C(=O)O)cc1"),
            ("Caffeine", "Cn1cnc2c1c(=O)n(C)c(=O)n2C"),
            ("CyclohexaneWedges", "C[C@H]1CC[C@@H](O)CC1"),
            (
                "Paclitaxel",
                "CC1=C2[C@@]([C@]([C@H]([C@@H]3[C@]4([C@H](OC4)C[C@@H]([C@]3(C(=O)[C@@H]2OC(=O)C)C)O)OC(=O)C)OC(=O)c5ccccc5)(C[C@@H]1OC(=O)[C@H](O)[C@@H](NC(=O)c6ccccc6)c7ccccc7)O)(C)C",
            ),
        ];

        for (name, smiles) in cases {
            let mol = bridge
                .from_smiles(smiles)
                .unwrap_or_else(|e| panic!("RDKit failed on {name}: {e}"));
            let scene = scene_from_molecule_2d(&mol, &style);
            let median_len = median_bond_length_pt(&scene).expect("median bond length");
            assert!(
                (median_len - 14.4).abs() < 0.01,
                "{name}: median bond length {median_len:.4} pt deviates > 0.01 pt from 14.4 pt"
            );

            let bundle = render_bundle(&scene, &style, &mut fonts)
                .unwrap_or_else(|e| panic!("render_bundle failed on {name}: {e}"));

            // 1. Zero bond/label ink overlaps.
            assert_eq!(
                bundle.display_scene.count_bond_label_overlaps(),
                0,
                "{name}: bond/label ink overlap detected"
            );

            // Canonical JSON baseline (eliminates 1-ULP f64 representation noise across JSON parsers).
            let canonical_scene: SceneGraph =
                serde_json::from_slice(&bundle.scene_json).expect("decode canonical scene_json");

            // 2. Strict PDF 1.4 header + embedded SceneIR round-trip.
            assert!(
                bundle.pdf_1_4.starts_with(b"%PDF-1.4"),
                "{name}: PDF must start with %PDF-1.4"
            );
            let recovered_pdf = extract_scene_from_pdf(&bundle.pdf_1_4)
                .expect("parse PDF metadata")
                .expect("PDF must contain embedded SceneIR");
            assert_eq!(
                recovered_pdf, canonical_scene,
                "{name}: PDF SceneIR round-trip mismatch"
            );

            // 3. Standalone SVG explicit `pt` dimensions + `<metadata>` round-trip + `< 30 KB` preview.
            let svg_text = std::str::from_utf8(&bundle.svg).expect("UTF-8 SVG");
            assert!(svg_text.contains("pt\" height=\""));
            assert!(svg_text.contains("viewBox=\"0 0 "));
            let recovered_svg = extract_scene_from_svg(svg_text)
                .expect("parse SVG metadata")
                .expect("SVG must contain embedded SceneIR");
            assert_eq!(
                recovered_svg, canonical_scene,
                "{name}: SVG SceneIR round-trip mismatch"
            );

            let preview = render_preview_svg(&scene, &style, &mut fonts).expect("preview SVG");
            assert!(preview.contains("<svg"));
            assert!(
                preview.len() < MAX_PREVIEW_SVG_BYTES,
                "{name}: preview.svg ({} bytes) exceeded 30 KB cap",
                preview.len()
            );

            // 4. 600-DPI PNG: exact `pHYs = (23622, 23622, 1)` + zstd `iTXt` round-trip.
            let phys = read_png_phys_dpi(&bundle.png_600dpi)
                .expect("read PNG pHYs")
                .expect("PNG must contain pHYs chunk");
            assert_eq!(
                phys,
                (DPI_600_PIXELS_PER_METER, DPI_600_PIXELS_PER_METER, 1),
                "{name}: PNG pHYs must be 23622 px/m (600 DPI)"
            );
            let recovered_png = extract_scene_from_png(&bundle.png_600dpi)
                .expect("parse PNG iTXt")
                .expect("PNG must contain BioForHumanityChemScene iTXt chunk");
            assert_eq!(
                recovered_png, canonical_scene,
                "{name}: PNG iTXt SceneIR round-trip mismatch"
            );

            // 5. BSDS binary wire round-trip.
            let bsds = encode_bsds_binary(&bundle.display_scene);
            let decoded = decode_bsds_binary(&bsds).expect("decode BSDS");
            assert_eq!(decoded.lines.len(), bundle.display_scene.lines.len());
            assert_eq!(decoded.polygons.len(), bundle.display_scene.polygons.len());
            assert_eq!(decoded.glyph_runs.len(), bundle.display_scene.glyph_runs.len());
            assert_eq!(decoded.hit_entries.len(), bundle.display_scene.hit_entries.len());

            // 6. Editable `<text>` SVG option also works cleanly.
            let display_copy = compile_scene(&scene, &style, &mut fonts, LayoutOptions::default())
                .expect("compile_scene");
            let editable_svg = render_svg(
                &display_copy,
                &scene,
                &SvgOptions {
                    outline_glyphs: false,
                    embed_scene_metadata: true,
                    background_white: false,
                },
            )
            .expect("editable text SVG");
            if !display_copy.glyph_runs.is_empty() {
                assert!(editable_svg.contains("<text "));
            }
        }
    }
}
