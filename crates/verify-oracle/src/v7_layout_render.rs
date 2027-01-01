//! V7 Layout, Vector/Raster Render & Clipboard Parity Suite.
//!
//! Verifies end-to-end across `chem-rdkit-bridge` -> `chem-model` -> `chem-layout`
//! (`parley` + `swash` + `rstar`) -> `chem-render` (`krilla` PDF 1.4, SVG, 600-DPI PNG)
//! -> `chem-clipboard` (`UniversalMac` & `MsOfficeSvgFirst`):
//! - Bundled permissive fonts (`Arimo`, `Liberation Sans`, `STIX Two`, `Inter`, `JetBrains Mono`)
//! - All 5 canonical `styles/*.toml` (`acs_journal_14_4pt`, `rsc_journal_12_2pt`,
//!   `wiley_angewandte`, `nature_research`, `slide_16_9_hd`)
//! - Canonical molecules (`Aspirin`, `(S)-Ibuprofen`, `Caffeine`, `CyclohexaneWedges`,
//!   `Paclitaxel`) in ACS Journal 14.4 pt
//! - Synthetic RTL/LTR superatoms (`HO–`, `–OH`, `BocHN–`, `–CO2Me`), solid/hashed wedges,
//!   and `FrontUndercut` crossing halo
//! - Median bond length error `< 0.01 pt`, `0` bond/label ink overlaps, `%PDF-1.4` + SceneIR
//!   round-trip, SVG explicit `pt` + `<metadata>` round-trip + `< 30 KB` `preview.svg`,
//!   600-DPI PNG `pHYs = (23622, 23622, 1)` + zstd `iTXt` round-trip, `BSDS` wire round-trip,
//!   and `chem-clipboard` UTI/MIME ordering & lazy isolated pasteboard verification.

use std::collections::BTreeMap;
use std::path::Path;

use chem_clipboard::{
    ClipboardPayload, CopyProfile, MIME_PDF, MIME_PLAIN_TEXT, MIME_PNG, MIME_SCENE, MIME_SVG,
    UTI_PDF, UTI_PLAIN_TEXT, UTI_PNG, UTI_SCENE, UTI_SVG, UTI_TIFF_FORBIDDEN,
    decode_gdicomment_payload, encode_gdicomment_payload,
};
#[cfg(target_os = "macos")]
use chem_clipboard::{ClipboardReadResult, MacPasteboard};
use chem_layout::{
    FontFace, FontRegistry, LayoutOptions, compile_scene, decode_bsds_binary, encode_bsds_binary,
    invert_formula_rtl, median_bond_length_pt, scene_from_molecule_2d,
};
use chem_model::{
    AtomId, BondId, BondOrder, BondStereo, JournalStyle, MAX_PREVIEW_SVG_BYTES, SceneAtom,
    SceneBond, SceneGraph, SuperatomGroup, SuperatomId, SuperatomSubgraph, load_styles_dir,
};
use chem_rdkit_bridge::RdkitBridge;
use chem_render::{
    DPI_600_PIXELS_PER_METER, RenderedBundle, SvgOptions, extract_scene_from_pdf,
    extract_scene_from_png, extract_scene_from_svg, read_png_phys_dpi, render_bundle,
    render_preview_svg, render_svg,
};

use crate::{OracleError, SuiteReport, update_max_err};

/// Canonical ACS Journal 14.4 pt verification molecules (with explicit stereochemistry).
pub const V7_CANONICAL_MOLECULES: &[(&str, &str)] = &[
    ("Aspirin", "CC(=O)Oc1ccccc1C(=O)O"),
    ("S_Ibuprofen", "CC(C)Cc1ccc([C@@H](C)C(=O)O)cc1"),
    ("Caffeine", "Cn1cnc2c1c(=O)n(C)c(=O)n2C"),
    ("CyclohexaneWedges", "C[C@H]1CC[C@@H](O)CC1"),
    (
        "Paclitaxel",
        "CC1=C2[C@@]([C@]([C@H]([C@@H]3[C@]4([C@H](OC4)C[C@@H]([C@]3(C(=O)[C@@H]2OC(=O)C)C)O)OC(=O)C)OC(=O)c5ccccc5)(C[C@@H]1OC(=O)[C@H](O)[C@@H](NC(=O)c6ccccc6)c7ccccc7)O)(C)C",
    ),
];

/// Expected canonical style sheet IDs and fixed bond lengths (pt).
const EXPECTED_STYLES: &[(&str, f64)] = &[
    ("acs_journal_14_4pt", 14.4),
    ("rsc_journal_12_2pt", 12.2),
    ("wiley_angewandte", 14.4),
    ("nature_research", 10.8),
    ("slide_16_9_hd", 24.0),
];

fn build_rtl_ltr_superatom_scene(style: &JournalStyle) -> SceneGraph {
    let mut g = SceneGraph::new(&style.id);
    let mut a1 = SceneAtom::new(AtomId(1), "O", -14.4, 0.0);
    a1.implicit_h = 1;
    let a2 = SceneAtom::new(AtomId(2), "C", 0.0, 0.0);
    let a3 = SceneAtom::new(AtomId(3), "C", 14.4, 0.0);
    let mut a4 = SceneAtom::new(AtomId(4), "O", 28.8, 0.0);
    a4.implicit_h = 1;
    let a5 = SceneAtom::new(AtomId(5), "*", -14.4, 14.4);
    let a6 = SceneAtom::new(AtomId(6), "*", 28.8, 14.4);
    let a7 = SceneAtom::new(AtomId(7), "C", 0.0, 14.4);
    let a8 = SceneAtom::new(AtomId(8), "C", 14.4, 14.4);
    g.atoms.extend([a1, a2, a3, a4, a5, a6, a7, a8]);

    let b1 = SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Single);
    let b2 = SceneBond::new(BondId(2), AtomId(2), AtomId(3), BondOrder::Double);
    let b3 = SceneBond::new(BondId(3), AtomId(3), AtomId(4), BondOrder::Single);
    let mut b4 = SceneBond::new(BondId(4), AtomId(7), AtomId(5), BondOrder::Single);
    b4.stereo = BondStereo::SolidWedge;
    let mut b5 = SceneBond::new(BondId(5), AtomId(8), AtomId(6), BondOrder::Single);
    b5.stereo = BondStereo::HashedWedge;
    let b6 = SceneBond::new(BondId(6), AtomId(2), AtomId(8), BondOrder::Single);
    let mut b7 = SceneBond::new(BondId(7), AtomId(3), AtomId(7), BondOrder::Single);
    b7.stereo = BondStereo::FrontUndercut;
    g.bonds.extend([b1, b2, b3, b4, b5, b6, b7]);

    let dummy_sub = |base: u64| SuperatomSubgraph {
        atoms: vec![SceneAtom::new(AtomId(base), "C", 0.0, 0.0)],
        bonds: vec![],
        internal_attachment_atom: AtomId(base),
    };
    g.superatoms.push(SuperatomGroup {
        id: SuperatomId(1),
        attachment_atom: AtomId(5),
        display_formula: "NHBoc".to_owned(),
        collapsed: true,
        auto_rtl: true,
        internal_subgraph: dummy_sub(100),
    });
    g.superatoms.push(SuperatomGroup {
        id: SuperatomId(2),
        attachment_atom: AtomId(6),
        display_formula: "CO2Me".to_owned(),
        collapsed: true,
        auto_rtl: true,
        internal_subgraph: dummy_sub(200),
    });
    g
}

#[allow(clippy::too_many_arguments)]
fn verify_rendered_bundle(
    label: &str,
    scene: &SceneGraph,
    style: &JournalStyle,
    fonts: &mut FontRegistry,
    assertions: &mut usize,
    failures: &mut Vec<String>,
    max_preview_bytes: &mut usize,
    total_overlaps: &mut usize,
) -> Result<RenderedBundle, OracleError> {
    let bundle = render_bundle(scene, style, fonts)?;

    // 1. Zero bond/label ink overlaps.
    let overlaps = bundle.display_scene.count_bond_label_overlaps();
    *total_overlaps += overlaps;
    if overlaps != 0 {
        failures.push(format!("{label}: {overlaps} bond/label ink overlap(s) detected"));
    }
    *assertions += 1;

    // Canonical SceneGraph baseline from scene_json.
    let canonical_scene: SceneGraph = serde_json::from_slice(&bundle.scene_json)?;

    // 2. Strict %PDF-1.4 header + embedded SceneIR round-trip.
    if !bundle.pdf_1_4.starts_with(b"%PDF-1.4") {
        failures.push(format!("{label}: PDF header is not %PDF-1.4"));
    }
    *assertions += 1;

    match extract_scene_from_pdf(&bundle.pdf_1_4)? {
        Some(recovered) if recovered == canonical_scene => {}
        Some(_) => failures.push(format!("{label}: PDF SceneIR round-trip mismatch")),
        None => failures.push(format!("{label}: PDF missing embedded SceneIR metadata")),
    }
    *assertions += 1;

    // 3. Standalone SVG explicit `pt` dimensions + `<metadata>` round-trip + `< 30 KB` preview.svg.
    let svg_text = std::str::from_utf8(&bundle.svg)
        .map_err(|e| OracleError::Schema(format!("{label}: non-UTF-8 SVG: {e}")))?;
    if !svg_text.contains("pt\" height=\"") || !svg_text.contains("viewBox=\"0 0 ") {
        failures.push(format!("{label}: SVG missing explicit pt dimensions or viewBox"));
    }
    *assertions += 1;

    match extract_scene_from_svg(svg_text)? {
        Some(recovered) if recovered == canonical_scene => {}
        Some(_) => failures.push(format!("{label}: SVG SceneIR round-trip mismatch")),
        None => failures.push(format!("{label}: SVG missing embedded SceneIR metadata")),
    }
    *assertions += 1;

    let preview_svg = render_preview_svg(scene, style, fonts)?;
    *max_preview_bytes = (*max_preview_bytes).max(preview_svg.len());
    if !preview_svg.contains("<svg") || preview_svg.len() >= MAX_PREVIEW_SVG_BYTES {
        failures.push(format!(
            "{label}: preview.svg invalid or >= {MAX_PREVIEW_SVG_BYTES} B ({} B)",
            preview_svg.len()
        ));
    }
    *assertions += 1;

    // Editable `<text>` SVG rendering check.
    let editable_display = compile_scene(scene, style, fonts, LayoutOptions::default())?;
    let editable_svg = render_svg(
        &editable_display,
        scene,
        &SvgOptions {
            outline_glyphs: false,
            embed_scene_metadata: true,
            background_white: false,
        },
    )?;
    if !editable_display.glyph_runs.is_empty() && !editable_svg.contains("<text ") {
        failures.push(format!("{label}: editable SVG missing <text> runs"));
    }
    *assertions += 1;

    // 4. 600-DPI PNG `pHYs = (23622, 23622, 1)` + zstd `iTXt` (`BioForHumanityChemScene`) round-trip.
    match read_png_phys_dpi(&bundle.png_600dpi)? {
        Some((x, y, unit))
            if x == DPI_600_PIXELS_PER_METER && y == DPI_600_PIXELS_PER_METER && unit == 1 => {}
        other => failures.push(format!("{label}: PNG pHYs {other:?} != (23622, 23622, 1)")),
    }
    *assertions += 1;

    match extract_scene_from_png(&bundle.png_600dpi)? {
        Some(recovered) if recovered == canonical_scene => {}
        Some(_) => failures.push(format!("{label}: PNG iTXt SceneIR round-trip mismatch")),
        None => failures.push(format!("{label}: PNG missing BioForHumanityChemScene iTXt")),
    }
    *assertions += 1;

    // 5. BSDS binary wire encode/decode round-trip + rstar spatial hit index.
    let bsds = encode_bsds_binary(&bundle.display_scene);
    match decode_bsds_binary(&bsds) {
        Ok(decoded) => {
            if decoded.lines != bundle.display_scene.lines
                || decoded.polygons != bundle.display_scene.polygons
                || decoded.glyph_runs != bundle.display_scene.glyph_runs
                || decoded.hit_entries != bundle.display_scene.hit_entries
            {
                failures.push(format!("{label}: BSDS binary round-trip mismatch"));
            }
        }
        Err(e) => failures.push(format!("{label}: BSDS decode error: {e}")),
    }
    *assertions += 1;

    let rtree = bundle.display_scene.build_spatial_index();
    if rtree.is_empty() {
        failures.push(format!("{label}: spatial hit index unexpectedly empty"));
    }
    *assertions += 1;

    Ok(bundle)
}

fn verify_clipboard_integration(
    bundle: &RenderedBundle,
    assertions: &mut usize,
    failures: &mut Vec<String>,
) {
    let payload = ClipboardPayload {
        scene_json: bundle.scene_json.clone(),
        pdf_1_4: bundle.pdf_1_4.clone(),
        svg: bundle.svg.clone(),
        png_600dpi: bundle.png_600dpi.clone(),
        emf_plus_dual: None,
    };

    if let Err(e) = payload.validate() {
        failures.push(format!("clipboard payload validation failed: {e}"));
    }
    *assertions += 1;

    // Exact UTI & MIME orderings across UniversalMac vs MsOfficeSvgFirst.
    let mac_univ = CopyProfile::UniversalMac.macos_uti_order();
    let mac_office = CopyProfile::MsOfficeSvgFirst.macos_uti_order();
    if mac_univ != [UTI_SCENE, UTI_PDF, UTI_SVG, UTI_PNG] {
        failures.push(format!("UniversalMac UTI order mismatch: {mac_univ:?}"));
    }
    if mac_office != [UTI_SCENE, UTI_SVG, UTI_PDF, UTI_PNG] {
        failures.push(format!("MsOfficeSvgFirst UTI order mismatch: {mac_office:?}"));
    }
    *assertions += 2;

    for list in [mac_univ, mac_office] {
        if list.contains(&UTI_TIFF_FORBIDDEN)
            || list.contains(&UTI_PLAIN_TEXT)
            || list.iter().any(|u| u.to_ascii_lowercase().contains("cdx"))
        {
            failures.push(format!("forbidden UTI (TIFF/plain-text/CDX) in {list:?}"));
        }
        *assertions += 1;
    }

    let lin_univ = CopyProfile::UniversalMac.linux_mime_order();
    let lin_office = CopyProfile::MsOfficeSvgFirst.linux_mime_order();
    if lin_univ != [MIME_SCENE, MIME_PDF, MIME_SVG, MIME_PNG]
        || lin_office != [MIME_SCENE, MIME_SVG, MIME_PDF, MIME_PNG]
        || lin_univ.contains(&MIME_PLAIN_TEXT)
        || lin_office.contains(&MIME_PLAIN_TEXT)
    {
        failures.push("Linux MIME order violation or plain-text leaked on vector copy".into());
    }
    *assertions += 2;

    // Cross-platform EMF GDICOMMENT SceneIR encoding round-trip.
    let gdi = encode_gdicomment_payload(&payload.scene_json);
    if decode_gdicomment_payload(&gdi).as_deref() != Some(payload.scene_json.as_slice()) {
        failures.push("EMF GDICOMMENT SceneIR round-trip mismatch".into());
    }
    *assertions += 1;

    // Live isolated macOS NSPasteboard verification (never modifies user general pasteboard).
    #[cfg(target_os = "macos")]
    {
        let pb = MacPasteboard::new_unique();
        match pb.write_vector(payload.clone(), CopyProfile::UniversalMac) {
            Ok(stats) => {
                if stats.delivery_count() != 0 {
                    failures.push(format!(
                        "UniversalMac eager delivery count {} != 0",
                        stats.delivery_count()
                    ));
                }
                let types = pb.declared_types();
                if types != vec![UTI_SCENE, UTI_PDF, UTI_SVG, UTI_PNG] {
                    failures.push(format!("NSPasteboard UniversalMac types mismatch: {types:?}"));
                }
                if pb.read_type(UTI_PDF).as_deref() != Some(payload.pdf_1_4.as_slice())
                    || stats.delivery_count() != 1
                {
                    failures.push("NSPasteboard UniversalMac lazy PDF read failed".into());
                }
                if pb.read_smart_paste().ok()
                    != Some(ClipboardReadResult::SceneJson(payload.scene_json.clone()))
                {
                    failures.push("NSPasteboard Smart Paste failed to prefer SceneJson".into());
                }
            }
            Err(e) => failures.push(format!("NSPasteboard UniversalMac write failed: {e}")),
        }
        *assertions += 4;

        match pb.write_vector(payload.clone(), CopyProfile::MsOfficeSvgFirst) {
            Ok(stats) => {
                if stats.delivery_count() != 0 {
                    failures.push(format!(
                        "MsOfficeSvgFirst eager delivery count {} != 0",
                        stats.delivery_count()
                    ));
                }
                let types = pb.declared_types();
                if types != vec![UTI_SCENE, UTI_SVG, UTI_PDF, UTI_PNG] {
                    failures.push(format!(
                        "NSPasteboard MsOfficeSvgFirst types mismatch: {types:?}"
                    ));
                }
                if pb.read_type(UTI_SVG).as_deref() != Some(payload.svg.as_slice())
                    || stats.delivery_count() != 1
                {
                    failures.push("NSPasteboard MsOfficeSvgFirst lazy SVG read failed".into());
                }
            }
            Err(e) => failures.push(format!("NSPasteboard MsOfficeSvgFirst write failed: {e}")),
        }
        *assertions += 3;
    }
}

/// Run the full V7 layout, rendering, metadata round-trip, BSDS wire, and clipboard suite.
///
/// # Errors
/// Returns [`OracleError`] if `styles/`, `libchem_rdkit`, or rendering fails catastrophically.
#[allow(clippy::too_many_lines)]
pub fn run_v7_layout_render(repo_root: &Path) -> Result<SuiteReport, OracleError> {
    let mut assertions = 0usize;
    let mut failures: Vec<String> = Vec::new();
    let mut max_bond_len_err_pt = 0.0_f64;
    let mut max_preview_bytes = 0usize;
    let mut total_overlaps = 0usize;

    // 1. Verify bundled permissive fonts & absence of forbidden LPPL TeX Gyre / Heros fonts.
    let mut fonts = FontRegistry::new();
    for face in [
        FontFace::Arimo,
        FontFace::Inter,
        FontFace::LiberationSans,
        FontFace::StixTwoText,
        FontFace::StixTwoMath,
        FontFace::JetBrainsMono,
    ] {
        if !fonts.has_face(face) {
            failures.push(format!("missing bundled permissive font: {face:?}"));
        }
        assertions += 1;
    }
    for name in fonts.family_names() {
        let lower = name.to_ascii_lowercase();
        if lower.contains("heros") || lower.contains("gyre") {
            failures.push(format!("forbidden LPPL font loaded: {name}"));
        }
        assertions += 1;
    }

    // 2. Load and validate all 5 canonical `styles/*.toml`.
    let styles = load_styles_dir(&repo_root.join("config/styles"))
        .map_err(|e| OracleError::Schema(format!("load styles/*.toml failed: {e}")))?;
    if styles.len() != EXPECTED_STYLES.len() {
        failures.push(format!(
            "expected {} canonical styles, found {}",
            EXPECTED_STYLES.len(),
            styles.len()
        ));
    }
    assertions += 1;

    for &(style_id, expected_bond_pt) in EXPECTED_STYLES {
        match styles.get(style_id) {
            Some(st) => {
                if !((st.geometry.fixed_bond_length_pt - expected_bond_pt).abs() < 1e-9) {
                    failures.push(format!(
                        "style {style_id} fixed_bond_length_pt={} != {expected_bond_pt}",
                        st.geometry.fixed_bond_length_pt
                    ));
                }
            }
            None => failures.push(format!("missing canonical style: {style_id}")),
        }
        assertions += 1;
    }

    let acs_style = styles
        .get("acs_journal_14_4pt")
        .ok_or_else(|| OracleError::Schema("missing acs_journal_14_4pt style".into()))?;

    // 3. Test canonical RDKit molecules in ACS Journal 14.4 pt.
    let bridge = RdkitBridge::discover()?;
    let mut clipboard_bundle: Option<RenderedBundle> = None;

    for &(name, smiles) in V7_CANONICAL_MOLECULES {
        let mol = bridge.from_smiles(smiles)?;
        let scene = scene_from_molecule_2d(&mol, acs_style);
        let median_len = median_bond_length_pt(&scene)
            .ok_or_else(|| OracleError::Schema(format!("{name}: no bonds in scene")))?;
        let err_pt = (median_len - acs_style.geometry.fixed_bond_length_pt).abs();
        update_max_err(&mut max_bond_len_err_pt, err_pt);
        if !(err_pt < 0.01) {
            failures.push(format!(
                "{name} (ACS 14.4pt): median bond length {median_len:.4} pt err {err_pt:.4} >= 0.01 pt"
            ));
        }
        assertions += 1;

        let bundle = verify_rendered_bundle(
            &format!("ACS/{name}"),
            &scene,
            acs_style,
            &mut fonts,
            &mut assertions,
            &mut failures,
            &mut max_preview_bytes,
            &mut total_overlaps,
        )?;
        if name == "S_Ibuprofen" {
            clipboard_bundle = Some(bundle);
        }
    }

    // 4. Test Aspirin across all 5 canonical journal/slide styles.
    let aspirin_mol = bridge.from_smiles("CC(=O)Oc1ccccc1C(=O)O")?;
    for &(style_id, expected_bond_pt) in EXPECTED_STYLES {
        if let Some(style) = styles.get(style_id) {
            let scene = scene_from_molecule_2d(&aspirin_mol, style);
            let median_len = median_bond_length_pt(&scene)
                .ok_or_else(|| OracleError::Schema(format!("{style_id}/Aspirin: no bonds")))?;
            let err_pt = (median_len - expected_bond_pt).abs();
            update_max_err(&mut max_bond_len_err_pt, err_pt);
            if !(err_pt < 0.01) {
                failures.push(format!(
                    "{style_id}/Aspirin: median bond length {median_len:.4} pt != {expected_bond_pt} pt"
                ));
            }
            assertions += 1;

            verify_rendered_bundle(
                &format!("{style_id}/Aspirin"),
                &scene,
                style,
                &mut fonts,
                &mut assertions,
                &mut failures,
                &mut max_preview_bytes,
                &mut total_overlaps,
            )?;
        }
    }

    // 5. RTL/LTR superatoms (`HO–`, `–OH`, `BocHN–`, `–CO2Me`), wedges & crossing halo.
    for &(ltr, rtl) in &[
        ("OH", "HO"),
        ("NHBoc", "BocHN"),
        ("CO2Me", "MeO2C"),
        ("NH2", "H2N"),
        ("NO2", "O2N"),
        ("CH2OH", "HOH2C"),
    ] {
        let got = invert_formula_rtl(ltr);
        if got != rtl {
            failures.push(format!("invert_formula_rtl({ltr}) = {got} != {rtl}"));
        }
        assertions += 1;
    }

    let superatom_scene = build_rtl_ltr_superatom_scene(acs_style);
    let superatom_bundle = verify_rendered_bundle(
        "ACS/RTL_LTR_Superatoms_Wedges",
        &superatom_scene,
        acs_style,
        &mut fonts,
        &mut assertions,
        &mut failures,
        &mut max_preview_bytes,
        &mut total_overlaps,
    )?;

    if superatom_bundle.display_scene.polygons.len() != 1 {
        failures.push(format!(
            "RTL/LTR superatom scene expected 1 solid wedge polygon, got {}",
            superatom_bundle.display_scene.polygons.len()
        ));
    }
    if superatom_bundle.display_scene.glyph_outlines.len() < 8 {
        failures.push(format!(
            "RTL/LTR superatom scene expected >= 8 glyph outlines, got {}",
            superatom_bundle.display_scene.glyph_outlines.len()
        ));
    }
    let joined_runs: String = superatom_bundle
        .display_scene
        .glyph_runs
        .iter()
        .map(|r| r.text.as_str())
        .collect::<Vec<_>>()
        .join("|");
    for expected_token in ["HO", "OH", "BocHN", "CO", "Me"] {
        if !joined_runs.contains(expected_token) {
            failures.push(format!(
                "RTL/LTR superatom rendered text missing `{expected_token}`: got `{joined_runs}`"
            ));
        }
        assertions += 1;
    }
    assertions += 2;

    // 6. `chem-clipboard` UniversalMac & MsOfficeSvgFirst integration with real RenderedBundle.
    if let Some(ref bundle) = clipboard_bundle {
        verify_clipboard_integration(bundle, &mut assertions, &mut failures);
    } else {
        failures.push("internal error: missing clipboard bundle".into());
    }

    let mut metrics = BTreeMap::new();
    metrics.insert("molecules_acs".into(), V7_CANONICAL_MOLECULES.len().to_string());
    metrics.insert("styles_verified".into(), EXPECTED_STYLES.len().to_string());
    metrics.insert("max_bond_len_err_pt".into(), format!("{max_bond_len_err_pt:.6}"));
    metrics.insert("bond_label_overlaps".into(), total_overlaps.to_string());
    metrics.insert("max_preview_svg_bytes".into(), max_preview_bytes.to_string());

    Ok(SuiteReport {
        suite: "V7_layout_render".into(),
        passed: failures.is_empty(),
        assertions,
        failures,
        metrics,
    })
}

/// Export untouched 600-DPI PNGs rendered directly by `chem_render::render_png_600dpi`
/// in ACS Journal 14.4 pt for visual verification figures.
///
/// # Errors
/// Returns [`OracleError`] on font/style/RDKit/render/filesystem failure.
pub fn export_acs_molecule_pngs(repo_root: &Path, out_dir: &Path) -> Result<(), OracleError> {
    std::fs::create_dir_all(out_dir).map_err(|e| OracleError::Io {
        path: out_dir.to_path_buf(),
        source: e,
    })?;
    let styles = load_styles_dir(&repo_root.join("config/styles"))
        .map_err(|e| OracleError::Schema(format!("load styles/*.toml failed: {e}")))?;
    let acs_style = styles
        .get("acs_journal_14_4pt")
        .ok_or_else(|| OracleError::Schema("missing acs_journal_14_4pt".into()))?;
    let bridge = RdkitBridge::discover()?;
    let mut fonts = FontRegistry::new();

    for &(name, smiles) in &[
        ("aspirin", "CC(=O)Oc1ccccc1C(=O)O"),
        ("s_ibuprofen", "CC(C)Cc1ccc([C@@H](C)C(=O)O)cc1"),
        ("caffeine", "Cn1cnc2c1c(=O)n(C)c(=O)n2C"),
        (
            "paclitaxel",
            "CC1=C2[C@@]([C@]([C@H]([C@@H]3[C@]4([C@H](OC4)C[C@@H]([C@]3(C(=O)[C@@H]2OC(=O)C)C)O)OC(=O)C)OC(=O)c5ccccc5)(C[C@@H]1OC(=O)[C@H](O)[C@@H](NC(=O)c6ccccc6)c7ccccc7)O)(C)C",
        ),
    ] {
        let mol = bridge.from_smiles(smiles)?;
        let scene = scene_from_molecule_2d(&mol, acs_style);
        let bundle = render_bundle(&scene, acs_style, &mut fonts)?;
        let png_path = out_dir.join(format!("chem_render_{name}_600dpi.png"));
        std::fs::write(&png_path, &bundle.png_600dpi).map_err(|e| OracleError::Io {
            path: png_path,
            source: e,
        })?;
    }

    // Also export the RTL/LTR superatom & wedge/crossing showcase.
    let superatom_scene = build_rtl_ltr_superatom_scene(acs_style);
    let superatom_bundle = render_bundle(&superatom_scene, acs_style, &mut fonts)?;
    let sa_path = out_dir.join("chem_render_rtl_superatoms_600dpi.png");
    std::fs::write(&sa_path, &superatom_bundle.png_600dpi).map_err(|e| OracleError::Io {
        path: sa_path,
        source: e,
    })?;

    Ok(())
}
