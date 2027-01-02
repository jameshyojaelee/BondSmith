//! Integration verification suite for SI OOXML, audit, and WYSIWYG export:
//! (a) Track-Changes-safe in-place OOXML `.docx` patching + embedded PNG/SVG media + PI-edit diffing
//! (b) Reviewer #2 pre-submission integrity auditor (100% hard-blocker recall & 0% false positives
//!     on `-CF3`, Boc rotamer, and dilute `CDCl3` controls + physics advisories & overrides)
//! (c) Overleaf `compounds.sty` deterministic renumbering diff
//! (d) WYSIWYG multi-inset 1D, docked external 1D-on-2D projections, stamped assigned structures,
//!     and strict DOI-only (`ADV-2`/`ADV-3`) SI PDF link validation
//! (e) 30-compound full Supporting Information PDF 1.4 compile `< 10.0 s` benchmark

use std::collections::BTreeMap;
use std::path::PathBuf;
use std::time::Instant;

use chem_layout::FontRegistry;
use chem_model::si_docx::{
    CompoundExperimentalEntry, DocxBlockPatchOutcome, DocxCompoundPatch, DocxEmbeddedFigure,
    DocxMediaFormat, ExperimentalDocxJournal, ExperimentalDocxOptions, ExperimentalDocxSpec,
    HrmsSpec, Nmr1DSpec, NmrPeakSpec, generate_experimental_docx_with_options, patch_docx_in_place,
    read_docx_archive_parts, write_docx_archive_parts,
};
use chem_model::{
    AssignmentLink, AssignmentProvenance, AtomId, BondId, BondOrder, BondStereo, ChemTargetId,
    DEFAULT_STYLE_ID, JournalStyle, SceneAtom, SceneBond, SceneGraph, SpectralTargetId,
    SuperatomGroup, SuperatomId, SuperatomSubgraph, load_styles_dir, sha256_hex,
};
use chem_render::audit::{
    AdvisoryOverride, AuditCompoundInput, AuditMultiplet, AuditSpectrumInput, CoupledMultipletPair,
    HardBlockerKind, PhysicsAdvisoryKind, QnmrAcquisitionClaim, StudyAuditInput,
    masked_spectral_cosine, run_pre_submission_audit,
};
use chem_render::chemfig::{LatexCompoundMacro, generate_overleaf_compounds_sty};
use chem_render::si_pdf::{
    SiCompoundEntry, SiJournalPreset, SiPdfOptions, SupportingInfoDocument,
    compile_supporting_info_pdf_with_options, validate_si_doi_url,
};
use chem_render::spectrum::{
    SpectrumExportSpec, SpectrumInsetSpec, SpectrumIntegralMark, SpectrumOverlayExportTrace,
    SpectrumPeakMark, SpectrumPlateStamp, SpectrumStackExportMode, render_spectrum_plate_pdf,
    render_spectrum_plate_svg,
};
use chem_render::spectrum2d::{
    ContourLevelPlot, CrossPeakLabel, Spectrum2DExperiment, Spectrum2DExportSpec,
    render_spectrum_2d_plate_pdf, render_spectrum_2d_plate_svg, skyline_projections_from_matrix,
};
use resvg::usvg::roxmltree;
use uuid::Uuid;

fn acs_style() -> JournalStyle {
    let root = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../..");
    load_styles_dir(&root.join("config/styles")).expect("load styles")["acs_journal_14_4pt"].clone()
}

fn build_assigned_aryl_scene(substituent: &str, with_assignments: bool) -> SceneGraph {
    let mut g = SceneGraph::new(DEFAULT_STYLE_ID);
    let ring = [
        (0.0, 0.0),
        (12.47, 7.2),
        (24.94, 0.0),
        (24.94, -14.4),
        (12.47, -21.6),
        (0.0, -14.4),
    ];
    for (i, &(x, y)) in ring.iter().enumerate() {
        let mut atom = SceneAtom::new(AtomId((i + 1) as u64), "C", x, y);
        atom.implicit_h = if i == 0 || i == 3 { 0 } else { 1 };
        if with_assignments {
            atom.atom_number = Some((i + 1).to_string());
        }
        g.atoms.push(atom);
    }
    let mut c7 = SceneAtom::new(AtomId(7), "C", -12.47, 7.2);
    c7.implicit_h = 1;
    if with_assignments {
        c7.cip = Some("R".to_owned());
        c7.atom_number = Some("7".to_owned());
    }
    let mut o8 = SceneAtom::new(AtomId(8), "O", -12.47, 21.6);
    o8.implicit_h = 1;
    let mut c9 = SceneAtom::new(AtomId(9), "C", -24.94, 0.0);
    c9.implicit_h = 3;
    let sub10 = SceneAtom::new(AtomId(10), substituent, 37.41, -21.6);
    g.atoms.extend([c7, o8, c9, sub10]);

    let ring_bonds = [
        (1, 2, BondOrder::Double),
        (2, 3, BondOrder::Single),
        (3, 4, BondOrder::Double),
        (4, 5, BondOrder::Single),
        (5, 6, BondOrder::Double),
        (6, 1, BondOrder::Single),
        (1, 7, BondOrder::Single),
        (7, 9, BondOrder::Single),
        (4, 10, BondOrder::Single),
    ];
    for (idx, &(a, b, order)) in ring_bonds.iter().enumerate() {
        g.bonds
            .push(SceneBond::new(BondId((idx + 1) as u64), AtomId(a), AtomId(b), order));
    }
    let mut wedge = SceneBond::new(BondId(10), AtomId(7), AtomId(8), BondOrder::Single);
    wedge.stereo = BondStereo::SolidWedge;
    g.bonds.push(wedge);
    g
}

fn synthetic_lorentzian_spectrum(
    ppm_min: f64,
    ppm_max: f64,
    n_points: usize,
    lines: &[(f64, f64, f64)], // (center_ppm, hwhm_ppm, amplitude)
) -> (Vec<f64>, Vec<f64>) {
    let mut ppm_axis = Vec::with_capacity(n_points);
    let mut intensity = Vec::with_capacity(n_points);
    for i in 0..n_points {
        let p = ppm_max - (ppm_max - ppm_min) * (i as f64) / ((n_points - 1) as f64);
        let mut y = 0.0_f64;
        for &(x0, gamma, amp) in lines {
            y += amp * (gamma * gamma) / ((p - x0).powi(2) + gamma * gamma);
        }
        ppm_axis.push(p);
        intensity.push(y);
    }
    (ppm_axis, intensity)
}

fn unzip_docx(bytes: &[u8]) -> BTreeMap<String, Vec<u8>> {
    read_docx_archive_parts(bytes).expect("valid DOCX ZIP")
}

fn repack_docx(parts: &BTreeMap<String, Vec<u8>>) -> Vec<u8> {
    write_docx_archive_parts(parts).expect("repack DOCX ZIP")
}

fn sample_docx_entry(label: &str, name: &str, yield_line: &str, shift: f64) -> CompoundExperimentalEntry {
    let mut e = CompoundExperimentalEntry::new(label, name);
    e.formula = Some("C13H12O".to_owned());
    e.procedure = Some("Synthesized via Pd-catalyzed Suzuki coupling in THF/H2O.".to_owned());
    e.appearance_and_yield = Some(yield_line.to_owned());
    e.nmr_1h = Some(Nmr1DSpec {
        frequency_mhz: 500.0,
        solvent: "CDCl3".to_owned(),
        proton_decoupled: false,
        peaks: vec![NmrPeakSpec {
            shift_ppm: shift,
            shift_range_ppm: None,
            multiplicity: Some("d".to_owned()),
            j_hz: vec![8.5],
            integral: Some(2.0),
            assignment: Some("H-2".to_owned()),
        }],
        raw_text: None,
    });
    e.hrms = Some(HrmsSpec {
        method: "ESI-TOF".to_owned(),
        formula: "C13H13O".to_owned(),
        adduct: "[M + H]+".to_owned(),
        calculated_mz: 185.0961,
        found_mz: 185.0958,
    });
    e
}

// =================================================================================================
// (a) Golden `.docx` Track-Changes, Comments, Media & PI-Edit Safe In-Place Patching
// =================================================================================================

#[test]
fn a_golden_docx_with_track_changes_comments_and_pi_edits_patches_safely_in_place() {
    let spec = ExperimentalDocxSpec {
        title: "Supporting Information — Suzuki Scope".to_owned(),
        subtitle: Some("Manuscript Draft v3".to_owned()),
        general_methods: Some("All reactions were performed under dry argon.".to_owned()),
        journal: ExperimentalDocxJournal::JacsAcs,
        compounds: vec![
            sample_docx_entry("4a", "4-Methoxy-1,1'-biphenyl", "White solid (165 mg, 90%)", 7.54),
            sample_docx_entry("4b", "4-Fluoro-1,1'-biphenyl", "Colorless crystals (152 mg, 88%)", 7.49),
            sample_docx_entry("4c", "4-Cyano-1,1'-biphenyl", "Off-white needles (160 mg, 89%)", 7.72),
        ],
        include_hrms_summary_table: true,
    };
    let png_v1 = b"\x89PNG\r\n\x1a\nstructure_cmpd_001_v1".to_vec();
    let svg_v1 = b"<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"240pt\" height=\"120pt\"/>".to_vec();
    let options = ExperimentalDocxOptions {
        compound_ids: vec![
            "cmpd_001".to_owned(),
            "cmpd_002".to_owned(),
            "cmpd_003".to_owned(),
        ],
        figures: vec![
            DocxEmbeddedFigure::new(
                "cmpd_001",
                "structure",
                DocxMediaFormat::Png,
                png_v1.clone(),
                140.0,
                90.0,
            ),
            DocxEmbeddedFigure::new(
                "cmpd_001",
                "nmr_1h",
                DocxMediaFormat::Svg,
                svg_v1.clone(),
                420.0,
                180.0,
            ),
        ],
    };

    let initial_docx =
        generate_experimental_docx_with_options(&spec, &options).expect("initial golden docx");
    let mut golden_parts = unzip_docx(&initial_docx);

    // 1. Co-author adds `word/comments.xml` + inline comment anchors + `<w:ins>`/`<w:del>` revisions.
    let comments_xml = concat!(
        "<?xml version=\"1.0\" encoding=\"UTF-8\" standalone=\"yes\"?>\n",
        "<w:comments xmlns:w=\"http://schemas.openxmlformats.org/wordprocessingml/2006/main\">",
        "<w:comment w:id=\"12\" w:author=\"Prof. PI\" w:date=\"2026-04-01T14:30:00Z\">",
        "<w:p><w:r><w:t>Double-check recrystallization yield on 4b before submission.</w:t></w:r></w:p>",
        "</w:comment></w:comments>\n",
    );
    golden_parts.insert(
        "word/comments.xml".to_owned(),
        comments_xml.as_bytes().to_vec(),
    );

    let mut doc_xml = String::from_utf8(golden_parts["word/document.xml"].clone()).unwrap();
    let untouched_coauthor_prose = concat!(
        "<w:p>",
        "<w:commentRangeStart w:id=\"12\"/>",
        "<w:r><w:t>Co-author discussion paragraph: Pd2(dba)3 loading was lowered from </w:t></w:r>",
        "<w:del w:id=\"51\" w:author=\"Dr. Coauthor\" w:date=\"2026-04-01T10:00:00Z\"><w:r><w:delText>5.0 mol%</w:delText></w:r></w:del>",
        "<w:ins w:id=\"52\" w:author=\"Dr. Coauthor\" w:date=\"2026-04-01T10:00:00Z\"><w:r><w:t>1.0 mol%</w:t></w:r></w:ins>",
        "<w:commentRangeEnd w:id=\"12\"/><w:r><w:commentReference w:id=\"12\"/></w:r>",
        "</w:p>\n",
    );
    let sect_pos = doc_xml.find("<w:sectPr").expect("sectPr");
    doc_xml.insert_str(sect_pos, untouched_coauthor_prose);

    // 2. PI edits text directly inside `bs_exp_cmpd_002` (without Track Changes), changing its
    //    SHA-256 relative to `customXml/bondsmith_manifest.xml`!
    assert!(doc_xml.contains("Colorless crystals (152 mg, 88%)"));
    doc_xml = doc_xml.replace(
        "Colorless crystals (152 mg, 88%)",
        "Colorless prisms, recrystallized twice from pentane (149 mg, 86%)",
    );

    // 3. Co-author also left an inline `<w:ins>` Track Change inside `bs_exp_cmpd_003`!
    doc_xml = doc_xml.replace(
        "Off-white needles (160 mg, 89%)",
        "Off-white needles</w:t></w:r><w:ins w:id=\"53\" w:author=\"Dr. Coauthor\" w:date=\"2026-04-01T11:00:00Z\"><w:r><w:t xml:space=\"preserve\"> after sublimation</w:t></w:r></w:ins><w:r><w:t xml:space=\"preserve\"> (160 mg, 89%)",
    );
    golden_parts.insert("word/document.xml".to_owned(), doc_xml.into_bytes());
    let golden_docx = repack_docx(&golden_parts);

    // Apply `patch_docx_in_place` across untouched cmpd_001 (+ updated PNG), PI-edited cmpd_002,
    // revision-bearing cmpd_003, and newly added cmpd_004!
    let png_v2 = b"\x89PNG\r\n\x1a\nstructure_cmpd_001_v2_renumbered_5a".to_vec();
    let mut patch_1 = DocxCompoundPatch::new(
        "cmpd_001",
        sample_docx_entry("5a", "4-Methoxy-1,1'-biphenyl", "White solid (168 mg, 91%)", 7.55),
    );
    patch_1.figures.push(DocxEmbeddedFigure::new(
        "cmpd_001",
        "structure",
        DocxMediaFormat::Png,
        png_v2.clone(),
        145.0,
        92.0,
    ));
    let patch_2 = DocxCompoundPatch::new(
        "cmpd_002",
        sample_docx_entry("5b", "4-Fluoro-1,1'-biphenyl", "Colorless crystals (152 mg, 88%)", 7.50),
    );
    let patch_3 = DocxCompoundPatch::new(
        "cmpd_003",
        sample_docx_entry("5c", "4-Cyano-1,1'-biphenyl", "Off-white needles (162 mg, 90%)", 7.73),
    );
    let patch_4 = DocxCompoundPatch::new(
        "cmpd_004",
        sample_docx_entry("5d", "4-Nitro-1,1'-biphenyl", "Yellow solid (180 mg, 91%)", 8.30),
    );

    let res = patch_docx_in_place(&golden_docx, &[patch_1, patch_2, patch_3, patch_4])
        .expect("patch_docx_in_place must succeed");

    assert!(res.preserved_comments);
    assert_eq!(res.preserved_existing_revisions, 3);
    assert_eq!(res.outcomes["cmpd_001"], DocxBlockPatchOutcome::CleanReplaced);
    assert_eq!(
        res.outcomes["cmpd_002"],
        DocxBlockPatchOutcome::TrackChangesDiffEmitted
    );
    assert_eq!(
        res.outcomes["cmpd_003"],
        DocxBlockPatchOutcome::TrackChangesDiffEmitted
    );
    assert_eq!(res.outcomes["cmpd_004"], DocxBlockPatchOutcome::InsertedNew);

    let out_parts = unzip_docx(&res.docx_bytes);
    assert_eq!(out_parts["word/media/bs_cmpd_001_structure.png"], png_v2);
    assert_eq!(out_parts["word/media/bs_cmpd_001_nmr_1h.svg"], svg_v1);
    assert_eq!(
        std::str::from_utf8(&out_parts["word/comments.xml"]).unwrap(),
        comments_xml
    );

    // Every XML part in the patched `.docx` must parse as strictly valid XML 1.0 with namespaces!
    for (name, bytes) in &out_parts {
        if name.ends_with(".xml") || name.ends_with(".rels") {
            let xml = std::str::from_utf8(bytes).expect("UTF-8 XML");
            roxmltree::Document::parse(xml)
                .unwrap_or_else(|e| panic!("malformed XML in `{name}` after patching: {e}\n{xml}"));
        }
    }

    let final_doc = std::str::from_utf8(&out_parts["word/document.xml"]).unwrap();
    // 100% of untouched co-author prose, comments, and revisions survived verbatim:
    assert!(final_doc.contains(untouched_coauthor_prose.trim()));
    assert!(final_doc.contains("w:id=\"53\" w:author=\"Dr. Coauthor\""));
    assert!(final_doc.contains("after sublimation"));

    // PI's edited prose in `cmpd_002` was NEVER silently overwritten — it is preserved inside
    // native OOXML `<w:del w:author="BondSmith"><w:r><w:delText>` alongside `<w:ins w:author="BondSmith">`:
    assert!(final_doc.contains("w:author=\"BondSmith\""));
    assert!(final_doc.contains("recrystallized twice from pentane"));
    assert!(final_doc.contains("<w:delText"));
    assert!(final_doc.contains("bs_exp_cmpd_004"));
}

// =================================================================================================
// (b) Reviewer #2 Auditor: 100% Hard-Blocker Recall & 0% False Blockers on Controls
// =================================================================================================

#[test]
fn b_reviewer2_auditor_100pct_recall_and_0pct_false_blockers_on_cf3_boc_and_dilute_cdcl3() {
    // -------------------------------------------------------------------------
    // Part 1: Defective study exercising ALL 5 hard blockers -> 100% recall
    // -------------------------------------------------------------------------
    let (dup_ppm, dup_int) = synthetic_lorentzian_spectrum(
        -0.5,
        10.0,
        2048,
        &[
            (7.26, 0.004, 15.0), // CDCl3
            (7.52, 0.006, 2.0),  // Analyte doublet
            (7.50, 0.006, 2.0),
            (3.84, 0.005, 3.0),  // Analyte OMe
            (0.00, 0.004, 5.0),  // TMS
        ],
    );

    // 1. Compound A (source of FID) — valid HRMS, valid 1H
    let scene_a = build_assigned_aryl("O", false);
    let cmpd_a = AuditCompoundInput {
        compound_id: "cmpd_a".to_owned(),
        display_label: "1a".to_owned(),
        name: "4-Methoxy-alpha-methylbenzyl alcohol".to_owned(),
        formula: Some("C9H12O2".to_owned()),
        structure: scene_a,
        hrms_calcd_mz: Some(153.0910),
        hrms_found_mz: Some(153.0912),
        optical_rotation_provided: true,
        chiral_authentication_provided: true,
        disclosed_impurities: Vec::new(),
        assignments: Vec::new(),
        spectra: vec![AuditSpectrumInput {
            spectrum_id: "spec_a_1h".to_owned(),
            nucleus: "1H".to_owned(),
            spectrometer_mhz: 500.0,
            solvent: Some("CDCl3".to_owned()),
            vendor: "Bruker".to_owned(),
            raw_ref: Some("raw/10/fid".to_owned()),
            raw_sha256: sha256_hex(b"fid-a-original-bytes"),
            ppm_axis: dup_ppm.clone(),
            intensities: dup_int.clone(),
            ..AuditSpectrumInput::default()
        }],
    };

    // 2. Compound B:
    //    - Renamed/re-exported duplicate FID (DIFFERENT `raw_sha256`, same analyte spectrum!)
    //    - Fluorinated formula `C8H7F3O` MISSING mandatory `19F` NMR
    //    - Missing experimental `hrms_found_mz` (ONLY `hrms_calcd_mz` provided — must NOT pass!)
    //    - Broken `AssignmentLink` pointing to deleted `AtomId(999)` & deleted multiplet `m_ghost`
    //    - qNMR saturation violation `D1 = 1.0 s`, `AQ = 1.5 s`, `T1 = 3.0 s` (`2.5 s < 15.0 s`)
    let scene_b = build_assigned_aryl("F", false);
    let broken_link = AssignmentLink {
        id: Uuid::from_u128(0xDEAD_BEEF),
        compound_id: "cmpd_b".to_owned(),
        targets: vec![ChemTargetId::HeavyAtom {
            atom_id: AtomId(999),
        }],
        spectrum_id: "spec_b_1h".to_owned(),
        spectral_target: SpectralTargetId::Multiplet {
            multiplet_id: "m_ghost".to_owned(),
        },
        provenance: AssignmentProvenance::Manual,
        confidence: 1.0,
        interchangeable_group: None,
    };
    let cmpd_b = AuditCompoundInput {
        compound_id: "cmpd_b".to_owned(),
        display_label: "1b".to_owned(),
        name: "1-(4-Fluorophenyl)ethanol".to_owned(),
        formula: Some("C8H7F3O".to_owned()),
        structure: scene_b,
        hrms_calcd_mz: Some(191.0522),
        hrms_found_mz: None, // Missing experimental HRMS!
        optical_rotation_provided: true,
        chiral_authentication_provided: true,
        disclosed_impurities: Vec::new(),
        assignments: vec![broken_link],
        spectra: vec![AuditSpectrumInput {
            spectrum_id: "spec_b_1h".to_owned(),
            nucleus: "1H".to_owned(),
            spectrometer_mhz: 500.0,
            solvent: Some("CDCl3".to_owned()),
            vendor: "Bruker".to_owned(),
            raw_ref: Some("raw/99_renamed/fid".to_owned()),
            raw_sha256: sha256_hex(b"repackaged-different-container-header-bytes"),
            ppm_axis: dup_ppm,
            intensities: dup_int,
            qnmr_claim: Some(QnmrAcquisitionClaim {
                d1_s: 1.0,
                aq_s: 1.5,
                longest_t1_s: 3.0,
                internal_standard: Some("1,3,5-trimethoxybenzene".to_owned()),
            }),
            ..AuditSpectrumInput::default()
        }],
    };

    let bad_report = run_pre_submission_audit(&StudyAuditInput {
        study_title: "Defective Submission Test".to_owned(),
        compounds: vec![cmpd_a, cmpd_b],
        advisory_overrides: Vec::new(),
    });
    assert!(!bad_report.is_submittable);

    let blocker_kinds: Vec<HardBlockerKind> =
        bad_report.hard_blockers.iter().map(|b| b.kind).collect();
    for expected in [
        HardBlockerKind::DuplicateFid,
        HardBlockerKind::MissingOrOutOfSpecHrms,
        HardBlockerKind::MissingMandatoryHeteronucleusNmr,
        HardBlockerKind::StaleOrBrokenAssignmentLink,
        HardBlockerKind::QnmrRelaxationSaturation,
    ] {
        assert!(
            blocker_kinds.contains(&expected),
            "missed mandatory hard blocker {expected:?}; got {blocker_kinds:?}"
        );
    }

    // -------------------------------------------------------------------------
    // Part 2: Clean Negative Controls (`-CF3`, Boc rotamer, dilute `CDCl3`)
    //         -> MUST produce 0 hard blockers (`is_submittable == true`)!
    // -------------------------------------------------------------------------

    // Control 1: `-CF3` compound (`C8H7F3O`) WITH `19F` NMR, `13C{1H}` showing extra C–F quartet
    // lines (11 observed lines for 8 carbons), and valid experimental HRMS (`|Δppm| = 1.0 ppm`).
    let (cf3_1h_ppm, cf3_1h_int) = synthetic_lorentzian_spectrum(
        -0.5,
        10.0,
        2048,
        &[
            (7.26, 0.004, 250.0), // Towering dilute CDCl3 residual peak!
            (1.56, 0.005, 80.0),  // Towering H2O in CDCl3!
            (0.00, 0.004, 150.0), // Towering TMS!
            (7.61, 0.006, 0.45),  // Dilute analyte Ar-H
            (7.59, 0.006, 0.45),
            (7.01, 0.006, 0.45),
            (6.99, 0.006, 0.45),
            (3.86, 0.005, 0.70),  // Dilute analyte OMe
        ],
    );
    let cf3_13c_multiplets: Vec<AuditMultiplet> = [
        162.4, 128.1, 127.4, 126.2, 124.1, 122.9, 122.6, 122.3, 120.7, 114.2, 55.5,
    ]
    .into_iter()
    .enumerate()
    .map(|(k, ppm)| AuditMultiplet {
        id: format!("c_cf3_{k}"),
        ppm_center: ppm,
        ppm_high: ppm + 0.05,
        ppm_low: ppm - 0.05,
        n_h: None,
        multiplicity: "s".to_owned(),
        j_hz: Vec::new(),
        label: None,
    })
    .collect();

    let ctrl_cf3 = AuditCompoundInput {
        compound_id: "ctrl_cf3".to_owned(),
        display_label: "2a".to_owned(),
        name: "1-Methoxy-4-(trifluoromethyl)benzene".to_owned(),
        formula: Some("C8H7F3O".to_owned()),
        structure: SceneGraph::new(DEFAULT_STYLE_ID),
        hrms_calcd_mz: Some(177.0522),
        hrms_found_mz: Some(177.0524), // +1.13 ppm
        optical_rotation_provided: false,
        chiral_authentication_provided: false,
        disclosed_impurities: Vec::new(),
        assignments: Vec::new(),
        spectra: vec![
            AuditSpectrumInput {
                spectrum_id: "cf3_1h".to_owned(),
                nucleus: "1H".to_owned(),
                spectrometer_mhz: 500.0,
                solvent: Some("CDCl3".to_owned()),
                vendor: "Bruker".to_owned(),
                raw_ref: Some("raw/201/fid".to_owned()),
                raw_sha256: sha256_hex(b"ctrl-cf3-1h-fid"),
                ppm_axis: cf3_1h_ppm,
                intensities: cf3_1h_int,
                ..AuditSpectrumInput::default()
            },
            AuditSpectrumInput {
                spectrum_id: "cf3_13c".to_owned(),
                nucleus: "13C".to_owned(),
                spectrometer_mhz: 126.0,
                solvent: Some("CDCl3".to_owned()),
                vendor: "Bruker".to_owned(),
                raw_ref: Some("raw/202/fid".to_owned()),
                raw_sha256: sha256_hex(b"ctrl-cf3-13c-fid"),
                multiplets: cf3_13c_multiplets,
                ..AuditSpectrumInput::default()
            },
            AuditSpectrumInput {
                spectrum_id: "cf3_19f".to_owned(),
                nucleus: "19F".to_owned(),
                spectrometer_mhz: 471.0,
                solvent: Some("CDCl3".to_owned()),
                vendor: "Bruker".to_owned(),
                raw_ref: Some("raw/203/fid".to_owned()),
                raw_sha256: sha256_hex(b"ctrl-cf3-19f-fid"),
                ..AuditSpectrumInput::default()
            },
        ],
    };

    // Control 2: Boc rotamer + second dilute `CDCl3` 1H spectrum (identically towering `CHCl3`,
    // `H2O`, and `TMS` peaks, different dilute analyte peaks!) + `C-Br` bond + protic `CD3OD`
    // sub-spectrum + Fulmer trace `EtOAc` + reciprocal J pair -> 0 hard blockers, rich advisories!
    let (boc_1h_ppm, boc_1h_int) = synthetic_lorentzian_spectrum(
        -0.5,
        10.0,
        2048,
        &[
            (7.26, 0.004, 250.0), // Same towering CDCl3 peak as Control 1!
            (1.56, 0.005, 80.0),  // Same towering H2O peak as Control 1!
            (0.00, 0.004, 150.0), // Same towering TMS peak as Control 1!
            (4.32, 0.008, 0.35),  // Distinct dilute Boc-proline analyte peaks
            (3.73, 0.005, 0.60),
            (3.48, 0.008, 0.40),
            (2.21, 0.010, 0.30),
            (1.44, 0.006, 1.10),  // Boc t-Bu
            (1.41, 0.006, 0.85),  // Rotamer minor Boc t-Bu
        ],
    );
    // Verify directly that solvent-masked cosine between the two dilute CDCl3 controls is << 0.995!
    let dilute_cos =
        masked_spectral_cosine(&ctrl_cf3.spectra[0], &AuditSpectrumInput {
            ppm_axis: boc_1h_ppm.clone(),
            intensities: boc_1h_int.clone(),
            solvent: Some("CDCl3".to_owned()),
            ..AuditSpectrumInput::default()
        }, "1H")
        .expect("masked cosine");
    assert!(
        dilute_cos < 0.25,
        "solvent-masked cosine on dilute CDCl3 controls must ignore CHCl3/H2O/TMS (got {dilute_cos:.4})"
    );

    let mut boc_scene = build_assigned_aryl("Br", true);
    let boc_attach = SceneAtom::new(AtomId(20), "*", 0.0, 20.0);
    boc_scene.atoms.push(boc_attach);
    boc_scene.bonds.push(SceneBond::new(
        BondId(20),
        AtomId(6),
        AtomId(20),
        BondOrder::Single,
    ));
    boc_scene.superatoms.push(SuperatomGroup {
        id: SuperatomId(1),
        attachment_atom: AtomId(20),
        display_formula: "NHBoc".to_owned(),
        collapsed: true,
        auto_rtl: true,
        internal_subgraph: SuperatomSubgraph {
            atoms: vec![SceneAtom::new(AtomId(201), "N", 0.0, 0.0)],
            bonds: Vec::new(),
            internal_attachment_atom: AtomId(201),
        },
    });

    // 14 observed 13C peaks for 11 formula carbons (rotamer doubling!).
    let boc_13c_multiplets: Vec<AuditMultiplet> = (0..14)
        .map(|k| {
            let ppm = 28.0 + (k as f64) * 9.5;
            AuditMultiplet {
                id: format!("c_boc_{k}"),
                ppm_center: ppm,
                ppm_high: ppm + 0.05,
                ppm_low: ppm - 0.05,
                n_h: None,
                multiplicity: "s".to_owned(),
                j_hz: Vec::new(),
                label: None,
            }
        })
        .collect();

    let ctrl_boc = AuditCompoundInput {
        compound_id: "ctrl_boc".to_owned(),
        display_label: "2b".to_owned(),
        name: "tert-Butyl (R)-(4-bromo-alpha-methylbenzyl)carbamate".to_owned(),
        formula: Some("C13H18BrNO2".to_owned()),
        structure: boc_scene,
        hrms_calcd_mz: Some(300.0594),
        hrms_found_mz: Some(300.0591), // -1.00 ppm
        optical_rotation_provided: false, // triggers non-blocking AchiralEnantiomerRelativity advisory
        chiral_authentication_provided: false,
        disclosed_impurities: Vec::new(),
        assignments: Vec::new(),
        spectra: vec![
            AuditSpectrumInput {
                spectrum_id: "boc_1h_cdcl3".to_owned(),
                nucleus: "1H".to_owned(),
                spectrometer_mhz: 500.0,
                solvent: Some("CDCl3".to_owned()),
                vendor: "Bruker".to_owned(),
                raw_ref: Some("raw/301/fid".to_owned()),
                raw_sha256: sha256_hex(b"ctrl-boc-1h-fid"),
                ppm_axis: boc_1h_ppm,
                intensities: boc_1h_int,
                digital_res_hz: Some(0.20),
                multiplets: vec![AuditMultiplet {
                    id: "m_etoac_trace".to_owned(),
                    ppm_center: 4.12, // Fulmer EtOAc quartet in CDCl3 (> 0.05 H)
                    ppm_high: 4.15,
                    ppm_low: 4.09,
                    n_h: Some(0.12),
                    multiplicity: "q".to_owned(),
                    j_hz: vec![7.1],
                    label: None,
                }],
                coupled_pairs: vec![CoupledMultipletPair {
                    multiplet_a_id: "m_ha".to_owned(),
                    label_a: "H-2".to_owned(),
                    j_a_hz: 8.6,
                    multiplet_b_id: "m_hb".to_owned(),
                    label_b: "H-3".to_owned(),
                    j_b_hz: 7.9, // |8.6 - 7.9| = 0.7 Hz > max(0.3, 1.5*0.20)
                }],
                qnmr_claim: Some(QnmrAcquisitionClaim {
                    d1_s: 28.0, // Valid qNMR D1 + AQ = 30.5 s >= 5 * 5.0 s = 25.0 s!
                    aq_s: 2.5,
                    longest_t1_s: 5.0,
                    internal_standard: Some("dimethyl sulfone".to_owned()),
                }),
                ..AuditSpectrumInput::default()
            },
            AuditSpectrumInput {
                spectrum_id: "boc_1h_cd3od".to_owned(),
                nucleus: "1H".to_owned(),
                spectrometer_mhz: 500.0,
                solvent: Some("CD3OD".to_owned()),
                vendor: "Bruker".to_owned(),
                raw_ref: Some("raw/302/fid".to_owned()),
                raw_sha256: sha256_hex(b"ctrl-boc-1h-cd3od-fid"),
                multiplets: vec![AuditMultiplet {
                    id: "m_cd3od_nonexch".to_owned(),
                    ppm_center: 7.30,
                    ppm_high: 7.60,
                    ppm_low: 1.30,
                    n_h: Some(16.0), // 2 exchangeable OH/NH protons exchanged in CD3OD (vs 18 formula H)
                    multiplicity: "m".to_owned(),
                    j_hz: Vec::new(),
                    label: None,
                }],
                ..AuditSpectrumInput::default()
            },
            AuditSpectrumInput {
                spectrum_id: "boc_13c".to_owned(),
                nucleus: "13C".to_owned(),
                spectrometer_mhz: 126.0,
                solvent: Some("CDCl3".to_owned()),
                vendor: "Bruker".to_owned(),
                raw_ref: Some("raw/303/fid".to_owned()),
                raw_sha256: sha256_hex(b"ctrl-boc-13c-fid"),
                multiplets: boc_13c_multiplets,
                ..AuditSpectrumInput::default()
            },
        ],
    };

    let override_entry = AdvisoryOverride {
        compound_id: "ctrl_boc".to_owned(),
        kind: PhysicsAdvisoryKind::CarbonCountMismatch,
        author: "Dr. J. Lee".to_owned(),
        rationale: "Confirmed Boc carbamate rotamer coalescence at 345 K in DMSO-d6".to_owned(),
    };

    let ctrl_report = run_pre_submission_audit(&StudyAuditInput {
        study_title: "Clean Organofluorine & Boc Controls".to_owned(),
        compounds: vec![ctrl_cf3, ctrl_boc],
        advisory_overrides: vec![override_entry],
    });

    assert!(
        ctrl_report.hard_blockers.is_empty(),
        "expected 0% false blockers on -CF3, Boc rotamer, and dilute CDCl3 controls; got: {:?}",
        ctrl_report.hard_blockers
    );
    assert!(ctrl_report.is_submittable);
    assert_eq!(ctrl_report.applied_overrides.len(), 1);

    // Verify all non-blocking physics advisories + rotamer awareness + Raw-FID Provenance block:
    let adv_kinds: Vec<PhysicsAdvisoryKind> = ctrl_report
        .physics_advisories
        .iter()
        .map(|a| a.kind)
        .collect();
    for expected_adv in [
        PhysicsAdvisoryKind::CarbonCountMismatch,
        PhysicsAdvisoryKind::ProticSolventProtonShortfall,
        PhysicsAdvisoryKind::UndisclosedFulmerImpurity,
        PhysicsAdvisoryKind::ReciprocalJClosureMismatch,
        PhysicsAdvisoryKind::AchiralEnantiomerRelativity,
        PhysicsAdvisoryKind::HeavyAtomRelativisticSpinOrbit,
    ] {
        assert!(
            adv_kinds.contains(&expected_adv),
            "expected non-blocking physics advisory {expected_adv:?}; got {adv_kinds:?}"
        );
    }
    let boc_c13_adv = ctrl_report
        .physics_advisories
        .iter()
        .find(|a| a.compound_id == "ctrl_boc" && a.kind == PhysicsAdvisoryKind::CarbonCountMismatch)
        .expect("Boc 13C advisory");
    assert!(boc_c13_adv.overridden);
    assert!(
        boc_c13_adv.message.contains("Boc") || boc_c13_adv.message.contains("rotamer"),
        "13C advisory must note Boc/amide rotamer doubling: {}",
        boc_c13_adv.message
    );

    assert!(ctrl_report.audit_summary_markdown.contains("## Raw-FID Provenance"));
    for forbidden_jargon in ["21 CFR", "ALCOA", "GxP", "cGMP", "CAPA"] {
        assert!(
            !ctrl_report.audit_summary_markdown.contains(forbidden_jargon),
            "bench summary must avoid pharma compliance jargon `{forbidden_jargon}`"
        );
    }
}

// =================================================================================================
// (c) Overleaf `compounds.sty` Deterministic Atomic Renumbering Diff
// =================================================================================================

#[test]
fn c_overleaf_compounds_sty_atomic_renumbering_produces_clean_minimal_diff() {
    let c1_before = LatexCompoundMacro::from_experimental_entry(
        "cmpd_001",
        &sample_docx_entry("4a", "4-Methoxy-1,1'-biphenyl", "165 mg, 90%", 7.54),
    );
    let c2_unchanged = LatexCompoundMacro::from_experimental_entry(
        "cmpd_002",
        &sample_docx_entry("5a", "4-Cyano-1,1'-biphenyl", "150 mg, 85%", 7.72),
    );

    let sty_before = generate_overleaf_compounds_sty(&[c1_before, c2_unchanged.clone()]);
    assert!(sty_before.contains("\\ProvidesPackage{compounds}"));
    assert!(sty_before.contains("\\DeclareRobustCommand{\\cmpd}[1]"));
    assert!(sty_before.contains("\\DeclareRobustCommand{\\yield}[1]"));
    assert!(sty_before.contains("\\DeclareRobustCommand{\\hrms}[1]"));
    assert!(sty_before.contains("\\DeclareRobustCommand{\\expblock}[1]"));
    assert!(sty_before.contains("\\bs@define{cmpd}{cmpd_001}{\\textbf{4a}}"));
    assert!(sty_before.contains("\\bs@define{yield}{cmpd_001}{165 mg, 90\\%}"));

    // Renumber ONLY `cmpd_001` from `4a` -> `4b` and pass input slice in reverse order:
    let c1_after = LatexCompoundMacro::from_experimental_entry(
        "cmpd_001",
        &sample_docx_entry("4b", "4-Methoxy-1,1'-biphenyl", "165 mg, 90%", 7.54),
    );
    let sty_after = generate_overleaf_compounds_sty(&[c2_unchanged, c1_after]);

    assert!(sty_after.contains("\\bs@define{cmpd}{cmpd_001}{\\textbf{4b}}"));

    let lines_before: Vec<&str> = sty_before.lines().collect();
    let lines_after: Vec<&str> = sty_after.lines().collect();
    assert_eq!(lines_before.len(), lines_after.len());

    let changed_lines: Vec<(&str, &str)> = lines_before
        .into_iter()
        .zip(lines_after)
        .filter(|(a, b)| a != b)
        .collect();
    // Only the 3 lines mentioning cmpd_001's display label (section comment, \cmpd, \expblock)
    // change; \yield{cmpd_001}, \hrms{cmpd_001}, and 100% of cmpd_002 remain byte-identical!
    assert_eq!(changed_lines.len(), 3, "unexpected diff: {changed_lines:?}");
    for (old_l, new_l) in &changed_lines {
        assert!(old_l.contains("cmpd_001") && new_l.contains("cmpd_001"));
        assert!(!old_l.contains("cmpd_002") && !new_l.contains("cmpd_002"));
    }
}

// =================================================================================================
// (d) WYSIWYG Multi-Inset, Docked External 1D-on-2D, Stamped Structures & DOI-Only Validation
// =================================================================================================

#[test]
fn d_wysiwyg_multi_inset_external_1d_on_2d_stamped_structures_and_doi_only_guardrail() {
    let mut fonts = FontRegistry::new();
    let style = acs_style();
    let assigned_scene = build_assigned_aryl("O", true);

    // 1. 1D spectrum with full [-1.0, 12.0] FID cropped strictly to [0.8, 8.5] ppm, TWO extra
    //    zoom insets (including a tiny 0.03 minor multiplet testing local auto-normalized vertical
    //    gain + leader callout brackets!), an overlay trace, and a stamped assigned structure!
    let (ppm_1d, int_1d) = synthetic_lorentzian_spectrum(
        -1.0,
        12.0,
        4096,
        &[
            (11.2, 0.010, 5.0),  // Outside cropped [0.8, 8.5] window -> must NOT appear!
            (7.55, 0.005, 0.80), // Resolved doublet in aromatic inset 1
            (7.53, 0.005, 0.80),
            (6.92, 0.005, 0.03), // Tiny minor rotamer doublet in inset 2 -> local auto-gain!
            (6.90, 0.005, 0.03),
            (3.85, 0.006, 2.50), // Tall OMe singlet
            (1.42, 0.008, 1.20),
            (-0.4, 0.005, 4.0),  // Outside cropped [0.8, 8.5] window -> must NOT appear!
        ],
    );
    let (_, overlay_int) = synthetic_lorentzian_spectrum(
        -1.0,
        12.0,
        4096,
        &[(7.54, 0.006, 0.70), (3.85, 0.006, 2.10), (1.42, 0.008, 1.00)],
    );

    let spec_1d = SpectrumExportSpec {
        title: "Compound 4b — 1H NMR".to_owned(),
        nucleus: "1H".to_owned(),
        spectrometer_mhz: 500.13,
        solvent: Some("CDCl3".to_owned()),
        ppm_axis: ppm_1d.clone(),
        intensity: int_1d,
        ppm_min: 0.8,
        ppm_max: 8.5,
        peaks: vec![
            SpectrumPeakMark {
                ppm: 11.2, // Outside crop -> omitted!
                intensity: 5.0,
                label: Some("OUTSIDE_11_2".to_owned()),
            },
            SpectrumPeakMark {
                ppm: 7.54,
                intensity: 0.80,
                label: Some("7.54 (d)".to_owned()),
            },
        ],
        integrals: vec![SpectrumIntegralMark {
            ppm_high: 7.65,
            ppm_low: 7.45,
            n_h: 2.0,
            label: None,
        }],
        zoom_inset: Some(SpectrumInsetSpec {
            ppm_min: 7.45,
            ppm_max: 7.65,
            title: Some("Ar-H major".to_owned()),
            box_norm: Some([0.04, 0.04, 0.26, 0.36]),
        }),
        extra_insets: vec![SpectrumInsetSpec {
            ppm_min: 6.82,
            ppm_max: 7.00,
            title: Some("Minor rotamer (auto-gain)".to_owned()),
            box_norm: Some([0.34, 0.04, 0.26, 0.36]),
        }],
        stack_mode: SpectrumStackExportMode::Overlay,
        overlay_traces: vec![SpectrumOverlayExportTrace {
            label: "Authentic std".to_owned(),
            color_rgba: 0x0072_B2B0,
            ppm_axis: ppm_1d,
            intensities: overlay_int,
            ppm_offset: 0.0,
            y_scale: 1.0,
        }],
        width_pt: 560.0,
        height_pt: 280.0,
        ..SpectrumExportSpec::default()
    };

    let stamp = SpectrumPlateStamp::assigned(
        assigned_scene.clone(),
        style.clone(),
        Some("4b".to_owned()),
    );
    let svg_1d = render_spectrum_plate_svg(&spec_1d, Some(&stamp), &mut fonts)
        .expect("1D plate SVG");
    assert!(!svg_1d.contains("OUTSIDE_11_2"), "cropped window must exclude out-of-range peaks");
    assert!(svg_1d.contains("id=\"nmr-inset\""));
    assert!(svg_1d.contains("id=\"nmr-inset-2\""));
    assert!(svg_1d.contains("id=\"nmr-inset-callouts\""));
    assert!(svg_1d.contains("id=\"nmr-overlays\""));
    assert!(svg_1d.contains("id=\"nmr-structure-stamp\""));
    let doc_1d = roxmltree::Document::parse(&svg_1d).expect("valid 1D plate XML");
    // Verify local auto-normalized vertical gain inside `nmr-inset-2` expanded the 0.03 minor signal!
    let inset2 = doc_1d
        .descendants()
        .find(|n| n.attribute("id") == Some("nmr-inset-2"))
        .expect("nmr-inset-2");
    let inset2_rect = inset2
        .children()
        .find(|n| n.has_tag_name("rect"))
        .expect("inset2 rect");
    let iy: f64 = inset2_rect.attribute("y").unwrap().parse().unwrap();
    let ih: f64 = inset2_rect.attribute("height").unwrap().parse().unwrap();
    let inset2_ys: Vec<f64> = inset2
        .children()
        .filter(|n| n.has_tag_name("path") && n.attribute("stroke") == Some("#0f172a"))
        .flat_map(|p| {
            p.attribute("d")
                .unwrap_or("")
                .trim_start_matches('M')
                .split('L')
                .filter_map(|xy| xy.split_once(' ').and_then(|(_, y)| y.parse::<f64>().ok()))
                .collect::<Vec<_>>()
        })
        .collect();
    let y_span = inset2_ys.iter().copied().fold(f64::MIN, f64::max)
        - inset2_ys.iter().copied().fold(f64::MAX, f64::min);
    assert!(
        y_span > 0.28 * ih && iy > 0.0,
        "minor 0.03 signal in extra_inset must auto-normalize vertically (span {y_span:.1} vs box {ih:.1})"
    );
    let pdf_1d = render_spectrum_plate_pdf(&spec_1d, Some(&stamp), &mut fonts).expect("1D plate PDF");
    assert!(pdf_1d.starts_with(b"%PDF-1.4"));

    // 2. 2D HSQC with docked external high-res 1D F2 & F1 spectra (preserving fine doublet valley
    //    at 7.54 ppm vs coarse 2D matrix skyline) + stamped assigned structure!
    let (c13_ppm, c13_int) = synthetic_lorentzian_spectrum(
        0.0,
        180.0,
        2048,
        &[(159.2, 0.12, 0.6), (128.4, 0.12, 1.0), (114.1, 0.12, 1.0), (55.4, 0.12, 0.8)],
    );
    let spec_13c = SpectrumExportSpec {
        title: "Compound 4b — 13C NMR".to_owned(),
        nucleus: "13C".to_owned(),
        spectrometer_mhz: 125.76,
        solvent: Some("CDCl3".to_owned()),
        ppm_axis: c13_ppm,
        intensity: c13_int,
        ppm_min: 10.0,
        ppm_max: 170.0,
        ..SpectrumExportSpec::default()
    };

    // Coarse 8x8 matrix skyline helper works as fallback, while external 1D provides true high-res:
    let (sky_f2, sky_f1) = skyline_projections_from_matrix(
        &[8.0, 7.54, 7.0, 3.85],
        &[160.0, 128.4, 114.1, 55.4],
        &[
            0.0, 0.0, 0.0, 0.0, //
            0.0, -4.0, 0.0, 0.0, //
            0.0, 0.0, 3.0, 0.0, //
            0.0, 0.0, 0.0, 5.0,
        ],
    )
    .expect("skyline fallback");
    assert_eq!(sky_f2.len(), 4);
    assert_eq!(sky_f1.len(), 4);

    let spec_2d = Spectrum2DExportSpec {
        title: "Compound 4b — HSQC".to_owned(),
        experiment_type: Spectrum2DExperiment::Hsqc,
        f2_nucleus: "1H".to_owned(),
        f1_nucleus: "13C".to_owned(),
        f2_freq_mhz: 500.13,
        f1_freq_mhz: 125.76,
        solvent: Some("CDCl3".to_owned()),
        f2_min_ppm: 0.8,
        f2_max_ppm: 8.5,
        f1_min_ppm: 10.0,
        f1_max_ppm: 170.0,
        width_pt: 440.0,
        height_pt: 440.0,
        positive_color_rgba: 0x1D4E_D8FF,
        negative_color_rgba: 0xB91C_1CFF,
        levels: vec![ContourLevelPlot {
            is_positive: true,
            rgba: None,
            segments: vec![
                [7.50, 128.0, 7.58, 128.0],
                [7.58, 128.0, 7.58, 128.8],
                [7.58, 128.8, 7.50, 128.8],
                [7.50, 128.8, 7.50, 128.0],
            ],
        }],
        f2_projection: None,
        f1_projection: None,
        cross_peaks: vec![CrossPeakLabel {
            f2_ppm: 7.54,
            f1_ppm: 128.4,
            label: "H2/C2".to_owned(),
        }],
    }
    .with_external_1d_projections(Some(&spec_1d), Some(&spec_13c));

    let svg_2d = render_spectrum_2d_plate_svg(&spec_2d, Some(&stamp), &mut fonts)
        .expect("2D plate SVG");
    assert!(svg_2d.contains("id=\"nmr2d-projection-f2\""));
    assert!(svg_2d.contains("id=\"nmr2d-projection-f1\""));
    assert!(svg_2d.contains("id=\"nmr2d-structure-stamp\""));
    let doc_2d = roxmltree::Document::parse(&svg_2d).expect("valid 2D plate XML");
    let f2_proj_path = doc_2d
        .descendants()
        .find(|n| n.attribute("id") == Some("nmr2d-projection-f2"))
        .and_then(|g| g.children().find(|c| c.has_tag_name("path")))
        .expect("docked F2 high-res path");
    assert!(
        f2_proj_path.attribute("d").unwrap().matches('L').count() > 100,
        "docked external 1D F2 projection must retain high-resolution point density"
    );
    let pdf_2d =
        render_spectrum_2d_plate_pdf(&spec_2d, Some(&stamp), &mut fonts).expect("2D plate PDF");
    assert!(pdf_2d.starts_with(b"%PDF-1.4"));

    // 3. Strict DOI-Only SI PDF URL Validation (`ADV-2` link-rot & `ADV-3` DLP guardrails):
    for valid_doi in [
        "https://doi.org/10.1021/jacs.6b01234",
        "https://dx.doi.org/10.1038/s41557-026-01234-5",
        "https://doi.org/10.5281/zenodo.12345678",
        "https://doi.org/10.17605/OSF.IO/9XYZ2",
        "https://zenodo.org/doi/10.5281/zenodo.12345678",
        "https://osf.io/doi/10.17605/OSF.IO/9XYZ2",
    ] {
        assert!(
            validate_si_doi_url(valid_doi).is_ok(),
            "expected valid DOI `{valid_doi}` to pass"
        );
    }

    for rejected_url in [
        "",
        "http://doi.org/10.5281/zenodo.12345",                  // non-HTTPS
        "https://doi.org/10.5281/zenodo.12345?smiles=CC(=O)O",  // ADV-3 query exfiltration
        "https://doi.org/10.5281/zenodo.12345#secret",          // ADV-3 fragment exfiltration
        "https://doi.org@evil.example/10.5281/zenodo.12345",    // userinfo host spoof
        "https://doi.org:8443/10.5281/zenodo.12345",            // custom port
        "https://doi.org/10.5281/../etc/passwd",                // path traversal
        "https://127.0.0.1/10.5281/zenodo.12345",               // loopback IP
        "https://192.168.1.42/dataset.zip",                     // private LAN IP
        "https://10.0.0.5/10.5281/zenodo.12345",                // RFC1918 IP
        "https://localhost/10.5281/zenodo.12345",               // localhost
        "https://github.com/user/repo/releases/tag/v1",         // mutable non-DOI URL (ADV-2)
        "https://dropbox.com/s/abc123/raw_fids.zip",            // ephemeral cloud link (ADV-2)
        "file:///scratch/secret.chemz",                         // local file URI
        "javascript:alert(1)",                                  // script URI
    ] {
        assert!(
            validate_si_doi_url(rejected_url).is_err(),
            "expected non-DOI or unsafe URL `{rejected_url}` to be rejected!"
        );
        let si_doc = SupportingInfoDocument {
            manuscript_title: "DOI Guardrail Check".to_owned(),
            authors: vec!["A. Chemist".to_owned()],
            journal: SiJournalPreset::JacsAcs,
            include_toc: false,
            include_hrms_summary_table: false,
            compounds: Vec::new(),
        };
        let bad_opts = SiPdfOptions {
            doi_url: Some(rejected_url.to_owned()),
            ..SiPdfOptions::default()
        };
        assert!(
            compile_supporting_info_pdf_with_options(&si_doc, &mut fonts, &bad_opts).is_err(),
            "compile_supporting_info_pdf_with_options must reject `{rejected_url}`"
        );
    }

    // Verify accepted Zenodo DOI embeds clickable `/URI` annotation into compiled PDF 1.4:
    let mut spec_2d_undocked = spec_2d.clone();
    spec_2d_undocked.f2_projection = None;
    spec_2d_undocked.f1_projection = None;
    let si_doc = SupportingInfoDocument {
        manuscript_title: "WYSIWYG SI Plate & Zenodo DOI Verification".to_owned(),
        authors: vec!["Jane Doe*".to_owned()],
        journal: SiJournalPreset::JacsAcs,
        include_toc: true,
        include_hrms_summary_table: true,
        compounds: vec![SiCompoundEntry {
            code: "4b".to_owned(),
            name: "(R)-1-(4-Methoxyphenyl)ethanol".to_owned(),
            scene: assigned_scene,
            style,
            formula: "C9H12O2".to_owned(),
            hrms_calcd: Some(153.0910),
            hrms_found: Some(153.0911),
            mp_c: Some("42–43".to_owned()),
            rf: Some("0.32 (20% EtOAc/hexanes)".to_owned()),
            ir_cm1: Some("3380, 2970, 1612, 1514, 1248".to_owned()),
            experimental_paragraph: "Colorless oil (138 mg, 91%).".to_owned(),
            spectra_1d: vec![spec_1d, spec_13c],
            spectra_2d: vec![spec_2d_undocked],
        }],
    };
    let good_opts = SiPdfOptions {
        doi_url: Some("https://doi.org/10.5281/zenodo.12345678".to_owned()),
        stamp_assigned_structures: true,
        auto_dock_external_1d_projections: true,
    };
    let si_pdf = compile_supporting_info_pdf_with_options(&si_doc, &mut fonts, &good_opts)
        .expect("SI PDF with Zenodo DOI");
    assert!(si_pdf.starts_with(b"%PDF-1.4"));
    let pdf_ascii = String::from_utf8_lossy(&si_pdf);
    assert!(
        pdf_ascii.contains("https://doi.org/10.5281/zenodo.12345678"),
        "PDF 1.4 must contain clickable Zenodo DOI URI annotation"
    );
}

// =================================================================================================
// (e) 30-Compound Full Supporting Information Compile `< 10.0 s` Benchmark
// =================================================================================================

#[test]
fn e_thirty_compound_full_si_pdf_compiles_under_ten_seconds() {
    let mut fonts = FontRegistry::new();
    let style = acs_style();
    let base_scene = build_assigned_aryl("O", true);

    let (ppm_1h, int_1h) = synthetic_lorentzian_spectrum(
        0.0,
        10.0,
        2048,
        &[
            (7.54, 0.006, 0.85),
            (7.52, 0.006, 0.85),
            (6.93, 0.006, 0.85),
            (6.91, 0.006, 0.85),
            (3.85, 0.005, 1.40),
            (1.46, 0.007, 1.35),
        ],
    );
    let (ppm_13c, int_13c) = synthetic_lorentzian_spectrum(
        0.0,
        200.0,
        2048,
        &[
            (159.1, 0.12, 0.50),
            (138.4, 0.12, 0.55),
            (127.6, 0.12, 1.00),
            (113.9, 0.12, 1.00),
            (69.8, 0.12, 0.70),
            (55.3, 0.12, 0.75),
            (25.1, 0.12, 0.75),
        ],
    );

    let template_1h = SpectrumExportSpec {
        title: "1H NMR".to_owned(),
        nucleus: "1H".to_owned(),
        spectrometer_mhz: 500.13,
        solvent: Some("CDCl3".to_owned()),
        ppm_axis: ppm_1h,
        intensity: int_1h,
        ppm_min: 0.0,
        ppm_max: 10.0,
        peaks: vec![
            SpectrumPeakMark {
                ppm: 7.53,
                intensity: 0.85,
                label: None,
            },
            SpectrumPeakMark {
                ppm: 3.85,
                intensity: 1.40,
                label: None,
            },
        ],
        integrals: vec![
            SpectrumIntegralMark {
                ppm_high: 7.65,
                ppm_low: 7.40,
                n_h: 2.0,
                label: None,
            },
            SpectrumIntegralMark {
                ppm_high: 3.95,
                ppm_low: 3.75,
                n_h: 3.0,
                label: None,
            },
        ],
        zoom_inset: Some(SpectrumInsetSpec {
            ppm_min: 6.80,
            ppm_max: 7.65,
            title: Some("Aromatic".to_owned()),
            box_norm: None,
        }),
        width_pt: 520.0,
        height_pt: 240.0,
        ..SpectrumExportSpec::default()
    };

    let template_13c = SpectrumExportSpec {
        title: "13C{1H} NMR".to_owned(),
        nucleus: "13C".to_owned(),
        spectrometer_mhz: 125.76,
        solvent: Some("CDCl3".to_owned()),
        ppm_axis: ppm_13c,
        intensity: int_13c,
        ppm_min: 0.0,
        ppm_max: 200.0,
        width_pt: 520.0,
        height_pt: 240.0,
        ..SpectrumExportSpec::default()
    };

    let template_hsqc = Spectrum2DExportSpec {
        title: "HSQC".to_owned(),
        experiment_type: Spectrum2DExperiment::Hsqc,
        f2_nucleus: "1H".to_owned(),
        f1_nucleus: "13C".to_owned(),
        f2_freq_mhz: 500.13,
        f1_freq_mhz: 125.76,
        solvent: Some("CDCl3".to_owned()),
        f2_min_ppm: 0.0,
        f2_max_ppm: 10.0,
        f1_min_ppm: 0.0,
        f1_max_ppm: 180.0,
        width_pt: 420.0,
        height_pt: 420.0,
        positive_color_rgba: 0x1D4E_D8FF,
        negative_color_rgba: 0xB91C_1CFF,
        levels: vec![ContourLevelPlot {
            is_positive: true,
            rgba: None,
            segments: vec![
                [7.48, 127.0, 7.58, 127.0],
                [7.58, 127.0, 7.58, 128.2],
                [7.58, 128.2, 7.48, 128.2],
                [7.48, 128.2, 7.48, 127.0],
            ],
        }],
        f2_projection: None,
        f1_projection: None,
        cross_peaks: vec![CrossPeakLabel {
            f2_ppm: 7.53,
            f1_ppm: 127.6,
            label: "H2/C2".to_owned(),
        }],
    };

    let compounds: Vec<SiCompoundEntry> = (1..=30)
        .map(|i| {
            let code = format!("4{}", (b'a' + ((i - 1) % 26) as u8) as char);
            let code = if i > 26 { format!("{code}{i}") } else { code };
            let mut s1 = template_1h.clone();
            s1.title = format!("{code} 1H NMR");
            let mut s2 = template_13c.clone();
            s2.title = format!("{code} 13C NMR");
            let mut hsqc = template_hsqc.clone();
            hsqc.title = format!("{code} HSQC");

            SiCompoundEntry {
                code,
                name: format!("Substituted (R)-1-Phenylethanol Analogue #{i}"),
                scene: base_scene.clone(),
                style: style.clone(),
                formula: "C9H12O2".to_owned(),
                hrms_calcd: Some(153.0910),
                hrms_found: Some(153.0912),
                mp_c: Some("41–43".to_owned()),
                rf: Some("0.34 (20% EtOAc/hexanes)".to_owned()),
                ir_cm1: Some("3380, 2972, 1612, 1514, 1248, 1034".to_owned()),
                experimental_paragraph: format!(
                    "Prepared according to General Procedure A on 1.0 mmol scale; isolated as a \
                     colorless oil ({} mg, {}%). ^{{1}}H NMR (500 MHz, CDCl_{{3}}) δ 7.53 (d, \
                     *J* = 8.6 Hz, 2H), 6.92 (d, *J* = 8.6 Hz, 2H), 3.85 (s, 3H), 1.46 (d, \
                     *J* = 6.5 Hz, 3H).",
                    130 + (i % 18),
                    84 + (i % 14)
                ),
                spectra_1d: vec![s1, s2],
                spectra_2d: vec![hsqc],
            }
        })
        .collect();

    let doc = SupportingInfoDocument {
        manuscript_title: "Thirty-Compound Catalytic Asymmetric Scope Supporting Information"
            .to_owned(),
        authors: vec!["Ada Lovelace*".to_owned(), "Grace Hopper^{a}".to_owned()],
        journal: SiJournalPreset::JacsAcs,
        include_toc: true,
        include_hrms_summary_table: true,
        compounds,
    };
    let opts = SiPdfOptions {
        doi_url: Some("https://doi.org/10.5281/zenodo.9876543".to_owned()),
        stamp_assigned_structures: true,
        auto_dock_external_1d_projections: true,
    };

    let t0 = Instant::now();
    let pdf = compile_supporting_info_pdf_with_options(&doc, &mut fonts, &opts)
        .expect("30-compound SI PDF");
    let elapsed = t0.elapsed().as_secs_f64();
    eprintln!(
        "[W7-BENCHMARK] 30-compound full SI PDF (90 plates + TOC + HRMS + structures) compiled in {elapsed:.3} s ({} bytes)",
        pdf.len()
    );

    assert!(pdf.starts_with(b"%PDF-1.4"));
    assert!(
        pdf.len() > 150_000,
        "expected substantive multi-page vector PDF (>150 KB), got {} bytes",
        pdf.len()
    );
    let budget_s = if cfg!(debug_assertions) { 60.0 } else { 10.0 };
    assert!(
        elapsed < budget_s,
        "30-compound SI PDF compile took {elapsed:.3} s (exceeded {budget_s:.1} s budget!)"
    );
}

fn build_assigned_aryl(substituent: &str, with_assignments: bool) -> SceneGraph {
    build_assigned_aryl_scene(substituent, with_assignments)
}
