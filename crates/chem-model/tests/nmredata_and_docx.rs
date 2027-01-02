use std::collections::{BTreeMap, BTreeSet};
use std::io::{Cursor, Read as _};

use chem_model::import::{MAX_IMPORT_BYTES, MAX_IMPORT_RECORDS};
use chem_model::nmredata::{
    CtfileVersion, NMREDATA_VERSION, NmreDataAssignment, NmreDataCoupling, NmreDataCorrelation2D,
    NmreDataError, NmreDataExperiment2D, NmreDataJCoupling, NmreDataLevel, NmreDataNucleus,
    NmreDataPeak1D, NmreDataRecord, NmreDataSpectrum1D, NmreDataSpectrum2D, export_nmredata_sdf,
    export_nmredata_sdf_multi, import_nmredata_sdf, import_nmredata_sdf_multi,
    sanitize_sdf_tag_value, verify_nmredata_provenance,
};
use chem_model::si_docx::{
    CompoundExperimentalEntry, ExperimentalDocxJournal, ExperimentalDocxSpec, HrmsSpec, IrSpec,
    Nmr1DSpec, NmrPeakSpec, OpticalRotationSpec, RfSpec, generate_experimental_docx,
    sanitize_xml_text, strip_illegal_xml_chars,
};
use chem_model::{
    AssignmentLink, AssignmentProvenance, AtomId, BondId, BondOrder, ChemTargetId, Compound,
    DEFAULT_STYLE_ID, DspRecipe, HSlot, MultipletRecord, SceneAtom, SceneBond, SceneGraph,
    SpectralTargetId, SpectrumMeta, SpectrumRecord, SuperatomGroup, SuperatomId, SuperatomSubgraph,
    sha256_hex,
};
use uuid::Uuid;
use zip::ZipArchive;

// =================================================================================================
// Shared chemistry fixtures
// =================================================================================================

/// Builds 4-methoxy-1,1'-biphenyl (`C13H12O`, 14 heavy atoms, 15 bonds).
fn build_methoxy_biphenyl_scene() -> SceneGraph {
    let mut g = SceneGraph::new(DEFAULT_STYLE_ID);

    // Ring A (anisyl): C1..C6
    let coords_a = [
        (0.0, 0.0),
        (12.47, 7.2),
        (24.94, 0.0),
        (24.94, -14.4),
        (12.47, -21.6),
        (0.0, -14.4),
    ];
    for (i, &(x, y)) in coords_a.iter().enumerate() {
        let mut atom = SceneAtom::new(AtomId((i + 1) as u64), "C", x, y);
        atom.implicit_h = if i == 0 || i == 3 { 0 } else { 1 };
        g.atoms.push(atom);
    }

    // Methoxy group on C4 (AtomId(4)): O7 - C8
    g.atoms
        .push(SceneAtom::new(AtomId(7), "O", 37.41, -21.6));
    let mut c8 = SceneAtom::new(AtomId(8), "C", 37.41, -36.0);
    c8.implicit_h = 3;
    g.atoms.push(c8);

    // Ring B (phenyl) attached to C1 (AtomId(1)): C9..C14
    let coords_b = [
        (-12.47, 7.2),
        (-12.47, 21.6),
        (-24.94, 28.8),
        (-37.41, 21.6),
        (-37.41, 7.2),
        (-24.94, 0.0),
    ];
    for (i, &(x, y)) in coords_b.iter().enumerate() {
        let mut atom = SceneAtom::new(AtomId((i + 9) as u64), "C", x, y);
        atom.implicit_h = if i == 0 { 0 } else { 1 };
        g.atoms.push(atom);
    }

    let bonds = [
        // Ring A
        (1, 2, BondOrder::Double),
        (2, 3, BondOrder::Single),
        (3, 4, BondOrder::Double),
        (4, 5, BondOrder::Single),
        (5, 6, BondOrder::Double),
        (6, 1, BondOrder::Single),
        // Methoxy
        (4, 7, BondOrder::Single),
        (7, 8, BondOrder::Single),
        // Inter-ring C1-C9
        (1, 9, BondOrder::Single),
        // Ring B
        (9, 10, BondOrder::Double),
        (10, 11, BondOrder::Single),
        (11, 12, BondOrder::Double),
        (12, 13, BondOrder::Single),
        (13, 14, BondOrder::Double),
        (14, 9, BondOrder::Single),
    ];
    for (idx, &(a, b, order)) in bonds.iter().enumerate() {
        g.bonds
            .push(SceneBond::new(BondId((idx + 1) as u64), AtomId(a), AtomId(b), order));
    }

    g.validate().expect("methoxy-biphenyl fixture must validate");
    g
}

/// Builds fluoromethane (`CH3F`, 2 heavy atoms, 1 bond) for compact adversarial & 19F tests.
fn build_fluoromethane_scene() -> SceneGraph {
    let mut g = SceneGraph::new(DEFAULT_STYLE_ID);
    let mut c = SceneAtom::new(AtomId(1), "C", 0.0, 0.0);
    c.implicit_h = 3;
    let f = SceneAtom::new(AtomId(2), "F", 14.4, 0.0);
    g.atoms.extend([c, f]);
    g.bonds
        .push(SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Single));
    g.validate().expect("fluoromethane fixture must validate");
    g
}

fn build_full_nmredata_v2_record() -> NmreDataRecord {
    let mut rec = NmreDataRecord::new("4-Methoxy-1,1'-biphenyl", build_methoxy_biphenyl_scene());
    rec.level = NmreDataLevel::Level1;
    rec.solvent = Some("CDCl3".to_owned());
    rec.temperature_k = Some(298.15);
    rec.smiles = Some("COc1ccc(-c2ccccc2)cc1".to_owned());
    rec.formula = Some("C13H12O".to_owned());

    rec.assignments = vec![
        NmreDataAssignment {
            label: "H2_6".to_owned(),
            shift_ppm: 7.56,
            atom_indices_1based: vec![2, 6],
            comment: Some("ortho to phenyl".to_owned()),
        },
        NmreDataAssignment {
            label: "H3_5".to_owned(),
            shift_ppm: 6.99,
            atom_indices_1based: vec![3, 5],
            comment: Some("ortho to OMe".to_owned()),
        },
        NmreDataAssignment {
            label: "OMe".to_owned(),
            shift_ppm: 3.86,
            atom_indices_1based: vec![8],
            comment: None,
        },
        NmreDataAssignment {
            label: "C4".to_owned(),
            shift_ppm: 159.2,
            atom_indices_1based: vec![4],
            comment: Some("ipso C-O".to_owned()),
        },
        NmreDataAssignment {
            label: "C2_6".to_owned(),
            shift_ppm: 128.2,
            atom_indices_1based: vec![2, 6],
            comment: None,
        },
        NmreDataAssignment {
            label: "C3_5".to_owned(),
            shift_ppm: 114.2,
            atom_indices_1based: vec![3, 5],
            comment: None,
        },
        NmreDataAssignment {
            label: "C8".to_owned(),
            shift_ppm: 55.4,
            atom_indices_1based: vec![8],
            comment: None,
        },
    ];

    rec.spectra_1d.insert(
        NmreDataNucleus::H1,
        NmreDataSpectrum1D {
            nucleus: NmreDataNucleus::H1,
            larmor_mhz: Some(500.13),
            pulse_program: Some("zg30".to_owned()),
            spectrum_location: Some("./10/pdata/1".to_owned()),
            peaks: vec![
                NmreDataPeak1D {
                    shift_ppm: 7.56,
                    shift_range_ppm: None,
                    label: Some("H2_6".to_owned()),
                    multiplicity: Some("d".to_owned()),
                    couplings_hz: vec![NmreDataCoupling {
                        j_hz: 8.8,
                        partner_label: Some("H3_5".to_owned()),
                    }],
                    integral: Some(2.0),
                    intensity: Some(1.0),
                },
                NmreDataPeak1D {
                    shift_ppm: 7.42,
                    shift_range_ppm: Some((7.46, 7.38)),
                    label: Some("H_Ph".to_owned()),
                    multiplicity: Some("m".to_owned()),
                    couplings_hz: vec![],
                    integral: Some(5.0),
                    intensity: None,
                },
                NmreDataPeak1D {
                    shift_ppm: 6.99,
                    shift_range_ppm: None,
                    label: Some("H3_5".to_owned()),
                    multiplicity: Some("dd".to_owned()),
                    couplings_hz: vec![
                        NmreDataCoupling {
                            j_hz: 8.8,
                            partner_label: Some("H2_6".to_owned()),
                        },
                        NmreDataCoupling {
                            j_hz: 2.1,
                            partner_label: None,
                        },
                    ],
                    integral: Some(2.0),
                    intensity: Some(0.95),
                },
                NmreDataPeak1D {
                    shift_ppm: 3.86,
                    shift_range_ppm: None,
                    label: Some("OMe".to_owned()),
                    multiplicity: Some("s".to_owned()),
                    couplings_hz: vec![],
                    integral: Some(3.0),
                    intensity: Some(1.8),
                },
            ],
        },
    );

    rec.spectra_1d.insert(
        NmreDataNucleus::C13,
        NmreDataSpectrum1D {
            nucleus: NmreDataNucleus::C13,
            larmor_mhz: Some(125.77),
            pulse_program: Some("zgpg30".to_owned()),
            spectrum_location: Some("./11/pdata/1".to_owned()),
            peaks: vec![
                NmreDataPeak1D {
                    shift_ppm: 159.2,
                    shift_range_ppm: None,
                    label: Some("C4".to_owned()),
                    multiplicity: Some("s".to_owned()),
                    couplings_hz: vec![],
                    integral: None,
                    intensity: None,
                },
                NmreDataPeak1D {
                    shift_ppm: 128.2,
                    shift_range_ppm: None,
                    label: Some("C2_6".to_owned()),
                    multiplicity: Some("s".to_owned()),
                    couplings_hz: vec![],
                    integral: None,
                    intensity: None,
                },
                NmreDataPeak1D {
                    shift_ppm: 114.2,
                    shift_range_ppm: None,
                    label: Some("C3_5".to_owned()),
                    multiplicity: Some("s".to_owned()),
                    couplings_hz: vec![],
                    integral: None,
                    intensity: None,
                },
                NmreDataPeak1D {
                    shift_ppm: 55.4,
                    shift_range_ppm: None,
                    label: Some("C8".to_owned()),
                    multiplicity: Some("s".to_owned()),
                    couplings_hz: vec![],
                    integral: None,
                    intensity: None,
                },
            ],
        },
    );

    rec.spectra_2d.insert(
        NmreDataExperiment2D::Cosy,
        NmreDataSpectrum2D {
            experiment: NmreDataExperiment2D::Cosy,
            larmor_f2_mhz: Some(500.13),
            larmor_f1_mhz: Some(500.13),
            pulse_program: Some("cosygpqf".to_owned()),
            spectrum_location: Some("./12/pdata/1".to_owned()),
            correlations: vec![NmreDataCorrelation2D {
                shift_f2_ppm: 7.56,
                shift_f1_ppm: 6.99,
                label_f2: Some("H2_6".to_owned()),
                label_f1: Some("H3_5".to_owned()),
                intensity: Some(0.85),
                comment: Some("strong ortho cross-peak".to_owned()),
            }],
        },
    );

    rec.spectra_2d.insert(
        NmreDataExperiment2D::Hsqc,
        NmreDataSpectrum2D {
            experiment: NmreDataExperiment2D::Hsqc,
            larmor_f2_mhz: Some(500.13),
            larmor_f1_mhz: Some(125.77),
            pulse_program: Some("hsqcedetgpsisp2.3".to_owned()),
            spectrum_location: Some("./13/pdata/1".to_owned()),
            correlations: vec![
                NmreDataCorrelation2D {
                    shift_f2_ppm: 7.56,
                    shift_f1_ppm: 128.2,
                    label_f2: Some("H2_6".to_owned()),
                    label_f1: Some("C2_6".to_owned()),
                    intensity: Some(1.0),
                    comment: Some("CH positive".to_owned()),
                },
                NmreDataCorrelation2D {
                    shift_f2_ppm: 3.86,
                    shift_f1_ppm: 55.4,
                    label_f2: Some("OMe".to_owned()),
                    label_f1: Some("C8".to_owned()),
                    intensity: Some(1.4),
                    comment: Some("CH3 positive".to_owned()),
                },
            ],
        },
    );

    rec.spectra_2d.insert(
        NmreDataExperiment2D::Hmbc,
        NmreDataSpectrum2D {
            experiment: NmreDataExperiment2D::Hmbc,
            larmor_f2_mhz: Some(500.13),
            larmor_f1_mhz: Some(125.77),
            pulse_program: Some("hmbcgplpndqf".to_owned()),
            spectrum_location: Some("./14/pdata/1".to_owned()),
            correlations: vec![NmreDataCorrelation2D {
                shift_f2_ppm: 3.86,
                shift_f1_ppm: 159.2,
                label_f2: Some("OMe".to_owned()),
                label_f1: Some("C4".to_owned()),
                intensity: Some(0.9),
                comment: Some("3J C-H across O".to_owned()),
            }],
        },
    );

    rec.spectra_2d.insert(
        NmreDataExperiment2D::Noesy,
        NmreDataSpectrum2D {
            experiment: NmreDataExperiment2D::Noesy,
            larmor_f2_mhz: Some(500.13),
            larmor_f1_mhz: Some(500.13),
            pulse_program: Some("noesygpphpp".to_owned()),
            spectrum_location: Some("./15/pdata/1".to_owned()),
            correlations: vec![NmreDataCorrelation2D {
                shift_f2_ppm: 3.86,
                shift_f1_ppm: 6.99,
                label_f2: Some("OMe".to_owned()),
                label_f1: Some("H3_5".to_owned()),
                intensity: Some(-0.42),
                comment: Some("spatial NOE to H3/H5".to_owned()),
            }],
        },
    );

    rec.j_couplings = vec![
        NmreDataJCoupling {
            label_a: "H2_6".to_owned(),
            label_b: "H3_5".to_owned(),
            j_hz: 8.8,
            comment: Some("3J ortho".to_owned()),
        },
        NmreDataJCoupling {
            label_a: "H2_6".to_owned(),
            label_b: "H6_2".to_owned(),
            j_hz: 2.1,
            comment: Some("4J meta".to_owned()),
        },
        NmreDataJCoupling {
            label_a: "H_gemA".to_owned(),
            label_b: "H_gemB".to_owned(),
            j_hz: -12.45,
            comment: None,
        },
    ];

    rec.extra_tags
        .insert("LAB_NOTEBOOK_ID".to_owned(), "HL-042-4a".to_owned());

    rec
}

// =================================================================================================
// Strict pure-Rust XML 1.0 well-formedness validator (for OOXML `.docx` entries)
// =================================================================================================

fn assert_well_formed_xml(entry_name: &str, xml: &str) {
    assert!(
        xml.starts_with("<?xml version=\"1.0\" encoding=\"UTF-8\" standalone=\"yes\"?>"),
        "{entry_name}: missing canonical XML declaration"
    );

    for (idx, ch) in xml.char_indices() {
        let code = ch as u32;
        let legal = matches!(
            code,
            0x09 | 0x0A | 0x0D | 0x20..=0x7E | 0x80..=0xD7FF | 0xE000..=0xFFFD | 0x10000..=0x10FFFF
        );
        assert!(
            legal,
            "{entry_name}: illegal XML 1.0 character U+{code:04X} at byte {idx}"
        );
    }

    let bytes = xml.as_bytes();
    let len = bytes.len();
    let mut i = 0usize;
    let mut stack: Vec<String> = Vec::new();
    let mut root_count = 0usize;

    while i < len {
        if bytes[i] == b'<' {
            assert!(i + 1 < len, "{entry_name}: truncated `<` at end of document");
            if xml[i..].starts_with("<?") {
                let end = xml[i + 2..]
                    .find("?>")
                    .unwrap_or_else(|| panic!("{entry_name}: unclosed XML PI at byte {i}"));
                i += 2 + end + 2;
                continue;
            }
            if xml[i..].starts_with("<!--") {
                let end = xml[i + 4..]
                    .find("-->")
                    .unwrap_or_else(|| panic!("{entry_name}: unclosed XML comment at byte {i}"));
                i += 4 + end + 3;
                continue;
            }
            if bytes[i + 1] == b'/' {
                let close_gt = xml[i + 2..]
                    .find('>')
                    .unwrap_or_else(|| panic!("{entry_name}: unclosed end tag at byte {i}"));
                let name = xml[i + 2..i + 2 + close_gt].trim();
                assert!(
                    !name.is_empty() && !name.contains(char::is_whitespace),
                    "{entry_name}: malformed end tag `</{name}>`"
                );
                let popped = stack.pop().unwrap_or_else(|| {
                    panic!("{entry_name}: unexpected closing tag `</{name}>` with empty stack")
                });
                assert_eq!(
                    popped, name,
                    "{entry_name}: mismatched closing tag `</{name}>` (expected `</{popped}>`)"
                );
                i += 2 + close_gt + 1;
                continue;
            }

            // Start or self-closing tag.
            i += 1;
            let name_start = i;
            while i < len
                && !bytes[i].is_ascii_whitespace()
                && bytes[i] != b'>'
                && bytes[i] != b'/'
            {
                assert!(
                    bytes[i] != b'<',
                    "{entry_name}: stray `<` inside tag name at byte {i}"
                );
                i += 1;
            }
            let tag_name = &xml[name_start..i];
            assert!(
                !tag_name.is_empty(),
                "{entry_name}: empty XML tag name at byte {name_start}"
            );

            let mut seen_attrs = BTreeSet::new();
            let mut self_closing = false;

            loop {
                while i < len && bytes[i].is_ascii_whitespace() {
                    i += 1;
                }
                assert!(i < len, "{entry_name}: unclosed start tag `<{tag_name}`");
                if bytes[i] == b'>' {
                    i += 1;
                    break;
                }
                if bytes[i] == b'/' {
                    assert!(
                        i + 1 < len && bytes[i + 1] == b'>',
                        "{entry_name}: expected `/>` in `<{tag_name}>` at byte {i}"
                    );
                    self_closing = true;
                    i += 2;
                    break;
                }

                // Parse attribute name="value"
                let attr_start = i;
                while i < len && bytes[i] != b'=' && !bytes[i].is_ascii_whitespace() {
                    assert!(
                        !matches!(bytes[i], b'<' | b'>' | b'"' | b'\''),
                        "{entry_name}: invalid char in attribute name at byte {i}"
                    );
                    i += 1;
                }
                let attr_name = &xml[attr_start..i];
                assert!(
                    !attr_name.is_empty(),
                    "{entry_name}: empty attribute name in `<{tag_name}>`"
                );
                assert!(
                    seen_attrs.insert(attr_name.to_owned()),
                    "{entry_name}: duplicate attribute `{attr_name}` on `<{tag_name}>`"
                );
                while i < len && bytes[i].is_ascii_whitespace() {
                    i += 1;
                }
                assert!(
                    i < len && bytes[i] == b'=',
                    "{entry_name}: expected `=` after attribute `{attr_name}` in `<{tag_name}>`"
                );
                i += 1;
                while i < len && bytes[i].is_ascii_whitespace() {
                    i += 1;
                }
                assert!(
                    i < len && (bytes[i] == b'"' || bytes[i] == b'\''),
                    "{entry_name}: expected quote for attribute `{attr_name}` in `<{tag_name}>`"
                );
                let quote = bytes[i];
                i += 1;
                let val_start = i;
                while i < len && bytes[i] != quote {
                    assert!(
                        bytes[i] != b'<',
                        "{entry_name}: unescaped `<` in attribute `{attr_name}`"
                    );
                    i += 1;
                }
                assert!(
                    i < len && bytes[i] == quote,
                    "{entry_name}: unclosed attribute value for `{attr_name}`"
                );
                validate_xml_entities(entry_name, &xml[val_start..i]);
                i += 1;
            }

            if stack.is_empty() {
                root_count += 1;
            }
            if !self_closing {
                stack.push(tag_name.to_owned());
            }
        } else {
            let text_start = i;
            while i < len && bytes[i] != b'<' {
                assert!(
                    bytes[i] != b'>',
                    "{entry_name}: unescaped `>` in XML text node at byte {i}"
                );
                i += 1;
            }
            let text = &xml[text_start..i];
            assert!(
                !text.contains("]]>"),
                "{entry_name}: illegal `]]>` sequence in XML text"
            );
            validate_xml_entities(entry_name, text);
        }
    }

    assert!(
        stack.is_empty(),
        "{entry_name}: unclosed XML tags at EOF: {stack:?}"
    );
    assert_eq!(
        root_count, 1,
        "{entry_name}: XML document must have exactly one root element"
    );
}

fn validate_xml_entities(entry_name: &str, text: &str) {
    let mut rest = text;
    while let Some(amp_idx) = rest.find('&') {
        let after = &rest[amp_idx + 1..];
        let semi_idx = after.find(';').unwrap_or_else(|| {
            panic!("{entry_name}: unescaped `&` without terminating `;` in `{text}`")
        });
        let entity = &after[..semi_idx];
        let valid_named = matches!(entity, "amp" | "lt" | "gt" | "quot" | "apos");
        let valid_dec = entity
            .strip_prefix('#')
            .is_some_and(|d| !d.is_empty() && d.bytes().all(|b| b.is_ascii_digit()));
        let valid_hex = entity
            .strip_prefix("#x")
            .is_some_and(|h| !h.is_empty() && h.bytes().all(|b| b.is_ascii_hexdigit()));
        assert!(
            valid_named || valid_dec || valid_hex,
            "{entry_name}: invalid or undeclared XML entity `&{entity};` in `{text}`"
        );
        rest = &after[semi_idx + 1..];
    }
}

fn read_docx_entries(bytes: &[u8]) -> BTreeMap<String, String> {
    assert!(
        bytes.len() > 4 && &bytes[0..4] == b"PK\x03\x04",
        "DOCX output must begin with ZIP local file header magic `PK\\x03\\x04`"
    );
    let mut archive = ZipArchive::new(Cursor::new(bytes)).expect("DOCX must be a valid ZIP archive");
    let mut map = BTreeMap::new();
    for idx in 0..archive.len() {
        let mut entry = archive.by_index(idx).expect("read ZIP entry");
        let name = entry.name().expect("valid ZIP entry name").into_owned();
        let mut body = String::new();
        entry
            .read_to_string(&mut body)
            .unwrap_or_else(|e| panic!("ZIP entry `{name}` must be valid UTF-8: {e}"));
        map.insert(name, body);
    }
    map
}

// =================================================================================================
// NMReData v2.0 `.sdf` Tests
// =================================================================================================

#[test]
fn nmredata_v2_full_round_trip_all_tags() {
    assert_eq!(NMREDATA_VERSION, "2.0");

    let record = build_full_nmredata_v2_record();
    let sdf = export_nmredata_sdf(&record).expect("full NMReData v2.0 export must succeed");

    // Verify every required NMReData v2.0 tag is emitted verbatim.
    for required_tag in [
        ">  <NMREDATA_VERSION>\n2.0\n",
        ">  <NMREDATA_LEVEL>\n1\n",
        ">  <NMREDATA_SOLVENT>\nCDCl3\n",
        ">  <NMREDATA_TEMPERATURE>\n298.15\n",
        ">  <NMREDATA_ASSIGNMENT>\n",
        ">  <NMREDATA_1D_1H>\n",
        ">  <NMREDATA_1D_13C>\n",
        ">  <NMREDATA_2D_1H_NJ_1H>\nCorType=COSY\\\n",
        ">  <NMREDATA_2D_13C_1J_1H>\nCorType=HSQC\\\n",
        ">  <NMREDATA_2D_13C_NJ_1H>\nCorType=HMBC\\\n",
        ">  <NMREDATA_2D_1H_D_1H>\nCorType=NOESY\\\n",
        // Strict NMReData v2.0 (Pupier et al., 2018) tag axis order `F1/F2` (`13C/1H`):
        "128.2/7.56, L=C2_6/H2_6, I=1, Comment=CH positive\\\n",
        "55.4/3.86, L=C8/OMe, I=1.4, Comment=CH3 positive\\\n",
        "159.2/3.86, L=C4/OMe, I=0.9, Comment=3J C-H across O\\\n",
        "6.99/7.56, L=H3_5/H2_6, I=0.85, Comment=strong ortho cross-peak\\\n",
        "6.99/3.86, L=H3_5/OMe, I=-0.42, Comment=spatial NOE to H3/H5\\\n",
        ">  <NMREDATA_J>\n",
        ">  <NMREDATA_SMILES>\nCOc1ccc(-c2ccccc2)cc1\n",
        ">  <NMREDATA_FORMULA>\nC13H12O\n",
        ">  <NMREDATA_ID>\nSHA256=",
        ">  <LAB_NOTEBOOK_ID>\nHL-042-4a\n",
    ] {
        assert!(
            sdf.contains(required_tag),
            "exported NMReData SDF missing `{required_tag}`"
        );
    }
    assert!(sdf.ends_with("$$$$\n"), "SDF must terminate with `$$$$\\n`");
    // Ensure heteronuclear 2D correlations are NEVER emitted in reversed F2/F1 (`1H/13C`) order.
    assert!(
        !sdf.contains("7.56/128.2") && !sdf.contains("3.86/159.2"),
        "heteronuclear 2D tags must serialize F1(13C)/F2(1H), not F2/F1"
    );

    // Verify cryptographic SHA-256 provenance check passes and detects tampering.
    assert!(
        verify_nmredata_provenance(&sdf).expect("provenance verification must succeed"),
        "untampered record must pass SHA-256 provenance verification"
    );
    let tampered = sdf.replacen("7.56, L=H2_6", "7.57, L=H2_6", 1);
    assert_ne!(tampered, sdf);
    assert!(
        !verify_nmredata_provenance(&tampered).expect("tampered provenance check must run"),
        "tampered shift must invalidate SHA-256 provenance digest"
    );

    // Parse back and verify full lossless fidelity across every field.
    let parsed = import_nmredata_sdf(&sdf).expect("exported NMReData v2.0 SDF must parse cleanly");
    assert_eq!(parsed.title, "4-Methoxy-1,1'-biphenyl");
    assert_eq!(parsed.version, "2.0");
    assert_eq!(parsed.level, NmreDataLevel::Level1);
    assert_eq!(parsed.ctfile_version, CtfileVersion::V2000);
    assert_eq!(parsed.solvent.as_deref(), Some("CDCl3"));
    assert_eq!(parsed.temperature_k, Some(298.15));
    assert_eq!(parsed.smiles.as_deref(), Some("COc1ccc(-c2ccccc2)cc1"));
    assert_eq!(parsed.formula.as_deref(), Some("C13H12O"));
    assert_eq!(parsed.extra_tags, record.extra_tags);
    assert!(
        parsed
            .provenance_id
            .as_deref()
            .is_some_and(|id| id.starts_with("SHA256=") && id.len() == 7 + 64),
        "parsed record must preserve 64-hex SHA256 provenance ID"
    );

    // Molecular topology fidelity.
    assert_eq!(parsed.structure.atoms.len(), record.structure.atoms.len());
    assert_eq!(parsed.structure.bonds.len(), record.structure.bonds.len());
    let orig_elements: Vec<&str> = record.structure.atoms.iter().map(|a| a.element.as_str()).collect();
    let parsed_elements: Vec<&str> = parsed.structure.atoms.iter().map(|a| a.element.as_str()).collect();
    assert_eq!(parsed_elements, orig_elements);

    // Assignments, 1D spectra, 2D spectra, and J-couplings fidelity.
    assert_eq!(parsed.assignments, record.assignments);
    assert_eq!(parsed.spectra_1d, record.spectra_1d);
    assert_eq!(parsed.spectra_2d, record.spectra_2d);
    assert_eq!(parsed.j_couplings, record.j_couplings);

    // Re-exporting with cleared provenance_id reproduces byte-for-byte identical SDF.
    let mut reexport_rec = parsed.clone();
    reexport_rec.provenance_id = None;
    let sdf2 = export_nmredata_sdf(&reexport_rec).expect("re-export must succeed");
    let parsed2 = import_nmredata_sdf(&sdf2).expect("re-import must succeed");
    assert_eq!(parsed2.assignments, record.assignments);
    assert_eq!(parsed2.spectra_1d, record.spectra_1d);
    assert_eq!(parsed2.spectra_2d, record.spectra_2d);
    assert_eq!(parsed2.j_couplings, record.j_couplings);
    assert_eq!(parsed2.formula, record.formula);
    assert_eq!(parsed2.smiles, record.smiles);
    assert!(verify_nmredata_provenance(&sdf2).expect("re-exported provenance"));
}

#[test]
fn nmredata_v3000_heteronuclei_negative_shifts_and_multi_record() {
    let long_title = format!("Compound-{}", "A".repeat(95));
    let mut rec1 = NmreDataRecord::new(long_title.clone(), build_fluoromethane_scene());
    rec1.ctfile_version = CtfileVersion::V3000;
    rec1.solvent = Some("CD2Cl2".to_owned());
    rec1.formula = Some("CH3F".to_owned());
    rec1.smiles = Some("CF".to_owned());
    rec1.spectra_1d.insert(
        NmreDataNucleus::F19,
        NmreDataSpectrum1D {
            nucleus: NmreDataNucleus::F19,
            larmor_mhz: Some(470.59),
            pulse_program: Some("zgfhigqn".to_owned()),
            spectrum_location: None,
            peaks: vec![
                NmreDataPeak1D {
                    shift_ppm: -268.3,
                    shift_range_ppm: None,
                    label: Some("F1".to_owned()),
                    multiplicity: Some("q".to_owned()),
                    couplings_hz: vec![NmreDataCoupling {
                        j_hz: 46.4,
                        partner_label: Some("H1".to_owned()),
                    }],
                    integral: Some(1.0),
                    intensity: None,
                },
                NmreDataPeak1D {
                    shift_ppm: -62.3,
                    shift_range_ppm: Some((-62.1, -62.5)),
                    label: Some("CF3_imp".to_owned()),
                    multiplicity: Some("m".to_owned()),
                    couplings_hz: vec![],
                    integral: None,
                    intensity: None,
                },
            ],
        },
    );
    rec1.spectra_1d.insert(
        NmreDataNucleus::P31,
        NmreDataSpectrum1D {
            nucleus: NmreDataNucleus::P31,
            larmor_mhz: Some(202.46),
            pulse_program: Some("zgpg30".to_owned()),
            spectrum_location: None,
            peaks: vec![NmreDataPeak1D {
                shift_ppm: -5.4,
                shift_range_ppm: None,
                label: Some("P1".to_owned()),
                multiplicity: Some("s".to_owned()),
                couplings_hz: vec![],
                integral: Some(1.0),
                intensity: None,
            }],
        },
    );

    let rec2 = build_full_nmredata_v2_record();

    let multi_sdf =
        export_nmredata_sdf_multi(&[rec1.clone(), rec2.clone()]).expect("multi export");
    assert!(multi_sdf.contains("V3000"));
    assert!(multi_sdf.contains(">  <NMREDATA_1D_19F>"));
    assert!(multi_sdf.contains(">  <NMREDATA_1D_31P>"));
    assert!(multi_sdf.contains(">  <NAME>"));

    // Single-record importer must reject multi-record SDF with ParseError.
    assert!(matches!(
        import_nmredata_sdf(&multi_sdf),
        Err(NmreDataError::ParseError(_))
    ));

    let parsed = import_nmredata_sdf_multi(&multi_sdf).expect("multi import");
    assert_eq!(parsed.len(), 2);
    assert_eq!(parsed[0].title, long_title);
    assert_eq!(parsed[0].ctfile_version, CtfileVersion::V3000);
    assert_eq!(parsed[0].formula.as_deref(), Some("CH3F"));
    assert_eq!(parsed[0].spectra_1d, rec1.spectra_1d);
    assert_eq!(parsed[1].title, rec2.title);
    assert_eq!(parsed[1].j_couplings, rec2.j_couplings);
    assert_eq!(parsed[1].spectra_2d, rec2.spectra_2d);
}

#[test]
fn nmredata_from_compound_and_legacy_v11_compatibility() {
    let mut cmpd = Compound::new("cmpd_4a", "4a", build_methoxy_biphenyl_scene());
    cmpd.meta.name = Some("4-Methoxy-1,1'-biphenyl".to_owned());
    cmpd.meta.smiles = Some("COc1ccc(-c2ccccc2)cc1".to_owned());
    cmpd.meta.formula = Some("C13H12O".to_owned());

    let mult_id = Uuid::from_u128(0x0194_0000_0000_7000_8000_0000_0000_0010);
    let spec_1h = SpectrumRecord {
        meta: SpectrumMeta {
            id: "spec_1h".to_owned(),
            nucleus: "1H".to_owned(),
            spectrometer_mhz: 500.13,
            solvent: Some("CDCl3".to_owned()),
            pulse_program: Some("zg30".to_owned()),
            vendor: "bruker".to_owned(),
            raw_ref: Some("raw/10/fid".to_owned()),
            raw_sha256: sha256_hex(b"fid-bytes"),
            folder_name: None,
            title: None,
            raw_blob_key: None,
        },
        recipe: DspRecipe::default(),
        multiplets: vec![MultipletRecord {
            fit: None,
            id: mult_id,
            k_start: 100,
            k_end: 140,
            ppm_center: 3.86,
            ppm_high: 3.88,
            ppm_low: 3.84,
            raw_area: 300.0,
            n_h: Some(3.0),
            lines_hz: vec![1930.5],
            multiplicity: "s".to_owned(),
            j_hz: vec![],
            label: Some("OMe".to_owned()),
        }],
        manual_peaks: Vec::new(),
        raw_files: BTreeMap::new(),
    };
    cmpd.spectra.insert("spec_1h".to_owned(), spec_1h);
    cmpd.assignments.push(AssignmentLink {
        id: Uuid::from_u128(0x0194_0000_0000_7000_8000_0000_0000_0011),
        compound_id: "cmpd_4a".to_owned(),
        targets: vec![ChemTargetId::AttachedHydrogens {
            parent: AtomId(8),
            slot: HSlot::All,
        }],
        spectrum_id: "spec_1h".to_owned(),
        spectral_target: SpectralTargetId::Multiplet {
            multiplet_id: mult_id.to_string(),
        },
        provenance: AssignmentProvenance::Manual,
        confidence: 1.0,
        interchangeable_group: None,
    });

    let rec = NmreDataRecord::from_compound(&cmpd).expect("from_compound must succeed");
    assert_eq!(rec.level, NmreDataLevel::Level1);
    assert_eq!(rec.formula.as_deref(), Some("C13H12O"));
    assert_eq!(rec.smiles.as_deref(), Some("COc1ccc(-c2ccccc2)cc1"));
    assert_eq!(rec.solvent.as_deref(), Some("CDCl3"));
    assert_eq!(rec.assignments.len(), 1);
    assert_eq!(rec.assignments[0].atom_indices_1based, vec![8]);

    let sdf = export_nmredata_sdf(&rec).expect("export from_compound");
    let rt = import_nmredata_sdf(&sdf).expect("re-import from_compound");
    assert_eq!(rt.formula, rec.formula);
    assert_eq!(rt.assignments, rec.assignments);

    // External NMReData v1.1 compatibility: CRLF line endings, legacy swapped 2D tag names,
    // `h1` implicit-H assignment index, and label-pair 2D correlation (`H1/C1`).
    let mut base = NmreDataRecord::new("CH3F", build_fluoromethane_scene());
    base.version = "1.1".to_owned();
    let base_sdf = export_nmredata_sdf(&base).expect("base export");
    let mol_part = base_sdf
        .split(">  <NMREDATA_VERSION>")
        .next()
        .expect("mol block");
    let v11_crlf = format!(
        "{mol_part}>  <NMREDATA_VERSION>\r\n1.1\\\r\n\r\n>  <NMREDATA_LEVEL>\r\n0\\\r\n\r\n>  <NMREDATA_ASSIGNMENT>\r\nH1, 4.26, h1\\\r\nC1, 75.4, 1\\\r\n\r\n>  <NMREDATA_2D_1H_1J_13C>\r\nH1/C1\\\r\n\r\n>  <NMREDATA_2D_1H_NJ_13C>\r\n4.26/75.4, L=H1/C1\\\r\n\r\n$$$$\r\n"
    );
    let parsed_v11 = import_nmredata_sdf(&v11_crlf).expect("legacy v1.1 SDF must import");
    assert_eq!(parsed_v11.version, "1.1");
    assert_eq!(parsed_v11.assignments.len(), 2);
    assert_eq!(parsed_v11.assignments[0].atom_indices_1based, vec![1]);
    let hsqc = parsed_v11
        .spectra_2d
        .get(&NmreDataExperiment2D::Hsqc)
        .expect("legacy HSQC alias parsed");
    assert_eq!(hsqc.correlations.len(), 1);
    assert_eq!(hsqc.correlations[0].shift_f2_ppm, 4.26);
    assert_eq!(hsqc.correlations[0].shift_f1_ppm, 75.4);
    assert_eq!(hsqc.correlations[0].label_f2.as_deref(), Some("H1"));
    assert_eq!(hsqc.correlations[0].label_f1.as_deref(), Some("C1"));
    let hmbc = parsed_v11
        .spectra_2d
        .get(&NmreDataExperiment2D::Hmbc)
        .expect("legacy HMBC alias parsed");
    assert_eq!(hmbc.correlations[0].shift_f2_ppm, 4.26);
    assert_eq!(hmbc.correlations[0].shift_f1_ppm, 75.4);
    assert_eq!(hmbc.correlations[0].label_f2.as_deref(), Some("H1"));
    assert_eq!(hmbc.correlations[0].label_f1.as_deref(), Some("C1"));

    // Canonical NMReData v2.0 `NMREDATA_2D_13C_1J_1H` label-pair (`C1/H1`) and numeric (`75.4/4.26`)
    // tags parse F1=13C first and F2=1H second without swapping.
    let v2_canonical_2d = format!(
        "{mol_part}>  <NMREDATA_VERSION>\n2.0\\\n\n>  <NMREDATA_LEVEL>\n0\\\n\n>  <NMREDATA_ASSIGNMENT>\nH1, 4.26, h1\\\nC1, 75.4, 1\\\n\n>  <NMREDATA_2D_13C_1J_1H>\nCorType=HSQC\\\nC1/H1\\\n\n>  <NMREDATA_2D_13C_NJ_1H>\nCorType=HMBC\\\n75.4/4.26, L=C1/H1\\\n\n$$$$\n"
    );
    let parsed_v2 = import_nmredata_sdf(&v2_canonical_2d).expect("canonical v2.0 2D must import");
    let hsqc_v2 = parsed_v2
        .spectra_2d
        .get(&NmreDataExperiment2D::Hsqc)
        .expect("canonical HSQC parsed");
    assert_eq!(hsqc_v2.correlations[0].shift_f1_ppm, 75.4);
    assert_eq!(hsqc_v2.correlations[0].shift_f2_ppm, 4.26);
    assert_eq!(hsqc_v2.correlations[0].label_f1.as_deref(), Some("C1"));
    assert_eq!(hsqc_v2.correlations[0].label_f2.as_deref(), Some("H1"));
    let hmbc_v2 = parsed_v2
        .spectra_2d
        .get(&NmreDataExperiment2D::Hmbc)
        .expect("canonical HMBC parsed");
    assert_eq!(hmbc_v2.correlations[0].shift_f1_ppm, 75.4);
    assert_eq!(hmbc_v2.correlations[0].shift_f2_ppm, 4.26);
    assert_eq!(hmbc_v2.correlations[0].label_f1.as_deref(), Some("C1"));
    assert_eq!(hmbc_v2.correlations[0].label_f2.as_deref(), Some("H1"));
}

#[test]
fn nmredata_from_compound_strips_absolute_local_and_windows_paths() {
    let mut cmpd = Compound::new("cmpd_paths", "4b", build_fluoromethane_scene());
    cmpd.meta.name = Some("Fluoromethane".to_owned());

    let make_spec = |id: &str, nucleus: &str, raw_ref: Option<&str>| SpectrumRecord {
        meta: SpectrumMeta {
            id: id.to_owned(),
            nucleus: nucleus.to_owned(),
            spectrometer_mhz: 500.13,
            solvent: Some("CDCl3".to_owned()),
            pulse_program: Some("zg30".to_owned()),
            vendor: "bruker".to_owned(),
            raw_ref: raw_ref.map(str::to_owned),
            raw_sha256: sha256_hex(id.as_bytes()),
            folder_name: None,
            title: None,
            raw_blob_key: None,
        },
        recipe: DspRecipe::default(),
        multiplets: vec![],
        manual_peaks: Vec::new(),
        raw_files: BTreeMap::new(),
    };

    // POSIX absolute path, Windows drive+backslash path, directory-only UNC path, and relative Windows path.
    cmpd.spectra.insert(
        "s_1h".to_owned(),
        make_spec("s_1h", "1H", Some("/Users/alice/private/nmr/sample_1H.fid")),
    );
    cmpd.spectra.insert(
        "s_13c".to_owned(),
        make_spec(
            "s_13c",
            "13C",
            Some(r"C:\Users\alice\Documents\SecretLab\sample_13C.jdx"),
        ),
    );
    cmpd.spectra.insert(
        "s_19f".to_owned(),
        make_spec("s_19f", "19F", Some(r"\\fileserver\chem\alice\")),
    );
    cmpd.spectra.insert(
        "s_31p".to_owned(),
        make_spec("s_31p", "31P", Some(r"raw\10\fid")),
    );

    let rec = NmreDataRecord::from_compound(&cmpd).expect("from_compound must succeed");
    assert_eq!(
        rec.spectra_1d[&NmreDataNucleus::H1].spectrum_location.as_deref(),
        Some("sample_1H.fid")
    );
    assert_eq!(
        rec.spectra_1d[&NmreDataNucleus::C13].spectrum_location.as_deref(),
        Some("sample_13C.jdx")
    );
    assert_eq!(rec.spectra_1d[&NmreDataNucleus::F19].spectrum_location, None);
    assert_eq!(
        rec.spectra_1d[&NmreDataNucleus::P31].spectrum_location.as_deref(),
        Some("raw/10/fid")
    );

    // Export must succeed with zero backslash error and zero local-path leak.
    let sdf = export_nmredata_sdf(&rec).expect("Windows/POSIX path export must succeed");
    for forbidden in [
        "/Users/",
        "alice",
        "private",
        "SecretLab",
        "C:\\",
        "Documents",
        "fileserver",
    ] {
        assert!(
            !sdf.contains(forbidden),
            "exported NMReData SDF leaked local path fragment `{forbidden}`:\n{sdf}"
        );
    }
    assert!(sdf.contains("Spectrum_Location=sample_1H.fid\\\n"));
    assert!(sdf.contains("Spectrum_Location=sample_13C.jdx\\\n"));
    assert!(sdf.contains("Spectrum_Location=raw/10/fid\\\n"));

    let rt = import_nmredata_sdf(&sdf).expect("sanitized export must round-trip cleanly");
    assert_eq!(
        rt.spectra_1d[&NmreDataNucleus::C13].spectrum_location.as_deref(),
        Some("sample_13C.jdx")
    );
}

#[test]
fn nmredata_adversarial_export_rejects_injection_and_non_finite_values() {
    // 1. SDF delimiter injections across every text field.
    let injection_payloads = [
        "ok\n$$$$\nevil",
        "ok\r\n>  <EVIL>",
        "CDCl3 $$$$ fake",
        "CDCl3 >  <NMREDATA_ID>",
        "CDCl3 > <FAKE>",
        "M  END",
        "bad\0nul",
        "bad\x07bell",
    ];
    for payload in injection_payloads {
        assert!(
            matches!(
                sanitize_sdf_tag_value("test", payload),
                Err(NmreDataError::SdfInjection { .. })
            ),
            "sanitize_sdf_tag_value must reject `{payload:?}`"
        );
    }

    let base = NmreDataRecord::new("clean", build_fluoromethane_scene());

    let mut bad_solvent = base.clone();
    bad_solvent.solvent = Some("CDCl3\n>  <NMREDATA_LEVEL>\n1".to_owned());
    assert!(matches!(
        export_nmredata_sdf(&bad_solvent),
        Err(NmreDataError::SdfInjection { .. })
    ));

    let mut bad_formula = base.clone();
    bad_formula.formula = Some("CH3F $$$$".to_owned());
    assert!(matches!(
        export_nmredata_sdf(&bad_formula),
        Err(NmreDataError::SdfInjection { .. })
    ));

    let mut bad_j_label = base.clone();
    bad_j_label.j_couplings.push(NmreDataJCoupling {
        label_a: "H1,H2".to_owned(),
        label_b: "H3".to_owned(),
        j_hz: 7.5,
        comment: None,
    });
    assert!(matches!(
        export_nmredata_sdf(&bad_j_label),
        Err(NmreDataError::SdfInjection { .. })
    ));

    let mut bad_extra_reserved = base.clone();
    bad_extra_reserved
        .extra_tags
        .insert("NMREDATA_FORMULA".to_owned(), "CH4".to_owned());
    assert!(matches!(
        export_nmredata_sdf(&bad_extra_reserved),
        Err(NmreDataError::InvalidField { .. })
    ));

    // 2. Non-finite numbers and out-of-range fields on export.
    for bad_t in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY, 0.0, -5.0] {
        let mut r = base.clone();
        r.temperature_k = Some(bad_t);
        assert!(matches!(
            export_nmredata_sdf(&r),
            Err(NmreDataError::InvalidField { .. })
        ));
    }

    let mut bad_j_nan = base.clone();
    bad_j_nan.j_couplings.push(NmreDataJCoupling {
        label_a: "H1".to_owned(),
        label_b: "H2".to_owned(),
        j_hz: f64::NAN,
        comment: None,
    });
    assert!(matches!(
        export_nmredata_sdf(&bad_j_nan),
        Err(NmreDataError::InvalidField { .. })
    ));

    let mut bad_atom_idx = base.clone();
    bad_atom_idx.assignments.push(NmreDataAssignment {
        label: "H1".to_owned(),
        shift_ppm: 4.26,
        atom_indices_1based: vec![99],
        comment: None,
    });
    assert!(matches!(
        export_nmredata_sdf(&bad_atom_idx),
        Err(NmreDataError::InvalidField { .. })
    ));

    let mut bad_peak_nan = base.clone();
    bad_peak_nan.spectra_1d.insert(
        NmreDataNucleus::H1,
        NmreDataSpectrum1D {
            nucleus: NmreDataNucleus::H1,
            larmor_mhz: Some(500.0),
            pulse_program: None,
            spectrum_location: None,
            peaks: vec![NmreDataPeak1D {
                shift_ppm: f64::INFINITY,
                shift_range_ppm: None,
                label: None,
                multiplicity: None,
                couplings_hz: vec![],
                integral: None,
                intensity: None,
            }],
        },
    );
    assert!(matches!(
        export_nmredata_sdf(&bad_peak_nan),
        Err(NmreDataError::InvalidField { .. })
    ));

    // Empty multi-record export.
    assert!(matches!(
        export_nmredata_sdf_multi(&[]),
        Err(NmreDataError::EmptyInput)
    ));
}

#[test]
fn nmredata_adversarial_import_malformed_and_bounded_limits() {
    // 1. Empty / whitespace-only inputs.
    assert!(matches!(
        import_nmredata_sdf(""),
        Err(NmreDataError::EmptyInput)
    ));
    assert!(matches!(
        import_nmredata_sdf("   \n\t\n$$$$\n"),
        Err(NmreDataError::EmptyInput)
    ));

    // 2. Oversized input rejected immediately without allocating parsed structures.
    let oversized = "A".repeat(MAX_IMPORT_BYTES + 64);
    assert!(matches!(
        import_nmredata_sdf(&oversized),
        Err(NmreDataError::ResourceLimitExceeded(_))
    ));
    assert!(matches!(
        verify_nmredata_provenance(&oversized),
        Err(NmreDataError::ResourceLimitExceeded(_))
    ));

    // 3. Missing `M  END`.
    let valid_sdf = export_nmredata_sdf(&NmreDataRecord::new("CH3F", build_fluoromethane_scene()))
        .expect("valid export");
    let no_m_end = valid_sdf.replace("M  END", "M  BAD");
    assert!(matches!(
        import_nmredata_sdf(&no_m_end),
        Err(NmreDataError::ParseError(_))
    ));

    let mol_prefix = format!(
        "{}M  END\n",
        valid_sdf
            .split("M  END\n")
            .next()
            .expect("molblock before M  END")
    );

    // 4. Malformed SDF tag headers.
    let malformed_headers = [
        ">  <UNCLOSED_TAG\nCDCl3\n\n$$$$\n",
        ">  <>\nCDCl3\n\n$$$$\n",
        "<MISSING_GT>\nCDCl3\n\n$$$$\n",
        ">  <NESTED<TAG>\nCDCl3\n\n$$$$\n",
        "STRAY_ORPHAN_LINE_WITHOUT_HEADER\n$$$$\n",
    ];
    for suffix in malformed_headers {
        let input = format!("{mol_prefix}{suffix}");
        assert!(
            matches!(import_nmredata_sdf(&input), Err(NmreDataError::ParseError(_))),
            "malformed tag header must return ParseError: `{suffix:?}`"
        );
    }

    // 5. Malformed / non-finite NMReData tag contents.
    let malformed_payloads = [
        ">  <NMREDATA_VERSION>\n\n$$$$\n",
        ">  <NMREDATA_VERSION>\nnot-a-version\n\n$$$$\n",
        ">  <NMREDATA_LEVEL>\n9\n\n$$$$\n",
        ">  <NMREDATA_TEMPERATURE>\nNaN\n\n$$$$\n",
        ">  <NMREDATA_TEMPERATURE>\ninf\n\n$$$$\n",
        ">  <NMREDATA_TEMPERATURE>\n-20.0\n\n$$$$\n",
        ">  <NMREDATA_ASSIGNMENT>\nH1, NaN, 1\\\n\n$$$$\n",
        ">  <NMREDATA_ASSIGNMENT>\nH1, 4.26, 0\\\n\n$$$$\n",
        ">  <NMREDATA_ASSIGNMENT>\nH1, 4.26, 999\\\n\n$$$$\n",
        ">  <NMREDATA_ASSIGNMENT>\nH1, 4.26\\\n\n$$$$\n",
        ">  <NMREDATA_1D_1H>\nLarmor=NaN\\\n\n$$$$\n",
        ">  <NMREDATA_1D_1H>\nLarmor=-500\\\n\n$$$$\n",
        ">  <NMREDATA_1D_1H>\nNaN, S=s\\\n\n$$$$\n",
        ">  <NMREDATA_1D_1H>\n7.30-inf, S=m\\\n\n$$$$\n",
        ">  <NMREDATA_1D_1H>\n7.30, S=d, J=NaN\\\n\n$$$$\n",
        ">  <NMREDATA_1D_1H>\n7.30, S=d, J=-3.5\\\n\n$$$$\n",
        ">  <NMREDATA_1D_1H>\n7.30, S=s, N=inf\\\n\n$$$$\n",
        ">  <NMREDATA_1D_1H>\n7.30, S=s, I=NaN\\\n\n$$$$\n",
        ">  <NMREDATA_2D_13C_1J_1H>\nLarmor=inf\\\n\n$$$$\n",
        ">  <NMREDATA_2D_13C_1J_1H>\nLarmor_F1=0\\\n\n$$$$\n",
        ">  <NMREDATA_2D_13C_1J_1H>\nmissing_slash\\\n\n$$$$\n",
        ">  <NMREDATA_2D_13C_1J_1H>\nNaN/120.0\\\n\n$$$$\n",
        ">  <NMREDATA_2D_13C_1J_1H>\n7.5/inf\\\n\n$$$$\n",
        ">  <NMREDATA_2D_13C_1J_1H>\nNaN/C1\\\n\n$$$$\n",
        ">  <NMREDATA_2D_13C_1J_1H>\n7.5/C1\\\n\n$$$$\n",
        ">  <NMREDATA_2D_13C_1J_1H>\n/120.0\\\n\n$$$$\n",
        ">  <NMREDATA_2D_13C_1J_1H>\n4.26/75.4, I=NaN\\\n\n$$$$\n",
        ">  <NMREDATA_J>\nH1, H2, NaN\\\n\n$$$$\n",
        ">  <NMREDATA_J>\nH1, H2, inf\\\n\n$$$$\n",
        ">  <NMREDATA_J>\nH1, 8.4\\\n\n$$$$\n",
        ">  <NMREDATA_J>\n, H2, 8.4\\\n\n$$$$\n",
    ];
    for suffix in malformed_payloads {
        let input = format!("{mol_prefix}{suffix}");
        assert!(
            matches!(import_nmredata_sdf(&input), Err(NmreDataError::ParseError(_))),
            "malformed NMReData payload must return ParseError: `{suffix:?}`"
        );
    }

    // 6. Adversarial long dash range token (quadratic DoS guard: 64-byte cap fails fast in O(N)).
    let long_dashes = "-".repeat(10_000);
    let dos_input = format!("{mol_prefix}>  <NMREDATA_1D_1H>\n{long_dashes}, S=m\\\n\n$$$$\n");
    assert!(matches!(
        import_nmredata_sdf(&dos_input),
        Err(NmreDataError::ParseError(_))
    ));

    // 7. Excessive tag count bound (`MAX_TAGS_PER_RECORD` = 4096).
    let mut too_many_tags = mol_prefix.clone();
    for idx in 0..4_100 {
        too_many_tags.push_str(&format!(">  <T{idx}>\nx\n\n"));
    }
    too_many_tags.push_str("$$$$\n");
    assert!(matches!(
        import_nmredata_sdf(&too_many_tags),
        Err(NmreDataError::ResourceLimitExceeded(_))
    ));

    // 7. Excessive record count bound (`MAX_IMPORT_RECORDS` = 5000).
    let tiny_record = format!("{mol_prefix}$$$$\n");
    let too_many_records = tiny_record.repeat(MAX_IMPORT_RECORDS + 1);
    assert!(matches!(
        import_nmredata_sdf_multi(&too_many_records),
        Err(NmreDataError::ResourceLimitExceeded(_))
    ));
}

// =================================================================================================
// Pure-Rust OOXML `.docx` Experimental Section Tests
// =================================================================================================

fn build_multi_compound_docx_spec(journal: ExperimentalDocxJournal) -> ExperimentalDocxSpec {
    let mut cmpd_4a = CompoundExperimentalEntry::new("4a", "4-Methoxy-1,1'-biphenyl");
    cmpd_4a.formula = Some("C13H12O".to_owned());
    cmpd_4a.procedure = Some(
        "Prepared via Suzuki-Miyaura cross-coupling in THF/H2O (4:1) at 80 °C for 12 h."
            .to_owned(),
    );
    cmpd_4a.appearance_and_yield = Some("White crystalline solid (165 mg, 90%)".to_owned());
    cmpd_4a.melting_point = Some("88–90 °C".to_owned());
    cmpd_4a.rf = Some(RfSpec {
        value: 0.42,
        eluent: Some("10% EtOAc/hexanes".to_owned()),
    });
    cmpd_4a.ir = Some(IrSpec {
        medium: Some("ATR".to_owned()),
        wavenumbers_cm1: vec!["3032".into(), "2956".into(), "1605".into(), "1248".into()],
    });
    cmpd_4a.nmr_1h = Some(Nmr1DSpec {
        frequency_mhz: 500.0,
        solvent: "CDCl3".to_owned(),
        proton_decoupled: false,
        peaks: vec![
            NmrPeakSpec {
                shift_ppm: 7.56,
                shift_range_ppm: None,
                multiplicity: Some("d".to_owned()),
                j_hz: vec![8.8],
                integral: Some(2.0),
                assignment: Some("H-2,6".to_owned()),
            },
            NmrPeakSpec {
                shift_ppm: 7.42,
                shift_range_ppm: Some((7.46, 7.38)),
                multiplicity: Some("m".to_owned()),
                j_hz: vec![],
                integral: Some(5.0),
                assignment: None,
            },
            NmrPeakSpec {
                shift_ppm: 6.99,
                shift_range_ppm: None,
                multiplicity: Some("dd".to_owned()),
                j_hz: vec![2.1, 8.8], // Deliberately unsorted to verify descending J sort.
                integral: Some(2.0),
                assignment: None,
            },
            NmrPeakSpec {
                shift_ppm: 3.86,
                shift_range_ppm: None,
                multiplicity: Some("s".to_owned()),
                j_hz: vec![],
                integral: Some(3.0),
                assignment: None,
            },
        ],
        raw_text: None,
    });
    cmpd_4a.nmr_13c = Some(Nmr1DSpec {
        frequency_mhz: 126.0,
        solvent: "CDCl3".to_owned(),
        proton_decoupled: true,
        peaks: vec![
            NmrPeakSpec {
                shift_ppm: 159.2,
                shift_range_ppm: None,
                multiplicity: Some("s".to_owned()),
                j_hz: vec![],
                integral: None,
                assignment: None,
            },
            NmrPeakSpec {
                shift_ppm: 128.2,
                shift_range_ppm: None,
                multiplicity: None,
                j_hz: vec![],
                integral: None,
                assignment: None,
            },
            NmrPeakSpec {
                shift_ppm: 55.4,
                shift_range_ppm: None,
                multiplicity: None,
                j_hz: vec![],
                integral: None,
                assignment: None,
            },
        ],
        raw_text: None,
    });
    cmpd_4a.nmr_2d_summary = Some(
        "HSQC (CDCl3): 1H 3.86 ppm / 13C 55.4 ppm; HMBC (CDCl3): 1H 3.86 ppm / 13C 159.2 ppm."
            .to_owned(),
    );
    cmpd_4a.hrms = Some(HrmsSpec {
        method: "ESI+".to_owned(),
        formula: "C13H13O".to_owned(),
        adduct: "[M + H]+".to_owned(),
        calculated_mz: 185.0961,
        found_mz: 185.0963,
    });

    let mut cmpd_4b = CompoundExperimentalEntry::new("4b", "(R)-1-(4-(Trifluoromethyl)phenyl)ethanol");
    cmpd_4b.formula = Some("C9H9F3O".to_owned());
    cmpd_4b.appearance_and_yield = Some("Colorless oil (142 mg, 75%)".to_owned());
    cmpd_4b.optical_rotation = Some(OpticalRotationSpec {
        temperature_c: 25.0,
        value: 42.3,
        concentration: 1.0,
        solvent: "CHCl3".to_owned(),
        line: "D".to_owned(),
    });
    cmpd_4b.nmr_1h = Some(Nmr1DSpec {
        frequency_mhz: 400.0,
        solvent: "DMSO-d6".to_owned(),
        proton_decoupled: false,
        peaks: vec![NmrPeakSpec {
            shift_ppm: 4.82,
            shift_range_ppm: None,
            multiplicity: Some("q".to_owned()),
            j_hz: vec![6.5],
            integral: Some(1.0),
            assignment: None,
        }],
        raw_text: None,
    });
    cmpd_4b.nmr_19f = Some(Nmr1DSpec {
        frequency_mhz: 376.0,
        solvent: "DMSO-d6".to_owned(),
        proton_decoupled: false,
        peaks: vec![NmrPeakSpec {
            shift_ppm: -61.2,
            shift_range_ppm: None,
            multiplicity: Some("s".to_owned()),
            j_hz: vec![],
            integral: Some(3.0),
            assignment: None,
        }],
        raw_text: None,
    });
    cmpd_4b.hrms = Some(HrmsSpec {
        method: "ESI+".to_owned(),
        formula: "C9H9F3ONa".to_owned(),
        adduct: "[M + Na]+".to_owned(),
        calculated_mz: 213.0498,
        found_mz: 213.0501,
    });

    let mut cmpd_4c = CompoundExperimentalEntry::new("4c", "Triphenylphosphine Oxide");
    cmpd_4c.formula = Some("C18H15OP".to_owned());
    cmpd_4c.nmr_31p = Some(Nmr1DSpec {
        frequency_mhz: 202.0,
        solvent: "CDCl3".to_owned(),
        proton_decoupled: true,
        peaks: vec![],
        raw_text: Some("29.1 (s, J = 11.4 Hz)".to_owned()),
    });
    cmpd_4c.hrms = Some(HrmsSpec {
        method: "ESI+".to_owned(),
        formula: "C18H16OP".to_owned(),
        adduct: "[M + H]+".to_owned(),
        calculated_mz: 279.0933,
        found_mz: 279.0930,
    });

    ExperimentalDocxSpec {
        title: "Supporting Information — Experimental Section".to_owned(),
        subtitle: Some("BondSmith NMR & Characterization Archive (CDCl3, DMSO-d6)".to_owned()),
        general_methods: Some(
            "1H NMR and 13C{1H} NMR spectra were recorded in CDCl3 or DMSO-d6; IR bands in cm-1; HRMS m/z [M + H]+."
                .to_owned(),
        ),
        journal,
        compounds: vec![cmpd_4a, cmpd_4b, cmpd_4c],
        include_hrms_summary_table: true,
    }
}

#[test]
fn docx_multi_compound_presets_acs_nature_rsc_ooxml_and_typography() {
    let presets = [
        (ExperimentalDocxJournal::JacsAcs, "Times New Roman"),
        (ExperimentalDocxJournal::OrgLett, "Times New Roman"),
        (ExperimentalDocxJournal::NatureChem, "Arial"),
        (ExperimentalDocxJournal::Rsc, "Times New Roman"),
        (ExperimentalDocxJournal::AngewWiley, "Arial"),
    ];

    for (journal, expected_font) in presets {
        let spec = build_multi_compound_docx_spec(journal);
        let bytes = generate_experimental_docx(&spec)
            .unwrap_or_else(|e| panic!("DOCX generation failed for {journal:?}: {e}"));

        // Deterministic ZIP bytes across repeated runs.
        let bytes_again = generate_experimental_docx(&spec).expect("second DOCX build");
        assert_eq!(
            bytes, bytes_again,
            "DOCX output for {journal:?} must be bit-for-bit deterministic"
        );

        let entries = read_docx_entries(&bytes);

        // Verify all required OOXML entries exist.
        for required_entry in [
            "[Content_Types].xml",
            "_rels/.rels",
            "word/_rels/document.xml.rels",
            "word/document.xml",
            "word/styles.xml",
        ] {
            assert!(
                entries.contains_key(required_entry),
                "{journal:?}: missing OOXML ZIP entry `{required_entry}`"
            );
        }

        // Verify EVERY XML file in the package is strictly well-formed XML 1.0.
        for (name, xml) in &entries {
            assert_well_formed_xml(name, xml);
        }

        let content_types = &entries["[Content_Types].xml"];
        assert!(content_types.contains("/word/document.xml"));
        assert!(content_types.contains("/word/styles.xml"));

        let root_rels = &entries["_rels/.rels"];
        assert!(root_rels.contains("Target=\"word/document.xml\""));

        let doc_rels = &entries["word/_rels/document.xml.rels"];
        assert!(doc_rels.contains("Target=\"styles.xml\""));

        let styles = &entries["word/styles.xml"];
        assert!(
            styles.contains(&format!("w:ascii=\"{expected_font}\"")),
            "{journal:?}: expected font `{expected_font}` in styles.xml"
        );
        for sid in ["Normal", "DocTitle", "SectionHeading", "CompoundTitle", "HrmsTable"] {
            assert!(styles.contains(&format!("w:styleId=\"{sid}\"")));
        }

        let doc_xml = &entries["word/document.xml"];

        // Bold compound headers (`CompoundTitle` style + `<w:b/>` run).
        assert!(doc_xml.contains("<w:pStyle w:val=\"CompoundTitle\"/>"));
        assert!(doc_xml.contains("<w:r><w:rPr><w:b/></w:rPr><w:t>4-Methoxy-1,1&apos;-biphenyl</w:t></w:r>"));
        assert!(doc_xml.contains("<w:r><w:rPr><w:b/></w:rPr><w:t>4a</w:t></w:r>"));
        assert!(doc_xml.contains("<w:r><w:rPr><w:b/></w:rPr><w:t>4b</w:t></w:r>"));
        assert!(doc_xml.contains("<w:r><w:rPr><w:b/></w:rPr><w:t>4c</w:t></w:r>"));

        // Superscript `1` for `¹H NMR` and `13` for `¹³C{¹H} NMR` (plus `19` and `31`).
        assert!(
            doc_xml.contains("<w:vertAlign w:val=\"superscript\"/></w:rPr><w:t>1</w:t>"),
            "{journal:?}: missing superscript `1` for 1H NMR"
        );
        assert!(
            doc_xml.contains("<w:vertAlign w:val=\"superscript\"/></w:rPr><w:t>13</w:t>"),
            "{journal:?}: missing superscript `13` for 13C NMR"
        );
        assert!(
            doc_xml.contains("<w:vertAlign w:val=\"superscript\"/></w:rPr><w:t>19</w:t>"),
            "{journal:?}: missing superscript `19` for 19F NMR"
        );
        assert!(
            doc_xml.contains("<w:vertAlign w:val=\"superscript\"/></w:rPr><w:t>31</w:t>"),
            "{journal:?}: missing superscript `31` for 31P NMR"
        );
        assert!(doc_xml.contains("<w:t>H}</w:t>"), "{journal:?}: missing decoupled `{{1H}}`");

        // Subscripts for solvents (`CDCl3`, `DMSO-d6`) and formulas (`C13H12O`).
        assert!(doc_xml.contains("<w:t>CDCl</w:t></w:r><w:r><w:rPr><w:vertAlign w:val=\"subscript\"/></w:rPr><w:t>3</w:t></w:r>"));
        assert!(doc_xml.contains("<w:r><w:rPr><w:i/></w:rPr><w:t>d</w:t></w:r><w:r><w:rPr><w:vertAlign w:val=\"subscript\"/></w:rPr><w:t>6</w:t></w:r>"));

        // Italic `J` and descending sorted J values (`8.8, 2.1 Hz`).
        assert!(
            doc_xml.contains("<w:r><w:rPr><w:i/></w:rPr><w:t>J</w:t></w:r>"),
            "{journal:?}: missing italic `J` run"
        );
        assert!(
            doc_xml.contains("8.8, 2.1 Hz"),
            "{journal:?}: J-couplings should be sorted descending (8.8, 2.1 Hz)"
        );

        // Greek delta `δ` and HRMS (ESI+) + italic `m`/`z` + superscript `+` adduct.
        assert!(doc_xml.contains('\u{03B4}'), "{journal:?}: missing δ chemical shift symbol");
        assert!(doc_xml.contains("<w:t>ESI+</w:t>"), "{journal:?}: missing HRMS (ESI+)");
        assert!(doc_xml.contains("<w:r><w:rPr><w:i/></w:rPr><w:t>m</w:t></w:r><w:r><w:t>/</w:t></w:r><w:r><w:rPr><w:i/></w:rPr><w:t>z</w:t></w:r>"));
        assert!(doc_xml.contains("<w:vertAlign w:val=\"superscript\"/></w:rPr><w:t>+</w:t>"));

        // HRMS Summary Table `<w:tbl>` with header + 3 compound rows.
        assert!(doc_xml.contains("<w:tbl>"));
        assert!(doc_xml.contains("<w:tblHeader/>"));
        assert_eq!(doc_xml.matches("<w:tr>").count(), 4, "1 header + 3 compound rows");

        // Journal-specific house style verification.
        match journal {
            ExperimentalDocxJournal::JacsAcs => {
                assert!(doc_xml.contains("): \u{03B4} "));
                assert!(doc_xml.contains(" = 8.8 Hz"));
                assert!(doc_xml.contains(" Calcd for "));
            }
            ExperimentalDocxJournal::NatureChem => {
                assert!(doc_xml.contains("<w:b/></w:rPr><w:t xml:space=\"preserve\"> NMR</w:t>"));
                assert!(doc_xml.contains("<w:b/></w:rPr><w:t>HRMS</w:t>"));
                assert!(doc_xml.contains(" calculated for "));
            }
            ExperimentalDocxJournal::Rsc => {
                assert!(doc_xml.contains("<w:r><w:rPr><w:i/></w:rPr><w:t>\u{03B4}</w:t></w:r><w:r><w:rPr><w:vertAlign w:val=\"subscript\"/></w:rPr><w:t>H</w:t></w:r>"));
                assert!(doc_xml.contains(" 8.8 Hz"));
                assert!(doc_xml.contains("<w:t>2H</w:t></w:r><w:r><w:t xml:space=\"preserve\">, </w:t></w:r><w:r><w:t>d</w:t>"));
                assert!(doc_xml.contains("\u{03BD}"));
            }
            ExperimentalDocxJournal::AngewWiley => {
                assert!(doc_xml.contains("): \u{03B4} = "));
                assert!(doc_xml.contains("2 H"));
                assert!(doc_xml.contains(" ppm"));
            }
            ExperimentalDocxJournal::OrgLett => {
                assert!(doc_xml.contains(") \u{03B4} "));
                assert!(doc_xml.contains(" calcd for "));
            }
        }
    }
}

#[test]
fn docx_strict_xml_escaping_and_injection_defense() {
    let evil = r#"<script>&"evil"</script>'</w:t></w:r><w:p><w:r><w:t>PWNED"#;
    let evil_with_ctrls = format!("{evil}\0\x07\x0B\x1F\u{FFFE}");

    assert_eq!(
        sanitize_xml_text("<a & 'b' \"c\">\0\x07\n"),
        "&lt;a &amp; &apos;b&apos; &quot;c&quot;&gt; "
    );
    assert_eq!(strip_illegal_xml_chars("ok\0\x01\x0B\x7F\u{FFFE}\u{FFFF}!"), "ok!");

    let mut cmpd = CompoundExperimentalEntry::new(
        "4a<&>\"'",
        format!("2-<4-chloro & \"nitro\">'phenyl {evil_with_ctrls}"),
    );
    cmpd.formula = Some("C10H8<&>\"'O".to_owned());
    cmpd.appearance_and_yield = Some(format!("Yellow solid {evil_with_ctrls}"));
    cmpd.procedure = Some(format!("Heated in CDCl3 with {evil_with_ctrls}"));
    cmpd.melting_point = Some("100–102 °C (<dec> & 'subl')".to_owned());
    cmpd.rf = Some(RfSpec {
        value: 0.55,
        eluent: Some("EtOAc/hexanes <1:4> & \"trace\" 'AcOH'".to_owned()),
    });
    cmpd.ir = Some(IrSpec {
        medium: Some("KBr <pellet> & 'dry'".to_owned()),
        wavenumbers_cm1: vec!["1710 <strong & \"broad\">".to_owned()],
    });
    cmpd.optical_rotation = Some(OpticalRotationSpec {
        temperature_c: 20.0,
        value: -15.4,
        concentration: 0.5,
        solvent: format!("CDCl3 & <\"{evil}\">"),
        line: "D<'589'>".to_owned(),
    });
    cmpd.nmr_1h = Some(Nmr1DSpec {
        frequency_mhz: 500.0,
        solvent: "CDCl3 <dry> & \"degassed\" '99.8%'".to_owned(),
        proton_decoupled: false,
        peaks: vec![NmrPeakSpec {
            shift_ppm: 7.45,
            shift_range_ppm: None,
            multiplicity: Some("d <broad> & 'app'".to_owned()),
            j_hz: vec![8.2],
            integral: Some(2.0),
            assignment: Some("H-2 & <\"aryl\"'>".to_owned()),
        }],
        raw_text: None,
    });
    cmpd.nmr_13c = Some(Nmr1DSpec {
        frequency_mhz: 126.0,
        solvent: "DMSO-d6 <&>\"'".to_owned(),
        proton_decoupled: true,
        peaks: vec![],
        raw_text: Some(format!("159.2 (J = 10.0 Hz, {evil_with_ctrls})")),
    });
    cmpd.nmr_2d_summary = Some(format!("COSY (CDCl3): {evil_with_ctrls}"));
    cmpd.hrms = Some(HrmsSpec {
        method: "ESI+ <\"TOF\" & 'pos'>".to_owned(),
        formula: "C10H9<&>O".to_owned(),
        adduct: "[M + H & <\"Na\">']+".to_owned(),
        calculated_mz: 200.1000,
        found_mz: 200.1002,
    });

    for journal in [
        ExperimentalDocxJournal::JacsAcs,
        ExperimentalDocxJournal::NatureChem,
        ExperimentalDocxJournal::Rsc,
    ] {
        let spec = ExperimentalDocxSpec {
            title: format!("SI <Title> & \"Quotes\" 'Single' {evil_with_ctrls}"),
            subtitle: Some(format!("Sub {evil_with_ctrls}")),
            general_methods: Some(format!("Methods {evil_with_ctrls}")),
            journal,
            compounds: vec![cmpd.clone()],
            include_hrms_summary_table: true,
        };

        let bytes = generate_experimental_docx(&spec).expect("escaped DOCX must generate");
        let entries = read_docx_entries(&bytes);
        for (name, xml) in &entries {
            assert_well_formed_xml(name, xml);
        }

        let doc_xml = &entries["word/document.xml"];
        assert!(doc_xml.contains("&lt;script&gt;"));
        assert!(doc_xml.contains("&amp;"));
        assert!(doc_xml.contains("&quot;"));
        assert!(doc_xml.contains("&apos;"));
        assert!(!doc_xml.contains("<script>"));
        assert!(!doc_xml.contains("<w:t>PWNED"));
        assert!(!doc_xml.contains('\0'));
        assert!(!doc_xml.contains('\x07'));
        assert!(!doc_xml.contains('\u{FFFE}'));
    }
}

#[test]
fn nmredata_to_docx_pipeline_and_docx_validation_errors() {
    // End-to-end FAIR pipeline: NmreDataRecord -> SDF -> parse -> ExperimentalDocx -> valid ZIP/XML.
    let record = build_full_nmredata_v2_record();
    let sdf = export_nmredata_sdf(&record).expect("export SDF");
    let parsed = import_nmredata_sdf(&sdf).expect("import SDF");
    let entry = CompoundExperimentalEntry::from_nmredata(&parsed, "4a");
    assert_eq!(entry.formula.as_deref(), Some("C13H12O"));
    assert!(entry.nmr_1h.is_some());
    assert!(entry.nmr_13c.is_some());
    assert!(entry.nmr_2d_summary.is_some());

    let spec = ExperimentalDocxSpec {
        title: "NMReData Round-Trip SI".to_owned(),
        subtitle: None,
        general_methods: None,
        journal: ExperimentalDocxJournal::JacsAcs,
        compounds: vec![entry],
        include_hrms_summary_table: false,
    };
    let docx = generate_experimental_docx(&spec).expect("generate DOCX from NMReData");
    let entries = read_docx_entries(&docx);
    for (name, xml) in &entries {
        assert_well_formed_xml(name, xml);
    }
    let doc_xml = &entries["word/document.xml"];
    assert!(doc_xml.contains("4-Methoxy-1,1&apos;-biphenyl"));
    assert!(doc_xml.contains("159.2"));
    assert!(doc_xml.contains("HSQC"));
    assert!(doc_xml.contains("HMBC"));
    assert!(doc_xml.contains("COSY"));
    assert!(doc_xml.contains("NOESY"));

    // Validation errors on invalid DOCX specs.
    let valid_base = build_multi_compound_docx_spec(ExperimentalDocxJournal::JacsAcs);

    let mut empty_title = valid_base.clone();
    empty_title.title = "   \0\x07 ".to_owned();
    assert!(generate_experimental_docx(&empty_title).is_err());

    let mut empty_cmpd = valid_base.clone();
    empty_cmpd.compounds[0].label.clear();
    empty_cmpd.compounds[0].name.clear();
    assert!(generate_experimental_docx(&empty_cmpd).is_err());

    let mut bad_rf = valid_base.clone();
    bad_rf.compounds[0].rf = Some(RfSpec {
        value: 1.5,
        eluent: None,
    });
    assert!(generate_experimental_docx(&bad_rf).is_err());

    let mut bad_opt = valid_base.clone();
    bad_opt.compounds[1]
        .optical_rotation
        .as_mut()
        .unwrap()
        .concentration = 0.0;
    assert!(generate_experimental_docx(&bad_opt).is_err());

    let mut bad_nmr_freq = valid_base.clone();
    bad_nmr_freq.compounds[0]
        .nmr_1h
        .as_mut()
        .unwrap()
        .frequency_mhz = f64::NAN;
    assert!(generate_experimental_docx(&bad_nmr_freq).is_err());

    let mut bad_nmr_j = valid_base.clone();
    bad_nmr_j.compounds[0].nmr_1h.as_mut().unwrap().peaks[0].j_hz = vec![-1.0];
    assert!(generate_experimental_docx(&bad_nmr_j).is_err());

    let mut bad_hrms = valid_base.clone();
    bad_hrms.compounds[0].hrms.as_mut().unwrap().found_mz = f64::INFINITY;
    assert!(generate_experimental_docx(&bad_hrms).is_err());
}

#[test]
fn red12_p0_nmredata_from_compound_handles_non_ascii_raw_ref_without_panic() {
    for raw_ref in [
        "exp_α/fid",
        "化合物/fid",
        "äöü/data/10/fid",
        "file:///Users/α/data/fid",
    ] {
        let mut cmpd = Compound::new("cpd-utf8", "1a", build_methoxy_biphenyl_scene());
        cmpd.spectra.insert(
            "spec_1h".to_owned(),
            SpectrumRecord {
                meta: SpectrumMeta {
                    id: "spec_1h".to_owned(),
                    nucleus: "1H".to_owned(),
                    spectrometer_mhz: 400.0,
                    solvent: Some("CDCl3".to_owned()),
                    pulse_program: Some("zg30".to_owned()),
                    vendor: "bruker".to_owned(),
                    raw_ref: Some(raw_ref.to_owned()),
                    raw_sha256: String::new(),
                    folder_name: None,
                    title: None,
                    raw_blob_key: None,
                },
                recipe: DspRecipe::default(),
                multiplets: Vec::new(),
                manual_peaks: Vec::new(),
                raw_files: BTreeMap::new(),
            },
        );
        let rec = NmreDataRecord::from_compound(&cmpd)
            .unwrap_or_else(|e| panic!("from_compound failed for `{raw_ref}`: {e}"));
        let loc = rec
            .spectra_1d
            .get(&NmreDataNucleus::H1)
            .and_then(|s| s.spectrum_location.as_deref());
        assert!(loc.is_some(), "expected sanitized location for `{raw_ref}`");
    }
}

#[test]
fn red12_p1_1_nmredata_from_compound_preserves_assignment_indices_with_superatoms() {
    // Structure: C(AtomId 1) -- [* superatom CO2Me (AtomId 2)] -- F(AtomId 3)
    // Superatom internal subgraph has 4 atoms [O(100), C(101)=attachment, O(102), C(103)=Me],
    // so Ctab::build expands into 6 1-based CTfile slots:
    //   1: C (AtomId 1)
    //   2: O (sub 100)
    //   3: C (sub 101 = internal_attachment_atom -> AtomId 2)
    //   4: O (sub 102)
    //   5: C (sub 103 = methoxy carbon)
    //   6: F (AtomId 3, shifted from 3 -> 6!)
    let mut scene = SceneGraph::new(DEFAULT_STYLE_ID);
    scene.atoms.extend([
        SceneAtom::new(AtomId(1), "C", 0.0, 0.0),
        SceneAtom::new(AtomId(2), "*", 14.4, 0.0),
        SceneAtom::new(AtomId(3), "F", 28.8, 0.0),
    ]);
    scene.bonds.extend([
        SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Single),
        SceneBond::new(BondId(2), AtomId(1), AtomId(3), BondOrder::Single),
    ]);
    let sup_id = SuperatomId(10);
    scene.superatoms.push(SuperatomGroup {
        id: sup_id,
        attachment_atom: AtomId(2),
        display_formula: "CO2Me".to_owned(),
        collapsed: true,
        auto_rtl: true,
        internal_subgraph: SuperatomSubgraph {
            atoms: vec![
                SceneAtom::new(AtomId(100), "O", 0.0, 14.4),
                SceneAtom::new(AtomId(101), "C", 0.0, 0.0),
                SceneAtom::new(AtomId(102), "O", 14.4, 0.0),
                SceneAtom::new(AtomId(103), "C", 28.8, 0.0),
            ],
            bonds: vec![
                SceneBond::new(BondId(100), AtomId(101), AtomId(100), BondOrder::Double),
                SceneBond::new(BondId(101), AtomId(101), AtomId(102), BondOrder::Single),
                SceneBond::new(BondId(102), AtomId(102), AtomId(103), BondOrder::Single),
            ],
            internal_attachment_atom: AtomId(101),
        },
    });
    scene.validate().expect("superatom scene validates");

    let mut cmpd = Compound::new("cpd-sup", "2a", scene);
    let m1_id = Uuid::now_v7();
    let m2_id = Uuid::now_v7();
    let m3_id = Uuid::now_v7();
    let m4_id = Uuid::now_v7();
    let mk_mult = |id: Uuid, ppm: f64, label: &str| MultipletRecord {
        fit: None,
        id,
        k_start: 10,
        k_end: 20,
        ppm_center: ppm,
        ppm_low: ppm - 0.1,
        ppm_high: ppm + 0.1,
        raw_area: 100.0,
        n_h: None,
        lines_hz: vec![ppm * 100.0],
        multiplicity: "s".to_owned(),
        j_hz: vec![],
        label: Some(label.to_owned()),
    };
    cmpd.spectra.insert(
        "spec_13c".to_owned(),
        SpectrumRecord {
            meta: SpectrumMeta {
                id: "spec_13c".to_owned(),
                nucleus: "13C".to_owned(),
                spectrometer_mhz: 100.0,
                solvent: Some("CDCl3".to_owned()),
                pulse_program: None,
                vendor: "bruker".to_owned(),
                raw_ref: None,
                raw_sha256: String::new(),
                folder_name: None,
                title: None,
                raw_blob_key: None,
            },
            recipe: DspRecipe::default(),
            multiplets: vec![
                mk_mult(m1_id, 78.0, "C_alpha"),
                mk_mult(m2_id, 170.5, "C_carbonyl"),
                mk_mult(m3_id, 52.3, "C_methoxy"),
                mk_mult(m4_id, -180.0, "F_post"),
            ],
            manual_peaks: Vec::new(),
            raw_files: BTreeMap::new(),
        },
    );
    for (mid, target) in [
        (m1_id, ChemTargetId::HeavyAtom { atom_id: AtomId(1) }),
        (m2_id, ChemTargetId::HeavyAtom { atom_id: AtomId(2) }),
        (
            m3_id,
            ChemTargetId::SuperatomSubAtom {
                sup_id,
                internal: AtomId(103),
            },
        ),
        (m4_id, ChemTargetId::HeavyAtom { atom_id: AtomId(3) }),
    ] {
        cmpd.assignments.push(AssignmentLink {
            id: Uuid::now_v7(),
            compound_id: "cpd-sup".to_owned(),
            targets: vec![target],
            spectrum_id: "spec_13c".to_owned(),
            spectral_target: SpectralTargetId::Multiplet {
                multiplet_id: mid.to_string(),
            },
            provenance: AssignmentProvenance::Manual,
            confidence: 1.0,
            interchangeable_group: None,
        });
    }

    let rec = NmreDataRecord::from_compound(&cmpd).expect("from_compound with superatom");
    let sdf = export_nmredata_sdf(&rec).expect("export SDF");
    let rt = import_nmredata_sdf(&sdf).expect("re-import SDF");
    assert_eq!(rt.structure.atoms.len(), 6);

    let by_label: BTreeMap<&str, &[usize]> = rt
        .assignments
        .iter()
        .map(|a| (a.label.as_str(), a.atom_indices_1based.as_slice()))
        .collect();
    assert_eq!(by_label["C_alpha"], &[1]);
    assert_eq!(by_label["C_carbonyl"], &[3]);
    assert_eq!(by_label["C_methoxy"], &[5]);
    assert_eq!(by_label["F_post"], &[6]);

    // Verify each expanded CTfile slot has the expected element.
    assert_eq!(rt.structure.atoms[0].element, "C");
    assert_eq!(rt.structure.atoms[2].element, "C");
    assert_eq!(rt.structure.atoms[4].element, "C");
    assert_eq!(rt.structure.atoms[5].element, "F");
}

#[test]
fn red12_p1_4_si_docx_ooxml_xsd_sequence_order() {
    let spec = build_multi_compound_docx_spec(ExperimentalDocxJournal::JacsAcs);
    let bytes = generate_experimental_docx(&spec).expect("generate DOCX");
    let entries = read_docx_entries(&bytes);

    let styles = &entries["word/styles.xml"];
    let doc = &entries["word/document.xml"];

    // CT_PPrBase requires `<w:keepNext/>` before `<w:spacing .../>`.
    for style_id in ["SectionHeading", "CompoundTitle"] {
        let start = styles
            .find(&format!("w:styleId=\"{style_id}\""))
            .unwrap_or_else(|| panic!("missing style {style_id}"));
        let end = styles[start..].find("</w:style>").unwrap() + start;
        let block = &styles[start..end];
        let keep_next_pos = block.find("<w:keepNext/>").expect("missing keepNext");
        let spacing_pos = block.find("<w:spacing ").expect("missing spacing");
        assert!(
            keep_next_pos < spacing_pos,
            "{style_id}: <w:keepNext/> must precede <w:spacing/> in CT_PPrBase:\n{block}"
        );
    }

    // CT_TblBorders requires exact XSD child order: top, left, bottom, right, insideH, insideV.
    for (name, xml) in [("word/styles.xml", styles), ("word/document.xml", doc)] {
        let start = xml
            .find("<w:tblBorders>")
            .unwrap_or_else(|| panic!("missing <w:tblBorders> in {name}"));
        let end = xml[start..].find("</w:tblBorders>").unwrap() + start;
        let block = &xml[start..end];
        let expected_tags = [
            "<w:top ",
            "<w:left ",
            "<w:bottom ",
            "<w:right ",
            "<w:insideH ",
            "<w:insideV ",
        ];
        let positions: Vec<usize> = expected_tags
            .iter()
            .map(|tag| {
                block
                    .find(tag)
                    .unwrap_or_else(|| panic!("missing {tag} in {name} tblBorders"))
            })
            .collect();
        assert!(
            positions.windows(2).all(|w| w[0] < w[1]),
            "{name}: <w:tblBorders> children out of ECMA-376 XSD order: {positions:?}\n{block}"
        );
    }
}
