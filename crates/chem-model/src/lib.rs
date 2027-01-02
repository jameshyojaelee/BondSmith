//! `chem-model`: Canonical BondSmith data model, journal style sheets, collision-tested keymaps,
//! and isomorphic `.chem/` + `.chemz` package persistence.

// Browser build: `std::fs` & co. resolve to the in-memory stand-in shared with `bondsmith-wasm`.
#[cfg(target_arch = "wasm32")]
extern crate bondsmith_memfs as std;

pub mod cdx;
pub mod chem_ext;
pub mod conformer;
pub mod export;
pub mod helm;
pub mod ids;
pub mod import;
pub mod keymap;
pub mod lint;
pub mod mechanism;
pub mod naming;
pub mod nmredata;
pub mod osi;
pub mod package;
pub mod scene;
pub mod scheme;
pub mod si_docx;
pub mod stoich;
pub mod style;
pub mod study;
pub mod templates;
pub mod tlc;

pub use ids::{
    ArrowId, AssignmentLink, AssignmentProvenance, AtomId, BondId, ChemTargetId, HSlot,
    IdParseError, RingFillId, ShapeId, SpectralTargetId, StampId, SuperatomId, TextBoxId,
};
pub use import::{
    DEFAULT_IMPORT_BOND_LENGTH_PT, ImportError, import_cdxml, import_mol, import_mol_v2000,
    import_mol_v3000, import_sdf,
};
pub use keymap::{
    CollisionKind, KeyBinding, KeyScope, Keymap, KeymapCollision, KeymapError, NormalizedChord,
    load_keymaps_dir, normalize_chord, validate_keymap_set,
};
pub use lint::{LintReport, StructureWarning, WarningCategory, WarningSeverity, lint_scene};
pub use osi::{
    OSI_MOLECULE_SCHEMA_VERSION, OSI_PANEL_SVG_CONTRACT, OsiMoleculeV1, OsiStoichiometrySummary,
};
pub use package::{
    MAX_PREVIEW_SVG_BYTES, MAX_RAW_2D_BLOB_BYTES, PackageError, convert_chem_dir_to_chemz,
    convert_chemz_to_chem_dir, is_valid_sha256_hex, load_chem_dir, load_chemz, save_chem_dir,
    save_chemz, sha256_hex, to_canonical_json_string,
};
pub use scene::{
    AtomBadge, BondOrder, BondStereo, DEFAULT_STYLE_ID, DoubleBondOffset, MAX_COORD_PT,
    MAX_LABEL_BYTES, MAX_SCENE_SPAN_PT, Point2D, RadicalLobe, SceneAtom, SceneBond, SceneError,
    SceneGraph, StyleOverrides, SuperatomGroup, SuperatomSubgraph,
};
pub use scheme::{
    ArrowKind, ChemStamp, ChemStampKind, RichRun, RichText, RingCrossingBond, RingFill,
    SchemeArrow, SchemeShape, SchemeShapeKind, TextAlign, TextBox, TextScript,
};
pub use style::{
    FontWeight, JournalStyle, StyleError, StyleGeometry, StylePage, StyleTypography, StyleVariant,
    load_styles_dir,
};
pub use study::{
    ApodizationFunction, BaselineMethod, BaselineParams, Compound, CompoundMetadata,
    DigitalFilterMode, DspRecipe, MultipletRecord, PersistedManualPeak, PhaseParams, RawDataPolicy,
    SignalFit, SolventReference, SpectrumMeta, SpectrumRecord, Study, StudyManifest, StyleDocument,
};

#[cfg(test)]
mod tests {
    use std::fs;
    use std::path::PathBuf;

    use uuid::Uuid;

    use super::*;

    fn workspace_root() -> PathBuf {
        PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .parent()
            .expect("crates/")
            .parent()
            .expect("workspace root")
            .to_path_buf()
    }

    fn temp_test_dir(name: &str) -> PathBuf {
        let dir = std::env::temp_dir().join(format!("bondsmith-chem-model-{name}-{}", Uuid::new_v4()));
        fs::create_dir_all(&dir).expect("create temp dir");
        dir
    }

    fn sample_study() -> Study {
        let mut graph = SceneGraph::new("acs_journal_14_4pt");
        let mut c1 = SceneAtom::new(AtomId(1), "C", 0.0, 0.0);
        c1.implicit_h = 2;
        c1.atom_number = Some("4".to_owned());

        let mut c2 = SceneAtom::new(AtomId(2), "C", 14.4, 0.0);
        c2.implicit_h = 1;
        c2.cip = Some("R".to_owned());
        c2.atom_number = Some("5".to_owned());

        let mut o3 = SceneAtom::new(AtomId(3), "O", 21.6, 12.47);
        o3.implicit_h = 1;

        let sup_attach = SceneAtom::new(AtomId(4), "*", 21.6, -12.47);

        graph.atoms.extend([c1, c2, o3, sup_attach]);

        let b1 = SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Single);
        let mut b2 = SceneBond::new(BondId(2), AtomId(2), AtomId(3), BondOrder::Single);
        b2.stereo = BondStereo::SolidWedge;
        let mut b3 = SceneBond::new(BondId(3), AtomId(2), AtomId(4), BondOrder::Single);
        b3.stereo = BondStereo::HashedWedge;
        graph.bonds.extend([b1, b2, b3]);

        // Non-destructive Boc superatom with internal subgraph.
        let mut boc_c = SceneAtom::new(AtomId(101), "C", 0.0, 0.0);
        boc_c.implicit_h = 0;
        let mut boc_o = SceneAtom::new(AtomId(102), "O", 0.0, 14.4);
        boc_o.implicit_h = 0;
        let mut boc_b = SceneBond::new(BondId(101), AtomId(101), AtomId(102), BondOrder::Double);
        boc_b.double_bond_offset = DoubleBondOffset::Center;

        graph.superatoms.push(SuperatomGroup {
            id: SuperatomId(1),
            attachment_atom: AtomId(4),
            display_formula: "Boc".to_owned(),
            collapsed: true,
            auto_rtl: true,
            internal_subgraph: SuperatomSubgraph {
                atoms: vec![boc_c, boc_o],
                bonds: vec![boc_b],
                internal_attachment_atom: AtomId(101),
            },
        });

        let mut compound = Compound::new("cmpd_001", "4a", graph);
        compound.meta.name = Some("(R)-example-alcohol".to_owned());
        compound.meta.smiles = Some("CC[C@H](O)C(=O)OC(C)(C)C".to_owned());
        compound.meta.formula = Some("C8H16O3".to_owned());

        let link_h4a = AssignmentLink {
            id: Uuid::from_u128(0x0194_0000_0000_7000_8000_0000_0000_0001),
            compound_id: "cmpd_001".to_owned(),
            targets: vec![ChemTargetId::AttachedHydrogens {
                parent: AtomId(1),
                slot: HSlot::Group(0),
            }],
            spectrum_id: "spec_01_1H".to_owned(),
            spectral_target: SpectralTargetId::Multiplet {
                multiplet_id: "m_1".to_owned(),
            },
            provenance: AssignmentProvenance::Manual,
            confidence: 1.0,
            interchangeable_group: None,
        };
        let link_boc = AssignmentLink {
            id: Uuid::from_u128(0x0194_0000_0000_7000_8000_0000_0000_0002),
            compound_id: "cmpd_001".to_owned(),
            targets: vec![ChemTargetId::SuperatomSubAtom {
                sup_id: SuperatomId(1),
                internal: AtomId(101),
            }],
            spectrum_id: "spec_01_1H".to_owned(),
            spectral_target: SpectralTargetId::Peak {
                peak_id: "p_9".to_owned(),
            },
            provenance: AssignmentProvenance::AutoHose,
            confidence: 0.94,
            interchangeable_group: Some(1),
        };
        compound.assignments.extend([link_h4a, link_boc]);

        let raw_digest = sha256_hex(b"synthetic-fid-bytes");
        let spec = SpectrumRecord {
            meta: SpectrumMeta {
                id: "spec_01_1H".to_owned(),
                nucleus: "1H".to_owned(),
                spectrometer_mhz: 500.13,
                solvent: Some("CDCl3".to_owned()),
                pulse_program: Some("zg30".to_owned()),
                vendor: "bruker".to_owned(),
                raw_ref: Some("raw/10/fid".to_owned()),
                raw_sha256: raw_digest,
                folder_name: None,
                title: None,
                raw_blob_key: None,
            },
            recipe: DspRecipe::default(),
            multiplets: Vec::new(),
            manual_peaks: Vec::new(),
            raw_files: std::collections::BTreeMap::new(),
        };
        compound.spectra.insert("spec_01_1H".to_owned(), spec);

        let mut study = Study::new("HL-042 Suzuki Coupling");
        study.manifest.study_id = Uuid::from_u128(0x0194_0000_0000_7000_8000_0000_0000_00aa);
        study.insert_compound(compound);
        study
    }

    #[test]
    fn canonical_styles_parse_and_match_publisher_specs() {
        let styles = load_styles_dir(&workspace_root().join("config/styles"))
            .expect("all 5 canonical style TOMLs must load and validate");
        assert_eq!(styles.len(), 5, "expected exactly 5 canonical style sheets");

        let acs = &styles["acs_journal_14_4pt"];
        assert_eq!(acs.geometry.fixed_bond_length_pt, 14.4);
        assert_eq!(acs.geometry.plain_line_width_pt, 0.60);
        assert_eq!(acs.geometry.bold_wedge_width_pt, 2.00);
        assert_eq!(acs.geometry.hash_spacing_pt, 2.50);
        assert_eq!(acs.geometry.margin_width_pt, 1.60);
        assert_eq!(acs.geometry.double_bond_spacing_pct, 18.0);
        assert_eq!(acs.geometry.chain_angle_deg, 120.0);
        assert_eq!(acs.typography.atom_font_family, "Arimo");
        assert_eq!(acs.typography.atom_font_size_pt, 10.0);
        assert_eq!(acs.typography.atom_font_weight, FontWeight::Regular);
        assert_eq!(acs.page.single_column_width_cm, Some(8.25));
        assert_eq!(acs.page.double_column_width_cm, Some(17.78));

        let rsc = &styles["rsc_journal_12_2pt"];
        assert_eq!(rsc.geometry.fixed_bond_length_pt, 12.2);
        assert_eq!(rsc.geometry.plain_line_width_pt, 0.45);
        assert_eq!(rsc.geometry.bold_wedge_width_pt, 1.60);
        assert_eq!(rsc.geometry.hash_spacing_pt, 1.80);
        assert_eq!(rsc.geometry.margin_width_pt, 1.20);
        assert_eq!(rsc.geometry.double_bond_spacing_pct, 20.0);
        assert_eq!(rsc.geometry.chain_angle_deg, 120.0);
        assert_eq!(rsc.typography.atom_font_family, "Arimo");
        assert_eq!(rsc.typography.atom_font_size_pt, 7.5);
        assert_eq!(rsc.page.single_column_width_cm, Some(8.3));
        assert_eq!(rsc.page.double_column_width_cm, Some(17.1));

        let wiley = &styles["wiley_angewandte"];
        assert_eq!(wiley.geometry.fixed_bond_length_pt, 14.4);
        assert_eq!(wiley.geometry.plain_line_width_pt, 0.60);
        assert_eq!(wiley.geometry.bold_wedge_width_pt, 2.00);
        assert_eq!(wiley.geometry.hash_spacing_pt, 2.50);
        assert_eq!(wiley.geometry.margin_width_pt, 1.60);
        assert_eq!(wiley.geometry.double_bond_spacing_pct, 18.0);
        assert_eq!(wiley.geometry.chain_angle_deg, 120.0);
        assert_eq!(wiley.typography.atom_font_family, "Arimo");
        assert_eq!(wiley.typography.atom_font_size_pt, 8.0);
        assert_eq!(wiley.page.single_column_width_cm, Some(8.4));
        assert_eq!(wiley.page.double_column_width_cm, Some(17.8));
        let wiley_std = wiley
            .standard_variant
            .as_ref()
            .expect("Wiley style must include standard_variant");
        assert_eq!(wiley_std.fixed_bond_length_pt, 17.0);
        assert_eq!(wiley_std.plain_line_width_pt, 0.75);
        assert_eq!(wiley_std.bold_wedge_width_pt, 2.60);
        assert_eq!(wiley_std.hash_spacing_pt, 2.60);
        assert_eq!(wiley_std.margin_width_pt, 2.00);
        assert_eq!(wiley_std.atom_font_size_pt, 12.0);

        let nature = &styles["nature_research"];
        assert_eq!(nature.geometry.fixed_bond_length_pt, 10.8);
        assert_eq!(nature.geometry.plain_line_width_pt, 0.60);
        assert_eq!(nature.geometry.bold_wedge_width_pt, 1.56);
        assert_eq!(nature.geometry.hash_spacing_pt, 1.70);
        assert_eq!(nature.geometry.margin_width_pt, 1.19);
        assert_eq!(nature.geometry.double_bond_spacing_pct, 18.0);
        assert_eq!(nature.geometry.chain_angle_deg, 120.0);
        assert_eq!(nature.typography.atom_font_family, "Arimo");
        assert_eq!(nature.typography.atom_font_size_pt, 6.0);
        assert_eq!(nature.typography.caption_font_size_pt, 6.5);
        assert_eq!(nature.page.single_column_width_cm, Some(8.9));
        assert_eq!(nature.page.double_column_width_cm, Some(18.3));

        let slide = &styles["slide_16_9_hd"];
        assert_eq!(slide.geometry.fixed_bond_length_pt, 24.0);
        assert_eq!(slide.geometry.plain_line_width_pt, 1.40);
        assert_eq!(slide.geometry.bold_wedge_width_pt, 4.00);
        assert_eq!(slide.geometry.hash_spacing_pt, 3.50);
        assert_eq!(slide.geometry.margin_width_pt, 2.40);
        assert_eq!(slide.geometry.double_bond_spacing_pct, 20.0);
        assert_eq!(slide.geometry.chain_angle_deg, 120.0);
        assert_eq!(slide.typography.atom_font_family, "Inter");
        assert_eq!(slide.typography.atom_font_size_pt, 16.0);
        assert_eq!(slide.typography.atom_font_weight, FontWeight::Bold);
        assert_eq!(slide.page.canvas_width_px, Some(1920));
        assert_eq!(slide.page.canvas_height_px, Some(1080));
    }

    #[test]
    fn canonical_keymaps_parse_with_zero_collisions() {
        let keymaps = load_keymaps_dir(&workspace_root().join("config/keymaps"))
            .expect("all canonical keymaps must load with zero intra-scope or Global collisions");
        assert_eq!(
            keymaps.len(),
            3,
            "expected organic_hover, classic_organic, and spectroscopy keymaps"
        );

        let organic = &keymaps["organic_hover"];
        let classic = &keymaps["classic_organic"];
        let spectra = &keymaps["spectroscopy"];

        let count_scope = |km: &Keymap, scope: KeyScope| -> usize {
            km.bindings.iter().filter(|b| b.scope == scope).count()
        };

        assert_eq!(count_scope(organic, KeyScope::Global), 14);
        assert_eq!(count_scope(organic, KeyScope::DrawHoverAtom), 36);
        assert_eq!(count_scope(organic, KeyScope::DrawHoverBond), 21);
        assert_eq!(count_scope(organic, KeyScope::DrawOpenSpace), 17);
        assert_eq!(count_scope(classic, KeyScope::Global), 14);
        assert_eq!(count_scope(classic, KeyScope::DrawHoverAtom), 37);
        assert_eq!(count_scope(classic, KeyScope::DrawHoverBond), 22);
        assert_eq!(count_scope(classic, KeyScope::DrawOpenSpace), 22);
        assert_eq!(count_scope(spectra, KeyScope::Spectra), 17);

        validate_keymap_set(&[organic.clone(), spectra.clone()])
            .expect("organic_hover + spectroscopy must have zero collisions");
        validate_keymap_set(&[classic.clone(), spectra.clone()])
            .expect("classic_organic + spectroscopy must have zero collisions");
    }

    #[test]
    fn keymap_collision_detector_catches_intra_scope_and_global_shadowing() {
        let intra_toml = r#"
            schema_version = 1
            id = "bad_intra"
            name = "Bad Intra"

            [[bindings]]
            scope = "DrawOpenSpace"
            chord = "Shift+Mod+P"
            action = "action.one"
            description = "First"

            [[bindings]]
            scope = "DrawOpenSpace"
            chord = "Mod+Shift+p"
            action = "action.two"
            description = "Duplicate with reordered modifiers and lowercase key"
        "#;

        let err = Keymap::from_toml_str("bad_intra.toml", intra_toml)
            .expect_err("intra-scope duplicate must be rejected");
        match err {
            KeymapError::Collisions(cols) => {
                assert_eq!(cols.len(), 1);
                assert_eq!(cols[0].kind, CollisionKind::IntraScope);
            }
            other => panic!("expected Collisions error, got {other:?}"),
        }

        let shadow_toml = r#"
            schema_version = 1
            id = "bad_shadow"
            name = "Bad Shadow"

            [[bindings]]
            scope = "Global"
            chord = "Mod+K"
            action = "ui.command_palette"
            description = "Global"

            [[bindings]]
            scope = "Spectra"
            chord = "Mod+k"
            action = "spectra.shadow"
            description = "Shadows global"
        "#;

        let err = Keymap::from_toml_str("bad_shadow.toml", shadow_toml)
            .expect_err("Global-shadowing chord must be rejected");
        match err {
            KeymapError::Collisions(cols) => {
                assert_eq!(cols.len(), 1);
                assert_eq!(cols[0].kind, CollisionKind::ShadowsGlobal);
            }
            other => panic!("expected Collisions error, got {other:?}"),
        }
    }

    #[test]
    fn style_validator_rejects_non_allowlisted_font() {
        let bad_style = r#"
            schema_version = 1
            id = "forbidden_font"
            name = "Forbidden Font Test"
            publisher = "Test"
            guideline_url = "https://example.org"

            [geometry]
            fixed_bond_length_pt = 14.4
            plain_line_width_pt = 0.60
            bold_wedge_width_pt = 2.00
            hash_spacing_pt = 2.50
            margin_width_pt = 1.60
            double_bond_spacing_pct = 18.0
            chain_angle_deg = 120.0

            [typography]
            atom_font_family = "UnlistedNonPermissiveFont"
            atom_font_size_pt = 10.0
            atom_font_weight = "regular"
            caption_font_family = "Arimo"
            caption_font_size_pt = 10.0
            caption_font_weight = "regular"
            math_font_family = "STIX Two Math"

            [page]
            single_column_width_cm = 8.25
            double_column_width_cm = 17.78
        "#;

        assert!(
            JournalStyle::from_toml_str("bad_style.toml", bad_style).is_err(),
            "non-allowlisted font must fail validation"
        );
    }

    #[test]
    fn prefixed_ids_serialize_strictly_as_strings_and_reject_raw_numbers() {
        let atom = AtomId(104);
        assert_eq!(serde_json::to_string(&atom).unwrap(), "\"a_104\"");
        assert_eq!(serde_json::from_str::<AtomId>("\"a_104\"").unwrap(), atom);

        // Must preserve full u64 range above JS MAX_SAFE_INTEGER (2^53 - 1).
        let huge = AtomId(u64::MAX);
        let huge_json = serde_json::to_string(&huge).unwrap();
        assert_eq!(huge_json, format!("\"a_{}\"", u64::MAX));
        assert_eq!(serde_json::from_str::<AtomId>(&huge_json).unwrap(), huge);

        // Raw JSON numbers and wrong prefixes must be rejected.
        assert!(serde_json::from_str::<AtomId>("104").is_err());
        assert!(serde_json::from_str::<AtomId>("\"b_104\"").is_err());
        assert!(serde_json::from_str::<AtomId>("\"a_\"").is_err());

        let bond = BondId(7);
        assert_eq!(serde_json::to_string(&bond).unwrap(), "\"b_7\"");
        assert_eq!(serde_json::from_str::<BondId>("\"b_7\"").unwrap(), bond);
        assert!(serde_json::from_str::<BondId>("7").is_err());

        let sup = SuperatomId(42);
        assert_eq!(serde_json::to_string(&sup).unwrap(), "\"s_42\"");
        assert_eq!(serde_json::from_str::<SuperatomId>("\"s_42\"").unwrap(), sup);
        assert!(serde_json::from_str::<SuperatomId>("42").is_err());
    }

    #[test]
    fn chem_target_id_and_hslot_round_trip() {
        let targets = vec![
            ChemTargetId::HeavyAtom {
                atom_id: AtomId(10),
            },
            ChemTargetId::AttachedHydrogens {
                parent: AtomId(11),
                slot: HSlot::All,
            },
            ChemTargetId::AttachedHydrogens {
                parent: AtomId(12),
                slot: HSlot::ProR,
            },
            ChemTargetId::AttachedHydrogens {
                parent: AtomId(12),
                slot: HSlot::ProS,
            },
            ChemTargetId::AttachedHydrogens {
                parent: AtomId(13),
                slot: HSlot::Group(0),
            },
            ChemTargetId::SuperatomSubAtom {
                sup_id: SuperatomId(3),
                internal: AtomId(99),
            },
        ];

        let json = to_canonical_json_string(&targets).unwrap();
        assert!(json.contains("\"a_10\""));
        assert!(json.contains("\"s_3\""));
        assert!(json.contains("\"pro_r\""));
        assert!(json.contains("\"group\""));
        let decoded: Vec<ChemTargetId> = serde_json::from_str(&json).unwrap();
        assert_eq!(decoded, targets);
    }

    #[test]
    fn dsp_recipe_defaults_to_arpls_baseline() {
        let recipe = DspRecipe::default();
        assert_eq!(recipe.baseline.method, BaselineMethod::Arpls);
        let json = to_canonical_json_string(&recipe).unwrap();
        assert!(json.contains("\"method\": \"arpls\""));
    }

    #[test]
    fn scene_graph_validation_catches_broken_references() {
        let mut bad = SceneGraph::default();
        bad.atoms.push(SceneAtom::new(AtomId(1), "C", 0.0, 0.0));
        bad.bonds
            .push(SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Single));
        assert!(matches!(
            bad.validate(),
            Err(SceneError::MissingBondAtom { .. })
        ));

        bad.bonds[0].end = AtomId(1);
        assert!(matches!(bad.validate(), Err(SceneError::SelfLoopBond { .. })));
    }

    #[test]
    fn chem_dir_and_chemz_atomic_lossless_round_trip_and_determinism() {
        let root = temp_test_dir("pkg");
        let chem_dir = root.join("HL-042.chem");
        let chemz_a = root.join("HL-042_a.chemz");
        let chemz_b = root.join("HL-042_b.chemz");
        let roundtrip_dir = root.join("HL-042_rt.chem");

        let study = sample_study();
        save_chem_dir(&study, &chem_dir).expect("save .chem directory");

        // Verify sole source of truth layout (no .cdxml anywhere!).
        assert!(chem_dir.join("manifest.json").is_file());
        assert!(chem_dir.join("style.json").is_file());
        assert!(chem_dir.join("preview.svg").is_file());
        assert!(chem_dir.join("compounds/cmpd_001/compound.json").is_file());
        assert!(chem_dir.join("compounds/cmpd_001/structure.scene.json").is_file());
        assert!(chem_dir.join("compounds/cmpd_001/assignments.json").is_file());
        assert!(
            chem_dir
                .join("compounds/cmpd_001/spectra/spec_01_1H/meta.json")
                .is_file()
        );
        assert!(
            chem_dir
                .join("compounds/cmpd_001/spectra/spec_01_1H/recipe.json")
                .is_file()
        );
        assert!(!chem_dir.join("compounds/cmpd_001/structure.cdxml").exists());

        // Preview SVG must exist and be strictly < 30 KB.
        let preview = fs::read_to_string(chem_dir.join("preview.svg")).unwrap();
        assert!(preview.contains("<svg"));
        assert!(preview.len() < MAX_PREVIEW_SVG_BYTES);

        // Verify deterministic key-sorted 2-space pretty JSON in structure.scene.json.
        let scene_text =
            fs::read_to_string(chem_dir.join("compounds/cmpd_001/structure.scene.json")).unwrap();
        assert!(scene_text.ends_with('\n'));
        let pos_atoms = scene_text.find("\"atoms\"").unwrap();
        let pos_bonds = scene_text.find("\"bonds\"").unwrap();
        let pos_schema = scene_text.find("\"schema_version\"").unwrap();
        assert!(pos_atoms < pos_bonds && pos_bonds < pos_schema);

        // Verify atomic overwrite leaves no temp/backup siblings.
        save_chem_dir(&study, &chem_dir).expect("atomic overwrite .chem directory");
        let siblings: Vec<String> = fs::read_dir(&root)
            .unwrap()
            .map(|e| e.unwrap().file_name().to_string_lossy().into_owned())
            .collect();
        assert!(
            !siblings.iter().any(|n| n.contains(".tmp-") || n.contains(".bak-")),
            "leftover temp/backup sibling found: {siblings:?}"
        );

        // Load back from .chem/ and verify equality (ignoring auto-generated preview_svg diff).
        let loaded_dir = load_chem_dir(&chem_dir).expect("load .chem directory");
        assert_eq!(loaded_dir.manifest, study.manifest);
        assert_eq!(loaded_dir.style, study.style);
        assert_eq!(loaded_dir.compounds, study.compounds);
        assert!(loaded_dir.preview_svg.is_some());

        // Convert .chem/ -> .chemz twice and verify bit-for-bit deterministic ZIP output.
        convert_chem_dir_to_chemz(&chem_dir, &chemz_a).expect("convert to chemz A");
        save_chemz(&loaded_dir, &chemz_b).expect("save chemz B");
        let bytes_a = fs::read(&chemz_a).unwrap();
        let bytes_b = fs::read(&chemz_b).unwrap();
        assert_eq!(
            sha256_hex(&bytes_a),
            sha256_hex(&bytes_b),
            ".chemz archive output must be bit-for-bit deterministic"
        );

        // Round-trip .chemz -> .chem/ and verify lossless equality.
        convert_chemz_to_chem_dir(&chemz_a, &roundtrip_dir).expect("convert chemz -> chem dir");
        let loaded_rt = load_chem_dir(&roundtrip_dir).expect("load round-tripped .chem");
        assert_eq!(loaded_rt, loaded_dir);

        // Reject oversized preview.svg (> 30 KB).
        let mut oversized = study.clone();
        oversized.preview_svg = Some(format!(
            "<svg xmlns=\"http://www.w3.org/2000/svg\">{}</svg>",
            " ".repeat(MAX_PREVIEW_SVG_BYTES + 16)
        ));
        assert!(matches!(
            save_chem_dir(&oversized, &root.join("too_big.chem")),
            Err(PackageError::PreviewTooLarge { .. })
        ));

        let _ = fs::remove_dir_all(&root);
    }

    #[test]
    fn v02_scheme_prefixed_ids_serialize_as_strings_and_reject_raw_numbers() {
        let arr = ArrowId(1);
        assert_eq!(serde_json::to_string(&arr).unwrap(), "\"arr_1\"");
        assert_eq!(serde_json::from_str::<ArrowId>("\"arr_1\"").unwrap(), arr);
        assert!(serde_json::from_str::<ArrowId>("1").is_err());
        assert!(serde_json::from_str::<ArrowId>("\"a_1\"").is_err());

        let txt = TextBoxId(u64::MAX);
        let txt_json = serde_json::to_string(&txt).unwrap();
        assert_eq!(txt_json, format!("\"txt_{}\"", u64::MAX));
        assert_eq!(serde_json::from_str::<TextBoxId>(&txt_json).unwrap(), txt);
        assert!(serde_json::from_str::<TextBoxId>("42").is_err());

        let shp = ShapeId(7);
        assert_eq!(serde_json::to_string(&shp).unwrap(), "\"shp_7\"");
        assert_eq!(serde_json::from_str::<ShapeId>("\"shp_7\"").unwrap(), shp);
        assert!(serde_json::from_str::<ShapeId>("7").is_err());

        let stm = StampId(12);
        assert_eq!(serde_json::to_string(&stm).unwrap(), "\"stm_12\"");
        assert_eq!(serde_json::from_str::<StampId>("\"stm_12\"").unwrap(), stm);
        assert!(serde_json::from_str::<StampId>("12").is_err());

        let rf = RingFillId(3);
        assert_eq!(serde_json::to_string(&rf).unwrap(), "\"rf_3\"");
        assert_eq!(serde_json::from_str::<RingFillId>("\"rf_3\"").unwrap(), rf);
        assert!(serde_json::from_str::<RingFillId>("3").is_err());
    }

    #[test]
    fn rich_text_from_markup_parses_chemistry_formatting_and_colors() {
        let rt = RichText::from_markup("[**R** = {#7c3aed|F} or {#0f766e|NH_2}]");
        assert_eq!(rt.plain_text(), "[R = F or NH2]");
        assert_eq!(rt.runs.len(), 8);
        assert_eq!(rt.runs[0], RichRun::plain("["));
        assert!(rt.runs[1].bold && rt.runs[1].text == "R");
        assert_eq!(rt.runs[2], RichRun::plain(" = "));
        assert_eq!(rt.runs[3].color.as_deref(), Some("#7c3aed"));
        assert_eq!(rt.runs[3].text, "F");
        assert_eq!(rt.runs[4], RichRun::plain(" or "));
        assert_eq!(rt.runs[5].color.as_deref(), Some("#0f766e"));
        assert_eq!(rt.runs[5].text, "NH");
        assert_eq!(rt.runs[6].color.as_deref(), Some("#0f766e"));
        assert_eq!(rt.runs[6].script, TextScript::Sub);
        assert_eq!(rt.runs[6].text, "2");
        assert_eq!(rt.runs[7], RichRun::plain("]"));

        let co2 = RichText::from_markup("–CO_2");
        assert_eq!(co2.plain_text(), "–CO2");
        assert_eq!(co2.runs[1].script, TextScript::Sub);
        assert_eq!(co2.runs[1].text, "2");

        let nr2 = RichText::from_markup("NR'_2");
        assert_eq!(nr2.plain_text(), "NR'2");
        assert_eq!(nr2.runs[1].script, TextScript::Sub);
        assert_eq!(nr2.runs[1].text, "2");

        let complex = RichText::from_markup("*hv*, Ru(bpy)_{3}^{2+} & **450 nm**");
        assert_eq!(complex.plain_text(), "hv, Ru(bpy)32+ & 450 nm");
        assert!(complex.runs[0].italic && complex.runs[0].text == "hv");
        assert!(complex.runs.iter().any(|r| r.script == TextScript::Sub && r.text == "3"));
        assert!(complex.runs.iter().any(|r| r.script == TextScript::Super && r.text == "2+"));
        assert!(complex.runs.iter().any(|r| r.bold && r.text == "450 nm"));

        // Malformed markup must degrade to literal text without panicking.
        let malformed = RichText::from_markup("**unclosed {#zzz|x} _{open");
        assert_eq!(malformed.plain_text(), "**unclosed {#zzz|x} _{open");
    }

    #[test]
    fn v02_scheme_primitives_are_backwards_compatible_and_round_trip() {
        // Legacy v0.1 JSON without any v0.2 fields must deserialize cleanly.
        let legacy_json = r#"{
            "schema_version": 1,
            "style_id": "acs_journal_14_4pt",
            "atoms": [
                { "id": "a_1", "position": { "x": 0.0, "y": 0.0 }, "element": "C" },
                { "id": "a_2", "position": { "x": 14.4, "y": 0.0 }, "element": "O" }
            ],
            "bonds": [
                { "id": "b_1", "begin": "a_1", "end": "a_2", "order": "double" }
            ],
            "superatoms": []
        }"#;
        let legacy: SceneGraph = serde_json::from_str(legacy_json).expect("legacy v0.1 JSON must parse");
        assert!(legacy.validate().is_ok());
        assert!(legacy.arrows.is_empty());
        assert!(legacy.text_boxes.is_empty());
        assert!(legacy.shapes.is_empty());
        assert!(legacy.stamps.is_empty());
        assert!(legacy.ring_fills.is_empty());
        assert!(legacy.ring_crossing_bonds.is_empty());
        assert_eq!(legacy.atoms[0].color, None);
        assert_eq!(legacy.atoms[0].radical_electrons, 0);
        assert_eq!(legacy.bonds[0].color, None);
        assert!(!legacy.bonds[0].bold);
        assert!(!legacy.bonds[0].dashed_highlight);

        // Build full multi-panel reaction scheme with all v0.2 primitives.
        let mut g = SceneGraph::new("nature_research");
        let mut c1 = SceneAtom::new(AtomId(1), "C", 0.0, 0.0);
        c1.color = Some("#7c3aed".to_owned());
        c1.radical_electrons = 1;
        c1.radical_lobe = Some(RadicalLobe {
            angle_deg: 90.0,
            color_hex: "#c81e32".to_owned(),
            show_electron: true,
        });
        let mut c2 = SceneAtom::new(AtomId(2), "C", 12.0, 0.0);
        c2.badge = Some(AtomBadge {
            radius_pt: 5.5,
            fill_hex: "#0f766e".to_owned(),
            stroke_hex: Some("#0f1116".to_owned()),
            label: Some("PG".to_owned()),
            label_color_hex: Some("#ffffff".to_owned()),
        });
        let c3 = SceneAtom::new(AtomId(3), "C", 6.0, 10.4);
        let r_ext = SceneAtom::new(AtomId(4), "R", 24.0, 6.0);
        g.atoms.extend([c1, c2, c3, r_ext]);

        let mut b1 = SceneBond::new(BondId(1), AtomId(1), AtomId(2), BondOrder::Single);
        b1.color = Some("#c81e32".to_owned());
        b1.bold = true;
        b1.dashed_highlight = true;
        let b2 = SceneBond::new(BondId(2), AtomId(2), AtomId(3), BondOrder::Single);
        let b3 = SceneBond::new(BondId(3), AtomId(3), AtomId(1), BondOrder::Single);
        g.bonds.extend([b1, b2, b3]);

        g.arrows.push(SchemeArrow {
            id: ArrowId(1),
            kind: ArrowKind::CurvedMechanism,
            start: Point2D::new(30.0, 5.0),
            end: Point2D::new(80.0, 5.0),
            control: Some(Point2D::new(55.0, 22.0)),
            color: Some("#0f1116".to_owned()),
            width_pt: Some(0.8),
            fill_hex: None,
            above_label: Some(RichText::from_markup("**Ir(ppy)_3** (1 mol%)")),
            below_label: Some(RichText::from_markup("MeCN, *hv*, 25 °C")),
            above_offset_pt: 4.0,
            below_offset_pt: 4.0,
        });
        g.text_boxes.push(TextBox {
            id: TextBoxId(1),
            pos: Point2D::new(95.0, 15.0),
            content: RichText::from_markup("[**R** = {#7c3aed|F} or {#0f766e|NH_2}]"),
            font_size_pt: 9.0,
            align: TextAlign::Center,
            bg_fill_hex: Some("#f7f6f2".to_owned()),
            padding_pt: 3.0,
        });
        g.stamps.push(ChemStamp {
            id: StampId(1),
            kind: ChemStampKind::LightbulbHv,
            pos: Point2D::new(55.0, 32.0),
            scale: 1.0,
            color: Some("#d97706".to_owned()),
            fill_hex: Some("#fef3c7".to_owned()),
            label: Some("450 nm".to_owned()),
        });
        g.ring_fills.push(RingFill {
            id: RingFillId(1),
            atom_ids: vec![AtomId(1), AtomId(2), AtomId(3)],
            fill_hex: "#7c3aed".to_owned(),
            opacity: 0.18,
        });
        g.ring_crossing_bonds.push(RingCrossingBond {
            id: BondId(4),
            ring_atom_ids: vec![AtomId(1), AtomId(2), AtomId(3)],
            external_atom: AtomId(4),
            order: BondOrder::Single,
            color: Some("#0f766e".to_owned()),
        });
        g.shapes.push(SchemeShape {
            id: ShapeId(1),
            kind: SchemeShapeKind::CalloutBox {
                min: Point2D::new(-10.0, -10.0),
                max: Point2D::new(120.0, 45.0),
                stroke_hex: "#c81e32".to_owned(),
                fill_hex: Some("#f7f6f2".to_owned()),
                stroke_width_pt: 0.9,
                corner_radius_pt: 4.0,
                top_badge: Some(RichText::from_markup("**a** · Photoredox Decarboxylation")),
            },
        });
        g.shapes.push(SchemeShape {
            id: ShapeId(2),
            kind: SchemeShapeKind::HeaderBar {
                min: Point2D::new(-10.0, 48.0),
                max: Point2D::new(120.0, 60.0),
                fill_hex: "#0f1116".to_owned(),
                text: RichText::from_markup("**Scope & Mechanism**"),
            },
        });
        g.shapes.push(SchemeShape {
            id: ShapeId(3),
            kind: SchemeShapeKind::ArcBracket {
                center: Point2D::new(55.0, 5.0),
                radius_pt: 18.0,
                start_deg: -45.0,
                end_deg: 45.0,
                stroke_hex: "#272c36".to_owned(),
                stroke_width_pt: 0.75,
            },
        });

        g.validate().expect("full v0.2 reaction scheme must validate");
        let (bb_min, bb_max) = g.bounding_box().expect("bounding box present");
        assert!(bb_min.x <= -10.0 && bb_min.y <= -10.0);
        assert!(bb_max.x >= 120.0 && bb_max.y >= 60.0);

        // Canonical JSON round-trip preserves everything identically.
        let json = to_canonical_json_string(&g).unwrap();
        assert!(json.contains("\"arr_1\""));
        assert!(json.contains("\"txt_1\""));
        assert!(json.contains("\"shp_1\""));
        assert!(json.contains("\"stm_1\""));
        assert!(json.contains("\"rf_1\""));
        let decoded: SceneGraph = serde_json::from_str(&json).unwrap();
        assert_eq!(decoded, g);

        // Validation catches broken ring_fill / ring_crossing_bond references.
        let mut bad = g.clone();
        bad.ring_fills[0].atom_ids.push(AtomId(999));
        assert!(matches!(bad.validate(), Err(SceneError::MissingRingFillAtom { .. })));

        let mut bad2 = g.clone();
        bad2.ring_crossing_bonds[0].id = BondId(1);
        assert!(matches!(bad2.validate(), Err(SceneError::DuplicateBondId(BondId(1)))));
    }

    #[test]
    fn chemz_round_trip_preserves_nmr_manual_delta_multiplets_raw_files_and_assignments() {
        let root = temp_test_dir("nmr_roundtrip");
        let chemz_path = root.join("nmr_full.chemz");
        let chem_dir = root.join("nmr_full.chem");

        let mut study = sample_study();
        study.manifest.raw_data_policy = RawDataPolicy::EmbedUnderThresholdMb(25);

        let cmpd = study.compounds.get_mut("cmpd_001").expect("compound");
        let spec = cmpd.spectra.get_mut("spec_01_1H").expect("spectrum");
        spec.recipe.manual_delta_ppm = Some(-0.0425);
        spec.recipe.phase.ph0_deg = 12.5;
        spec.recipe.phase.ph1_deg = -4.25;
        spec.multiplets = vec![
            MultipletRecord {
                fit: None,
                id: Uuid::from_u128(0x0194_0000_0000_7000_8000_0000_0000_0101),
                k_start: 1200,
                k_end: 1350,
                ppm_center: 7.260,
                ppm_high: 7.310,
                ppm_low: 7.210,
                raw_area: 12345.67,
                n_h: Some(2.0),
                lines_hz: vec![3628.1, 3635.4],
                multiplicity: "d".to_owned(),
                j_hz: vec![7.3],
                label: Some("Ar-H".to_owned()),
            },
            MultipletRecord {
                fit: None,
                id: Uuid::from_u128(0x0194_0000_0000_7000_8000_0000_0000_0102),
                k_start: 4100,
                k_end: 4220,
                ppm_center: 1.45,
                ppm_high: 1.50,
                ppm_low: 1.40,
                raw_area: 55555.0,
                n_h: Some(9.0),
                lines_hz: vec![725.2],
                multiplicity: "s".to_owned(),
                j_hz: Vec::new(),
                label: Some("Boc t-Bu".to_owned()),
            },
        ];
        let fid_bytes = vec![0x00, 0x01, 0x7f, 0xff, 0x42, 0x99];
        spec.meta.raw_sha256 = sha256_hex(&fid_bytes);
        spec.raw_files.insert("fid".to_owned(), fid_bytes);
        spec.raw_files
            .insert("acqus".to_owned(), b"##TITLE= Parameter file\n##$SFO1= 500.13\n".to_vec());
        spec.raw_files
            .insert("procs".to_owned(), b"##TITLE= Processing file\n##$SI= 65536\n".to_vec());

        save_chemz(&study, &chemz_path).expect("save chemz with NMR data");
        save_chem_dir(&study, &chem_dir).expect("save chem dir with NMR data");

        // Verify expected on-disk package layout.
        assert!(
            chem_dir
                .join("compounds/cmpd_001/spectra/spec_01_1H/multiplets.json")
                .is_file()
        );
        assert!(
            chem_dir
                .join("compounds/cmpd_001/spectra/spec_01_1H/raw/fid")
                .is_file()
        );
        assert!(
            chem_dir
                .join("compounds/cmpd_001/spectra/spec_01_1H/raw/acqus")
                .is_file()
        );
        assert!(
            chem_dir
                .join("compounds/cmpd_001/spectra/spec_01_1H/raw/procs")
                .is_file()
        );

        // Reopen both `.chemz` and `.chem/` and verify byte-faithful round-trip.
        let from_zip = load_chemz(&chemz_path).expect("load chemz");
        let from_dir = load_chem_dir(&chem_dir).expect("load chem dir");
        assert_eq!(from_zip.compounds, study.compounds);
        assert_eq!(from_dir.compounds, study.compounds);

        let rt_spec = &from_zip.compounds["cmpd_001"].spectra["spec_01_1H"];
        assert_eq!(rt_spec.recipe.manual_delta_ppm, Some(-0.0425));
        assert_eq!(rt_spec.multiplets.len(), 2);
        assert_eq!(rt_spec.multiplets[0].j_hz, vec![7.3]);
        assert_eq!(rt_spec.raw_files["fid"], vec![0x00, 0x01, 0x7f, 0xff, 0x42, 0x99]);
        assert_eq!(from_zip.compounds["cmpd_001"].assignments.len(), 2);

        // Verify `RawDataPolicy::LinkedOnly` omits raw files while keeping multiplets & recipes.
        let mut linked = study.clone();
        linked.manifest.raw_data_policy = RawDataPolicy::LinkedOnly;
        let linked_path = root.join("nmr_linked.chemz");
        save_chemz(&linked, &linked_path).expect("save linked chemz");
        let loaded_linked = load_chemz(&linked_path).expect("load linked chemz");
        let linked_spec = &loaded_linked.compounds["cmpd_001"].spectra["spec_01_1H"];
        assert!(linked_spec.raw_files.is_empty());
        assert_eq!(linked_spec.multiplets.len(), 2);
        assert_eq!(linked_spec.recipe.manual_delta_ppm, Some(-0.0425));

        let _ = fs::remove_dir_all(&root);
    }

    #[test]
    fn curved_fishhook_arrow_validates_and_round_trips_json() {
        let mut g = SceneGraph::new("acs_journal_14_4pt");
        g.arrows.push(SchemeArrow {
            id: ArrowId(9),
            kind: ArrowKind::CurvedFishhook,
            start: Point2D::new(0.0, 0.0),
            end: Point2D::new(28.8, 0.0),
            control: Some(Point2D::new(14.4, 14.4)),
            color: Some("#c81e32".to_owned()),
            width_pt: Some(0.7),
            fill_hex: None,
            above_label: None,
            below_label: None,
            above_offset_pt: 0.0,
            below_offset_pt: 0.0,
        });
        g.validate().expect("CurvedFishhook arrow must validate cleanly");
        let json = to_canonical_json_string(&g).expect("serialize");
        assert!(json.contains("\"curved_fishhook\""));
        let decoded: SceneGraph = serde_json::from_str(&json).expect("deserialize");
        assert_eq!(decoded, g);
    }

    #[test]
    fn issue13_manual_peaks_metadata_lp_and_raw_2d_blobs_round_trip_chemz_and_dir() {
        let root = temp_test_dir("issue13_rt");
        let chemz_path = root.join("issue13_study.chemz");
        let chem_dir = root.join("issue13_study.chem");

        let mut study = sample_study();
        let cmpd = study.compounds.get_mut("cmpd_001").unwrap();
        let spec_1d = cmpd.spectra.get_mut("spec_01_1H").unwrap();
        spec_1d.meta.folder_name = Some("10".to_owned());
        spec_1d.meta.title = Some("4a crude 1H CDCl3".to_owned());
        spec_1d.recipe.lp_mode = Some("BackwardAndForward".to_owned());
        spec_1d.recipe.lp_order = Some(24);
        spec_1d.recipe.lp_forward_points = Some(512);
        spec_1d.recipe.lp_backward_points = Some(4);
        spec_1d.manual_peaks = vec![
            PersistedManualPeak {
                id: "mp_1".to_owned(),
                ppm: 7.26,
                intensity: 1234.5,
                label: Some("CDCl3".to_owned()),
            },
            PersistedManualPeak {
                id: "mp_2".to_owned(),
                ppm: 3.84,
                intensity: 890.25,
                label: None,
            },
        ];

        let recipe_2d = DspRecipe {
            f1_lp_enabled: Some(true),
            f1_lp_order: Some(16),
            f1_lp_points: Some(64),
            ..DspRecipe::default()
        };
        let spec_2d = SpectrumRecord {
            meta: SpectrumMeta {
                id: "spec_02_HSQC".to_owned(),
                nucleus: "1H-13C".to_owned(),
                spectrometer_mhz: 500.13,
                solvent: Some("CDCl3".to_owned()),
                pulse_program: Some("hsqcedetgp".to_owned()),
                vendor: "bruker".to_owned(),
                raw_ref: Some("raw/20/ser".to_owned()),
                raw_sha256: sha256_hex(b"synthetic-2d-ser"),
                folder_name: Some("20".to_owned()),
                title: Some("4a edited HSQC".to_owned()),
                raw_blob_key: Some("spec_02_HSQC.ser.bin".to_owned()),
            },
            recipe: recipe_2d,
            multiplets: Vec::new(),
            manual_peaks: Vec::new(),
            raw_files: std::collections::BTreeMap::new(),
        };
        cmpd.spectra.insert("spec_02_HSQC".to_owned(), spec_2d);

        let blob_payload = vec![0xDE, 0xAD, 0xBE, 0xEF, 0x01, 0x02, 0x03, 0x04];
        study
            .raw_2d_blobs
            .insert("spec_02_HSQC.ser.bin".to_owned(), blob_payload.clone());

        // Round-trip through .chemz
        save_chemz(&study, &chemz_path).expect("save .chemz");
        let loaded_zip = load_chemz(&chemz_path).expect("load .chemz");

        let s1 = &loaded_zip.compounds["cmpd_001"].spectra["spec_01_1H"];
        assert_eq!(s1.meta.folder_name.as_deref(), Some("10"));
        assert_eq!(s1.meta.title.as_deref(), Some("4a crude 1H CDCl3"));
        assert_eq!(s1.recipe.lp_mode.as_deref(), Some("BackwardAndForward"));
        assert_eq!(s1.recipe.lp_order, Some(24));
        assert_eq!(s1.recipe.lp_forward_points, Some(512));
        assert_eq!(s1.recipe.lp_backward_points, Some(4));
        assert_eq!(s1.manual_peaks.len(), 2);
        assert_eq!(s1.manual_peaks[0].id, "mp_1");
        assert_eq!(s1.manual_peaks[0].ppm, 7.26);
        assert_eq!(s1.manual_peaks[0].intensity, 1234.5);
        assert_eq!(s1.manual_peaks[0].label.as_deref(), Some("CDCl3"));
        assert_eq!(s1.manual_peaks[1].label, None);

        let s2 = &loaded_zip.compounds["cmpd_001"].spectra["spec_02_HSQC"];
        assert_eq!(s2.meta.folder_name.as_deref(), Some("20"));
        assert_eq!(s2.meta.title.as_deref(), Some("4a edited HSQC"));
        assert_eq!(s2.meta.raw_blob_key.as_deref(), Some("spec_02_HSQC.ser.bin"));
        assert_eq!(s2.recipe.f1_lp_enabled, Some(true));
        assert_eq!(s2.recipe.f1_lp_order, Some(16));
        assert_eq!(s2.recipe.f1_lp_points, Some(64));

        assert_eq!(
            loaded_zip.raw_2d_blobs.get("spec_02_HSQC.ser.bin"),
            Some(&blob_payload)
        );

        // Round-trip through .chem/ directory
        save_chem_dir(&study, &chem_dir).expect("save .chem/");
        assert!(chem_dir.join("spectra_2d_raw/spec_02_HSQC.ser.bin").is_file());
        assert!(
            chem_dir
                .join("compounds/cmpd_001/spectra/spec_01_1H/manual_peaks.json")
                .is_file()
        );
        let loaded_dir = load_chem_dir(&chem_dir).expect("load .chem/");
        assert_eq!(loaded_dir.raw_2d_blobs, study.raw_2d_blobs);
        assert_eq!(loaded_dir.compounds, study.compounds);

        // Reject unsafe raw_2d_blobs keys
        for bad_key in ["", ".", "..", "a..b", "sub/file.bin", "sub\\file.bin", "has space.bin"] {
            let mut bad = study.clone();
            bad.raw_2d_blobs.clear();
            bad.raw_2d_blobs.insert(bad_key.to_owned(), vec![1, 2, 3]);
            let err = save_chemz(&bad, &root.join("bad_key.chemz"))
                .expect_err("unsafe raw_2d_blob key must be rejected");
            assert!(
                matches!(err, PackageError::UnsafeArchiveEntry(_)),
                "key `{bad_key}` produced unexpected error: {err:?}"
            );
        }

        let _ = fs::remove_dir_all(&root);
    }
}
