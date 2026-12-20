//! `chem-model`: Canonical BondSmith data model, journal style sheets, collision-tested keymaps,
//! and isomorphic `.chem/` + `.chemz` package persistence.

pub mod ids;
pub mod keymap;
pub mod package;
pub mod scene;
pub mod style;
pub mod study;

pub use ids::{
    AssignmentLink, AssignmentProvenance, AtomId, BondId, ChemTargetId, HSlot, IdParseError,
    SpectralTargetId, SuperatomId,
};
pub use keymap::{
    CollisionKind, KeyBinding, KeyScope, Keymap, KeymapCollision, KeymapError, NormalizedChord,
    load_keymaps_dir, normalize_chord, validate_keymap_set,
};
pub use package::{
    MAX_PREVIEW_SVG_BYTES, PackageError, convert_chem_dir_to_chemz, convert_chemz_to_chem_dir,
    is_valid_sha256_hex, load_chem_dir, load_chemz, save_chem_dir, save_chemz, sha256_hex,
    to_canonical_json_string,
};
pub use scene::{
    BondOrder, BondStereo, DEFAULT_STYLE_ID, DoubleBondOffset, Point2D, SceneAtom, SceneBond,
    SceneError, SceneGraph, StyleOverrides, SuperatomGroup, SuperatomSubgraph,
};
pub use style::{
    FontWeight, JournalStyle, StyleError, StyleGeometry, StylePage, StyleTypography, StyleVariant,
    load_styles_dir,
};
pub use study::{
    ApodizationFunction, BaselineMethod, BaselineParams, Compound, CompoundMetadata,
    DigitalFilterMode, DspRecipe, PhaseParams, RawDataPolicy, SolventReference, SpectrumMeta,
    SpectrumRecord, Study, StudyManifest, StyleDocument,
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
            },
            recipe: DspRecipe::default(),
        };
        compound.spectra.insert("spec_01_1H".to_owned(), spec);

        let mut study = Study::new("HL-042 Suzuki Coupling");
        study.manifest.study_id = Uuid::from_u128(0x0194_0000_0000_7000_8000_0000_0000_00aa);
        study.insert_compound(compound);
        study
    }

    #[test]
    fn canonical_styles_parse_and_match_publisher_specs() {
        let styles = load_styles_dir(&workspace_root().join("styles"))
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
        assert_eq!(nature.geometry.fixed_bond_length_pt, 12.0);
        assert_eq!(nature.geometry.plain_line_width_pt, 0.50);
        assert_eq!(nature.geometry.bold_wedge_width_pt, 1.60);
        assert_eq!(nature.geometry.hash_spacing_pt, 1.80);
        assert_eq!(nature.geometry.margin_width_pt, 1.20);
        assert_eq!(nature.geometry.double_bond_spacing_pct, 18.0);
        assert_eq!(nature.geometry.chain_angle_deg, 120.0);
        assert_eq!(nature.typography.atom_font_family, "Arimo");
        assert_eq!(nature.typography.atom_font_size_pt, 7.0);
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
        let keymaps = load_keymaps_dir(&workspace_root().join("keymaps"))
            .expect("all canonical keymaps must load with zero intra-scope or Global collisions");
        assert_eq!(keymaps.len(), 2, "expected organic_hover and spectroscopy keymaps");

        let organic = &keymaps["organic_hover"];
        let spectra = &keymaps["spectroscopy"];

        let count_scope = |km: &Keymap, scope: KeyScope| -> usize {
            km.bindings.iter().filter(|b| b.scope == scope).count()
        };

        assert_eq!(count_scope(organic, KeyScope::Global), 14);
        assert_eq!(count_scope(organic, KeyScope::DrawHoverAtom), 36);
        assert_eq!(count_scope(organic, KeyScope::DrawHoverBond), 21);
        assert_eq!(count_scope(organic, KeyScope::DrawOpenSpace), 17);
        assert_eq!(count_scope(spectra, KeyScope::Spectra), 17);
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
}
