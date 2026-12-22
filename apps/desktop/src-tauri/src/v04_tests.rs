//! Comprehensive Rust unit tests for BondSmith v0.4.0 backend wiring, serde adapter DTO parity,
//! native `.cdx` binary open/import, PR #1 Spectra auto-load dirty fix, multi-vendor NMR loading,
//! and all 4 curated 1-click lab examples.

use std::fs;
use std::path::PathBuf;
use std::sync::atomic::{AtomicU64, Ordering};

use crate::backend::EngineCore;
use crate::examples::build_phenylacetaldehyde_synthetic_1h_nmr;
use crate::multi_spectra_import::{DetectedVendorFormat, load_multi_vendor_1d};
use crate::v04_dto::{
    QuickInsertPayloadDto, StoichRowInputDto, fallback_scene_from_smiles,
    imported_spectrum_to_overlay_trace, symlink_safe_atomic_write,
};

fn scratch_dir(tag: &str) -> PathBuf {
    static SEQ: AtomicU64 = AtomicU64::new(0);
    let n = SEQ.fetch_add(1, Ordering::Relaxed);
    let dir = std::env::temp_dir().join(format!(
        "bondsmith-v04-tests-{tag}-{}-{n}",
        std::process::id()
    ));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).expect("create temp dir");
    dir
}

#[test]
fn name_search_resolve_and_structure_to_name_match_client_dto() {
    let engine = EngineCore::new();

    // Blank query returns curated starter entries.
    let starters = engine.search_names("", Some(8));
    assert!(!starters.is_empty());
    assert!(starters.len() <= 8);

    // Search by common name and CAS number.
    let aspirin_hits = engine.search_names("aspirin", Some(5));
    assert!(!aspirin_hits.is_empty());
    assert!(aspirin_hits[0].name.to_ascii_lowercase().contains("aspirin"));
    assert_eq!(aspirin_hits[0].category, "Drug");

    let hit_json = serde_json::to_value(&aspirin_hits[0]).expect("serialize QuickInsertHitDto");
    assert!(hit_json.get("name").is_some());
    assert!(hit_json.get("smiles").is_some());
    assert!(hit_json.get("category").is_some());
    assert!(hit_json.get("canonical_name").is_none());

    // Resolve by CAS Registry Number (aspirin = 50-78-2).
    let by_cas = engine.resolve_name("50-78-2").expect("resolve aspirin CAS");
    assert!(by_cas.name.to_ascii_lowercase().contains("aspirin"));
    assert!(!by_cas.smiles.is_empty());
    assert_eq!(by_cas.cas.as_deref(), Some("50-78-2"));

    // Resolve systematic IUPAC name.
    let by_iupac = engine
        .resolve_name("2-bromobutane")
        .expect("resolve systematic IUPAC");
    assert!(!by_iupac.smiles.is_empty());

    // Structure-to-name on default aspirin scene.
    let named = engine
        .structure_to_name()
        .expect("default aspirin scene should produce name");
    assert!(
        named.to_ascii_lowercase().contains("aspirin")
            || named.to_ascii_lowercase().contains("acetoxybenzoic"),
        "unexpected default name: {named}"
    );
}

#[test]
fn templates_adapter_maps_fields_and_categories_exactly() {
    let engine = EngineCore::new();
    let all = engine.list_templates(None);
    assert!(all.len() >= 30, "expected rich template library");

    const VALID_UI_CATEGORIES: [&str; 7] = [
        "Protecting Groups",
        "Ligands",
        "Bicyclics & Rings",
        "Amino Acids",
        "Nucleobases",
        "Sugars",
        "Heterocycles",
    ];

    for tpl in &all {
        assert!(
            VALID_UI_CATEGORIES.contains(&tpl.category.as_str()),
            "template `{}` has unmapped UI category `{}`",
            tpl.id,
            tpl.category
        );
        let val = serde_json::to_value(tpl).expect("serialize ChemTemplateDto");
        assert!(val.get("abbr").is_some(), "expected JSON field `abbr`");
        assert!(val.get("formula").is_some(), "expected JSON field `formula`");
        assert!(val.get("abbrev").is_none(), "must NOT emit Rust `abbrev`");
        assert!(
            val.get("formula_hint").is_none(),
            "must NOT emit Rust `formula_hint`"
        );
    }

    // Both UI category `"Ligands"` and Rust category `"Catalyst Ligands"` filter cleanly.
    let ligands = engine.list_templates(Some("Ligands"));
    assert!(!ligands.is_empty());
    assert!(ligands.iter().all(|t| t.category == "Ligands"));
    assert_eq!(
        ligands.len(),
        engine.list_templates(Some("Catalyst Ligands")).len()
    );
}

#[test]
fn quick_insert_supports_template_name_and_smiles_in_insert_and_replace_modes() {
    let mut engine = EngineCore::new();
    let initial_atoms = engine.scene.atoms.len();
    assert!(!engine.is_dirty());

    // 1. Insert mode with template_id pushes undo, adds atoms, and marks dirty.
    let inserted = engine
        .insert_quick(&QuickInsertPayloadDto {
            smiles: None,
            name: None,
            template_id: Some("pg_boc".to_owned()),
            mode: "insert".to_owned(),
        })
        .expect("insert Boc template");
    assert!(inserted.ok);
    assert!(inserted.atoms > initial_atoms);
    assert!(engine.is_dirty());
    assert_eq!(engine.undo_stack.len(), 1);

    // 2. Replace mode with chemical name replaces scene cleanly.
    let replaced = engine
        .insert_quick(&QuickInsertPayloadDto {
            smiles: None,
            name: Some("caffeine".to_owned()),
            template_id: None,
            mode: "replace".to_owned(),
        })
        .expect("replace with caffeine");
    assert!(replaced.ok);
    assert_eq!(replaced.atoms, 14, "caffeine has 14 heavy atoms");
    assert_eq!(engine.undo_stack.len(), 2);

    // 3. Direct SMILES replace.
    let ethanol = engine
        .insert_quick(&QuickInsertPayloadDto {
            smiles: Some("CCO".to_owned()),
            name: Some("Ethanol".to_owned()),
            template_id: None,
            mode: "replace".to_owned(),
        })
        .expect("replace with ethanol SMILES");
    assert!(ethanol.ok);
    assert_eq!(ethanol.atoms, 3);
    assert_eq!(ethanol.label.as_deref(), Some("Ethanol"));
}

#[test]
fn descriptors_and_isotope_dto_parity_is_exact() {
    let engine = EngineCore::new();

    let desc = engine
        .compute_descriptors()
        .expect("compute aspirin descriptors");
    assert!(desc.lipinski_pass);
    assert!(desc.veber_pass);
    assert_eq!(desc.lipinski_violations, 0);
    assert!((desc.mw - 180.16).abs() < 0.5, "aspirin MW ~ 180.16, got {}", desc.mw);
    assert!(desc.tpsa > 50.0 && desc.tpsa < 80.0, "aspirin TPSA ~ 63.6, got {}", desc.tpsa);

    let desc_json = serde_json::to_value(&desc).expect("serialize PhyschemDescriptorsDto");
    assert!(desc_json.get("rot_bonds").is_some());
    assert!(desc_json.get("rotatable_bonds").is_none());
    assert!(desc_json.get("mw").is_some());
    assert!(desc_json.get("molecular_weight").is_none());
    if let Some(pka_arr) = desc_json.get("pka_estimates").and_then(|v| v.as_array())
        && let Some(first) = pka_arr.first()
    {
        assert!(first.get("value").is_some());
        assert!(first.get("group").is_some());
        assert!(first.get("kind").is_some());
    }

    // All 4 ESI adducts produce valid peaks with `rel_intensity` & `nominal_offset`.
    for adduct in ["M+H", "M+Na", "M-H", "M+Cl"] {
        let pat = engine
            .simulate_isotope(adduct, Some(15_000.0))
            .expect("simulate isotope pattern");
        assert_eq!(pat.adduct, adduct);
        assert!(!pat.peaks.is_empty());
        assert!(!pat.envelope.is_empty());
        let pat_json = serde_json::to_value(&pat).expect("serialize IsotopePatternDto");
        let p0 = &pat_json["peaks"][0];
        assert!(p0.get("rel_intensity").is_some());
        assert!(p0.get("relative_intensity").is_none());
        assert!(p0.get("nominal_offset").is_some());
        assert!(p0.get("nominal_shift").is_none());
    }
}

#[test]
fn stoichiometry_extracts_suzuki_and_echoes_catalyst_solvent_ui_roles() {
    let mut engine = EngineCore::new();
    engine
        .open_lab_example("suzuki_scheme")
        .expect("open suzuki_scheme");

    // 1. Auto-extracted from scene.
    let auto = engine
        .compute_stoichiometry(None, Some(2.0), Some(300.0))
        .expect("auto stoichiometry for suzuki scheme");
    assert!(auto.has_reaction_arrow);
    assert_eq!(auto.rows.len(), 3, "2 reactants + 1 product");
    assert!(auto.theoretical_yield_mg.is_some());
    assert!(auto.yield_pct.is_some());
    assert!(auto.markdown.as_deref().is_some_and(|s| s.contains('|')));

    // Verify JSON adapter keys (`id`, `vol_ul`, NOT `component_id` / `volume_ul`).
    let auto_json = serde_json::to_value(&auto).expect("serialize StoichTableDto");
    let r0 = &auto_json["rows"][0];
    assert!(r0.get("id").is_some());
    assert!(r0.get("component_id").is_none());
    assert!(r0.get("vol_ul").is_some());
    assert!(r0.get("volume_ul").is_none());

    // 2. Overrides with `"catalyst"` and `"solvent"` map to Reagent internally and echo original UI role back!
    let overrides = vec![
        StoichRowInputDto {
            id: "r1".to_owned(),
            role: "reactant".to_owned(),
            name: "4-Bromoanisole".to_owned(),
            formula: "C7H7BrO".to_owned(),
            mw: 187.034,
            equivalents: 1.0,
            density_g_ml: Some(1.494),
            molarity_m: None,
            concentration_unit: Some("g_ml".to_owned()),
            is_limiting: true,
            purity_pct: 99.0,
            smiles: Some("COc1ccc(Br)cc1".to_owned()),
            source_component_id: Some("c1".to_owned()),
        },
        StoichRowInputDto {
            id: "cat1".to_owned(),
            role: "catalyst".to_owned(),
            name: "Pd(PPh3)4".to_owned(),
            formula: "C72H60P4Pd".to_owned(),
            mw: 1155.56,
            equivalents: 0.05,
            density_g_ml: None,
            molarity_m: None,
            concentration_unit: Some("g_ml".to_owned()),
            is_limiting: false,
            purity_pct: 99.0,
            smiles: None,
            source_component_id: None,
        },
        StoichRowInputDto {
            id: "solv1".to_owned(),
            role: "solvent".to_owned(),
            name: "K2CO3 (2 M aq)".to_owned(),
            formula: "K2CO3".to_owned(),
            mw: 138.205,
            equivalents: 2.0,
            density_g_ml: None,
            molarity_m: Some(2.0),
            concentration_unit: Some("molar".to_owned()),
            is_limiting: false,
            purity_pct: 100.0,
            smiles: None,
            source_component_id: None,
        },
        StoichRowInputDto {
            id: "p1".to_owned(),
            role: "product".to_owned(),
            name: "4-Methoxybiphenyl".to_owned(),
            formula: "C13H12O".to_owned(),
            mw: 184.238,
            equivalents: 1.0,
            density_g_ml: None,
            molarity_m: None,
            concentration_unit: Some("g_ml".to_owned()),
            is_limiting: false,
            purity_pct: 100.0,
            smiles: Some("COc1ccc(-c2ccccc2)cc1".to_owned()),
            source_component_id: None,
        },
    ];

    let custom = engine
        .compute_stoichiometry(Some(&overrides), Some(1.0), Some(150.0))
        .expect("custom stoichiometry");
    assert_eq!(custom.rows.len(), 4);
    assert_eq!(custom.rows[1].role, "catalyst");
    assert_eq!(custom.rows[2].role, "solvent");
    // 2.0 mmol at 2.0 M => 1000 uL
    let solv_vol = custom.rows[2].vol_ul.expect("molar solution volume");
    assert!((solv_vol - 1000.0).abs() < 1e-3, "expected 1000 uL, got {solv_vol}");
    // Yield = 150 / 184.238 * 100 ≈ 81.42%
    let yld = custom.yield_pct.expect("isolated yield %");
    assert!((yld - 81.416).abs() < 0.1, "expected ~81.4%, got {yld}");
}

#[test]
fn conformer_3d_dto_parity_and_chemical_exports_and_cdx_roundtrip() {
    let mut engine = EngineCore::new();
    let root = scratch_dir("export");

    // 1. 3D Conformer without & with hydrogens.
    let conf_no_h = engine
        .generate_conformer_3d(false)
        .expect("conformer without H");
    let conf_with_h = engine
        .generate_conformer_3d(true)
        .expect("conformer with H");
    assert_eq!(conf_no_h.heavy_atom_count, 13);
    assert!(conf_with_h.total_atom_count > conf_no_h.total_atom_count);
    assert!(conf_with_h.xyz_text.as_deref().is_some_and(|s| s.starts_with(&conf_with_h.total_atom_count.to_string())));

    let conf_json = serde_json::to_value(&conf_no_h).expect("serialize Conformer3DDto");
    let b0 = &conf_json["bonds"][0];
    assert!(b0.get("from_index").is_some());
    assert!(b0.get("to_index").is_some());
    assert!(b0.get("begin_idx").is_none());
    assert!(b0.get("end_idx").is_none());
    let a0 = &conf_json["atoms"][0];
    assert!(a0.get("covalent_radius_ang").is_some());
    assert!(a0.get("vdw_radius_ang").is_some());

    // 2. Export all 6 chemical formats + XYZ conformer to disk.
    for (fmt, ext) in [
        ("cdx", "cdx"),
        ("cdxml", "cdxml"),
        ("mol_v2000", "mol"),
        ("mol_v3000", "v3000.mol"),
        ("sdf", "sdf"),
        ("xyz", "xyz"),
    ] {
        let p = root.join(format!("aspirin.{ext}"));
        let written = engine
            .export_chemical_format_to_path(fmt, &p)
            .unwrap_or_else(|e| panic!("export {fmt} failed: {e}"));
        assert_eq!(written, p.to_string_lossy());
        let bytes = fs::read(&p).expect("read exported file");
        assert!(!bytes.is_empty(), "{fmt} export was empty");
        if fmt == "cdx" {
            assert_eq!(&bytes[..8], b"VjCD0100", "CDX must start with VjCD0100 magic");
        }
    }

    let xyz_path = root.join("conf_h.xyz");
    engine
        .export_conformer_xyz_to_path(true, &xyz_path)
        .expect("export xyz conformer");
    assert!(fs::read_to_string(&xyz_path).unwrap().contains("C "));

    // 3. Copy text formats (`mol_v2000`, `cdxml`).
    let mol_txt = engine
        .generate_chemical_copy_text("mol_v2000")
        .expect("copy mol_v2000");
    assert!(mol_txt.contains("V2000"));
    let cdxml_txt = engine
        .generate_chemical_copy_text("cdxml")
        .expect("copy cdxml");
    assert!(cdxml_txt.contains("<CDXML"));

    // 4. Native `.cdx` binary file open & import!
    let cdx_path = root.join("aspirin.cdx");
    let mut engine2 = EngineCore::new();
    let props = engine2
        .open_document(&cdx_path)
        .expect("open native binary .cdx document");
    assert_eq!(engine2.scene.atoms.len(), 13);
    assert_eq!(engine2.scene.bonds.len(), 13);
    assert!(!engine2.is_dirty());
    assert!(engine2.document_path.is_none());
    assert_eq!(props.formula, "C9H8O4");

    let import_receipt = engine2
        .import_file(&cdx_path, false)
        .expect("import_file .cdx merge");
    assert!(import_receipt.ok);
    assert_eq!(engine2.scene.atoms.len(), 26);

    // 5. Symlink-safe atomic write refuses symlink targets on Unix.
    #[cfg(unix)]
    {
        let real_target = root.join("real.txt");
        fs::write(&real_target, b"keep-me").unwrap();
        let link_path = root.join("symlink.cdx");
        std::os::unix::fs::symlink(&real_target, &link_path).unwrap();
        let err = symlink_safe_atomic_write(&link_path, b"evil")
            .expect_err("must refuse writing through symlink");
        assert!(err.contains("symbolic link"));
        assert_eq!(fs::read(&real_target).unwrap(), b"keep-me");
    }

    let _ = fs::remove_dir_all(&root);
}

#[test]
fn nmr_prediction_and_hungarian_auto_assign_emit_exact_camel_case_dto() {
    let mut engine = EngineCore::new();
    engine
        .open_lab_example("phenylacetaldehyde_nmr")
        .expect("open phenylacetaldehyde_nmr example");

    let pred = engine
        .predict_nmr_shifts()
        .expect("predict NMR shifts for phenylacetaldehyde");
    assert!(!pred.proton_shifts.is_empty());
    assert!(!pred.carbon_shifts.is_empty());
    assert_eq!(
        pred.items.len(),
        pred.proton_shifts.len() + pred.carbon_shifts.len()
    );

    let pred_json = serde_json::to_value(&pred).expect("serialize NmrPredictionReportDto");
    assert!(pred_json["proton_shifts"][0].get("atom_id").is_some());
    assert!(pred_json["proton_shifts"][0].get("shift_ppm").is_some());
    // `items` MUST be camelCase (`atomId`, `atomLabel`, `shiftPpm`)!
    assert!(pred_json["items"][0].get("atomId").is_some());
    assert!(pred_json["items"][0].get("atomLabel").is_some());
    assert!(pred_json["items"][0].get("shiftPpm").is_some());
    assert!(pred_json["items"][0].get("atom_id").is_none());

    let suggestions = engine.auto_assign_nmr();
    assert!(
        !suggestions.is_empty(),
        "Hungarian auto-assign should match phenylacetaldehyde multiplets"
    );
    let sug_json = serde_json::to_value(&suggestions[0]).expect("serialize AutoAssignSuggestionDto");
    assert!(sug_json.get("atomId").is_some());
    assert!(sug_json.get("atomLabel").is_some());
    assert!(sug_json.get("multipletId").is_some());
    assert!(sug_json.get("predictedPpm").is_some());
    assert!(sug_json.get("experimentalPpm").is_some());
    assert!(sug_json.get("deltaPpm").is_some());
    assert!(sug_json.get("score").is_some());
    assert!(sug_json.get("atom_id").is_none());

    // Verify every suggested (atomId, multipletId) creates a real assignment link cleanly!
    let first = &suggestions[0];
    let links = engine
        .create_assignment_link(&first.atom_id, &first.multiplet_id, Some("All"))
        .expect("create assignment link from auto-assign suggestion");
    assert_eq!(links.len(), 1);
}

#[test]
fn multi_vendor_processed_spectrum_and_overlay_trace_and_dirty_fix_work() {
    let root = scratch_dir("spectra");
    let csv_path = root.join("synthetic.csv");
    let synth = build_phenylacetaldehyde_synthetic_1h_nmr();
    let mut csv_body = String::from("ppm,intensity\n");
    for (p, y) in synth.ppm_axis.iter().step_by(32).zip(synth.intensities.iter().step_by(32)) {
        use std::fmt::Write as _;
        let _ = writeln!(csv_body, "{p:.5},{y:.4}");
    }
    fs::write(&csv_path, csv_body).unwrap();

    let imported = load_multi_vendor_1d(&csv_path).expect("load CSV spectrum");
    assert_eq!(imported.vendor, DetectedVendorFormat::CsvTsv);

    // 1. Install processed-only spectrum with `mark_dirty = false` (PR #1 dirty guard).
    let mut engine = EngineCore::new();
    assert!(!engine.is_dirty());
    let loaded = engine
        .install_imported_spectrum_1d(&imported, &csv_path, None, false)
        .expect("install processed-only CSV spectrum");
    assert!(!engine.is_dirty(), "mark_dirty=false must keep study clean");
    assert_eq!(loaded.vendor, DetectedVendorFormat::CsvTsv);
    assert!(loaded.loaded.num_points > 100);

    // Verify NMR1 viewport binary rendering works on processed-only spectrum!
    let frame_req = crate::backend::SpectraFrameRequest {
        num_bins: 256,
        ppm_left: 11.0,
        ppm_right: -0.5,
        ph0_deg: 0.0,
        ph1_deg: 0.0,
        pivot_ppm: 5.0,
        arpls_enabled: false,
        arpls_log10_lambda: 6.0,
        solvent_ref_ppm: None,
        dragging_phase: false,
    };
    let nmr1 = engine
        .render_spectra_frame_nmr1(&frame_req)
        .expect("render NMR1 frame for processed-only spectrum");
    assert_eq!(
        u32::from_le_bytes([nmr1[0], nmr1[1], nmr1[2], nmr1[3]]),
        crate::ipc_wire::NMR1_MAGIC
    );

    // 2. Overlay trace DTO uses camelCase `ppmPoints` and `offsetY`.
    let trace = imported_spectrum_to_overlay_trace(&synth, "#2563eb").expect("overlay trace");
    assert!(trace.ppm_points.len() <= 2048);
    assert_eq!(trace.ppm_points.len(), trace.intensities.len());
    let trace_json = serde_json::to_value(&trace).expect("serialize SpectraOverlayTraceDto");
    assert!(trace_json.get("ppmPoints").is_some());
    assert!(trace_json.get("offsetY").is_some());
    assert!(trace_json.get("ppm_points").is_none());

    // 3. PR #1 Bruker auto-load dirty fix (when bundled BMRB fixture exists in repo).
    if let Some(first) = EngineCore::list_dev_bmrb_fixtures().first() {
        let mut clean_engine = EngineCore::new();
        assert!(!clean_engine.is_dirty());
        clean_engine
            .open_bruker_1d_with_dirty(&first.path, false)
            .expect("auto-load bruker with mark_dirty=false");
        assert!(
            !clean_engine.is_dirty(),
            "auto-loading BMRB fixture with mark_dirty=false must NOT mark study dirty"
        );

        clean_engine
            .open_bruker_1d(&first.path)
            .expect("explicit open_bruker_1d defaults mark_dirty=true");
        assert!(
            clean_engine.is_dirty(),
            "explicit open_bruker_1d must still mark study dirty"
        );
    }

    let _ = fs::remove_dir_all(&root);
}

#[test]
fn all_four_lab_examples_load_cleanly_with_dirty_false() {
    let mut engine = EngineCore::new();
    // Simulate prior unsaved edits to confirm opening a lab example resets `dirty = false`.
    engine.dirty = true;

    for &(id, expected_mode, expect_spectra, expect_stoich) in &[
        ("suzuki_scheme", "draw", false, true),
        ("paclitaxel_plate", "draw", false, false),
        ("phenylacetaldehyde_nmr", "assign", true, false),
        ("ibuprofen_stereo", "draw", false, false),
    ] {
        engine.dirty = true;
        let res = engine
            .open_lab_example(id)
            .unwrap_or_else(|e| panic!("open_lab_example({id}) failed: {e}"));
        assert_eq!(res.id, id);
        assert_eq!(res.mode, expected_mode);
        assert_eq!(res.open_stoichiometry, Some(expect_stoich));
        assert!(!res.study.dirty, "{id} must reset study.dirty = false");
        assert!(!engine.is_dirty(), "{id} must reset engine.dirty = false");
        assert_eq!(res.spectra.is_some(), expect_spectra, "{id} spectra presence");
        assert!(!engine.scene.atoms.is_empty());
    }
}

#[test]
fn fallback_scene_from_smiles_handles_multibyte_utf8_and_bounds_without_panicking() {
    for bad in ["C–C", "β-D-Glc", "N–methyl"] {
        let res = fallback_scene_from_smiles(bad, "acs_14_4pt", 14.4);
        assert!(
            res.is_err(),
            "multi-byte UTF-8 input `{bad}` must return Err cleanly without panicking"
        );
    }

    // Valid two-letter halogens (`Cl`, `Br`) still parse cleanly via raw byte slice matching.
    let halo = fallback_scene_from_smiles("ClCCBr", "acs_14_4pt", 14.4)
        .expect("ClCCBr must parse cleanly");
    assert_eq!(halo.atoms.len(), 4);
    assert_eq!(halo.atoms[0].element, "Cl");
    assert_eq!(halo.atoms[3].element, "Br");

    // Enforces 8,192-byte and 1,000-atom upper bounds cleanly.
    let too_many_atoms = "C".repeat(1_001);
    assert!(fallback_scene_from_smiles(&too_many_atoms, "acs_14_4pt", 14.4).is_err());

    let too_many_bytes = format!("{}{}", "(".repeat(8_200), "C");
    assert!(fallback_scene_from_smiles(&too_many_bytes, "acs_14_4pt", 14.4).is_err());
}

#[test]
fn symlink_safe_atomic_write_refuses_user_symlink_dir_and_allows_temp_paths() {
    let root = scratch_dir("symlink_parent");

    // Legitimate path under std::env::temp_dir() (which traverses `/var` on macOS) works.
    let ok_path = root.join("nested").join("output.txt");
    symlink_safe_atomic_write(&ok_path, b"hello").expect("write under temp_dir should succeed");
    assert_eq!(fs::read(&ok_path).unwrap(), b"hello");

    // On macOS, a direct `/tmp/<file>` path also works via canonicalized parent resolution.
    #[cfg(target_os = "macos")]
    {
        let tmp_file = PathBuf::from(format!(
            "/tmp/bondsmith_w3_fix3_test_{}.txt",
            uuid::Uuid::now_v7()
        ));
        symlink_safe_atomic_write(&tmp_file, b"macos-tmp")
            .expect("write directly in /tmp on macOS should succeed");
        assert_eq!(fs::read(&tmp_file).unwrap(), b"macos-tmp");
        let _ = fs::remove_file(&tmp_file);
    }

    // User-created symlinked parent directory is still strictly refused.
    #[cfg(unix)]
    {
        let real_dir = root.join("real_dir");
        fs::create_dir_all(&real_dir).unwrap();
        let link_dir = root.join("link_dir");
        std::os::unix::fs::symlink(&real_dir, &link_dir).unwrap();
        let err = symlink_safe_atomic_write(&link_dir.join("evil.txt"), b"nope")
            .expect_err("must refuse writing into user symlink directory");
        assert!(err.contains("symbolic link directory"));
        assert!(!real_dir.join("evil.txt").exists());
    }

    let _ = fs::remove_dir_all(&root);
}
