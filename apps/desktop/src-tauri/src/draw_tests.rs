//! End-to-end interactive Draw / Spectra tests driving `EngineCore` through the exact JSON payloads
//! the React canvas sends (`draw_apply_edit` / `draw_apply_action` / `draw_preview_edit`).

use std::collections::BTreeSet;

use chem_layout::{FontRegistry, HitKind, LayoutOptions, compile_scene, median_bond_length_pt};
use chem_model::{BondOrder, BondStereo, SceneGraph};

use crate::backend::{EditReceipt, EngineCore, SpectraFrameRequest, UpdateRecipeRequest};
use crate::draw_ops::{self, DrawOp};
use crate::ipc_wire::Nmr1Envelope;

const L: f64 = 14.4;
const NAPHTHALENE_INCHIKEY: &str = "UFWIBTONFRDIAS-UHFFFAOYSA-N";
const ASPIRIN_INCHIKEY: &str = "BSYNRYMUTXBXSQ-UHFFFAOYSA-N";

fn rdkit_available() -> bool {
    match chem_rdkit_bridge::bridge() {
        Ok(_) => true,
        Err(e) => {
            assert!(
                std::env::var("BONDSMITH_REQUIRE_RDKIT").as_deref() != Ok("1"),
                "BONDSMITH_REQUIRE_RDKIT=1 but libchem_rdkit unavailable: {e}"
            );
            false
        }
    }
}

fn rdkit_inchikey(smiles: &str) -> String {
    let rd = chem_rdkit_bridge::bridge().expect("rdkit");
    rd.from_smiles(smiles)
        .expect("parse reference SMILES")
        .inchikey
        .expect("reference InChIKey")
}

fn edit(engine: &mut EngineCore, json: &str) -> EditReceipt {
    let op: DrawOp = serde_json::from_str(json).unwrap_or_else(|e| panic!("bad op json {json}: {e}"));
    engine
        .apply_edit(&op)
        .unwrap_or_else(|e| panic!("edit {json} failed: {e}"))
}

fn blank_engine() -> EngineCore {
    let mut e = EngineCore::new();
    edit(&mut e, r#"{"op":"clear_canvas"}"#);
    e
}

fn bond_lengths(g: &SceneGraph) -> Vec<f64> {
    g.bonds
        .iter()
        .map(|b| {
            let p = g.atom(b.begin).unwrap().position;
            let q = g.atom(b.end).unwrap().position;
            (q.x - p.x).hypot(q.y - p.y)
        })
        .collect()
}

fn min_atom_separation(g: &SceneGraph) -> f64 {
    let mut best = f64::INFINITY;
    for (i, a) in g.atoms.iter().enumerate() {
        for b in &g.atoms[i + 1..] {
            best = best.min((a.position.x - b.position.x).hypot(a.position.y - b.position.y));
        }
    }
    best
}

fn count_order(g: &SceneGraph, order: BondOrder) -> usize {
    g.bonds.iter().filter(|b| b.order == order).count()
}

/// Compiles through `chem-layout` exactly like `draw_get_scene_binary` and checks zero ink overlaps.
fn compile_checked(engine: &EngineCore) -> chem_layout::DisplayScene {
    let mut fonts = FontRegistry::new();
    let display = compile_scene(&engine.scene, &engine.active_style(), &mut fonts, LayoutOptions::default())
        .expect("compile edited scene");
    assert_eq!(display.count_bond_label_overlaps(), 0, "zero bond/label ink overlaps");
    display
}

fn atom_anchor(display: &chem_layout::DisplayScene, id: &str) -> (f64, f64) {
    let h = display
        .hit_entries
        .iter()
        .find(|h| h.kind == HitKind::Atom && h.id == id)
        .unwrap_or_else(|| panic!("no atom hit entry {id}"));
    (f64::from(h.anchor_x), f64::from(h.anchor_y))
}

#[test]
fn default_scene_is_true_ortho_aspirin() {
    let engine = EngineCore::new();
    let (comp, dummies) = draw_ops::composition_of(&engine.scene);
    assert_eq!(dummies, 0);
    assert_eq!(comp.hill_formula(), "C9H8O4");
    if !rdkit_available() {
        return;
    }
    let rd = chem_rdkit_bridge::bridge().unwrap();
    let mol = rd
        .properties_from_molblock(&draw_ops::write_molblock_v3000(&engine.scene))
        .expect("molblock props");
    assert_eq!(mol.inchikey.as_deref(), Some(ASPIRIN_INCHIKEY));
    assert_eq!(engine.properties.inchi_key, ASPIRIN_INCHIKEY);
}

#[test]
fn stamp_benzene_on_empty_canvas_exact_geometry_kekule_and_display_position() {
    let mut e = blank_engine();
    assert!(e.scene.atoms.is_empty());
    assert_eq!(e.properties.formula, "—", "cleared canvas must not show stale aspirin");

    let r = edit(&mut e, r#"{"op":"stamp_ring","ring":"benzene","x":40.0,"y":-20.0}"#);
    assert!(r.ok);
    assert_eq!(e.scene.atoms.len(), 6);
    assert_eq!(e.scene.bonds.len(), 6);
    assert_eq!(count_order(&e.scene, BondOrder::Double), 3);
    for l in bond_lengths(&e.scene) {
        assert!((l - L).abs() < 1e-9, "bond {l} != 14.4 pt");
    }
    assert_eq!(r.properties.formula, "C6H6");
    assert_eq!(e.properties.formula, "C6H6");

    // Y-flip boundary: ring centroid in DISPLAY space equals the clicked display point.
    let display = compile_checked(&e);
    let (mut sx, mut sy) = (0.0, 0.0);
    for a in &e.scene.atoms {
        let (x, y) = atom_anchor(&display, &a.id.to_string());
        sx += x;
        sy += y;
    }
    assert!((sx / 6.0 - 40.0).abs() < 0.5 && (sy / 6.0 + 20.0).abs() < 0.5, "centroid ({}, {})", sx / 6.0, sy / 6.0);

    if rdkit_available() {
        e.refresh_properties(true);
        assert_eq!(e.properties.inchi_key, rdkit_inchikey("c1ccccc1"));
        assert_eq!(e.properties.smiles, "c1ccccc1");
    }
}

#[test]
fn fuse_benzene_onto_benzene_bond_gives_naphthalene() {
    let mut e = blank_engine();
    edit(&mut e, r#"{"op":"stamp_ring","ring":"benzene","x":0.0,"y":0.0}"#);
    let undo_before = e.undo_stack.len();
    let r = edit(&mut e, r#"{"op":"fuse_ring","ring":"benzene","bond_id":"b_2"}"#);
    assert_eq!(e.undo_stack.len(), undo_before + 1, "fusion is ONE undo step");
    assert_eq!(e.scene.atoms.len(), 10);
    assert_eq!(e.scene.bonds.len(), 11);
    assert_eq!(count_order(&e.scene, BondOrder::Double), 5, "naphthalene Kekule");
    assert!(min_atom_separation(&e.scene) > 0.9 * L, "no duplicate / overlapping atoms");
    for l in bond_lengths(&e.scene) {
        assert!((l - L).abs() < 1e-6);
    }
    assert_eq!(r.properties.formula, "C10H8");
    compile_checked(&e);
    if rdkit_available() {
        e.refresh_properties(true);
        assert_eq!(e.properties.formula, "C10H8");
        assert_eq!(e.properties.inchi_key, NAPHTHALENE_INCHIKEY);
        assert_eq!(rdkit_inchikey("c1ccc2ccccc2c1"), NAPHTHALENE_INCHIKEY);
    }

    // Hover `a` on another outer bond -> anthracene/phenanthrene (14 C), still no collisions.
    let outer = e
        .scene
        .bonds
        .iter()
        .find(|b| {
            let deg = |a| draw_ops::neighbors(&e.scene, a).len();
            deg(b.begin) == 2 && deg(b.end) == 2
        })
        .map(|b| b.id.to_string())
        .expect("outer bond");
    e.apply_draw_action("bond.fuse_ring.benzene", Some(&outer)).expect("hover a");
    assert_eq!(e.scene.atoms.len(), 14);
    assert_eq!(e.scene.bonds.len(), 16);
    assert_eq!(count_order(&e.scene, BondOrder::Double), 7);
    assert!(min_atom_separation(&e.scene) > 0.9 * L);
    assert_eq!(e.properties.formula, "C14H10");
}

#[test]
fn fuse_benzene_on_cyclohexane_bond_makes_aromatic_tetralin() {
    let mut e = blank_engine();
    edit(&mut e, r#"{"op":"stamp_ring","ring":"cyclohexane","x":0.0,"y":0.0}"#);
    edit(&mut e, r#"{"op":"fuse_ring","ring":"benzene","bond_id":"b_1"}"#);
    assert_eq!(e.properties.formula, "C10H12");
    assert_eq!(count_order(&e.scene, BondOrder::Double), 3);
    if rdkit_available() {
        e.refresh_properties(true);
        assert_eq!(e.properties.inchi_key, rdkit_inchikey("C1CCc2ccccc2C1"));
    }
}

#[test]
fn sprout_rings_onto_atoms_without_collisions() {
    // Terminal atom (ethane end) becomes a ring vertex: toluene / methyl-cycloalkanes.
    for (ring, formula) in [
        ("benzene", "C7H8"),
        ("cyclohexane", "C7H14"),
        ("cyclopentane", "C6H12"),
        ("cyclobutane", "C5H10"),
        ("cyclopropane", "C4H8"),
    ] {
        let mut e = blank_engine();
        edit(&mut e, r#"{"op":"bond_at_point","x":0.0,"y":0.0}"#);
        edit(&mut e, &format!(r#"{{"op":"ring_on_atom","ring":"{ring}","atom_id":"a_2"}}"#));
        assert_eq!(e.properties.formula, formula, "{ring}");
        assert!(min_atom_separation(&e.scene) > 0.9 * L, "{ring} collides");
        for l in bond_lengths(&e.scene) {
            assert!((l - L).abs() < 1e-6, "{ring} bond {l}");
        }
        compile_checked(&e);
    }

    // Ring atom: benzene -> pendant biphenyl, cyclohexane on cyclohexane -> spiro[5.5]undecane.
    let mut e = blank_engine();
    edit(&mut e, r#"{"op":"stamp_ring","ring":"benzene","x":0.0,"y":0.0}"#);
    edit(&mut e, r#"{"op":"ring_on_atom","ring":"benzene","atom_id":"a_1"}"#);
    assert_eq!(e.properties.formula, "C12H10");
    assert_eq!(count_order(&e.scene, BondOrder::Double), 6);
    assert!(min_atom_separation(&e.scene) > 0.9 * L);

    let mut e = blank_engine();
    edit(&mut e, r#"{"op":"stamp_ring","ring":"cyclohexane","x":0.0,"y":0.0}"#);
    edit(&mut e, r#"{"op":"ring_on_atom","ring":"cyclohexane","atom_id":"a_3"}"#);
    assert_eq!(e.properties.formula, "C11H20");
    assert_eq!(e.scene.atoms.len(), 11);
    assert!(min_atom_separation(&e.scene) > 0.9 * L);

    // Hover hotkeys 3/4/5/6 on the default aspirin methyl carbon.
    for n in [3, 4, 5, 6] {
        let mut e = EngineCore::new();
        e.apply_draw_action(&format!("atom.sprout_ring.{n}"), Some("a_13"))
            .unwrap_or_else(|err| panic!("sprout {n}: {err}"));
        assert_eq!(e.scene.atoms.len(), 13 + n - 1);
        assert!(min_atom_separation(&e.scene) > 0.6 * L, "sprout {n} collides");
        compile_checked(&e);
    }
}

#[test]
fn bond_tool_click_drag_cycle_wedge_and_ring_closure() {
    let mut e = blank_engine();
    edit(&mut e, r#"{"op":"bond_at_point","x":0.0,"y":0.0,"preset":"single"}"#);
    assert_eq!(e.properties.formula, "C2H6");
    let d = compile_checked(&e);
    let (x1, y1) = atom_anchor(&d, "a_1");
    let (x2, y2) = atom_anchor(&d, "a_2");
    assert!(((x2 - x1).hypot(y2 - y1) - L).abs() < 1e-3);
    assert!(y2 < y1 && x2 > x1, "default 30 degree bond rises to the upper right on screen");

    // Drag straight DOWN on screen (display +90 deg): new atom must land 14.4 pt lower on screen.
    edit(&mut e, r#"{"op":"bond_from_atom","atom_id":"a_1","angle_deg":90.0}"#);
    let d = compile_checked(&e);
    let (x3, y3) = atom_anchor(&d, "a_3");
    assert!((x3 - x1).abs() < 1e-3 && (y3 - (y1 + L)).abs() < 1e-3, "display Y-down respected");

    // Click on atom (no angle) -> optimal 120 degree open valence angle.
    edit(&mut e, r#"{"op":"bond_from_atom","atom_id":"a_2"}"#);
    let g = &e.scene;
    let p = |id: u64| g.atoms.iter().find(|a| a.id.0 == id).unwrap().position;
    let (a1, a2, a4) = (p(1), p(2), p(4));
    let ang = |u: chem_model::Point2D, v: chem_model::Point2D| (v.y - u.y).atan2(v.x - u.x);
    let mut diff = (ang(a2, a1) - ang(a2, a4)).to_degrees().abs();
    if diff > 180.0 {
        diff = 360.0 - diff;
    }
    assert!((diff - 120.0).abs() < 0.5, "sprout angle {diff}");

    // Cycle Single -> Double -> Triple -> Single.
    for expected in [BondOrder::Double, BondOrder::Triple, BondOrder::Single] {
        edit(&mut e, r#"{"op":"bond_click","bond_id":"b_1","preset":"single"}"#);
        assert_eq!(e.scene.bond("b_1".parse().unwrap()).unwrap().order, expected);
    }
    // Wedge preset applies, repeat flips direction.
    edit(&mut e, r#"{"op":"bond_click","bond_id":"b_1","preset":"solid_wedge"}"#);
    let b = e.scene.bond("b_1".parse().unwrap()).unwrap().clone();
    assert_eq!(b.stereo, BondStereo::SolidWedge);
    edit(&mut e, r#"{"op":"bond_click","bond_id":"b_1","preset":"solid_wedge"}"#);
    let b2 = e.scene.bond("b_1".parse().unwrap()).unwrap();
    assert_eq!((b2.begin, b2.end), (b.end, b.begin));
    edit(&mut e, r#"{"op":"bond_from_atom","atom_id":"a_1","preset":"hashed_wedge","angle_deg":180.0}"#);
    let hashed = e.scene.bonds.last().unwrap();
    assert_eq!(hashed.stereo, BondStereo::HashedWedge);
    assert_eq!(hashed.begin.0, 1, "narrow end at the source atom");

    // Magnetic merge: chain of 6 carbons, then drag end -> start closes cyclohexane (no new atoms).
    let mut e = blank_engine();
    edit(&mut e, r#"{"op":"chain","x":0.0,"y":0.0,"angle_deg":0.0,"bonds":5}"#);
    assert_eq!(e.properties.formula, "C6H14");
    edit(&mut e, r#"{"op":"bond_from_atom","atom_id":"a_6","to_atom_id":"a_1"}"#);
    assert_eq!(e.scene.atoms.len(), 6);
    assert_eq!(e.scene.bonds.len(), 6);
    assert_eq!(e.properties.formula, "C6H12");
}

#[test]
fn chain_tool_hexane_zigzag_single_undo_step() {
    let mut e = blank_engine();
    let undo_before = e.undo_stack.len();
    let r = edit(&mut e, r#"{"op":"chain","from_atom_id":null,"x":10.0,"y":5.0,"angle_deg":0.0,"bonds":5}"#);
    assert_eq!(e.undo_stack.len(), undo_before + 1);
    assert_eq!(e.scene.atoms.len(), 6);
    assert_eq!(r.properties.formula, "C6H14");
    for l in bond_lengths(&e.scene) {
        assert!((l - L).abs() < 1e-6);
    }
    // Every internal angle is 120 degrees (zig-zag).
    for w in e.scene.atoms.windows(3) {
        let (a, b, c) = (w[0].position, w[1].position, w[2].position);
        let v1 = (a.x - b.x, a.y - b.y);
        let v2 = (c.x - b.x, c.y - b.y);
        let cos = (v1.0 * v2.0 + v1.1 * v2.1) / (L * L);
        assert!((cos.acos().to_degrees() - 120.0).abs() < 0.01);
    }
    compile_checked(&e);
    e.apply_draw_action("history.undo", None).unwrap();
    assert!(e.scene.atoms.is_empty(), "one undo removes the whole chain");
    e.apply_draw_action("history.redo", None).unwrap();
    assert_eq!(e.scene.atoms.len(), 6);
    assert_eq!(e.properties.formula, "C6H14");

    // Chain grown from an existing atom.
    edit(&mut e, r#"{"op":"chain","from_atom_id":"a_6","x":0.0,"y":0.0,"angle_deg":-90.0,"bonds":2}"#);
    assert_eq!(e.properties.formula, "C8H18");
}

#[test]
fn eraser_and_selection_delete_move() {
    let mut e = blank_engine();
    edit(&mut e, r#"{"op":"chain","x":0.0,"y":0.0,"angle_deg":0.0,"bonds":5}"#);
    edit(&mut e, r#"{"op":"erase_bond","bond_id":"b_5"}"#);
    assert_eq!(e.scene.atoms.len(), 5, "orphaned terminal carbon removed");
    assert_eq!(e.properties.formula, "C5H12");
    edit(&mut e, r#"{"op":"erase_atom","atom_id":"a_3"}"#);
    assert_eq!(e.properties.formula, "C4H12", "a_1-a_2 ethane + a_4-a_5 ethane");
    e.scene.validate().unwrap();

    let mut e = blank_engine();
    edit(&mut e, r#"{"op":"stamp_ring","ring":"benzene","x":0.0,"y":0.0}"#);
    let before: Vec<_> = e.scene.atoms.iter().map(|a| a.position).collect();
    edit(
        &mut e,
        r#"{"op":"move_atoms","atom_ids":["a_1","a_2","a_3","a_4","a_5","a_6"],"dx":10.0,"dy":5.0}"#,
    );
    for (a, p) in e.scene.atoms.iter().zip(&before) {
        assert!((a.position.x - p.x - 10.0).abs() < 1e-9);
        assert!((a.position.y - p.y + 5.0).abs() < 1e-9, "display +dy moves scene -y");
    }
    edit(&mut e, r#"{"op":"delete_selection","atom_ids":["a_1"],"bond_ids":["b_3"]}"#);
    e.scene.validate().unwrap();
    assert_eq!(e.scene.atoms.len(), 5);
    assert_eq!(e.scene.bonds.len(), 3);

    // Hover Backspace on the last atom of a lone CH4 empties the canvas (no refusal).
    let mut e = blank_engine();
    edit(&mut e, r#"{"op":"set_label","atom_id":null,"x":0.0,"y":0.0,"text":"C"}"#);
    assert_eq!(e.properties.formula, "CH4");
    e.apply_draw_action("atom.delete", Some("a_1")).unwrap();
    assert!(e.scene.atoms.is_empty());
    assert_eq!(e.properties.formula, "—");
}

#[test]
fn inline_labels_elements_and_nhboc_superatom() {
    let mut e = blank_engine();
    edit(&mut e, r#"{"op":"stamp_ring","ring":"benzene","x":0.0,"y":0.0}"#);
    edit(&mut e, r#"{"op":"bond_from_atom","atom_id":"a_1"}"#);
    let tail = e.scene.atoms.last().unwrap().id.to_string();

    let cases = [
        ("OH", "C6H6O", "Oc1ccccc1"),
        ("NH2", "C6H7N", "Nc1ccccc1"),
        ("Cl", "C6H5Cl", "Clc1ccccc1"),
        ("NHBoc", "C11H15NO2", "CC(C)(C)OC(=O)Nc1ccccc1"),
        ("CO2Me", "C8H8O2", "COC(=O)c1ccccc1"),
        ("CF3", "C7H5F3", "FC(F)(F)c1ccccc1"),
        ("NO2", "C6H5NO2", "O=[N+]([O-])c1ccccc1"),
        ("TMS", "C9H14Si", "C[Si](C)(C)c1ccccc1"),
        ("Ph", "C12H10", "c1ccc(-c2ccccc2)cc1"),
        ("CHO", "C7H6O", "O=Cc1ccccc1"),
        ("COOH", "C7H6O2", "OC(=O)c1ccccc1"),
        ("Br", "C6H5Br", "Brc1ccccc1"),
    ];
    let have_rdkit = rdkit_available();
    for (text, formula, smiles) in cases {
        let json = format!(r#"{{"op":"set_label","atom_id":"{tail}","text":"{text}"}}"#);
        let r = edit(&mut e, &json);
        assert_eq!(r.properties.formula, formula, "label {text}");
        let display = compile_checked(&e);
        let joined: String = display.glyph_runs.iter().map(|g| g.text.as_str()).collect();
        assert!(!joined.is_empty(), "label {text} rendered");
        if have_rdkit {
            e.refresh_properties(true);
            assert_eq!(e.properties.inchi_key, rdkit_inchikey(smiles), "InChIKey for {text}");
        }
    }
    let nhboc = e.scene.superatoms.iter().all(|s| s.auto_rtl);
    assert!(nhboc);

    // Unknown text is an explicit error, never a silent no-op.
    let op: DrawOp = serde_json::from_str(&format!(r#"{{"op":"set_label","atom_id":"{tail}","text":"Xyzzy"}}"#)).unwrap();
    assert!(e.apply_edit(&op).is_err());
}

#[test]
fn coordgen_cleanup_of_hand_drawn_structure_rescales_and_undoes() {
    if !rdkit_available() {
        return;
    }
    let mut e = blank_engine();
    edit(&mut e, r#"{"op":"stamp_ring","ring":"benzene","x":0.0,"y":0.0}"#);
    edit(&mut e, r#"{"op":"chain","from_atom_id":"a_1","x":0.0,"y":0.0,"angle_deg":-60.0,"bonds":3}"#);
    edit(&mut e, r#"{"op":"set_label","atom_id":"a_9","text":"NHBoc"}"#);
    // Second fragment + distortion so cleanup has real work to do.
    edit(&mut e, r#"{"op":"bond_at_point","x":120.0,"y":40.0}"#);
    edit(&mut e, r#"{"op":"move_atoms","atom_ids":["a_2","a_8"],"dx":7.0,"dy":-4.0}"#);
    let formula = e.properties.formula.clone();
    let n = e.scene.atoms.len();
    let undo_before = e.undo_stack.len();
    let positions_before: Vec<_> = e.scene.atoms.iter().map(|a| a.position).collect();

    let r = e
        .apply_draw_action("structure.cleanup_2d", None)
        .expect("CoordGen cleanup");
    assert!(r.ok, "{}", r.message);
    assert_eq!(e.undo_stack.len(), undo_before + 1);
    assert_eq!(e.scene.atoms.len(), n);
    assert_eq!(e.properties.formula, formula);
    assert_eq!(e.scene.superatoms.len(), 1, "superatom survives cleanup");
    let med = median_bond_length_pt(&e.scene).unwrap();
    assert!((med - L).abs() < 0.01, "median {med}");
    compile_checked(&e);

    e.apply_draw_action("history.undo", None).unwrap();
    let positions_after: Vec<_> = e.scene.atoms.iter().map(|a| a.position).collect();
    assert_eq!(positions_before, positions_after);

    // Empty canvas cleanup is an explicit error.
    let mut blank = blank_engine();
    assert!(blank.apply_draw_action("structure.cleanup_2d", None).is_err());
}

#[test]
fn preview_is_exact_dry_run_and_never_mutates() {
    let mut e = blank_engine();
    edit(&mut e, r#"{"op":"stamp_ring","ring":"benzene","x":0.0,"y":0.0}"#);
    let undo = e.undo_stack.len();
    let op: DrawOp = serde_json::from_str(r#"{"op":"fuse_ring","ring":"benzene","bond_id":"b_4"}"#).unwrap();
    let pv = e.preview_edit(&op).expect("preview");
    assert_eq!(pv.added.len(), 5, "5 new bonds (shared bond unchanged)");
    assert_eq!(pv.added.iter().filter(|b| b.order == 2).count(), 2);
    assert_eq!(pv.new_atoms.len(), 4);
    assert_eq!(e.scene.atoms.len(), 6, "preview does not mutate");
    assert_eq!(e.undo_stack.len(), undo);

    // Committed geometry equals the previewed ghost exactly (display coordinates).
    e.apply_edit(&op).unwrap();
    let d = compile_checked(&e);
    for p in &pv.new_atoms {
        let hit = d.hit_entries.iter().any(|h| {
            h.kind == HitKind::Atom
                && (f64::from(h.anchor_x) - p[0]).abs() < 1e-3
                && (f64::from(h.anchor_y) - p[1]).abs() < 1e-3
        });
        assert!(hit, "ghost atom {p:?} must match committed anchor");
    }

    let erase: DrawOp = serde_json::from_str(r#"{"op":"erase_atom","atom_id":"a_1"}"#).unwrap();
    let pv = e.preview_edit(&erase).unwrap();
    assert_eq!(pv.removed.len(), 2);
    assert_eq!(pv.removed_atoms.len(), 1);
}

/// Every hover / palette action bound in `src/data/keymaps.ts` must do real work (or be an explicit
/// frontend-only action). Unknown actions return `Err` — never a silent "recorded" success.
#[test]
fn keymap_contract_every_bound_draw_action_is_implemented() {
    let src = include_str!("../../src/data/keymaps.ts");
    let mut actions = BTreeSet::new();
    for line in src.lines() {
        if let Some(i) = line.find("action: \"") {
            let rest = &line[i + 9..];
            if let Some(j) = rest.find('"') {
                actions.insert(rest[..j].to_owned());
            }
        }
    }
    assert!(actions.len() > 40, "parsed {} actions", actions.len());

    let frontend_prefixes = ["mode.", "ui.", "view.", "clipboard.", "tool.", "draw.", "spectra.", "study."];
    let frontend_exact = ["atom.inline_label_edit"];
    let mut checked = 0;
    for action in &actions {
        if frontend_prefixes.iter().any(|p| action.starts_with(p)) || frontend_exact.contains(&action.as_str()) {
            continue;
        }
        if action == "structure.cleanup_2d" && !rdkit_available() {
            continue;
        }
        let mut e = EngineCore::new();
        // Aspirin: a_13 = methyl carbon, b_1 = ring double bond, b_13 = acetyl C-CH3 single bond.
        let target = if action.starts_with("atom.") {
            Some("a_13")
        } else if action.starts_with("bond.double_offset") {
            Some("b_1")
        } else if action.starts_with("bond.") {
            Some("b_13")
        } else {
            None
        };
        if action == "history.undo" || action == "history.redo" {
            e.apply_draw_action("atom.set_element.N", Some("a_13")).unwrap();
            if action == "history.redo" {
                e.apply_draw_action("history.undo", None).unwrap();
            }
        }
        let r = e
            .apply_draw_action(action, target)
            .unwrap_or_else(|err| panic!("bound action `{action}` failed: {err}"));
        assert!(r.ok, "`{action}` not ok: {}", r.message);
        e.scene.validate().unwrap();
        compile_checked(&e);
        checked += 1;
    }
    assert!(checked >= 35, "only {checked} backend actions checked");

    let mut e = EngineCore::new();
    assert!(e.apply_draw_action("tool.brackets", None).is_err());
    assert!(e.apply_draw_action("bogus.action", Some("a_1")).is_err());
}

#[test]
fn live_properties_follow_edits_undo_and_never_stay_aspirin() {
    let mut e = EngineCore::new();
    assert_eq!(e.properties.formula, "C9H8O4");
    let r = e.apply_draw_action("atom.set_element.N", Some("a_13")).unwrap();
    assert_eq!(r.properties.formula, "C8H7NO4");
    e.apply_draw_action("history.undo", None).unwrap();
    assert_eq!(e.properties.formula, "C9H8O4");
    edit(&mut e, r#"{"op":"clear_canvas"}"#);
    edit(&mut e, r#"{"op":"stamp_ring","ring":"benzene","x":0.0,"y":0.0}"#);
    edit(&mut e, r#"{"op":"fuse_ring","ring":"benzene","bond_id":"b_1"}"#);
    assert_eq!(e.properties.formula, "C10H8");
    assert!((e.properties.ciaaw_mw - 128.174).abs() < 0.01, "MW {}", e.properties.ciaaw_mw);
    assert!((e.properties.codata_exact_mass - 128.0626).abs() < 0.001);
    assert!((e.properties.esi_m_plus_h - e.properties.codata_exact_mass - 1.007_276).abs() < 1e-5);
    assert_ne!(e.properties.inchi_key, ASPIRIN_INCHIKEY);
}

#[test]
fn all_bmrb_samples_open_autophase_baseline_reference_and_drag_phase() {
    let fixtures = EngineCore::list_dev_bmrb_fixtures();
    assert!(fixtures.len() >= 4, "found {} fixtures", fixtures.len());
    let mut e = EngineCore::new();
    for fx in &fixtures {
        let loaded = e
            .open_bruker_1d(&fx.path)
            .unwrap_or_else(|err| panic!("open {}: {err}", fx.id));
        assert!(loaded.num_points > 1000, "{}", fx.id);
        assert!(loaded.ppm_left > loaded.ppm_right);

        let ap = e.run_auto_phase().expect("auto-phase");
        assert!(ap.ph0_deg.is_finite() && ap.ph1_deg.is_finite());

        let frame = |e: &EngineCore, dragging: bool, ph0: f64| {
            let req = SpectraFrameRequest {
                num_bins: 1024,
                ppm_left: loaded.ppm_left as f32,
                ppm_right: loaded.ppm_right as f32,
                ph0_deg: ph0 as f32,
                ph1_deg: ap.ph1_deg as f32,
                pivot_ppm: ap.pivot_ppm as f32,
                arpls_enabled: true,
                arpls_log10_lambda: 6.0,
                solvent_ref_ppm: loaded.solvent_ref_ppm.map(|v| v as f32),
                dragging_phase: dragging,
            };
            let bytes = e.render_spectra_frame_nmr1(&req).expect("NMR1 frame");
            Nmr1Envelope::decode(&bytes).expect("decode NMR1")
        };

        // Drag-phase: PH0 +45 degrees visibly changes the envelope.
        let a = frame(&e, true, ap.ph0_deg);
        let b = frame(&e, true, ap.ph0_deg + 45.0);
        assert_eq!(a.num_bins(), 1024);
        assert_ne!(a.min_max_bins, b.min_max_bins, "{}: drag-phase must change the trace", fx.id);

        // Baseline toggle + lambda reach the backend recipe and change the processed data.
        let off = e
            .reprocess_bruker_recipe(UpdateRecipeRequest {
                ph0_deg: None,
                ph1_deg: None,
                pivot_ppm: None,
                arpls_enabled: Some(false),
                arpls_log10_lambda: None,
                auto_reference: None,
                manual_shift_delta_ppm: None,
            })
            .expect("baseline off");
        assert!(!off.arpls_enabled);
        let f_off = frame(&e, false, ap.ph0_deg);
        let on = e
            .reprocess_bruker_recipe(UpdateRecipeRequest {
                ph0_deg: None,
                ph1_deg: None,
                pivot_ppm: None,
                arpls_enabled: Some(true),
                arpls_log10_lambda: Some(4.0),
                auto_reference: None,
                manual_shift_delta_ppm: None,
            })
            .expect("baseline on");
        assert!(on.arpls_enabled);
        assert!((on.arpls_log10_lambda - 4.0).abs() < 0.2, "lambda {}", on.arpls_log10_lambda);
        let f_on = frame(&e, false, ap.ph0_deg);
        assert_ne!(f_off.min_max_bins, f_on.min_max_bins, "{}: baseline must change the trace", fx.id);

        let refd = e
            .reprocess_bruker_recipe(UpdateRecipeRequest {
                ph0_deg: None,
                ph1_deg: None,
                pivot_ppm: None,
                arpls_enabled: None,
                arpls_log10_lambda: None,
                auto_reference: Some(true),
                manual_shift_delta_ppm: None,
            })
            .expect("solvent lock-ref");
        assert!(refd.solvent_ref_ppm.is_none_or(f64::is_finite));
    }
}

/// Regression for "the bond doesn't get added at the angle it says": the committed atom's compiled
/// DisplayScene anchor must land exactly where the Y-down ghost (angle, 14.4 pt) points, < 0.05 pt,
/// in every quadrant — for drags from an atom, drags from empty space, and chains.
#[test]
fn committed_bond_lands_on_ghost_in_all_quadrants() {
    for angle in [0.0_f64, 30.0, -30.0, 90.0, -90.0, 120.0, -120.0, 180.0, 45.0, -135.0] {
        let rad = angle.to_radians();
        let (ex, ey) = (L * rad.cos(), L * rad.sin());

        // 1. Drag from an existing atom (`bond_from_atom` with the snapped display angle).
        let mut e = blank_engine();
        edit(&mut e, r#"{"op":"set_label","atom_id":null,"x":20.0,"y":-10.0,"text":"C"}"#);
        edit(&mut e, &format!(r#"{{"op":"bond_from_atom","atom_id":"a_1","angle_deg":{angle}}}"#));
        let d = compile_checked(&e);
        let (x1, y1) = atom_anchor(&d, "a_1");
        assert!((x1 - 20.0).abs() < 0.05 && (y1 + 10.0).abs() < 0.05, "start atom at clicked point");
        let (x2, y2) = atom_anchor(&d, "a_2");
        assert!(
            (x2 - x1 - ex).abs() < 0.05 && (y2 - y1 - ey).abs() < 0.05,
            "angle {angle}: ghost end ({ex:.3},{ey:.3}) vs committed ({:.3},{:.3})",
            x2 - x1,
            y2 - y1
        );

        // 2. Drag on empty canvas (`bond_at_point`).
        let mut e = blank_engine();
        edit(&mut e, &format!(r#"{{"op":"bond_at_point","x":-7.5,"y":33.0,"angle_deg":{angle}}}"#));
        let d = compile_checked(&e);
        let (x1, y1) = atom_anchor(&d, "a_1");
        let (x2, y2) = atom_anchor(&d, "a_2");
        assert!((x1 + 7.5).abs() < 0.05 && (y1 - 33.0).abs() < 0.05);
        assert!((x2 - x1 - ex).abs() < 0.05 && (y2 - y1 - ey).abs() < 0.05, "empty-space angle {angle}");

        // 3. Chain: overall run follows the drag direction (zig-zag midline along `angle`).
        let mut e = blank_engine();
        edit(&mut e, &format!(r#"{{"op":"chain","x":0.0,"y":0.0,"angle_deg":{angle},"bonds":4}}"#));
        let d = compile_checked(&e);
        let (x1, y1) = atom_anchor(&d, "a_1");
        let (x5, y5) = atom_anchor(&d, "a_5");
        let run = 4.0 * L * (std::f64::consts::PI / 6.0).cos();
        assert!(
            (x5 - x1 - run * rad.cos()).abs() < 0.05 && (y5 - y1 - run * rad.sin()).abs() < 0.05,
            "chain angle {angle}"
        );

        // 4. Rust preview (ghost) == commit, for a bond drag from an atom.
        let mut e = blank_engine();
        edit(&mut e, r#"{"op":"set_label","atom_id":null,"x":0.0,"y":0.0,"text":"C"}"#);
        let op: DrawOp =
            serde_json::from_str(&format!(r#"{{"op":"bond_from_atom","atom_id":"a_1","angle_deg":{angle}}}"#)).unwrap();
        let pv = e.preview_edit(&op).unwrap();
        e.apply_edit(&op).unwrap();
        let d = compile_checked(&e);
        let (x2, y2) = atom_anchor(&d, "a_2");
        assert!((pv.new_atoms[0][0] - x2).abs() < 0.05 && (pv.new_atoms[0][1] - y2).abs() < 0.05);
    }
}

#[test]
fn multi_compound_study_new_select_rename_duplicate_delete_and_roundtrip() {
    let mut e = EngineCore::new();
    assert_eq!(e.study_state("").compounds.len(), 1);

    // + New Compound -> blank compound 2, switched to it.
    let st = e.new_compound();
    assert_eq!(st.compounds.len(), 2);
    assert_eq!(st.active_id, "cmpd_002");
    assert!(e.scene.atoms.is_empty());
    assert_eq!(e.properties.formula, "—");
    edit(&mut e, r#"{"op":"stamp_ring","ring":"benzene","x":0.0,"y":0.0}"#);
    edit(&mut e, r#"{"op":"fuse_ring","ring":"benzene","bond_id":"b_1"}"#);
    let st = e.rename_compound("cmpd_002", "2b").unwrap();
    assert_eq!(st.compounds[1].label, "2b");
    assert_eq!(e.properties.label, "2b");

    // Switch back: aspirin intact with its own undo history.
    let st = e.select_compound("cmpd_001").unwrap();
    assert_eq!(st.active_id, "cmpd_001");
    assert_eq!(e.properties.formula, "C9H8O4");
    assert_eq!(st.compounds[1].formula, "C10H8");
    let st = e.select_compound("cmpd_002").unwrap();
    assert_eq!(e.properties.formula, "C10H8");
    assert_eq!(st.compounds[0].formula, "C9H8O4");
    e.apply_draw_action("history.undo", None).unwrap();
    assert_eq!(e.properties.formula, "C6H6", "per-compound undo history survives switching");
    e.apply_draw_action("history.redo", None).unwrap();

    // Duplicate + delete.
    let st = e.duplicate_compound("cmpd_002").unwrap();
    assert_eq!(st.compounds.len(), 3);
    assert_eq!(st.compounds[2].label, "2b (copy)");
    assert_eq!(e.properties.formula, "C10H8");
    let st = e.delete_compound(&st.active_id.clone()).unwrap();
    assert_eq!(st.compounds.len(), 2);

    // Save .chem and .chemz with ALL compounds, reopen in a fresh engine.
    let tmp = std::env::temp_dir().join(format!("bondsmith-multi-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&tmp);
    std::fs::create_dir_all(&tmp).unwrap();
    for name in ["study.chem", "study.chemz"] {
        let path = tmp.join(name);
        let r = e.save_document(&path).expect("save");
        assert!(r.message.contains("2 compounds"), "{}", r.message);
        assert_eq!(e.document_path.as_deref(), Some(path.as_path()));

        let mut f = EngineCore::new();
        f.open_document(&path).expect("reopen");
        let st = f.study_state("");
        assert_eq!(st.compounds.len(), 2, "{name}");
        assert_eq!(st.compounds[0].label, "Acetylsalicylic Acid (1a)");
        assert_eq!(st.compounds[0].formula, "C9H8O4");
        assert_eq!(st.compounds[1].label, "2b");
        assert_eq!(st.compounds[1].formula, "C10H8");
        assert_eq!(st.document_name, name);
        f.select_compound("cmpd_002").unwrap();
        assert_eq!(f.scene.atoms.len(), 10);
        assert_eq!(f.properties.formula, "C10H8");
        compile_checked(&f);
    }

    // Export PDF / SVG / PNG files.
    for (fmt, magic) in [("pdf", &b"%PDF-1.4"[..]), ("svg", &b"<"[..]), ("png", &b"\x89PNG"[..])] {
        let out = tmp.join(format!("export.{fmt}"));
        e.export_structure(fmt, &out).expect("export");
        let bytes = std::fs::read(&out).unwrap();
        assert!(bytes.starts_with(magic) || (fmt == "svg" && bytes.windows(4).any(|w| w == b"<svg")), "{fmt}");
    }
    let _ = std::fs::remove_dir_all(&tmp);

    // Last compound cannot be deleted.
    let mut solo = EngineCore::new();
    assert!(solo.delete_compound("cmpd_001").is_err());
}

/// Collaborator report: "can't clean the board / need one remaining atom / can't select everything".
#[test]
fn empty_canvas_select_all_delete_clear_and_redraw() {
    use crate::ipc_wire::DisplayScenePacket;

    // 1. Deleting the last atom leaves a valid 0-atom canvas with a decodable BSDS packet.
    let mut e = blank_engine();
    edit(&mut e, r#"{"op":"set_label","atom_id":null,"x":5.0,"y":5.0,"text":"N"}"#);
    e.apply_draw_action("atom.delete", Some("a_1")).expect("delete last atom");
    assert!(e.scene.atoms.is_empty() && e.scene.bonds.is_empty());
    let bytes = e.encode_active_scene_bsds(None).expect("empty canvas compiles");
    let packet = DisplayScenePacket::decode(&bytes).expect("empty BSDS decodes");
    assert!(packet.lines.is_empty() && packet.hit_entries.is_empty());

    // 2. Select All (every atom + bond id) + Delete = 0 atoms in ONE undo step; Undo restores all.
    let mut e = EngineCore::new();
    let all_atoms: Vec<String> = e.scene.atoms.iter().map(|a| a.id.to_string()).collect();
    let all_bonds: Vec<String> = e.scene.bonds.iter().map(|b| b.id.to_string()).collect();
    let undo_before = e.undo_stack.len();
    let op = DrawOp::DeleteSelection {
        atom_ids: all_atoms,
        bond_ids: all_bonds,
        arrow_ids: Vec::new(),
        text_ids: Vec::new(),
        shape_ids: Vec::new(),
        stamp_ids: Vec::new(),
    };
    let r = e.apply_edit(&op).expect("delete selection");
    assert_eq!(r.atoms, 0);
    assert_eq!(e.undo_stack.len(), undo_before + 1);
    assert_eq!(e.properties.formula, "—");
    DisplayScenePacket::decode(&e.encode_active_scene_bsds(None).unwrap()).unwrap();
    e.apply_draw_action("history.undo", None).unwrap();
    assert_eq!(e.scene.atoms.len(), 13);
    assert_eq!(e.properties.formula, "C9H8O4");

    // 3. Clear (one undo step, ⌘Z restores) then stamp benzene on the empty canvas.
    let r = edit(&mut e, r#"{"op":"clear_canvas"}"#);
    assert_eq!(r.atoms, 0);
    e.apply_draw_action("history.undo", None).unwrap();
    assert_eq!(e.scene.atoms.len(), 13, "Clear is undoable");
    e.apply_draw_action("structure.clear", None).unwrap();
    assert!(e.scene.atoms.is_empty());
    let r = edit(&mut e, r#"{"op":"stamp_ring","ring":"benzene","x":0.0,"y":0.0}"#);
    assert_eq!((r.atoms, r.bonds), (6, 6));
    assert_eq!(r.properties.formula, "C6H6");
    edit(&mut e, r#"{"op":"clear_canvas"}"#);
    let r = edit(&mut e, r#"{"op":"bond_at_point","x":30.0,"y":30.0}"#);
    assert_eq!((r.atoms, r.bonds), (2, 1));
}

// ---------------------------------------------------------------------------------------------
// Smart Bruker 1D import: whatever a chemist drops or picks in Finder.
// ---------------------------------------------------------------------------------------------

fn bmrb_root() -> std::path::PathBuf {
    std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../../tests/oracle/fixtures/bmrb")
}

fn scratch_dir(tag: &str) -> std::path::PathBuf {
    let d = std::env::temp_dir().join(format!(
        "bondsmith-test-{tag}-{}-{}",
        std::process::id(),
        std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .map(|d| d.as_nanos())
            .unwrap_or(0)
    ));
    std::fs::create_dir_all(&d).expect("scratch dir");
    d
}

#[test]
fn bruker_import_resolves_expno_fid_1r_parent_zip_and_rejects_junk() {
    use crate::bruker_import::resolve_bruker_1d_experiments as resolve;
    let root = bmrb_root();
    let exp = root.join("bmse000427_1H");
    let canon = |p: &std::path::Path| std::fs::canonicalize(p).expect("canonicalize");

    // (a) direct expno dir
    let r = resolve(&exp).expect("expno dir").experiments;
    assert_eq!(r.len(), 1);
    assert_eq!(canon(&r[0]), canon(&exp));
    // (b) a file inside it: fid and acqus
    for f in ["fid", "acqus"] {
        let r = resolve(&exp.join(f)).unwrap_or_else(|e| panic!("{f}: {e}")).experiments;
        assert_eq!(canon(&r[0]), canon(&exp), "{f} climbs to the expno");
    }
    // (c) pdata/1/1r, pdata/1/procs and pdata/1 climb to the expno
    for rel in ["pdata/1/1r", "pdata/1/procs", "pdata/1", "pdata"] {
        let r = resolve(&exp.join(rel)).unwrap_or_else(|e| panic!("{rel}: {e}")).experiments;
        assert_eq!(canon(&r[0]), canon(&exp), "{rel} climbs to the expno");
    }
    // (d) the bmrb/ parent folder: every experiment discovered, 1H first
    let all = resolve(&root).expect("parent folder").experiments;
    assert_eq!(all.len(), 7, "{all:?}");
    let nuclei: Vec<String> = all.iter().map(|p| crate::bruker_import::read_nucleus(p)).collect();
    let first_non_1h = nuclei.iter().position(|n| n != "1H").expect("13C present");
    assert!(nuclei[..first_non_1h].iter().all(|n| n == "1H"));
    assert!(nuclei[first_non_1h..].iter().all(|n| n != "1H"), "1H experiments come first: {nuclei:?}");
    assert_eq!(nuclei.iter().filter(|n| *n == "1H").count(), 4);

    // The engine import opens the first (1H) experiment and lists all of them.
    let mut core = EngineCore::new();
    let imported = core.import_bruker_path(&root.to_string_lossy()).expect("engine import");
    assert_eq!(imported.experiments.len(), 7);
    assert_eq!(imported.experiments[0].nucleus, "1H");
    assert_eq!(imported.loaded.nucleus, "1H");
    let json = serde_json::to_value(&imported).expect("serialize");
    assert!(json.get("loaded_path").is_some() && json["experiments"].as_array().map(Vec::len) == Some(7), "flattened DTO");
    assert!(imported.loaded.sw_ppm > 1.0, "spectrum loaded: sw {} ppm", imported.loaded.sw_ppm);

    // (e) friendly errors: empty folder, wrong file type, missing path
    let empty = scratch_dir("empty");
    let err = resolve(&empty).expect_err("empty dir must fail");
    assert!(err.contains("No Bruker 1D experiment found"), "{err}");
    let junk = empty.join("vendor_project.bin");
    std::fs::write(&junk, b"not bruker").expect("write junk");
    let err = resolve(&junk).expect_err("foreign file must fail");
    assert!(err.contains("No Bruker 1D experiment found"), "{err}");
    assert!(resolve(&empty.join("missing")).is_err());

    // (f) .zip of an expno (nested under a top folder) + a zip-slip entry that must be ignored
    let zip_path = empty.join("bruker.zip");
    {
        let f = std::fs::File::create(&zip_path).expect("zip create");
        let mut w = zip::ZipWriter::new(f);
        let opts = zip::write::SimpleFileOptions::default().compression_method(zip::CompressionMethod::Stored);
        for rel in ["acqus", "fid", "pdata/1/1r", "pdata/1/1i", "pdata/1/procs"] {
            w.start_file(format!("sample/10/{rel}"), opts).expect("start");
            std::io::Write::write_all(&mut w, &std::fs::read(exp.join(rel)).expect("read fixture")).expect("write");
        }
        w.start_file("../../escaped.txt", opts).expect("start slip");
        std::io::Write::write_all(&mut w, b"zip-slip").expect("write slip");
        w.finish().expect("finish");
    }
    let resolved_zip = resolve(&zip_path).expect("zip import");
    let r = &resolved_zip.experiments;
    assert_eq!(r.len(), 1);
    assert!(r[0].ends_with("sample/10"), "{:?}", r[0]);
    let described = crate::bruker_import::describe_experiments(&resolved_zip.effective_root, r);
    assert_eq!(described[0].id, "sample/10", "multi-sample zip preserves relative sample path");
    let extracted_root = r[0].parent().and_then(|p| p.parent()).expect("extract root");
    assert!(!extracted_root.join("../escaped.txt").exists(), "zip-slip entry must not escape");
    if let Some(td) = resolved_zip.temp_dir {
        let _ = std::fs::remove_dir_all(td);
    }
    let _ = std::fs::remove_dir_all(&empty);
}

#[test]
fn cad_ring_crossing_preview_valence_undo_and_wire_safety() {
    use chem_model::{AtomId, BondId, BondOrder, RingCrossingBond};

    // Bond ID allocation respects ring_crossing_bonds, erase_bond handles them,
    // and breaking a ring bond prunes both RingFill and RingCrossingBond.
    let mut e = blank_engine();
    edit(&mut e, r#"{"op":"stamp_ring","ring":"benzene","x":0,"y":0}"#);
    let a0 = e.scene.atoms[0].id.to_string();
    edit(&mut e, &format!(r##"{{"op":"shade_ring","atom_id":"{a0}","fill_hex":"#dbeafe"}}"##));
    assert_eq!(e.scene.ring_fills.len(), 1);
    let ext_id = AtomId(7);
    e.scene.atoms.push(chem_model::SceneAtom::new(ext_id, "C", 25.0, 0.0));
    e.scene.ring_crossing_bonds.push(RingCrossingBond {
        id: BondId(7),
        ring_atom_ids: (1..=6).map(AtomId).collect(),
        external_atom: ext_id,
        order: BondOrder::Single,
        color: None,
    });
    assert!(e.scene.validate().is_ok());
    // Drawing a new bond must NOT collide with BondId(7)!
    edit(&mut e, r#"{"op":"bond_at_point","x":60,"y":0}"#);
    assert!(e.scene.bonds.iter().any(|b| b.id == BondId(8)));
    assert!(e.scene.validate().is_ok());
    // Ring-crossing bond is included in atom_components.
    let all: BTreeSet<AtomId> = e.scene.atoms.iter().map(|a| a.id).collect();
    let comps = crate::scheme_ops::atom_components(&e.scene, &all);
    assert!(comps.iter().any(|c| c.contains(&AtomId(1)) && c.contains(&ext_id)));
    // Erasing a ring bond prunes both the RingFill and RingCrossingBond cleanly.
    edit(&mut e, r#"{"op":"erase_bond","bond_id":"b_1"}"#);
    assert!(e.scene.ring_fills.is_empty(), "broken ring fill pruned");
    assert!(e.scene.ring_crossing_bonds.is_empty(), "broken ring crossing bond pruned");

    // StampRing / BondAtPoint preview at (0,0) on default Aspirin returns full ghost.
    let aspirin = EngineCore::new();
    let pv = aspirin
        .preview_edit(&DrawOp::StampRing {
            ring: draw_ops::RingKind::Benzene,
            x: 0.0,
            y: 0.0,
        })
        .expect("benzene preview on aspirin");
    assert_eq!(pv.added.len(), 6, "aspirin at origin must not swallow benzene ghost");
    assert_eq!(pv.new_atoms.len(), 6);

    // Transition metals (Pd) get 0 implicit H, radical subtracts 1 H & emits RAD=2, B- gets valence 4.
    let mut e = blank_engine();
    edit(&mut e, r#"{"op":"bond_at_point","x":0,"y":0}"#);
    edit(&mut e, r#"{"op":"set_label","atom_id":"a_2","text":"Pd"}"#);
    assert_eq!(e.scene.atom(AtomId(2)).unwrap().implicit_h, 0, "Pd must not leak carbon H");
    edit(&mut e, r#"{"op":"set_label","atom_id":"a_2","text":"B-"}"#);
    assert_eq!(e.scene.atom(AtomId(2)).unwrap().implicit_h, 3, "BH3- bonded to C has valence 4");
    edit(&mut e, r#"{"op":"set_label","atom_id":"a_2","text":"C"}"#);
    edit(
        &mut e,
        r#"{"op":"set_style","selection":{"atom_ids":["a_2"]},"patch":{"radical":true}}"#,
    );
    assert_eq!(e.scene.atom(AtomId(2)).unwrap().implicit_h, 2, "R-CH2• has 2 implicit H");
    let v3000 = draw_ops::write_molblock_v3000(&e.scene);
    assert!(v3000.contains("RAD=2"), "V3000 must emit RAD=2 for doublet radical");

    // set_style pushes undo and undo restores style_id + coordinates; re-selecting active style is a no-op.
    let mut e = EngineCore::new();
    let scene_before_noop = e.scene.clone();
    let undo_before_noop = e.undo_stack.len();
    let noop_receipt = e.set_style("acs_journal_14_4pt").expect("re-select active style");
    assert!(noop_receipt.ok);
    assert_eq!(e.scene, scene_before_noop, "re-selecting active style must not rescale scene");
    assert_eq!(e.undo_stack.len(), undo_before_noop, "re-selecting active style must not push undo");

    let undo_before = e.undo_stack.len();
    e.set_style("slide_16_9_hd").expect("switch style");
    assert_eq!(e.active_style_id, "slide_16_9_hd");
    assert_eq!(e.undo_stack.len(), undo_before + 1);
    e.apply_draw_action("history.undo", None).expect("undo style");
    assert_eq!(e.active_style_id, "acs_journal_14_4pt");

    // delete_compound preserves active compound when deleting another slot.
    let mut e = EngineCore::new();
    e.new_compound();
    e.new_compound();
    e.select_compound("cmpd_001").unwrap();
    let st = e.delete_compound("cmpd_003").unwrap();
    assert_eq!(st.active_id, "cmpd_001");

    // ipc_wire rejects hostile u32::MAX counts without OOM abort.
    let mut hostile = vec![0u8; 48];
    hostile[0..4].copy_from_slice(&crate::ipc_wire::BSDS_MAGIC.to_le_bytes());
    hostile[4..8].copy_from_slice(&crate::ipc_wire::BSDS_VERSION.to_le_bytes());
    hostile[16..20].copy_from_slice(&u32::MAX.to_le_bytes());
    hostile[20..24].copy_from_slice(&u32::MAX.to_le_bytes());
    assert!(crate::ipc_wire::DisplayScenePacket::decode(&hostile).is_err());

    // export_structure renders only the requested format cleanly and rejects unknown formats.
    let mut e = EngineCore::new();
    let tmp = std::env::temp_dir().join(format!("bondsmith-export-single-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&tmp);
    std::fs::create_dir_all(&tmp).unwrap();
    let pdf_path = tmp.join("aspirin.pdf");
    let svg_path = tmp.join("aspirin.svg");
    let png_path = tmp.join("aspirin.png");
    e.export_structure("pdf", &pdf_path).expect("export pdf");
    e.export_structure("svg", &svg_path).expect("export svg");
    e.export_structure("png", &png_path).expect("export png");
    assert!(std::fs::read(&pdf_path).unwrap().starts_with(b"%PDF-1.4"));
    assert!(std::fs::read_to_string(&svg_path).unwrap().contains("<svg"));
    assert!(std::fs::read(&png_path).unwrap().starts_with(b"\x89PNG"));
    assert!(e.export_structure("bmp", &tmp.join("bad.bmp")).is_err());
    let _ = std::fs::remove_dir_all(&tmp);
}
