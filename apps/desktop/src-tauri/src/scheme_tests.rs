//! v0.2 freeform multi-molecule scheme artboard tests, driven through the exact JSON payloads the
//! React canvas / Inspector send to `draw_apply_edit`, `scheme_align`, `scheme_copy_selection` and
//! `scheme_insert_template`.

use std::collections::BTreeSet;

use chem_model::{ArrowKind, BondOrder, ChemStampKind, SceneGraph, SchemeShapeKind};

use crate::backend::{EditReceipt, EngineCore};
use crate::draw_ops::DrawOp;
use crate::scheme_ops::{self, AlignMode, SchemeSelection};
use crate::scheme_templates::{self, TEMPLATES};

const EPS: f64 = 1e-9;

fn edit(e: &mut EngineCore, json: &str) -> EditReceipt {
    let op: DrawOp =
        serde_json::from_str(json).unwrap_or_else(|err| panic!("bad op json {json}: {err}"));
    e.apply_edit(&op)
        .unwrap_or_else(|err| panic!("edit {json} failed: {err}"))
}

fn edit_err(e: &mut EngineCore, json: &str) -> String {
    let op: DrawOp =
        serde_json::from_str(json).unwrap_or_else(|err| panic!("bad op json {json}: {err}"));
    e.apply_edit(&op).expect_err("edit should fail")
}

fn blank() -> EngineCore {
    let mut e = EngineCore::new();
    edit(&mut e, r#"{"op":"clear_canvas"}"#);
    e
}

fn ids<T: ToString>(v: impl IntoIterator<Item = T>) -> Vec<String> {
    v.into_iter().map(|x| x.to_string()).collect()
}

fn sel_json(sel: &SchemeSelection) -> String {
    serde_json::to_string(sel).unwrap()
}

/// Two benzene rings far apart: returns (atoms of ring A, atoms of ring B).
fn two_benzenes(e: &mut EngineCore) -> (BTreeSet<String>, BTreeSet<String>) {
    edit(e, r#"{"op":"stamp_ring","ring":"benzene","x":0,"y":0}"#);
    let a: BTreeSet<String> = e.scene.atoms.iter().map(|x| x.id.to_string()).collect();
    edit(e, r#"{"op":"stamp_ring","ring":"benzene","x":120,"y":0}"#);
    let b: BTreeSet<String> = e
        .scene
        .atoms
        .iter()
        .map(|x| x.id.to_string())
        .filter(|id| !a.contains(id))
        .collect();
    (a, b)
}

fn arrow_kind_name(k: ArrowKind) -> &'static str {
    match k {
        ArrowKind::Straight => "straight",
        ArrowKind::Equilibrium => "equilibrium",
        ArrowKind::Resonance => "resonance",
        ArrowKind::Retrosynthetic => "retrosynthetic",
        ArrowKind::BlockWide => "block_wide",
        ArrowKind::CurvedMechanism => "curved_mechanism",
        ArrowKind::CurvedByproduct => "curved_byproduct",
        ArrowKind::CurvedFishhook => "curved_fishhook",
    }
}

#[test]
fn double_click_fragment_selection_and_option_drag_duplicate_fresh_ids_exact_offset_one_undo() {
    let mut e = blank();
    let (ring_a, ring_b) = two_benzenes(&mut e);
    assert_eq!(e.scene.atoms.len(), 12);

    // Rust fragment perception == TS hitCache.fragmentOf (double-click selects the whole molecule).
    let first = e.scene.atoms[0].id;
    let frag: BTreeSet<String> = ids(scheme_ops::fragment_of(&e.scene, first))
        .into_iter()
        .collect();
    assert_eq!(frag, ring_a);
    assert!(frag.is_disjoint(&ring_b));

    let bonds_a: Vec<String> = e
        .scene
        .bonds
        .iter()
        .filter(|b| ring_a.contains(&b.begin.to_string()))
        .map(|b| b.id.to_string())
        .collect();
    let sel = SchemeSelection {
        atom_ids: ring_a.iter().cloned().collect(),
        bond_ids: bonds_a.clone(),
        ..SchemeSelection::default()
    };
    let before = e.scene.clone();
    let undo_before = e.undo_stack.len();
    // ⌥-drag drop: display delta (+30, +12) => scene (+30, -12).
    let r = edit(
        &mut e,
        &format!(
            r#"{{"op":"duplicate_selection","selection":{},"dx":30,"dy":12}}"#,
            sel_json(&sel)
        ),
    );
    assert_eq!(
        e.undo_stack.len(),
        undo_before + 1,
        "duplicate is ONE undo step"
    );
    assert_eq!(e.scene.atoms.len(), 18);
    assert_eq!(e.scene.bonds.len(), 18);
    assert_eq!(r.created.atom_ids.len(), 6);
    assert_eq!(r.created.bond_ids.len(), 6);

    let old_ids: BTreeSet<String> = before.atoms.iter().map(|a| a.id.to_string()).collect();
    for nid in &r.created.atom_ids {
        assert!(!old_ids.contains(nid), "fresh atom id {nid}");
    }
    let old_bonds: BTreeSet<String> = before.bonds.iter().map(|b| b.id.to_string()).collect();
    for nid in &r.created.bond_ids {
        assert!(!old_bonds.contains(nid), "fresh bond id {nid}");
    }
    // Exact offset and identical bond pattern (Kekule orders copied).
    let src: Vec<_> = before
        .atoms
        .iter()
        .filter(|a| ring_a.contains(&a.id.to_string()))
        .collect();
    let dup: Vec<_> = e
        .scene
        .atoms
        .iter()
        .filter(|a| r.created.atom_ids.contains(&a.id.to_string()))
        .collect();
    for (s, d) in src.iter().zip(&dup) {
        assert!((d.position.x - (s.position.x + 30.0)).abs() < EPS);
        assert!((d.position.y - (s.position.y - 12.0)).abs() < EPS);
        assert_eq!(s.element, d.element);
    }
    let doubles = |g: &SceneGraph, set: &BTreeSet<String>| {
        g.bonds
            .iter()
            .filter(|b| set.contains(&b.begin.to_string()) && b.order == BondOrder::Double)
            .count()
    };
    let dup_set: BTreeSet<String> = r.created.atom_ids.iter().cloned().collect();
    assert_eq!(doubles(&e.scene, &dup_set), 3);
    // Duplicated bonds reference ONLY duplicated atoms.
    for b in e
        .scene
        .bonds
        .iter()
        .filter(|b| r.created.bond_ids.contains(&b.id.to_string()))
    {
        assert!(dup_set.contains(&b.begin.to_string()) && dup_set.contains(&b.end.to_string()));
    }
    assert_eq!(e.properties.formula, "C18H18");

    // ⌘D uses the same op (default offset); repeated ⌥-drags keep producing fresh ids.
    let r2 = edit(
        &mut e,
        &format!(
            r#"{{"op":"duplicate_selection","selection":{},"dx":0,"dy":40}}"#,
            sel_json(&sel)
        ),
    );
    let all: BTreeSet<String> = e.scene.atoms.iter().map(|a| a.id.to_string()).collect();
    assert_eq!(
        all.len(),
        e.scene.atoms.len(),
        "no duplicate ids after repeated duplication"
    );
    assert_eq!(r2.created.atom_ids.len(), 6);

    // Undo twice restores the original scene exactly.
    e.apply_draw_action("history.undo", None).unwrap();
    e.apply_draw_action("history.undo", None).unwrap();
    assert_eq!(e.scene, before);
}

#[test]
fn mixed_selection_drag_move_moves_atoms_arrows_text_shapes_stamps_together_in_one_undo() {
    let mut e = blank();
    edit(
        &mut e,
        r#"{"op":"stamp_ring","ring":"benzene","x":0,"y":0}"#,
    );
    edit(
        &mut e,
        r#"{"op":"add_arrow","kind":"straight","x1":30,"y1":0,"x2":70,"y2":0}"#,
    );
    edit(
        &mut e,
        r#"{"op":"add_text_box","x":30,"y":20,"markup":"**3a**, 92%"}"#,
    );
    edit(
        &mut e,
        r#"{"op":"add_shape","shape":"callout_box","x1":-25,"y1":-25,"x2":25,"y2":25,"title":"e. This work"}"#,
    );
    edit(
        &mut e,
        r#"{"op":"add_stamp","kind":"lightbulb_hv","x":50,"y":-12}"#,
    );
    let before = e.scene.clone();
    let sel = SchemeSelection {
        atom_ids: ids(e.scene.atoms.iter().map(|a| a.id)),
        bond_ids: Vec::new(),
        arrow_ids: vec!["arr_1".into()],
        text_ids: vec!["txt_1".into()],
        shape_ids: vec!["shp_1".into()],
        stamp_ids: vec!["stm_1".into()],
    };
    let undo_before = e.undo_stack.len();
    edit(
        &mut e,
        &format!(
            r#"{{"op":"move_selection","selection":{},"dx":15,"dy":-5}}"#,
            sel_json(&sel)
        ),
    );
    assert_eq!(e.undo_stack.len(), undo_before + 1);
    // Display (+15, -5) => scene (+15, +5).
    for (a, b) in before.atoms.iter().zip(&e.scene.atoms) {
        assert!((b.position.x - a.position.x - 15.0).abs() < EPS);
        assert!((b.position.y - a.position.y - 5.0).abs() < EPS);
    }
    let (a0, a1) = (&before.arrows[0], &e.scene.arrows[0]);
    assert!(
        (a1.start.x - a0.start.x - 15.0).abs() < EPS && (a1.end.y - a0.end.y - 5.0).abs() < EPS
    );
    assert!((e.scene.text_boxes[0].pos.x - before.text_boxes[0].pos.x - 15.0).abs() < EPS);
    assert!((e.scene.stamps[0].pos.y - before.stamps[0].pos.y - 5.0).abs() < EPS);
    match (&before.shapes[0].kind, &e.scene.shapes[0].kind) {
        (
            SchemeShapeKind::CalloutBox { min: m0, .. },
            SchemeShapeKind::CalloutBox { min: m1, .. },
        ) => {
            assert!((m1.x - m0.x - 15.0).abs() < EPS && (m1.y - m0.y - 5.0).abs() < EPS);
        }
        other => panic!("unexpected shapes {other:?}"),
    }
    // Moving ONLY scheme objects leaves the molecule in place.
    let sel2 = SchemeSelection {
        arrow_ids: vec!["arr_1".into()],
        ..SchemeSelection::default()
    };
    let atoms_before = e.scene.atoms.clone();
    edit(
        &mut e,
        &format!(
            r#"{{"op":"move_selection","selection":{},"dx":3,"dy":0}}"#,
            sel_json(&sel2)
        ),
    );
    assert_eq!(e.scene.atoms, atoms_before);
    // Unknown ids are explicit errors, never silent no-ops.
    let bad = SchemeSelection {
        arrow_ids: vec!["arr_99".into()],
        ..SchemeSelection::default()
    };
    let err = edit_err(
        &mut e,
        &format!(
            r#"{{"op":"move_selection","selection":{},"dx":1,"dy":1}}"#,
            sel_json(&bad)
        ),
    );
    assert!(err.contains("arr_99"), "{err}");
}

#[test]
fn every_arrow_kind_with_rich_above_below_labels_and_inline_label_editing() {
    let mut e = blank();
    let kinds = [
        ArrowKind::Straight,
        ArrowKind::BlockWide,
        ArrowKind::Equilibrium,
        ArrowKind::Retrosynthetic,
        ArrowKind::CurvedMechanism,
        ArrowKind::CurvedByproduct,
        ArrowKind::CurvedFishhook,
        ArrowKind::Resonance,
    ];
    for (i, k) in kinds.iter().enumerate() {
        let y = i as f64 * 30.0;
        edit(
            &mut e,
            &format!(
                r#"{{"op":"add_arrow","kind":"{}","x1":0,"y1":{y},"x2":60,"y2":{y},"above":"*dialkylaniline*","below":"–CO_2"}}"#,
                arrow_kind_name(*k)
            ),
        );
    }
    assert_eq!(e.scene.arrows.len(), kinds.len());
    for (a, k) in e.scene.arrows.iter().zip(kinds) {
        assert_eq!(a.kind, k);
        assert_eq!(
            a.control.is_some(),
            matches!(
                k,
                ArrowKind::CurvedMechanism | ArrowKind::CurvedByproduct | ArrowKind::CurvedFishhook
            )
        );
        // Display Y-down -> scene Y-up conversion happens exactly once.
        assert!((a.start.y + a.end.y) <= 0.0);
        let above = a.above_label.as_ref().expect("above label");
        assert_eq!(above.plain_text(), "dialkylaniline");
        assert!(above.runs[0].italic);
        let below = a.below_label.as_ref().expect("below label");
        assert_eq!(below.plain_text(), "–CO2");
        assert!(
            below
                .runs
                .iter()
                .any(|r| r.text == "2" && r.script == chem_model::TextScript::Sub)
        );
    }
    // Curved arrows bow upward on screen (scene +y) from the chord midpoint.
    let curved = &e.scene.arrows[4];
    assert!(curved.control.unwrap().y > curved.start.y);

    // Inspector inline editors: colored rich label + kind switch + clear below label.
    let sel = SchemeSelection {
        arrow_ids: vec!["arr_1".into()],
        ..SchemeSelection::default()
    };
    edit(
        &mut e,
        &format!(
            r##"{{"op":"set_style","selection":{},"patch":{{"above":"deprotect then {{#2563eb|*sulfinate chemistries*}}","below":"","arrow_kind":"curved_mechanism","color":"#7C3AED"}}}}"##,
            sel_json(&sel)
        ),
    );
    let a = &e.scene.arrows[0];
    assert_eq!(a.kind, ArrowKind::CurvedMechanism);
    assert!(a.control.is_some());
    assert!(a.below_label.is_none());
    assert_eq!(a.color.as_deref(), Some("#7c3aed"));
    let above = a.above_label.as_ref().unwrap();
    assert_eq!(above.plain_text(), "deprotect then sulfinate chemistries");
    let blue = above
        .runs
        .iter()
        .find(|r| r.color.as_deref() == Some("#2563eb"))
        .expect("colored run");
    assert!(blue.italic);

    // Degenerate drags are rejected.
    let err = edit_err(
        &mut e,
        r#"{"op":"add_arrow","kind":"straight","x1":0,"y1":0,"x2":0.5,"y2":0}"#,
    );
    assert!(err.contains("2 pt"), "{err}");
}

#[test]
fn text_boxes_shapes_stamps_ring_fills_badges_radical_lobes_and_bond_highlights() {
    let mut e = blank();
    // Text box: add + inline edit.
    edit(
        &mut e,
        r#"{"op":"add_text_box","x":10,"y":-40,"markup":"**c.** Ni/photoredox, *hν*"}"#,
    );
    let t = &e.scene.text_boxes[0];
    assert!(t.content.runs[0].bold);
    assert!((t.pos.y - 40.0).abs() < EPS);
    let tsel = SchemeSelection {
        text_ids: vec!["txt_1".into()],
        ..SchemeSelection::default()
    };
    edit(
        &mut e,
        &format!(
            r#"{{"op":"set_style","selection":{},"patch":{{"markup":"yield 9_2%","font_size_pt":8}}}}"#,
            sel_json(&tsel)
        ),
    );
    assert_eq!(e.scene.text_boxes[0].content.plain_text(), "yield 92%");
    assert!((e.scene.text_boxes[0].font_size_pt - 8.0).abs() < EPS);
    assert!(
        edit_err(
            &mut e,
            r#"{"op":"add_text_box","x":0,"y":0,"markup":"   "}"#
        )
        .contains("empty")
    );

    // Shapes: callout w/ badge, header bar, arc bracket.
    edit(
        &mut e,
        r#"{"op":"add_shape","shape":"callout_box","x1":0,"y1":0,"x2":80,"y2":50,"title":"**e.** This work"}"#,
    );
    edit(
        &mut e,
        r#"{"op":"add_shape","shape":"header_bar","x1":0,"y1":-20,"x2":80,"y2":-8,"title":"Scope"}"#,
    );
    edit(
        &mut e,
        r#"{"op":"add_shape","shape":"arc_bracket","x1":100,"y1":0,"x2":140,"y2":40}"#,
    );
    match &e.scene.shapes[0].kind {
        SchemeShapeKind::CalloutBox {
            min,
            max,
            top_badge,
            ..
        } => {
            assert!(
                (min.y + 50.0).abs() < EPS && (max.y - 0.0).abs() < EPS,
                "Y-down rect -> scene"
            );
            assert_eq!(top_badge.as_ref().unwrap().plain_text(), "e. This work");
        }
        other => panic!("{other:?}"),
    }
    assert!(
        matches!(&e.scene.shapes[1].kind, SchemeShapeKind::HeaderBar { text, .. } if text.plain_text() == "Scope")
    );
    assert!(
        matches!(&e.scene.shapes[2].kind, SchemeShapeKind::ArcBracket { radius_pt, .. } if (*radius_pt - 20.0).abs() < EPS)
    );
    let ssel = SchemeSelection {
        shape_ids: vec!["shp_1".into()],
        ..SchemeSelection::default()
    };
    edit(
        &mut e,
        &format!(
            r##"{{"op":"set_style","selection":{},"patch":{{"title":"d. Prior work","stroke_hex":"#0f766e","fill_hex":"#f0fdfa"}}}}"##,
            sel_json(&ssel)
        ),
    );
    match &e.scene.shapes[0].kind {
        SchemeShapeKind::CalloutBox {
            stroke_hex,
            fill_hex,
            top_badge,
            ..
        } => {
            assert_eq!(stroke_hex, "#0f766e");
            assert_eq!(fill_hex.as_deref(), Some("#f0fdfa"));
            assert_eq!(top_badge.as_ref().unwrap().plain_text(), "d. Prior work");
        }
        other => panic!("{other:?}"),
    }

    // Stamps: photocatalyst cycle, hν, and one snapped onto an arrow.
    edit(
        &mut e,
        r#"{"op":"add_stamp","kind":"photo_cat_cycle","x":5,"y":5}"#,
    );
    edit(
        &mut e,
        r#"{"op":"add_stamp","kind":"lightbulb_hv","x":15,"y":5}"#,
    );
    edit(
        &mut e,
        r#"{"op":"add_arrow","kind":"straight","x1":0,"y1":100,"x2":60,"y2":100}"#,
    );
    edit(
        &mut e,
        r#"{"op":"add_stamp","kind":"delta_heat","x":0,"y":0,"on_arrow_id":"arr_1"}"#,
    );
    assert_eq!(e.scene.stamps[0].kind, ChemStampKind::PhotoCatCycle);
    assert_eq!(e.scene.stamps[1].kind, ChemStampKind::LightbulbHv);
    let on = &e.scene.stamps[2];
    assert!(
        (on.pos.x - 30.0).abs() < EPS && on.pos.y > -100.0,
        "centred above the arrow shaft"
    );
    for k in ["radical_dot", "plus_sign"] {
        edit(
            &mut e,
            &format!(r#"{{"op":"add_stamp","kind":"{k}","x":1,"y":1}}"#),
        );
    }

    // Ring fill (Shade Ring), bond highlight, atom radical + lobe + badge.
    edit(
        &mut e,
        r#"{"op":"stamp_ring","ring":"benzene","x":200,"y":0}"#,
    );
    let a0 = e.scene.atoms[0].id.to_string();
    let b0 = e.scene.bonds[0].id.to_string();
    edit(
        &mut e,
        &format!(r##"{{"op":"shade_ring","atom_id":"{a0}","fill_hex":"#dbeafe"}}"##),
    );
    assert_eq!(e.scene.ring_fills.len(), 1);
    assert_eq!(e.scene.ring_fills[0].atom_ids.len(), 6);
    edit(
        &mut e,
        &format!(r##"{{"op":"shade_ring","bond_id":"{b0}","fill_hex":"#dcfce7"}}"##),
    );
    assert_eq!(
        e.scene.ring_fills.len(),
        1,
        "same ring re-shaded -> recoloured"
    );
    assert_eq!(e.scene.ring_fills[0].fill_hex, "#dcfce7");
    edit(
        &mut e,
        &format!(r##"{{"op":"shade_ring","bond_id":"{b0}","fill_hex":"#dcfce7"}}"##),
    );
    assert!(
        e.scene.ring_fills.is_empty(),
        "same colour toggles the fill off"
    );
    edit(
        &mut e,
        &format!(r##"{{"op":"shade_ring","atom_id":"{a0}","fill_hex":"#ede9fe"}}"##),
    );

    let bsel = SchemeSelection {
        bond_ids: vec![b0.clone()],
        ..SchemeSelection::default()
    };
    edit(
        &mut e,
        &format!(
            r##"{{"op":"set_style","selection":{},"patch":{{"color":"#c81e32","bold":true,"dashed":true}}}}"##,
            sel_json(&bsel)
        ),
    );
    let b = e
        .scene
        .bonds
        .iter()
        .find(|b| b.id.to_string() == b0)
        .unwrap();
    assert_eq!(b.color.as_deref(), Some("#c81e32"));
    assert!(b.bold && b.dashed_highlight);

    let asel = SchemeSelection {
        atom_ids: vec![a0.clone()],
        ..SchemeSelection::default()
    };
    edit(
        &mut e,
        &format!(
            r##"{{"op":"set_style","selection":{},"patch":{{"radical":true,"radical_lobe":{{"angle_deg":90,"color_hex":"#7c3aed","show_electron":true}},"badge":{{"radius_pt":6,"fill_hex":"#10b981","label":"PG","label_color_hex":"#ffffff"}},"color":"#2563eb"}}}}"##,
            sel_json(&asel)
        ),
    );
    let at = e
        .scene
        .atoms
        .iter()
        .find(|a| a.id.to_string() == a0)
        .unwrap();
    assert_eq!(at.radical_electrons, 1);
    assert_eq!(at.radical_lobe.as_ref().unwrap().color_hex, "#7c3aed");
    assert_eq!(at.badge.as_ref().unwrap().label.as_deref(), Some("PG"));
    assert_eq!(at.color.as_deref(), Some("#2563eb"));
    // Reset to default ink + clear decorations.
    edit(
        &mut e,
        &format!(
            r#"{{"op":"set_style","selection":{},"patch":{{"color":"","clear_badge":true,"clear_radical_lobe":true,"radical":false}}}}"#,
            sel_json(&asel)
        ),
    );
    let at = e
        .scene
        .atoms
        .iter()
        .find(|a| a.id.to_string() == a0)
        .unwrap();
    assert!(
        at.color.is_none()
            && at.badge.is_none()
            && at.radical_lobe.is_none()
            && at.radical_electrons == 0
    );
    // Invalid colours are rejected.
    let err = edit_err(
        &mut e,
        &format!(
            r#"{{"op":"set_style","selection":{},"patch":{{"color":"red"}}}}"#,
            sel_json(&asel)
        ),
    );
    assert!(err.contains("colour"), "{err}");

    // Erasing an atom of the shaded ring prunes the ring fill instead of failing validation.
    edit(
        &mut e,
        &format!(r#"{{"op":"erase_atom","atom_id":"{a0}"}}"#),
    );
    assert!(e.scene.ring_fills.is_empty());
    assert!(e.scene.validate().is_ok());

    // Delete scheme objects via the extended delete_selection payload.
    edit(
        &mut e,
        r#"{"op":"delete_selection","atom_ids":[],"bond_ids":[],"arrow_ids":["arr_1"],"text_ids":["txt_1"],"shape_ids":["shp_1","shp_2"],"stamp_ids":["stm_1"]}"#,
    );
    assert!(e.scene.arrows.is_empty() && e.scene.text_boxes.is_empty());
    assert_eq!(e.scene.shapes.len(), 1);
    assert_eq!(e.scene.stamps.len(), 4);
}

#[test]
fn align_center_y_and_distribute_horizontally_across_three_scheme_components() {
    let mut e = blank();
    edit(
        &mut e,
        r#"{"op":"stamp_ring","ring":"benzene","x":0,"y":0}"#,
    );
    edit(
        &mut e,
        r#"{"op":"add_arrow","kind":"straight","x1":40,"y1":-17,"x2":80,"y2":-17}"#,
    );
    edit(
        &mut e,
        r#"{"op":"stamp_ring","ring":"cyclohexane","x":150,"y":9}"#,
    );
    let sel = SchemeSelection {
        atom_ids: ids(e.scene.atoms.iter().map(|a| a.id)),
        arrow_ids: vec!["arr_1".into()],
        ..SchemeSelection::default()
    };
    let units = scheme_ops::align_units(&e.scene, &scheme_ops::resolve(&e.scene, &sel).unwrap());
    assert_eq!(units.len(), 3, "reactant + arrow + product");

    // Align Center Y through the dedicated `scheme_align` path (engine.apply_edit).
    let undo_before = e.undo_stack.len();
    e.apply_edit(&DrawOp::AlignSelection {
        selection: sel.clone(),
        mode: AlignMode::CenterY,
    })
    .expect("align");
    assert_eq!(e.undo_stack.len(), undo_before + 1);
    let units = scheme_ops::align_units(&e.scene, &scheme_ops::resolve(&e.scene, &sel).unwrap());
    let cy0 = units[0].bbox.cy();
    for u in &units {
        assert!(
            (u.bbox.cy() - cy0).abs() < 1e-6,
            "all centres share one row"
        );
    }
    // Mean of the original centres (scene y: 0, +17, -9) => 8/3.
    assert!((cy0 - 8.0 / 3.0).abs() < 1e-6, "{cy0}");

    // Distribute Horizontally: equal gaps between bounding boxes, outer units fixed.
    let mut by_x: Vec<_> = units.iter().map(|u| u.bbox).collect();
    by_x.sort_by(|a, b| a.min_x.total_cmp(&b.min_x));
    let (left, right) = (by_x[0].min_x, by_x[2].max_x);
    edit(
        &mut e,
        &format!(
            r#"{{"op":"align_selection","selection":{},"mode":"distribute_horizontally"}}"#,
            sel_json(&sel)
        ),
    );
    let mut after: Vec<_> =
        scheme_ops::align_units(&e.scene, &scheme_ops::resolve(&e.scene, &sel).unwrap())
            .into_iter()
            .map(|u| u.bbox)
            .collect();
    after.sort_by(|a, b| a.min_x.total_cmp(&b.min_x));
    let g1 = after[1].min_x - after[0].max_x;
    let g2 = after[2].min_x - after[1].max_x;
    assert!((g1 - g2).abs() < 1e-6, "equal gaps {g1} vs {g2}");
    assert!((after[0].min_x - left).abs() < 1e-6 && (after[2].max_x - right).abs() < 1e-6);
    for (a, b) in after.iter().zip(&by_x) {
        assert!(
            (a.cy() - b.cy()).abs() < 1e-6,
            "distribution never moves vertically"
        );
    }

    // Center X stacks them in a column; < 2 / < 3 units are explicit errors.
    edit(
        &mut e,
        &format!(
            r#"{{"op":"align_selection","selection":{},"mode":"center_x"}}"#,
            sel_json(&sel)
        ),
    );
    let one = SchemeSelection {
        arrow_ids: vec!["arr_1".into()],
        ..SchemeSelection::default()
    };
    assert!(
        edit_err(
            &mut e,
            &format!(
                r#"{{"op":"align_selection","selection":{},"mode":"center_y"}}"#,
                sel_json(&one)
            )
        )
        .contains("at least 2")
    );
}

#[test]
fn canvas_clipboard_copy_paste_across_compounds_with_fresh_ids() {
    let mut e = blank();
    edit(
        &mut e,
        r#"{"op":"stamp_ring","ring":"benzene","x":0,"y":0}"#,
    );
    edit(
        &mut e,
        r#"{"op":"add_arrow","kind":"equilibrium","x1":30,"y1":0,"x2":70,"y2":0,"above":"K_{eq}"}"#,
    );
    let a0 = e.scene.atoms[0].id.to_string();
    edit(
        &mut e,
        &format!(r##"{{"op":"shade_ring","atom_id":"{a0}","fill_hex":"#dbeafe"}}"##),
    );
    let sel = SchemeSelection {
        atom_ids: ids(e.scene.atoms.iter().map(|a| a.id)),
        arrow_ids: vec!["arr_1".into()],
        ..SchemeSelection::default()
    };
    assert!(edit_err(&mut e, r#"{"op":"paste_fragment","dx":10,"dy":10}"#).contains("empty"));
    e.copy_selection_to_canvas_clipboard(&sel).expect("copy");

    // Paste into the SAME compound: fresh ids, ring fill remapped onto the new atoms.
    let r = edit(&mut e, r#"{"op":"paste_fragment","dx":0,"dy":60}"#);
    assert_eq!(r.created.atom_ids.len(), 6);
    assert_eq!(r.created.arrow_ids, vec!["arr_2".to_owned()]);
    assert_eq!(e.scene.ring_fills.len(), 2);
    let new_atoms: BTreeSet<String> = r.created.atom_ids.iter().cloned().collect();
    assert!(
        e.scene.ring_fills[1]
            .atom_ids
            .iter()
            .all(|a| new_atoms.contains(&a.to_string()))
    );
    assert!(e.scene.validate().is_ok());

    // Paste into a NEW compound.
    e.new_compound();
    assert!(e.scene.atoms.is_empty());
    edit(&mut e, r#"{"op":"paste_fragment","dx":0,"dy":0}"#);
    assert_eq!(e.scene.atoms.len(), 6);
    assert_eq!(e.scene.arrows.len(), 1);
    assert_eq!(
        e.scene.arrows[0].above_label.as_ref().unwrap().plain_text(),
        "Keq"
    );
}

#[test]
fn flip_and_journal_style_rescale_carry_scheme_primitives() {
    let mut e = blank();
    edit(
        &mut e,
        r#"{"op":"stamp_ring","ring":"benzene","x":0,"y":0}"#,
    );
    edit(
        &mut e,
        r#"{"op":"add_arrow","kind":"straight","x1":30,"y1":0,"x2":70,"y2":0}"#,
    );
    edit(
        &mut e,
        r#"{"op":"add_shape","shape":"arc_bracket","x1":-20,"y1":-20,"x2":20,"y2":20}"#,
    );
    let before = e.scene.clone();
    e.apply_draw_action("structure.flip_horizontal", None)
        .unwrap();
    let a = &e.scene.arrows[0];
    assert!(
        a.start.x > a.end.x,
        "arrow points the other way after a horizontal flip"
    );
    match (&before.shapes[0].kind, &e.scene.shapes[0].kind) {
        (
            SchemeShapeKind::ArcBracket {
                start_deg: s0,
                end_deg: e0,
                ..
            },
            SchemeShapeKind::ArcBracket {
                start_deg: s1,
                end_deg: e1,
                ..
            },
        ) => {
            assert!((s1 - (180.0 - e0)).abs() < EPS && (e1 - (180.0 - s0)).abs() < EPS);
        }
        other => panic!("{other:?}"),
    }
    e.apply_draw_action("structure.flip_horizontal", None)
        .unwrap();
    for (p, q) in before.arrows.iter().zip(&e.scene.arrows) {
        assert!((p.start.x - q.start.x).abs() < 1e-9 && (p.end.x - q.end.x).abs() < 1e-9);
    }

    // RSC (12.2 pt bonds) rescales arrows with the molecule.
    let len0 = (e.scene.arrows[0].end.x - e.scene.arrows[0].start.x).abs();
    e.set_style("rsc_journal_12_2pt").expect("style");
    let len1 = (e.scene.arrows[0].end.x - e.scene.arrows[0].start.x).abs();
    let med = chem_layout::median_bond_length_pt(&e.scene).unwrap();
    assert!((med - 12.2).abs() < 1e-6, "{med}");
    assert!((len1 / len0 - 12.2 / 14.4).abs() < 1e-6, "{len0} -> {len1}");
}

#[test]
fn all_three_publication_templates_load_compile_and_survive_chem_and_chemz_roundtrip() {
    let mut e = EngineCore::new();
    for info in TEMPLATES {
        let st = e.insert_scheme_template(info.id).expect("insert template");
        assert!(
            st.compounds
                .iter()
                .any(|c| c.active && c.label == format!("Scheme · {}", info.label))
        );
        let g = &e.scene;
        assert!(
            g.atoms.len() >= 10,
            "{}: real multi-molecule scheme",
            info.id
        );
        assert_eq!(
            g.stamps.is_empty(),
            info.id == "skeletal_edit",
            "{}: stamps",
            info.id
        );
        assert!(
            !g.arrows.is_empty() && !g.text_boxes.is_empty() && !g.shapes.is_empty(),
            "{}",
            info.id
        );
        let caption = g
            .text_boxes
            .iter()
            .map(|t| t.content.plain_text())
            .collect::<String>();
        assert!(
            caption.contains(info.doi),
            "{}: caption cites {}",
            info.id,
            info.doi
        );
        assert!(g.validate().is_ok());
        // Multi-molecule: more than one connected fragment.
        let all: BTreeSet<_> = g.atoms.iter().map(|a| a.id).collect();
        assert!(
            scheme_ops::atom_components(g, &all).len() >= 2,
            "{}",
            info.id
        );
        assert!(
            g.bonds.iter().any(|b| b.color.is_some()),
            "{}: coloured highlight",
            info.id
        );
        // Undo inside the new compound empties it (template insert = one step).
        assert_eq!(e.undo_stack.len(), 1);
        // The live layout compiler accepts the scheme.
        let bytes = e.encode_active_scene_bsds(None).expect("compile template");
        let packet = crate::ipc_wire::DisplayScenePacket::decode(&bytes).expect("decode BSDS");
        assert!(!packet.lines.is_empty());
    }
    let pr = scheme_templates::build_template("photoredox_ch", "acs_journal_14_4pt", 14.4).unwrap();
    assert!(
        pr.stamps
            .iter()
            .any(|s| s.kind == ChemStampKind::PhotoCatCycle)
    );
    assert!(
        pr.stamps
            .iter()
            .any(|s| s.kind == ChemStampKind::LightbulbHv)
    );
    let rm = scheme_templates::build_template("radical_mech", "acs_journal_14_4pt", 14.4).unwrap();
    assert!(
        rm.atoms
            .iter()
            .any(|a| a.radical_lobe.is_some() && a.radical_electrons == 1)
    );
    assert!(rm.atoms.iter().any(|a| a.badge.is_some()));
    assert!(
        rm.arrows
            .iter()
            .any(|a| a.kind == ArrowKind::CurvedByproduct)
    );
    let sk = scheme_templates::build_template("skeletal_edit", "acs_journal_14_4pt", 14.4).unwrap();
    assert_eq!(sk.ring_fills.len(), 2);
    assert!(sk.arrows.iter().any(|a| a.kind == ArrowKind::BlockWide));
    assert!(scheme_templates::build_template("nope", "acs_journal_14_4pt", 14.4).is_err());

    // Save .chem + .chemz with every template compound; reopen preserves 100% of scheme primitives.
    let originals: Vec<SceneGraph> = {
        let st = e.study_state("");
        let mut v = Vec::new();
        for c in st
            .compounds
            .iter()
            .filter(|c| c.label.starts_with("Scheme"))
        {
            e.select_compound(&c.id).unwrap();
            v.push(e.scene.clone());
        }
        v
    };
    assert_eq!(originals.len(), 3);
    let tmp = std::env::temp_dir().join(format!("bondsmith-scheme-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&tmp);
    std::fs::create_dir_all(&tmp).unwrap();
    for name in ["schemes.chem", "schemes.chemz"] {
        let path = tmp.join(name);
        e.save_document(&path).expect("save");
        let mut f = EngineCore::new();
        f.open_document(&path).expect("reopen");
        let st = f.study_state("");
        let mut reopened = Vec::new();
        for c in st
            .compounds
            .iter()
            .filter(|c| c.label.starts_with("Scheme"))
        {
            f.select_compound(&c.id).unwrap();
            reopened.push(f.scene.clone());
        }
        assert_eq!(reopened.len(), 3, "{name}");
        for (a, b) in originals.iter().zip(&reopened) {
            assert_eq!(a.arrows, b.arrows, "{name}: arrows");
            assert_eq!(a.text_boxes, b.text_boxes, "{name}: text boxes");
            assert_eq!(a.shapes, b.shapes, "{name}: shapes");
            assert_eq!(a.stamps, b.stamps, "{name}: stamps");
            assert_eq!(a.ring_fills, b.ring_fills, "{name}: ring fills");
            assert_eq!(
                a.atoms, b.atoms,
                "{name}: atoms incl. badges / lobes / colours"
            );
            assert_eq!(a.bonds, b.bonds, "{name}: bonds incl. colour / bold");
        }
    }
    let _ = std::fs::remove_dir_all(&tmp);
}

#[test]
fn coordgen_cleanup_keeps_each_scheme_molecule_in_place() {
    if chem_rdkit_bridge::bridge().is_err() {
        assert!(
            std::env::var("BONDSMITH_REQUIRE_RDKIT").as_deref() != Ok("1"),
            "BONDSMITH_REQUIRE_RDKIT=1 but libchem_rdkit unavailable"
        );
        return;
    }
    let mut e = EngineCore::new();
    e.insert_scheme_template("photoredox_ch").unwrap();
    let all: BTreeSet<_> = e.scene.atoms.iter().map(|a| a.id).collect();
    let comps = scheme_ops::atom_components(&e.scene, &all);
    let centroid = |g: &SceneGraph, c: &BTreeSet<chem_model::AtomId>| {
        let pts: Vec<_> = g
            .atoms
            .iter()
            .filter(|a| c.contains(&a.id))
            .map(|a| a.position)
            .collect();
        let n = pts.len() as f64;
        (
            pts.iter().map(|p| p.x).sum::<f64>() / n,
            pts.iter().map(|p| p.y).sum::<f64>() / n,
        )
    };
    let before: Vec<_> = comps.iter().map(|c| centroid(&e.scene, c)).collect();
    let arrows_before = e.scene.arrows.clone();
    e.apply_draw_action("structure.cleanup_2d", None)
        .expect("cleanup");
    for (c, (bx, by)) in comps.iter().zip(before) {
        let (ax, ay) = centroid(&e.scene, c);
        assert!(
            (ax - bx).abs() < 1e-6 && (ay - by).abs() < 1e-6,
            "fragment stayed put"
        );
    }
    assert_eq!(e.scene.arrows, arrows_before);
}

#[test]
fn ring_fill_pruning_is_order_independent_and_requires_single_connected_cycle() {
    use chem_model::{AtomId, RingFill, RingFillId};

    let mut e = blank();
    edit(&mut e, r#"{"op":"stamp_ring","ring":"benzene","x":0,"y":0}"#);
    // Non-cyclic permutation of the 6 ring atoms: [1, 3, 5, 2, 4, 6].
    e.scene.ring_fills.push(RingFill {
        id: RingFillId(1),
        atom_ids: vec![AtomId(1), AtomId(3), AtomId(5), AtomId(2), AtomId(4), AtomId(6)],
        fill_hex: "#dbeafe".into(),
        opacity: 0.9,
    });
    assert!(e.scene.validate().is_ok());

    // Unrelated edit elsewhere on the canvas must NOT prune the out-of-order valid ring fill.
    edit(&mut e, r#"{"op":"bond_at_point","x":120,"y":0}"#);
    assert_eq!(
        e.scene.ring_fills.len(),
        1,
        "valid ring fill listed out of cyclic order must survive unrelated edits"
    );

    // Disconnected union of two separate intact rings must be pruned as a single ring fill.
    edit(&mut e, r#"{"op":"stamp_ring","ring":"benzene","x":240,"y":0}"#);
    let second_ring: Vec<AtomId> = e.scene.atoms.iter().rev().take(6).map(|a| a.id).collect();
    let mut disconnected: Vec<AtomId> = (1..=6).map(AtomId).collect();
    disconnected.extend(second_ring);
    e.scene.ring_fills.push(RingFill {
        id: RingFillId(2),
        atom_ids: disconnected,
        fill_hex: "#dcfce7".into(),
        opacity: 0.9,
    });
    scheme_ops::prune_scheme_dangling(&mut e.scene);
    assert_eq!(e.scene.ring_fills.len(), 1, "disconnected multi-ring fill pruned");
    assert_eq!(e.scene.ring_fills[0].id, RingFillId(1));

    // Breaking a bond in the benzene ring MUST prune the out-of-order fill.
    edit(&mut e, r#"{"op":"erase_bond","bond_id":"b_1"}"#);
    assert!(
        e.scene.ring_fills.is_empty(),
        "breaking a ring bond must prune the ring fill regardless of atom listing order"
    );
}

#[test]
#[ignore = "manual check: writes PNG + BSDS v2 bytes to $BONDSMITH_TEMPLATE_PNG_DIR"]
fn zz_render_templates_png() {
    let Ok(dir) = std::env::var("BONDSMITH_TEMPLATE_PNG_DIR") else {
        return;
    };
    let dir = std::path::PathBuf::from(dir);
    let mut e = EngineCore::new();
    for info in TEMPLATES {
        e.insert_scheme_template(info.id).unwrap();
        e.export_structure("png", &dir.join(format!("{}.png", info.id)))
            .unwrap();
        // Raw BSDS v2 bytes + Rust-decoded counts for the TypeScript `wire.ts` cross-check.
        let bytes = e.encode_active_scene_bsds(None).unwrap();
        let p = crate::ipc_wire::DisplayScenePacket::decode(&bytes).unwrap();
        std::fs::write(dir.join(format!("{}.bsds", info.id)), &bytes).unwrap();
        let count =
            |k: crate::ipc_wire::HitKind| p.hit_entries.iter().filter(|h| h.kind == k).count();
        let summary = serde_json::json!({
            "lines": p.lines.len(),
            "polygons": p.polygons.len(),
            "glyphRuns": p.glyph_runs.len(),
            "backdropPolygons": p.backdrop_polygons.len(),
            "backdropLines": p.backdrop_lines.len(),
            "backdropPoints": p.backdrop_polygons.iter().map(|x| x.points.len()).sum::<usize>(),
            "arrow": count(crate::ipc_wire::HitKind::Arrow),
            "textbox": count(crate::ipc_wire::HitKind::TextBox),
            "shape": count(crate::ipc_wire::HitKind::Shape),
            "stamp": count(crate::ipc_wire::HitKind::Stamp),
            "stringTableMod4": (bytes.len() - 8 - p.backdrop_lines.len() * 28 - p.backdrop_polygons.iter().map(|x| 8 + x.points.len() * 8).sum::<usize>()) % 4,
        });
        std::fs::write(dir.join(format!("{}.json", info.id)), summary.to_string()).unwrap();
    }
}

#[test]
fn v03_direct_manipulation_rotate_flip_arrow_bow_shape_resize_stamp_scale_and_cleanup_selection() {
    let mut e = blank();
    let (ring_a, ring_b) = two_benzenes(&mut e);

    // Add a fishhook curved arrow, a callout box, an arc bracket, a text box, and a stamp.
    edit(
        &mut e,
        r#"{"op":"add_arrow","kind":"curved_fishhook","x1":40,"y1":0,"x2":90,"y2":0}"#,
    );
    assert_eq!(e.scene.arrows.len(), 1);
    assert_eq!(e.scene.arrows[0].kind, ArrowKind::CurvedFishhook);
    let orig_ctrl = e.scene.arrows[0].control.expect("fishhook must have default control");

    edit(
        &mut e,
        r#"{"op":"add_shape","shape":"callout_box","x1":-30,"y1":-30,"x2":30,"y2":30,"title":"A"}"#,
    );
    edit(
        &mut e,
        r#"{"op":"add_shape","shape":"arc_bracket","x1":10,"y1":-20,"x2":50,"y2":20}"#,
    );
    edit(&mut e, r#"{"op":"add_text_box","x":65,"y":-20,"markup":"hv"}"#);
    edit(
        &mut e,
        r#"{"op":"add_stamp","kind":"lightbulb_hv","x":65,"y":-35}"#,
    );

    // 1. FlipArrowBow reflects control point across start->end chord (double flip = identity).
    edit(&mut e, r#"{"op":"flip_arrow_bow","id":"arr_1"}"#);
    let flipped_ctrl = e.scene.arrows[0].control.unwrap();
    assert!((flipped_ctrl.y + orig_ctrl.y).abs() < 1e-6);
    assert!((flipped_ctrl.x - orig_ctrl.x).abs() < 1e-6);
    edit(&mut e, r#"{"op":"flip_arrow_bow","id":"arr_1"}"#);
    let restored_ctrl = e.scene.arrows[0].control.unwrap();
    assert!((restored_ctrl.y - orig_ctrl.y).abs() < 1e-6);

    // 2. SetArrowGeometry updates start, end, and explicit control point.
    edit(
        &mut e,
        r#"{"op":"set_arrow_geometry","id":"arr_1","start_x":35,"start_y":5,"end_x":95,"end_y":5,"control_x":65,"control_y":-25}"#,
    );
    assert!((e.scene.arrows[0].start.x - 35.0).abs() < EPS);
    assert!((e.scene.arrows[0].start.y - (-5.0)).abs() < EPS);
    assert!((e.scene.arrows[0].control.unwrap().y - 25.0).abs() < EPS);

    // 3. SetShapeGeometry resizes CalloutBox and updates ArcBracket angles.
    edit(
        &mut e,
        r#"{"op":"set_shape_geometry","id":"shp_1","x":-40,"y":-50,"width":100,"height":80}"#,
    );
    if let SchemeShapeKind::CalloutBox { min, max, .. } = &e.scene.shapes[0].kind {
        assert!(((max.x - min.x) - 100.0).abs() < EPS);
        assert!(((max.y - min.y) - 80.0).abs() < EPS);
    } else {
        panic!("expected CalloutBox");
    }
    edit(
        &mut e,
        r#"{"op":"set_shape_geometry","id":"shp_2","x":20,"y":-10,"width":40,"height":40,"arc_start_deg":15,"arc_end_deg":165}"#,
    );
    if let SchemeShapeKind::ArcBracket {
        radius_pt,
        start_deg,
        end_deg,
        ..
    } = &e.scene.shapes[1].kind
    {
        assert!((*radius_pt - 20.0).abs() < EPS);
        assert!((*start_deg - 15.0).abs() < EPS);
        assert!((*end_deg - 165.0).abs() < EPS);
    } else {
        panic!("expected ArcBracket");
    }

    // 4. SetStampScale clamps safely to [0.4, 3.0].
    edit(&mut e, r#"{"op":"set_stamp_scale","id":"stm_1","scale":9.5}"#);
    assert!((e.scene.stamps[0].scale - 3.0).abs() < EPS);
    edit(&mut e, r#"{"op":"set_stamp_scale","id":"stm_1","scale":0.1}"#);
    assert!((e.scene.stamps[0].scale - 0.4).abs() < EPS);
    edit(&mut e, r#"{"op":"set_stamp_scale","id":"stm_1","scale":1.5}"#);
    assert!((e.scene.stamps[0].scale - 1.5).abs() < EPS);

    // 5. RotateSelection rotates ONLY ring A + arr_1 + txt_1 + stm_1 in one undo step; ring B stays put!
    let ring_b_before: Vec<_> = e
        .scene
        .atoms
        .iter()
        .filter(|a| ring_b.contains(&a.id.to_string()))
        .map(|a| (a.id, a.position))
        .collect();
    let ring_a_before: Vec<_> = e
        .scene
        .atoms
        .iter()
        .filter(|a| ring_a.contains(&a.id.to_string()))
        .map(|a| (a.id, a.position))
        .collect();
    let sel_rot = SchemeSelection {
        atom_ids: ring_a.iter().cloned().collect(),
        arrow_ids: vec!["arr_1".into()],
        text_ids: vec!["txt_1".into()],
        stamp_ids: vec!["stm_1".into()],
        ..SchemeSelection::default()
    };
    let undo_before = e.undo_stack.len();
    edit(
        &mut e,
        &format!(
            r#"{{"op":"rotate_selection","selection":{},"angle_deg":90.0,"pivot_x":0.0,"pivot_y":0.0}}"#,
            sel_json(&sel_rot)
        ),
    );
    assert_eq!(e.undo_stack.len(), undo_before + 1);
    for (id, pos_before) in &ring_b_before {
        let now = e.scene.atom(*id).unwrap().position;
        assert!((now.x - pos_before.x).abs() < EPS && (now.y - pos_before.y).abs() < EPS);
    }
    let moved_a = e
        .scene
        .atoms
        .iter()
        .filter(|a| ring_a.contains(&a.id.to_string()))
        .zip(&ring_a_before)
        .any(|(now, (_, old))| (now.position.x - old.x).abs() > 1.0);
    assert!(moved_a, "ring A atoms must have rotated");

    // 6. FlipSelection flips ONLY ring A around its own center; ring B untouched!
    let sel_flip = SchemeSelection {
        atom_ids: ring_a.iter().cloned().collect(),
        ..SchemeSelection::default()
    };
    let a_cx_before = e
        .scene
        .atoms
        .iter()
        .filter(|a| ring_a.contains(&a.id.to_string()))
        .map(|a| a.position.x)
        .sum::<f64>()
        / 6.0;
    edit(
        &mut e,
        &format!(
            r#"{{"op":"flip_selection","selection":{},"axis":"horizontal"}}"#,
            sel_json(&sel_flip)
        ),
    );
    let a_cx_after = e
        .scene
        .atoms
        .iter()
        .filter(|a| ring_a.contains(&a.id.to_string()))
        .map(|a| a.position.x)
        .sum::<f64>()
        / 6.0;
    assert!((a_cx_after - a_cx_before).abs() < 1e-6);
    for (id, pos_before) in &ring_b_before {
        let now = e.scene.atom(*id).unwrap().position;
        assert!((now.x - pos_before.x).abs() < EPS && (now.y - pos_before.y).abs() < EPS);
    }

    // 7. CleanUpSelection cleans ONLY ring A (if RDKit is available), leaving ring B & arr_1 untouched.
    if chem_rdkit_bridge::bridge().is_ok() {
        // Distort one atom of ring A so CoordGen has work to do.
        edit(
            &mut e,
            &format!(
                r#"{{"op":"move_atoms","atom_ids":["{}"],"dx":9.0,"dy":-6.0}}"#,
                ring_a.iter().next().unwrap()
            ),
        );
        let arr_before = e.scene.arrows[0].clone();
        edit(
            &mut e,
            &format!(
                r#"{{"op":"clean_up_selection","selection":{}}}"#,
                sel_json(&sel_flip)
            ),
        );
        assert_eq!(e.scene.arrows[0], arr_before);
        for (id, pos_before) in &ring_b_before {
            let now = e.scene.atom(*id).unwrap().position;
            assert!((now.x - pos_before.x).abs() < EPS && (now.y - pos_before.y).abs() < EPS);
        }
    }

    // Compile full scene cleanly to interactive BSDS.
    let bsds = e.encode_active_scene_bsds(None).expect("compile BSDS");
    assert!(!bsds.is_empty());
}
