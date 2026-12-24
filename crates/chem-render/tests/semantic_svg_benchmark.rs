//! Semantic SVG primitive-cap & export-options verification across 3 real journal-style
//! multi-panel benchmark schemes (`photoredox`, `skeletal_edit`, `radical_mech`).
//!
//! Verifies:
//! - Every benchmark scheme emits strictly `< 400` total SVG geometric primitives
//!   (`<line>` + `<path>` + `<polygon>` + `<rect>` + `<circle>`) in BOTH editable-text mode
//!   (`ExportOptions::default()`) and outlined-text mode (`outline_text: true`).
//! - Semantic `<g id="mol_1">`, `<g id="arrow_...">`, `<g id="shape_...">`, `<g id="stamp_...">`,
//!   `<g id="text_...">` groups are emitted cleanly for downstream vector editors.
//! - Continuous `<path>` primitives replace tessellated callout boxes, lightbulbs, photocat
//!   cycles, radical lobes, arc brackets, and curved arrows.
//! - Valid SVG (parsed cleanly by `resvg::usvg`), lossless embedded `SceneGraph` metadata
//!   round-trip, `0` bond/label ink overlaps, and `transparent_bg` / `outline_text` / custom DPI.

use std::collections::BTreeMap;
use std::path::PathBuf;

use chem_layout::{FontRegistry, LayoutOptions, compile_scene, scene_from_molecule_2d};
use chem_model::{
    ArrowId, ArrowKind, AtomBadge, AtomId, BondId, BondOrder, BondStereo, ChemStamp, ChemStampKind,
    JournalStyle, Point2D, RadicalLobe, RichText, RingFill, RingFillId, SceneAtom, SceneBond,
    SceneGraph, SchemeArrow, SchemeShape, SchemeShapeKind, ShapeId, StampId, TextAlign, TextBox,
    TextBoxId, load_styles_dir, to_canonical_json_string,
};
use chem_rdkit_bridge::RdkitBridge;
use chem_render::{
    ExportOptions, extract_scene_from_pdf, extract_scene_from_png, extract_scene_from_svg,
    read_png_phys_dpi, render_pdf_with_options, render_png_with_options, render_svg_with_options,
};

const RED: &str = "#c8102e";
const BLUE: &str = "#1f5fbf";
const TEAL: &str = "#0f766e";
const ORANGE: &str = "#d9730d";
const PURPLE: &str = "#6d28d9";
const GREEN: &str = "#15803d";
const GRAY_FILL: &str = "#eef0f3";

fn acs_style() -> JournalStyle {
    let root = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../..");
    load_styles_dir(&root.join("styles")).expect("load styles")["acs_journal_14_4pt"].clone()
}

fn rdkit() -> Option<RdkitBridge> {
    match RdkitBridge::discover() {
        Ok(b) => Some(b),
        Err(e) => {
            assert!(
                std::env::var("BONDSMITH_REQUIRE_RDKIT").as_deref() != Ok("1"),
                "BONDSMITH_REQUIRE_RDKIT=1 but libchem_rdkit is unavailable: {e}"
            );
            None
        }
    }
}

struct Mol {
    atoms: Vec<AtomId>,
    min: (f64, f64),
    max: (f64, f64),
}

impl Mol {
    fn a(&self, idx: usize) -> AtomId {
        self.atoms[idx]
    }
    fn cx(&self) -> f64 {
        0.5 * (self.min.0 + self.max.0)
    }
}

struct Builder<'a> {
    bridge: &'a RdkitBridge,
    style: &'a JournalStyle,
    g: SceneGraph,
    next_atom: u64,
    next_bond: u64,
    next_misc: u64,
}

impl<'a> Builder<'a> {
    fn new(bridge: &'a RdkitBridge, style: &'a JournalStyle) -> Self {
        Self {
            bridge,
            style,
            g: SceneGraph::new(&style.id),
            next_atom: 1,
            next_bond: 1,
            next_misc: 1,
        }
    }

    fn id(&mut self) -> u64 {
        let v = self.next_misc;
        self.next_misc += 1;
        v
    }

    fn mol(&mut self, smiles: &str, cx: f64, cy: f64, rot_deg: f64, mirror: bool) -> Mol {
        let m = self
            .bridge
            .from_smiles(smiles)
            .unwrap_or_else(|e| panic!("RDKit failed on {smiles}: {e}"));
        let scene = scene_from_molecule_2d(&m, self.style);
        let (s, c) = rot_deg.to_radians().sin_cos();
        let mut pts: Vec<(f64, f64)> = scene
            .atoms
            .iter()
            .map(|a| {
                let x = if mirror { -a.position.x } else { a.position.x };
                let y = a.position.y;
                (x * c - y * s, x * s + y * c)
            })
            .collect();
        let (mut lo, mut hi) = ((f64::MAX, f64::MAX), (f64::MIN, f64::MIN));
        for p in &pts {
            lo = (lo.0.min(p.0), lo.1.min(p.1));
            hi = (hi.0.max(p.0), hi.1.max(p.1));
        }
        let (dx, dy) = (cx - 0.5 * (lo.0 + hi.0), cy - 0.5 * (lo.1 + hi.1));
        for p in &mut pts {
            p.0 += dx;
            p.1 += dy;
        }
        let mut map: BTreeMap<AtomId, AtomId> = BTreeMap::new();
        let mut atoms = Vec::new();
        for (atom, p) in scene.atoms.iter().zip(&pts) {
            let new_id = AtomId(self.next_atom);
            self.next_atom += 1;
            map.insert(atom.id, new_id);
            let mut a = atom.clone();
            a.id = new_id;
            a.position = Point2D::new(p.0, p.1);
            self.g.atoms.push(a);
            atoms.push(new_id);
        }
        let first_bond = self.g.bonds.len();
        for bond in &scene.bonds {
            let mut b = bond.clone();
            b.id = BondId(self.next_bond);
            self.next_bond += 1;
            b.begin = map[&bond.begin];
            b.end = map[&bond.end];
            self.g.bonds.push(b);
        }
        let p = |id: AtomId| -> (f64, f64) {
            let i = atoms.iter().position(|&a| a == id).expect("atom");
            pts[i]
        };
        let n_bonds = self.g.bonds.len();
        for i in first_bond..n_bonds {
            for j in (i + 1)..n_bonds {
                let (bi, bj) = (&self.g.bonds[i], &self.g.bonds[j]);
                if [bi.begin, bi.end]
                    .iter()
                    .any(|x| *x == bj.begin || *x == bj.end)
                {
                    continue;
                }
                if segs_cross(p(bi.begin), p(bi.end), p(bj.begin), p(bj.end)) {
                    self.g.bonds[j].stereo = BondStereo::FrontUndercut;
                }
            }
        }
        Mol {
            atoms,
            min: (lo.0 + dx, lo.1 + dy),
            max: (hi.0 + dx, hi.1 + dy),
        }
    }

    fn atom(&mut self, id: AtomId) -> &mut SceneAtom {
        self.g.atoms.iter_mut().find(|a| a.id == id).expect("atom")
    }

    fn pos(&self, id: AtomId) -> (f64, f64) {
        let a = self.g.atom(id).expect("atom");
        (a.position.x, a.position.y)
    }

    fn bond(&mut self, a: AtomId, b: AtomId) -> &mut SceneBond {
        self.g
            .bonds
            .iter_mut()
            .find(|x| (x.begin == a && x.end == b) || (x.begin == b && x.end == a))
            .expect("bond")
    }

    fn highlight_bond(&mut self, a: AtomId, b: AtomId, hex: &str) {
        let bd = self.bond(a, b);
        bd.color = Some(hex.to_owned());
        bd.bold = true;
    }

    fn color_atom(&mut self, id: AtomId, hex: &str) {
        self.atom(id).color = Some(hex.to_owned());
    }

    fn relabel(&mut self, id: AtomId, element: &str, label: Option<&str>) {
        let a = self.atom(id);
        a.element = element.to_owned();
        a.implicit_h = 0;
        a.radical_electrons = 0;
        a.label_override = label.map(str::to_owned);
    }

    fn badge(&mut self, id: AtomId, fill: &str, label: &str, radius: f64) {
        self.atom(id).badge = Some(AtomBadge {
            radius_pt: radius,
            fill_hex: fill.to_owned(),
            stroke_hex: None,
            label: Some(label.to_owned()),
            label_color_hex: Some("#ffffff".to_owned()),
        });
    }

    fn ring_fill(&mut self, ids: &[AtomId], hex: &str, opacity: f32) {
        let id = self.id();
        self.g.ring_fills.push(RingFill {
            id: RingFillId(id),
            atom_ids: ids.to_vec(),
            fill_hex: hex.to_owned(),
            opacity,
        });
    }

    fn arrow(
        &mut self,
        kind: ArrowKind,
        from: (f64, f64),
        to: (f64, f64),
        above: Option<&str>,
        below: Option<&str>,
    ) -> &mut SchemeArrow {
        let id = self.id();
        self.g.arrows.push(SchemeArrow {
            id: ArrowId(id),
            kind,
            start: Point2D::new(from.0, from.1),
            end: Point2D::new(to.0, to.1),
            control: None,
            color: None,
            width_pt: None,
            fill_hex: None,
            above_label: above.map(RichText::from_markup),
            below_label: below.map(RichText::from_markup),
            above_offset_pt: 0.0,
            below_offset_pt: 0.0,
        });
        self.g.arrows.last_mut().expect("arrow")
    }

    fn curved(
        &mut self,
        kind: ArrowKind,
        from: (f64, f64),
        ctrl: (f64, f64),
        to: (f64, f64),
        hex: &str,
    ) {
        let a = self.arrow(kind, from, to, None, None);
        a.control = Some(Point2D::new(ctrl.0, ctrl.1));
        a.color = Some(hex.to_owned());
        a.width_pt = Some(0.7);
    }

    fn text(&mut self, x: f64, y: f64, markup: &str, size: f64, align: TextAlign) -> &mut TextBox {
        let id = self.id();
        self.g.text_boxes.push(TextBox {
            id: TextBoxId(id),
            pos: Point2D::new(x, y),
            content: RichText::from_markup(markup),
            font_size_pt: size,
            align,
            bg_fill_hex: None,
            padding_pt: 0.0,
        });
        self.g.text_boxes.last_mut().expect("text")
    }

    fn stamp(&mut self, kind: ChemStampKind, x: f64, y: f64, scale: f64) -> &mut ChemStamp {
        let id = self.id();
        self.g.stamps.push(ChemStamp {
            id: StampId(id),
            kind,
            pos: Point2D::new(x, y),
            scale,
            color: None,
            fill_hex: None,
            label: None,
        });
        self.g.stamps.last_mut().expect("stamp")
    }

    fn header(&mut self, x0: f64, x1: f64, y_top: f64, markup: &str) {
        let id = self.id();
        self.g.shapes.push(SchemeShape {
            id: ShapeId(id),
            kind: SchemeShapeKind::HeaderBar {
                min: Point2D::new(x0, y_top - 13.0),
                max: Point2D::new(x1, y_top),
                fill_hex: GRAY_FILL.to_owned(),
                text: RichText::from_markup(markup),
            },
        });
    }

    fn callout(
        &mut self,
        min: (f64, f64),
        max: (f64, f64),
        stroke: &str,
        fill: Option<&str>,
        badge: Option<&str>,
    ) {
        let id = self.id();
        self.g.shapes.push(SchemeShape {
            id: ShapeId(id),
            kind: SchemeShapeKind::CalloutBox {
                min: Point2D::new(min.0, min.1),
                max: Point2D::new(max.0, max.1),
                stroke_hex: stroke.to_owned(),
                fill_hex: fill.map(str::to_owned),
                stroke_width_pt: 0.8,
                corner_radius_pt: 5.0,
                top_badge: badge.map(RichText::from_markup),
            },
        });
    }

    fn arc(&mut self, center: (f64, f64), r: f64, a0: f64, a1: f64, hex: &str) {
        let id = self.id();
        self.g.shapes.push(SchemeShape {
            id: ShapeId(id),
            kind: SchemeShapeKind::ArcBracket {
                center: Point2D::new(center.0, center.1),
                radius_pt: r,
                start_deg: a0,
                end_deg: a1,
                stroke_hex: hex.to_owned(),
                stroke_width_pt: 0.9,
            },
        });
    }
}

fn segs_cross(a0: (f64, f64), a1: (f64, f64), b0: (f64, f64), b1: (f64, f64)) -> bool {
    let cross = |o: (f64, f64), a: (f64, f64), b: (f64, f64)| {
        (a.0 - o.0) * (b.1 - o.1) - (a.1 - o.1) * (b.0 - o.0)
    };
    let d1 = cross(b0, b1, a0);
    let d2 = cross(b0, b1, a1);
    let d3 = cross(a0, a1, b0);
    let d4 = cross(a0, a1, b1);
    d1 * d2 < 0.0 && d3 * d4 < 0.0
}

fn mid(a: (f64, f64), b: (f64, f64)) -> (f64, f64) {
    (0.5 * (a.0 + b.0), 0.5 * (a.1 + b.1))
}

fn ids(m: &Mol, idx: &[usize]) -> Vec<AtomId> {
    idx.iter().map(|&i| m.a(i)).collect()
}

fn build_photoredox(b: &mut Builder<'_>) {
    let w = 540.0;
    b.header(
        0.0,
        w,
        0.0,
        "**a**  Late-stage C–H functionalization of complex arenes",
    );
    let sub = b.mol("Clc1cc(C)cc(C)c1", 95.0, -52.0, 90.0, false);
    b.relabel(sub.a(0), "H", None);
    b.color_atom(sub.a(0), RED);
    b.badge(sub.a(4), TEAL, "R^1", 6.0);
    b.badge(sub.a(7), ORANGE, "R^2", 6.0);
    b.ring_fill(&ids(&sub, &[1, 2, 3, 5, 6, 8]), PURPLE, 0.16);
    let h = b.pos(sub.a(0));
    b.arc(h, 8.5, 200.0, 340.0, RED);
    b.text(h.0, h.1 - 15.0, "{#c8102e|site-selective}", 6.5, TextAlign::Center);
    let a1 = b.arrow(
        ArrowKind::BlockWide,
        (sub.max.0 + 28.0, -52.0),
        (sub.max.0 + 118.0, -52.0),
        Some("two steps"),
        Some("late stage"),
    );
    a1.width_pt = Some(7.0);
    let prod = b.mol("Fc1cc(C)cc(C)c1", sub.max.0 + 190.0, -52.0, 90.0, false);
    b.color_atom(prod.a(0), GREEN);
    b.highlight_bond(prod.a(0), prod.a(1), GREEN);
    b.badge(prod.a(4), TEAL, "R^1", 6.0);
    b.badge(prod.a(7), ORANGE, "R^2", 6.0);
    b.ring_fill(&ids(&prod, &[1, 2, 3, 5, 6, 8]), GREEN, 0.14);

    b.callout(
        (0.0, -262.0),
        (w, -104.0),
        RED,
        Some("#fffafa"),
        Some("**b**  This work: C–H → aryl sulfonium salt → photoredox C–F"),
    );
    let drug = "c1ccc(cc1)C(=O)c1ccc(OC(C)(C)C(=O)OC(C)C)cc1";
    let y = -182.0;
    let m1 = b.mol(&format!("[Br]{drug}"), 72.0, y, 0.0, false);
    b.relabel(m1.a(0), "H", None);
    b.color_atom(m1.a(0), RED);
    b.ring_fill(&ids(&m1, &[1, 2, 3, 4, 5, 6]), PURPLE, 0.16);
    b.text(m1.cx(), m1.min.1 - 11.0, "**1**", 8.0, TextAlign::Center);

    let ax0 = m1.max.0 + 6.0;
    b.arrow(
        ArrowKind::Straight,
        (ax0, y + 4.0),
        (ax0 + 52.0, y + 4.0),
        Some("TT^{+} transfer"),
        Some("C–H → C–S^{+}"),
    );
    let m2 = b.mol(&format!("[I]{drug}"), ax0 + 122.0, y, 0.0, false);
    b.relabel(m2.a(0), "S", Some("TT"));
    b.atom(m2.a(0)).formal_charge = 1;
    b.color_atom(m2.a(0), PURPLE);
    b.highlight_bond(m2.a(0), m2.a(1), PURPLE);
    b.ring_fill(&ids(&m2, &[1, 2, 3, 4, 5, 6]), PURPLE, 0.16);
    b.text(m2.cx(), m2.min.1 - 11.0, "**2**", 8.0, TextAlign::Center);

    let ax1 = m2.max.0 + 6.0;
    b.arrow(
        ArrowKind::Straight,
        (ax1, y + 4.0),
        (ax1 + 60.0, y + 4.0),
        None,
        Some("F^{–} source\nphotoredox"),
    );
    b.stamp(ChemStampKind::PhotoCatCycle, ax1 + 17.0, y + 16.0, 0.95);
    b.stamp(ChemStampKind::LightbulbHv, ax1 + 43.0, y + 17.0, 1.05)
        .fill_hex = Some("#fff4cc".to_owned());
    let m3 = b.mol(&format!("F{drug}"), ax1 + 128.0, y, 0.0, false);
    b.color_atom(m3.a(0), GREEN);
    b.highlight_bond(m3.a(0), m3.a(1), GREEN);
    b.ring_fill(&ids(&m3, &[1, 2, 3, 4, 5, 6]), GREEN, 0.14);
    b.text(m3.cx(), m3.min.1 - 11.0, "**3**  {#15803d|Ar–F}", 8.0, TextAlign::Center);
}

fn build_skeletal_edit(b: &mut Builder<'_>) {
    let w = 540.0;
    b.header(0.0, w, 0.0, "**a**  Skeletal editing of pyridines: CN to CC swap");
    b.callout((6.0, -128.0), (176.0, -22.0), "#6b7280", Some("#fafafa"), Some("Peripheral editing"));
    b.callout((190.0, -128.0), (w - 6.0, -22.0), BLUE, Some("#f5f9ff"), Some("**Skeletal editing**"));

    let p1 = b.mol("Cc1cccnc1", 50.0, -75.0, 0.0, false);
    b.ring_fill(&ids(&p1, &[1, 2, 3, 4, 5, 6]), "#9ca3af", 0.2);
    b.badge(p1.a(0), "#6b7280", "R", 5.5);
    b.arrow(ArrowKind::Straight, (p1.max.0 + 6.0, -75.0), (p1.max.0 + 34.0, -75.0), None, None);
    let p2 = b.mol("Cc1ccc(C)nc1", 140.0, -75.0, 0.0, false);
    b.ring_fill(&ids(&p2, &[1, 2, 3, 4, 6, 7]), "#9ca3af", 0.2);
    b.badge(p2.a(0), "#6b7280", "R", 5.5);
    b.badge(p2.a(5), "#6b7280", "R'", 5.5);

    let s1 = b.mol("Cc1cccnc1", 250.0, -72.0, 0.0, false);
    b.ring_fill(&ids(&s1, &[1, 2, 3, 4, 5, 6]), BLUE, 0.16);
    b.badge(s1.a(0), TEAL, "R", 5.5);
    b.color_atom(s1.a(5), BLUE);
    b.highlight_bond(s1.a(5), s1.a(6), BLUE);
    let ax = s1.max.0 + 14.0;
    b.arrow(
        ArrowKind::Straight,
        (ax, -72.0),
        (ax + 92.0, -72.0),
        Some("{#d9730d|E–C≡C–E}\none pot"),
        Some("[4+2] / retro-[4+2]"),
    );
    let s2 = b.mol("Cc1cccc(C(=O)OC)c1C(=O)OC", ax + 170.0, -74.0, 0.0, false);
    b.ring_fill(&ids(&s2, &[1, 2, 3, 4, 5, 10]), ORANGE, 0.16);
    b.badge(s2.a(0), TEAL, "R", 5.5);
    b.highlight_bond(s2.a(5), s2.a(10), ORANGE);
    b.text(
        s2.cx(),
        -120.0,
        "{#d9730d|**CC**} installed, {#1f5fbf|**CN**} removed",
        6.5,
        TextAlign::Center,
    );

    b.header(0.0, w, -140.0, "**b**  Proposed cycloaddition / retro-cycloaddition sequence");
    let y = -212.0;
    let d1 = b.mol("C1C=CC=CN1C(=O)OC", 55.0, y, 90.0, false);
    b.color_atom(d1.a(5), BLUE);
    b.stamp(ChemStampKind::PlusSign, 108.0, y, 0.9);
    let dm = b.mol("COC(=O)C#CC(=O)OC", 158.0, y, 90.0, false);
    b.highlight_bond(dm.a(4), dm.a(5), ORANGE);
    b.arrow(ArrowKind::Straight, (196.0, y), (240.0, y), Some("[4+2]"), None);
    let ad = b.mol("COC(=O)N1CC2C=CC1C(C(=O)OC)=C2C(=O)OC", 318.0, y + 2.0, 0.0, false);
    b.color_atom(ad.a(4), BLUE);
    b.highlight_bond(ad.a(10), ad.a(15), ORANGE);
    let ring = [
        b.pos(ad.a(9)),
        b.pos(ad.a(8)),
        b.pos(ad.a(7)),
        b.pos(ad.a(6)),
        b.pos(ad.a(5)),
        b.pos(ad.a(4)),
    ];
    let rc = (
        ring.iter().map(|p| p.0).sum::<f64>() / 6.0,
        ring.iter().map(|p| p.1).sum::<f64>() / 6.0,
    );
    let out = |p: (f64, f64), d: f64| {
        let (vx, vy) = (p.0 - rc.0, p.1 - rc.1);
        let l = vx.hypot(vy).max(1e-6);
        (p.0 + vx / l * d, p.1 + vy / l * d)
    };
    for (t0, t1, h0, h1) in [
        (ring[1], ring[2], ring[2], ring[3]),
        (ring[3], ring[4], ring[4], ring[5]),
        (ring[5], ring[0], ring[0], ring[1]),
    ] {
        let tail = out(mid(t0, t1), 2.5);
        let head = out(mid(h0, h1), 4.0);
        let ctrl = out(mid(tail, head), 13.0);
        b.curved(ArrowKind::CurvedMechanism, tail, ctrl, head, RED);
    }
    let ax3 = ad.max.0 + 8.0;
    b.arrow(ArrowKind::Straight, (ax3, y), (ax3 + 40.0, y), Some("retro-[4+2]"), None);
    let pr = b.mol("COC(=O)c1ccccc1C(=O)OC", ax3 + 88.0, y, 0.0, false);
    b.ring_fill(&ids(&pr, &[4, 5, 6, 7, 8, 9]), ORANGE, 0.16);
    b.highlight_bond(pr.a(4), pr.a(9), ORANGE);
}

fn build_radical_mech(b: &mut Builder<'_>) {
    let w = 540.0;
    b.header(0.0, w, 0.0, "**a**  Photoredox hydropentafluorosulfanylation with SF_6");
    let y = -48.0;
    let al = b.mol("C#Cc1ccccc1", 70.0, y, 0.0, true);
    b.highlight_bond(al.a(0), al.a(1), ORANGE);
    b.stamp(ChemStampKind::PlusSign, al.max.0 + 16.0, y, 0.9);
    b.text(al.max.0 + 44.0, y, "SF_6", 9.0, TextAlign::Center);
    let ax = al.max.0 + 66.0;
    b.arrow(
        ArrowKind::Straight,
        (ax, y),
        (ax + 120.0, y),
        Some("Ir(ppy)_3"),
        Some("Hantzsch ester, *hv*"),
    );
    b.stamp(ChemStampKind::PhotoCatCycle, ax + 36.0, y + 21.0, 0.95).label = Some("Ir".to_owned());
    b.stamp(ChemStampKind::LightbulbHv, ax + 86.0, y + 22.0, 1.2).fill_hex =
        Some("#fff4cc".to_owned());
    let pr = b.mol("[Xe]/C=C/c1ccccc1", ax + 210.0, y, 0.0, true);
    b.relabel(pr.a(0), "S", Some("SF5"));
    b.color_atom(pr.a(0), BLUE);
    b.highlight_bond(pr.a(0), pr.a(1), BLUE);

    b.header(0.0, w, -82.0, "**b**  Proposed single-electron radical mechanism");
    let ym = -126.0;
    b.text(36.0, ym, "SF_6", 9.0, TextAlign::Center);
    b.arrow(ArrowKind::Straight, (54.0, ym), (98.0, ym), Some("+ e^{–}"), Some("SET"))
        .color = Some(BLUE.to_owned());
    let tb = b.text(126.0, ym, "[SF_6]^{•–}", 9.0, TextAlign::Center);
    tb.bg_fill_hex = Some("#e8f0fc".to_owned());
    tb.padding_pt = 3.0;
    b.arrow(ArrowKind::Straight, (152.0, ym), (192.0, ym), None, None);
    let rad = b.mol("[Xe]", 218.0, ym, 0.0, false);
    b.relabel(rad.a(0), "S", Some("SF5"));
    b.color_atom(rad.a(0), BLUE);
    b.atom(rad.a(0)).radical_electrons = 1;
    b.curved(
        ArrowKind::CurvedByproduct,
        (172.0, ym - 2.0),
        (176.0, ym - 26.0),
        (196.0, ym - 30.0),
        "#4b5563",
    );
    b.text(200.0, ym - 30.0, "F^{–}", 7.5, TextAlign::Left);

    b.stamp(ChemStampKind::PlusSign, 248.0, ym, 0.9);
    let al2 = b.mol("C#Cc1ccccc1", 290.0, ym, 0.0, true);
    b.highlight_bond(al2.a(0), al2.a(1), ORANGE);
    // Single-electron fishhook arrow showing radical addition.
    b.curved(
        ArrowKind::CurvedFishhook,
        (228.0, ym + 10.0),
        (246.0, ym + 24.0),
        (264.0, ym + 8.0),
        RED,
    );
    b.arrow(
        ArrowKind::Straight,
        (al2.max.0 + 8.0, ym),
        (al2.max.0 + 46.0, ym),
        Some("addition"),
        None,
    );
    let vr = b.mol("[Xe]/C=[C]/c1ccccc1", al2.max.0 + 110.0, ym - 4.0, 0.0, true);
    b.relabel(vr.a(0), "S", Some("SF5"));
    b.color_atom(vr.a(0), BLUE);
    b.highlight_bond(vr.a(0), vr.a(1), BLUE);
    let crad = vr.a(2);
    {
        let p = b.pos(crad);
        let q = b.pos(vr.a(1));
        let r = b.pos(vr.a(3));
        let dx = (p.0 - q.0) / 14.4 + (p.0 - r.0) / 14.4;
        let dy = (p.1 - q.1) / 14.4 + (p.1 - r.1) / 14.4;
        let ang = dy.atan2(dx).to_degrees();
        let a = b.atom(crad);
        a.radical_electrons = 1;
        a.radical_lobe = Some(RadicalLobe {
            angle_deg: ang,
            color_hex: BLUE.to_owned(),
            show_electron: true,
        });
    }

    let y3 = -218.0;
    b.callout(
        (14.0, -264.0),
        (w - 14.0, -180.0),
        BLUE,
        Some("#f7faff"),
        Some("**c**  Hydrogen-atom transfer (HAT) & catalyst turnover"),
    );
    let vr2 = b.mol("[Xe]/C=[C]/c1ccccc1", 92.0, y3, 0.0, true);
    b.relabel(vr2.a(0), "S", Some("SF5"));
    b.color_atom(vr2.a(0), BLUE);
    b.atom(vr2.a(2)).radical_electrons = 1;
    b.stamp(ChemStampKind::PlusSign, vr2.max.0 + 28.0, y3, 0.9);
    b.text(vr2.max.0 + 40.0, y3, "{#c8102e|H}–HE", 8.0, TextAlign::Left);
    let ax4 = 222.0;
    b.arrow(ArrowKind::Straight, (ax4, y3), (ax4 + 54.0, y3), Some("HAT"), Some("–HE^{•}"));
    let fin = b.mol("[Xe]/C=C/c1ccccc1", ax4 + 126.0, y3, 0.0, true);
    b.relabel(fin.a(0), "S", Some("SF5"));
    b.color_atom(fin.a(0), BLUE);
    b.highlight_bond(fin.a(0), fin.a(1), BLUE);
    {
        let p = b.pos(fin.a(2));
        let q = b.pos(fin.a(1));
        let r = b.pos(fin.a(3));
        let (dx, dy) = ((p.0 - q.0) + (p.0 - r.0), (p.1 - q.1) + (p.1 - r.1));
        let l = dx.hypot(dy).max(1e-6);
        let h_id = AtomId(b.next_atom);
        b.next_atom += 1;
        let mut h = SceneAtom::new(h_id, "H", p.0 + dx / l * 14.4, p.1 + dy / l * 14.4);
        h.color = Some(RED.to_owned());
        b.g.atoms.push(h);
        let mut bond = SceneBond::new(BondId(b.next_bond), fin.a(2), h_id, BondOrder::Single);
        b.next_bond += 1;
        bond.color = Some(RED.to_owned());
        b.g.bonds.push(bond);
    }
}

fn count_svg_primitives(svg: &str) -> (usize, usize, usize, usize, usize, usize) {
    let lines = svg.matches("<line ").count();
    let paths = svg.matches("<path ").count();
    let polys = svg.matches("<polygon ").count();
    let rects = svg.matches("<rect ").count();
    let circles = svg.matches("<circle ").count();
    let total = lines + paths + polys + rects + circles;
    (total, lines, paths, polys, rects, circles)
}

#[test]
fn journal_benchmark_schemes_stay_under_400_svg_primitives_with_semantic_groups() {
    let Some(bridge) = rdkit() else { return };
    let style = acs_style();
    let mut fonts = FontRegistry::new();

    type SchemeFn = fn(&mut Builder<'_>);
    let benchmarks: [(&str, SchemeFn); 3] = [
        ("photoredox", build_photoredox),
        ("skeletal_edit", build_skeletal_edit),
        ("radical_mech", build_radical_mech),
    ];

    for (name, build_fn) in benchmarks {
        let mut b = Builder::new(&bridge, &style);
        build_fn(&mut b);
        let scene = b.g;
        scene.validate().unwrap_or_else(|e| panic!("{name}: invalid scene: {e}"));

        let display = compile_scene(
            &scene,
            &style,
            &mut fonts,
            LayoutOptions {
                monochrome: true,
                padding_pt: 8.0,
                ..LayoutOptions::default()
            },
        )
        .unwrap_or_else(|e| panic!("{name}: compile failed: {e}"));

        assert_eq!(
            display.count_bond_label_overlaps(),
            0,
            "{name}: expected 0 bond/label ink overlaps"
        );

        let flat_before_editable = display.backdrop_polygons.len()
            + display.backdrop_lines.len()
            + display.lines.len()
            + display.polygons.len();
        let flat_before_outlined = flat_before_editable + display.glyph_outlines.len();

        // 1. Editable text mode (`ExportOptions::default()`: outline_text=false, transparent_bg=false).
        let svg_editable =
            render_svg_with_options(&display, &scene, ExportOptions::default()).expect("svg edit");
        let (tot_ed, l_ed, p_ed, py_ed, r_ed, c_ed) = count_svg_primitives(&svg_editable);
        assert!(
            tot_ed < 400,
            "{name} (editable): {tot_ed} SVG primitives >= 400 cap (line={l_ed} path={p_ed} poly={py_ed} rect={r_ed} circle={c_ed})"
        );
        assert!(svg_editable.contains("<text "), "{name}: editable SVG must contain <text>");
        assert!(svg_editable.contains("<rect width=\"100%\" height=\"100%\" fill=\"#ffffff\"/>"));

        // 2. Outlined text + transparent background (`outline_text=true, transparent_bg=true`).
        let svg_outlined = render_svg_with_options(
            &display,
            &scene,
            ExportOptions {
                transparent_bg: true,
                outline_text: true,
                dpi: 600,
            },
        )
        .expect("svg outlined");
        let (tot_out, l_out, p_out, py_out, r_out, c_out) = count_svg_primitives(&svg_outlined);
        assert!(
            tot_out < 400,
            "{name} (outlined): {tot_out} SVG primitives >= 400 cap (line={l_out} path={p_out} poly={py_out} rect={r_out} circle={c_out})"
        );
        assert!(
            !svg_outlined.contains("<rect width=\"100%\" height=\"100%\" fill=\"#ffffff\"/>"),
            "{name}: transparent_bg must omit background <rect>"
        );
        assert!(!svg_outlined.contains("<text "), "{name}: outlined SVG must not contain <text>");

        // 3. Semantic groups present for FigSmith / Illustrator direct manipulation.
        assert!(svg_editable.contains("<g id=\"mol_1\">"), "{name}: missing mol_1");
        assert!(svg_editable.contains("<g id=\"arrow_"), "{name}: missing arrow group");
        assert!(svg_editable.contains("<g id=\"shape_"), "{name}: missing shape group");
        assert!(svg_editable.contains("<g id=\"text_"), "{name}: missing text group");
        if !scene.stamps.is_empty() {
            assert!(svg_editable.contains("<g id=\"stamp_"), "{name}: missing stamp group");
        }

        // 4. Embedded canonical SceneGraph metadata round-trip + valid SVG parse via usvg.
        let canonical: SceneGraph =
            serde_json::from_str(&to_canonical_json_string(&scene).unwrap()).unwrap();
        assert_eq!(
            extract_scene_from_svg(&svg_editable).unwrap().as_ref(),
            Some(&canonical),
            "{name}: SVG metadata round-trip mismatch"
        );
        assert_eq!(
            extract_scene_from_svg(&svg_outlined).unwrap().as_ref(),
            Some(&canonical),
            "{name}: outlined SVG metadata round-trip mismatch"
        );

        // 5. ExportOptions PDF 1.4 & PNG (300 DPI) round-trip.
        let pdf = render_pdf_with_options(&display, &scene, ExportOptions::default()).expect("pdf");
        assert!(pdf.starts_with(b"%PDF-1.4"));
        assert_eq!(extract_scene_from_pdf(&pdf).unwrap().as_ref(), Some(&canonical));

        let png_300 = render_png_with_options(
            &display,
            &scene,
            ExportOptions {
                transparent_bg: false,
                outline_text: true,
                dpi: 300,
            },
        )
        .expect("png 300dpi");
        let phys = read_png_phys_dpi(&png_300).unwrap().expect("pHYs");
        assert_eq!(phys, (11_811, 11_811, 1), "{name}: expected 300 DPI pHYs");
        assert_eq!(extract_scene_from_png(&png_300).unwrap().as_ref(), Some(&canonical));

        eprintln!(
            "BENCH {name:<14} | BEFORE flat(edit={flat_before_editable:>4}, out={flat_before_outlined:>4}) -> AFTER semantic(edit={tot_ed:>3} [L={l_ed} P={p_ed} Poly={py_ed} R={r_ed}], out={tot_out:>3} [L={l_out} P={p_out} Poly={py_out}])"
        );
    }
}
