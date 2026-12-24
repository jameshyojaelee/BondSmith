//! Visual acceptance benchmark: three multi-panel publication reaction schemes built from real
//! RDKit CoordGen 2D structures + `chem-model` v0.2 scheme primitives, compiled by
//! `chem-layout` and lowered by `chem-render` to 600-DPI PNG and `%PDF-1.4`.
//!
//! The schemes are original BondSmith schematics that summarize (not reproduce) the chemistry
//! of the cited works. Citations and licenses were checked against Crossref metadata:
//!
//! 1. J. Li et al. (T. Ritter), "Photoredox catalysis with aryl sulfonium salts enables
//!    site-selective late-stage fluorination", *Nat. Chem.* **12**, 56-62 (2020),
//!    DOI 10.1038/s41557-019-0353-3 (publisher license, not CC BY; cited only).
//! 2. Q. Cheng et al. (A. Studer), "Skeletal editing of pyridines through atom-pair swap from
//!    CN to CC", *Nat. Chem.* **16**, 741-748 (2024), DOI 10.1038/s41557-023-01428-2 (CC BY 4.0).
//! 3. M. Flügge et al. (H.-A. Wagenknecht), "Photoredox Catalytic Hydropentafluorosulfanylation
//!    of Alkynes by Sulfur Hexafluoride", *JACS Au* **6**, 965-972 (2026),
//!    DOI 10.1021/jacsau.5c01407 (CC BY-NC-ND 4.0); context: S. B. Beil et al., *JACS Au* **4**,
//!    2746-2766 (2024), DOI 10.1021/jacsau.4c00527 (CC BY 4.0).
//!
//! Usage:
//! `cargo run -p chem-render --release --example render_publication_schemes -- [OUT_DIR]`

use std::collections::BTreeMap;
use std::fs;
use std::path::PathBuf;

use chem_layout::{FontRegistry, LayoutOptions, compile_scene, scene_from_molecule_2d};
use chem_model::{
    ArrowId, ArrowKind, AtomBadge, AtomId, BondId, BondStereo, ChemStamp, ChemStampKind,
    JournalStyle, Point2D, RadicalLobe, RichText, RingFill, RingFillId, SceneAtom, SceneBond,
    SceneGraph, SchemeArrow, SchemeShape, SchemeShapeKind, ShapeId, StampId, TextAlign, TextBox,
    TextBoxId, load_styles_dir, to_canonical_json_string,
};
use chem_rdkit_bridge::RdkitBridge;
use chem_render::{
    DPI_600_PIXELS_PER_METER, SvgOptions, extract_scene_from_pdf, extract_scene_from_png,
    extract_scene_from_svg, read_png_phys_dpi, render_pdf_1_4, render_png_600dpi, render_svg,
};

const DEFAULT_OUT_DIR: &str = "target/publication_schemes";

// Palette (colorblind-safe accents on neutral ink).
const RED: &str = "#c8102e";
const BLUE: &str = "#1f5fbf";
const TEAL: &str = "#0f766e";
const ORANGE: &str = "#d9730d";
const PURPLE: &str = "#6d28d9";
const GREEN: &str = "#15803d";
const GRAY_FILL: &str = "#eef0f3";

/// Placed molecule: `atoms[i]` is the `AtomId` of SMILES atom `i`.
struct Mol {
    atoms: Vec<AtomId>,
    min: (f64, f64),
    max: (f64, f64),
}

impl Mol {
    fn a(&self, smiles_idx: usize) -> AtomId {
        self.atoms[smiles_idx]
    }
    fn cx(&self) -> f64 {
        0.5 * (self.min.0 + self.max.0)
    }
}

struct SchemeBuilder<'a> {
    bridge: &'a RdkitBridge,
    style: &'a JournalStyle,
    g: SceneGraph,
    next_atom: u64,
    next_bond: u64,
    next_misc: u64,
}

impl<'a> SchemeBuilder<'a> {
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

    /// Adds an RDKit CoordGen molecule rotated by `rot_deg`, optionally mirrored in x, with its
    /// bounding-box center at `(cx, cy)` (model frame, `pt`, y-up).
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
        // Bridged 2D depictions (e.g. bicyclo[2.2.2]) can cross bonds: mark the later bond of
        // each crossing pair `FrontUndercut` so the compiler cuts a clean halo gap underneath.
        let p = |id: AtomId| -> (f64, f64) {
            let i = atoms.iter().position(|&a| a == id).expect("atom in mol");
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
                if segments_cross(p(bi.begin), p(bi.end), p(bj.begin), p(bj.end)) {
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
            .unwrap_or_else(|| panic!("no bond {a}-{b}"))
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

    #[allow(clippy::too_many_arguments)]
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

    #[allow(clippy::too_many_arguments)]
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

fn segments_cross(a0: (f64, f64), a1: (f64, f64), b0: (f64, f64), b1: (f64, f64)) -> bool {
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

/// Ring atoms of a 6-ring found by SMILES indices.
fn ids(m: &Mol, idx: &[usize]) -> Vec<AtomId> {
    idx.iter().map(|&i| m.a(i)).collect()
}

// ---------------------------------------------------------------------------------------------
// Scheme 1: late-stage C–H fluorination via aryl sulfonium salts (Li et al., Nat. Chem. 2020)
// ---------------------------------------------------------------------------------------------
fn scheme_photoredox_fluorination(b: &mut SchemeBuilder<'_>) {
    let w = 540.0;
    // Panel a: concept.
    b.header(
        0.0,
        w,
        0.0,
        "**a**  Late-stage C–H functionalization of complex arenes",
    );
    // Ar–H with two scaffold badges; atom 0 = para H placeholder (Cl), 4 & 7 = scaffold anchors.
    // SMILES: Cl c1 c c(C) c c(C) c1   -> indices: 0 Cl,1 c,2 c,3 c,4 C,5 c,6 c,7 C,8 c
    let sub = b.mol("Clc1cc(C)cc(C)c1", 95.0, -52.0, 90.0, false);
    b.relabel(sub.a(0), "H", None);
    b.color_atom(sub.a(0), RED);
    b.badge(sub.a(4), TEAL, "R^1", 6.0);
    b.badge(sub.a(7), ORANGE, "R^2", 6.0);
    b.ring_fill(&ids(&sub, &[1, 2, 3, 5, 6, 8]), PURPLE, 0.16);
    let h = b.pos(sub.a(0));
    b.arc(h, 8.5, 200.0, 340.0, RED);
    b.text(
        h.0,
        h.1 - 15.0,
        "{#c8102e|site-selective}",
        6.5,
        TextAlign::Center,
    );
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
    b.text(
        prod.max.0 + 34.0,
        -46.0,
        "**Ar–F**\n{#4b5563|single isomer}",
        7.5,
        TextAlign::Left,
    );

    // Panel b: this work, fenofibrate-like drug scaffold (illustrative substrate).
    let top = -104.0;
    b.callout(
        (0.0, -262.0),
        (w, top),
        RED,
        Some("#fffafa"),
        Some("**b**  This work: C–H → aryl sulfonium salt → photoredox C–F"),
    );
    let drug = "c1ccc(cc1)C(=O)c1ccc(OC(C)(C)C(=O)OC(C)C)cc1";
    let y = -182.0;
    // index 0 = para substituent placeholder, 1..6 = the functionalized arene.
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
    b.text(
        m3.cx(),
        m3.min.1 - 11.0,
        "**3**  {#15803d|Ar–F}",
        8.0,
        TextAlign::Center,
    );

    b.text(
        0.0,
        -276.0,
        "Original schematic summarizing J. Li *et al.* (T. Ritter), *Nat. Chem.* **12**, 56–62 (2020), DOI 10.1038/s41557-019-0353-3.\nSubstrate shown is illustrative; TT^{+} = thianthrenium; conditions abbreviated.",
        5.6,
        TextAlign::Left,
    );
}

// ---------------------------------------------------------------------------------------------
// Scheme 2: pyridine CN → CC atom-pair swap (Cheng et al., Nat. Chem. 2024, CC BY 4.0)
// ---------------------------------------------------------------------------------------------
fn scheme_skeletal_edit(b: &mut SchemeBuilder<'_>) {
    let w = 540.0;
    b.header(
        0.0,
        w,
        0.0,
        "**a**  Skeletal editing of pyridines: atom-pair swap from CN to CC",
    );

    // Peripheral vs skeletal comparison panels.
    b.callout(
        (6.0, -128.0),
        (176.0, -22.0),
        "#6b7280",
        Some("#fafafa"),
        Some("Peripheral editing"),
    );
    b.callout(
        (190.0, -128.0),
        (w - 6.0, -22.0),
        BLUE,
        Some("#f5f9ff"),
        Some("**Skeletal editing (atom-pair swap)**"),
    );

    // Peripheral: pyridine C–H → C–R.  SMILES c1ccncc1C : 0..5 ring, 3 = N, 6 = C
    let p1 = b.mol("Cc1cccnc1", 50.0, -75.0, 0.0, false);
    b.ring_fill(&ids(&p1, &[1, 2, 3, 4, 5, 6]), "#9ca3af", 0.2);
    b.badge(p1.a(0), "#6b7280", "R", 5.5);
    b.arrow(
        ArrowKind::Straight,
        (p1.max.0 + 6.0, -75.0),
        (p1.max.0 + 34.0, -75.0),
        None,
        None,
    );
    let p2 = b.mol("Cc1ccc(C)nc1", 140.0, -75.0, 0.0, false);
    b.ring_fill(&ids(&p2, &[1, 2, 3, 4, 6, 7]), "#9ca3af", 0.2);
    b.badge(p2.a(0), "#6b7280", "R", 5.5);
    b.badge(p2.a(5), "#6b7280", "R'", 5.5);
    b.text(91.0, -116.0, "core retained", 6.5, TextAlign::Center);

    // Skeletal: pyridine (C=N highlighted) → benzene (new C=C highlighted).
    // SMILES Cc1cccnc1: 0 Me, 1 c, 2 c, 3 c, 4 c, 5 n, 6 c
    let s1 = b.mol("Cc1cccnc1", 250.0, -72.0, 0.0, false);
    b.ring_fill(&ids(&s1, &[1, 2, 3, 4, 5, 6]), BLUE, 0.16);
    b.badge(s1.a(0), TEAL, "R", 5.5);
    b.color_atom(s1.a(5), BLUE);
    // R sits on C3 (atom 1); the swapped CN pair is N1–C2 (atoms 5–6), which places the
    // two alkyne-derived carbons ortho/meta to R, matching the 2,3-diester product below.
    b.highlight_bond(s1.a(5), s1.a(6), BLUE);

    let ax = s1.max.0 + 14.0;
    b.arrow(
        ArrowKind::Straight,
        (ax, -72.0),
        (ax + 92.0, -72.0),
        Some("{#d9730d|E–C≡C–E}\none pot"),
        Some("dearomatization /\n[4+2] / retro-[4+2]"),
    );

    // Benzene with the incorporated C=C pair; SMILES Cc1ccc(C(=O)OC)c(C(=O)OC)c1
    let s2 = b.mol("Cc1cccc(C(=O)OC)c1C(=O)OC", ax + 170.0, -74.0, 0.0, false);
    b.ring_fill(&ids(&s2, &[1, 2, 3, 4, 5, 10]), ORANGE, 0.16);
    b.badge(s2.a(0), TEAL, "R", 5.5);
    b.highlight_bond(s2.a(5), s2.a(10), ORANGE);
    b.text(s2.cx(), -120.0, "C=C from alkyne", 6.5, TextAlign::Center)
        .content = RichText::from_markup("{#d9730d|**CC**} installed, {#1f5fbf|**CN**} removed");

    // Panel b: mechanism with curved arrows.
    b.header(0.0, w, -140.0, "**b**  Proposed sequence: dearomatization → cycloaddition → rearomatizing retro-cycloaddition");
    let y = -212.0;
    // 1,2-dihydropyridine (N-CO2Me). SMILES: C1C=CC=CN1C(=O)OC
    let d1 = b.mol("C1C=CC=CN1C(=O)OC", 55.0, y, 90.0, false);
    b.color_atom(d1.a(5), BLUE);
    b.text(
        d1.cx(),
        y - 40.0,
        "dihydropyridine\n(diene)",
        6.5,
        TextAlign::Center,
    );
    b.stamp(ChemStampKind::PlusSign, 108.0, y, 0.9);
    // DMAD: COC(=O)C#CC(=O)OC
    let dm = b.mol("COC(=O)C#CC(=O)OC", 158.0, y, 90.0, false);
    b.highlight_bond(dm.a(4), dm.a(5), ORANGE);
    b.text(
        dm.cx(),
        y - 40.0,
        "alkyne\n(dienophile)",
        6.5,
        TextAlign::Center,
    );
    let ax2 = 196.0;
    b.arrow(
        ArrowKind::Straight,
        (ax2, y),
        (ax2 + 44.0, y),
        Some("[4+2]"),
        None,
    );

    // 2-azabicyclo[2.2.2]octadiene adduct.
    // SMILES: COC(=O)N1CC2C=CC1C(C(=O)OC)=C2C(=O)OC
    // idx: 0 C,1 O,2 C,3 O,4 N1,5 C(H2),6 C2(bh),7 C=,8 =C,9 C1(bh),10 C(E),11..14 ester,15 C(E)=,16..19 ester
    let ad = b.mol(
        "COC(=O)N1CC2C=CC1C(C(=O)OC)=C2C(=O)OC",
        318.0,
        y + 2.0,
        0.0,
        false,
    );
    b.color_atom(ad.a(4), BLUE);
    b.highlight_bond(ad.a(10), ad.a(15), ORANGE);
    // Retro-[4+2] electron flow: C(bh)–N σ bond, C(bh)–CH2 σ bond, C=C π.
    let n = b.pos(ad.a(4));
    let ch2 = b.pos(ad.a(5));
    let bh1 = b.pos(ad.a(9));
    let bh2 = b.pos(ad.a(6));
    let c7 = b.pos(ad.a(7));
    let c8 = b.pos(ad.a(8));
    // Cyclic retro-[4+2] electron flow around the ring bh1-C8=C7-bh2-CH2-N:
    // pi(C8=C7) -> C7-bh2, sigma(bh2-CH2) -> CH2-N, sigma(N-bh1) -> bh1-C8.
    let ring = [bh1, c8, c7, bh2, ch2, n];
    let rc = (
        ring.iter().map(|p| p.0).sum::<f64>() / 6.0,
        ring.iter().map(|p| p.1).sum::<f64>() / 6.0,
    );
    let out = |p: (f64, f64), d: f64| {
        let (vx, vy) = (p.0 - rc.0, p.1 - rc.1);
        let l = vx.hypot(vy).max(1e-6);
        (p.0 + vx / l * d, p.1 + vy / l * d)
    };
    for (t0, t1, h0, h1) in [(c8, c7, c7, bh2), (bh2, ch2, ch2, n), (n, bh1, bh1, c8)] {
        let tail = out(mid(t0, t1), 2.5);
        let head = out(mid(h0, h1), 4.0);
        let ctrl = out(mid(tail, head), 13.0);
        b.curved(ArrowKind::CurvedMechanism, tail, ctrl, head, RED);
    }
    b.text(
        ad.cx(),
        ad.min.1 - 12.0,
        "bicyclic adduct",
        6.5,
        TextAlign::Center,
    );

    let ax3 = ad.max.0 + 8.0;
    b.arrow(
        ArrowKind::Straight,
        (ax3, y),
        (ax3 + 40.0, y),
        Some("retro-[4+2]"),
        Some("–CH_2=NCO_2Me"),
    );
    let pr = b.mol("COC(=O)c1ccccc1C(=O)OC", ax3 + 88.0, y, 0.0, false);
    b.ring_fill(&ids(&pr, &[4, 5, 6, 7, 8, 9]), ORANGE, 0.16);
    b.highlight_bond(pr.a(4), pr.a(9), ORANGE);
    b.text(pr.cx(), pr.min.1 - 10.0, "benzene", 6.5, TextAlign::Center);

    b.text(
        0.0,
        -284.0,
        "Original schematic summarizing Q. Cheng *et al.* (A. Studer), *Nat. Chem.* **16**, 741–748 (2024), DOI 10.1038/s41557-023-01428-2 (CC BY 4.0).\nE = CO_2Me. Simplified, illustrative intermediates; see the original article for scope and exact conditions.",
        5.6,
        TextAlign::Left,
    );
}

// ---------------------------------------------------------------------------------------------
// Scheme 3: photoredox SF5 radical chemistry (Flügge et al., JACS Au 2026)
// ---------------------------------------------------------------------------------------------
fn scheme_radical_mechanism(b: &mut SchemeBuilder<'_>) {
    let w = 540.0;
    b.header(
        0.0,
        w,
        0.0,
        "**a**  Photoredox hydropentafluorosulfanylation of aryl alkynes with SF_6",
    );
    let y = -48.0;
    // Phenylacetylene.
    let al = b.mol("C#Cc1ccccc1", 70.0, y, 0.0, true);
    b.highlight_bond(al.a(0), al.a(1), ORANGE);
    b.stamp(ChemStampKind::PlusSign, al.max.0 + 16.0, y, 0.9);
    b.text(al.max.0 + 44.0, y, "SF_6", 9.0, TextAlign::Center);
    let ax = al.max.0 + 66.0;
    b.arrow(
        ArrowKind::Straight,
        (ax, y),
        (ax + 120.0, y),
        Some("Ir(ppy)_3 (photocatalyst)"),
        Some("Hantzsch ester (HE)\nvisible light"),
    );
    b.stamp(ChemStampKind::PhotoCatCycle, ax + 36.0, y + 21.0, 0.95)
        .label = Some("Ir".to_owned());
    b.stamp(ChemStampKind::LightbulbHv, ax + 86.0, y + 22.0, 1.2)
        .fill_hex = Some("#fff4cc".to_owned());
    // Product: (E)-Ph–CH=CH–SF5 ; SMILES [Xe]/C=C/c1ccccc1 (Xe = SF5 placeholder)
    let pr = b.mol("[Xe]/C=C/c1ccccc1", ax + 210.0, y, 0.0, true);
    b.relabel(pr.a(0), "S", Some("SF5"));
    b.color_atom(pr.a(0), BLUE);
    b.highlight_bond(pr.a(0), pr.a(1), BLUE);
    b.text(
        pr.cx(),
        y - 30.0,
        "{#1f5fbf|new C–SF_5 bond}",
        6.5,
        TextAlign::Center,
    );

    // Panel b: mechanism.
    b.header(0.0, w, -82.0, "**b**  Proposed radical mechanism");
    let ym = -126.0;
    // Step 1: SET to SF6, fragmentation.
    b.text(36.0, ym, "SF_6", 9.0, TextAlign::Center);
    let a1 = b.arrow(
        ArrowKind::Straight,
        (54.0, ym),
        (98.0, ym),
        Some("+ e^{–}"),
        Some("SET"),
    );
    a1.color = Some(BLUE.to_owned());
    // Radical anion in highlight box.
    let tb = b.text(126.0, ym, "[SF_6]^{•–}", 9.0, TextAlign::Center);
    tb.bg_fill_hex = Some("#e8f0fc".to_owned());
    tb.padding_pt = 3.0;
    b.arrow(ArrowKind::Straight, (152.0, ym), (192.0, ym), None, None);
    // SF5 radical: isolated atom with radical dot + orbital lobe.
    let rad = b.mol("[Xe]", 218.0, ym, 0.0, false);
    b.relabel(rad.a(0), "S", Some("SF5"));
    b.color_atom(rad.a(0), BLUE);
    b.atom(rad.a(0)).radical_electrons = 1;
    // Byproduct curved arrow: –F⁻.
    b.curved(
        ArrowKind::CurvedByproduct,
        (172.0, ym - 2.0),
        (176.0, ym - 26.0),
        (196.0, ym - 30.0),
        "#4b5563",
    );
    b.text(200.0, ym - 30.0, "F^{–}", 7.5, TextAlign::Left);

    // Step 2: radical addition to the alkyne → vinyl radical (blue p-orbital lobe).
    b.stamp(ChemStampKind::PlusSign, 248.0, ym, 0.9);
    let al2 = b.mol("C#Cc1ccccc1", 290.0, ym, 0.0, true);
    b.highlight_bond(al2.a(0), al2.a(1), ORANGE);
    b.arrow(
        ArrowKind::Straight,
        (al2.max.0 + 8.0, ym),
        (al2.max.0 + 46.0, ym),
        Some("addition"),
        None,
    );
    // Vinyl radical: [Xe]/C=[C]/c1ccccc1
    let vr = b.mol(
        "[Xe]/C=[C]/c1ccccc1",
        al2.max.0 + 110.0,
        ym - 4.0,
        0.0,
        true,
    );
    b.relabel(vr.a(0), "S", Some("SF5"));
    b.color_atom(vr.a(0), BLUE);
    b.highlight_bond(vr.a(0), vr.a(1), BLUE);
    let crad = vr.a(2);
    {
        let p = b.pos(crad);
        let q = b.pos(vr.a(1));
        let r = b.pos(vr.a(3));
        // Lobe points away from both neighbors.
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
    b.text(
        vr.cx(),
        vr.min.1 - 22.0,
        "vinyl radical",
        6.5,
        TextAlign::Center,
    );

    // Step 3: HAT from Hantzsch ester, closing to product; photocatalytic cycle summary.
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
    let c2 = vr2.a(2);
    b.atom(c2).radical_electrons = 1;
    // H–HE donor (one-electron HAT is stated by the reaction arrow; no two-electron curly arrow).
    let cpos = b.pos(c2);
    b.stamp(ChemStampKind::PlusSign, cpos.0 + 52.0, y3, 0.9);
    b.text(cpos.0 + 64.0, y3, "{#c8102e|H}–HE", 8.0, TextAlign::Left);
    let ax4 = 200.0;
    b.arrow(
        ArrowKind::Straight,
        (ax4, y3),
        (ax4 + 54.0, y3),
        Some("HAT"),
        Some("–HE^{•}"),
    );
    let fin = b.mol("[Xe]/C=C/c1ccccc1", ax4 + 110.0, y3, 0.0, true);
    b.relabel(fin.a(0), "S", Some("SF5"));
    b.color_atom(fin.a(0), BLUE);
    b.highlight_bond(fin.a(0), fin.a(1), BLUE);
    // Newly installed vinylic H drawn explicitly (red) on the former radical carbon.
    {
        let p = b.pos(fin.a(2));
        let q = b.pos(fin.a(1));
        let r = b.pos(fin.a(3));
        let (dx, dy) = ((p.0 - q.0) + (p.0 - r.0), (p.1 - q.1) + (p.1 - r.1));
        let l = dx.hypot(dy).max(1e-6);
        let h_id = AtomId(b.next_atom);
        b.next_atom += 1;
        let mut h = SceneAtom::new(h_id, "H", p.0 + dx / l * 12.0, p.1 + dy / l * 12.0);
        h.color = Some(RED.to_owned());
        b.g.atoms.push(h);
        let mut bond = SceneBond::new(
            BondId(b.next_bond),
            fin.a(2),
            h_id,
            chem_model::BondOrder::Single,
        );
        b.next_bond += 1;
        bond.color = Some(RED.to_owned());
        b.g.bonds.push(bond);
    }
    b.text(
        fin.cx() + 6.0,
        fin.min.1 - 24.0,
        "{#c8102e|new C–H}, *E*-selective",
        6.5,
        TextAlign::Center,
    );

    // Turnover: Ir(IV) + HE•  equilibrium-like regeneration note.
    let eq = b.arrow(
        ArrowKind::Equilibrium,
        (fin.max.0 + 14.0, y3),
        (fin.max.0 + 54.0, y3),
        Some("Ir^{IV} → Ir^{III}"),
        Some("HE^{•+}"),
    );
    eq.color = Some("#374151".to_owned());
    b.stamp(ChemStampKind::PhotoCatCycle, fin.max.0 + 76.0, y3, 0.9)
        .label = Some("Ir".to_owned());

    b.text(
        0.0,
        -276.0,
        "Original schematic summarizing M. Flügge *et al.* (H.-A. Wagenknecht), *JACS Au* **6**, 965–972 (2026), DOI 10.1021/jacsau.5c01407 (CC BY-NC-ND 4.0);\ncontext: S. B. Beil *et al.*, *JACS Au* **4**, 2746–2766 (2024), DOI 10.1021/jacsau.4c00527 (CC BY 4.0). Mechanistic details simplified.",
        5.6,
        TextAlign::Left,
    );
}

/// QC gallery of primitives not exercised by the three schemes (`--gallery OUT_DIR`).
fn primitive_gallery(b: &mut SchemeBuilder<'_>) {
    b.header(
        0.0,
        400.0,
        0.0,
        "**QC gallery**  arrows, stamps, Markush bond, radicals",
    );
    let y = -36.0;
    b.arrow(
        ArrowKind::Resonance,
        (10.0, y),
        (70.0, y),
        Some("resonance"),
        None,
    );
    b.arrow(
        ArrowKind::Retrosynthetic,
        (90.0, y),
        (150.0, y),
        Some("retrosynthesis"),
        None,
    );
    b.arrow(
        ArrowKind::Equilibrium,
        (170.0, y),
        (230.0, y),
        Some("*K*_{eq}"),
        None,
    );
    b.stamp(ChemStampKind::MinusSign, 255.0, y, 1.0);
    b.stamp(ChemStampKind::DeltaHeat, 280.0, y, 1.0);
    b.stamp(ChemStampKind::RadicalDot, 305.0, y, 1.0);
    b.stamp(ChemStampKind::PlusSign, 330.0, y, 1.0);
    b.stamp(ChemStampKind::LightbulbHv, 360.0, y, 1.0).label = Some("450 nm".to_owned());
    let yr = -95.0;
    let bz = b.mol("c1ccccc1", 70.0, yr, 0.0, false);
    let r_id = AtomId(b.next_atom);
    b.next_atom += 1;
    b.g.atoms
        .push(SceneAtom::new(r_id, "R", bz.min.0 - 26.0, yr + 18.0));
    b.g.ring_crossing_bonds.push(chem_model::RingCrossingBond {
        id: BondId(10_000),
        ring_atom_ids: bz.atoms.clone(),
        external_atom: r_id,
        order: chem_model::BondOrder::Single,
        color: Some(PURPLE.to_owned()),
    });
    b.bond(bz.a(2), bz.a(3)).dashed_highlight = true;
    let am = b.mol("C[N]C", 180.0, yr, 0.0, false);
    b.atom(am.a(1)).radical_electrons = 2;
    let ph = b.mol("[O]c1ccccc1", 300.0, yr, 0.0, false);
    let (o, c) = (b.pos(ph.a(0)), b.pos(ph.a(1)));
    let ang = (o.1 - c.1).atan2(o.0 - c.0).to_degrees();
    let oa = b.atom(ph.a(0));
    oa.radical_electrons = 1;
    oa.radical_lobe = Some(RadicalLobe {
        angle_deg: ang,
        color_hex: RED.to_owned(),
        show_electron: true,
    });
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let gallery = args.get(1).is_some_and(|a| a == "--gallery");
    let out_dir = args
        .get(if gallery { 2 } else { 1 })
        .map_or_else(|| PathBuf::from(DEFAULT_OUT_DIR), PathBuf::from);
    fs::create_dir_all(&out_dir).expect("create output dir");

    let root = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../..");
    let styles = load_styles_dir(&root.join("styles")).expect("load styles");
    let style = styles["acs_journal_14_4pt"].clone();
    let bridge = RdkitBridge::discover().expect("RDKit bridge (set BONDSMITH_RDKIT_LIB)");
    let mut fonts = FontRegistry::new();

    type Builder = fn(&mut SchemeBuilder<'_>);
    let all: [(&str, Builder); 4] = [
        (
            "scheme_natchem_2020_photoredox",
            scheme_photoredox_fluorination,
        ),
        ("scheme_natchem_2024_skeletal_edit", scheme_skeletal_edit),
        ("scheme_jacsau_radical_mechanism", scheme_radical_mechanism),
        ("qc_primitive_gallery", primitive_gallery),
    ];
    let schemes: Vec<(&str, Builder)> = if gallery {
        all[3..].to_vec()
    } else {
        all[..3].to_vec()
    };
    for (name, build) in schemes {
        let mut b = SchemeBuilder::new(&bridge, &style);
        build(&mut b);
        let scene = b.g;
        scene
            .validate()
            .unwrap_or_else(|e| panic!("{name}: invalid scene: {e}"));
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
        let png = render_png_600dpi(&display, &scene).expect("png");
        let pdf = render_pdf_1_4(&display, &scene).expect("pdf");
        assert!(pdf.starts_with(b"%PDF-1.4"));
        // Lossless SceneGraph round-trip through PNG iTXt, PDF metadata and SVG <metadata>,
        // plus exact 600-DPI pHYs.
        let canonical: SceneGraph =
            serde_json::from_str(&to_canonical_json_string(&scene).expect("json")).expect("parse");
        assert_eq!(
            read_png_phys_dpi(&png).expect("pHYs"),
            Some((DPI_600_PIXELS_PER_METER, DPI_600_PIXELS_PER_METER, 1)),
            "{name}: pHYs"
        );
        assert_eq!(
            extract_scene_from_png(&png).expect("png meta").as_ref(),
            Some(&canonical),
            "{name}: PNG iTXt"
        );
        assert_eq!(
            extract_scene_from_pdf(&pdf).expect("pdf meta").as_ref(),
            Some(&canonical),
            "{name}: PDF"
        );
        let svg = render_svg(&display, &scene, &SvgOptions::default()).expect("svg");
        assert_eq!(
            extract_scene_from_svg(&svg).expect("svg meta").as_ref(),
            Some(&canonical),
            "{name}: SVG"
        );
        let png_path = out_dir.join(format!("{name}.png"));
        let pdf_path = out_dir.join(format!("{name}.pdf"));
        fs::write(&png_path, &png).expect("write png");
        fs::write(&pdf_path, &pdf).expect("write pdf");
        println!(
            "{name}: {:.0}x{:.0} pt, {} bonds, {} arrows, {} backdrop polys, overlaps={} -> {} ({} KB), {} ({} KB)",
            display.bounds.width(),
            display.bounds.height(),
            scene.bonds.len(),
            scene.arrows.len(),
            display.backdrop_polygons.len(),
            display.count_bond_label_overlaps(),
            png_path.display(),
            png.len() / 1024,
            pdf_path.display(),
            pdf.len() / 1024,
        );
    }
}
