//! Built-in one-click publication scheme templates (original archetype drawings).
//!
//! Each template is an *original* BondSmith drawing of a common publication-scheme archetype built
//! from simple real molecules; none traces a published figure. The caption text box credits the
//! journal article that motivated the archetype (author, volume, pages, year and DOI verified
//! against Crossref metadata; the licence note states the article's licence where one applies).

use std::f64::consts::PI;

use chem_model::{
    ArrowId, ArrowKind, AtomBadge, AtomId, BondId, BondOrder, ChemStamp, ChemStampKind, Point2D,
    RadicalLobe, RichText, RingFill, RingFillId, SceneAtom, SceneBond, SceneGraph, SchemeArrow,
    SchemeShape, SchemeShapeKind, ShapeId, StampId, TextAlign, TextBox, TextBoxId,
};
use serde::Serialize;

use crate::draw_ops;
use crate::scheme_ops;

/// Public metadata for one template (mirrored in the Inspector menu).
#[derive(Clone, Debug, Serialize)]
pub struct SchemeTemplateInfo {
    pub id: &'static str,
    pub label: &'static str,
    pub citation: &'static str,
    pub doi: &'static str,
    /// Licence of the cited article (when open) plus the provenance of BondSmith's drawing.
    pub license_note: &'static str,
}

pub const TEMPLATES: [SchemeTemplateInfo; 3] = [
    SchemeTemplateInfo {
        id: "photoredox_ch",
        label: "Photoredox C–H",
        citation: "Li et al. (Ritter), Nat. Chem. 12, 56–62 (2020)",
        doi: "10.1038/s41557-019-0353-3",
        license_note: "Original schematic",
    },
    SchemeTemplateInfo {
        id: "skeletal_edit",
        label: "Skeletal Edit",
        citation: "Cheng et al. (Studer), Nat. Chem. 16, 741–748 (2024)",
        doi: "10.1038/s41557-023-01428-2",
        license_note: "CC BY 4.0 · Original schematic",
    },
    SchemeTemplateInfo {
        id: "radical_mech",
        label: "Radical Mech",
        citation: "Flügge et al. (Wagenknecht), JACS Au 6, 965–972 (2026)",
        doi: "10.1021/jacsau.5c01407",
        license_note: "CC BY-NC-ND 4.0 · Original schematic",
    },
];

#[must_use]
pub fn template_info(id: &str) -> Option<&'static SchemeTemplateInfo> {
    TEMPLATES.iter().find(|t| t.id == id)
}

/// Small scene-space (Y-up) drawing helper with fixed bond length `l`.
struct Pen {
    g: SceneGraph,
    l: f64,
}

impl Pen {
    fn atom(&mut self, el: &str, x: f64, y: f64) -> AtomId {
        let id = scheme_ops::next_atom_id(&self.g);
        self.g.atoms.push(SceneAtom::new(id, el, x, y));
        id
    }

    fn bond(&mut self, a: AtomId, b: AtomId, order: BondOrder) -> BondId {
        let id = scheme_ops::next_bond_id(&self.g);
        self.g.bonds.push(SceneBond::new(id, a, b, order));
        id
    }

    fn pos(&self, a: AtomId) -> Point2D {
        self.g
            .atom(a)
            .map_or(Point2D::new(0.0, 0.0), |x| x.position)
    }

    /// New atom one bond length from `from` at `deg` (scene angle, CCW from +x).
    fn branch(&mut self, from: AtomId, deg: f64, el: &str, order: BondOrder) -> AtomId {
        let p = self.pos(from);
        let r = deg * PI / 180.0;
        let id = self.atom(el, p.x + self.l * r.cos(), p.y + self.l * r.sin());
        self.bond(from, id, order);
        id
    }

    /// Pointy-top hexagon: vertex k at `90 - 60k` degrees (0 top, 1 upper-right, ... 5 upper-left).
    /// `kekule` puts double bonds on edges 0-1, 2-3, 4-5. `elements[k]` overrides the element.
    fn hexagon(&mut self, cx: f64, cy: f64, kekule: bool, elements: [&str; 6]) -> [AtomId; 6] {
        let mut ids = [AtomId(0); 6];
        for (k, id) in ids.iter_mut().enumerate() {
            let r = (90.0 - 60.0 * k as f64) * PI / 180.0;
            *id = self.atom(elements[k], cx + self.l * r.cos(), cy + self.l * r.sin());
        }
        for k in 0..6 {
            let order = if kekule && k % 2 == 0 {
                BondOrder::Double
            } else {
                BondOrder::Single
            };
            self.bond(ids[k], ids[(k + 1) % 6], order);
        }
        ids
    }

    fn color_bond(&mut self, a: AtomId, b: AtomId, hex: &str, bold: bool) {
        if let Some(bd) = self
            .g
            .bonds
            .iter_mut()
            .find(|x| (x.begin == a && x.end == b) || (x.begin == b && x.end == a))
        {
            bd.color = Some(hex.into());
            bd.bold = bold;
        }
    }

    fn color_atom(&mut self, a: AtomId, hex: &str) {
        if let Some(at) = self.g.atoms.iter_mut().find(|x| x.id == a) {
            at.color = Some(hex.into());
        }
    }

    fn ring_fill(&mut self, atoms: &[AtomId], hex: &str) {
        let id = RingFillId(self.g.ring_fills.len() as u64 + 1);
        self.g.ring_fills.push(RingFill {
            id,
            atom_ids: atoms.to_vec(),
            fill_hex: hex.into(),
            opacity: scheme_ops::RING_FILL_OPACITY,
        });
    }

    #[allow(clippy::too_many_arguments)]
    fn arrow(
        &mut self,
        kind: ArrowKind,
        start: (f64, f64),
        end: (f64, f64),
        above: Option<&str>,
        below: Option<&str>,
        fill: Option<&str>,
    ) -> ArrowId {
        let id = scheme_ops::next_arrow_id(&self.g);
        let (s, e) = (Point2D::new(start.0, start.1), Point2D::new(end.0, end.1));
        let control = matches!(
            kind,
            ArrowKind::CurvedMechanism | ArrowKind::CurvedByproduct | ArrowKind::CurvedFishhook
        )
        .then(|| scheme_ops::curved_control(s, e));
        self.g.arrows.push(SchemeArrow {
            id,
            kind,
            start: s,
            end: e,
            control,
            color: None,
            width_pt: None,
            fill_hex: fill.map(str::to_owned),
            above_label: above.map(RichText::from_markup),
            below_label: below.map(RichText::from_markup),
            above_offset_pt: 0.0,
            below_offset_pt: 0.0,
        });
        id
    }

    fn stamp(&mut self, kind: ChemStampKind, x: f64, y: f64, color: Option<&str>) {
        let id = StampId(self.g.stamps.len() as u64 + 1);
        self.g.stamps.push(ChemStamp {
            id,
            kind,
            pos: Point2D::new(x, y),
            scale: 1.0,
            color: color.map(str::to_owned),
            fill_hex: None,
            label: None,
        });
    }

    fn text(&mut self, x: f64, y: f64, markup: &str, size: f64) {
        let id = TextBoxId(self.g.text_boxes.len() as u64 + 1);
        self.g.text_boxes.push(TextBox {
            id,
            pos: Point2D::new(x, y),
            content: RichText::from_markup(markup),
            font_size_pt: size,
            align: TextAlign::Left,
            bg_fill_hex: None,
            padding_pt: 0.0,
        });
    }

    fn shape(&mut self, kind: SchemeShapeKind) {
        let id = ShapeId(self.g.shapes.len() as u64 + 1);
        self.g.shapes.push(SchemeShape { id, kind });
    }

    fn finish(mut self) -> Result<SceneGraph, String> {
        draw_ops::recompute_implicit_h(&mut self.g);
        self.g
            .validate()
            .map_err(|e| format!("template failed scene validation: {e}"))?;
        Ok(self.g)
    }
}

const C6: [&str; 6] = ["C"; 6];
const CRIMSON: &str = "#c81e32";
const COBALT: &str = "#2563eb";
const PURPLE: &str = "#7c3aed";
const TEAL: &str = "#0f766e";

fn citation_caption(info: &SchemeTemplateInfo, headline: &str) -> String {
    format!(
        "**{headline}** · after {} · DOI: {} ({})",
        info.citation, info.doi, info.license_note
    )
}

/// Anisole → 4-fluoroanisole under photoredox conditions (late-stage C–H → C–F archetype).
fn photoredox_ch(pen: &mut Pen, info: &SchemeTemplateInfo) {
    let l = pen.l;
    // Reactant: anisole
    let r = pen.hexagon(0.0, 0.0, true, C6);
    let o = pen.branch(r[5], 150.0, "O", BondOrder::Single);
    pen.branch(o, 90.0, "C", BondOrder::Single);
    let h = pen.branch(r[2], -30.0, "H", BondOrder::Single);
    pen.color_atom(h, COBALT);
    pen.color_bond(r[2], h, COBALT, false);

    // Arrow + photoredox stamps
    let (ax0, ax1) = (2.8 * l, 9.4 * l);
    let mid = 0.5 * (ax0 + ax1);
    pen.arrow(
        ArrowKind::Straight,
        (ax0, 0.0),
        (ax1, 0.0),
        None,
        Some("F^{–} source, MeCN"),
        None,
    );
    pen.stamp(
        ChemStampKind::PhotoCatCycle,
        mid - 0.6 * l,
        0.75 * l,
        Some(PURPLE),
    );
    pen.stamp(ChemStampKind::LightbulbHv, mid + 0.6 * l, 0.75 * l, None);

    // Product: 4-fluoroanisole with highlighted new C–F bond
    let px = 12.2 * l;
    let p = pen.hexagon(px, 0.0, true, C6);
    let po = pen.branch(p[5], 150.0, "O", BondOrder::Single);
    pen.branch(po, 90.0, "C", BondOrder::Single);
    let f = pen.branch(p[2], -30.0, "F", BondOrder::Single);
    pen.color_atom(f, CRIMSON);
    pen.color_bond(p[2], f, CRIMSON, true);

    pen.shape(SchemeShapeKind::CalloutBox {
        min: Point2D::new(px - 2.9 * l, -2.1 * l),
        max: Point2D::new(px + 2.5 * l, 2.6 * l),
        stroke_hex: COBALT.into(),
        fill_hex: None,
        stroke_width_pt: 0.75,
        corner_radius_pt: 4.0,
        top_badge: Some(RichText::from_markup("**This work**")),
    });
    pen.text(
        -2.6 * l,
        -3.4 * l,
        &citation_caption(info, "Photoredox C–H functionalization"),
        7.0,
    );
}

/// Pyridine → benzene C–N to C–C atom-pair swap (skeletal-editing archetype).
fn skeletal_edit(pen: &mut Pen, info: &SchemeTemplateInfo) {
    let l = pen.l;
    let py = pen.hexagon(0.0, 0.0, true, ["N", "C", "C", "C", "C", "C"]);
    pen.color_atom(py[0], COBALT);
    pen.color_bond(py[0], py[1], COBALT, true);
    pen.ring_fill(&py, "#dbeafe");
    let me = pen.branch(py[3], -90.0, "C", BondOrder::Single);
    let _ = me;

    pen.arrow(
        ArrowKind::BlockWide,
        (2.4 * l, 0.0),
        (5.8 * l, 0.0),
        Some("*atom-pair swap*"),
        Some("C–N → C–C"),
        Some("#dbeafe"),
    );

    let bx = 8.4 * l;
    let bz = pen.hexagon(bx, 0.0, true, C6);
    pen.color_bond(bz[0], bz[1], TEAL, true);
    pen.color_atom(bz[0], TEAL);
    pen.color_atom(bz[1], TEAL);
    pen.ring_fill(&bz, "#dcfce7");
    pen.branch(bz[3], -90.0, "C", BondOrder::Single);

    pen.shape(SchemeShapeKind::HeaderBar {
        min: Point2D::new(-2.2 * l, 2.2 * l),
        max: Point2D::new(bx + 2.2 * l, 3.2 * l),
        fill_hex: "#e5e7eb".into(),
        text: RichText::from_markup("**Skeletal editing** · pyridine → benzene"),
    });
    pen.text(
        -2.2 * l,
        -3.2 * l,
        &citation_caption(info, "Skeletal editing"),
        7.0,
    );
}

/// R–Br → R• (single-electron transfer) + methyl acrylate → radical adduct (radical-mechanism archetype).
fn radical_mech(pen: &mut Pen, info: &SchemeTemplateInfo) {
    let l = pen.l;
    let dx = l * (PI / 6.0).cos();
    let dy = 0.5 * l;
    let navy_r = AtomBadge {
        radius_pt: 0.42 * l,
        fill_hex: "#1e3a8a".into(),
        stroke_hex: None,
        label: Some("R".into()),
        label_color_hex: Some("#ffffff".into()),
    };

    // Alkyl bromide R–CH2–Br
    let r1 = pen.atom("C", 0.0, 0.0);
    let c1 = pen.atom("C", dx, dy);
    let br = pen.atom("Br", 2.0 * dx, 0.0);
    pen.bond(r1, c1, BondOrder::Single);
    pen.bond(c1, br, BondOrder::Single);
    pen.color_bond(c1, br, CRIMSON, false);
    if let Some(a) = pen.g.atoms.iter_mut().find(|a| a.id == r1) {
        a.badge = Some(navy_r.clone());
    }

    // SET arrow with photocatalyst cycle stamp and Br– byproduct curl
    let (a0, a1) = (2.0 * dx + 1.2 * l, 2.0 * dx + 4.2 * l);
    pen.arrow(
        ArrowKind::Straight,
        (a0, dy * 0.5),
        (a1, dy * 0.5),
        Some("SET"),
        None,
        None,
    );
    pen.stamp(
        ChemStampKind::PhotoCatCycle,
        0.5 * (a0 + a1),
        dy * 0.5 + 1.75 * l,
        Some(PURPLE),
    );
    let curl_end = (0.5 * (a0 + a1) + 1.2 * l, -1.4 * l);
    pen.arrow(
        ArrowKind::CurvedByproduct,
        (0.5 * (a0 + a1), dy * 0.5),
        curl_end,
        None,
        None,
        None,
    );
    pen.text(curl_end.0 + 0.35 * l, curl_end.1 - 0.35 * l, "Br^{–}", 9.0);

    // Alkyl radical R–CH2•
    let x0 = a1 + 1.0 * l;
    let r2 = pen.atom("C", x0, 0.0);
    let c2 = pen.atom("C", x0 + dx, dy);
    pen.bond(r2, c2, BondOrder::Single);
    if let Some(a) = pen.g.atoms.iter_mut().find(|a| a.id == r2) {
        a.badge = Some(navy_r.clone());
    }
    if let Some(a) = pen.g.atoms.iter_mut().find(|a| a.id == c2) {
        a.radical_electrons = 1;
        a.radical_lobe = Some(RadicalLobe {
            angle_deg: 90.0,
            color_hex: PURPLE.into(),
            show_electron: true,
        });
        a.color = Some(PURPLE.into());
    }

    pen.stamp(ChemStampKind::PlusSign, x0 + dx + 1.1 * l, dy * 0.5, None);

    // Methyl acrylate CH2=CH–C(=O)OMe
    let m0 = x0 + dx + 2.2 * l;
    let v1 = pen.atom("C", m0, 0.0);
    let v2 = pen.atom("C", m0 + dx, dy);
    pen.bond(v1, v2, BondOrder::Double);
    pen.color_bond(v1, v2, TEAL, true);
    let cc = pen.branch(v2, -30.0, "C", BondOrder::Single);
    pen.branch(cc, 30.0, "O", BondOrder::Double);
    let oe = pen.branch(cc, -90.0, "O", BondOrder::Single);
    pen.branch(oe, -30.0, "C", BondOrder::Single);

    pen.text(
        -0.6 * l,
        -3.4 * l,
        &format!(
            "**Radical mechanism · SET then Giese-type addition** · visual archetype after {} · DOI: {} ({})",
            info.citation, info.doi, info.license_note
        ),
        7.0,
    );
    pen.shape(SchemeShapeKind::HeaderBar {
        min: Point2D::new(-0.6 * l, 2.4 * l),
        max: Point2D::new(m0 + 3.6 * l, 3.4 * l),
        fill_hex: "#ede9fe".into(),
        text: RichText::from_markup("**Radical mechanism** · SET → radical addition"),
    });
}

/// Builds a fresh, validated template scene at bond length `bond_len_pt`.
pub fn build_template(id: &str, style_id: &str, bond_len_pt: f64) -> Result<SceneGraph, String> {
    let info = template_info(id).ok_or_else(|| format!("unknown scheme template `{id}`"))?;
    let mut pen = Pen {
        g: SceneGraph::new(style_id),
        l: bond_len_pt,
    };
    match id {
        "photoredox_ch" => photoredox_ch(&mut pen, info),
        "skeletal_edit" => skeletal_edit(&mut pen, info),
        "radical_mech" => radical_mech(&mut pen, info),
        _ => unreachable!("template_info validated the id"),
    }
    pen.finish()
}
