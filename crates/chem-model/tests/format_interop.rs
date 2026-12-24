//! Interoperability and adversarial tests for the chemical file formats: binary CDX, `CDXML`,
//! `MOL` V2000 / V3000, and `SDF`.
//!
//! Round trips are compared against an explicit *projection* of the source scene
//! ([`project_cdx`], [`project_cdxml`], [`project_mol`]). A projection spells out exactly what each
//! format (or its importer) does not carry, so any other difference fails the test.
//!
//! Reader and writer share an author, so round trips alone cannot catch a misread specification.
//! The `published_layout_*` tests therefore use hand-assembled bytes with values taken from the
//! published property tables.

use std::collections::BTreeMap;
use std::time::{Duration, Instant};

use chem_model::cdx::{MAX_CDX_BYTES, MAX_CDX_DEPTH, export_cdx, import_cdx};
use chem_model::chem_ext::{
    BracketKind, CoordinationBond, EnhancedStereoGroup, EnhancedStereoKind, PolymerBracket,
    PolymerConnectivity, RepeatPattern, ZeroOrderStyle,
};
use chem_model::export::{
    ExportError, SdfRecord, export_cdxml, export_mol_v2000, export_mol_v3000, export_sdf,
    scene_coordination_bonds, scene_enhanced_stereo, scene_polymer_brackets,
    set_scene_coordination_bonds, set_scene_enhanced_stereo, set_scene_polymer_brackets,
};
use chem_model::import::MAX_BRACKETS;
use chem_model::{
    ArrowId, ArrowKind, AtomId, BondId, BondOrder, BondStereo, DEFAULT_STYLE_ID, DoubleBondOffset,
    ImportError, Point2D, RichRun, RichText, RingCrossingBond, RingFill, RingFillId, SceneAtom,
    SceneBond, SceneError, SceneGraph, SchemeArrow, SuperatomGroup, SuperatomId,
    SuperatomSubgraph, TextAlign, TextBox, TextBoxId, TextScript, import_cdxml, import_mol,
    import_mol_v2000, import_mol_v3000, import_sdf,
};

/// Standard bond length; connection tables are rescaled to it on import.
const L: f64 = 14.4;
const COS30: f64 = 0.866_025_403_784_438_6;

// =================================================================================================
// Scene construction
// =================================================================================================

fn atom(id: u64, element: &str, x: f64, y: f64) -> SceneAtom {
    SceneAtom::new(AtomId(id), element, x, y)
}

fn bond(id: u64, begin: u64, end: u64, order: BondOrder) -> SceneBond {
    SceneBond::new(BondId(id), AtomId(begin), AtomId(end), order)
}

fn stereo(id: u64, begin: u64, end: u64, stereo: BondStereo) -> SceneBond {
    let mut b = bond(id, begin, end, BondOrder::Single);
    b.stereo = stereo;
    b
}

fn scene(atoms: Vec<SceneAtom>, bonds: Vec<SceneBond>) -> SceneGraph {
    let s = SceneGraph {
        atoms,
        bonds,
        ..SceneGraph::default()
    };
    s.validate().expect("fixture must be valid");
    s
}

/// Bromo-chloro-fluoro-ethane derivative with one bond of every stereo display. Drawn far from the
/// origin and without any symmetry, so a mirrored or shifted result cannot match.
fn chiral() -> SceneGraph {
    let (cx, cy) = (212.5, -87.25);
    let mut center = atom(1, "C", cx, cy);
    center.cip = Some("S".into());
    center.implicit_h = 0;
    let mut methine = atom(5, "C", cx + L * COS30, cy + L * 0.5);
    methine.cip = Some("r".into());
    methine.implicit_h = 1;
    let mut methyl = atom(6, "C", cx + L * COS30, cy + L * 1.5);
    methyl.implicit_h = 3;
    let mut hydroxyl = atom(7, "O", cx + 2.0 * L * COS30, cy);
    hydroxyl.implicit_h = 1;
    let mut s = scene(
        vec![
            center,
            atom(2, "F", cx - L * COS30, cy + L * 0.5),
            atom(3, "Cl", cx - L * 0.5, cy - L * COS30),
            atom(4, "Br", cx + L * 0.5, cy - L * COS30),
            methine,
            methyl,
            hydroxyl,
        ],
        vec![
            stereo(1, 1, 2, BondStereo::SolidWedge),
            stereo(2, 1, 3, BondStereo::HashedWedge),
            bond(3, 1, 4, BondOrder::Single),
            // Written "backwards": the wide end carries the lower atom id.
            stereo(4, 5, 1, BondStereo::HashedWedge),
            stereo(5, 5, 6, BondStereo::Wavy),
            stereo(6, 5, 7, BondStereo::SolidWedge),
        ],
    );
    s.bonds[0].color = Some("#C00000".into());
    s
}

/// Glycine zwitterion next to a sulfate dianion and a magnesium cation.
fn zwitterion() -> SceneGraph {
    let mut n = atom(1, "N", 0.0, 0.0);
    n.formal_charge = 1;
    n.implicit_h = 3;
    let mut ch2 = atom(2, "C", L * COS30, L * 0.5);
    ch2.implicit_h = 2;
    let mut o_minus = atom(5, "O", 3.0 * L * COS30, L * 0.5);
    o_minus.formal_charge = -1;
    let mut mg = atom(6, "Mg", 90.0, 3.0);
    mg.formal_charge = 2;
    let mut p = atom(7, "Fe", 120.0, 11.0);
    p.formal_charge = -4;
    scene(
        vec![
            n,
            ch2,
            atom(3, "C", 2.0 * L * COS30, 0.0),
            atom(4, "O", 2.0 * L * COS30, -L),
            o_minus,
            mg,
            p,
        ],
        vec![
            bond(1, 1, 2, BondOrder::Single),
            bond(2, 2, 3, BondOrder::Single),
            bond(3, 3, 4, BondOrder::Double),
            bond(4, 3, 5, BondOrder::Single),
        ],
    )
}

fn isotopes() -> SceneGraph {
    let mut c13 = atom(1, "C", 0.0, 0.0);
    c13.isotope = Some(13);
    let mut h2 = atom(3, "H", 0.0, L);
    h2.isotope = Some(2);
    let mut n15 = atom(5, "N", L, 0.0);
    n15.isotope = Some(15);
    n15.implicit_h = 2;
    scene(
        vec![
            c13,
            atom(2, "D", -L, 0.0),
            h2,
            atom(4, "T", 0.0, -L),
            n15,
            atom(6, "H", 40.0, 7.0),
        ],
        vec![
            bond(1, 1, 2, BondOrder::Single),
            stereo(2, 1, 3, BondStereo::SolidWedge),
            stereo(3, 1, 4, BondStereo::HashedWedge),
            bond(4, 1, 5, BondOrder::Single),
        ],
    )
}

fn radicals() -> SceneGraph {
    let mut methyl = atom(1, "C", 0.0, 0.0);
    methyl.radical_electrons = 1;
    methyl.implicit_h = 2;
    let mut aminium = atom(3, "N", 2.0 * L, 3.0);
    aminium.radical_electrons = 1;
    aminium.formal_charge = 1;
    let mut carbene = atom(4, "C", 60.0, 1.0);
    carbene.radical_electrons = 2;
    carbene.implicit_h = 2;
    scene(
        vec![methyl, atom(2, "C", L, 0.0), aminium, carbene],
        vec![bond(1, 1, 2, BondOrder::Single)],
    )
}

/// Benzene drawn with aromatic bonds, joined to a localized pyridine and an alkene / alkyne tail
/// covering every double-bond placement.
fn aromatic() -> SceneGraph {
    let mut atoms = Vec::new();
    let mut bonds = Vec::new();
    let ring = |cx: f64, cy: f64, i: u64| {
        let angle = (60.0 * i as f64 + 30.0).to_radians();
        (cx + L * angle.cos(), cy + L * angle.sin())
    };
    for i in 0..6 {
        let (x, y) = ring(0.0, 0.0, i);
        atoms.push(atom(i + 1, "C", x, y));
        bonds.push(bond(i + 1, i + 1, (i + 1) % 6 + 1, BondOrder::Aromatic));
    }
    let shift = 2.0 * L * COS30 + L;
    for i in 0..6 {
        let (x, y) = ring(shift, 9.0, i);
        atoms.push(atom(i + 7, if i == 2 { "N" } else { "C" }, x, y));
        let order = if i % 2 == 0 {
            BondOrder::Double
        } else {
            BondOrder::Single
        };
        bonds.push(bond(i + 7, i + 7, (i + 1) % 6 + 7, order));
    }
    bonds[6].double_bond_offset = DoubleBondOffset::Left;
    bonds[8].double_bond_offset = DoubleBondOffset::Right;
    bonds[10].double_bond_offset = DoubleBondOffset::Center;
    atoms[3].color = Some("#1F77B4".into());
    let base = atoms[0].position;
    atoms.push(atom(13, "C", base.x, base.y + L));
    atoms.push(atom(14, "C", base.x, base.y + 2.0 * L));
    atoms.push(atom(15, "C", base.x, base.y + 3.0 * L));
    atoms.push(atom(16, "N", base.x, base.y + 4.0 * L));
    bonds.push(bond(13, 1, 13, BondOrder::Single));
    let mut either = bond(14, 13, 14, BondOrder::Double);
    either.cip = Some("Z".into());
    either.stereo = BondStereo::Wavy;
    bonds.push(either);
    bonds.push(bond(15, 14, 15, BondOrder::Single));
    bonds.push(bond(16, 15, 16, BondOrder::Triple));
    scene(atoms, bonds)
}

fn arrow(id: u64, kind: ArrowKind, start: (f64, f64), end: (f64, f64)) -> SchemeArrow {
    SchemeArrow {
        id: ArrowId(id),
        kind,
        start: Point2D::new(start.0, start.1),
        end: Point2D::new(end.0, end.1),
        control: None,
        color: None,
        width_pt: None,
        fill_hex: None,
        above_label: None,
        below_label: None,
        above_offset_pt: 0.0,
        below_offset_pt: 0.0,
    }
}

fn text_box(id: u64, x: f64, y: f64, content: RichText, align: TextAlign) -> TextBox {
    TextBox {
        id: TextBoxId(id),
        pos: Point2D::new(x, y),
        content,
        font_size_pt: 9.5,
        align,
        bg_fill_hex: None,
        padding_pt: 0.0,
    }
}

/// Reaction scheme with every arrow kind, condition labels, and rich text. The atoms of the two
/// molecules are interleaved, so exporters have to regroup them.
fn scheme() -> SceneGraph {
    let mut s = scene(
        vec![
            atom(10, "C", -120.0, 5.0),
            atom(20, "C", 60.0, -3.0),
            atom(11, "O", -120.0 + L, 5.0),
            atom(21, "S", 60.0, -3.0 + L),
            atom(12, "N", -120.0, 5.0 - L),
            atom(22, "I", 60.0 + L, -3.0),
        ],
        vec![
            bond(1, 20, 21, BondOrder::Double),
            bond(2, 10, 11, BondOrder::Single),
            stereo(3, 22, 20, BondStereo::SolidWedge),
            stereo(4, 10, 12, BondStereo::HashedWedge),
        ],
    );
    let mut main = arrow(1, ArrowKind::Straight, (-80.0, 0.0), (30.0, 0.0));
    main.color = Some("#d62728".into());
    main.width_pt = Some(1.25);
    main.above_label = Some(RichText::from_markup("**Pd/C**, H_2 (1 atm)"));
    main.below_label = Some(RichText::from_markup("*i*-PrOH, 60 °C; >99% ee & <1% \"SM\""));
    main.above_offset_pt = 2.5;
    main.below_offset_pt = 1.0;
    let mut block = arrow(5, ArrowKind::BlockWide, (100.0, 40.0), (150.0, 40.0));
    block.fill_hex = Some("#ffeecc".into());
    let mut mechanism = arrow(6, ArrowKind::CurvedMechanism, (-100.0, 30.0), (-60.0, 42.0));
    mechanism.control = Some(Point2D::new(-85.0, 60.0));
    let mut fishhook = arrow(7, ArrowKind::CurvedFishhook, (10.0, -40.0), (40.0, -44.0));
    fishhook.control = Some(Point2D::new(22.0, -60.0));
    let mut byproduct = arrow(8, ArrowKind::CurvedByproduct, (-40.0, 0.0), (0.0, -30.0));
    byproduct.above_label = Some(RichText::plain("H\u{2082}O"));
    s.arrows = vec![
        main,
        arrow(2, ArrowKind::Equilibrium, (100.0, 0.0), (150.0, 0.0)),
        arrow(3, ArrowKind::Resonance, (100.0, 20.0), (150.0, 24.0)),
        arrow(4, ArrowKind::Retrosynthetic, (0.0, -80.0), (0.0, -130.0)),
        block,
        mechanism,
        fishhook,
        byproduct,
        // No control point: the layout engine supplies the default bulge.
        arrow(9, ArrowKind::CurvedMechanism, (-100.0, -60.0), (-60.0, -60.0)),
    ];
    let mut colored = RichRun::plain("µ-wave → 产物");
    colored.color = Some("#2CA02C".into());
    colored.bold = true;
    let mut exponent = RichRun::plain("−1");
    exponent.script = TextScript::Super;
    exponent.italic = true;
    let mut boxed = text_box(
        3,
        80.0,
        -90.0,
        RichText::plain("line one\nline two"),
        TextAlign::Right,
    );
    boxed.bg_fill_hex = Some("#EEEEEE".into());
    boxed.padding_pt = 3.5;
    s.text_boxes = vec![
        text_box(
            1,
            -20.0,
            70.0,
            RichText {
                runs: vec![colored, RichRun::plain(" 12 s"), exponent],
            },
            TextAlign::Center,
        ),
        text_box(2, -115.0, -40.0, RichText::plain("1a"), TextAlign::Left),
        boxed,
    ];
    s.validate().unwrap();
    s
}

/// Superatom whose first atom sits at the attachment point.
fn superatom(
    id: u64,
    attachment: u64,
    formula: &str,
    atoms: Vec<SceneAtom>,
    bonds: Vec<SceneBond>,
) -> SuperatomGroup {
    SuperatomGroup {
        id: SuperatomId(id),
        attachment_atom: AtomId(attachment),
        display_formula: formula.into(),
        collapsed: true,
        auto_rtl: true,
        internal_subgraph: SuperatomSubgraph {
            internal_attachment_atom: atoms[0].id,
            atoms,
            bonds,
        },
    }
}

/// Ring-free core carrying a collapsed ester, an expanded nitro group, and the abbreviations
/// `Ar`, `R`, and a free-text protecting group.
fn superatoms() -> SceneGraph {
    let mut pg = atom(6, "*", 0.0, 2.0 * L);
    pg.label_override = Some("PG".into());
    let mut s = scene(
        vec![
            atom(1, "C", 0.0, 0.0),
            atom(2, "*", L, 0.0),
            atom(3, "*", -L, 0.0),
            atom(4, "Ar", 0.0, -L),
            atom(5, "N", 0.0, L),
            pg,
            atom(7, "R", L, L),
        ],
        vec![
            stereo(1, 1, 2, BondStereo::SolidWedge),
            bond(2, 1, 3, BondOrder::Single),
            stereo(3, 1, 4, BondStereo::HashedWedge),
            bond(4, 1, 5, BondOrder::Single),
            bond(5, 5, 6, BondOrder::Single),
            bond(6, 5, 7, BondOrder::Single),
        ],
    );
    s.superatoms.push(superatom(
        1,
        2,
        "CO2Me",
        vec![
            atom(1, "C", 0.0, 0.0),
            atom(2, "O", L * 0.5, L * COS30),
            atom(3, "O", L * 0.5, -L * COS30),
            atom(4, "C", L * 1.5, -L * COS30),
        ],
        vec![
            bond(1, 1, 2, BondOrder::Double),
            bond(2, 1, 3, BondOrder::Single),
            bond(3, 3, 4, BondOrder::Single),
        ],
    ));
    let mut n = atom(1, "N", 0.0, 0.0);
    n.formal_charge = 1;
    let mut o = atom(3, "O", -L * 0.5, -L * COS30);
    o.formal_charge = -1;
    let mut nitro = superatom(
        2,
        3,
        "NO2",
        vec![n, atom(2, "O", -L * 0.5, L * COS30), o],
        vec![
            bond(1, 1, 2, BondOrder::Double),
            bond(2, 1, 3, BondOrder::Single),
        ],
    );
    nitro.collapsed = false;
    nitro.auto_rtl = false;
    s.superatoms.push(nitro);
    s.validate().unwrap();
    s
}

fn fixtures() -> Vec<(&'static str, SceneGraph)> {
    vec![
        ("chiral", chiral()),
        ("zwitterion", zwitterion()),
        ("isotopes", isotopes()),
        ("radicals", radicals()),
        ("aromatic", aromatic()),
        ("scheme", scheme()),
        ("superatoms", superatoms()),
    ]
}

// =================================================================================================
// Projections: what each format does not carry
// =================================================================================================

const ELEMENT_PLACEHOLDERS: [&str; 2] = ["*", "R"];

fn normalized_color(color: Option<&str>) -> Option<String> {
    color
        .map(str::to_ascii_lowercase)
        .filter(|c| c != "#000000")
}

fn is_placeholder(a: &SceneAtom, bonded: bool) -> bool {
    ELEMENT_PLACEHOLDERS.contains(&a.element.as_str()) || (a.element == "Ar" && bonded)
}

fn is_bonded(s: &SceneGraph, id: AtomId) -> bool {
    s.bonds.iter().any(|b| b.begin == id || b.end == id)
}

/// Both interchange formats store one total hydrogen count and no decorations.
fn project_atom_common(a: &mut SceneAtom, placeholder: bool) {
    a.implicit_h = if placeholder {
        0
    } else {
        a.implicit_h + a.explicit_h
    };
    a.explicit_h = 0;
    a.atom_number = None;
    a.radical_lobe = None;
    a.badge = None;
}

/// One display slot per bond: the `bold` / `dashed_highlight` flags become the stereo display.
fn project_bond_common(b: &mut SceneBond) {
    b.stereo = match b.stereo {
        BondStereo::None if b.bold => BondStereo::Bold,
        BondStereo::None if b.dashed_highlight => BondStereo::Dashed,
        other => other,
    };
    b.bold = false;
    b.dashed_highlight = false;
}

/// Everything survives the binary format except decorations.
fn project_cdx(source: &SceneGraph) -> SceneGraph {
    let mut s = source.clone();
    for i in 0..s.atoms.len() {
        let placeholder = is_placeholder(&s.atoms[i], is_bonded(source, s.atoms[i].id));
        let a = &mut s.atoms[i];
        project_atom_common(a, placeholder);
        a.color = normalized_color(a.color.as_deref());
    }
    for b in &mut s.bonds {
        project_bond_common(b);
        b.color = normalized_color(b.color.as_deref());
    }
    for arrow in &mut s.arrows {
        arrow.color = normalized_color(arrow.color.as_deref());
    }
    let labels = s
        .arrows
        .iter_mut()
        .flat_map(|a| [a.above_label.as_mut(), a.below_label.as_mut()])
        .flatten();
    for text in labels.chain(s.text_boxes.iter_mut().map(|t| &mut t.content)) {
        for run in &mut text.runs {
            run.color = normalized_color(run.color.as_deref());
        }
    }
    for rf in &mut s.ring_fills {
        rf.fill_hex = rf.fill_hex.to_ascii_lowercase();
    }
    s
}

/// `CDXML` preserves colors, CIP labels, double-bond placement, extended bond styles, curved
/// arrows, arrow conditions, polymer brackets, and ring fills. Only placeholder node typing,
/// superatom presentation flags, D/T shorthand normalization, and text-box backgrounds differ
/// from binary CDX.
fn project_cdxml(source: &SceneGraph) -> SceneGraph {
    let mut s = project_cdx(source);
    for i in 0..s.atoms.len() {
        let bonded = is_bonded(source, s.atoms[i].id);
        let formula = s
            .superatoms
            .iter()
            .find(|g| g.attachment_atom == s.atoms[i].id)
            .map(|g| g.display_formula.clone());
        let a = &mut s.atoms[i];
        if is_placeholder(a, bonded) {
            let symbol = std::mem::replace(&mut a.element, "*".into());
            a.label_override = formula.or(a.label_override.take()).or(Some(symbol));
        }
        // Deuterium and tritium export `<t>D</t>`/`<t>T</t>` and round-trip as explicit `D`/`T`.
        if a.element == "H" {
            match a.isotope {
                Some(2) => {
                    a.element = "D".into();
                    a.isotope = None;
                }
                Some(3) => {
                    a.element = "T".into();
                    a.isotope = None;
                }
                _ => {}
            }
        }
    }
    for g in &mut s.superatoms {
        g.collapsed = true;
        g.auto_rtl = true;
        for a in &mut g.internal_subgraph.atoms {
            a.label_override = None;
        }
    }
    for tb in &mut s.text_boxes {
        tb.bg_fill_hex = None;
        tb.padding_pt = 0.0;
    }
    s
}

/// Connection tables hold the bare molecular graph: superatoms are expanded, and hydrogen counts,
/// labels, colors, arrows, and text have no field.
fn project_mol(source: &SceneGraph) -> SceneGraph {
    let mut s = SceneGraph::new(DEFAULT_STYLE_ID);
    let mut next = source.atoms.iter().map(|a| a.id.0).max().unwrap_or(0) + 1;
    s.bonds.clone_from(&source.bonds);
    for a in &source.atoms {
        let Some(group) = source.superatoms.iter().find(|g| g.attachment_atom == a.id) else {
            let mut a = a.clone();
            if a.element == "Ar" && is_bonded(source, a.id) {
                a.element = "*".into();
            }
            s.atoms.push(a);
            continue;
        };
        let sub = &group.internal_subgraph;
        let origin = sub
            .atoms
            .iter()
            .find(|i| i.id == sub.internal_attachment_atom)
            .unwrap()
            .position;
        let mut ids = BTreeMap::new();
        for inner in &sub.atoms {
            let id = if inner.id == sub.internal_attachment_atom {
                a.id
            } else {
                next += 1;
                AtomId(next - 1)
            };
            ids.insert(inner.id, id);
            let mut expanded = inner.clone();
            expanded.id = id;
            expanded.position = Point2D::new(
                a.position.x + inner.position.x - origin.x,
                a.position.y + inner.position.y - origin.y,
            );
            s.atoms.push(expanded);
        }
        for inner in &sub.bonds {
            let mut b = inner.clone();
            (b.begin, b.end) = (ids[&b.begin], ids[&b.end]);
            s.bonds.push(b);
        }
    }
    for a in &mut s.atoms {
        let mut bare = SceneAtom::new(a.id, a.element.clone(), a.position.x, a.position.y);
        bare.isotope = a.isotope;
        bare.formal_charge = a.formal_charge;
        bare.radical_electrons = a.radical_electrons;
        *a = bare;
    }
    for (i, b) in s.bonds.iter_mut().enumerate() {
        let mut bare = SceneBond::new(BondId(i as u64 + 1), b.begin, b.end, b.order);
        bare.stereo = match (b.order, b.stereo) {
            (
                BondOrder::Single,
                kept @ (BondStereo::SolidWedge | BondStereo::HashedWedge | BondStereo::Wavy),
            ) => kept,
            (BondOrder::Double, BondStereo::Wavy) => BondStereo::Wavy,
            _ => BondStereo::None,
        };
        *b = bare;
    }
    s
}

// =================================================================================================
// Comparison
// =================================================================================================

fn close(a: Point2D, b: Point2D, tol: f64) -> bool {
    (a.x - b.x).abs() <= tol && (a.y - b.y).abs() <= tol
}

fn centroid(atoms: &[SceneAtom]) -> Point2D {
    let n = atoms.len().max(1) as f64;
    let (x, y) = atoms
        .iter()
        .fold((0.0, 0.0), |(x, y), a| (x + a.position.x, y + a.position.y));
    Point2D::new(x / n, y / n)
}

/// Matches atoms by position (exporters regroup and renumber them) and compares every field.
/// `shift` maps expected coordinates onto actual ones.
fn assert_graph(
    ctx: &str,
    expected: (&[SceneAtom], &[SceneBond]),
    actual: (&[SceneAtom], &[SceneBond]),
    shift: Point2D,
    tol: f64,
) -> BTreeMap<AtomId, AtomId> {
    assert_eq!(expected.0.len(), actual.0.len(), "{ctx}: atom count");
    assert_eq!(expected.1.len(), actual.1.len(), "{ctx}: bond count");
    let mut ids = BTreeMap::new();
    for want in expected.0 {
        let p = Point2D::new(want.position.x + shift.x, want.position.y + shift.y);
        let hits: Vec<_> = actual
            .0
            .iter()
            .filter(|a| close(a.position, p, tol))
            .collect();
        assert_eq!(hits.len(), 1, "{ctx}: atoms found at {p:?} for {want:?}");
        ids.insert(want.id, hits[0].id);
        let mut want = want.clone();
        want.id = hits[0].id;
        want.position = hits[0].position;
        assert_eq!(&want, hits[0], "{ctx}: atom");
    }
    for want in expected.1 {
        let (begin, end) = (ids[&want.begin], ids[&want.end]);
        // Bond direction is part of the comparison: it carries the narrow end of a wedge.
        let got = actual
            .1
            .iter()
            .find(|b| (b.begin, b.end) == (begin, end))
            .unwrap_or_else(|| panic!("{ctx}: missing directed bond {want:?}"));
        let mut want = want.clone();
        (want.id, want.begin, want.end) = (got.id, begin, end);
        assert_eq!(&want, got, "{ctx}: bond");
    }
    ids
}

fn assert_scene(ctx: &str, expected: &SceneGraph, actual: &SceneGraph, absolute: bool, tol: f64) {
    actual.validate().unwrap_or_else(|e| panic!("{ctx}: {e}"));
    let shift = if absolute {
        Point2D::default()
    } else {
        let (e, a) = (centroid(&expected.atoms), centroid(&actual.atoms));
        Point2D::new(a.x - e.x, a.y - e.y)
    };
    let moved = |p: Point2D| Point2D::new(p.x + shift.x, p.y + shift.y);
    let ids = assert_graph(
        ctx,
        (&expected.atoms, &expected.bonds),
        (&actual.atoms, &actual.bonds),
        shift,
        tol,
    );

    assert_eq!(expected.superatoms.len(), actual.superatoms.len(), "{ctx}");
    for want in &expected.superatoms {
        let got = actual
            .superatoms
            .iter()
            .find(|g| g.attachment_atom == ids[&want.attachment_atom])
            .unwrap_or_else(|| panic!("{ctx}: lost superatom {}", want.display_formula));
        assert_eq!(want.display_formula, got.display_formula, "{ctx}");
        assert_eq!(
            (want.collapsed, want.auto_rtl),
            (got.collapsed, got.auto_rtl),
            "{ctx}"
        );
        let (w, g) = (&want.internal_subgraph, &got.internal_subgraph);
        // Interiors are positioned relative to their attachment atom.
        let anchor = |s: &SuperatomSubgraph| {
            s.atoms
                .iter()
                .find(|a| a.id == s.internal_attachment_atom)
                .unwrap()
                .position
        };
        let (wa, ga) = (anchor(w), anchor(g));
        let inner = assert_graph(
            &format!("{ctx}/{}", want.display_formula),
            (&w.atoms, &w.bonds),
            (&g.atoms, &g.bonds),
            Point2D::new(ga.x - wa.x, ga.y - wa.y),
            tol,
        );
        assert_eq!(inner[&w.internal_attachment_atom], g.internal_attachment_atom);
    }

    assert_eq!(expected.arrows.len(), actual.arrows.len(), "{ctx}: arrows");
    for (want, got) in expected.arrows.iter().zip(&actual.arrows) {
        assert!(close(moved(want.start), got.start, tol), "{ctx}: {want:?} {got:?}");
        assert!(close(moved(want.end), got.end, tol), "{ctx}: {want:?} {got:?}");
        match (want.control, got.control) {
            (None, None) => {}
            (Some(w), Some(g)) if close(moved(w), g, 10.0 * tol) => {}
            other => panic!("{ctx}: arrow control {other:?}"),
        }
        match (want.width_pt, got.width_pt) {
            (None, None) => {}
            (Some(w), Some(g)) if (w - g).abs() <= tol => {}
            other => panic!("{ctx}: arrow width {other:?}"),
        }
        let mut want = want.clone();
        (want.id, want.start, want.end) = (got.id, got.start, got.end);
        (want.control, want.width_pt) = (got.control, got.width_pt);
        assert_eq!(&want, got, "{ctx}: arrow");
    }

    assert_eq!(expected.text_boxes.len(), actual.text_boxes.len(), "{ctx}: text");
    for (want, got) in expected.text_boxes.iter().zip(&actual.text_boxes) {
        let mut want = want.clone();
        if want.pos.x.is_nan() {
            want.align = got.align;
        } else {
            assert!(close(moved(want.pos), got.pos, tol), "{ctx}: {want:?} {got:?}");
        }
        (want.id, want.pos) = (got.id, got.pos);
        assert_eq!(&want, got, "{ctx}: text box");
    }

    assert_eq!(
        expected.ring_fills.len(),
        actual.ring_fills.len(),
        "{ctx}: ring fills"
    );
    for (want, got) in expected.ring_fills.iter().zip(&actual.ring_fills) {
        let mapped_atoms: Vec<AtomId> = want.atom_ids.iter().map(|aid| ids[aid]).collect();
        assert_eq!(mapped_atoms, got.atom_ids, "{ctx}: ring fill atoms");
        assert_eq!(
            want.fill_hex.to_ascii_lowercase(),
            got.fill_hex.to_ascii_lowercase(),
            "{ctx}: ring fill color"
        );
        assert!(
            (want.opacity - got.opacity).abs() <= 1e-3,
            "{ctx}: ring fill opacity {} vs {}",
            want.opacity,
            got.opacity
        );
    }
}

/// Coordinates are exact to 1/65536 pt in the binary format.
const CDX_TOL: f64 = 1.0 / 65_536.0;
const CDXML_TOL: f64 = 1e-3;
/// Four decimals of an ångström, then rescaled by the importer's median bond length.
const MOL_TOL: f64 = 0.02;

fn check_all_formats(name: &str, s: &SceneGraph) {
    let cdx = import_cdx(&export_cdx(s).unwrap()).unwrap();
    assert_scene(&format!("{name}.cdx"), &project_cdx(s), &cdx, true, CDX_TOL);

    let cdxml = import_cdxml(&export_cdxml(s).unwrap()).unwrap();
    assert_scene(&format!("{name}.cdxml"), &project_cdxml(s), &cdxml, false, CDXML_TOL);

    let expected = project_mol(s);
    let v2000 = export_mol_v2000(s).unwrap();
    let v3000 = export_mol_v3000(s).unwrap();
    let sdf = export_sdf(&[(s, name, &[])]).unwrap();
    let records = import_sdf(&sdf).unwrap();
    assert_eq!(records.len(), 1);
    assert_eq!(records[0].0, name);
    for (kind, got) in [
        ("v2000.mol", import_mol_v2000(&v2000).unwrap()),
        ("v3000.mol", import_mol_v3000(&v3000).unwrap()),
        ("auto v2000", import_mol(&v2000).unwrap()),
        ("auto v3000", import_mol(&v3000).unwrap()),
        ("sdf", records[0].1.clone()),
    ] {
        assert_scene(&format!("{name}.{kind}"), &expected, &got, false, MOL_TOL);
    }
}

// =================================================================================================
// Round trips
// =================================================================================================

#[test]
fn every_fixture_round_trips_through_every_format() {
    for (name, s) in fixtures() {
        check_all_formats(name, &s);
    }
}

#[test]
fn second_generation_exports_are_stable() {
    for (name, s) in fixtures() {
        let once = import_cdx(&export_cdx(&s).unwrap()).unwrap();
        let twice = import_cdx(&export_cdx(&once).unwrap()).unwrap();
        assert_scene(name, &once, &twice, true, 2.0 * CDX_TOL);
        let mol = import_mol_v2000(&export_mol_v2000(&once).unwrap()).unwrap();
        assert_scene(name, &project_mol(&s), &mol, false, MOL_TOL);
    }
}

#[test]
fn empty_and_single_atom_scenes_round_trip() {
    let empty = SceneGraph::default();
    assert_eq!(import_cdx(&export_cdx(&empty).unwrap()).unwrap(), empty);
    assert_eq!(import_cdxml(&export_cdxml(&empty).unwrap()).unwrap(), empty);
    assert_eq!(import_mol_v2000(&export_mol_v2000(&empty).unwrap()).unwrap(), empty);
    assert_eq!(import_mol_v3000(&export_mol_v3000(&empty).unwrap()).unwrap(), empty);

    let argon = scene(vec![atom(1, "Ar", 3.0, 4.0)], vec![]);
    check_all_formats("argon", &argon);
    assert_eq!(import_cdx(&export_cdx(&argon).unwrap()).unwrap().atoms[0].element, "Ar");
}

#[test]
fn text_only_scene_round_trips() {
    let mut s = SceneGraph::default();
    s.text_boxes.push(text_box(
        1,
        5.0,
        6.0,
        RichText::plain("  padded & <tagged>  "),
        TextAlign::Left,
    ));
    let cdx = import_cdx(&export_cdx(&s).unwrap()).unwrap();
    assert_eq!(cdx.text_boxes, s.text_boxes);
    let cdxml = import_cdxml(&export_cdxml(&s).unwrap()).unwrap();
    assert_eq!(cdxml.text_boxes[0].content, s.text_boxes[0].content);
}

#[test]
fn scene_at_the_coordinate_limits_round_trips() {
    let s = scene(
        vec![atom(1, "C", 0.0, -25_000.0), atom(2, "O", 25_000.0, 0.0)],
        vec![bond(1, 1, 2, BondOrder::Single)],
    );
    let back = import_cdx(&export_cdx(&s).unwrap()).unwrap();
    assert_scene("limits", &s, &back, true, CDX_TOL);
}

/// `Ac`, `Pr`, and `N` are group labels on a carbon here, not actinium, praseodymium, or nitrogen.
#[test]
fn labels_on_carbon_never_turn_into_another_element() {
    for label in ["Ac", "Pr", "N", "D", "R", "*", "CO2H", "Et"] {
        let mut labelled = atom(2, "C", L, 0.0);
        labelled.label_override = Some(label.into());
        let s = scene(
            vec![atom(1, "O", 0.0, 0.0), labelled],
            vec![bond(1, 1, 2, BondOrder::Single)],
        );
        for (format, back) in [
            ("cdx", import_cdx(&export_cdx(&s).unwrap()).unwrap()),
            ("cdxml", import_cdxml(&export_cdxml(&s).unwrap()).unwrap()),
        ] {
            assert_eq!(back.atoms[1].element, "C", "{format} {label}");
            assert_eq!(back.atoms[1].label_override.as_deref(), Some(label), "{format}");
        }
    }
}

#[test]
fn charged_labels_keep_one_charge_and_gain_no_sign() {
    for (label, charge, kept) in [
        ("CO2", -1, Some("CO2")),
        ("SO4", -2, Some("SO4")),
        ("NMe3", 1, Some("NMe3")),
        // The renderer derives this label from the element, hydrogens, and charge.
        ("NH3", 1, None),
    ] {
        let mut a = atom(1, if label.starts_with('N') { "N" } else { "C" }, 0.0, 0.0);
        if label == "SO4" {
            a.element = "S".into();
        }
        if label == "NH3" {
            a.implicit_h = 3;
        }
        a.formal_charge = charge;
        a.label_override = Some(label.into());
        let s = scene(vec![a.clone()], vec![]);
        for back in [
            import_cdx(&export_cdx(&s).unwrap()).unwrap(),
            import_cdxml(&export_cdxml(&s).unwrap()).unwrap(),
        ] {
            let got = &back.atoms[0];
            assert_eq!(got.formal_charge, charge, "{label}");
            assert_eq!(got.label_override.as_deref(), kept, "{label}");
            assert_eq!(got.element, a.element, "{label}");
            assert_eq!(got.implicit_h, a.implicit_h, "{label}");
        }
    }
}

#[test]
fn bond_display_flags_survive_in_the_drawing_formats() {
    let mut bold = bond(1, 1, 2, BondOrder::Single);
    bold.bold = true;
    let mut dashed = bond(2, 2, 3, BondOrder::Single);
    dashed.dashed_highlight = true;
    let quadruple = bond(3, 3, 4, BondOrder::Quadruple);
    let undercut = stereo(4, 4, 5, BondStereo::FrontUndercut);
    let atoms = (0..5u64).map(|i| atom(i + 1, "Re", L * i as f64, 0.0)).collect();
    let s = scene(atoms, vec![bold, dashed, quadruple, undercut]);
    let cdx = import_cdx(&export_cdx(&s).unwrap()).unwrap();
    assert_scene("cdx", &project_cdx(&s), &cdx, true, CDX_TOL);
    let cdxml = import_cdxml(&export_cdxml(&s).unwrap()).unwrap();
    assert_scene("cdxml", &project_cdxml(&s), &cdxml, false, CDXML_TOL);
    assert_eq!(cdx.bonds[0].stereo, BondStereo::Bold);
    assert_eq!(cdx.bonds[1].stereo, BondStereo::Dashed);
    assert_eq!(cdx.bonds[3].stereo, BondStereo::FrontUndercut);
    assert_eq!(cdxml.bonds[0].stereo, BondStereo::Bold);
    assert_eq!(cdxml.bonds[1].stereo, BondStereo::Dashed);
    assert_eq!(cdxml.bonds[3].stereo, BondStereo::FrontUndercut);
}

#[test]
fn superatom_charge_and_radical_reach_the_connection_table() {
    let mut s = scene(
        vec![atom(1, "C", 0.0, 0.0), atom(2, "*", L, 0.0)],
        vec![bond(1, 1, 2, BondOrder::Single)],
    );
    s.atoms[1].formal_charge = -1;
    s.atoms[1].radical_electrons = 1;
    s.superatoms.push(superatom(
        1,
        2,
        "OMe",
        vec![atom(1, "O", 0.0, 0.0), atom(2, "C", L, 0.0)],
        vec![bond(1, 1, 2, BondOrder::Single)],
    ));
    for back in [
        import_mol_v2000(&export_mol_v2000(&s).unwrap()).unwrap(),
        import_mol_v3000(&export_mol_v3000(&s).unwrap()).unwrap(),
    ] {
        let oxygen = back.atoms.iter().find(|a| a.element == "O").unwrap();
        assert_eq!((oxygen.formal_charge, oxygen.radical_electrons), (-1, 1));
        assert_eq!(back.atoms.len(), 3);
    }
}

/// With several outer bonds, readers need explicit orderings to pair each bond with a connection
/// point; without them other programs discard the group.
#[test]
fn divalent_superatoms_declare_their_connection_order() {
    let mut s = scene(
        vec![
            atom(1, "C", 0.0, 0.0),
            atom(2, "*", L, 0.0),
            atom(3, "C", 2.0 * L, 0.0),
        ],
        vec![
            bond(1, 1, 2, BondOrder::Single),
            bond(2, 2, 3, BondOrder::Single),
        ],
    );
    s.superatoms.push(superatom(
        1,
        2,
        "NMe",
        vec![atom(1, "N", 0.0, 0.0), atom(2, "C", 0.0, L)],
        vec![bond(1, 1, 2, BondOrder::Single)],
    ));
    check_all_formats("divalent", &s);

    let xml = export_cdxml(&s).unwrap();
    let attr = |element: &str, key: &str| -> Vec<String> {
        xml.split('<')
            .filter(|e| e.starts_with(element))
            .filter_map(|e| e.split(&format!(" {key}=\"")).nth(1))
            .map(|v| v.split('"').next().unwrap().to_owned())
            .collect()
    };
    let ordering = attr("n ", "BondOrdering");
    let connection = attr("fragment ", "ConnectionOrder");
    assert_eq!((ordering.len(), connection.len()), (1, 1), "{xml}");
    let bond_ids = attr("b ", "id");
    let node_ids = attr("n ", "id");
    assert_eq!(ordering[0].split(' ').count(), 2);
    assert!(ordering[0].split(' ').all(|id| bond_ids.iter().any(|b| b == id)));
    assert!(connection[0].split(' ').all(|id| node_ids.iter().any(|n| n == id)));

    let bytes = export_cdx(&s).unwrap();
    // Two 32-bit ids each: tag, length 8.
    assert!(contains(&bytes, &[0x31, 0x04, 8, 0]), "BondOrdering");
    assert!(contains(&bytes, &[0x05, 0x05, 8, 0]), "ConnectionOrder");
}

/// A linker such as `OCH2` attaches through two different atoms, but a superatom has a single
/// attachment. It must stay an opaque label instead of becoming a wrongly connected molecule.
#[test]
fn linkers_with_two_attachment_atoms_stay_opaque_labels() {
    let external = |id, x| node(id, x, 0, &[prop(0x0400, &[12, 0])]);
    let group = |second_attachment: u32| {
        let inner = object(
            0x8003,
            20,
            &[
                node(21, 14, 0, &[prop(0x0402, &[8, 0])]),
                node(22, 28, 0, &[]),
                external(23, 0),
                external(24, 42),
                link(25, 21, 22, &[]),
                link(26, 21, 23, &[]),
                link(27, second_attachment, 24, &[]),
            ],
        );
        let label = object(0x8006, 28, &[prop(0x0700, b"\0\0OCH2")]);
        import_cdx(&fragment(&[
            node(1, 0, 0, &[]),
            node(2, 14, 0, &[prop(0x0400, &[5, 0]), inner, label]),
            node(3, 28, 0, &[prop(0x0402, &[7, 0])]),
            link(4, 1, 2, &[]),
            link(5, 2, 3, &[]),
        ]))
        .unwrap()
    };
    let linker = group(22);
    assert!(linker.superatoms.is_empty());
    assert_eq!(linker.atoms[1].element, "*");
    assert_eq!(linker.atoms[1].label_override.as_deref(), Some("OCH2"));
    let mol = import_mol_v2000(&export_mol_v2000(&linker).unwrap()).unwrap();
    let elements: Vec<&str> = mol.atoms.iter().map(|a| a.element.as_str()).collect();
    assert_eq!(elements, ["C", "*", "N"]);
    assert_scene("linker", &linker, &import_cdx(&export_cdx(&linker).unwrap()).unwrap(), true, CDX_TOL);

    // Both bonds on one atom is fully described by a superatom.
    let same_atom = group(21);
    assert_eq!(same_atom.superatoms.len(), 1);
    assert_eq!(same_atom.superatoms[0].internal_subgraph.atoms.len(), 2);
}

/// Aromatic bonds given as index pairs over atoms placed on a wide circle.
fn aromatic_system(elements: &[&str], bonds: &[(u64, u64)]) -> SceneGraph {
    let n = elements.len() as f64;
    let atoms = elements
        .iter()
        .enumerate()
        .map(|(i, e)| {
            let angle = std::f64::consts::TAU * i as f64 / n;
            let radius = L / (2.0 * (std::f64::consts::PI / n).sin());
            // `NH` and `N+H` stand for hydrogen-bearing nitrogens.
            let mut a = atom(
                i as u64 + 1,
                e.trim_end_matches(['H', '+']),
                radius * angle.cos(),
                radius * angle.sin(),
            );
            a.implicit_h = u8::from(e.ends_with('H') && e.len() > 1);
            a.formal_charge = i8::from(e.contains('+'));
            a
        })
        .collect();
    let bonds = bonds
        .iter()
        .enumerate()
        .map(|(i, &(a, b))| bond(i as u64 + 1, a, b, BondOrder::Aromatic))
        .collect();
    scene(atoms, bonds)
}

/// The aromatic bond type carries no hydrogen count, so `[nH]` cannot be told from `n` and other
/// programs reject the ring. Such ring systems are written with alternating bonds instead.
#[test]
fn aromatic_nh_rings_are_localized_in_connection_tables() {
    let ring = |n: u64| (1..=n).map(|i| (i, i % n + 1)).collect::<Vec<_>>();
    let mut indole = ring(9);
    indole.push((4, 9));
    let mut carbazole = ring(13);
    carbazole.extend([(2, 7), (8, 13)]);
    for (name, elements, bonds, doubles) in [
        ("pyrrole", vec!["NH", "C", "C", "C", "C"], ring(5), 2),
        ("imidazole", vec!["NH", "C", "N", "C", "C"], ring(5), 2),
        ("pyridinium", vec!["N+H", "C", "C", "C", "C", "C"], ring(6), 3),
        (
            "indole",
            vec!["NH", "C", "C", "C", "C", "C", "C", "C", "C"],
            indole,
            4,
        ),
        (
            "carbazole",
            vec!["NH", "C", "C", "C", "C", "C", "C", "C", "C", "C", "C", "C", "C"],
            carbazole,
            6,
        ),
    ] {
        let s = aromatic_system(&elements, &bonds);
        for back in [
            import_mol(&export_mol_v2000(&s).unwrap()).unwrap(),
            import_mol(&export_mol_v3000(&s).unwrap()).unwrap(),
        ] {
            let order = |o| back.bonds.iter().filter(|b| b.order == o).count();
            assert_eq!(order(BondOrder::Aromatic), 0, "{name}");
            assert_eq!(order(BondOrder::Double), doubles, "{name}");
            for a in &back.atoms {
                let at_atom = back
                    .bonds
                    .iter()
                    .filter(|b| b.order == BondOrder::Double && (b.begin == a.id || b.end == a.id))
                    .count();
                let is_nh = a.id == AtomId(1) && name != "pyridinium";
                assert_eq!(at_atom, usize::from(!is_nh), "{name}: {a:?}");
            }
        }
        // Formats with a hydrogen field keep the bonds as drawn.
        let cdx = import_cdx(&export_cdx(&s).unwrap()).unwrap();
        assert_scene(name, &s, &cdx, true, CDX_TOL);
    }

    // Rings without the ambiguity keep their aromatic bonds, also next to a localized one.
    let benzene = aromatic_system(&["C"; 6], &ring(6));
    let mut both = aromatic_system(&["NH", "C", "C", "C", "C"], &ring(5));
    for mut a in benzene.atoms {
        a.id = AtomId(a.id.0 + 10);
        a.position.x += 100.0;
        both.atoms.push(a);
    }
    for mut b in benzene.bonds {
        b.id = BondId(b.id.0 + 10);
        (b.begin, b.end) = (AtomId(b.begin.0 + 10), AtomId(b.end.0 + 10));
        both.bonds.push(b);
    }
    // No alternating pattern exists for five carbons and NH in a six-membered ring.
    let impossible = aromatic_system(&["NH", "C", "C", "C", "C", "C"], &ring(6));
    for s in [both, impossible] {
        let back = import_mol(&export_mol_v2000(&s).unwrap()).unwrap();
        let kept = back.bonds.iter().filter(|b| b.order == BondOrder::Aromatic).count();
        assert_eq!(kept, 6);
    }
}

// --- Randomized scenes ---------------------------------------------------------------------------

/// Small deterministic generator (SplitMix64), so failures are reproducible.
struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    fn below(&mut self, n: usize) -> usize {
        (self.next() % n as u64) as usize
    }

    fn pick<T: Copy>(&mut self, items: &[T]) -> T {
        items[self.below(items.len())]
    }
}

/// Random molecules on a 14.4 pt lattice, with ids shuffled relative to storage order.
fn random_scene(rng: &mut Rng) -> SceneGraph {
    let side = 3 + rng.below(4) as u64;
    let origin = (rng.below(4000) as f64 - 2000.0, rng.below(4000) as f64 - 2000.0);
    let mut s = SceneGraph::default();
    let mut at = BTreeMap::new();
    for cell in 0..side * side {
        if rng.below(4) == 0 {
            continue;
        }
        let (col, row) = (cell % side, cell / side);
        let element = rng.pick(&[
            "C", "C", "C", "N", "O", "S", "P", "F", "Cl", "Br", "B", "Si", "D", "Pd", "R", "*",
        ]);
        let id = (cell * 7919) % 10_007 + 1;
        let mut a = atom(id, element, origin.0 + L * col as f64, origin.1 + L * row as f64);
        if !["*", "R"].contains(&element) {
            a.formal_charge = rng.pick(&[0, 0, 0, 1, -1, 2, -3]);
            a.radical_electrons = rng.pick(&[0, 0, 0, 1, 2]);
            a.implicit_h = rng.below(4) as u8;
            a.explicit_h = rng.below(2) as u8;
            if element != "D" {
                a.isotope = rng.pick(&[None, None, None, Some(13), Some(200)]);
            }
            a.cip = rng.pick(&[None, None, Some("R"), Some("s")]).map(str::to_owned);
            a.color = rng.pick(&[None, None, Some("#00ff7f")]).map(str::to_owned);
        }
        at.insert((col, row), id);
        s.atoms.push(a);
    }
    for (&(col, row), &id) in &at {
        for neighbor in [(col + 1, row), (col, row + 1)] {
            let Some(&other) = at.get(&neighbor) else {
                continue;
            };
            if rng.below(3) == 0 {
                continue;
            }
            let (a, b) = if rng.below(2) == 0 { (id, other) } else { (other, id) };
            let order = rng.pick(&[
                BondOrder::Single,
                BondOrder::Single,
                BondOrder::Double,
                BondOrder::Triple,
                BondOrder::Aromatic,
            ]);
            let mut b = bond(s.bonds.len() as u64 + 1, a, b, order);
            if order == BondOrder::Single {
                b.stereo = rng.pick(&[
                    BondStereo::None,
                    BondStereo::SolidWedge,
                    BondStereo::HashedWedge,
                    BondStereo::Wavy,
                    BondStereo::Bold,
                    BondStereo::Dashed,
                ]);
            }
            if order == BondOrder::Double {
                b.double_bond_offset = rng.pick(&[
                    DoubleBondOffset::Auto,
                    DoubleBondOffset::Left,
                    DoubleBondOffset::Center,
                    DoubleBondOffset::Right,
                ]);
                b.cip = rng.pick(&[None, Some("E"), Some("Z")]).map(str::to_owned);
            }
            s.bonds.push(b);
        }
    }
    // Hydrogens on aromatic heteroatoms change how connection tables write the ring; see
    // `aromatic_nh_rings_are_localized_in_connection_tables`.
    let aromatic: Vec<AtomId> = s
        .bonds
        .iter()
        .filter(|b| b.order == BondOrder::Aromatic)
        .flat_map(|b| [b.begin, b.end])
        .collect();
    for a in &mut s.atoms {
        if a.element != "C" && aromatic.contains(&a.id) {
            (a.implicit_h, a.explicit_h) = (0, 0);
        }
    }
    s.validate().unwrap();
    s
}

#[test]
fn random_molecules_round_trip_through_every_format() {
    let mut rng = Rng(0x0B0D_5317);
    let mut checked = 0;
    while checked < 150 {
        let s = random_scene(&mut rng);
        // Without a bond the connection-table importer has no length to rescale by.
        if s.bonds.is_empty() {
            continue;
        }
        check_all_formats(&format!("random {checked}"), &s);
        checked += 1;
    }
}

// =================================================================================================
// SDF and exporter errors
// =================================================================================================

#[test]
fn multi_record_sdf_keeps_order_names_and_structures() {
    let all = fixtures();
    let long_name = format!("compound {} end", "x".repeat(100));
    let props = [
        ("Yield".to_owned(), "93 %, > 99 % ee".to_owned()),
        ("Notes".to_owned(), "first\n\n\r\nsecond".to_owned()),
    ];
    let records: Vec<SdfRecord<'_>> = all
        .iter()
        .map(|(name, s)| (s, *name, &props[..]))
        .chain([(&all[0].1, long_name.as_str(), &[][..]), (&all[1].1, "", &[][..])])
        .collect();
    let text = export_sdf(&records).unwrap();
    // Blank lines inside a value would end it early.
    assert!(text.contains("> <Notes>\nfirst\nsecond\n\n"));
    let back = import_sdf(&text).unwrap();
    assert_eq!(back.len(), records.len());
    for ((name, got), (s, want_name, _)) in back.iter().zip(&records) {
        let want_name = if want_name.is_empty() {
            "record_9"
        } else {
            want_name
        };
        assert_eq!(name, want_name);
        assert_scene(name, &project_mol(s), got, false, MOL_TOL);
    }
}

#[test]
fn large_sdf_records_switch_to_v3000() {
    let chain = |n: u64| {
        let atoms = (0..n).map(|i| atom(i + 1, "C", L * i as f64, 0.0)).collect();
        let bonds = (1..n).map(|i| bond(i, i, i + 1, BondOrder::Single)).collect();
        scene(atoms, bonds)
    };
    let (small, large) = (chain(999), chain(1000));
    assert!(export_mol_v2000(&small).unwrap().contains("999998  0"));
    assert_eq!(
        export_mol_v2000(&large),
        Err(ExportError::TooLargeForV2000 {
            atoms: 1000,
            bonds: 999
        })
    );
    let text = export_sdf(&[(&small, "small", &[]), (&large, "large", &[])]).unwrap();
    assert_eq!(text.matches("V2000").count(), 1);
    assert_eq!(text.matches("999 V3000").count(), 1);
    let back = import_sdf(&text).unwrap();
    assert_eq!((back[0].1.atoms.len(), back[1].1.atoms.len()), (999, 1000));
    assert_eq!((back[0].1.bonds.len(), back[1].1.bonds.len()), (998, 999));
}

#[test]
fn sdf_fields_cannot_forge_record_structure() {
    let s = chiral();
    let export = |name: &str, key: &str, value: &str| {
        export_sdf(&[(&s, name, &[(key.to_owned(), value.to_owned())])])
    };
    for (key, value) in [
        ("", "v"),
        ("a>b", "v"),
        ("a\nb", "v"),
        ("K", "$$$$"),
        ("K", "ok\n$$$$\nforged"),
        ("K", "ok\n> <NAME>\nforged"),
        ("K", "ok\r>  25 <name>\rforged"),
    ] {
        let got = export("real", key, value);
        assert!(
            matches!(got, Err(ExportError::InvalidSdfField(_))),
            "{key:?} {value:?}: {got:?}"
        );
    }
    assert!(matches!(export("$$$$", "K", "v"), Err(ExportError::InvalidSdfField(_))));
    assert_eq!(export_sdf(&[]), Err(ExportError::NoRecords));

    // Ordinary comparisons are not tags.
    let text = export("real", "Purity", "> 99 % (< 1 % water)").unwrap();
    assert_eq!(import_sdf(&text).unwrap()[0].0, "real");
    // Titles that look like structure, including after truncation to the title width.
    let padded = format!("M  END{}tail", " ".repeat(90));
    for name in ["M  END", "two\nlines", "V3000", padded.as_str()] {
        let text = export(name, "K", "v").unwrap();
        let back = import_sdf(&text).unwrap();
        assert_eq!(back.len(), 1, "{name:?}");
        assert_eq!(back[0].1.atoms.len(), s.atoms.len(), "{name:?}");
        assert_eq!(back[0].0, name.replace('\n', " "), "{name:?}");
    }
}

#[test]
fn unrepresentable_chemistry_is_a_typed_error() {
    let pair = |order| {
        scene(
            vec![atom(1, "Re", 0.0, 0.0), atom(2, "Re", L, 0.0)],
            vec![bond(1, 1, 2, order)],
        )
    };
    let quadruple = pair(BondOrder::Quadruple);
    for got in [export_mol_v2000(&quadruple), export_mol_v3000(&quadruple)] {
        assert!(matches!(got, Err(ExportError::UnsupportedBondOrder { .. })));
    }
    assert!(export_cdx(&quadruple).is_ok());

    let mut radical = pair(BondOrder::Single);
    radical.atoms[0].radical_electrons = 3;
    let mut crossing = aromatic();
    crossing.ring_crossing_bonds.push(RingCrossingBond {
        id: BondId(900),
        ring_atom_ids: vec![AtomId(1), AtomId(2), AtomId(3)],
        external_atom: AtomId(13),
        order: BondOrder::Single,
        color: None,
    });
    let mut dangling = pair(BondOrder::Single);
    dangling.bonds[0].end = AtomId(77);
    let mut nan = pair(BondOrder::Single);
    nan.atoms[0].position.x = f64::NAN;
    for (s, check) in [
        (
            &radical,
            (|e| matches!(e, ExportError::UnsupportedRadical { electrons: 3, .. }))
                as fn(&ExportError) -> bool,
        ),
        (&crossing, |e| matches!(e, ExportError::UnsupportedFeature(_))),
        (&dangling, |e| {
            matches!(e, ExportError::InvalidScene(SceneError::MissingBondAtom { .. }))
        }),
        (&nan, |e| {
            matches!(e, ExportError::InvalidScene(SceneError::NonFiniteCoordinate(_)))
        }),
    ] {
        let errors = [
            export_cdx(s).map(drop),
            export_cdxml(s).map(drop),
            export_mol_v2000(s).map(drop),
            export_mol_v3000(s).map(drop),
            export_sdf(&[(s, "x", &[])]).map(drop),
        ];
        for got in errors {
            assert!(got.as_ref().is_err_and(check), "{got:?}");
        }
    }

    let mut heavy = pair(BondOrder::Single);
    heavy.atoms[0].isotope = Some(40_000);
    heavy.atoms[1].formal_charge = 16;
    for got in [
        export_cdx(&heavy).map(drop),
        export_mol_v2000(&heavy).map(drop),
        export_mol_v3000(&heavy).map(drop),
    ] {
        assert!(matches!(got, Err(ExportError::ValueOutOfRange { .. })), "{got:?}");
    }
}

/// More than eight charged atoms need several property lines.
#[test]
fn long_property_lists_are_split_into_lines_of_eight() {
    let atoms = (0..19u64)
        .map(|i| {
            let mut a = atom(i + 1, "N", L * i as f64, 0.0);
            a.formal_charge = if i % 2 == 0 { 1 } else { -1 };
            a.isotope = Some(15);
            a.radical_electrons = 1;
            a
        })
        .collect();
    let bonds = (1..19).map(|i| bond(i, i, i + 1, BondOrder::Single)).collect();
    let s = scene(atoms, bonds);
    let text = export_mol_v2000(&s).unwrap();
    for tag in ["CHG", "ISO", "RAD"] {
        let counts: Vec<&str> = text
            .lines()
            .filter_map(|l| l.strip_prefix(&format!("M  {tag}")))
            .map(|l| l[..3].trim())
            .collect();
        assert_eq!(counts, ["8", "8", "3"], "{tag}");
    }
    check_all_formats("charged chain", &s);
}

/// Fixed columns from the published CTfile layout, checked against literal lines.
#[test]
fn v2000_uses_the_published_columns() {
    let mut n = atom(1, "N", 0.0, 0.0);
    n.formal_charge = 1;
    let s = scene(
        vec![n, atom(2, "Cl", -L, 0.0)],
        vec![stereo(1, 1, 2, BondStereo::HashedWedge)],
    );
    let text = export_mol_v2000(&s).unwrap();
    let lines: Vec<&str> = text.lines().collect();
    assert_eq!(&lines[1][20..22], "2D");
    assert_eq!(lines[3], "  2  1  0  0  0  0  0  0  0  0999 V2000");
    assert_eq!(
        lines[4],
        "    0.0000    0.0000    0.0000 N   0  0  0  0  0  0  0  0  0  0  0  0"
    );
    assert_eq!(
        lines[5],
        "   -1.5000    0.0000    0.0000 Cl  0  0  0  0  0  0  0  0  0  0  0  0"
    );
    assert_eq!(lines[6], "  1  2  1  6  0  0  0");
    assert_eq!(lines[7], "M  CHG  1   1   1");
    assert_eq!(lines[8], "M  END");

    let text = export_mol_v3000(&s).unwrap();
    assert!(text.contains("\nM  V30 1 N 0.0000 0.0000 0 0 CHG=1\n"));
    assert!(text.contains("\nM  V30 1 1 1 2 CFG=3\n"));
}

// =================================================================================================
// Binary CDX against the published layout
// =================================================================================================

const HEADER: [u8; 28] = [
    b'V', b'j', b'C', b'D', b'0', b'1', b'0', b'0', // magic
    4, 3, 2, 1, // byte-order mark
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, // reserved
    0x00, 0x80, 0, 0, 0, 0, // document object, id 0
];

fn contains(haystack: &[u8], needle: &[u8]) -> bool {
    haystack.windows(needle.len()).any(|w| w == needle)
}

fn prop(tag: u16, data: &[u8]) -> Vec<u8> {
    let mut out = tag.to_le_bytes().to_vec();
    out.extend(u16::try_from(data.len()).unwrap().to_le_bytes());
    out.extend(data);
    out
}

fn object(tag: u16, id: u32, content: &[Vec<u8>]) -> Vec<u8> {
    let mut out = tag.to_le_bytes().to_vec();
    out.extend(id.to_le_bytes());
    out.extend(content.concat());
    out.extend([0, 0]);
    out
}

/// Whole pt position, stored y first and downwards.
fn position(x: i32, y: i32) -> Vec<u8> {
    prop(
        0x0200,
        &[(y << 16).to_le_bytes(), (x << 16).to_le_bytes()].concat(),
    )
}

fn node(id: u32, x: i32, y: i32, extra: &[Vec<u8>]) -> Vec<u8> {
    object(0x8004, id, &[&[position(x, y)], extra].concat())
}

fn link(id: u32, begin: u32, end: u32, extra: &[Vec<u8>]) -> Vec<u8> {
    let ends = [prop(0x0604, &begin.to_le_bytes()), prop(0x0605, &end.to_le_bytes())];
    object(0x8005, id, &[&ends[..], extra].concat())
}

fn document(content: &[Vec<u8>]) -> Vec<u8> {
    let page = object(0x8001, 90, content);
    [&HEADER[..], &page, &[0, 0]].concat()
}

fn fragment(content: &[Vec<u8>]) -> Vec<u8> {
    document(&[object(0x8003, 91, content)])
}

/// A drawing written out byte by byte: `CH-D` with two wedges, one stored from its wide end.
#[test]
fn published_layout_is_read_correctly() {
    #[rustfmt::skip]
    let body: &[u8] = &[
        0x01, 0x80, 1, 0, 0, 0,             // page 1
          0x03, 0x80, 2, 0, 0, 0,           // fragment 2
            0x04, 0x80, 3, 0, 0, 0,         // node 3
              0x00, 0x02, 8, 0,             //   position: y = 40, x = 30 (16.16, y first)
                0, 0, 40, 0,  0, 0, 30, 0,
              0x37, 0x04, 1, 0, 2,          //   CIP label R
            0, 0,
            0x04, 0x80, 4, 0, 0, 0,         // node 4: deuterium to the right
              0x00, 0x02, 8, 0,
                0, 0, 40, 0,  0, 0, 46, 0,
              0x02, 0x04, 2, 0, 1, 0,       //   Element = 1
              0x20, 0x04, 2, 0, 2, 0,       //   Isotope = 2
            0, 0,
            0x04, 0x80, 5, 0, 0, 0,         // node 5: N+ radical, higher on the page
              0x00, 0x02, 8, 0,
                0, 0, 24, 0,  0, 0, 30, 0,
              0x02, 0x04, 2, 0, 7, 0,       //   Element = 7
              0x21, 0x04, 1, 0, 1,          //   Charge = +1
              0x22, 0x04, 1, 0, 2,          //   Radical = doublet
              0x2B, 0x04, 2, 0, 2, 0,       //   two hydrogens
            0, 0,
            0x05, 0x80, 6, 0, 0, 0,         // bond 6: 3 -> 4, WedgeBegin
              0x04, 0x06, 4, 0, 3, 0, 0, 0,
              0x05, 0x06, 4, 0, 4, 0, 0, 0,
              0x01, 0x06, 2, 0, 6, 0,
            0, 0,
            0x05, 0x80, 7, 0, 0, 0,         // bond 7: 5 -> 3, WedgedHashEnd
              0x04, 0x06, 4, 0, 5, 0, 0, 0,
              0x05, 0x06, 4, 0, 3, 0, 0, 0,
              0x01, 0x06, 2, 0, 4, 0,
            0, 0,
          0, 0,
        0, 0,
        0, 0,                               // end of document
    ];
    let s = import_cdx(&[&HEADER[..], body].concat()).unwrap();
    let [c, d, n] = &s.atoms[..] else {
        panic!("{:?}", s.atoms)
    };
    assert_eq!((c.element.as_str(), c.cip.as_deref()), ("C", Some("R")));
    assert_eq!((d.element.as_str(), d.isotope), ("H", Some(2)));
    assert_eq!((n.element.as_str(), n.formal_charge), ("N", 1));
    assert_eq!((n.radical_electrons, n.implicit_h), (1, 2));
    // 16 pt bonds are rescaled to 14.4 pt; the page's y axis points down, the scene's up.
    let offset = |a: &SceneAtom| Point2D::new(a.position.x - c.position.x, a.position.y - c.position.y);
    assert!(close(offset(d), Point2D::new(L, 0.0), 1e-9), "{:?}", offset(d));
    assert!(close(offset(n), Point2D::new(0.0, L), 1e-9), "{:?}", offset(n));
    // The scene stores wedges narrow end first, whichever end the file started from.
    let wedge = |i: usize| (s.bonds[i].stereo, s.bonds[i].begin, s.bonds[i].end);
    assert_eq!(wedge(0), (BondStereo::SolidWedge, c.id, d.id));
    assert_eq!(wedge(1), (BondStereo::HashedWedge, c.id, n.id));
}

#[test]
fn published_layout_is_written_correctly() {
    let s = scene(
        vec![atom(1, "C", 0.0, 0.0), atom(2, "D", 16.0, -8.0)],
        vec![stereo(1, 1, 2, BondStereo::SolidWedge)],
    );
    let bytes = export_cdx(&s).unwrap();
    assert_eq!(bytes[..28], HEADER);
    // The page starts 36 pt left of and above the drawing: D sits at x = 52, y = 44.
    for (what, needle) in [
        ("position", &[0x00, 0x02, 8, 0, 0, 0, 44, 0, 0, 0, 52, 0][..]),
        ("element", &[0x02, 0x04, 2, 0, 1, 0]),
        ("isotope", &[0x20, 0x04, 2, 0, 2, 0]),
        ("wedge", &[0x01, 0x06, 2, 0, 6, 0]),
        ("end markers", &[0, 0, 0, 0, 0, 0, 0, 0]),
    ] {
        assert!(contains(&bytes, needle), "{what}");
    }
    assert!(!contains(&bytes, b"NaN"));
}

#[test]
fn every_display_code_maps_to_the_right_stereo_and_direction() {
    use BondStereo as S;
    for (code, want, reversed) in [
        (0u16, S::None, false),
        (1, S::Dashed, false),
        (3, S::HashedWedge, false),
        (4, S::HashedWedge, true),
        (5, S::Bold, false),
        (6, S::SolidWedge, false),
        (7, S::SolidWedge, true),
        (8, S::Wavy, false),
    ] {
        let bytes = fragment(&[
            node(1, 0, 0, &[]),
            node(2, 14, 0, &[prop(0x0402, &[8, 0])]),
            link(3, 1, 2, &[prop(0x0601, &code.to_le_bytes())]),
        ]);
        let s = import_cdx(&bytes).unwrap();
        let begin = s.atom(s.bonds[0].begin).unwrap().element.as_str();
        assert_eq!(s.bonds[0].stereo, want, "display {code}");
        assert_eq!(begin, if reversed { "O" } else { "C" }, "display {code}");
    }
}

/// Some writers leave the preamble blank and spell out the document object; bonds may precede
/// their nodes, and lengths may use the extended form.
#[test]
fn tolerated_layout_variants() {
    let nodes = [node(1, 0, 0, &[]), node(2, 14, 0, &[])];
    let mut blank = HEADER;
    blank[22..].fill(0);
    let inner = object(0x8003, 5, &nodes);
    let spelled_out = [&blank[..], &object(0x8000, 1, &[inner])].concat();
    assert_eq!(import_cdx(&spelled_out).unwrap().atoms.len(), 2);

    let bond_first = fragment(&[link(3, 1, 2, &[]), nodes[0].clone(), nodes[1].clone()]);
    assert_eq!(import_cdx(&bond_first).unwrap().bonds.len(), 1);

    let mut extended = 0x0008u16.to_le_bytes().to_vec();
    extended.extend([0xFF, 0xFF]);
    extended.extend(70_000u32.to_le_bytes());
    extended.extend(vec![b'x'; 70_000]);
    let long = fragment(&[extended, nodes[0].clone(), nodes[1].clone()]);
    assert_eq!(import_cdx(&long).unwrap().atoms.len(), 2);
}

// =================================================================================================
// Hostile binary input
// =================================================================================================

fn assert_invalid(ctx: &str, bytes: &[u8]) {
    let got = import_cdx(bytes);
    assert!(matches!(got, Err(ImportError::InvalidFormat(_))), "{ctx}: {got:?}");
}

fn assert_limited(ctx: &str, bytes: &[u8]) {
    let got = import_cdx(bytes);
    assert!(
        matches!(got, Err(ImportError::ResourceLimitExceeded(_))),
        "{ctx}: {got:?}"
    );
}

#[test]
fn rejects_empty_truncated_and_mislabelled_headers() {
    assert_eq!(import_cdx(&[]), Err(ImportError::EmptyInput));
    for len in 1..HEADER.len() {
        assert_invalid("short header", &HEADER[..len]);
    }
    assert_invalid("header only", &HEADER);
    let valid = export_cdx(&chiral()).unwrap();
    for i in 0..8 {
        let mut bad = valid.clone();
        bad[i] ^= 0x20;
        assert_invalid("bad magic", &bad);
    }
    assert_invalid("xml", export_cdxml(&chiral()).unwrap().as_bytes());
    assert_invalid("text", b"VjCD0200 is not a known version............");
}

#[test]
fn every_truncation_is_an_error() {
    let bytes = export_cdx(&superatoms()).unwrap();
    // The document closes two bytes before the end; the rest is the end-of-file marker.
    let document_end = bytes.len() - 2;
    for len in 1..document_end {
        assert_invalid(&format!("prefix {len}"), &bytes[..len]);
    }
    for len in document_end..=bytes.len() {
        assert!(import_cdx(&bytes[..len]).is_ok(), "prefix {len}");
    }
}

#[test]
fn nesting_is_bounded() {
    let nested = |depth: usize, closed: bool| {
        let mut bytes = HEADER.to_vec();
        for id in 0..depth as u32 {
            bytes.extend(0x8002u16.to_le_bytes());
            bytes.extend(id.to_le_bytes());
        }
        if closed {
            bytes.extend(vec![0; 2 * (depth + 1)]);
        }
        bytes
    };
    // The document itself is the first level.
    assert!(import_cdx(&nested(MAX_CDX_DEPTH - 1, true)).is_ok());
    assert_limited("one too deep", &nested(MAX_CDX_DEPTH, true));
    assert_limited("65 levels", &nested(65, true));
    assert_limited("deep and unterminated", &nested(1_000_000, false));
}

#[test]
fn oversized_input_is_rejected_before_parsing() {
    let mut bytes = export_cdx(&chiral()).unwrap();
    bytes.resize(MAX_CDX_BYTES, 0);
    assert!(import_cdx(&bytes).is_ok(), "the limit itself is accepted");
    bytes.push(0);
    assert_limited("16 MiB + 1", &bytes);
    assert_limited("garbage", &vec![0xAA; MAX_CDX_BYTES + 1]);
}

#[test]
fn huge_length_fields_are_rejected() {
    for declared in [1, 0x7FFF_FFFF, 0x8000_0000, 0xFFFF_FFF0, 0xFFFF_FFFFu32] {
        let mut bytes = HEADER.to_vec();
        bytes.extend([0x00, 0x07, 0xFF, 0xFF]);
        bytes.extend(declared.to_le_bytes());
        assert_invalid("extended length", &bytes);
    }
    let mut bytes = HEADER.to_vec();
    bytes.extend([0x00, 0x07, 0xFE, 0xFF, 1, 2, 3]);
    assert_invalid("16-bit length", &bytes);
    // Counts inside a property that exceed the property itself.
    for tag in [0x0100u16, 0x0300] {
        assert_invalid(
            "table count",
            &document_with_table(prop(tag, &[0xFF, 0xFF, 0xFF, 0xFF])),
        );
    }
    let runs = object(0x8006, 2, &[position(0, 0), prop(0x0700, &[0xFF, 0xFF, b'x'])]);
    assert_invalid("style run count", &document(&[runs]));
}

fn document_with_table(table: Vec<u8>) -> Vec<u8> {
    [&HEADER[..], &table, &[0, 0]].concat()
}

#[test]
fn too_many_items_are_rejected() {
    // One million empty properties are the documented ceiling.
    let mut bytes = HEADER.to_vec();
    bytes.extend([0x01, 0x00, 0, 0].repeat(1_000_001));
    bytes.extend([0, 0]);
    assert_limited("properties", &bytes);
    let many: Vec<Vec<u8>> = (0..10_001).map(|i| node(i + 1, i as i32 % 100, 0, &[])).collect();
    assert_limited("atoms", &fragment(&many));
}

#[test]
fn invalid_text_encoding_is_rejected() {
    let text = |tag: u16, payload: &[u8]| {
        let data = [&[0u8, 0][..], payload].concat();
        document(&[object(0x8006, 2, &[position(0, 0), prop(tag, &data)])])
    };
    for payload in [&[0xFF, 0xFE][..], &[0xC3], &[b'a', 0xED, 0xA0, 0x80], &[0xC0, 0x80]] {
        assert_invalid("utf-8 property", &text(0x0709, payload));
        assert_invalid("undeclared charset", &text(0x0700, payload));
    }
    let label = object(0x8006, 3, &[prop(0x0709, &[0, 0, 0xFF])]);
    assert_invalid("atom label", &fragment(&[node(1, 0, 0, &[label])]));
    // Run offsets that decrease or point past the text.
    for starts in [[0u16, 9], [5, 2]] {
        let mut data = 2u16.to_le_bytes().to_vec();
        for start in starts {
            data.extend(start.to_le_bytes());
            data.extend([3, 0, 0, 0, 200, 0, 3, 0]);
        }
        data.extend(b"abc");
        let got = import_cdx(&document(&[object(
            0x8006,
            2,
            &[position(0, 0), prop(0x0700, &data)],
        )]));
        if starts[1] == 9 {
            assert!(matches!(got, Err(ImportError::InvalidFormat(_))), "{got:?}");
        } else {
            // The first run always starts at 0, whatever the file claims.
            assert_eq!(got.unwrap().text_boxes[0].content.plain_text(), "abc");
        }
    }
}

#[test]
fn broken_bond_topology_is_rejected() {
    let nodes = || vec![node(1, 0, 0, &[]), node(2, 14, 0, &[]), node(3, 28, 0, &[])];
    let with = |extra: &[Vec<u8>]| fragment(&[nodes(), extra.to_vec()].concat());
    assert_invalid("self loop", &with(&[link(9, 1, 1, &[])]));
    assert_invalid("duplicate", &with(&[link(9, 1, 2, &[]), link(10, 1, 2, &[])]));
    assert_invalid("reverse duplicate", &with(&[link(9, 1, 2, &[]), link(10, 2, 1, &[])]));
    assert_invalid("unknown node", &with(&[link(9, 1, 77, &[])]));
    assert_invalid("unassigned id", &with(&[link(9, 0, 1, &[])]));
    // A bond that names itself, and one that names another bond.
    assert_invalid("own id", &with(&[link(9, 9, 1, &[])]));
    assert_invalid("bond id", &with(&[link(9, 1, 2, &[]), link(10, 9, 3, &[])]));
    let half = object(0x8005, 9, &[prop(0x0604, &1u32.to_le_bytes())]);
    assert_invalid("missing end", &with(&[half]));
    assert_invalid("duplicate node id", &with(&[node(1, 50, 0, &[])]));
    let missing_position = object(0x8004, 8, &[]);
    assert_invalid("node without position", &with(&[missing_position]));
    // A ring of bonds is ordinary chemistry, not a cycle to reject.
    let ring = with(&[link(9, 1, 2, &[]), link(10, 2, 3, &[]), link(11, 3, 1, &[])]);
    assert_eq!(import_cdx(&ring).unwrap().bonds.len(), 3);
}

#[test]
fn malformed_property_payloads_are_rejected() {
    for (what, extra) in [
        ("short position", prop(0x0200, &[0; 7])),
        ("three-byte element", prop(0x0402, &[6, 0, 0])),
        ("element 0", prop(0x0402, &[0, 0])),
        ("element 200", prop(0x0402, &[200, 0])),
        ("negative element", prop(0x0402, &[0xFF, 0xFF])),
        ("negative isotope", prop(0x0420, &[0xFF, 0xFF])),
        ("negative hydrogens", prop(0x042B, &[0xFF, 0xFF])),
        ("wide charge", prop(0x0421, &[0, 1])),
        ("empty charge", prop(0x0421, &[])),
    ] {
        let bytes = fragment(&[object(0x8004, 1, &[extra, position(0, 0)])]);
        assert_invalid(what, &bytes);
    }
    let nodes = [node(1, 0, 0, &[]), node(2, 14, 0, &[])];
    for order in [0u16, 0x2000, 0x8000] {
        let bad = link(3, 1, 2, &[prop(0x0600, &order.to_le_bytes())]);
        assert_invalid("bond order", &fragment(&[nodes[0].clone(), nodes[1].clone(), bad]));
    }
}

/// Extension data is optional: damage must neither fail the import nor smuggle in bad values.
#[test]
fn hostile_extension_data_is_contained() {
    let page = |json: &str| {
        let ext = prop(0x4253, &[b"BondSmith1:", json.as_bytes()].concat());
        document(&[ext, object(0x8003, 2, &[node(1, 5, 5, &[])])])
    };
    for ignored in [
        "",
        "{",
        "null",
        r#"{"t":"page"}"#,
        r#"{"t":"page","x":"a","y":0}"#,
        r#"{"t":"unknown"}"#,
        r#"{"t":"superatom","collapsed":true,"auto_rtl":false}"#,
        &"[".repeat(20_000),
    ] {
        let s = import_cdx(&page(ignored)).unwrap();
        assert_eq!(s.atoms[0].position, Point2D::default(), "{ignored:.40}");
    }
    for out_of_range in [r#"{"t":"page","x":1e300,"y":0}"#, r#"{"t":"page","x":0,"y":-1e6}"#] {
        let got = import_cdx(&page(out_of_range));
        assert!(matches!(got, Err(ImportError::Validation(_))), "{got:?}");
    }

    let line = |json: &str| {
        let corners = [0i32, 100 << 16, 0, 0].map(i32::to_le_bytes).concat();
        document(&[object(
            0x8007,
            2,
            &[
                prop(0x0204, &corners),
                prop(0x0A00, &[1, 0]),
                prop(0x0A02, &[2, 0]),
                prop(0x4253, &[b"BondSmith1:", json.as_bytes()].concat()),
            ],
        )])
    };
    let kind_mismatch = import_cdx(&line(r#"{"t":"arrow","kind":"resonance"}"#)).unwrap();
    assert_eq!(kind_mismatch.arrows[0].kind, ArrowKind::Straight);
    let got = import_cdx(&line(
        r#"{"t":"arrow","kind":"straight","control":[1e308,1e308]}"#,
    ));
    assert!(matches!(got, Err(ImportError::Validation(_))), "{got:?}");
}

/// Style runs that all point near the end of a long UTF-8 text once cost runs x length steps.
#[test]
fn dense_style_runs_are_decoded_in_linear_time() {
    let text = "é".repeat(32_767).into_bytes();
    let runs = 65_535u16;
    let mut data = runs.to_le_bytes().to_vec();
    for i in 0..runs {
        // Odd offsets are inside a character and trigger the character-offset fallback.
        data.extend((if i == 0 { 0u16 } else { 65_533 }).to_le_bytes());
        data.extend([3, 0, 0, 0, 200, 0, 3, 0]);
    }
    data.extend(&text);
    let mut long = 0x0700u16.to_le_bytes().to_vec();
    long.extend([0xFF, 0xFF]);
    long.extend(u32::try_from(data.len()).unwrap().to_le_bytes());
    long.extend(&data);
    let texts: Vec<Vec<u8>> = (0..12)
        .map(|id| object(0x8006, id + 1, &[position(0, 0), long.clone()]))
        .collect();
    let bytes = document(&texts);
    assert!(bytes.len() < MAX_CDX_BYTES);
    let started = Instant::now();
    // Each text is above the scene's label limit, so the file is ultimately refused.
    let got = import_cdx(&bytes);
    assert!(got.is_err());
    assert!(started.elapsed() < Duration::from_secs(5), "{:?}", started.elapsed());
}

/// Offsets counted in characters instead of bytes still split the text at the right places.
#[test]
fn character_offsets_in_utf8_text_are_tolerated() {
    let mut data = 3u16.to_le_bytes().to_vec();
    for (start, face) in [(0u16, 0u8), (2, 1), (3, 64)] {
        data.extend(start.to_le_bytes());
        data.extend([3, 0, face, 0, 200, 0, 3, 0]);
    }
    data.extend("ééabc".as_bytes());
    let bytes = document(&[object(0x8006, 2, &[position(0, 0), prop(0x0709, &data)])]);
    let runs = import_cdx(&bytes).unwrap().text_boxes[0].content.runs.clone();
    let parts: Vec<(&str, bool, TextScript)> = runs
        .iter()
        .map(|r| (r.text.as_str(), r.bold, r.script))
        .collect();
    let expected = [
        ("éé", false, TextScript::Normal),
        ("a", true, TextScript::Normal),
        ("bc", false, TextScript::Super),
    ];
    assert_eq!(parts, expected);
}

/// Anything the importer accepts must be a valid scene that every exporter handles without a
/// panic, and rejections must be typed errors.
fn exercise(bytes: &[u8]) -> bool {
    let Ok(s) = import_cdx(bytes) else {
        return false;
    };
    s.validate().expect("imported scenes are valid");
    if let Ok(again) = export_cdx(&s) {
        import_cdx(&again).expect("own output is readable");
    }
    let _ = (export_cdxml(&s), export_mol_v2000(&s), export_mol_v3000(&s));
    true
}

#[test]
fn mutated_files_never_panic() {
    let mut rng = Rng(0xF022_5EED);
    let seeds: Vec<Vec<u8>> = fixtures().iter().map(|(_, s)| export_cdx(s).unwrap()).collect();
    let (mut accepted, mut rejected) = (0u32, 0u32);
    let mut run = |bytes: &[u8]| {
        if exercise(bytes) {
            accepted += 1;
        } else {
            rejected += 1;
        }
    };
    for seed in &seeds {
        // Every byte once with each boundary value.
        for i in 8..seed.len() {
            for value in [0x00, 0x7F, 0x80, 0xFF] {
                let mut bytes = seed.clone();
                bytes[i] = value;
                run(&bytes);
            }
        }
    }
    for _ in 0..12_000 {
        let mut bytes = seeds[rng.below(seeds.len())].clone();
        for _ in 0..=rng.below(6) {
            let at = 8 + rng.below(bytes.len() - 8);
            match rng.below(5) {
                0 => bytes[at] = rng.next() as u8,
                1 => bytes[at] ^= 1 << rng.below(8),
                2 => {
                    let end = (at + 1 + rng.below(24)).min(bytes.len());
                    bytes.drain(at..end);
                }
                3 => {
                    // Splice in a slice of another file.
                    let other = &seeds[rng.below(seeds.len())];
                    let from = rng.below(other.len());
                    let to = (from + rng.below(64)).min(other.len());
                    bytes.splice(at..at, other[from..to].iter().copied());
                }
                _ => {
                    let noise: Vec<u8> = (0..rng.below(16)).map(|_| rng.next() as u8).collect();
                    bytes.splice(at..at, noise);
                }
            }
            if bytes.len() <= HEADER.len() {
                break;
            }
        }
        run(&bytes);
    }
    // Pure noise behind a valid header.
    for _ in 0..2_000 {
        let mut bytes = HEADER.to_vec();
        bytes.extend((0..rng.below(300)).map(|_| rng.next() as u8));
        run(&bytes);
    }
    // Guard against a fuzzer that only ever exercises one outcome.
    assert!(accepted > 1_000 && rejected > 1_000, "{accepted} / {rejected}");
}

#[test]
fn cdxml_multi_attachment_linker_and_anchor_relative_superatoms() {
    // 1. Multi-attachment linker ("OCH2" with 2 distinct internal atoms bonded to external
    //    connection points) must NOT create a single-attachment SuperatomGroup; it stays as `*`
    //    with `label_override = Some("OCH2")`.
    let linker_cdxml = r#"<?xml version="1.0" encoding="UTF-8"?>
<CDXML>
  <page id="1">
    <fragment id="2">
      <n id="10" p="100 100"/>
      <n id="11" p="120 100" NodeType="Nickname">
        <t p="120 100"><s>OCH2</s></t>
        <fragment id="20">
          <n id="21" p="115 100" NodeType="ExternalConnectionPoint"/>
          <n id="22" p="120 100" Element="8"/>
          <n id="23" p="134.4 100"/>
          <n id="24" p="140 100" NodeType="ExternalConnectionPoint"/>
          <b id="25" B="21" E="22"/>
          <b id="26" B="22" E="23"/>
          <b id="27" B="23" E="24"/>
        </fragment>
      </n>
      <n id="12" p="140 100"/>
      <b id="30" B="10" E="11"/>
      <b id="31" B="11" E="12"/>
    </fragment>
  </page>
</CDXML>"#;
    let linker_scene = import_cdxml(linker_cdxml).expect("import CDXML linker");
    assert!(
        linker_scene.superatoms.is_empty(),
        "multi-attachment CDXML linker must not be imported as a single-attachment SuperatomGroup"
    );
    let linker_atom = linker_scene
        .atoms
        .iter()
        .find(|a| a.label_override.as_deref() == Some("OCH2"))
        .expect("linker atom preserves label_override");
    assert_eq!(linker_atom.element, "*");

    // 2. Single-attachment superatom at far page coordinates (200, 300) must store internal
    //    subgraph positions anchor-relative (NOT double-translated when scene is recentered!).
    let mono_cdxml = r#"<?xml version="1.0" encoding="UTF-8"?>
<CDXML>
  <page id="1">
    <fragment id="2">
      <n id="10" p="185.6 300"/>
      <n id="11" p="200 300" NodeType="Nickname">
        <t p="200 300"><s>OMe</s></t>
        <fragment id="20">
          <n id="21" p="185.6 300" NodeType="ExternalConnectionPoint"/>
          <n id="22" p="200 300" Element="8"/>
          <n id="23" p="214.4 300"/>
          <b id="24" B="21" E="22"/>
          <b id="25" B="22" E="23"/>
        </fragment>
      </n>
      <b id="30" B="10" E="11"/>
    </fragment>
  </page>
</CDXML>"#;
    let mono_scene = import_cdxml(mono_cdxml).expect("import single-attachment CDXML superatom");
    assert_eq!(mono_scene.superatoms.len(), 1);
    let sub = &mono_scene.superatoms[0].internal_subgraph;
    assert_eq!(sub.atoms.len(), 2);
    // Anchor is (200, -300) in y-up; internal O at (200, -300) -> (0, 0), internal C at (214.4, -300) -> (14.4, 0).
    let o_pos = sub.atoms.iter().find(|a| a.element == "O").unwrap().position;
    let c_pos = sub.atoms.iter().find(|a| a.element == "C").unwrap().position;
    assert!(
        close(o_pos, Point2D::new(0.0, 0.0), 1e-6),
        "internal attachment atom must be at anchor-relative (0, 0), got {o_pos:?}"
    );
    assert!(
        close(c_pos, Point2D::new(14.4, 0.0), 1e-6),
        "internal methyl carbon must be at anchor-relative (14.4, 0), got {c_pos:?}"
    );
}

#[test]
fn cdxml_foreign_bond_length_normalizes_and_bondsmith_stays_exact() {
    // Foreign CDXML drawn at 30.0 pt bond lengths (e.g. legacy 30 pt editor scale) normalizes to 14.4 pt.
    let foreign_xml = r#"<?xml version="1.0" encoding="UTF-8"?>
<CDXML>
  <page id="1">
    <fragment id="2">
      <n id="10" p="0 0"/>
      <n id="11" p="30 0"/>
      <n id="12" p="60 0"/>
      <b id="20" B="10" E="11"/>
      <b id="21" B="11" E="12"/>
    </fragment>
    <graphic id="30" GraphicType="Line" ArrowType="FullHead" BoundingBox="120 0 90 0"/>
    <t id="40" p="105 -20"><s size="10">cat.</s></t>
  </page>
</CDXML>"#;
    let g = import_cdxml(foreign_xml).expect("import foreign CDXML");
    let bond_len = (g.atoms[1].position.x - g.atoms[0].position.x)
        .hypot(g.atoms[1].position.y - g.atoms[0].position.y);
    assert!(
        (bond_len - 14.4).abs() < 1e-6,
        "foreign CDXML bond length should normalize to 14.4 pt, got {bond_len}"
    );
    let arrow_len = g.arrows[0].end.x - g.arrows[0].start.x;
    assert!(
        (arrow_len - 14.4).abs() < 1e-6,
        "foreign CDXML arrow should scale proportionally, got {arrow_len}"
    );
    let text_dx = g.text_boxes[0].pos.x - g.atoms[2].position.x;
    assert!(
        (text_dx - 45.0 * (14.4 / 30.0)).abs() < 1e-6,
        "foreign CDXML text should scale proportionally, got {text_dx}"
    );

    // BondSmith-exported CDXML keeps exact coordinates even when bond length != 14.4 pt.
    let custom = scene(
        vec![atom(1, "C", -12.0, 0.0), atom(2, "C", 12.0, 0.0)],
        vec![bond(1, 1, 2, BondOrder::Single)],
    );
    let bs_xml = export_cdxml(&custom).expect("export BondSmith CDXML");
    let rt = import_cdxml(&bs_xml).expect("re-import BondSmith CDXML");
    let rt_len = (rt.atoms[1].position.x - rt.atoms[0].position.x)
        .hypot(rt.atoms[1].position.y - rt.atoms[0].position.y);
    assert!(
        (rt_len - 24.0).abs() < 1e-6,
        "BondSmith CDXML export must stay unscaled on round-trip, got {rt_len}"
    );
}

#[test]
fn cdx_reads_le_int32_charges_and_preserves_legacy_msb_charges() {
    // Standard LE INT32 charges (+1, +2, -1, -2) as 4-byte Node_Charge (0x0421).
    for (label, bytes, expected) in [
        ("le +1", 1i32.to_le_bytes(), 1i8),
        ("le +2", 2i32.to_le_bytes(), 2i8),
        ("le -1", (-1i32).to_le_bytes(), -1i8),
        ("le -2", (-2i32).to_le_bytes(), -2i8),
        ("msb +1", [0, 0, 0, 1], 1i8),
        ("msb -1", [0, 0, 0, 0xFF], -1i8),
        ("msb -2", [0, 0, 0, 0xFE], -2i8),
    ] {
        let bytes_doc = fragment(&[node(
            1,
            0,
            0,
            &[prop(0x0402, &7u16.to_le_bytes()), prop(0x0421, &bytes)],
        )]);
        let g = import_cdx(&bytes_doc).expect(label);
        assert_eq!(g.atoms[0].formal_charge, expected, "{label}");
    }
}

#[test]
fn cdxml_emits_d_and_t_labels_for_h_isotopes() {
    let mut d_atom = atom(1, "H", -14.4, 0.0);
    d_atom.isotope = Some(2);
    let mut t_atom = atom(2, "H", 14.4, 0.0);
    t_atom.isotope = Some(3);
    let s = scene(
        vec![d_atom, t_atom],
        vec![bond(1, 1, 2, BondOrder::Single)],
    );
    let xml = export_cdxml(&s).expect("export CDXML");
    assert!(xml.contains(">D<"), "expected <t>D</t> label in CDXML:\n{xml}");
    assert!(xml.contains(">T<"), "expected <t>T</t> label in CDXML:\n{xml}");

    let rt = import_cdxml(&xml).expect("re-import CDXML");
    assert_eq!(rt.atoms[0].element, "D");
    assert_eq!(rt.atoms[0].isotope, None);
    assert_eq!(rt.atoms[1].element, "T");
    assert_eq!(rt.atoms[1].isotope, None);
}

// =================================================================================================
// Wave 2 publication-grade interop tests: colors, curved arrows & conditions, extended bonds,
// polymer/Markush brackets & V3000 S-groups, and ring fills
// =================================================================================================

#[test]
fn atom_bond_and_rich_text_colors_exact_hex_round_trip_cdxml_and_cdx() {
    let mut c1 = atom(1, "C", 0.0, 0.0);
    c1.color = Some("#010203".into());
    let mut n2 = atom(2, "N", L, 0.0);
    n2.color = Some("#7C3AED".into());
    let mut o3 = atom(3, "O", 2.0 * L, 0.0);
    o3.color = Some("#0F766E".into());
    let mut s4 = atom(4, "S", 2.0 * L, L);
    s4.color = Some("#FFFE01".into());
    let mut cl5 = atom(5, "Cl", 0.0, L);
    cl5.color = Some("#FFFFFF".into());
    let mut black_c = atom(6, "C", -L, 0.0);
    black_c.color = Some("#000000".into());

    let mut b1 = bond(1, 1, 2, BondOrder::Single);
    b1.color = Some("#C81E32".into());
    let mut b2 = bond(2, 2, 3, BondOrder::Double);
    b2.color = Some("#D97706".into());
    let mut b3 = stereo(3, 3, 4, BondStereo::SolidWedge);
    b3.color = Some("#1F77B4".into());
    let mut b4 = stereo(4, 1, 5, BondStereo::Wavy);
    b4.color = Some("#2CA02C".into());
    let b5 = bond(5, 6, 1, BondOrder::Single);

    let mut s = scene(vec![c1, n2, o3, s4, cl5, black_c], vec![b1, b2, b3, b4, b5]);
    let mut rxn = arrow(1, ArrowKind::Straight, (45.0, 6.0), (90.0, 6.0));
    rxn.color = Some("#B45309".into());
    rxn.above_label = Some(RichText::from_markup("{#7c3aed|Pd(OAc)_2}, {#0f766e|SPhos}"));
    s.arrows.push(rxn);
    s.text_boxes.push(text_box(
        1,
        65.0,
        -20.0,
        RichText::from_markup("{#c81e32|**94% yield**} ({#1f77b4|dr > 20:1})"),
        TextAlign::Center,
    ));

    // Verify CDXML colortable + color attributes and exact hex round-trip.
    let xml = export_cdxml(&s).expect("export colored CDXML");
    assert!(xml.contains("<colortable>"), "CDXML must emit <colortable>");
    assert!(xml.contains("color=\""), "CDXML must emit color attributes");
    let rt_cdxml = import_cdxml(&xml).expect("import colored CDXML");
    assert_scene("colors.cdxml", &project_cdxml(&s), &rt_cdxml, false, CDXML_TOL);

    // Verify CDX kCDXProp_ColorTable (0x0300) + kCDXProp_ForegroundColor (0x0301) round-trip.
    let bytes = export_cdx(&s).expect("export colored CDX");
    assert!(contains(&bytes, &[0x00, 0x03]), "CDX must emit ColorTable (0x0300)");
    assert!(contains(&bytes, &[0x01, 0x03]), "CDX must emit ForegroundColor (0x0301)");
    let rt_cdx = import_cdx(&bytes).expect("import colored CDX");
    assert_scene("colors.cdx", &project_cdx(&s), &rt_cdx, true, CDX_TOL);
}

#[test]
fn curved_arrows_fishhook_and_arrow_conditions_round_trip_without_superseded_duplicates() {
    let mut s = scene(
        vec![atom(1, "C", -40.0, 0.0), atom(2, "O", -40.0 + L, 0.0)],
        vec![bond(1, 1, 2, BondOrder::Double)],
    );

    let mut rxn = arrow(1, ArrowKind::Straight, (-10.0, 0.0), (50.0, 0.0));
    rxn.above_label = Some(RichText::from_markup("**Ru(bpy)_3(PF_6)_2** (2 mol%)"));
    rxn.below_label = Some(RichText::from_markup("MeCN, *hv* (450 nm), 25 °C"));
    rxn.above_offset_pt = 3.0;
    rxn.below_offset_pt = 2.0;

    // Asymmetric full-head curved mechanism arrow.
    let mut mech = arrow(2, ArrowKind::CurvedMechanism, (-40.0, 12.0), (-15.0, 18.0));
    mech.control = Some(Point2D::new(-32.0, 34.0));

    // Half-head fishhook curving counter-clockwise (HalfLeft) and clockwise (HalfRight).
    let mut fish_left = arrow(3, ArrowKind::CurvedFishhook, (10.0, -25.0), (45.0, -25.0));
    fish_left.control = Some(Point2D::new(27.5, -10.0));
    let mut fish_right = arrow(4, ArrowKind::CurvedFishhook, (10.0, -40.0), (45.0, -40.0));
    fish_right.control = Some(Point2D::new(27.5, -56.0));

    let mut byp = arrow(5, ArrowKind::CurvedByproduct, (20.0, 0.0), (45.0, -18.0));
    byp.above_label = Some(RichText::from_markup("–CO_2"));

    s.arrows = vec![rxn, mech, fish_left, fish_right, byp];
    s.validate().unwrap();

    // CDXML round-trip: exact curved control points, fishhook head styles, and step conditions.
    let xml = export_cdxml(&s).expect("export arrows CDXML");
    assert!(xml.contains("ArrowheadHead=\"HalfLeft\""), "{xml}");
    assert!(xml.contains("ArrowheadHead=\"HalfRight\""), "{xml}");
    assert!(xml.contains("ReactionStepObjectsAboveArrow="), "{xml}");
    assert!(xml.contains("ReactionStepObjectsBelowArrow="), "{xml}");
    let rt_cdxml = import_cdxml(&xml).expect("import arrows CDXML");
    assert_scene("arrows.cdxml", &project_cdxml(&s), &rt_cdxml, false, CDXML_TOL);
    assert!(
        rt_cdxml.text_boxes.is_empty(),
        "reaction conditions must attach to arrows rather than leaking into text_boxes"
    );

    // CDX round-trip.
    let bytes = export_cdx(&s).expect("export arrows CDX");
    let rt_cdx = import_cdx(&bytes).expect("import arrows CDX");
    assert_scene("arrows.cdx", &project_cdx(&s), &rt_cdx, true, CDX_TOL);
    assert!(rt_cdx.text_boxes.is_empty());

    // Foreign CDXML with superseded legacy `<graphic>` arrows must NEVER double-import,
    // must reconstruct curved control from AngularSize alone, and must follow `<step>`
    // references pointing to the legacy superseded graphic ID.
    let foreign_superseded_xml = r#"<?xml version="1.0" encoding="UTF-8"?>
<CDXML>
  <page id="1">
    <graphic id="30" SupersededBy="31" GraphicType="Line" ArrowType="RetroSynthetic" BoundingBox="200 100 140 100"/>
    <arrow id="31" Head3D="200 100 0" Tail3D="140 100 0" ArrowheadHead="Full" ArrowheadType="Angle" ShaftSpacing="3"/>
    <graphic id="32" SupersededBy="33" GraphicType="Arc" ArrowType="HalfHead" BoundingBox="180 60 160 80" AngularSize="72"/>
    <arrow id="33" Head3D="180 60 0" Tail3D="140 60 0" ArrowheadHead="HalfLeft" ArrowheadType="Solid" AngularSize="-72"/>
    <t id="40" p="170 88"><s size="9">1. NaBH</s><s size="9" face="32">4</s></t>
    <t id="41" p="170 112"><s size="9">2. H</s><s size="9" face="32">3</s><s size="9">O</s><s size="9" face="64">+</s></t>
    <scheme id="50">
      <step id="51" ReactionStepArrows="30" ReactionStepObjectsAboveArrow="40" ReactionStepObjectsBelowArrow="41"/>
    </scheme>
  </page>
</CDXML>"#;
    let foreign = import_cdxml(foreign_superseded_xml).expect("import foreign superseded CDXML");
    assert_eq!(
        foreign.arrows.len(),
        2,
        "superseded legacy <graphic> arrows must never be double-imported"
    );
    assert_eq!(foreign.arrows[0].kind, ArrowKind::Retrosynthetic);
    assert_eq!(
        foreign.arrows[0]
            .above_label
            .as_ref()
            .map(RichText::plain_text)
            .as_deref(),
        Some("1. NaBH4")
    );
    assert_eq!(
        foreign.arrows[0]
            .below_label
            .as_ref()
            .map(RichText::plain_text)
            .as_deref(),
        Some("2. H3O+")
    );
    assert!(foreign.text_boxes.is_empty());
    assert_eq!(foreign.arrows[1].kind, ArrowKind::CurvedFishhook);
    let ctrl = foreign.arrows[1]
        .control
        .expect("AngularSize must reconstruct curved control point");
    assert!(
        (ctrl.y - foreign.arrows[1].start.y).abs() > 2.0,
        "curved fishhook control point must bulge off the chord: {ctrl:?}"
    );

    // Direct `conditions_above` / `conditions_below` attributes on CDXML arrows also import.
    let direct_cond_xml = r#"<CDXML><page id="1">
      <graphic id="10" GraphicType="Line" ArrowType="FullHead" BoundingBox="200 100 140 100"
               conditions_above="TFA, DCM" conditions_below="0 to 25 °C, 2 h"/>
    </page></CDXML>"#;
    let direct = import_cdxml(direct_cond_xml).expect("import direct conditions attrs");
    assert_eq!(
        direct.arrows[0].above_label.as_ref().map(RichText::plain_text).as_deref(),
        Some("TFA, DCM")
    );
    assert_eq!(
        direct.arrows[0].below_label.as_ref().map(RichText::plain_text).as_deref(),
        Some("0 to 25 °C, 2 h")
    );
}

#[test]
fn foreign_cdx_reaction_step_conditions_import_cleanly() {
    // Hand-assembled CDX using standard `OBJ_REACTION_SCHEME` (0x800D) / `OBJ_REACTION_STEP`
    // (0x800E) with `0x0C04`/`0x0C05`/`0x0C06` and NO BondSmith `Extension::ArrowLabel`.
    let arrow_box = [100i32 << 16, 200 << 16, 100 << 16, 140 << 16]
        .map(i32::to_le_bytes)
        .concat();
    let legacy_arrow = object(
        0x8007,
        30,
        &[
            prop(0x0204, &arrow_box),
            prop(0x0A00, &1u16.to_le_bytes()),
            prop(0x0A02, &2u16.to_le_bytes()),
        ],
    );
    let above_txt = object(0x8006, 40, &[position(170, 88), prop(0x0700, b"\0\0H2, Pd/C")]);
    let below_txt = object(0x8006, 41, &[position(170, 112), prop(0x0700, b"\0\0EtOH, rt")]);
    let step = object(
        0x800E,
        51,
        &[
            prop(0x0C04, &30u32.to_le_bytes()),
            prop(0x0C05, &40u32.to_le_bytes()),
            prop(0x0C06, &41u32.to_le_bytes()),
        ],
    );
    let scheme_obj = object(0x800D, 50, &[step]);
    let bytes = document(&[legacy_arrow, above_txt, below_txt, scheme_obj]);

    let g = import_cdx(&bytes).expect("import foreign CDX reaction step");
    assert_eq!(g.arrows.len(), 1);
    assert!(g.text_boxes.is_empty());
    assert_eq!(
        g.arrows[0].above_label.as_ref().map(RichText::plain_text).as_deref(),
        Some("H2, Pd/C")
    );
    assert_eq!(
        g.arrows[0].below_label.as_ref().map(RichText::plain_text).as_deref(),
        Some("EtOH, rt")
    );
}

#[test]
fn extended_bonds_wavy_dative_undercut_bold_wedged_hashed_round_trip() {
    // Organometallic + stereochemical complex exercising every extended bond style.
    let mut s = scene(
        vec![
            atom(1, "Pd", 0.0, 0.0),
            atom(2, "P", -L, 0.0),
            atom(3, "N", L, 0.0),
            atom(4, "C", 0.0, L),
            atom(5, "C", L, L),
            atom(6, "C", 2.0 * L, L),
            atom(7, "C", 2.0 * L, 0.0),
            atom(8, "O", 3.0 * L, 0.0),
            atom(9, "H", 3.0 * L, L),
        ],
        vec![
            // Dative P -> Pd backed by an explicit SceneBond (also reversed in SceneBond to test
            // that CoordinationBond::Dative enforces donor -> metal direction).
            bond(1, 1, 2, BondOrder::Single),
            // Solid wedge, hashed wedge, wavy single, wavy double, bold, front undercut.
            stereo(2, 1, 4, BondStereo::SolidWedge),
            stereo(3, 4, 5, BondStereo::HashedWedge),
            stereo(4, 5, 6, BondStereo::Wavy),
            {
                let mut db = bond(5, 6, 7, BondOrder::Double);
                db.stereo = BondStereo::Wavy;
                db
            },
            stereo(6, 7, 8, BondStereo::Bold),
            stereo(7, 4, 7, BondStereo::FrontUndercut),
        ],
    );
    // Attach two dative bonds (one overlapping SceneBond 1, one standalone N -> Pd) and one
    // dotted zero-order H-bond O...H.
    set_scene_coordination_bonds(
        &mut s,
        &[
            CoordinationBond::dative(AtomId(2), AtomId(1)),
            CoordinationBond::dative(AtomId(3), AtomId(1)),
            CoordinationBond::zero_order(AtomId(8), AtomId(9), ZeroOrderStyle::Dotted),
        ],
    );

    // 1. CDXML round-trip
    let xml = export_cdxml(&s).expect("export extended bonds CDXML");
    assert!(xml.contains("Order=\"dative\""), "{xml}");
    assert!(xml.contains("Display=\"Wavy\""), "{xml}");
    assert!(xml.contains("Display=\"Bold\""), "{xml}");
    assert!(xml.contains("Display=\"WedgeBegin\""), "{xml}");
    assert!(xml.contains("Display=\"WedgedHashBegin\""), "{xml}");
    assert!(xml.contains("bsDisplay=\"front_undercut\""), "{xml}");
    let rt_xml = import_cdxml(&xml).expect("import extended bonds CDXML");
    let xml_coords = scene_coordination_bonds(&rt_xml);
    assert_eq!(xml_coords.len(), 3, "expected 2 dative + 1 zero-order in CDXML: {xml_coords:?}");
    let dative_pairs_xml: Vec<(&str, &str)> = xml_coords
        .iter()
        .filter_map(|cb| match *cb {
            CoordinationBond::Dative {
                from_atom,
                to_metal,
            } => Some((
                rt_xml.atom(from_atom).unwrap().element.as_str(),
                rt_xml.atom(to_metal).unwrap().element.as_str(),
            )),
            _ => None,
        })
        .collect();
    assert_eq!(dative_pairs_xml, vec![("P", "Pd"), ("N", "Pd")]);
    assert!(xml_coords.iter().any(|cb| matches!(
        cb,
        CoordinationBond::ZeroOrder {
            style: ZeroOrderStyle::Dotted,
            ..
        }
    )));
    assert!(rt_xml.bonds.iter().any(|b| b.stereo == BondStereo::FrontUndercut));
    assert!(rt_xml.bonds.iter().any(|b| b.stereo == BondStereo::Bold));
    assert!(rt_xml.bonds.iter().any(|b| b.stereo == BondStereo::SolidWedge));
    assert!(rt_xml.bonds.iter().any(|b| b.stereo == BondStereo::HashedWedge));
    assert!(
        rt_xml
            .bonds
            .iter()
            .any(|b| b.order == BondOrder::Single && b.stereo == BondStereo::Wavy)
    );
    assert!(
        rt_xml
            .bonds
            .iter()
            .any(|b| b.order == BondOrder::Double && b.stereo == BondStereo::Wavy)
    );

    // 2. Binary CDX round-trip
    let cdx_bytes = export_cdx(&s).expect("export extended bonds CDX");
    let rt_cdx = import_cdx(&cdx_bytes).expect("import extended bonds CDX");
    let cdx_coords = scene_coordination_bonds(&rt_cdx);
    assert_eq!(cdx_coords.len(), 3, "expected 2 dative + 1 zero-order in CDX: {cdx_coords:?}");
    let dative_pairs_cdx: Vec<(&str, &str)> = cdx_coords
        .iter()
        .filter_map(|cb| match *cb {
            CoordinationBond::Dative {
                from_atom,
                to_metal,
            } => Some((
                rt_cdx.atom(from_atom).unwrap().element.as_str(),
                rt_cdx.atom(to_metal).unwrap().element.as_str(),
            )),
            _ => None,
        })
        .collect();
    assert_eq!(dative_pairs_cdx, vec![("P", "Pd"), ("N", "Pd")]);
    assert!(rt_cdx.bonds.iter().any(|b| b.stereo == BondStereo::FrontUndercut));
    assert!(rt_cdx.bonds.iter().any(|b| b.stereo == BondStereo::Bold));
    assert!(rt_cdx.bonds.iter().any(|b| b.stereo == BondStereo::SolidWedge));
    assert!(rt_cdx.bonds.iter().any(|b| b.stereo == BondStereo::HashedWedge));
    assert!(
        rt_cdx
            .bonds
            .iter()
            .any(|b| b.order == BondOrder::Double && b.stereo == BondStereo::Wavy)
    );

    // 3. MOL V3000 round-trip (dative = bond type 9, zero-order = bond type 10, wedge/hash/wavy)
    let v3000 = export_mol_v3000(&s).expect("export extended bonds V3000");
    assert!(v3000.contains("M  V30 1 9 2 1\n"), "expected dative P->Pd type 9:\n{v3000}");
    assert!(v3000.contains(" 9 3 1\n"), "expected standalone dative N->Pd type 9:\n{v3000}");
    assert!(v3000.contains(" 10 8 9\n"), "expected zero-order type 10:\n{v3000}");
    let rt_v3 = import_mol_v3000(&v3000).expect("import extended bonds V3000");
    let v3_coords = scene_coordination_bonds(&rt_v3);
    assert_eq!(v3_coords.len(), 3);
    assert_eq!(
        v3_coords[0],
        CoordinationBond::dative(AtomId(2), AtomId(1))
    );
    assert_eq!(
        v3_coords[1],
        CoordinationBond::dative(AtomId(3), AtomId(1))
    );
    assert!(matches!(v3_coords[2], CoordinationBond::ZeroOrder { .. }));
    assert!(rt_v3.bonds.iter().any(|b| b.stereo == BondStereo::SolidWedge));
    assert!(rt_v3.bonds.iter().any(|b| b.stereo == BondStereo::HashedWedge));
    assert!(
        rt_v3
            .bonds
            .iter()
            .any(|b| b.order == BondOrder::Single && b.stereo == BondStereo::Wavy)
    );
    assert!(
        rt_v3
            .bonds
            .iter()
            .any(|b| b.order == BondOrder::Double && b.stereo == BondStereo::Wavy)
    );

    // 4. MOL V2000 degrades dative/zero-order cleanly to valid V2000 single bonds while keeping
    //    wedge, hash, and single/double wavy stereo codes.
    let v2000 = export_mol_v2000(&s).expect("export extended bonds V2000");
    let rt_v2 = import_mol_v2000(&v2000).expect("import extended bonds V2000");
    assert_eq!(rt_v2.atoms.len(), s.atoms.len());
    assert!(rt_v2.bonds.iter().any(|b| b.stereo == BondStereo::SolidWedge));
    assert!(rt_v2.bonds.iter().any(|b| b.stereo == BondStereo::HashedWedge));
    assert!(
        rt_v2
            .bonds
            .iter()
            .any(|b| b.order == BondOrder::Single && b.stereo == BondStereo::Wavy)
    );
    assert!(
        rt_v2
            .bonds
            .iter()
            .any(|b| b.order == BondOrder::Double && b.stereo == BondStereo::Wavy)
    );

    // 5. Foreign CDXML `CrossingBonds` attribute maps cleanly to `BondStereo::FrontUndercut`.
    let crossing_xml = r#"<CDXML><page id="1"><fragment id="2">
      <n id="1" p="0 0"/><n id="2" p="14.4 14.4"/>
      <n id="3" p="0 14.4"/><n id="4" p="14.4 0"/>
      <b id="10" B="1" E="2" CrossingBonds="11"/>
      <b id="11" B="3" E="4"/>
    </fragment></page></CDXML>"#;
    let g_cross = import_cdxml(crossing_xml).expect("import CrossingBonds CDXML");
    assert_eq!(g_cross.bonds[0].stereo, BondStereo::FrontUndercut);
    assert_eq!(g_cross.bonds[1].stereo, BondStereo::None);
}

#[test]
fn polymer_markush_brackets_and_v3000_sgroups_round_trip() {
    // HO-[CH2-CH2-O]-H (PEG repeat unit) + Markush curly bracket on second segment.
    let mut s = scene(
        vec![
            atom(1, "O", 0.0, 0.0),
            atom(2, "C", L, 0.0),
            atom(3, "C", 2.0 * L, 0.0),
            atom(4, "O", 3.0 * L, 0.0),
            atom(5, "C", 4.0 * L, 0.0),
            atom(6, "H", 5.0 * L, 0.0),
        ],
        vec![
            bond(1, 1, 2, BondOrder::Single),
            bond(2, 2, 3, BondOrder::Single),
            bond(3, 3, 4, BondOrder::Single),
            bond(4, 4, 5, BondOrder::Single),
            bond(5, 5, 6, BondOrder::Single),
        ],
    );

    let peg = PolymerBracket::new(
        "peg_sru",
        BracketKind::Square,
        "n",
        vec![AtomId(2), AtomId(3), AtomId(4)],
        vec![BondId(1), BondId(4)],
    )
    .with_pattern(RepeatPattern::HeadToTail)
    .with_repeat_count_hint(15.0);

    let markush = PolymerBracket::new(
        "mk_cap",
        BracketKind::Curly,
        "0-3",
        vec![AtomId(5)],
        vec![BondId(4), BondId(5)],
    )
    .with_pattern(RepeatPattern::Markush)
    .with_connectivity(PolymerConnectivity::HeadToHead)
    .with_superscript("R1");

    let expected_brackets = vec![peg.clone(), markush.clone()];
    set_scene_polymer_brackets(&mut s, &expected_brackets);

    // 1. MOL V3000 S-group round-trip via chem_ext::{format,parse}_v3000_sgroup_block_for_scene.
    let v3000 = export_mol_v3000(&s).expect("export polymer V3000");
    assert!(v3000.contains("M  V30 COUNTS 6 5 2 0 0\n"), "{v3000}");
    assert!(v3000.contains("M  V30 BEGIN SGROUP\n"), "{v3000}");
    assert!(v3000.contains("M  V30 END SGROUP\n"), "{v3000}");
    let rt_v3 = import_mol_v3000(&v3000).expect("import polymer V3000");
    assert_eq!(scene_polymer_brackets(&rt_v3), expected_brackets);

    // 2. SDF auto-selects V3000 so polymer S-groups survive SDF export/import.
    let sdf = export_sdf(&[(&s, "PEG_polymer", &[])]).expect("export polymer SDF");
    assert!(sdf.contains("V3000"), "polymer SDF must upgrade to V3000");
    let sdf_records = import_sdf(&sdf).expect("import polymer SDF");
    assert_eq!(sdf_records.len(), 1);
    assert_eq!(scene_polymer_brackets(&sdf_records[0].1), expected_brackets);

    // 3. CDXML `<bracketedgroup>` + `<graphic GraphicType="Bracket">` round-trip.
    let xml = export_cdxml(&s).expect("export polymer CDXML");
    assert!(xml.contains("GraphicType=\"Bracket\""), "{xml}");
    assert!(xml.contains("BracketType=\"SquarePair\""), "{xml}");
    assert!(xml.contains("BracketType=\"CurlyPair\""), "{xml}");
    assert!(xml.contains("<bracketedgroup"), "{xml}");
    assert!(xml.contains("<crossingbond"), "{xml}");
    let rt_xml = import_cdxml(&xml).expect("import polymer CDXML");
    assert_eq!(scene_polymer_brackets(&rt_xml), expected_brackets);

    // 4. Binary CDX `OBJ_BRACKETED_GROUP` round-trip.
    let cdx_bytes = export_cdx(&s).expect("export polymer CDX");
    let rt_cdx = import_cdx(&cdx_bytes).expect("import polymer CDX");
    assert_eq!(scene_polymer_brackets(&rt_cdx), expected_brackets);

    // 5. Foreign standalone CDXML `<graphic GraphicType="Bracket">` (without `<bracketedgroup>`)
    //    encloses atoms inside its BoundingBox and infers crossing bonds cleanly.
    let standalone_bracket_xml = r#"<CDXML><page id="1">
      <fragment id="2">
        <n id="10" p="0 0" Element="8"/>
        <n id="11" p="14.4 0"/>
        <n id="12" p="28.8 0"/>
        <n id="13" p="43.2 0" Element="8"/>
        <b id="20" B="10" E="11"/>
        <b id="21" B="11" E="12"/>
        <b id="22" B="12" E="13"/>
      </fragment>
      <graphic id="30" GraphicType="Bracket" BracketType="RoundPair" BoundingBox="10 -6 33 6" SRULabel="m"/>
    </page></CDXML>"#;
    let rt_standalone = import_cdxml(standalone_bracket_xml).expect("import standalone bracket");
    let sb = scene_polymer_brackets(&rt_standalone);
    assert_eq!(sb.len(), 1);
    assert_eq!(sb[0].kind, BracketKind::Round);
    assert_eq!(sb[0].repeat_label, "m");
    assert_eq!(sb[0].atom_ids, vec![AtomId(2), AtomId(3)]);
    assert_eq!(sb[0].crossed_bond_ids, vec![BondId(1), BondId(3)]);
    assert!(sb[0].validate_against_scene(&rt_standalone).is_ok());
}

#[test]
fn ring_fills_and_highlights_round_trip_cdxml_and_cdx() {
    // Two fused 6-membered rings (naphthalene skeleton) with two translucent ring fills.
    let mut s = aromatic();
    s.ring_fills = vec![
        RingFill {
            id: RingFillId(1),
            atom_ids: vec![
                AtomId(1),
                AtomId(2),
                AtomId(3),
                AtomId(4),
                AtomId(5),
                AtomId(6),
            ],
            fill_hex: "#7C3AED".into(),
            opacity: 0.18,
        },
        RingFill {
            id: RingFillId(2),
            atom_ids: vec![
                AtomId(7),
                AtomId(8),
                AtomId(9),
                AtomId(10),
                AtomId(11),
                AtomId(12),
            ],
            fill_hex: "#0F766E".into(),
            opacity: 0.35,
        },
    ];
    s.validate().unwrap();

    // CDXML round-trip via `<coloredmoleculararea bgcolor="..." BasisObjects="..." bsOpacity="..."/>`.
    let xml = export_cdxml(&s).expect("export ring fills CDXML");
    assert!(xml.contains("<coloredmoleculararea"), "{xml}");
    assert!(xml.contains("BasisObjects="), "{xml}");
    assert!(xml.contains("bgcolor="), "{xml}");
    let rt_xml = import_cdxml(&xml).expect("import ring fills CDXML");
    assert_scene("ring_fills.cdxml", &project_cdxml(&s), &rt_xml, false, CDXML_TOL);

    // Binary CDX round-trip.
    let cdx_bytes = export_cdx(&s).expect("export ring fills CDX");
    let rt_cdx = import_cdx(&cdx_bytes).expect("import ring fills CDX");
    assert_scene("ring_fills.cdx", &project_cdx(&s), &rt_cdx, true, CDX_TOL);

    // Foreign CDXML `<graphic GraphicType="ColoredMolecularArea" BasisObjects="<bond_ids>"/>`
    // reconstructs the ring atoms in cyclic polygon order.
    let foreign_area_xml = r#"<CDXML>
      <colortable>
        <color r="1" g="1" b="1"/>
        <color r="0" g="0" b="0"/>
        <color r="0.4863" g="0.2275" b="0.9294"/>
      </colortable>
      <page id="1">
        <fragment id="2">
          <n id="101" p="0 0"/>
          <n id="102" p="14.4 0"/>
          <n id="103" p="21.6 12.47"/>
          <n id="104" p="14.4 24.94"/>
          <n id="105" p="0 24.94"/>
          <n id="106" p="-7.2 12.47"/>
          <b id="201" B="101" E="102" Order="2"/>
          <b id="202" B="102" E="103"/>
          <b id="203" B="103" E="104" Order="2"/>
          <b id="204" B="104" E="105"/>
          <b id="205" B="105" E="106" Order="2"/>
          <b id="206" B="106" E="101"/>
        </fragment>
        <graphic id="300" GraphicType="ColoredMolecularArea" BasisObjects="201 202 203 204 205 206" bgcolor="4"/>
      </page>
    </CDXML>"#;
    let rt_foreign = import_cdxml(foreign_area_xml).expect("import foreign ColoredMolecularArea");
    assert_eq!(rt_foreign.ring_fills.len(), 1);
    assert_eq!(rt_foreign.ring_fills[0].fill_hex, "#7c3aed");
    assert_eq!(
        rt_foreign.ring_fills[0].atom_ids,
        vec![AtomId(1), AtomId(2), AtomId(3), AtomId(4), AtomId(5), AtomId(6)]
    );
}

#[test]
fn v3000_enhanced_stereo_collection_round_trip_and_sparse_ids() {
    let mut s = scene(
        vec![
            atom(1, "C", 0.0, 0.0),
            atom(2, "C", L, 0.0),
            atom(3, "C", 2.0 * L, 0.0),
            atom(4, "O", 0.0, L),
            atom(5, "N", L, L),
            atom(6, "F", 2.0 * L, L),
        ],
        vec![
            bond(1, 1, 2, BondOrder::Single),
            bond(2, 2, 3, BondOrder::Single),
            stereo(3, 1, 4, BondStereo::SolidWedge),
            stereo(4, 2, 5, BondStereo::HashedWedge),
            stereo(5, 3, 6, BondStereo::SolidWedge),
        ],
    );
    let groups = vec![
        EnhancedStereoGroup::abs(vec![AtomId(1)]),
        EnhancedStereoGroup::or(1, vec![AtomId(2)]),
        EnhancedStereoGroup::and(2, vec![AtomId(3)]),
    ];
    set_scene_enhanced_stereo(&mut s, &groups);

    // 1. MOL V3000 emits standard CTfile STEREL / STERAC collections and round-trips.
    let v3000 = export_mol_v3000(&s).expect("export V3000 enhanced stereo");
    assert!(v3000.contains("M  V30 BEGIN COLLECTION\n"), "{v3000}");
    assert!(v3000.contains("M  V30 MDLV30/STEABS ATOMS=(1 1)\n"), "{v3000}");
    assert!(v3000.contains("M  V30 MDLV30/STEREL1 ATOMS=(1 2)\n"), "{v3000}");
    assert!(v3000.contains("M  V30 MDLV30/STERAC2 ATOMS=(1 3)\n"), "{v3000}");
    assert!(v3000.contains("M  V30 END COLLECTION\n"), "{v3000}");
    let rt = import_mol_v3000(&v3000).expect("import V3000 enhanced stereo");
    assert_eq!(scene_enhanced_stereo(&rt), groups);

    // 2. SDF auto-selects V3000 when enhanced stereo is present.
    let sdf = export_sdf(&[(&s, "chiral_triad", &[])]).expect("export enhanced stereo SDF");
    assert!(sdf.contains("V3000"), "enhanced stereo SDF must upgrade to V3000");
    let sdf_rt = import_sdf(&sdf).expect("import enhanced stereo SDF");
    assert_eq!(scene_enhanced_stereo(&sdf_rt[0].1), groups);

    // 3. Sparse / non-sequential V3000 atom IDs (`10, 20, 30`) and legacy STEOR/STEAND aliases.
    let sparse_v3000 = "\
sparse_stereo
  BondSmit          2D

  0  0  0     0  0            999 V3000
M  V30 BEGIN CTAB
M  V30 COUNTS 3 2 0 0 0
M  V30 BEGIN ATOM
M  V30 10 C 0.0000 0.0000 0 0
M  V30 20 C 1.5000 0.0000 0 0
M  V30 30 O 3.0000 0.0000 0 0
M  V30 END ATOM
M  V30 BEGIN BOND
M  V30 100 1 10 20 CFG=1
M  V30 200 1 20 30 CFG=3
M  V30 END BOND
M  V30 BEGIN COLLECTION
M  V30 MDLV30/STEOR1 ATOMS=(1 10)
M  V30 MDLV30/STEAND2 ATOMS=(1 20)
M  V30 END COLLECTION
M  V30 END CTAB
M  END
";
    let rt_sparse = import_mol_v3000(sparse_v3000).expect("import sparse V3000 stereo");
    assert_eq!(
        scene_enhanced_stereo(&rt_sparse),
        vec![
            EnhancedStereoGroup {
                kind: EnhancedStereoKind::Or { group_id: 1 },
                atom_ids: vec![AtomId(10)],
            },
            EnhancedStereoGroup {
                kind: EnhancedStereoKind::And { group_id: 2 },
                atom_ids: vec![AtomId(20)],
            },
        ]
    );
}

#[test]
fn v3000_sgroup_maps_sparse_atom_ids_and_expands_bracketed_superatoms() {
    // 1. Sparse/non-sequential V3000 atom & bond indices in BEGIN SGROUP map via atom_id_map.
    let sparse_sgroup = "\
sparse_sru
  BondSmit          2D

  0  0  0     0  0            999 V3000
M  V30 BEGIN CTAB
M  V30 COUNTS 4 3 1 0 0
M  V30 BEGIN ATOM
M  V30 10 O 0.0000 0.0000 0 0
M  V30 20 C 1.5000 0.0000 0 0
M  V30 30 C 3.0000 0.0000 0 0
M  V30 40 O 4.5000 0.0000 0 0
M  V30 END ATOM
M  V30 BEGIN BOND
M  V30 101 1 10 20
M  V30 102 1 20 30
M  V30 103 1 30 40
M  V30 END BOND
M  V30 BEGIN SGROUP
M  V30 1 SRU 1 ATOMS=(2 20 30) XBONDS=(2 101 103) CONNECT=HT LABEL=n BRKTYP=BRACKET
M  V30 END SGROUP
M  V30 END CTAB
M  END
";
    let rt_sparse = import_mol_v3000(sparse_sgroup).expect("sparse V3000 SGROUP must import");
    let brackets = scene_polymer_brackets(&rt_sparse);
    assert_eq!(brackets.len(), 1);
    assert_eq!(brackets[0].atom_ids, vec![AtomId(20), AtomId(30)]);
    assert_eq!(brackets[0].crossed_bond_ids, vec![BondId(1), BondId(3)]);
    brackets[0]
        .validate_against_scene(&rt_sparse)
        .expect("sparse SGROUP bracket must validate against imported scene");

    // 2. Bracket enclosing a collapsed superatom expands ALL internal superatom atoms into ATOMS=(...).
    let mut s = scene(
        vec![
            atom(1, "O", 0.0, 0.0),
            atom(2, "C", L, 0.0),
            atom(3, "*", L, L), // Collapsed OMe superatom inside the bracket
            atom(4, "O", 2.0 * L, 0.0),
        ],
        vec![
            bond(1, 1, 2, BondOrder::Single),
            bond(2, 2, 3, BondOrder::Single),
            bond(3, 2, 4, BondOrder::Single),
        ],
    );
    s.superatoms.push(SuperatomGroup {
        id: SuperatomId(1),
        attachment_atom: AtomId(3),
        display_formula: "OMe".to_owned(),
        collapsed: true,
        auto_rtl: true,
        internal_subgraph: SuperatomSubgraph {
            atoms: vec![atom(101, "O", 0.0, 0.0), atom(102, "C", 0.0, L)],
            bonds: vec![bond(101, 101, 102, BondOrder::Single)],
            internal_attachment_atom: AtomId(101),
        },
    });
    let bracket = PolymerBracket::new(
        "sru_sup",
        BracketKind::Square,
        "n",
        vec![AtomId(2), AtomId(3)],
        vec![BondId(1), BondId(3)],
    );
    set_scene_polymer_brackets(&mut s, &[bracket]);

    let v3000 = export_mol_v3000(&s).expect("export bracketed superatom V3000");
    // Expanded Ctab has 5 atoms: 1=O, 2=C, 3=O(OMe), 4=C(OMe), 5=O.
    // Bracket must include C (2) AND BOTH expanded OMe atoms (3, 4) -> ATOMS=(3 2 3 4)!
    assert!(
        v3000.contains("ATOMS=(3 2 3 4)"),
        "expected expanded superatom atoms in V3000 SGROUP:\n{v3000}"
    );
    let rt_sup = import_mol_v3000(&v3000).expect("re-import bracketed superatom V3000");
    let rt_brackets = scene_polymer_brackets(&rt_sup);
    assert_eq!(rt_brackets.len(), 1);
    assert_eq!(rt_brackets[0].atom_ids, vec![AtomId(2), AtomId(3), AtomId(4)]);
    rt_brackets[0]
        .validate_against_scene(&rt_sup)
        .expect("expanded superatom bracket must validate cleanly");
}

#[test]
fn bracket_graphics_count_is_capped_in_cdxml_and_cdx() {
    assert_eq!(MAX_BRACKETS, 256);

    // 1. CDXML with MAX_BRACKETS + 1 `<graphic GraphicType="Bracket">` elements must fail cleanly.
    let mut xml = String::from("<CDXML><page id=\"1\"><fragment id=\"2\"><n id=\"3\" p=\"0 0\"/></fragment>");
    for i in 0..=MAX_BRACKETS {
        xml.push_str(&format!(
            "<graphic id=\"{}\" GraphicType=\"Bracket\" BoundingBox=\"-10 -10 10 10\"/>",
            100 + i
        ));
    }
    xml.push_str("</page></CDXML>");
    assert!(matches!(
        import_cdxml(&xml),
        Err(ImportError::ResourceLimitExceeded(_))
    ));

    // 2. Binary CDX with MAX_BRACKETS + 1 bracket graphics (`OBJ_GRAPHIC`, `PROP_GRAPHIC_TYPE = 6`).
    let mut children = Vec::with_capacity(MAX_BRACKETS + 2);
    children.push(object(0x8003, 2, &[node(3, 0, 0, &[])]));
    for i in 0..=MAX_BRACKETS {
        children.push(object(
            0x8007,
            (100 + i) as u32,
            &[prop(0x0A00, &6u16.to_le_bytes())],
        ));
    }
    let cdx_bytes = [&HEADER[..], &object(0x8001, 1, &children), &[0, 0]].concat();
    assert_limited("excessive CDX bracket graphics", &cdx_bytes);
}

#[test]
fn red10_p1_3_cdx_zero_order_hydrogen_bond_exports_and_imports_0x4000() {
    // 1. Export ZeroOrder (Dashed & Dotted) -> binary CDX must emit `PROP_BOND_ORDER = 0x4000`
    //    (`kCDXBondOrder_Hydrogen`) and round-trip cleanly.
    let mut s = SceneGraph::new(DEFAULT_STYLE_ID);
    s.atoms.extend([
        atom(1, "O", 0.0, 0.0),
        atom(2, "H", L, 0.0),
        atom(3, "O", 2.0 * L, 0.0),
        atom(4, "H", 3.0 * L, 0.0),
    ]);
    s.bonds.extend([
        bond(1, 1, 2, BondOrder::Single),
        bond(2, 2, 3, BondOrder::Single),
        bond(3, 3, 4, BondOrder::Single),
    ]);
    set_scene_coordination_bonds(
        &mut s,
        &[
            CoordinationBond::zero_order(AtomId(2), AtomId(3), ZeroOrderStyle::Dashed),
            CoordinationBond::zero_order(AtomId(3), AtomId(4), ZeroOrderStyle::Dotted),
        ],
    );

    let cdx_bytes = export_cdx(&s).expect("export CDX with zero-order bonds");
    // `PROP_BOND_ORDER` (0x0600 LE), length 2 (0x0002 LE), value `kCDXBondOrder_Hydrogen` (0x4000 LE).
    let expected_prop = [0x00u8, 0x06, 0x02, 0x00, 0x00, 0x40];
    let count = cdx_bytes
        .windows(expected_prop.len())
        .filter(|w| *w == expected_prop)
        .count();
    assert_eq!(count, 2, "both zero-order bonds must emit PROP_BOND_ORDER 0x4000");

    let rt = import_cdx(&cdx_bytes).expect("re-import CDX zero-order bonds");
    let rt_coords = scene_coordination_bonds(&rt);
    assert_eq!(rt_coords.len(), 2);
    assert!(rt_coords.iter().any(|cb| matches!(
        cb,
        CoordinationBond::ZeroOrder {
            style: ZeroOrderStyle::Dashed,
            ..
        }
    )));
    assert!(rt_coords.iter().any(|cb| matches!(
        cb,
        CoordinationBond::ZeroOrder {
            style: ZeroOrderStyle::Dotted,
            ..
        }
    )));

    // 2. Foreign binary CDX (no BondSmith extension) with `PROP_BOND_ORDER = 0x4000` must import
    //    cleanly as `CoordinationBond::ZeroOrder` (display 13 -> Dotted, default -> Dashed).
    let foreign_cdx = fragment(&[
        node(1, 0, 0, &[]),
        node(2, 14, 0, &[]),
        node(3, 28, 0, &[]),
        link(10, 1, 2, &[prop(0x0600, &0x4000u16.to_le_bytes())]),
        link(
            11,
            2,
            3,
            &[
                prop(0x0600, &0x4000u16.to_le_bytes()),
                prop(0x0601, &13u16.to_le_bytes()),
            ],
        ),
    ]);
    let imported = import_cdx(&foreign_cdx).expect("foreign 0x4000 hydrogen bond must import");
    let coords = scene_coordination_bonds(&imported);
    assert_eq!(coords.len(), 2);
    assert_eq!(imported.bonds[0].stereo, BondStereo::Dashed);
    assert_eq!(imported.bonds[1].stereo, BondStereo::Dashed);
    assert!(matches!(
        coords[0],
        CoordinationBond::ZeroOrder {
            style: ZeroOrderStyle::Dashed,
            ..
        }
    ));
    assert!(matches!(
        coords[1],
        CoordinationBond::ZeroOrder {
            style: ZeroOrderStyle::Dotted,
            ..
        }
    ));
}

#[test]
fn red10_p1_5_cdx_combined_brackets_past_cap_return_resource_limit() {
    // 200 OBJ_BRACKETED_GROUPs + 100 unclaimed GRAPHIC_BRACKETs = 300 > MAX_BRACKETS (256),
    // while each individual vector stays below 256. Must return ResourceLimitExceeded.
    let mut children = Vec::with_capacity(302);
    children.push(object(0x8003, 2, &[node(3, 0, 0, &[])]));
    let enclosed_node = 3u32.to_le_bytes();
    for i in 0..200u32 {
        children.push(object(
            0x8017,
            1000 + i,
            &[prop(0x0A27, &enclosed_node)],
        ));
    }
    // BoundingBox (top, left, bottom, right) in 1/65536 pt around origin (0, 0).
    let mut bbox = Vec::with_capacity(16);
    bbox.extend((-10 * 65_536i32).to_le_bytes());
    bbox.extend((-10 * 65_536i32).to_le_bytes());
    bbox.extend((10 * 65_536i32).to_le_bytes());
    bbox.extend((10 * 65_536i32).to_le_bytes());
    for i in 0..100u32 {
        children.push(object(
            0x8007,
            2000 + i,
            &[prop(0x0A00, &6u16.to_le_bytes()), prop(0x0204, &bbox)],
        ));
    }
    let cdx_bytes = [&HEADER[..], &object(0x8001, 1, &children), &[0, 0]].concat();
    assert_limited("combined CDX bracketed groups + graphics > 256", &cdx_bytes);
}
