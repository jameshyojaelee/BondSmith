//! Converts `chem_rdkit_bridge::Molecule2D` (CoordGen 2D coordinates) into a scaled
//! canonical `chem_model::SceneGraph` matching the target journal style's `fixed_bond_length_pt`.

use chem_model::{
    AtomId, BondId, BondOrder, BondStereo, DoubleBondOffset, JournalStyle, Point2D, SceneAtom,
    SceneBond, SceneGraph,
};
use chem_rdkit_bridge::{BondKind, Molecule2D, WedgeKind};

/// Builds a [`SceneGraph`] from an RDKit/CoordGen [`Molecule2D`], scaling coordinates uniformly
/// so the median bond length matches `style.geometry.fixed_bond_length_pt` (e.g., `14.4 pt` for
/// ACS Journal Style, median error `< 1e-6 pt`).
#[must_use]
pub fn scene_from_molecule_2d(mol: &Molecule2D, style: &JournalStyle) -> SceneGraph {
    let target_len = style.geometry.fixed_bond_length_pt;
    let scale = compute_bond_scale(mol, target_len);

    let mut graph = SceneGraph::new(&style.id);

    for atom in &mol.atoms {
        let mut sa = SceneAtom::new(
            AtomId(u64::from(atom.idx) + 1),
            atom.symbol.clone(),
            atom.x * scale,
            atom.y * scale,
        );
        sa.isotope = (atom.isotope > 0).then_some(atom.isotope);
        sa.formal_charge = atom.formal_charge.clamp(i32::from(i8::MIN), i32::from(i8::MAX)) as i8;
        sa.implicit_h = atom.num_hs.min(u32::from(u8::MAX)) as u8;
        sa.radical_electrons = atom.num_radical_electrons.min(u32::from(u8::MAX)) as u8;
        sa.cip = atom.cip.as_ref().map(|c| String::from(c.clone()));
        graph.atoms.push(sa);
    }

    for bond in &mol.bonds {
        let order = match bond.kind {
            BondKind::Single | BondKind::Dative | BondKind::Zero | BondKind::Hydrogen | BondKind::Other => {
                BondOrder::Single
            }
            BondKind::Double => BondOrder::Double,
            BondKind::Triple => BondOrder::Triple,
            BondKind::Quadruple => BondOrder::Quadruple,
            BondKind::Aromatic => BondOrder::Aromatic,
        };
        let stereo = match bond.wedge {
            WedgeKind::None => BondStereo::None,
            WedgeKind::Wedge => BondStereo::SolidWedge,
            WedgeKind::Hash => BondStereo::HashedWedge,
            WedgeKind::Wavy => BondStereo::Wavy,
        };
        let mut sb = SceneBond::new(
            BondId(u64::from(bond.idx) + 1),
            AtomId(u64::from(bond.begin) + 1),
            AtomId(u64::from(bond.end) + 1),
            order,
        );
        sb.stereo = stereo;
        sb.double_bond_offset = DoubleBondOffset::Auto;
        sb.cip = bond.cip.as_ref().map(|c| String::from(c.clone()));
        graph.bonds.push(sb);
    }

    // Center coordinates gently around origin while preserving exact relative distances.
    if let Some((min, max)) = graph.bounding_box() {
        let cx = (min.x + max.x) * 0.5;
        let cy = (min.y + max.y) * 0.5;
        for a in &mut graph.atoms {
            a.position = Point2D::new(a.position.x - cx, a.position.y - cy);
        }
    }

    graph
}

/// Computes the median Euclidean bond length (in `pt`) of a [`SceneGraph`].
#[must_use]
pub fn median_bond_length_pt(graph: &SceneGraph) -> Option<f64> {
    let mut lengths = Vec::new();
    for b in &graph.bonds {
        if let (Some(a0), Some(a1)) = (graph.atom(b.begin), graph.atom(b.end)) {
            let d = (a1.position.x - a0.position.x).hypot(a1.position.y - a0.position.y);
            if d > 1e-6 {
                lengths.push(d);
            }
        }
    }
    if lengths.is_empty() {
        return None;
    }
    lengths.sort_by(|a, b| a.total_cmp(b));
    let mid = lengths.len() / 2;
    if lengths.len().is_multiple_of(2) {
        Some((lengths[mid - 1] + lengths[mid]) * 0.5)
    } else {
        Some(lengths[mid])
    }
}

fn compute_bond_scale(mol: &Molecule2D, target_len: f64) -> f64 {
    let mut lengths = Vec::new();
    for b in &mol.bonds {
        if let (Some(a0), Some(a1)) = (
            mol.atoms.get(b.begin as usize),
            mol.atoms.get(b.end as usize),
        ) {
            let d = (a1.x - a0.x).hypot(a1.y - a0.y);
            if d > 1e-6 {
                lengths.push(d);
            }
        }
    }
    if lengths.is_empty() {
        return target_len;
    }
    lengths.sort_by(|a, b| a.total_cmp(b));
    let mid = lengths.len() / 2;
    let median = if lengths.len().is_multiple_of(2) {
        (lengths[mid - 1] + lengths[mid]) * 0.5
    } else {
        lengths[mid]
    };
    if median > 1e-6 {
        target_len / median
    } else {
        target_len
    }
}
