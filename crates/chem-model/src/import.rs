//! Clean-room chemical structure file importers (`MOL` V2000/V3000, multi-record `SDF`, and `CDXML`).
//!
//! All parsers are written from scratch in safe Rust with bounded resource limits so malformed or
//! hostile files return structured [`ImportError`] values without panicking or allocating
//! unbounded memory. Coordinates from connection-table formats (`MOL`/`SDF`) are normalized to
//! the standard 14.4 pt publication bond length and centered near the origin.

use std::collections::{BTreeMap, BTreeSet, VecDeque};

use thiserror::Error;

use crate::chem_ext::{
    BracketKind, CoordinationBond, EnhancedStereoGroup, EnhancedStereoKind, PolymerBracket,
    PolymerConnectivity, RepeatPattern, ZeroOrderStyle, parse_v3000_enhanced_stereo,
    parse_v3000_sgroup_block,
};
use crate::export::{
    bulge_from_sweep, control_from_chord_frame, parse_hex_rgb, set_scene_coordination_bonds,
    set_scene_enhanced_stereo, set_scene_polymer_brackets, sweep_from_bulge,
};
use crate::ids::{ArrowId, AtomId, BondId, RingFillId, SuperatomId, TextBoxId};
use crate::scene::{
    BondOrder, BondStereo, DEFAULT_STYLE_ID, DoubleBondOffset, Point2D, SceneAtom, SceneBond,
    SceneError, SceneGraph, SuperatomGroup, SuperatomSubgraph,
};
use crate::scheme::{
    ArrowKind, RichRun, RichText, RingCrossingBond, RingFill, SchemeArrow, TextAlign, TextBox,
    TextScript,
};

/// Default publication bond length in typographic points (`pt`) used for MOL/SDF scaling.
pub const DEFAULT_IMPORT_BOND_LENGTH_PT: f64 = 14.4;

/// Maximum UTF-8 byte length accepted by any importer (`32 MiB`).
pub const MAX_IMPORT_BYTES: usize = 32 * 1024 * 1024;
/// Maximum number of atoms accepted in a single imported scene.
pub const MAX_IMPORT_ATOMS: usize = 10_000;
/// Maximum number of bonds accepted in a single imported scene.
pub const MAX_IMPORT_BONDS: usize = 20_000;
/// Maximum number of standalone text boxes accepted in a single imported scene.
pub const MAX_IMPORT_TEXT_BOXES: usize = 2_000;
/// Maximum number of reaction/mechanism arrows accepted in a single imported scene.
pub const MAX_IMPORT_ARROWS: usize = 2_000;
/// Maximum number of ring-fill highlights accepted in a single imported scene.
pub const MAX_IMPORT_RING_FILLS: usize = 2_000;
/// Maximum number of polymer/Markush brackets or bracket graphics accepted in a single imported scene.
pub const MAX_BRACKETS: usize = 256;
/// Alias for [`MAX_BRACKETS`].
pub const MAX_IMPORT_BRACKETS: usize = MAX_BRACKETS;
/// Maximum number of records accepted in a single SDF file.
pub const MAX_IMPORT_RECORDS: usize = 5_000;
/// Maximum number of `> <TAG>` data fields accepted per SDF record.
pub const MAX_SDF_TAGS_PER_RECORD: usize = 4_096;

/// Single SDF record imported with all preserved `> <TAG>` data properties (SAR `IC50`,
/// `Batch_ID`, `ELN_ID`, `Purity`, etc.).
#[derive(Clone, Debug, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct ImportedSdfRecord {
    /// Record title (from `> <NAME>` when present, otherwise molblock title line or `"record_<n>"`).
    pub name: String,
    /// Imported and normalized 2D chemical structure (`14.4 pt` standard bond length).
    pub scene: SceneGraph,
    /// All preserved `> <TAG>` SDF data blocks keyed by trimmed tag name.
    pub properties: BTreeMap<String, String>,
}
/// Maximum XML nesting depth accepted by [`import_cdxml`].
const MAX_XML_DEPTH: usize = 128;
/// Maximum XML element count accepted by [`import_cdxml`].
const MAX_XML_ELEMENTS: usize = 100_000;

/// Errors returned by clean-room chemical file importers.
#[derive(Clone, Debug, PartialEq, Eq, Error)]
pub enum ImportError {
    #[error("input is empty")]
    EmptyInput,
    #[error("invalid format: {0}")]
    InvalidFormat(String),
    #[error("invalid counts line: {0}")]
    InvalidCountsLine(String),
    #[error("invalid atom entry at line {line}: {detail}")]
    InvalidAtomLine { line: usize, detail: String },
    #[error("invalid bond entry at line {line}: {detail}")]
    InvalidBondLine { line: usize, detail: String },
    #[error("invalid XML document: {0}")]
    InvalidXml(String),
    #[error("import resource limit exceeded: {0}")]
    ResourceLimitExceeded(String),
    #[error("imported scene failed validation: {0}")]
    Validation(#[from] SceneError),
}

// =================================================================================================
// MOL V2000 / V3000 & SDF Importers
// =================================================================================================

/// Auto-detects MOL V2000 vs V3000 and imports a single connection table into a validated
/// [`SceneGraph`] scaled to [`DEFAULT_IMPORT_BOND_LENGTH_PT`] (`14.4 pt`).
pub fn import_mol(text: &str) -> Result<SceneGraph, ImportError> {
    check_input_bounds(text)?;
    let lines = split_lines(text);
    if lines.len() < 4 {
        return Err(ImportError::InvalidFormat(
            "MOL block must have at least 4 header/counts lines".to_owned(),
        ));
    }
    let counts_line = lines[3];
    if counts_line.contains("V3000")
        || lines
            .iter()
            .skip(4)
            .any(|l| l.trim_start().starts_with("M  V30 BEGIN CTAB"))
    {
        import_mol_v3000(text)
    } else {
        import_mol_v2000(text)
    }
}

/// Parses an MDL CTfile V2000 molblock into a validated [`SceneGraph`] scaled to `14.4 pt`.
pub fn import_mol_v2000(text: &str) -> Result<SceneGraph, ImportError> {
    check_input_bounds(text)?;
    let lines = split_lines(text);
    if lines.len() < 4 {
        return Err(ImportError::InvalidFormat(
            "V2000 molblock must have at least 4 header/counts lines".to_owned(),
        ));
    }

    let counts = lines[3];
    if counts.contains("V3000") {
        return Err(ImportError::InvalidCountsLine(
            "expected V2000 counts line, found V3000".to_owned(),
        ));
    }

    let (n_atoms, n_bonds) = parse_v2000_counts(counts)?;
    if n_atoms > MAX_IMPORT_ATOMS {
        return Err(ImportError::ResourceLimitExceeded(format!(
            "atom count {n_atoms} exceeds {MAX_IMPORT_ATOMS}"
        )));
    }
    if n_bonds > MAX_IMPORT_BONDS {
        return Err(ImportError::ResourceLimitExceeded(format!(
            "bond count {n_bonds} exceeds {MAX_IMPORT_BONDS}"
        )));
    }

    let atom_start = 4;
    let bond_start = atom_start + n_atoms;
    let prop_start = bond_start + n_bonds;
    if lines.len() < prop_start {
        return Err(ImportError::InvalidFormat(format!(
            "truncated V2000 molblock: expected at least {prop_start} lines, got {}",
            lines.len()
        )));
    }

    let mut scene = SceneGraph::new(DEFAULT_STYLE_ID);
    let mut legacy_charges: Vec<(usize, i8)> = Vec::new();
    let mut legacy_rads: Vec<(usize, u8)> = Vec::new();

    for i in 0..n_atoms {
        let line_no = atom_start + i + 1;
        let line = lines[atom_start + i];
        let (x, y, symbol, mass_diff, chg_code) = parse_v2000_atom_line(line, line_no)?;
        let mut atom = SceneAtom::new(AtomId((i + 1) as u64), symbol, x, y);

        if mass_diff != 0
            && let Some(nominal) = nominal_mass(&atom.element)
        {
            let iso = i32::from(nominal) + mass_diff;
            if iso > 0 && iso <= i32::from(u16::MAX) {
                atom.isotope = Some(iso as u16);
            }
        }
        match chg_code {
            0 => {}
            1 => legacy_charges.push((i, 3)),
            2 => legacy_charges.push((i, 2)),
            3 => legacy_charges.push((i, 1)),
            4 => legacy_rads.push((i, 1)),
            5 => legacy_charges.push((i, -1)),
            6 => legacy_charges.push((i, -2)),
            7 => legacy_charges.push((i, -3)),
            _ => {}
        }
        scene.atoms.push(atom);
    }

    let mut seen_bond_pairs: BTreeSet<(AtomId, AtomId)> = BTreeSet::new();
    let mut coordination_bonds: Vec<CoordinationBond> = Vec::new();
    for i in 0..n_bonds {
        let line_no = bond_start + i + 1;
        let line = lines[bond_start + i];
        let (a1, a2, order_code, stereo_code) = parse_v2000_bond_line(line, line_no)?;
        if a1 == 0 || a1 > n_atoms || a2 == 0 || a2 > n_atoms || a1 == a2 {
            return Err(ImportError::InvalidBondLine {
                line: line_no,
                detail: format!("bond endpoints ({a1}, {a2}) out of range 1..={n_atoms}"),
            });
        }
        let begin = AtomId(a1 as u64);
        let end = AtomId(a2 as u64);
        let pair = (begin.min(end), begin.max(end));
        if !seen_bond_pairs.insert(pair) {
            return Err(ImportError::InvalidBondLine {
                line: line_no,
                detail: format!("duplicate bond between atoms ({a1}, {a2})"),
            });
        }
        let (order, coord_kind) = map_mol_bond_order(order_code, line_no)?;
        let mut bond = SceneBond::new(BondId((i + 1) as u64), begin, end, order);
        bond.stereo = match coord_kind {
            MolBondKind::ZeroOrder => BondStereo::Dashed,
            _ => map_v2000_stereo(order, stereo_code),
        };
        match coord_kind {
            MolBondKind::Standard => {}
            MolBondKind::Dative => {
                coordination_bonds.push(CoordinationBond::Dative {
                    from_atom: begin,
                    to_metal: end,
                });
            }
            MolBondKind::ZeroOrder => {
                coordination_bonds.push(CoordinationBond::ZeroOrder {
                    a: begin,
                    b: end,
                    style: ZeroOrderStyle::Dashed,
                });
            }
        }
        scene.bonds.push(bond);
    }

    // Apply legacy atom-block charges/radicals unless overridden by `M  CHG` / `M  RAD`.
    for (idx, chg) in legacy_charges {
        scene.atoms[idx].formal_charge = chg;
    }
    for (idx, rad) in legacy_rads {
        scene.atoms[idx].radical_electrons = rad;
    }

    let mut saw_m_chg = false;
    let mut saw_m_rad = false;
    let mut saw_m_iso = false;

    for (rel_idx, &line) in lines[prop_start..].iter().enumerate() {
        let line_no = prop_start + rel_idx + 1;
        let trimmed = line.trim_end();
        if trimmed == "M  END" {
            break;
        }
        if let Some(rest) = trimmed.strip_prefix("M  CHG") {
            if !saw_m_chg {
                for a in &mut scene.atoms {
                    a.formal_charge = 0;
                }
                saw_m_chg = true;
            }
            for (idx, val) in parse_m_prop_pairs(rest, line_no)? {
                if idx == 0 || idx > scene.atoms.len() {
                    return Err(ImportError::InvalidAtomLine {
                        line: line_no,
                        detail: format!("M  CHG atom index {idx} out of range"),
                    });
                }
                if !(-15..=15).contains(&val) {
                    return Err(ImportError::InvalidAtomLine {
                        line: line_no,
                        detail: format!("M  CHG value {val} outside CTfile range -15..=+15"),
                    });
                }
                let chg = i8::try_from(val).map_err(|_| ImportError::InvalidAtomLine {
                    line: line_no,
                    detail: format!("M  CHG value {val} out of i8 range"),
                })?;
                scene.atoms[idx - 1].formal_charge = chg;
            }
        } else if let Some(rest) = trimmed.strip_prefix("M  ISO") {
            if !saw_m_iso {
                for a in &mut scene.atoms {
                    a.isotope = None;
                }
                saw_m_iso = true;
            }
            for (idx, val) in parse_m_prop_pairs(rest, line_no)? {
                if idx == 0 || idx > scene.atoms.len() {
                    return Err(ImportError::InvalidAtomLine {
                        line: line_no,
                        detail: format!("M  ISO atom index {idx} out of range"),
                    });
                }
                if val < 0 {
                    return Err(ImportError::InvalidAtomLine {
                        line: line_no,
                        detail: format!("negative M  ISO value {val}"),
                    });
                } else if val > 0 {
                    let iso = u16::try_from(val).map_err(|_| ImportError::InvalidAtomLine {
                        line: line_no,
                        detail: format!("M  ISO value {val} out of u16 range"),
                    })?;
                    scene.atoms[idx - 1].isotope = Some(iso);
                } else {
                    scene.atoms[idx - 1].isotope = None;
                }
            }
        } else if let Some(rest) = trimmed.strip_prefix("M  RAD") {
            if !saw_m_rad {
                for a in &mut scene.atoms {
                    a.radical_electrons = 0;
                }
                saw_m_rad = true;
            }
            for (idx, val) in parse_m_prop_pairs(rest, line_no)? {
                if idx == 0 || idx > scene.atoms.len() {
                    return Err(ImportError::InvalidAtomLine {
                        line: line_no,
                        detail: format!("M  RAD atom index {idx} out of range"),
                    });
                }
                if !(0..=3).contains(&val) {
                    return Err(ImportError::InvalidAtomLine {
                        line: line_no,
                        detail: format!("invalid M  RAD code {val} (expected 0..=3)"),
                    });
                }
                scene.atoms[idx - 1].radical_electrons = map_ctfile_radical(val);
            }
        }
    }

    if !coordination_bonds.is_empty() {
        set_scene_coordination_bonds(&mut scene, &coordination_bonds);
    }
    normalize_and_scale_mol(&mut scene)?;
    scene.validate()?;
    Ok(scene)
}

/// Parses an MDL CTfile V3000 molblock into a validated [`SceneGraph`] scaled to `14.4 pt`.
pub fn import_mol_v3000(text: &str) -> Result<SceneGraph, ImportError> {
    check_input_bounds(text)?;
    let lines = split_lines(text);
    if lines.len() < 4 {
        return Err(ImportError::InvalidFormat(
            "V3000 molblock must have at least 4 header/counts lines".to_owned(),
        ));
    }

    // Reconstruct logical `M  V30` statements (joining trailing `-` continuations).
    let mut statements: Vec<(usize, String)> = Vec::new();
    let mut i = 4usize;
    while i < lines.len() {
        let line = lines[i];
        if line.trim_end() == "M  END" {
            break;
        }
        if let Some(rest) = line.strip_prefix("M  V30 ") {
            let start_line = i + 1;
            let mut acc = rest.to_owned();
            while acc.ends_with('-') {
                if let Some(cont) = lines.get(i + 1).and_then(|l| l.strip_prefix("M  V30 ")) {
                    acc.pop();
                    i += 1;
                    acc.push_str(cont);
                } else {
                    break;
                }
            }
            statements.push((start_line, acc));
        }
        i += 1;
    }

    if statements.is_empty() {
        return Err(ImportError::InvalidFormat(
            "V3000 molblock missing `M  V30` records".to_owned(),
        ));
    }

    #[derive(Clone, Copy, PartialEq, Eq)]
    enum Section {
        Root,
        Ctab,
        Atom,
        Bond,
        Other,
    }

    let mut section = Section::Root;
    let mut saw_ctab = false;
    let mut seen_end_ctab = false;
    let mut expected_counts: Option<(usize, usize)> = None;
    let mut saw_sgroup = false;
    let mut saw_collection = false;
    let mut scene = SceneGraph::new(DEFAULT_STYLE_ID);
    let mut atom_id_map: BTreeMap<u64, AtomId> = BTreeMap::new();
    let mut bond_id_map: BTreeMap<u64, BondId> = BTreeMap::new();
    let mut seen_bond_pairs: BTreeSet<(AtomId, AtomId)> = BTreeSet::new();
    let mut coordination_bonds: Vec<CoordinationBond> = Vec::new();
    let mut next_bond_seq = 1u64;

    for (line_no, stmt) in statements {
        let trimmed = stmt.trim();
        if trimmed == "BEGIN CTAB" {
            saw_ctab = true;
            section = Section::Ctab;
            continue;
        }
        if trimmed == "END CTAB" && section == Section::Ctab {
            seen_end_ctab = true;
            section = Section::Root;
            continue;
        }
        if trimmed == "BEGIN ATOM" && section == Section::Ctab {
            section = Section::Atom;
            continue;
        }
        if trimmed == "END ATOM" && section == Section::Atom {
            section = Section::Ctab;
            continue;
        }
        if trimmed == "BEGIN BOND" && section == Section::Ctab {
            section = Section::Bond;
            continue;
        }
        if trimmed == "END BOND" && section == Section::Bond {
            section = Section::Ctab;
            continue;
        }
        if trimmed == "BEGIN SGROUP" && section == Section::Ctab {
            saw_sgroup = true;
            section = Section::Other;
            continue;
        }
        if trimmed == "BEGIN COLLECTION" && section == Section::Ctab {
            saw_collection = true;
            section = Section::Other;
            continue;
        }
        if trimmed.starts_with("BEGIN ") && section == Section::Ctab {
            section = Section::Other;
            continue;
        }
        if trimmed.starts_with("END ") && section == Section::Other {
            section = Section::Ctab;
            continue;
        }

        match section {
            Section::Ctab => {
                if let Some(rest) = trimmed.strip_prefix("COUNTS ") {
                    let parts: Vec<&str> = rest.split_whitespace().collect();
                    if parts.len() < 2 {
                        return Err(ImportError::InvalidCountsLine(stmt));
                    }
                    let n_atoms: usize = parts[0]
                        .parse()
                        .map_err(|_| ImportError::InvalidCountsLine(stmt.clone()))?;
                    let n_bonds: usize = parts[1]
                        .parse()
                        .map_err(|_| ImportError::InvalidCountsLine(stmt.clone()))?;
                    if n_atoms > MAX_IMPORT_ATOMS {
                        return Err(ImportError::ResourceLimitExceeded(format!(
                            "V3000 atom count {n_atoms} exceeds {MAX_IMPORT_ATOMS}"
                        )));
                    }
                    if n_bonds > MAX_IMPORT_BONDS {
                        return Err(ImportError::ResourceLimitExceeded(format!(
                            "V3000 bond count {n_bonds} exceeds {MAX_IMPORT_BONDS}"
                        )));
                    }
                    expected_counts = Some((n_atoms, n_bonds));
                }
            }
            Section::Atom => {
                if scene.atoms.len() >= MAX_IMPORT_ATOMS {
                    return Err(ImportError::ResourceLimitExceeded(format!(
                        "V3000 atom count exceeds {MAX_IMPORT_ATOMS}"
                    )));
                }
                let tokens = split_v3000_tokens(trimmed);
                if tokens.len() < 6 {
                    return Err(ImportError::InvalidAtomLine {
                        line: line_no,
                        detail: format!("expected at least 6 V3000 atom fields, got {}", tokens.len()),
                    });
                }
                let raw_idx: u64 = tokens[0].parse().map_err(|_| ImportError::InvalidAtomLine {
                    line: line_no,
                    detail: format!("invalid atom index `{}`", tokens[0]),
                })?;
                if raw_idx == 0 {
                    return Err(ImportError::InvalidAtomLine {
                        line: line_no,
                        detail: "V3000 atom index must be >= 1".to_owned(),
                    });
                }
                let symbol = tokens[1].trim_matches('"').to_owned();
                if symbol.is_empty() {
                    return Err(ImportError::InvalidAtomLine {
                        line: line_no,
                        detail: "empty atom symbol".to_owned(),
                    });
                }
                let x: f64 = tokens[2].parse().map_err(|_| ImportError::InvalidAtomLine {
                    line: line_no,
                    detail: format!("invalid x coordinate `{}`", tokens[2]),
                })?;
                let y: f64 = tokens[3].parse().map_err(|_| ImportError::InvalidAtomLine {
                    line: line_no,
                    detail: format!("invalid y coordinate `{}`", tokens[3]),
                })?;
                if !x.is_finite() || !y.is_finite() {
                    return Err(ImportError::InvalidAtomLine {
                        line: line_no,
                        detail: "non-finite atom coordinate".to_owned(),
                    });
                }
                let aid = AtomId(raw_idx);
                if atom_id_map.insert(raw_idx, aid).is_some() {
                    return Err(ImportError::InvalidAtomLine {
                        line: line_no,
                        detail: format!("duplicate V3000 atom index {raw_idx}"),
                    });
                }
                let mut atom = SceneAtom::new(aid, symbol, x, y);
                for kv in &tokens[6..] {
                    if let Some((k, v)) = kv.split_once('=') {
                        match k {
                            "CHG" => {
                                let chg: i8 = v.parse().map_err(|_| ImportError::InvalidAtomLine {
                                    line: line_no,
                                    detail: format!("invalid CHG `{v}`"),
                                })?;
                                if !(-15..=15).contains(&chg) {
                                    return Err(ImportError::InvalidAtomLine {
                                        line: line_no,
                                        detail: format!("V3000 CHG {chg} outside CTfile range -15..=+15"),
                                    });
                                }
                                atom.formal_charge = chg;
                            }
                            "MASS" => {
                                let iso: u16 = v.parse().map_err(|_| ImportError::InvalidAtomLine {
                                    line: line_no,
                                    detail: format!("invalid MASS `{v}`"),
                                })?;
                                if iso > 0 {
                                    atom.isotope = Some(iso);
                                }
                            }
                            "RAD" => {
                                let rad_code: i32 =
                                    v.parse().map_err(|_| ImportError::InvalidAtomLine {
                                        line: line_no,
                                        detail: format!("invalid RAD `{v}`"),
                                    })?;
                                if !(0..=3).contains(&rad_code) {
                                    return Err(ImportError::InvalidAtomLine {
                                        line: line_no,
                                        detail: format!("invalid V3000 RAD code {rad_code} (expected 0..=3)"),
                                    });
                                }
                                atom.radical_electrons = map_ctfile_radical(rad_code);
                            }
                            _ => {}
                        }
                    }
                }
                scene.atoms.push(atom);
            }
            Section::Bond => {
                if scene.bonds.len() >= MAX_IMPORT_BONDS {
                    return Err(ImportError::ResourceLimitExceeded(format!(
                        "V3000 bond count exceeds {MAX_IMPORT_BONDS}"
                    )));
                }
                let tokens = split_v3000_tokens(trimmed);
                if tokens.len() < 4 {
                    return Err(ImportError::InvalidBondLine {
                        line: line_no,
                        detail: format!("expected at least 4 V3000 bond fields, got {}", tokens.len()),
                    });
                }
                let order_code: u32 =
                    tokens[1].parse().map_err(|_| ImportError::InvalidBondLine {
                        line: line_no,
                        detail: format!("invalid bond type `{}`", tokens[1]),
                    })?;
                let a1_raw: u64 =
                    tokens[2].parse().map_err(|_| ImportError::InvalidBondLine {
                        line: line_no,
                        detail: format!("invalid bond atom1 `{}`", tokens[2]),
                    })?;
                let a2_raw: u64 =
                    tokens[3].parse().map_err(|_| ImportError::InvalidBondLine {
                        line: line_no,
                        detail: format!("invalid bond atom2 `{}`", tokens[3]),
                    })?;
                let Some(&begin) = atom_id_map.get(&a1_raw) else {
                    return Err(ImportError::InvalidBondLine {
                        line: line_no,
                        detail: format!("unknown begin atom {a1_raw}"),
                    });
                };
                let Some(&end) = atom_id_map.get(&a2_raw) else {
                    return Err(ImportError::InvalidBondLine {
                        line: line_no,
                        detail: format!("unknown end atom {a2_raw}"),
                    });
                };
                if begin == end {
                    return Err(ImportError::InvalidBondLine {
                        line: line_no,
                        detail: format!("self-loop bond on atom {a1_raw}"),
                    });
                }
                let pair = (begin.min(end), begin.max(end));
                if !seen_bond_pairs.insert(pair) {
                    return Err(ImportError::InvalidBondLine {
                        line: line_no,
                        detail: format!("duplicate V3000 bond between atoms ({a1_raw}, {a2_raw})"),
                    });
                }
                let (order, coord_kind) = map_mol_bond_order(order_code, line_no)?;
                let raw_bond_idx: u64 =
                    tokens[0].parse().map_err(|_| ImportError::InvalidBondLine {
                        line: line_no,
                        detail: format!("invalid V3000 bond index `{}`", tokens[0]),
                    })?;
                if raw_bond_idx == 0 {
                    return Err(ImportError::InvalidBondLine {
                        line: line_no,
                        detail: "V3000 bond index must be >= 1".to_owned(),
                    });
                }
                let bond_id = BondId(next_bond_seq);
                if bond_id_map.insert(raw_bond_idx, bond_id).is_some() {
                    return Err(ImportError::InvalidBondLine {
                        line: line_no,
                        detail: format!("duplicate V3000 bond index {raw_bond_idx}"),
                    });
                }
                let mut bond = SceneBond::new(bond_id, begin, end, order);
                next_bond_seq += 1;

                match coord_kind {
                    MolBondKind::Standard => {
                        for kv in &tokens[4..] {
                            if let Some((k, v)) = kv.split_once('=')
                                && k == "CFG"
                            {
                                bond.stereo = match (order, v) {
                                    (BondOrder::Single, "1") => BondStereo::SolidWedge,
                                    (BondOrder::Single, "2") | (BondOrder::Double, "2") => {
                                        BondStereo::Wavy
                                    }
                                    (BondOrder::Single, "3") => BondStereo::HashedWedge,
                                    _ => BondStereo::None,
                                };
                            }
                        }
                    }
                    MolBondKind::Dative => {
                        coordination_bonds.push(CoordinationBond::Dative {
                            from_atom: begin,
                            to_metal: end,
                        });
                    }
                    MolBondKind::ZeroOrder => {
                        bond.stereo = BondStereo::Dashed;
                        coordination_bonds.push(CoordinationBond::ZeroOrder {
                            a: begin,
                            b: end,
                            style: ZeroOrderStyle::Dashed,
                        });
                    }
                }
                scene.bonds.push(bond);
            }
            Section::Root | Section::Other => {}
        }
    }

    if !saw_ctab {
        return Err(ImportError::InvalidFormat(
            "V3000 molblock missing `M  V3000 BEGIN CTAB`".to_owned(),
        ));
    }
    if !seen_end_ctab || section != Section::Root {
        return Err(ImportError::InvalidFormat(
            "truncated V3000 molblock: missing `END CTAB` or unclosed section".to_owned(),
        ));
    }
    if let Some((exp_atoms, exp_bonds)) = expected_counts {
        if scene.atoms.len() != exp_atoms {
            return Err(ImportError::InvalidFormat(format!(
                "V3000 atom count mismatch: COUNTS declared {exp_atoms}, parsed {}",
                scene.atoms.len()
            )));
        }
        if scene.bonds.len() != exp_bonds {
            return Err(ImportError::InvalidFormat(format!(
                "V3000 bond count mismatch: COUNTS declared {exp_bonds}, parsed {}",
                scene.bonds.len()
            )));
        }
    }

    if !coordination_bonds.is_empty() {
        set_scene_coordination_bonds(&mut scene, &coordination_bonds);
    }

    if saw_sgroup {
        let mut brackets = parse_v3000_sgroup_block(text)
            .map_err(|e| ImportError::InvalidFormat(e.to_string()))?;
        if brackets.len() > MAX_BRACKETS {
            return Err(ImportError::ResourceLimitExceeded(format!(
                "V3000 SGROUP count {} exceeds {MAX_BRACKETS}",
                brackets.len()
            )));
        }
        for bracket in &mut brackets {
            for aid in &mut bracket.atom_ids {
                let Some(&mapped) = atom_id_map.get(&aid.raw()) else {
                    return Err(ImportError::InvalidFormat(format!(
                        "V3000 SGROUP atom index {} not found in CTAB",
                        aid.raw()
                    )));
                };
                *aid = mapped;
            }
            for bid in &mut bracket.crossed_bond_ids {
                let Some(&mapped) = bond_id_map.get(&bid.raw()) else {
                    return Err(ImportError::InvalidFormat(format!(
                        "V3000 SGROUP bond index {} not found in CTAB",
                        bid.raw()
                    )));
                };
                *bid = mapped;
            }
        }
        if !brackets.is_empty() {
            set_scene_polymer_brackets(&mut scene, &brackets);
        }
    }

    if saw_collection {
        let mut groups = parse_v3000_enhanced_stereo(text)
            .map_err(|e| ImportError::InvalidFormat(e.to_string()))?;
        if groups.len() > MAX_IMPORT_ATOMS {
            return Err(ImportError::ResourceLimitExceeded(format!(
                "V3000 enhanced stereo collection count {} exceeds {MAX_IMPORT_ATOMS}",
                groups.len()
            )));
        }
        for group in &mut groups {
            for aid in &mut group.atom_ids {
                let Some(&mapped) = atom_id_map.get(&aid.raw()) else {
                    return Err(ImportError::InvalidFormat(format!(
                        "V3000 enhanced stereo atom index {} not found in CTAB",
                        aid.raw()
                    )));
                };
                *aid = mapped;
            }
        }
        if !groups.is_empty() {
            set_scene_enhanced_stereo(&mut scene, &groups);
        }
    }

    normalize_and_scale_mol(&mut scene)?;
    scene.validate()?;
    Ok(scene)
}

/// Parses a multi-record SDF file (delimited by `$$$$` lines) into `(record_name, SceneGraph)` pairs.
///
/// Extracts each record's name from `> <NAME>` (case-insensitive) when present, falling back to
/// the molblock header title line (or `"record_<n>"` if both are blank). To retain all `> <TAG>`
/// data blocks (`IC50`, `Batch_ID`, `ELN_ID`, `Purity`, etc.), call [`import_sdf_with_properties`].
pub fn import_sdf(text: &str) -> Result<Vec<(String, SceneGraph)>, ImportError> {
    Ok(import_sdf_with_properties(text)?
        .into_iter()
        .map(|rec| (rec.name, rec.scene))
        .collect())
}

/// Parses a multi-record SDF file (delimited by `$$$$` lines) while preserving **all** `> <TAG>`
/// data blocks (`IC50`, `Batch_ID`, `ELN_ID`, `Purity`, etc.) into [`ImportedSdfRecord::properties`].
pub fn import_sdf_with_properties(text: &str) -> Result<Vec<ImportedSdfRecord>, ImportError> {
    check_input_bounds(text)?;
    let mut records: Vec<ImportedSdfRecord> = Vec::new();
    let mut current: Vec<&str> = Vec::new();

    let flush_record = |lines: &mut Vec<&str>,
                        out: &mut Vec<ImportedSdfRecord>|
     -> Result<(), ImportError> {
        if lines.iter().all(|l| l.trim().is_empty()) {
            lines.clear();
            return Ok(());
        }
        if out.len() >= MAX_IMPORT_RECORDS {
            return Err(ImportError::ResourceLimitExceeded(format!(
                "SDF record count exceeds {MAX_IMPORT_RECORDS}"
            )));
        }
        let title_line = lines.first().map(|s| s.trim()).unwrap_or("");
        let m_end_idx = lines
            .iter()
            .position(|l| l.trim_end() == "M  END")
            .ok_or_else(|| {
                ImportError::InvalidFormat(format!(
                    "SDF record #{} missing `M  END` terminator",
                    out.len() + 1
                ))
            })?;
        let mol_block = lines[..=m_end_idx].join("\n");
        let scene = import_mol(&mol_block)?;

        // Parse ALL `> <TAG>` property blocks after `M  END`.
        let mut prop_name: Option<String> = None;
        let mut properties: BTreeMap<String, String> = BTreeMap::new();
        let prop_lines = &lines[m_end_idx + 1..];
        let mut idx = 0usize;
        while idx < prop_lines.len() {
            let line = prop_lines[idx].trim();
            if let Some(tag) = parse_sdf_tag_name(line) {
                if properties.len() >= MAX_SDF_TAGS_PER_RECORD {
                    return Err(ImportError::ResourceLimitExceeded(format!(
                        "SDF tag count in record #{} exceeds {MAX_SDF_TAGS_PER_RECORD}",
                        out.len() + 1
                    )));
                }
                idx += 1;
                let mut raw_vals: Vec<&str> = Vec::new();
                while idx < prop_lines.len() {
                    let vline = prop_lines[idx];
                    let vtrimmed = vline.trim();
                    if vtrimmed.is_empty() || parse_sdf_tag_name(vtrimmed).is_some() {
                        break;
                    }
                    raw_vals.push(vline.trim_end_matches('\r'));
                    idx += 1;
                }
                if tag.eq_ignore_ascii_case("NAME") && prop_name.is_none() {
                    let joined_name = raw_vals
                        .iter()
                        .map(|s| s.trim())
                        .filter(|s| !s.is_empty())
                        .collect::<Vec<_>>()
                        .join(" ");
                    if !joined_name.is_empty() {
                        prop_name = Some(joined_name);
                    }
                }
                let joined_val = raw_vals.join("\n");
                let trimmed_val = joined_val.trim();
                if !trimmed_val.is_empty() {
                    properties.insert(tag.to_owned(), trimmed_val.to_owned());
                }
                continue;
            }
            idx += 1;
        }

        let name = prop_name
            .or_else(|| (!title_line.is_empty()).then(|| title_line.to_owned()))
            .unwrap_or_else(|| format!("record_{}", out.len() + 1));
        out.push(ImportedSdfRecord {
            name,
            scene,
            properties,
        });
        lines.clear();
        Ok(())
    };

    for raw_line in split_lines(text) {
        if raw_line.trim() == "$$$$" {
            flush_record(&mut current, &mut records)?;
        } else {
            current.push(raw_line);
        }
    };
    if !current.is_empty() {
        flush_record(&mut current, &mut records)?;
    }
    if records.is_empty() {
        return Err(ImportError::EmptyInput);
    }
    Ok(records)
}

/// Imports a multi-record SAR `.sdf` directly into [`crate::study::Compound`] entries with all
/// `> <TAG>` data blocks preserved in `compound.meta.properties`.
pub fn import_sdf_compounds(text: &str) -> Result<Vec<crate::study::Compound>, ImportError> {
    let records = import_sdf_with_properties(text)?;
    let mut compounds = Vec::with_capacity(records.len());
    for (idx, rec) in records.into_iter().enumerate() {
        let id = format!("cmpd_{:03}", idx + 1);
        let label = format!("{}", idx + 1);
        let mut cmpd = crate::study::Compound::new(id, label, rec.scene);
        cmpd.meta.name = Some(rec.name);
        cmpd.meta.properties = rec.properties;
        compounds.push(cmpd);
    }
    Ok(compounds)
}

fn parse_sdf_tag_name(line: &str) -> Option<&str> {
    if !line.starts_with('>') {
        return None;
    }
    let open = line.find('<')?;
    let rest = &line[open + 1..];
    let close = rest.find('>')?;
    let name = rest[..close].trim();
    if name.is_empty() || name.contains('<') || name.chars().any(char::is_control) {
        return None;
    }
    Some(name)
}

fn check_input_bounds(text: &str) -> Result<(), ImportError> {
    if text.len() > MAX_IMPORT_BYTES {
        return Err(ImportError::ResourceLimitExceeded(format!(
            "input size {} exceeds {MAX_IMPORT_BYTES} bytes",
            text.len()
        )));
    }
    if text.trim().is_empty() {
        return Err(ImportError::EmptyInput);
    }
    Ok(())
}

fn split_lines(text: &str) -> Vec<&str> {
    text.split('\n')
        .map(|l| l.strip_suffix('\r').unwrap_or(l))
        .collect()
}

fn slice_cols(line: &str, start: usize, end: usize) -> Option<&str> {
    if !line.is_ascii() || line.len() < start {
        return None;
    }
    let clamped_end = end.min(line.len());
    Some(&line[start..clamped_end])
}

fn parse_v2000_counts(line: &str) -> Result<(usize, usize), ImportError> {
    let a_str = slice_cols(line, 0, 3)
        .ok_or_else(|| ImportError::InvalidCountsLine(line.to_owned()))?
        .trim();
    let b_str = slice_cols(line, 3, 6)
        .ok_or_else(|| ImportError::InvalidCountsLine(line.to_owned()))?
        .trim();
    if a_str.is_empty() || b_str.is_empty() {
        return Err(ImportError::InvalidCountsLine(line.to_owned()));
    }
    let n_atoms: usize = a_str
        .parse()
        .map_err(|_| ImportError::InvalidCountsLine(line.to_owned()))?;
    let n_bonds: usize = b_str
        .parse()
        .map_err(|_| ImportError::InvalidCountsLine(line.to_owned()))?;
    Ok((n_atoms, n_bonds))
}

fn parse_v2000_atom_line(
    line: &str,
    line_no: usize,
) -> Result<(f64, f64, String, i32, u8), ImportError> {
    // Prefer fixed CTfile V2000 columns when the line is wide enough; fall back to whitespace
    // tokens for minimal hand-authored blocks.
    if line.is_ascii() && line.len() >= 34 {
        let x: f64 = line[0..10]
            .trim()
            .parse()
            .map_err(|_| ImportError::InvalidAtomLine {
                line: line_no,
                detail: format!("invalid x `{}`", &line[0..10]),
            })?;
        let y: f64 = line[10..20]
            .trim()
            .parse()
            .map_err(|_| ImportError::InvalidAtomLine {
                line: line_no,
                detail: format!("invalid y `{}`", &line[10..20]),
            })?;
        if !x.is_finite() || !y.is_finite() {
            return Err(ImportError::InvalidAtomLine {
                line: line_no,
                detail: "non-finite coordinates".to_owned(),
            });
        }
        let symbol = line[31..34].trim().to_owned();
        if symbol.is_empty() {
            return Err(ImportError::InvalidAtomLine {
                line: line_no,
                detail: "empty element symbol".to_owned(),
            });
        }
        let mass_diff = slice_cols(line, 34, 36)
            .and_then(|s| s.trim().parse::<i32>().ok())
            .unwrap_or(0);
        let chg_code = slice_cols(line, 36, 39)
            .and_then(|s| s.trim().parse::<u8>().ok())
            .unwrap_or(0);
        return Ok((x, y, symbol, mass_diff, chg_code));
    }

    let parts: Vec<&str> = line.split_whitespace().collect();
    if parts.len() < 4 {
        return Err(ImportError::InvalidAtomLine {
            line: line_no,
            detail: "too few fields in V2000 atom line".to_owned(),
        });
    }
    let x: f64 = parts[0].parse().map_err(|_| ImportError::InvalidAtomLine {
        line: line_no,
        detail: format!("invalid x `{}`", parts[0]),
    })?;
    let y: f64 = parts[1].parse().map_err(|_| ImportError::InvalidAtomLine {
        line: line_no,
        detail: format!("invalid y `{}`", parts[1]),
    })?;
    if !x.is_finite() || !y.is_finite() {
        return Err(ImportError::InvalidAtomLine {
            line: line_no,
            detail: "non-finite coordinates".to_owned(),
        });
    }
    let symbol = parts[3].to_owned();
    let mass_diff = parts.get(4).and_then(|s| s.parse::<i32>().ok()).unwrap_or(0);
    let chg_code = parts.get(5).and_then(|s| s.parse::<u8>().ok()).unwrap_or(0);
    Ok((x, y, symbol, mass_diff, chg_code))
}

fn parse_v2000_bond_line(
    line: &str,
    line_no: usize,
) -> Result<(usize, usize, u32, u32), ImportError> {
    if line.is_ascii() && line.len() >= 9 {
        let a1: usize = line[0..3]
            .trim()
            .parse()
            .map_err(|_| ImportError::InvalidBondLine {
                line: line_no,
                detail: format!("invalid begin atom `{}`", &line[0..3]),
            })?;
        let a2: usize = line[3..6]
            .trim()
            .parse()
            .map_err(|_| ImportError::InvalidBondLine {
                line: line_no,
                detail: format!("invalid end atom `{}`", &line[3..6]),
            })?;
        let order: u32 = line[6..9]
            .trim()
            .parse()
            .map_err(|_| ImportError::InvalidBondLine {
                line: line_no,
                detail: format!("invalid bond order `{}`", &line[6..9]),
            })?;
        let stereo = slice_cols(line, 9, 12)
            .and_then(|s| s.trim().parse::<u32>().ok())
            .unwrap_or(0);
        return Ok((a1, a2, order, stereo));
    }

    let parts: Vec<&str> = line.split_whitespace().collect();
    if parts.len() < 3 {
        return Err(ImportError::InvalidBondLine {
            line: line_no,
            detail: "too few fields in V2000 bond line".to_owned(),
        });
    }
    let a1: usize = parts[0].parse().map_err(|_| ImportError::InvalidBondLine {
        line: line_no,
        detail: format!("invalid begin atom `{}`", parts[0]),
    })?;
    let a2: usize = parts[1].parse().map_err(|_| ImportError::InvalidBondLine {
        line: line_no,
        detail: format!("invalid end atom `{}`", parts[1]),
    })?;
    let order: u32 = parts[2].parse().map_err(|_| ImportError::InvalidBondLine {
        line: line_no,
        detail: format!("invalid bond order `{}`", parts[2]),
    })?;
    let stereo = parts.get(3).and_then(|s| s.parse::<u32>().ok()).unwrap_or(0);
    Ok((a1, a2, order, stereo))
}

fn parse_m_prop_pairs(rest: &str, line_no: usize) -> Result<Vec<(usize, i32)>, ImportError> {
    let nums: Vec<&str> = rest.split_whitespace().collect();
    if nums.is_empty() {
        return Ok(Vec::new());
    }
    let count: usize = nums[0].parse().map_err(|_| ImportError::InvalidAtomLine {
        line: line_no,
        detail: format!("invalid property count `{}`", nums[0]),
    })?;
    if count > MAX_IMPORT_ATOMS {
        return Err(ImportError::ResourceLimitExceeded(format!(
            "property count {count} exceeds {MAX_IMPORT_ATOMS}"
        )));
    }
    let required_fields = count
        .checked_mul(2)
        .and_then(|n| n.checked_add(1))
        .ok_or_else(|| ImportError::InvalidAtomLine {
            line: line_no,
            detail: format!("property count `{count}` overflows field count"),
        })?;
    if count > (nums.len() - 1) / 2 || nums.len() < required_fields {
        return Err(ImportError::InvalidAtomLine {
            line: line_no,
            detail: format!(
                "property line declares {count} pairs but only {} fields follow",
                nums.len() - 1
            ),
        });
    }
    let mut out = Vec::with_capacity(count);
    for k in 0..count {
        let idx: usize = nums[1 + 2 * k]
            .parse()
            .map_err(|_| ImportError::InvalidAtomLine {
                line: line_no,
                detail: format!("invalid property atom index `{}`", nums[1 + 2 * k]),
            })?;
        let val: i32 = nums[2 + 2 * k]
            .parse()
            .map_err(|_| ImportError::InvalidAtomLine {
                line: line_no,
                detail: format!("invalid property value `{}`", nums[2 + 2 * k]),
            })?;
        out.push((idx, val));
    }
    Ok(out)
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum MolBondKind {
    Standard,
    Dative,
    ZeroOrder,
}

fn map_mol_bond_order(code: u32, line_no: usize) -> Result<(BondOrder, MolBondKind), ImportError> {
    match code {
        1 | 5 => Ok((BondOrder::Single, MolBondKind::Standard)),
        2 | 6 | 7 => Ok((BondOrder::Double, MolBondKind::Standard)),
        3 => Ok((BondOrder::Triple, MolBondKind::Standard)),
        4 | 8 => Ok((BondOrder::Aromatic, MolBondKind::Standard)),
        9 => Ok((BondOrder::Single, MolBondKind::Dative)),
        10 => Ok((BondOrder::Single, MolBondKind::ZeroOrder)),
        other => Err(ImportError::InvalidBondLine {
            line: line_no,
            detail: format!("unsupported bond order code `{other}`"),
        }),
    }
}

fn map_v2000_stereo(order: BondOrder, code: u32) -> BondStereo {
    match (order, code) {
        (BondOrder::Single, 1) => BondStereo::SolidWedge,
        (BondOrder::Single, 4) => BondStereo::Wavy,
        (BondOrder::Single, 6) => BondStereo::HashedWedge,
        (BondOrder::Double, 3) => BondStereo::Wavy,
        _ => BondStereo::None,
    }
}

fn map_ctfile_radical(code: i32) -> u8 {
    match code {
        2 => 1,     // doublet radical
        1 | 3 => 2, // singlet / triplet diradical
        _ => 0,
    }
}

fn split_v3000_tokens(line: &str) -> Vec<&str> {
    let mut tokens = Vec::new();
    let bytes = line.as_bytes();
    let mut i = 0;
    while i < bytes.len() {
        while i < bytes.len() && bytes[i].is_ascii_whitespace() {
            i += 1;
        }
        if i >= bytes.len() {
            break;
        }
        let start = i;
        let mut in_quotes = false;
        let mut paren_depth = 0usize;
        while i < bytes.len() {
            match bytes[i] {
                b'"' => in_quotes = !in_quotes,
                b'(' if !in_quotes => paren_depth += 1,
                b')' if !in_quotes => paren_depth = paren_depth.saturating_sub(1),
                b if b.is_ascii_whitespace() && !in_quotes && paren_depth == 0 => break,
                _ => {}
            }
            i += 1;
        }
        tokens.push(&line[start..i]);
    }
    tokens
}

fn normalize_and_scale_mol(scene: &mut SceneGraph) -> Result<(), ImportError> {
    if scene.atoms.is_empty() {
        return Ok(());
    }

    // Center coordinates around the bounding-box midpoint overflow-safely before scaling.
    let (mut min_x, mut min_y, mut max_x, mut max_y) =
        (f64::INFINITY, f64::INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY);
    for a in &scene.atoms {
        if !a.position.x.is_finite() || !a.position.y.is_finite() {
            return Err(ImportError::InvalidFormat(
                "non-finite atom coordinates in molblock".to_owned(),
            ));
        }
        min_x = min_x.min(a.position.x);
        min_y = min_y.min(a.position.y);
        max_x = max_x.max(a.position.x);
        max_y = max_y.max(a.position.y);
    }
    let span_x = max_x - min_x;
    let span_y = max_y - min_y;
    if !span_x.is_finite() || !span_y.is_finite() {
        return Err(ImportError::InvalidFormat(
            "molblock coordinate span overflows f64".to_owned(),
        ));
    }
    let cx = min_x + 0.5 * span_x;
    let cy = min_y + 0.5 * span_y;
    if !cx.is_finite() || !cy.is_finite() {
        return Err(ImportError::InvalidFormat(
            "molblock coordinate midpoint overflows f64".to_owned(),
        ));
    }

    let pos_map: BTreeMap<AtomId, Point2D> =
        scene.atoms.iter().map(|a| (a.id, a.position)).collect();
    let scale = median_bond_length_from_map(&scene.bonds, &pos_map)
        .map_or(1.0, |median| DEFAULT_IMPORT_BOND_LENGTH_PT / median);

    for a in &mut scene.atoms {
        let nx = (a.position.x - cx) * scale;
        let ny = (a.position.y - cy) * scale;
        if !nx.is_finite() || !ny.is_finite() {
            return Err(ImportError::InvalidFormat(
                "scaled molblock coordinates are non-finite".to_owned(),
            ));
        }
        a.position.x = nx;
        a.position.y = ny;
    }
    Ok(())
}

fn median_bond_length_from_map(
    bonds: &[SceneBond],
    pos_map: &BTreeMap<AtomId, Point2D>,
) -> Option<f64> {
    let mut lengths: Vec<f64> = bonds
        .iter()
        .filter_map(|b| {
            let a = pos_map.get(&b.begin)?;
            let c = pos_map.get(&b.end)?;
            let d = (c.x - a.x).hypot(c.y - a.y);
            (d.is_finite() && d > 1e-6).then_some(d)
        })
        .collect();
    if lengths.is_empty() {
        return None;
    }
    lengths.sort_by(f64::total_cmp);
    Some(if lengths.len() % 2 == 1 {
        lengths[lengths.len() / 2]
    } else {
        0.5 * (lengths[lengths.len() / 2 - 1] + lengths[lengths.len() / 2])
    })
}

fn nominal_mass(symbol: &str) -> Option<u16> {
    Some(match symbol {
        "H" => 1,
        "D" => 2,
        "T" => 3,
        "B" => 11,
        "C" => 12,
        "N" => 14,
        "O" => 16,
        "F" => 19,
        "Na" => 23,
        "Mg" => 24,
        "Al" => 27,
        "Si" => 28,
        "P" => 31,
        "S" => 32,
        "Cl" => 35,
        "K" => 39,
        "Ca" => 40,
        "Fe" => 56,
        "Cu" => 63,
        "Zn" => 64,
        "Br" => 79,
        "I" => 127,
        _ => return None,
    })
}

// =================================================================================================
// Clean-Room CDXML Importer
// =================================================================================================

/// Parsed `<colortable>` palette for `CDXML` import.
///
/// Indices `0` and `1` are implicit black and white; entries stored in `<colortable>` begin at
/// index `2` (default background) and `3` (default foreground).
#[derive(Debug, Default)]
struct CdxmlColorTable {
    entries: Vec<[u8; 3]>,
}

impl CdxmlColorTable {
    fn from_root(root: &XmlElement) -> Self {
        let mut entries = Vec::new();
        for child in &root.children {
            if child.name.eq_ignore_ascii_case("colortable") {
                for color in &child.children {
                    if color.name.eq_ignore_ascii_case("color") {
                        let parse_channel = |key: &str| -> u8 {
                            color
                                .attr(key)
                                .and_then(|v| v.trim().parse::<f64>().ok())
                                .filter(|v| v.is_finite())
                                .map_or(0, |v| (v.clamp(0.0, 1.0) * 255.0).round() as u8)
                        };
                        entries.push([
                            parse_channel("r"),
                            parse_channel("g"),
                            parse_channel("b"),
                        ]);
                    }
                }
            }
        }
        Self { entries }
    }

    /// Resolves a foreground `color` attribute (`#hex` or palette index), returning `None` for
    /// black / default foreground or unknown indices.
    fn fg_hex(&self, attr: Option<&str>) -> Option<String> {
        let raw = attr?.trim();
        if raw.starts_with('#') {
            let [r, g, b] = parse_hex_rgb(raw)?;
            return ([r, g, b] != [0, 0, 0]).then(|| format!("#{r:02x}{g:02x}{b:02x}"));
        }
        let idx: usize = raw.parse().ok()?;
        match idx {
            0 => None,
            1 => Some("#ffffff".to_owned()),
            n => {
                let [r, g, b] = *self.entries.get(n.checked_sub(2)?)?;
                (n != 3 && [r, g, b] != [0, 0, 0]).then(|| format!("#{r:02x}{g:02x}{b:02x}"))
            }
        }
    }

    /// Resolves any explicit color (`bgcolor` / ring fill), preserving black and white.
    fn any_hex(&self, attr: Option<&str>) -> Option<String> {
        let raw = attr?.trim();
        if raw.starts_with('#') {
            let [r, g, b] = parse_hex_rgb(raw)?;
            return Some(format!("#{r:02x}{g:02x}{b:02x}"));
        }
        let idx: usize = raw.parse().ok()?;
        match idx {
            0 => Some("#000000".to_owned()),
            1 => Some("#ffffff".to_owned()),
            n => {
                let [r, g, b] = *self.entries.get(n.checked_sub(2)?)?;
                Some(format!("#{r:02x}{g:02x}{b:02x}"))
            }
        }
    }
}

struct CdxmlReactionStep {
    arrow_ids: Vec<String>,
    above_ids: Vec<String>,
    below_ids: Vec<String>,
}

struct CdxmlBracketGraphic {
    xml_id: Option<String>,
    kind: BracketKind,
    bbox_yup: Option<(f64, f64, f64, f64)>,
    label: Option<String>,
}

struct CdxmlRestState<'a> {
    colors: &'a CdxmlColorTable,
    node_id_map: &'a BTreeMap<String, AtomId>,
    multi_attachments: &'a BTreeMap<String, Vec<AtomId>>,
    arrow_xml_ids: &'a BTreeSet<String>,
    superseded_arrow_types: &'a BTreeMap<String, String>,
    seen_bond_pairs: BTreeSet<(AtomId, AtomId)>,
    bond_id_map: BTreeMap<String, BondId>,
    coordination_bonds: Vec<CoordinationBond>,
    pending_text_boxes: Vec<(Option<String>, TextBox)>,
    arrow_xml_index: BTreeMap<String, usize>,
    reaction_steps: Vec<CdxmlReactionStep>,
    bracket_graphics: Vec<CdxmlBracketGraphic>,
    bracket_groups: Vec<&'a XmlElement>,
    colored_areas: Vec<&'a XmlElement>,
    next_bond: u64,
    next_arrow: u64,
}

/// Parses XML chemical document markup (`CDXML`) into a validated [`SceneGraph`]:
/// - `<colortable>` RGB palette + per-atom, per-bond, per-arrow, and rich-text colors
/// - `<n>` atoms (`id`, `p`, `Element`, `Charge`, `Isotope`, `Radical`, `NumHydrogens`, `AS`, nested `<t>` / `<fragment>`)
/// - `<b>` bonds (`B`, `E`, `Order` including `dative`/`hydrogen`, `Display` -> Wedge/Hash/Bold/Dashed/Wavy/FrontUndercut, `DoublePosition`, `BS`)
/// - Standalone `<t>` rich-text boxes
/// - `<arrow>` / `<graphic>` reaction and curved mechanism/fishhook arrows (deduplicating superseded legacy graphics) + `<scheme><step>` above/below conditions
/// - `<bracketedgroup>` / `<graphic GraphicType="Bracket">` polymer & Markush brackets
/// - `<coloredmoleculararea>` / `<graphic GraphicType="ColoredMolecularArea">` ring fill highlights
pub fn import_cdxml(xml: &str) -> Result<SceneGraph, ImportError> {
    check_input_bounds(xml)?;
    let root = parse_xml_document(xml)?;
    if !root.name.eq_ignore_ascii_case("CDXML") {
        return Err(ImportError::InvalidXml(format!(
            "expected <CDXML> root element, found <{}>",
            root.name
        )));
    }

    let colors = CdxmlColorTable::from_root(&root);
    let mut arrow_xml_ids: BTreeSet<String> = BTreeSet::new();
    let mut superseded_arrow_types: BTreeMap<String, String> = BTreeMap::new();
    let mut superseded_redirect: BTreeMap<String, String> = BTreeMap::new();
    collect_cdxml_supersessions(
        &root,
        &mut arrow_xml_ids,
        &mut superseded_arrow_types,
        &mut superseded_redirect,
    );

    let mut scene = SceneGraph::new(DEFAULT_STYLE_ID);
    let mut node_id_map: BTreeMap<String, AtomId> = BTreeMap::new();
    let mut raw_multi_attachments: Vec<(String, Vec<String>)> = Vec::new();
    let mut fragment_atoms: BTreeMap<String, Vec<AtomId>> = BTreeMap::new();
    let mut enhanced_stereo_map: BTreeMap<EnhancedStereoKind, Vec<AtomId>> = BTreeMap::new();
    let mut next_atom = 1u64;
    let mut next_superatom = 1u64;

    // Pass 1: collect all `<n>` atoms so bonds can reference them regardless of document order.
    collect_cdxml_atoms(
        &root,
        None,
        &colors,
        &mut scene,
        &mut node_id_map,
        &mut raw_multi_attachments,
        &mut fragment_atoms,
        &mut enhanced_stereo_map,
        &mut next_atom,
        &mut next_superatom,
    )?;
    let mut multi_attachments: BTreeMap<String, Vec<AtomId>> = BTreeMap::new();
    for (m_id, target_xml_ids) in raw_multi_attachments {
        let mut ring_atoms = Vec::new();
        for tid in target_xml_ids {
            if let Some(&aid) = node_id_map.get(&tid)
                && !ring_atoms.contains(&aid)
            {
                ring_atoms.push(aid);
            }
        }
        if ring_atoms.len() >= 3 {
            multi_attachments.insert(m_id, ring_atoms);
        }
    }
    if !enhanced_stereo_map.is_empty() {
        let groups: Vec<EnhancedStereoGroup> = enhanced_stereo_map
            .into_iter()
            .map(|(kind, atom_ids)| EnhancedStereoGroup { kind, atom_ids })
            .collect();
        set_scene_enhanced_stereo(&mut scene, &groups);
    }

    // Pass 2: collect `<b>` bonds, `<t>` text boxes, `<arrow>`/`<graphic>` arrows, `<step>` links,
    // `<bracketedgroup>`s, and `<coloredmoleculararea>` ring fills.
    let mut state = CdxmlRestState {
        colors: &colors,
        node_id_map: &node_id_map,
        multi_attachments: &multi_attachments,
        arrow_xml_ids: &arrow_xml_ids,
        superseded_arrow_types: &superseded_arrow_types,
        seen_bond_pairs: BTreeSet::new(),
        bond_id_map: BTreeMap::new(),
        coordination_bonds: Vec::new(),
        pending_text_boxes: Vec::new(),
        arrow_xml_index: BTreeMap::new(),
        reaction_steps: Vec::new(),
        bracket_graphics: Vec::new(),
        bracket_groups: Vec::new(),
        colored_areas: Vec::new(),
        next_bond: 1,
        next_arrow: 1,
    };
    collect_cdxml_rest(&root, false, &mut scene, &mut state)?;

    // Pass 3a: attach `<scheme><step>` condition `<t>` boxes to their reaction arrows.
    attach_cdxml_reaction_conditions(
        &mut scene,
        state.pending_text_boxes,
        &state.arrow_xml_index,
        &superseded_redirect,
        &state.reaction_steps,
    );

    // Pass 3b: attach dative / zero-order coordination bonds.
    if !state.coordination_bonds.is_empty() {
        set_scene_coordination_bonds(&mut scene, &state.coordination_bonds);
    }

    // Pass 3c: resolve `<bracketedgroup>` and unclaimed `<graphic GraphicType="Bracket">` brackets
    // BEFORE scene centering/scaling so raw bounding boxes match raw atom coordinates.
    let brackets = resolve_cdxml_brackets(
        &scene,
        &node_id_map,
        &fragment_atoms,
        &state.bond_id_map,
        &state.bracket_groups,
        &state.bracket_graphics,
    )?;
    if !brackets.is_empty() {
        set_scene_polymer_brackets(&mut scene, &brackets);
    }

    // Pass 3d: resolve `<coloredmoleculararea>` / `<graphic GraphicType="ColoredMolecularArea">`.
    resolve_cdxml_ring_fills(
        &mut scene,
        &colors,
        &node_id_map,
        &state.bond_id_map,
        &state.colored_areas,
    )?;

    let is_bondsmith = root
        .attr("CreationProgram")
        .is_some_and(|p| p.trim().starts_with("BondSmith"));

    // Normalize coordinates: rescale foreign CDXML files whose median bond length differs
    // meaningfully from `DEFAULT_IMPORT_BOND_LENGTH_PT` (14.4 pt), while keeping BondSmith
    // exports and already-standard drawings unscaled so round-trips stay exact.
    if let Some((min, max)) = scene.bounding_box() {
        let scale = if is_bondsmith {
            1.0
        } else {
            let pos_map: BTreeMap<AtomId, Point2D> =
                scene.atoms.iter().map(|a| (a.id, a.position)).collect();
            median_bond_length_from_map(&scene.bonds, &pos_map).map_or(1.0, |median| {
                let ratio = DEFAULT_IMPORT_BOND_LENGTH_PT / median;
                if (ratio - 1.0).abs() < 0.02 {
                    1.0
                } else {
                    ratio
                }
            })
        };
        let cx = 0.5 * (min.x + max.x);
        let cy = 0.5 * (min.y + max.y);
        // Scale around origin and shift scene so its center sits at (0, 0), matching BondSmith.
        transform_scene(&mut scene, scale, -cx * scale, -cy * scale);
    }

    scene.validate()?;
    Ok(scene)
}

fn collect_cdxml_supersessions(
    node: &XmlElement,
    arrow_xml_ids: &mut BTreeSet<String>,
    superseded_arrow_types: &mut BTreeMap<String, String>,
    superseded_redirect: &mut BTreeMap<String, String>,
) {
    match node.name.as_str() {
        "arrow" => {
            if let Some(id) = node.attr("id").map(str::trim).filter(|s| !s.is_empty()) {
                arrow_xml_ids.insert(id.to_owned());
            }
        }
        "graphic" => {
            if let Some(target) = node
                .attr("SupersededBy")
                .map(str::trim)
                .filter(|s| !s.is_empty())
            {
                if let Some(atype) = node.attr("ArrowType").map(str::trim).filter(|s| !s.is_empty())
                {
                    superseded_arrow_types.insert(target.to_owned(), atype.to_owned());
                }
                if let Some(old_id) = node.attr("id").map(str::trim).filter(|s| !s.is_empty()) {
                    superseded_redirect.insert(old_id.to_owned(), target.to_owned());
                }
            }
        }
        _ => {}
    }
    for child in &node.children {
        collect_cdxml_supersessions(
            child,
            arrow_xml_ids,
            superseded_arrow_types,
            superseded_redirect,
        );
    }
}

fn transform_scene(scene: &mut SceneGraph, scale: f64, dx: f64, dy: f64) {
    let map = |p: &mut Point2D| {
        p.x = p.x * scale + dx;
        p.y = p.y * scale + dy;
    };
    for a in &mut scene.atoms {
        map(&mut a.position);
    }
    for sup in &mut scene.superatoms {
        // Superatom internal coordinates are anchor-relative and only scale.
        for a in &mut sup.internal_subgraph.atoms {
            a.position.x *= scale;
            a.position.y *= scale;
        }
    }
    for tb in &mut scene.text_boxes {
        map(&mut tb.pos);
        if scale != 1.0 {
            tb.font_size_pt = (tb.font_size_pt * scale).clamp(4.0, 72.0);
        }
    }
    for arr in &mut scene.arrows {
        map(&mut arr.start);
        map(&mut arr.end);
        if let Some(ref mut c) = arr.control {
            map(c);
        }
        if let Some(ref mut width) = arr.width_pt {
            *width *= scale;
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn collect_cdxml_atoms(
    node: &XmlElement,
    enclosing_fragment: Option<&str>,
    colors: &CdxmlColorTable,
    scene: &mut SceneGraph,
    id_map: &mut BTreeMap<String, AtomId>,
    raw_multi_attachments: &mut Vec<(String, Vec<String>)>,
    fragment_atoms: &mut BTreeMap<String, Vec<AtomId>>,
    enhanced_stereo_map: &mut BTreeMap<EnhancedStereoKind, Vec<AtomId>>,
    next_atom: &mut u64,
    next_superatom: &mut u64,
) -> Result<(), ImportError> {
    if node.name == "n" {
        if matches!(
            node.attr("NodeType").map(str::trim),
            Some("MultiAttachment" | "VariableAttachment")
        ) && let Some(xml_id) = node.attr("id").map(str::trim).filter(|s| !s.is_empty())
            && let Some(atts) = node.attr("Attachments")
        {
            let targets: Vec<String> = atts.split_whitespace().map(str::to_owned).collect();
            raw_multi_attachments.push((xml_id.to_owned(), targets));
            return Ok(());
        }
        if scene.atoms.len() >= MAX_IMPORT_ATOMS {
            return Err(ImportError::ResourceLimitExceeded(format!(
                "CDXML atom count exceeds {MAX_IMPORT_ATOMS}"
            )));
        }
        let xml_id = node
            .attr("id")
            .ok_or_else(|| ImportError::InvalidXml("<n> atom missing `id` attribute".to_owned()))?;
        let t_child = node.children.iter().find(|c| c.name == "t");
        let nested_frag = node.children.iter().find(|c| c.name == "fragment");
        let pos = if let Some(p_str) = node.attr("p") {
            let (x, y_down) = parse_xy(p_str)?;
            Point2D::new(x, -y_down)
        } else if let Some(t_el) = t_child {
            if let Some(p_str) = t_el.attr("p") {
                let (x, y_down) = parse_xy(p_str)?;
                Point2D::new(x, -y_down)
            } else if let Some(bb) = t_el.attr("BoundingBox") {
                let (x1, y1, x2, y2) = parse_bbox4(bb)?;
                Point2D::new(0.5 * (x1 + x2), -0.5 * (y1 + y2))
            } else {
                return Err(ImportError::InvalidXml(format!(
                    "<n id=\"{xml_id}\"> missing `p`"
                )));
            }
        } else {
            return Err(ImportError::InvalidXml(format!(
                "<n id=\"{xml_id}\"> missing `p`"
            )));
        };

        let is_superatom_node = matches!(
            node.attr("NodeType").map(str::trim),
            Some("Nickname" | "Fragment" | "GenericNickname")
        ) || nested_frag.is_some();

        let t_label = t_child
            .map(|t| extract_xml_text_content(t).trim().to_owned())
            .filter(|s| !s.is_empty());

        let mut element = if let Some(el_num) = node.attr("Element") {
            let z: u8 = el_num.trim().parse().map_err(|_| {
                ImportError::InvalidXml(format!(
                    "invalid Element `{el_num}` on <n id=\"{xml_id}\">"
                ))
            })?;
            element_symbol_from_z(z)
                .ok_or_else(|| {
                    ImportError::InvalidXml(format!(
                        "unknown atomic number `{z}` on <n id=\"{xml_id}\">"
                    ))
                })?
                .to_owned()
        } else {
            "C".to_owned()
        };

        let mut label_override: Option<String> = None;
        let mut superatom_formula: Option<String> = None;
        if let Some(label_text) = t_label {
            if is_superatom_node && node.attr("Element").is_none() {
                element = "*".to_owned();
                label_override = Some(label_text.clone());
                if nested_frag.is_some() {
                    superatom_formula = Some(label_text);
                }
            } else if node.attr("Element").is_none() && is_known_element_symbol(&label_text) {
                element = label_text;
            } else {
                label_override = Some(label_text);
            }
        }

        if id_map.contains_key(xml_id) {
            return Err(ImportError::InvalidXml(format!(
                "duplicate <n id=\"{xml_id}\">"
            )));
        }
        let aid = AtomId(*next_atom);
        *next_atom += 1;
        id_map.insert(xml_id.to_owned(), aid);
        if let Some(frag_id) = enclosing_fragment {
            fragment_atoms
                .entry(frag_id.to_owned())
                .or_default()
                .push(aid);
        }

        let mut atom = SceneAtom::new(aid, element, pos.x, pos.y);
        atom.label_override = label_override;
        if let Some(nh) = node.attr("NumHydrogens")
            && let Ok(h) = nh.trim().parse::<u8>()
        {
            atom.implicit_h = h;
        }
        if let Some(chg) = node.attr("Charge") {
            let parsed = chg.trim().parse::<i8>().map_err(|_| {
                ImportError::InvalidXml(format!("invalid Charge `{chg}` on <n id=\"{xml_id}\">"))
            })?;
            // ALWAYS preserve formal_charge so chemistry engines (RDKit/linter) see exact charge.
            atom.formal_charge = parsed;
            if parsed != 0
                && let Some(lbl) = atom.label_override.clone()
            {
                let (base, stripped_charge) = strip_trailing_charge_sign(&lbl, parsed);
                if node.attr("Element").is_none()
                    && !is_superatom_node
                    && is_known_element_symbol(base)
                {
                    atom.element = base.to_owned();
                }
                if let Some(h_count) = parse_simple_element_h_label(base, &atom.element) {
                    // Redundant label matching element + optional H + charge: clear label_override
                    // so the renderer formats the charge once from `atom.formal_charge`.
                    atom.label_override = None;
                    if h_count > 0 && node.attr("NumHydrogens").is_none() {
                        atom.implicit_h = h_count;
                    }
                } else if stripped_charge {
                    // Custom label (e.g. `CO2-`, `NMe3+`): strip redundant trailing charge sign
                    // so `atom.formal_charge` does not print a duplicate charge sign.
                    atom.label_override = (!base.is_empty()).then(|| base.to_owned());
                }
            }
        }
        if let Some(iso) = node.attr("Isotope") {
            let mass: u16 = iso.trim().parse().map_err(|_| {
                ImportError::InvalidXml(format!("invalid Isotope `{iso}` on <n id=\"{xml_id}\">"))
            })?;
            if mass > 0 {
                atom.isotope = Some(mass);
            }
        }
        // Mirror `cdx.rs` handling: collapse `H` with mass 2/3 and label `D`/`T` into the
        // explicit hydrogen isotope element symbol with no redundant label override.
        match (
            atom.element.as_str(),
            atom.isotope,
            atom.label_override.as_deref(),
        ) {
            ("H", Some(2), Some("D")) => {
                atom.element = "D".to_owned();
                atom.isotope = None;
                atom.label_override = None;
            }
            ("H", Some(3), Some("T")) => {
                atom.element = "T".to_owned();
                atom.isotope = None;
                atom.label_override = None;
            }
            _ => {}
        }
        if let Some(rad) = node.attr("Radical") {
            atom.radical_electrons = match rad.trim().to_ascii_lowercase().as_str() {
                "doublet" | "1" => 1,
                "singlet" | "triplet" | "diradical" | "2" => 2,
                _ => 0,
            };
        }
        if let Some(cip @ ("R" | "S" | "r" | "s")) = node.attr("AS").map(str::trim) {
            atom.cip = Some(cip.to_owned());
        }
        if let Some(est) = node.attr("EnhancedStereoType").map(str::trim) {
            let group_id = node
                .attr("EnhancedStereoGroupNum")
                .and_then(|s| s.trim().parse::<u16>().ok())
                .filter(|&g| g >= 1)
                .unwrap_or(1);
            let parsed_kind = match est.to_ascii_lowercase().as_str() {
                "absolute" | "abs" | "2" => Some(EnhancedStereoKind::Abs),
                "or" | "rel" | "relative" | "3" => Some(EnhancedStereoKind::Or { group_id }),
                "and" | "rac" | "racemic" | "4" => Some(EnhancedStereoKind::And { group_id }),
                _ => None,
            };
            if let Some(kind) = parsed_kind {
                enhanced_stereo_map.entry(kind).or_default().push(aid);
            }
        }
        atom.color = colors.fg_hex(node.attr("color")).or_else(|| {
            t_child.and_then(|t| uniform_text_color(t, colors))
        });
        scene.atoms.push(atom);

        if let (Some(formula), Some(frag_el)) = (superatom_formula, nested_frag)
            && let Some(internal_subgraph) = parse_cdxml_superatom_subgraph(frag_el, pos, colors)
        {
            let sup_id = SuperatomId(*next_superatom);
            *next_superatom += 1;
            scene.superatoms.push(SuperatomGroup {
                id: sup_id,
                attachment_atom: aid,
                display_formula: formula,
                collapsed: true,
                auto_rtl: true,
                internal_subgraph,
            });
        }
        return Ok(());
    }

    let next_frag = if node.name == "fragment" {
        node.attr("id").map(str::trim).filter(|s| !s.is_empty())
    } else {
        enclosing_fragment
    };
    for child in &node.children {
        collect_cdxml_atoms(
            child,
            next_frag,
            colors,
            scene,
            id_map,
            raw_multi_attachments,
            fragment_atoms,
            enhanced_stereo_map,
            next_atom,
            next_superatom,
        )?;
    }
    Ok(())
}

/// Returns the shared non-black color if every non-empty `<s>` run in `t` carries the same color.
fn uniform_text_color(t: &XmlElement, colors: &CdxmlColorTable) -> Option<String> {
    let mut found: Option<String> = None;
    for s in t.children.iter().filter(|c| c.name == "s" && !c.text.is_empty()) {
        let c = colors.fg_hex(s.attr("color"))?;
        match &found {
            None => found = Some(c),
            Some(prev) if prev == &c => {}
            Some(_) => return None,
        }
    }
    found
}

/// Strips a trailing formal-charge suffix (e.g. `+`, `-`, `−`, `⁺`, `⁻`, `2+`, `2−`) that
/// duplicates `charge`, returning `(base_label, did_strip)`.
fn strip_trailing_charge_sign(label: &str, charge: i8) -> (&str, bool) {
    let trimmed = label.trim();
    if trimmed.is_empty() || charge == 0 {
        return (trimmed, false);
    }
    let mag = charge.unsigned_abs();
    let is_pos = charge > 0;

    // 1. Check trailing sign character (`+`/`⁺` or `-`/`−`/`⁻`), optionally preceded by magnitude digits.
    let sign_char = trimmed.chars().next_back();
    let matches_sign = match sign_char {
        Some('+' | '\u{207A}') => is_pos,
        Some('-' | '\u{2212}' | '\u{207B}') => !is_pos,
        _ => false,
    };
    if matches_sign && let Some(ch) = sign_char {
        let before_sign = trimmed[..trimmed.len() - ch.len_utf8()].trim_end();
        if mag > 1 {
            let mag_ascii = mag.to_string();
            if let Some(rest) = before_sign.strip_suffix(&mag_ascii) {
                return (rest.trim_end(), true);
            }
            let mag_super: String = mag_ascii
                .chars()
                .map(|c| match c {
                    '0' => '⁰',
                    '1' => '¹',
                    '2' => '²',
                    '3' => '³',
                    '4' => '⁴',
                    '5' => '⁵',
                    '6' => '⁶',
                    '7' => '⁷',
                    '8' => '⁸',
                    '9' => '⁹',
                    other => other,
                })
                .collect();
            if let Some(rest) = before_sign.strip_suffix(&mag_super) {
                return (rest.trim_end(), true);
            }
        }
        return (before_sign, true);
    }

    // 2. Check `+2` / `-2` / `−2` ordering when |charge| > 1.
    if mag > 1 {
        let mag_ascii = mag.to_string();
        if let Some(before_mag) = trimmed.strip_suffix(&mag_ascii) {
            let sign_before = before_mag.chars().next_back();
            let ok = match sign_before {
                Some('+' | '\u{207A}') => is_pos,
                Some('-' | '\u{2212}' | '\u{207B}') => !is_pos,
                _ => false,
            };
            if ok && let Some(ch) = sign_before {
                return (before_mag[..before_mag.len() - ch.len_utf8()].trim_end(), true);
            }
        }
    }

    (trimmed, false)
}

/// If `base` is simply `element`, `{element}H[n]`, or `H[n]{element}` (ASCII or Unicode
/// subscript digits), returns `Some(h_count)`. Returns `None` for custom/group labels.
fn parse_simple_element_h_label(base: &str, element: &str) -> Option<u8> {
    let base = base.trim();
    if base.is_empty() || element.is_empty() {
        return None;
    }
    if base == element {
        return Some(0);
    }
    let parse_h_suffix = |s: &str| -> Option<u8> {
        let digits = s.strip_prefix('H')?;
        if digits.is_empty() {
            return Some(1);
        }
        let ascii: String = digits
            .chars()
            .map(|c| match c {
                '₀' => '0',
                '₁' => '1',
                '₂' => '2',
                '₃' => '3',
                '₄' => '4',
                '₅' => '5',
                '₆' => '6',
                '₇' => '7',
                '₈' => '8',
                '₉' => '9',
                other => other,
            })
            .collect();
        let n: u8 = ascii.parse().ok()?;
        (1..=9).contains(&n).then_some(n)
    };
    if let Some(rest) = base.strip_prefix(element)
        && let Some(n) = parse_h_suffix(rest)
    {
        return Some(n);
    }
    if let Some(rest) = base.strip_suffix(element)
        && let Some(n) = parse_h_suffix(rest)
    {
        return Some(n);
    }
    None
}

/// Parses a nested CDXML `<fragment>` inside a Nickname/Fragment `<n>` into an anchor-relative
/// [`SuperatomSubgraph`], returning `None` for multi-attachment linkers (which connect to the
/// parent graph through more than one distinct internal atom) so the caller keeps them as `*`
/// with their `label_override` intact.
fn parse_cdxml_superatom_subgraph(
    frag: &XmlElement,
    anchor: Point2D,
    colors: &CdxmlColorTable,
) -> Option<SuperatomSubgraph> {
    let mut atoms: Vec<SceneAtom> = Vec::new();
    let mut id_map: BTreeMap<String, AtomId> = BTreeMap::new();
    let mut ext_conn_ids: BTreeSet<String> = BTreeSet::new();
    let mut next_id = 1u64;

    for child in &frag.children {
        if child.name != "n" {
            continue;
        }
        let Some(xml_id) = child.attr("id") else {
            continue;
        };
        if matches!(
            child.attr("NodeType").map(str::trim),
            Some("ExternalConnectionPoint")
        ) {
            ext_conn_ids.insert(xml_id.to_owned());
            continue;
        }
        let pos = child
            .attr("p")
            .and_then(|p| parse_xy(p).ok())
            .map_or(Point2D::default(), |(x, y_down)| {
                Point2D::new(x - anchor.x, -y_down - anchor.y)
            });
        let element = child
            .attr("Element")
            .and_then(|s| s.trim().parse::<u8>().ok())
            .and_then(element_symbol_from_z)
            .unwrap_or("C");
        if id_map.contains_key(xml_id) {
            continue;
        }
        let aid = AtomId(next_id);
        next_id += 1;
        id_map.insert(xml_id.to_owned(), aid);
        let mut atom = SceneAtom::new(aid, element, pos.x, pos.y);
        if let Some(chg) = child.attr("Charge").and_then(|s| s.trim().parse::<i8>().ok()) {
            atom.formal_charge = chg;
        }
        if let Some(iso) = child.attr("Isotope").and_then(|s| s.trim().parse::<u16>().ok())
            && iso > 0
        {
            atom.isotope = Some(iso);
        }
        if let Some(nh) = child
            .attr("NumHydrogens")
            .and_then(|s| s.trim().parse::<u8>().ok())
        {
            atom.implicit_h = nh;
        }
        if let Some(rad) = child.attr("Radical") {
            atom.radical_electrons = match rad.trim().to_ascii_lowercase().as_str() {
                "doublet" | "1" => 1,
                "singlet" | "triplet" | "diradical" | "2" => 2,
                _ => 0,
            };
        }
        if let Some(cip @ ("R" | "S" | "r" | "s")) = child.attr("AS").map(str::trim) {
            atom.cip = Some(cip.to_owned());
        }
        atom.color = colors.fg_hex(child.attr("color"));
        atoms.push(atom);
    }

    if atoms.is_empty() {
        let aid = AtomId(1);
        return Some(SuperatomSubgraph {
            atoms: vec![SceneAtom::new(aid, "*", 0.0, 0.0)],
            bonds: Vec::new(),
            internal_attachment_atom: aid,
        });
    }

    let mut bonds: Vec<SceneBond> = Vec::new();
    let mut seen_pairs: BTreeSet<(AtomId, AtomId)> = BTreeSet::new();
    let mut attachments: BTreeSet<AtomId> = BTreeSet::new();
    let mut next_bid = 1u64;

    for child in &frag.children {
        if child.name != "b" {
            continue;
        }
        let (Some(b_ref), Some(e_ref)) = (child.attr("B"), child.attr("E")) else {
            continue;
        };
        if ext_conn_ids.contains(b_ref) {
            if let Some(&aid) = id_map.get(e_ref) {
                attachments.insert(aid);
            }
            continue;
        }
        if ext_conn_ids.contains(e_ref) {
            if let Some(&aid) = id_map.get(b_ref) {
                attachments.insert(aid);
            }
            continue;
        }
        let (Some(&a1), Some(&a2)) = (id_map.get(b_ref), id_map.get(e_ref)) else {
            continue;
        };
        if a1 == a2 || !seen_pairs.insert((a1.min(a2), a1.max(a2))) {
            continue;
        }
        let order = match child
            .attr("Order")
            .map(|s| s.trim().to_ascii_lowercase())
            .as_deref()
        {
            None | Some("1" | "single" | "dative" | "hydrogen" | "0" | "zero") => BondOrder::Single,
            Some("2" | "double") => BondOrder::Double,
            Some("3" | "triple") => BondOrder::Triple,
            Some("4" | "quadruple") => BondOrder::Quadruple,
            Some("1.5" | "aromatic" | "delocalized") => BondOrder::Aromatic,
            _ => BondOrder::Single,
        };
        let (begin, end, stereo, reversed) = parse_cdxml_bond_display(child, a1, a2);
        let mut bond = SceneBond::new(BondId(next_bid), begin, end, order);
        bond.stereo = stereo;
        bond.double_bond_offset = parse_cdxml_double_position(child, reversed);
        if let Some(cip @ ("E" | "Z")) = child.attr("BS").map(str::trim) {
            bond.cip = Some(cip.to_owned());
        }
        bond.color = colors.fg_hex(child.attr("color"));
        bonds.push(bond);
        next_bid += 1;
    }

    if attachments.len() > 1 {
        return None;
    }
    let internal_attachment_atom = attachments.first().copied().unwrap_or(atoms[0].id);
    Some(SuperatomSubgraph {
        atoms,
        bonds,
        internal_attachment_atom,
    })
}

fn parse_cdxml_bond_display(
    node: &XmlElement,
    mut_b: AtomId,
    mut_e: AtomId,
) -> (AtomId, AtomId, BondStereo, bool) {
    match node.attr("Display").map(str::trim) {
        Some("WedgeBegin" | "HollowWedgeBegin") => (mut_b, mut_e, BondStereo::SolidWedge, false),
        Some("WedgeEnd" | "HollowWedgeEnd") => (mut_e, mut_b, BondStereo::SolidWedge, true),
        Some("WedgedHashBegin" | "Hash") => (mut_b, mut_e, BondStereo::HashedWedge, false),
        Some("WedgedHashEnd") => (mut_e, mut_b, BondStereo::HashedWedge, true),
        Some("Bold") => (mut_b, mut_e, BondStereo::Bold, false),
        Some("Dash" | "Dashed" | "WedgeDash" | "Dot" | "DashDot") => {
            (mut_b, mut_e, BondStereo::Dashed, false)
        }
        Some("Wavy" | "Crossed" | "WavyWedgeBegin") => (mut_b, mut_e, BondStereo::Wavy, false),
        Some("WavyWedgeEnd") => (mut_e, mut_b, BondStereo::Wavy, true),
        None | Some("Solid") => {
            let is_undercut = node
                .attr("bsDisplay")
                .is_some_and(|v| v.trim().eq_ignore_ascii_case("front_undercut"))
                || node
                    .attr("CrossingBonds")
                    .is_some_and(|v| !v.trim().is_empty());
            if is_undercut {
                (mut_b, mut_e, BondStereo::FrontUndercut, false)
            } else {
                (mut_b, mut_e, BondStereo::None, false)
            }
        }
        _ => (mut_b, mut_e, BondStereo::None, false),
    }
}

fn parse_cdxml_double_position(node: &XmlElement, reversed: bool) -> DoubleBondOffset {
    let side = match node
        .attr("DoublePosition")
        .map(|s| s.trim().to_ascii_lowercase())
        .as_deref()
    {
        Some("left") => DoubleBondOffset::Left,
        Some("center") => DoubleBondOffset::Center,
        Some("right") => DoubleBondOffset::Right,
        _ => DoubleBondOffset::Auto,
    };
    if reversed {
        match side {
            DoubleBondOffset::Left => DoubleBondOffset::Right,
            DoubleBondOffset::Right => DoubleBondOffset::Left,
            other => other,
        }
    } else {
        side
    }
}

fn collect_cdxml_rest<'a>(
    node: &'a XmlElement,
    inside_atom: bool,
    scene: &mut SceneGraph,
    state: &mut CdxmlRestState<'a>,
) -> Result<(), ImportError> {
    match node.name.as_str() {
        "n" => {
            // Nested children inside `<n>` (like `<t>`) were already handled in Pass 1.
            return Ok(());
        }
        "b" => {
            if scene.bonds.len() >= MAX_IMPORT_BONDS {
                return Err(ImportError::ResourceLimitExceeded(format!(
                    "CDXML bond count exceeds {MAX_IMPORT_BONDS}"
                )));
            }
            let b_ref = node
                .attr("B")
                .ok_or_else(|| ImportError::InvalidXml("<b> bond missing `B` endpoint".to_owned()))?;
            let e_ref = node
                .attr("E")
                .ok_or_else(|| ImportError::InvalidXml("<b> bond missing `E` endpoint".to_owned()))?;
            if let Some((ring_atom_ids, external_atom)) = state
                .multi_attachments
                .get(b_ref)
                .and_then(|r| state.node_id_map.get(e_ref).map(|&ext| (r.clone(), ext)))
                .or_else(|| {
                    state
                        .multi_attachments
                        .get(e_ref)
                        .and_then(|r| state.node_id_map.get(b_ref).map(|&ext| (r.clone(), ext)))
                })
            {
                let order = match node
                    .attr("Order")
                    .map(|s| s.trim().to_ascii_lowercase())
                    .as_deref()
                {
                    Some("2" | "double") => BondOrder::Double,
                    Some("3" | "triple") => BondOrder::Triple,
                    Some("4" | "quadruple") => BondOrder::Quadruple,
                    Some("1.5" | "aromatic" | "delocalized") => BondOrder::Aromatic,
                    _ => BondOrder::Single,
                };
                let bid = BondId(state.next_bond);
                state.next_bond += 1;
                if let Some(xml_id) = node.attr("id").map(str::trim).filter(|s| !s.is_empty()) {
                    state.bond_id_map.insert(xml_id.to_owned(), bid);
                }
                scene.ring_crossing_bonds.push(RingCrossingBond {
                    id: bid,
                    ring_atom_ids,
                    external_atom,
                    order,
                    color: state.colors.fg_hex(node.attr("color")),
                });
                return Ok(());
            }
            let Some(&mut_b) = state.node_id_map.get(b_ref) else {
                return Err(ImportError::InvalidXml(format!(
                    "<b> references unknown atom B=\"{b_ref}\""
                )));
            };
            let Some(&mut_e) = state.node_id_map.get(e_ref) else {
                return Err(ImportError::InvalidXml(format!(
                    "<b> references unknown atom E=\"{e_ref}\""
                )));
            };
            if mut_b == mut_e {
                return Err(ImportError::InvalidXml(format!(
                    "<b> self-loop bond on atom \"{b_ref}\""
                )));
            }
            let pair = (mut_b.min(mut_e), mut_b.max(mut_e));
            if !state.seen_bond_pairs.insert(pair) {
                return Err(ImportError::InvalidXml(format!(
                    "duplicate <b> bond between atoms B=\"{b_ref}\" and E=\"{e_ref}\""
                )));
            }
            let order_raw = node.attr("Order").map(|s| s.trim().to_ascii_lowercase());
            let (order, coord_kind) = match order_raw.as_deref() {
                None | Some("1" | "single") => (BondOrder::Single, MolBondKind::Standard),
                Some("2" | "double") => (BondOrder::Double, MolBondKind::Standard),
                Some("3" | "triple") => (BondOrder::Triple, MolBondKind::Standard),
                Some("4" | "quadruple") => (BondOrder::Quadruple, MolBondKind::Standard),
                Some("1.5" | "aromatic" | "delocalized") => {
                    (BondOrder::Aromatic, MolBondKind::Standard)
                }
                Some("dative") => (BondOrder::Single, MolBondKind::Dative),
                Some("hydrogen" | "0" | "zero") => (BondOrder::Single, MolBondKind::ZeroOrder),
                Some(other) => {
                    return Err(ImportError::InvalidXml(format!(
                        "unsupported bond Order `{other}`"
                    )));
                }
            };
            let (begin, end, stereo, reversed) = match coord_kind {
                MolBondKind::Dative => (mut_b, mut_e, BondStereo::None, false),
                MolBondKind::ZeroOrder => (mut_b, mut_e, BondStereo::Dashed, false),
                MolBondKind::Standard => parse_cdxml_bond_display(node, mut_b, mut_e),
            };
            let bid = BondId(state.next_bond);
            state.next_bond += 1;
            let mut bond = SceneBond::new(bid, begin, end, order);
            bond.stereo = stereo;
            bond.double_bond_offset = parse_cdxml_double_position(node, reversed);
            if let Some(cip @ ("E" | "Z")) = node.attr("BS").map(str::trim) {
                bond.cip = Some(cip.to_owned());
            }
            bond.color = state.colors.fg_hex(node.attr("color"));
            if let Some(xml_id) = node.attr("id").map(str::trim).filter(|s| !s.is_empty()) {
                state.bond_id_map.insert(xml_id.to_owned(), bid);
            }
            match coord_kind {
                MolBondKind::Standard => {}
                MolBondKind::Dative => {
                    state.coordination_bonds.push(CoordinationBond::Dative {
                        from_atom: mut_b,
                        to_metal: mut_e,
                    });
                }
                MolBondKind::ZeroOrder => {
                    let style = if node
                        .attr("Display")
                        .is_some_and(|d| d.trim().eq_ignore_ascii_case("dot"))
                    {
                        ZeroOrderStyle::Dotted
                    } else {
                        ZeroOrderStyle::Dashed
                    };
                    state.coordination_bonds.push(CoordinationBond::ZeroOrder {
                        a: mut_b,
                        b: mut_e,
                        style,
                    });
                }
            }
            scene.bonds.push(bond);
            return Ok(());
        }
        "t" if !inside_atom => {
            let pos = if let Some(p_str) = node.attr("p") {
                let (x, y_down) = parse_xy(p_str)?;
                Point2D::new(x, -y_down)
            } else if let Some(bb) = node.attr("BoundingBox") {
                let (x1, y1, x2, y2) = parse_bbox4(bb)?;
                Point2D::new(0.5 * (x1 + x2), -0.5 * (y1 + y2))
            } else {
                return Ok(());
            };
            let (content, size_pt) = extract_cdxml_rich_text(node, state.colors);
            if !content.is_empty() {
                if state.pending_text_boxes.len() >= MAX_IMPORT_TEXT_BOXES {
                    return Err(ImportError::ResourceLimitExceeded(format!(
                        "CDXML text box count exceeds {MAX_IMPORT_TEXT_BOXES}"
                    )));
                }
                let align = match node
                    .attr("Justification")
                    .or_else(|| node.attr("CaptionJustification"))
                    .map(|s| s.trim().to_ascii_lowercase())
                    .as_deref()
                {
                    Some("center") => TextAlign::Center,
                    Some("right") => TextAlign::Right,
                    _ => TextAlign::Left,
                };
                let xml_id = node
                    .attr("id")
                    .map(str::trim)
                    .filter(|s| !s.is_empty())
                    .map(str::to_owned);
                state.pending_text_boxes.push((
                    xml_id,
                    TextBox {
                        id: TextBoxId(0),
                        pos,
                        content,
                        font_size_pt: size_pt.clamp(4.0, 72.0),
                        align,
                        bg_fill_hex: None,
                        padding_pt: 0.0,
                    },
                ));
            }
            return Ok(());
        }
        "arrow" => {
            let legacy_type = node
                .attr("id")
                .and_then(|id| state.superseded_arrow_types.get(id.trim()))
                .map(String::as_str);
            if let Some(arr) =
                parse_cdxml_arrow(node, state.next_arrow, state.colors, legacy_type)?
            {
                if scene.arrows.len() >= MAX_IMPORT_ARROWS {
                    return Err(ImportError::ResourceLimitExceeded(format!(
                        "CDXML arrow count exceeds {MAX_IMPORT_ARROWS}"
                    )));
                }
                if let Some(xml_id) = node.attr("id").map(str::trim).filter(|s| !s.is_empty()) {
                    state
                        .arrow_xml_index
                        .insert(xml_id.to_owned(), scene.arrows.len());
                }
                scene.arrows.push(arr);
                state.next_arrow += 1;
            }
            return Ok(());
        }
        "graphic" => {
            if node
                .attr("GraphicType")
                .is_some_and(|g| g.trim().eq_ignore_ascii_case("ColoredMolecularArea"))
            {
                state.colored_areas.push(node);
                return Ok(());
            }
            if node
                .attr("GraphicType")
                .is_some_and(|g| g.trim().eq_ignore_ascii_case("Bracket"))
            {
                if state.bracket_graphics.len() >= MAX_BRACKETS {
                    return Err(ImportError::ResourceLimitExceeded(format!(
                        "CDXML bracket graphic count exceeds {MAX_BRACKETS}"
                    )));
                }
                let kind = parse_cdxml_bracket_kind(node.attr("BracketType"));
                let bbox_yup = node.attr("BoundingBox").and_then(|bb| {
                    parse_bbox4(bb).ok().map(|(x1, y1, x2, y2)| {
                        (x1.min(x2), (-y1).min(-y2), x1.max(x2), (-y1).max(-y2))
                    })
                });
                let label = node
                    .attr("SRULabel")
                    .or_else(|| node.attr("Label"))
                    .map(|s| s.trim().to_owned())
                    .filter(|s| !s.is_empty());
                state.bracket_graphics.push(CdxmlBracketGraphic {
                    xml_id: node
                        .attr("id")
                        .map(str::trim)
                        .filter(|s| !s.is_empty())
                        .map(str::to_owned),
                    kind,
                    bbox_yup,
                    label,
                });
                return Ok(());
            }
            // Skip legacy `<graphic>` arrows superseded by a modern `<arrow>` object.
            if node
                .attr("SupersededBy")
                .map(str::trim)
                .is_some_and(|target| state.arrow_xml_ids.contains(target))
            {
                return Ok(());
            }
            let is_arrow = node.attr("ArrowType").is_some_and(|t| {
                let trimmed = t.trim();
                !trimmed.is_empty()
                    && !trimmed.eq_ignore_ascii_case("nohead")
                    && !trimmed.eq_ignore_ascii_case("none")
            });
            if is_arrow
                && let Some(arr) = parse_cdxml_arrow(node, state.next_arrow, state.colors, None)?
            {
                if scene.arrows.len() >= MAX_IMPORT_ARROWS {
                    return Err(ImportError::ResourceLimitExceeded(format!(
                        "CDXML arrow count exceeds {MAX_IMPORT_ARROWS}"
                    )));
                }
                if let Some(xml_id) = node.attr("id").map(str::trim).filter(|s| !s.is_empty()) {
                    state
                        .arrow_xml_index
                        .insert(xml_id.to_owned(), scene.arrows.len());
                }
                scene.arrows.push(arr);
                state.next_arrow += 1;
            }
            return Ok(());
        }
        "step" => {
            let split_ids = |key: &str| -> Vec<String> {
                node.attr(key)
                    .map(|v| v.split_whitespace().map(str::to_owned).collect())
                    .unwrap_or_default()
            };
            let arrow_ids = split_ids("ReactionStepArrows");
            let above_ids = split_ids("ReactionStepObjectsAboveArrow");
            let below_ids = split_ids("ReactionStepObjectsBelowArrow");
            if !arrow_ids.is_empty() && (!above_ids.is_empty() || !below_ids.is_empty()) {
                state.reaction_steps.push(CdxmlReactionStep {
                    arrow_ids,
                    above_ids,
                    below_ids,
                });
            }
            return Ok(());
        }
        "bracketedgroup" => {
            if state.bracket_groups.len() >= MAX_BRACKETS {
                return Err(ImportError::ResourceLimitExceeded(format!(
                    "CDXML bracketed group count exceeds {MAX_BRACKETS}"
                )));
            }
            state.bracket_groups.push(node);
            // Still descend in case foreign files nest fragments/nodes inside `<bracketedgroup>`.
        }
        name if name.eq_ignore_ascii_case("coloredmoleculararea") => {
            state.colored_areas.push(node);
            return Ok(());
        }
        _ => {}
    }

    for child in &node.children {
        collect_cdxml_rest(child, inside_atom || node.name == "n", scene, state)?;
    }
    Ok(())
}

fn parse_cdxml_arrow(
    node: &XmlElement,
    id: u64,
    colors: &CdxmlColorTable,
    legacy_arrow_type: Option<&str>,
) -> Result<Option<SchemeArrow>, ImportError> {
    let is_arc_graphic = node.name == "graphic"
        && node
            .attr("GraphicType")
            .is_some_and(|g| g.trim().eq_ignore_ascii_case("Arc"));

    let (mut start, mut end, arc_graphic_sweep) = if is_arc_graphic {
        let Some(bb) = node.attr("BoundingBox") else {
            return Ok(None);
        };
        let (x1, y1, x2, y2) = parse_bbox4(bb)?;
        // Legacy Arc graphics store head first and arc center second, with AngularSize from head to tail.
        let head = Point2D::new(x1, -y1);
        let center = Point2D::new(x2, -y2);
        let sweep = node
            .attr("AngularSize")
            .and_then(|s| s.trim().parse::<f64>().ok())
            .filter(|v| v.is_finite() && *v != 0.0)
            .unwrap_or(90.0);
        let (sin, cos) = sweep.to_radians().sin_cos();
        let (rx, ry) = (head.x - center.x, head.y - center.y);
        let tail = Point2D::new(
            center.x + rx * cos - ry * sin,
            center.y + rx * sin + ry * cos,
        );
        (tail, head, Some(-sweep))
    } else if let (Some(tail), Some(head)) = (node.attr("Tail3D"), node.attr("Head3D")) {
        let (tx, ty) = parse_xy_prefix(tail)?;
        let (hx, hy) = parse_xy_prefix(head)?;
        (Point2D::new(tx, -ty), Point2D::new(hx, -hy), None)
    } else if let (Some(st), Some(en)) = (node.attr("Start"), node.attr("End")) {
        let (sx, sy) = parse_xy(st)?;
        let (ex, ey) = parse_xy(en)?;
        (Point2D::new(sx, -sy), Point2D::new(ex, -ey), None)
    } else if let Some(bb) = node.attr("BoundingBox") {
        // In CDXML `<graphic GraphicType="Line" ArrowType="...">`, BoundingBox consistently
        // stores `head_x head_y tail_x tail_y` regardless of arrow direction.
        let (x1, y1, x2, y2) = parse_bbox4(bb)?;
        if node.name == "graphic" {
            (Point2D::new(x2, -y2), Point2D::new(x1, -y1), None)
        } else {
            (Point2D::new(x1, -y1), Point2D::new(x2, -y2), None)
        }
    } else {
        return Ok(None);
    };

    if (end.x - start.x).hypot(end.y - start.y) < 1e-3 {
        return Ok(None);
    }

    let arrow_type = node
        .attr("ArrowType")
        .or(legacy_arrow_type)
        .or_else(|| node.attr("ArrowheadType"))
        .map(|s| s.trim().to_ascii_lowercase());
    let head_type = node
        .attr("ArrowheadType")
        .map(|s| s.trim().to_ascii_lowercase());
    let parse_end_style = |attr: Option<&str>| -> Option<String> {
        let val = attr?.trim().to_ascii_lowercase();
        matches!(val.as_str(), "full" | "halfleft" | "halfright").then_some(val)
    };
    let head_style = parse_end_style(node.attr("ArrowheadHead"));
    let tail_style = parse_end_style(node.attr("ArrowheadTail"));
    let has_explicit_none_head = node
        .attr("ArrowheadHead")
        .is_some_and(|v| v.trim().eq_ignore_ascii_case("none"));
    if node.name == "arrow" && has_explicit_none_head && tail_style.is_none() {
        return Ok(None);
    }

    let reversed = node.name == "arrow" && head_style.is_none() && tail_style.is_some();
    if reversed {
        std::mem::swap(&mut start, &mut end);
    }

    let raw_angular_size = if let Some(sw) = arc_graphic_sweep {
        Some(sw)
    } else {
        node.attr("AngularSize")
            .and_then(|s| s.trim().parse::<f64>().ok())
            .filter(|v| v.is_finite() && *v != 0.0)
            .map(|sw| if reversed { -sw } else { sw })
    };

    let is_curved = raw_angular_size.is_some()
        || node.attr("CurvePoints").is_some()
        || is_arc_graphic;

    let active_head = if reversed {
        tail_style.as_deref()
    } else {
        head_style.as_deref()
    };
    let is_half = |s: &str| matches!(s, "halfleft" | "halfright" | "halfhead" | "fishhook");
    let has_shaft_spacing = node
        .attr("ShaftSpacing")
        .and_then(|s| s.trim().parse::<f64>().ok())
        .is_some_and(|v| v.is_finite() && v > 0.0);

    let mut kind = if node
        .attr("ArrowEquilibrium")
        .is_some_and(|v| v.eq_ignore_ascii_case("yes") || v == "true")
        || matches!(
            arrow_type.as_deref(),
            Some("equilibrium" | "reversible" | "equilib")
        )
        || (head_style.as_deref().is_some_and(is_half)
            && tail_style.as_deref().is_some_and(is_half))
        || (head_style.is_some() && tail_style.is_some() && has_shaft_spacing)
    {
        ArrowKind::Equilibrium
    } else if matches!(arrow_type.as_deref(), Some("retrosynthetic" | "retro"))
        || (matches!(head_type.as_deref(), Some("angle")) && has_shaft_spacing)
    {
        ArrowKind::Retrosynthetic
    } else if matches!(arrow_type.as_deref(), Some("hollow"))
        || matches!(head_type.as_deref(), Some("hollow"))
    {
        ArrowKind::BlockWide
    } else if matches!(arrow_type.as_deref(), Some("resonance"))
        || (head_style.is_some() && tail_style.is_some())
    {
        ArrowKind::Resonance
    } else if is_curved
        && active_head
            .or(arrow_type.as_deref())
            .is_some_and(is_half)
    {
        ArrowKind::CurvedFishhook
    } else if is_curved {
        ArrowKind::CurvedMechanism
    } else {
        ArrowKind::Straight
    };

    if kind == ArrowKind::CurvedMechanism
        && node
            .attr("bsKind")
            .is_some_and(|k| k.trim().eq_ignore_ascii_case("curved_byproduct"))
    {
        kind = ArrowKind::CurvedByproduct;
    }

    let mut control = raw_angular_size
        .map(|sw| control_from_chord_frame(start, end, 0.5, bulge_from_sweep(sw)));

    if let Some(bs_ctrl) = node.attr("bsControl").map(str::trim) {
        if bs_ctrl.eq_ignore_ascii_case("auto") {
            if let Some(sw) = raw_angular_size {
                if (sweep_from_bulge(-0.32) - sw).abs() < 0.2 {
                    control = None;
                }
            } else {
                control = None;
            }
        } else if let Ok((along, right)) = parse_xy(bs_ctrl) {
            let agrees = raw_angular_size
                .is_none_or(|sw| (sweep_from_bulge(right) - sw).abs() < 0.2);
            if agrees {
                control = Some(control_from_chord_frame(start, end, along, right));
            }
        }
    }

    let width_pt = node
        .attr("LineWidth")
        .and_then(|w| w.trim().parse::<f64>().ok())
        .filter(|&w| w.is_finite() && w > 0.0);
    let color = colors.fg_hex(node.attr("color"));
    let fill_hex = node
        .attr("bsFillHex")
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .map(str::to_owned);
    let above_offset_pt = node
        .attr("bsAboveOffset")
        .and_then(|v| v.trim().parse::<f64>().ok())
        .filter(|v| v.is_finite())
        .unwrap_or(0.0);
    let below_offset_pt = node
        .attr("bsBelowOffset")
        .and_then(|v| v.trim().parse::<f64>().ok())
        .filter(|v| v.is_finite())
        .unwrap_or(0.0);
    let above_label = node
        .attr("conditions_above")
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .map(RichText::plain);
    let below_label = node
        .attr("conditions_below")
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .map(RichText::plain);

    Ok(Some(SchemeArrow {
        id: ArrowId(id),
        kind,
        start,
        end,
        control,
        color,
        width_pt,
        fill_hex,
        above_label,
        below_label,
        above_offset_pt,
        below_offset_pt,
    }))
}

fn append_rich_text(slot: &mut Option<RichText>, next: RichText) {
    if next.is_empty() {
        return;
    }
    match slot {
        None => *slot = Some(next),
        Some(existing) => {
            if !existing.is_empty() {
                existing.runs.push(RichRun::plain("\n"));
            }
            existing.runs.extend(next.runs);
        }
    }
}

fn attach_cdxml_reaction_conditions(
    scene: &mut SceneGraph,
    pending_text_boxes: Vec<(Option<String>, TextBox)>,
    arrow_xml_index: &BTreeMap<String, usize>,
    superseded_redirect: &BTreeMap<String, String>,
    steps: &[CdxmlReactionStep],
) {
    let mut text_by_xml_id: BTreeMap<String, usize> = BTreeMap::new();
    for (idx, (xml_id, _)) in pending_text_boxes.iter().enumerate() {
        if let Some(id) = xml_id {
            text_by_xml_id.entry(id.clone()).or_insert(idx);
        }
    }

    let mut claimed: BTreeSet<usize> = BTreeSet::new();
    for step in steps {
        let arrow_idx = step.arrow_ids.iter().find_map(|raw_id| {
            arrow_xml_index.get(raw_id).copied().or_else(|| {
                superseded_redirect
                    .get(raw_id)
                    .and_then(|target| arrow_xml_index.get(target).copied())
            })
        });
        let Some(arrow_idx) = arrow_idx else {
            continue;
        };
        for tid in &step.above_ids {
            if let Some(&t_idx) = text_by_xml_id.get(tid)
                && claimed.insert(t_idx)
            {
                let content = pending_text_boxes[t_idx].1.content.clone();
                append_rich_text(&mut scene.arrows[arrow_idx].above_label, content);
            }
        }
        for tid in &step.below_ids {
            if let Some(&t_idx) = text_by_xml_id.get(tid)
                && claimed.insert(t_idx)
            {
                let content = pending_text_boxes[t_idx].1.content.clone();
                append_rich_text(&mut scene.arrows[arrow_idx].below_label, content);
            }
        }
    }

    let mut next_id = 1u64;
    for (idx, (_, mut tb)) in pending_text_boxes.into_iter().enumerate() {
        if claimed.contains(&idx) {
            continue;
        }
        tb.id = TextBoxId(next_id);
        next_id += 1;
        scene.text_boxes.push(tb);
    }
}

fn parse_cdxml_bracket_kind(attr: Option<&str>) -> BracketKind {
    match attr
        .map(|s| s.trim().to_ascii_lowercase())
        .as_deref()
    {
        Some("curlypair" | "curly" | "brace" | "bracepair") => BracketKind::Curly,
        Some("roundpair" | "round" | "paren" | "parenpair" | "parentheses") => BracketKind::Round,
        _ => BracketKind::Square,
    }
}

fn resolve_cdxml_brackets(
    scene: &SceneGraph,
    node_id_map: &BTreeMap<String, AtomId>,
    fragment_atoms: &BTreeMap<String, Vec<AtomId>>,
    bond_id_map: &BTreeMap<String, BondId>,
    bracket_groups: &[&XmlElement],
    bracket_graphics: &[CdxmlBracketGraphic],
) -> Result<Vec<PolymerBracket>, ImportError> {
    let gfx_by_id: BTreeMap<&str, &CdxmlBracketGraphic> = bracket_graphics
        .iter()
        .filter_map(|g| g.xml_id.as_deref().map(|id| (id, g)))
        .collect();
    let mut claimed_graphics: BTreeSet<String> = BTreeSet::new();
    let mut brackets: Vec<PolymerBracket> = Vec::new();

    for (idx, group) in bracket_groups.iter().enumerate() {
        if brackets.len() >= MAX_IMPORT_BRACKETS {
            return Err(ImportError::ResourceLimitExceeded(format!(
                "CDXML bracket count exceeds {MAX_IMPORT_BRACKETS}"
            )));
        }
        let mut atom_ids = Vec::new();
        let mut seen_atoms = BTreeSet::new();
        if let Some(obj_ids) = group.attr("BracketedObjectIDs") {
            for tok in obj_ids.split_whitespace() {
                if let Some(&aid) = node_id_map.get(tok) {
                    if seen_atoms.insert(aid) {
                        atom_ids.push(aid);
                    }
                } else if let Some(frags) = fragment_atoms.get(tok) {
                    for &aid in frags {
                        if seen_atoms.insert(aid) {
                            atom_ids.push(aid);
                        }
                    }
                }
            }
        }

        let mut kind = parse_cdxml_bracket_kind(group.attr("BracketType"));
        let mut crossed_bond_ids = Vec::new();
        let mut seen_bonds = BTreeSet::new();
        let mut inner_seeds = Vec::new();

        for child in &group.children {
            if child.name == "bracketattachment" {
                if let Some(gid) = child.attr("GraphicID").map(str::trim).filter(|s| !s.is_empty())
                {
                    claimed_graphics.insert(gid.to_owned());
                    if let Some(gfx) = gfx_by_id.get(gid) {
                        kind = gfx.kind;
                    }
                }
                for cb in &child.children {
                    if cb.name == "crossingbond" {
                        if let Some(b_xml) = cb.attr("BondID").map(str::trim)
                            && let Some(&bid) = bond_id_map.get(b_xml)
                            && seen_bonds.insert(bid)
                        {
                            crossed_bond_ids.push(bid);
                        }
                        if let Some(a_xml) = cb.attr("InnerAtomID").map(str::trim)
                            && let Some(&aid) = node_id_map.get(a_xml)
                        {
                            inner_seeds.push(aid);
                        }
                    }
                }
            }
        }

        // Sparse foreign `<bracketedgroup>`: reconstruct enclosed atoms by BFS from InnerAtomIDs
        // without traversing the declared crossing bonds.
        if atom_ids.is_empty() && !inner_seeds.is_empty() {
            atom_ids = infer_enclosed_atoms_from_seeds(scene, &inner_seeds, &seen_bonds);
        }
        if atom_ids.is_empty() {
            continue;
        }

        let repeat_pattern = match group
            .attr("bsRepeatPattern")
            .map(|s| s.trim().to_ascii_lowercase())
            .as_deref()
        {
            Some("head_to_tail") => RepeatPattern::HeadToTail,
            Some("head_to_head") => RepeatPattern::HeadToHead,
            Some("random") => RepeatPattern::Random,
            Some("alternating") => RepeatPattern::Alternating,
            Some("block") => RepeatPattern::Block,
            Some("markush") => RepeatPattern::Markush,
            Some("sru") => RepeatPattern::Sru,
            _ => match group
                .attr("BracketUsage")
                .map(|s| s.trim().to_ascii_lowercase())
                .as_deref()
            {
                Some("generic" | "gen") => RepeatPattern::Markush,
                Some("copolymerrandom" | "copolymer") => RepeatPattern::Random,
                Some("copolymeralternating") => RepeatPattern::Alternating,
                Some("copolymerblock") => RepeatPattern::Block,
                _ => RepeatPattern::Sru,
            },
        };

        let connectivity = match group
            .attr("PolymerRepeatPattern")
            .map(|s| s.trim().to_ascii_lowercase())
            .as_deref()
        {
            Some("headtotail" | "ht") => PolymerConnectivity::HeadToTail,
            Some("headtohead" | "hh") => PolymerConnectivity::HeadToHead,
            Some("eitherunknown" | "eu") => PolymerConnectivity::EitherUnknown,
            _ => repeat_pattern.default_connectivity(),
        };

        let repeat_count_hint = group
            .attr("RepeatCount")
            .and_then(|s| s.trim().parse::<f64>().ok())
            .filter(|v| v.is_finite() && *v >= 0.0);

        let repeat_label = group
            .attr("SRULabel")
            .or_else(|| group.attr("Label"))
            .map(|s| s.trim().to_owned())
            .or_else(|| {
                group
                    .attr("RepeatCount")
                    .map(|s| s.trim().to_owned())
                    .filter(|s| !s.is_empty())
            })
            .unwrap_or_else(|| {
                if repeat_pattern == RepeatPattern::Markush {
                    String::new()
                } else {
                    "n".to_owned()
                }
            });

        let superscript_label = group
            .attr("bsSuperscript")
            .map(|s| s.trim().to_owned())
            .filter(|s| !s.is_empty());

        let id = group
            .attr("bsBracketId")
            .map(|s| s.trim().to_owned())
            .filter(|s| !s.is_empty())
            .unwrap_or_else(|| format!("sru_{}", idx + 1));

        brackets.push(PolymerBracket {
            id,
            kind,
            repeat_label,
            connectivity,
            repeat_pattern,
            superscript_label,
            crossed_bond_ids,
            atom_ids,
            repeat_count_hint,
        });
    }

    // Also import standalone `<graphic GraphicType="Bracket" BoundingBox="..."/>` not claimed
    // by any `<bracketedgroup>`, matching enclosed atoms and inferring crossing bonds.
    for gfx in bracket_graphics {
        if gfx
            .xml_id
            .as_deref()
            .is_some_and(|id| claimed_graphics.contains(id))
        {
            continue;
        }
        let Some((min_x, min_y, max_x, max_y)) = gfx.bbox_yup else {
            continue;
        };
        let atom_ids: Vec<AtomId> = scene
            .atoms
            .iter()
            .filter(|a| {
                a.position.x >= min_x
                    && a.position.x <= max_x
                    && a.position.y >= min_y
                    && a.position.y <= max_y
            })
            .map(|a| a.id)
            .collect();
        if atom_ids.is_empty() {
            continue;
        }
        if brackets.len() >= MAX_IMPORT_BRACKETS {
            return Err(ImportError::ResourceLimitExceeded(format!(
                "CDXML bracket count exceeds {MAX_IMPORT_BRACKETS}"
            )));
        }
        let mut bracket = PolymerBracket::new(
            format!("sru_{}", brackets.len() + 1),
            gfx.kind,
            gfx.label.clone().unwrap_or_else(|| "n".to_owned()),
            atom_ids,
            Vec::new(),
        );
        bracket.crossed_bond_ids = bracket
            .infer_crossing_bonds(scene)
            .into_iter()
            .map(|c| c.bond_id)
            .collect();
        brackets.push(bracket);
    }

    Ok(brackets)
}

fn infer_enclosed_atoms_from_seeds(
    scene: &SceneGraph,
    seeds: &[AtomId],
    blocked_bonds: &BTreeSet<BondId>,
) -> Vec<AtomId> {
    let mut adj: BTreeMap<AtomId, Vec<AtomId>> = BTreeMap::new();
    for b in &scene.bonds {
        if blocked_bonds.contains(&b.id) {
            continue;
        }
        adj.entry(b.begin).or_default().push(b.end);
        adj.entry(b.end).or_default().push(b.begin);
    }
    let mut visited = BTreeSet::new();
    let mut order = Vec::new();
    let mut queue = VecDeque::new();
    for &seed in seeds {
        if visited.insert(seed) {
            order.push(seed);
            queue.push_back(seed);
        }
    }
    while let Some(curr) = queue.pop_front() {
        if let Some(neighbors) = adj.get(&curr) {
            for &next in neighbors {
                if visited.insert(next) {
                    order.push(next);
                    queue.push_back(next);
                }
            }
        }
    }
    order
}

/// Orders ring atoms cyclically from a set of ring bonds so filled polygons render cleanly.
pub(crate) fn ordered_atoms_from_bonds(scene: &SceneGraph, bond_ids: &[BondId]) -> Vec<AtomId> {
    let mut adj: BTreeMap<AtomId, Vec<AtomId>> = BTreeMap::new();
    let mut first_atom: Option<AtomId> = None;
    for &bid in bond_ids {
        let Some(bond) = scene.bond(bid) else {
            continue;
        };
        if first_atom.is_none() {
            first_atom = Some(bond.begin);
        }
        adj.entry(bond.begin).or_default().push(bond.end);
        adj.entry(bond.end).or_default().push(bond.begin);
    }
    let Some(start) = first_atom else {
        return Vec::new();
    };
    let mut visited = BTreeSet::new();
    let mut ordered = Vec::with_capacity(adj.len());
    let mut curr = start;
    visited.insert(curr);
    ordered.push(curr);
    while let Some(next) = adj
        .get(&curr)
        .and_then(|ns| ns.iter().copied().find(|n| !visited.contains(n)))
    {
        visited.insert(next);
        ordered.push(next);
        curr = next;
    }
    for &aid in adj.keys() {
        if visited.insert(aid) {
            ordered.push(aid);
        }
    }
    ordered
}

fn resolve_cdxml_ring_fills(
    scene: &mut SceneGraph,
    colors: &CdxmlColorTable,
    node_id_map: &BTreeMap<String, AtomId>,
    bond_id_map: &BTreeMap<String, BondId>,
    areas: &[&XmlElement],
) -> Result<(), ImportError> {
    for area in areas {
        let Some(basis_str) = area.attr("BasisObjects") else {
            continue;
        };
        let mut atom_ids = Vec::new();
        let mut seen_atoms = BTreeSet::new();
        let mut bond_ids = Vec::new();
        for tok in basis_str.split_whitespace() {
            if let Some(&aid) = node_id_map.get(tok) {
                if seen_atoms.insert(aid) {
                    atom_ids.push(aid);
                }
            } else if let Some(&bid) = bond_id_map.get(tok) {
                bond_ids.push(bid);
            }
        }
        if atom_ids.len() < 3 && !bond_ids.is_empty() {
            atom_ids = ordered_atoms_from_bonds(scene, &bond_ids);
        }
        if atom_ids.len() < 3 {
            continue;
        }
        let Some(fill_hex) = colors
            .any_hex(area.attr("bgcolor"))
            .or_else(|| colors.any_hex(area.attr("color")))
        else {
            continue;
        };
        let opacity = area
            .attr("bsOpacity")
            .and_then(|v| v.trim().parse::<f32>().ok())
            .filter(|v| v.is_finite() && (0.0..=1.0).contains(v))
            .unwrap_or(0.25);
        if scene.ring_fills.len() >= MAX_IMPORT_RING_FILLS {
            return Err(ImportError::ResourceLimitExceeded(format!(
                "CDXML ring fill count exceeds {MAX_IMPORT_RING_FILLS}"
            )));
        }
        let id = RingFillId(scene.ring_fills.len() as u64 + 1);
        scene.ring_fills.push(RingFill {
            id,
            atom_ids,
            fill_hex,
            opacity,
        });
    }
    Ok(())
}

fn extract_xml_text_content(el: &XmlElement) -> String {
    let mut out = String::new();
    for s in &el.children {
        if s.name == "s" {
            out.push_str(&s.text);
        } else {
            out.push_str(&extract_xml_text_content(s));
        }
    }
    if out.is_empty() {
        out.push_str(&el.text);
    }
    out
}

fn extract_cdxml_rich_text(el: &XmlElement, colors: &CdxmlColorTable) -> (RichText, f64) {
    let mut runs = Vec::new();
    let mut font_size = 10.0_f64;
    for child in &el.children {
        if child.name == "s" {
            if let Some(sz) = child.attr("size").and_then(|v| v.trim().parse::<f64>().ok())
                && sz.is_finite()
                && sz > 0.0
            {
                font_size = sz;
            }
            let face_bits = child
                .attr("face")
                .and_then(|v| v.trim().parse::<u32>().ok())
                .unwrap_or(0);
            let bold = (face_bits & 1) != 0;
            let italic = (face_bits & 2) != 0;
            let script = match face_bits & 96 {
                32 => TextScript::Sub,
                64 => TextScript::Super,
                _ => TextScript::Normal,
            };
            if !child.text.is_empty() {
                runs.push(RichRun {
                    text: child.text.clone(),
                    bold,
                    italic,
                    color: colors.fg_hex(child.attr("color")),
                    script,
                });
            }
        }
    }
    if runs.is_empty() && !el.text.trim().is_empty() {
        runs.push(RichRun::plain(el.text.trim()));
    }
    (RichText { runs }, font_size)
}

fn parse_xy(s: &str) -> Result<(f64, f64), ImportError> {
    let mut it = s.split_whitespace();
    let x: f64 = it
        .next()
        .ok_or_else(|| ImportError::InvalidXml(format!("missing x in `{s}`")))?
        .parse()
        .map_err(|_| ImportError::InvalidXml(format!("invalid x in `{s}`")))?;
    let y: f64 = it
        .next()
        .ok_or_else(|| ImportError::InvalidXml(format!("missing y in `{s}`")))?
        .parse()
        .map_err(|_| ImportError::InvalidXml(format!("invalid y in `{s}`")))?;
    if !x.is_finite() || !y.is_finite() {
        return Err(ImportError::InvalidXml(format!("non-finite point `{s}`")));
    }
    Ok((x, y))
}

fn parse_xy_prefix(s: &str) -> Result<(f64, f64), ImportError> {
    parse_xy(s)
}

fn parse_bbox4(s: &str) -> Result<(f64, f64, f64, f64), ImportError> {
    let vals: Vec<f64> = s
        .split_whitespace()
        .map(|tok| tok.parse::<f64>())
        .collect::<Result<Vec<_>, _>>()
        .map_err(|_| ImportError::InvalidXml(format!("invalid BoundingBox `{s}`")))?;
    if vals.len() != 4 || !vals.iter().all(|v| v.is_finite()) {
        return Err(ImportError::InvalidXml(format!("invalid BoundingBox `{s}`")));
    }
    Ok((vals[0], vals[1], vals[2], vals[3]))
}

// =================================================================================================
// Minimal Safe Clean-Room XML Parser (zero external crates, immune to XXE / billion-laughs)
// =================================================================================================

#[derive(Debug, Clone)]
struct XmlElement {
    name: String,
    attrs: Vec<(String, String)>,
    children: Vec<XmlElement>,
    text: String,
}

impl XmlElement {
    fn attr(&self, key: &str) -> Option<&str> {
        self.attrs
            .iter()
            .find(|(k, _)| k == key)
            .map(|(_, v)| v.as_str())
    }
}

struct XmlParser<'a> {
    src: &'a str,
    bytes: &'a [u8],
    pos: usize,
    element_count: usize,
}

impl<'a> XmlParser<'a> {
    fn new(src: &'a str) -> Self {
        Self {
            src,
            bytes: src.as_bytes(),
            pos: 0,
            element_count: 0,
        }
    }

    fn skip_ws(&mut self) {
        while self.pos < self.bytes.len() && self.bytes[self.pos].is_ascii_whitespace() {
            self.pos += 1;
        }
    }

    fn starts_with(&self, lit: &str) -> bool {
        self.src[self.pos..].starts_with(lit)
    }

    fn skip_misc(&mut self) -> Result<(), ImportError> {
        loop {
            self.skip_ws();
            if self.starts_with("<?") {
                let end = self.src[self.pos + 2..]
                    .find("?>")
                    .ok_or_else(|| ImportError::InvalidXml("unterminated processing instruction".to_owned()))?;
                self.pos += 2 + end + 2;
            } else if self.starts_with("<!--") {
                let end = self.src[self.pos + 4..]
                    .find("-->")
                    .ok_or_else(|| ImportError::InvalidXml("unterminated XML comment".to_owned()))?;
                self.pos += 4 + end + 3;
            } else if self.starts_with("<!DOCTYPE") || self.starts_with("<!ENTITY") {
                // Skip harmless CDXML DOCTYPE declarations ONLY if they have no internal `[` entity subset!
                if self.starts_with("<!ENTITY") {
                    return Err(ImportError::InvalidXml(
                        "XML <!ENTITY declarations are forbidden".to_owned(),
                    ));
                }
                let rest = &self.src[self.pos..];
                let gt = rest
                    .find('>')
                    .ok_or_else(|| ImportError::InvalidXml("unterminated <!DOCTYPE".to_owned()))?;
                if rest[..gt].contains('[') {
                    return Err(ImportError::InvalidXml(
                        "XML internal DOCTYPE entity subsets are forbidden".to_owned(),
                    ));
                }
                self.pos += gt + 1;
            } else {
                break;
            }
        }
        Ok(())
    }

    fn parse_name(&mut self) -> Result<String, ImportError> {
        let start = self.pos;
        while self.pos < self.bytes.len() {
            let b = self.bytes[self.pos];
            if b.is_ascii_alphanumeric() || matches!(b, b'_' | b'-' | b':' | b'.') {
                self.pos += 1;
            } else {
                break;
            }
        }
        if self.pos == start {
            return Err(ImportError::InvalidXml(format!(
                "expected XML name at byte {}",
                self.pos
            )));
        }
        Ok(self.src[start..self.pos].to_owned())
    }

    fn parse_attr_value(&mut self) -> Result<String, ImportError> {
        if self.pos >= self.bytes.len() {
            return Err(ImportError::InvalidXml("unexpected EOF in attribute value".to_owned()));
        }
        let quote = self.bytes[self.pos];
        if quote != b'"' && quote != b'\'' {
            return Err(ImportError::InvalidXml(format!(
                "expected quoted attribute value at byte {}",
                self.pos
            )));
        }
        self.pos += 1;
        let start = self.pos;
        while self.pos < self.bytes.len() && self.bytes[self.pos] != quote {
            self.pos += 1;
        }
        if self.pos >= self.bytes.len() {
            return Err(ImportError::InvalidXml("unterminated attribute value".to_owned()));
        }
        let raw = &self.src[start..self.pos];
        self.pos += 1;
        unescape_xml_entities(raw)
    }

    fn parse_element(&mut self, depth: usize) -> Result<XmlElement, ImportError> {
        if depth > MAX_XML_DEPTH {
            return Err(ImportError::ResourceLimitExceeded(format!(
                "XML nesting depth exceeds {MAX_XML_DEPTH}"
            )));
        }
        self.element_count += 1;
        if self.element_count > MAX_XML_ELEMENTS {
            return Err(ImportError::ResourceLimitExceeded(format!(
                "XML element count exceeds {MAX_XML_ELEMENTS}"
            )));
        }
        if !self.starts_with("<") || self.starts_with("</") {
            return Err(ImportError::InvalidXml(format!(
                "expected `<` at byte {}",
                self.pos
            )));
        }
        self.pos += 1;
        let name = self.parse_name()?;
        let mut attrs = Vec::new();

        loop {
            self.skip_ws();
            if self.starts_with("/>") {
                self.pos += 2;
                return Ok(XmlElement {
                    name,
                    attrs,
                    children: Vec::new(),
                    text: String::new(),
                });
            }
            if self.starts_with(">") {
                self.pos += 1;
                break;
            }
            if self.pos >= self.bytes.len() {
                return Err(ImportError::InvalidXml(format!(
                    "unterminated opening tag <{name}>"
                )));
            }
            let attr_name = self.parse_name()?;
            self.skip_ws();
            if !self.starts_with("=") {
                return Err(ImportError::InvalidXml(format!(
                    "expected `=` after attribute `{attr_name}`"
                )));
            }
            self.pos += 1;
            self.skip_ws();
            let attr_val = self.parse_attr_value()?;
            attrs.push((attr_name, attr_val));
        }

        let mut children = Vec::new();
        let mut text = String::new();
        loop {
            if self.pos >= self.bytes.len() {
                return Err(ImportError::InvalidXml(format!("unclosed element <{name}>")));
            }
            if self.starts_with("</") {
                self.pos += 2;
                let close_name = self.parse_name()?;
                self.skip_ws();
                if !self.starts_with(">") {
                    return Err(ImportError::InvalidXml(format!(
                        "expected `>` in closing tag </{close_name}>"
                    )));
                }
                self.pos += 1;
                if close_name != name {
                    return Err(ImportError::InvalidXml(format!(
                        "mismatched closing tag: expected </{name}>, got </{close_name}>"
                    )));
                }
                return Ok(XmlElement {
                    name,
                    attrs,
                    children,
                    text,
                });
            }
            if self.starts_with("<!--") {
                let end = self.src[self.pos + 4..]
                    .find("-->")
                    .ok_or_else(|| ImportError::InvalidXml("unterminated XML comment".to_owned()))?;
                self.pos += 4 + end + 3;
            } else if self.starts_with("<![CDATA[") {
                let end = self.src[self.pos + 9..]
                    .find("]]>")
                    .ok_or_else(|| ImportError::InvalidXml("unterminated CDATA section".to_owned()))?;
                text.push_str(&self.src[self.pos + 9..self.pos + 9 + end]);
                self.pos += 9 + end + 3;
            } else if self.starts_with("<?") {
                let end = self.src[self.pos + 2..]
                    .find("?>")
                    .ok_or_else(|| ImportError::InvalidXml("unterminated PI".to_owned()))?;
                self.pos += 2 + end + 2;
            } else if self.starts_with("<") {
                let child = self.parse_element(depth + 1)?;
                children.push(child);
            } else {
                let start = self.pos;
                while self.pos < self.bytes.len() && self.bytes[self.pos] != b'<' {
                    self.pos += 1;
                }
                text.push_str(&unescape_xml_entities(&self.src[start..self.pos])?);
            }
        }
    }
}

fn parse_xml_document(xml: &str) -> Result<XmlElement, ImportError> {
    let trimmed = xml.strip_prefix('\u{FEFF}').unwrap_or(xml);
    let mut parser = XmlParser::new(trimmed);
    parser.skip_misc()?;
    let root = parser.parse_element(0)?;
    loop {
        parser.skip_ws();
        if parser.starts_with("<!--") {
            let end = parser.src[parser.pos + 4..]
                .find("-->")
                .ok_or_else(|| ImportError::InvalidXml("unterminated XML comment".to_owned()))?;
            parser.pos += 4 + end + 3;
        } else if parser.starts_with("<?") {
            let end = parser.src[parser.pos + 2..]
                .find("?>")
                .ok_or_else(|| {
                    ImportError::InvalidXml("unterminated processing instruction".to_owned())
                })?;
            parser.pos += 2 + end + 2;
        } else {
            break;
        }
    }
    if parser.pos < parser.bytes.len() {
        return Err(ImportError::InvalidXml(format!(
            "unexpected trailing content after root element at byte {}",
            parser.pos
        )));
    }
    Ok(root)
}

#[inline]
fn is_xml10_valid_codepoint(cp: u32) -> bool {
    matches!(
        cp,
        0x09 | 0x0A | 0x0D | 0x20..=0xD7FF | 0xE000..=0xFFFD | 0x10000..=0x10FFFF
    )
}

fn unescape_xml_entities(input: &str) -> Result<String, ImportError> {
    if !input.contains('&') {
        for ch in input.chars() {
            if !is_xml10_valid_codepoint(ch as u32) {
                return Err(ImportError::InvalidXml(format!(
                    "illegal XML 1.0 character U+{:04X}",
                    ch as u32
                )));
            }
        }
        return Ok(input.to_owned());
    }
    let mut out = String::with_capacity(input.len());
    let mut i = 0usize;
    let bytes = input.as_bytes();
    while i < bytes.len() {
        if bytes[i] == b'&' {
            let Some(rel_semi) = input[i + 1..].find(';') else {
                return Err(ImportError::InvalidXml(
                    "unterminated XML character entity".to_owned(),
                ));
            };
            let ent = &input[i + 1..i + 1 + rel_semi];
            match ent {
                "amp" => out.push('&'),
                "lt" => out.push('<'),
                "gt" => out.push('>'),
                "quot" => out.push('"'),
                "apos" => out.push('\''),
                _ if ent.starts_with("#x") || ent.starts_with("#X") => {
                    let cp = u32::from_str_radix(&ent[2..], 16).map_err(|_| {
                        ImportError::InvalidXml(format!("invalid hex entity `&{ent};`"))
                    })?;
                    if !is_xml10_valid_codepoint(cp) {
                        return Err(ImportError::InvalidXml(format!(
                            "illegal XML 1.0 code point `0x{cp:X}`"
                        )));
                    }
                    let ch = char::from_u32(cp).ok_or_else(|| {
                        ImportError::InvalidXml(format!("invalid Unicode code point `{cp}`"))
                    })?;
                    out.push(ch);
                }
                _ if ent.starts_with('#') => {
                    let cp = ent[1..].parse::<u32>().map_err(|_| {
                        ImportError::InvalidXml(format!("invalid numeric entity `&{ent};`"))
                    })?;
                    if !is_xml10_valid_codepoint(cp) {
                        return Err(ImportError::InvalidXml(format!(
                            "illegal XML 1.0 code point `0x{cp:X}`"
                        )));
                    }
                    let ch = char::from_u32(cp).ok_or_else(|| {
                        ImportError::InvalidXml(format!("invalid Unicode code point `{cp}`"))
                    })?;
                    out.push(ch);
                }
                _ => {
                    return Err(ImportError::InvalidXml(format!(
                        "unsupported XML entity `&{ent};`"
                    )));
                }
            }
            i += rel_semi + 2;
        } else {
            let ch = input[i..].chars().next().expect("valid utf-8");
            if !is_xml10_valid_codepoint(ch as u32) {
                return Err(ImportError::InvalidXml(format!(
                    "illegal XML 1.0 character U+{:04X}",
                    ch as u32
                )));
            }
            out.push(ch);
            i += ch.len_utf8();
        }
    }
    Ok(out)
}

const ELEMENTS: [&str; 118] = [
    "H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne", "Na", "Mg", "Al", "Si", "P", "S", "Cl",
    "Ar", "K", "Ca", "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn", "Ga", "Ge", "As",
    "Se", "Br", "Kr", "Rb", "Sr", "Y", "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd", "In",
    "Sn", "Sb", "Te", "I", "Xe", "Cs", "Ba", "La", "Ce", "Pr", "Nd", "Pm", "Sm", "Eu", "Gd", "Tb",
    "Dy", "Ho", "Er", "Tm", "Yb", "Lu", "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg", "Tl",
    "Pb", "Bi", "Po", "At", "Rn", "Fr", "Ra", "Ac", "Th", "Pa", "U", "Np", "Pu", "Am", "Cm", "Bk",
    "Cf", "Es", "Fm", "Md", "No", "Lr", "Rf", "Db", "Sg", "Bh", "Hs", "Mt", "Ds", "Rg", "Cn", "Nh",
    "Fl", "Mc", "Lv", "Ts", "Og",
];

fn element_symbol_from_z(z: u8) -> Option<&'static str> {
    if z == 0 || usize::from(z) > ELEMENTS.len() {
        None
    } else {
        Some(ELEMENTS[usize::from(z) - 1])
    }
}

fn is_known_element_symbol(s: &str) -> bool {
    ELEMENTS.contains(&s) || matches!(s, "D" | "T" | "R" | "*")
}

#[cfg(test)]
mod tests {
    use super::*;

    fn median_bond_length(scene: &SceneGraph) -> f64 {
        let mut lens: Vec<f64> = scene
            .bonds
            .iter()
            .map(|b| {
                let a = scene.atom(b.begin).unwrap().position;
                let c = scene.atom(b.end).unwrap().position;
                (c.x - a.x).hypot(c.y - a.y)
            })
            .collect();
        lens.sort_by(f64::total_cmp);
        lens[lens.len() / 2]
    }

    #[test]
    fn import_mol_v2000_preserves_geometry_stereo_charge_isotope_and_radical() {
        let mol = "\
ethanol_labeled
  BondSmith
  test
  4  3  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.5400    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    2.3100    1.3337    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
    2.3100   -1.3337    0.0000 N   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  1  0  0  0
  2  3  2  0  0  0  0
  2  4  1  6  0  0  0
M  CHG  1   4   1
M  ISO  1   1  13
M  RAD  1   3   2
M  END
";
        let g = import_mol(mol).expect("V2000 import");
        assert_eq!(g.atoms.len(), 4);
        assert_eq!(g.bonds.len(), 3);
        assert!((median_bond_length(&g) - 14.4).abs() < 1e-6);
        assert_eq!(g.atoms[0].isotope, Some(13));
        assert_eq!(g.atoms[2].radical_electrons, 1);
        assert_eq!(g.atoms[3].formal_charge, 1);
        assert_eq!(g.bonds[0].stereo, BondStereo::SolidWedge);
        assert_eq!(g.bonds[1].order, BondOrder::Double);
        assert_eq!(g.bonds[2].stereo, BondStereo::HashedWedge);
    }

    #[test]
    fn import_mol_v3000_preserves_orders_stereo_charge_isotope_radical() {
        let mol = "\
v3000_sample
  BondSmith

  0  0  0  0  0  0  0  0  0  0999 V3000
M  V30 BEGIN CTAB
M  V30 COUNTS 4 3 0 0 0
M  V30 BEGIN ATOM
M  V30 1 C 0.0 0.0 0.0 0 MASS=13
M  V30 2 C 1.5 0.0 0.0 0
M  V30 3 N 3.0 0.0 0.0 0 CHG=1
M  V30 4 O 1.5 1.5 0.0 0 RAD=2
M  V30 END ATOM
M  V30 BEGIN BOND
M  V30 1 1 1 2 CFG=1
M  V30 2 3 2 3
M  V30 3 1 2 4 CFG=3
M  V30 END BOND
M  V30 END CTAB
M  END
";
        let g = import_mol(mol).expect("V3000 import");
        assert_eq!(g.atoms.len(), 4);
        assert_eq!(g.bonds.len(), 3);
        assert!((median_bond_length(&g) - 14.4).abs() < 1e-6);
        assert_eq!(g.atoms[0].isotope, Some(13));
        assert_eq!(g.atoms[2].formal_charge, 1);
        assert_eq!(g.atoms[3].radical_electrons, 1);
        assert_eq!(g.bonds[0].stereo, BondStereo::SolidWedge);
        assert_eq!(g.bonds[1].order, BondOrder::Triple);
        assert_eq!(g.bonds[2].stereo, BondStereo::HashedWedge);
    }

    #[test]
    fn import_sdf_parses_multiple_records_with_titles_and_name_property() {
        let sdf = "\
header_title_1
  BondSmith

  2  1  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.5000    0.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  2  0  0  0  0
M  END
>  <NAME>
Formaldehyde

$$$$
Acetylene
  BondSmith

  0  0  0  0  0  0  0  0  0  0999 V3000
M  V30 BEGIN CTAB
M  V30 COUNTS 2 1 0 0 0
M  V30 BEGIN ATOM
M  V30 1 C 0.0 0.0 0.0 0
M  V30 2 C 1.2 0.0 0.0 0
M  V30 END ATOM
M  V30 BEGIN BOND
M  V30 1 3 1 2
M  V30 END BOND
M  V30 END CTAB
M  END
$$$$
";
        let records = import_sdf(sdf).expect("SDF import");
        assert_eq!(records.len(), 2);
        assert_eq!(records[0].0, "Formaldehyde");
        assert_eq!(records[0].1.bonds[0].order, BondOrder::Double);
        assert_eq!(records[1].0, "Acetylene");
        assert_eq!(records[1].1.bonds[0].order, BondOrder::Triple);
    }

    #[test]
    fn import_cdxml_extracts_atoms_wedges_textbox_and_reaction_arrow() {
        let xml = r#"<?xml version="1.0" encoding="UTF-8"?>
<CDXML>
  <page id="1">
    <fragment id="2">
      <n id="10" p="100 100"/>
      <n id="11" p="114.4 100"/>
      <n id="12" p="121.6 87.53" Element="8" Charge="-1"><t><s size="10">O</s></t></n>
      <n id="13" p="121.6 112.47" Element="7" Radical="Doublet"/>
      <b id="20" B="10" E="11" Order="2"/>
      <b id="21" B="11" E="12" Order="1" Display="WedgeBegin"/>
      <b id="22" B="11" E="13" Order="1" Display="WedgedHashEnd"/>
    </fragment>
    <graphic id="30" GraphicType="Line" ArrowType="FullHead" BoundingBox="180 100 140 100"/>
    <t id="40" p="160 88" Justification="Center">
      <s size="9" face="1">Pd(PPh</s><s size="9" face="32">3</s><s size="9" face="1">)</s><s size="9" face="32">4</s>
    </t>
  </page>
</CDXML>"#;

        let g = import_cdxml(xml).expect("CDXML import");
        assert_eq!(g.atoms.len(), 4);
        assert_eq!(g.bonds.len(), 3);
        assert_eq!(g.arrows.len(), 1);
        assert_eq!(g.text_boxes.len(), 1);

        assert_eq!(g.atoms[2].element, "O");
        assert_eq!(g.atoms[2].formal_charge, -1);
        assert_eq!(g.atoms[3].element, "N");
        assert_eq!(g.atoms[3].radical_electrons, 1);

        assert_eq!(g.bonds[0].order, BondOrder::Double);
        assert_eq!(g.bonds[1].stereo, BondStereo::SolidWedge);
        // WedgedHashEnd swaps endpoints so narrow tip stays at `begin`.
        assert_eq!(g.bonds[2].stereo, BondStereo::HashedWedge);
        assert_eq!(g.bonds[2].begin, AtomId(4));
        assert_eq!(g.bonds[2].end, AtomId(2));

        assert_eq!(g.arrows[0].kind, ArrowKind::Straight);
        assert!(g.arrows[0].end.x > g.arrows[0].start.x);
        assert_eq!(g.text_boxes[0].content.plain_text(), "Pd(PPh3)4");
        assert_eq!(g.text_boxes[0].align, TextAlign::Center);
    }

    #[test]
    fn hostile_and_malformed_inputs_fail_safely_without_panicking() {
        assert!(import_mol("").is_err());
        assert!(import_mol("short\nonly\n3lines").is_err());
        assert!(import_mol_v2000("a\nb\nc\n999999  0  0\n").is_err());
        assert!(import_mol_v3000("a\nb\nc\n  0  0  0  0  0  0  0  0  0  0999 V3000\nM  END").is_err());
        assert!(import_sdf("$$$$\n$$$$\n").is_err());

        // XXE / internal DOCTYPE entity expansion must be rejected.
        let xxe = r#"<!DOCTYPE foo [<!ENTITY xxe SYSTEM "file:///etc/passwd">]><CDXML/>"#;
        assert!(import_cdxml(xxe).is_err());

        // Deeply nested XML must be rejected by depth limit.
        let mut deep = String::from("<CDXML>");
        for _ in 0..200 {
            deep.push_str("<page>");
        }
        for _ in 0..200 {
            deep.push_str("</page>");
        }
        deep.push_str("</CDXML>");
        assert!(matches!(
            import_cdxml(&deep),
            Err(ImportError::ResourceLimitExceeded(_))
        ));

        // Mismatched tags and dangling bond references must fail cleanly.
        assert!(import_cdxml("<CDXML><page></fragment></CDXML>").is_err());
        assert!(import_cdxml("<CDXML><b B=\"1\" E=\"2\"/></CDXML>").is_err());
    }

    #[test]
    fn p0_1_m_prop_pairs_overflow_and_bounds_never_oom() {
        let base = "\
overflow_test
  BondSmith

  2  1  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.5400    0.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0  0  0  0
";
        // `1 << 63` previously wrapped `count * 2` to 0 on 64-bit targets, passing `nums.len() < 1 + count * 2`
        // and triggering `Vec::with_capacity(1 << 63)` OOM.
        let half_max = (usize::MAX / 2) + 1;
        for evil_count in [half_max, usize::MAX, MAX_IMPORT_ATOMS + 1, 5] {
            let mol = format!("{base}M  CHG {evil_count} 1 1\nM  END\n");
            assert!(
                import_mol_v2000(&mol).is_err(),
                "evil M  CHG count {evil_count} must be rejected"
            );
        }
    }

    #[test]
    fn p1_4_importers_reject_duplicate_unordered_bond_pairs() {
        // V2000 duplicate unordered bond (1, 2) and (2, 1).
        let v2000_dup = "\
dup_v2000
  BondSmith

  2  2  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.5400    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0  0  0  0
  2  1  1  0  0  0  0
M  END
";
        assert!(matches!(
            import_mol_v2000(v2000_dup),
            Err(ImportError::InvalidBondLine { .. })
        ));

        // V3000 duplicate unordered bond.
        let v3000_dup = "\
dup_v3000
  BondSmith

  0  0  0  0  0  0  0  0  0  0999 V3000
M  V30 BEGIN CTAB
M  V30 COUNTS 2 2 0 0 0
M  V30 BEGIN ATOM
M  V30 1 C 0.0 0.0 0.0 0
M  V30 2 C 1.5 0.0 0.0 0
M  V30 END ATOM
M  V30 BEGIN BOND
M  V30 1 1 1 2
M  V30 2 2 2 1
M  V30 END BOND
M  V30 END CTAB
M  END
";
        assert!(matches!(
            import_mol_v3000(v3000_dup),
            Err(ImportError::InvalidBondLine { .. })
        ));

        // CDXML duplicate unordered bond.
        let cdxml_dup = r#"<CDXML><page><fragment>
            <n id="1" p="0 0"/><n id="2" p="14.4 0"/>
            <b id="10" B="1" E="2" Order="1"/>
            <b id="11" B="2" E="1" Order="2"/>
        </fragment></page></CDXML>"#;
        assert!(matches!(
            import_cdxml(cdxml_dup),
            Err(ImportError::InvalidXml(_))
        ));
    }

    #[test]
    fn p2_1_p2_2_cdxml_arrow_direction_nohead_duplicates_entities_caps_charge_and_trailing() {
        // 1. ArrowType="NoHead" and "None" must NOT be imported as arrows; left-pointing and
        //    vertical `<graphic>` BoundingBox (`head_x head_y tail_x tail_y`) map consistently.
        let xml = r#"<CDXML><page>
            <graphic id="1" GraphicType="Line" ArrowType="NoHead" BoundingBox="180 100 140 100"/>
            <graphic id="2" GraphicType="Line" ArrowType="None" BoundingBox="180 100 140 100"/>
            <graphic id="3" GraphicType="Line" ArrowType="FullHead" BoundingBox="140 100 180 100"/>
            <graphic id="4" GraphicType="Line" ArrowType="FullHead" BoundingBox="100 180 100 120"/>
        </page></CDXML>"#;
        let g = import_cdxml(xml).expect("valid CDXML arrows");
        assert_eq!(g.arrows.len(), 2, "NoHead/None graphics must be excluded");
        // Left-pointing arrow: head=(140,100), tail=(180,100) => end.x < start.x.
        assert!(g.arrows[0].end.x < g.arrows[0].start.x);
        // Downward arrow in CDXML Y-down: head=(100,180), tail=(100,120) => end.y < start.y (Y-up).
        assert!(g.arrows[1].end.y < g.arrows[1].start.y);

        // 2. Duplicate `<n id>` rejected.
        let dup_node = r#"<CDXML><page><fragment>
            <n id="10" p="0 0"/><n id="10" p="14.4 0"/>
        </fragment></page></CDXML>"#;
        assert!(matches!(
            import_cdxml(dup_node),
            Err(ImportError::InvalidXml(_))
        ));

        // 3. XML 1.0 illegal codepoints rejected (`&#0;`, `&#xFFFF;`, C0 controls).
        for bad_ent in ["&#0;", "&#x0;", "&#1;", "&#x0B;", "&#x1F;", "&#xFFFE;", "&#xFFFF;"] {
            let doc = format!(r#"<CDXML><page><t p="0 0"><s>a{bad_ent}b</s></t></page></CDXML>"#);
            assert!(
                matches!(import_cdxml(&doc), Err(ImportError::InvalidXml(_))),
                "illegal entity {bad_ent} must be rejected"
            );
        }
        assert!(matches!(
            import_cdxml("<CDXML><page><t p=\"0 0\"><s>a\x07b</s></t></page></CDXML>"),
            Err(ImportError::InvalidXml(_))
        ));

        // 4. Formal charge ALWAYS preserved while clearing redundant trailing charge signs so
        //    RDKit receives exact charge AND the layout renderer never prints double signs.
        let charge_xml = r#"<CDXML><page><fragment>
            <n id="1" p="0 0" Element="8" Charge="-1"><t><s>O-</s></t></n>
            <n id="2" p="14.4 0" Element="7" Charge="1"><t><s>NH3+</s></t></n>
            <n id="3" p="28.8 0" Element="8" Charge="-1"><t><s>O&#x2212;</s></t></n>
            <n id="4" p="43.2 0" Element="8" Charge="-1"><t><s>O</s></t></n>
            <n id="5" p="57.6 0" Element="11" Charge="1"><t><s>Na+</s></t></n>
            <n id="6" p="72.0 0" Element="6" Charge="-1"><t><s>CO2-</s></t></n>
        </fragment></page></CDXML>"#;
        let cg = import_cdxml(charge_xml).expect("charge xml");
        assert_eq!(cg.atoms[0].formal_charge, -1);
        assert_eq!(cg.atoms[0].label_override, None);
        assert_eq!(cg.atoms[1].formal_charge, 1);
        assert_eq!(cg.atoms[1].label_override, None);
        assert_eq!(cg.atoms[1].implicit_h, 3);
        assert_eq!(cg.atoms[2].formal_charge, -1);
        assert_eq!(cg.atoms[2].label_override, None);
        assert_eq!(cg.atoms[3].formal_charge, -1);
        assert_eq!(cg.atoms[3].label_override, None);
        assert_eq!(cg.atoms[4].formal_charge, 1);
        assert_eq!(cg.atoms[4].label_override, None);
        assert_eq!(cg.atoms[5].formal_charge, -1);
        assert_eq!(cg.atoms[5].label_override.as_deref(), Some("CO2"));

        // 5. Trailing garbage after root `<CDXML/>` rejected, trailing comment/ws accepted.
        assert!(import_cdxml("<CDXML/>   <!-- ok -->  \n").is_ok());
        assert!(matches!(
            import_cdxml("<CDXML/>trailing"),
            Err(ImportError::InvalidXml(_))
        ));
        assert!(matches!(
            import_cdxml("<CDXML/><extra/>"),
            Err(ImportError::InvalidXml(_))
        ));

        // 6. MAX_IMPORT_TEXT_BOXES and MAX_IMPORT_ARROWS caps enforced.
        let mut many_tb = String::from("<CDXML><page>");
        for i in 0..=MAX_IMPORT_TEXT_BOXES {
            many_tb.push_str(&format!("<t id=\"{i}\" p=\"0 0\"><s>x</s></t>"));
        }
        many_tb.push_str("</page></CDXML>");
        assert!(matches!(
            import_cdxml(&many_tb),
            Err(ImportError::ResourceLimitExceeded(_))
        ));

        let mut many_arr = String::from("<CDXML><page>");
        for i in 0..=MAX_IMPORT_ARROWS {
            many_arr.push_str(&format!(
                "<graphic id=\"{i}\" GraphicType=\"Line\" ArrowType=\"FullHead\" BoundingBox=\"20 0 0 0\"/>"
            ));
        }
        many_arr.push_str("</page></CDXML>");
        assert!(matches!(
            import_cdxml(&many_arr),
            Err(ImportError::ResourceLimitExceeded(_))
        ));

        // 7. V3000 trailing `-` right before `M  END` must NOT skip `M  END`.
        let v3000_dash = "\
dash_before_mend
  BondSmith

  0  0  0  0  0  0  0  0  0  0999 V3000
M  V30 BEGIN CTAB
M  V30 COUNTS 2 1 0 0 0
M  V30 BEGIN ATOM
M  V30 1 C 0.0 0.0 0.0 0
M  V30 2 O 1.5 0.0 0.0 0
M  V30 END ATOM
M  V30 BEGIN BOND
M  V30 1 1 1 2
M  V30 END BOND
M  V30 END CTAB
M  V30 COMMENT trailing-
M  END
M  V30 BEGIN CTAB
M  V30 BEGIN ATOM
M  V30 1 INVALID_AFTER_M_END
";
        let dg = import_mol_v3000(v3000_dash).expect("trailing dash before M  END must stop at M  END");
        assert_eq!(dg.atoms.len(), 2);
        assert_eq!(dg.bonds.len(), 1);
    }

    #[test]
    fn p1_1_cdxml_nested_fragment_superatoms_preserve_label_and_attachment_bond() {
        let xml = r#"<?xml version="1.0" encoding="UTF-8"?>
<CDXML>
  <page id="1">
    <fragment id="2">
      <n id="10" p="100 100"/>
      <n id="11" p="114.4 100" NodeType="Nickname">
        <fragment id="12">
          <n id="13" p="114.4 100" NodeType="ExternalConnectionPoint"/>
          <n id="14" p="128.8 100" Element="6"/>
          <n id="15" p="143.2 100" Element="8"/>
          <b id="16" B="13" E="14" Order="1"/>
          <b id="17" B="14" E="15" Order="2"/>
        </fragment>
        <t p="114.4 100"><s>Boc</s></t>
      </n>
      <n id="18" p="85.6 100" NodeType="Fragment">
        <fragment id="19">
          <n id="20" p="85.6 100" NodeType="ExternalConnectionPoint"/>
          <n id="21" p="71.2 100" Element="8"/>
          <b id="22" B="20" E="21" Order="1"/>
        </fragment>
        <t p="85.6 100"><s>CO</s><s face="32">2</s><s>Me</s></t>
      </n>
      <b id="30" B="10" E="11" Order="1"/>
      <b id="31" B="10" E="18" Order="1"/>
    </fragment>
  </page>
</CDXML>"#;
        let g = import_cdxml(xml).expect("CDXML with nested fragment superatoms");
        assert_eq!(g.atoms.len(), 3);
        assert_eq!(g.bonds.len(), 2, "attachment bonds must be preserved");
        assert_eq!(g.superatoms.len(), 2);

        // Neither superatom should be discarded as methyl "C".
        assert_eq!(g.atoms[1].element, "*");
        assert_eq!(g.atoms[1].label_override.as_deref(), Some("Boc"));
        assert_eq!(g.superatoms[0].attachment_atom, g.atoms[1].id);
        assert_eq!(g.superatoms[0].display_formula, "Boc");
        assert!(g.superatoms[0].collapsed);
        assert_eq!(g.superatoms[0].internal_subgraph.atoms.len(), 2);
        assert_eq!(g.superatoms[0].internal_subgraph.bonds.len(), 1);

        assert_eq!(g.atoms[2].element, "*");
        assert_eq!(g.atoms[2].label_override.as_deref(), Some("CO2Me"));
        assert_eq!(g.superatoms[1].attachment_atom, g.atoms[2].id);
        assert_eq!(g.superatoms[1].display_formula, "CO2Me");
        assert_eq!(g.superatoms[1].internal_subgraph.atoms.len(), 1);
        assert_eq!(g.superatoms[1].internal_subgraph.atoms[0].element, "O");
    }

    #[test]
    fn p1_2_wavy_unspecified_ez_double_bonds_preserved_across_v2000_v3000_and_cdxml() {
        // 1. V2000 stereo code 3 on double bond -> BondStereo::Wavy
        let v2000 = "\
wavy_alkene_v2000
  BondSmith

  4  3  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.5000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    2.2500    1.2990    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -0.7500    1.2990    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  2  3  0  0  0
  2  3  1  0  0  0  0
  1  4  1  0  0  0  0
M  END
";
        let g2 = import_mol(v2000).expect("V2000 wavy double bond");
        assert_eq!(g2.bonds[0].order, BondOrder::Double);
        assert_eq!(g2.bonds[0].stereo, BondStereo::Wavy);

        // 2. V3000 CFG=2 on double bond -> BondStereo::Wavy
        let v3000 = "\
wavy_alkene_v3000
  BondSmith

  0  0  0  0  0  0  0  0  0  0999 V3000
M  V30 BEGIN CTAB
M  V30 COUNTS 2 1 0 0 0
M  V30 BEGIN ATOM
M  V30 1 C 0.0 0.0 0.0 0
M  V30 2 C 1.5 0.0 0.0 0
M  V30 END ATOM
M  V30 BEGIN BOND
M  V30 1 2 1 2 CFG=2
M  V30 END BOND
M  V30 END CTAB
M  END
";
        let g3 = import_mol(v3000).expect("V3000 wavy double bond");
        assert_eq!(g3.bonds[0].order, BondOrder::Double);
        assert_eq!(g3.bonds[0].stereo, BondStereo::Wavy);

        // 3. CDXML Order="2" Display="Wavy" -> BondStereo::Wavy
        let cdxml = r#"<CDXML><page><fragment>
            <n id="1" p="0 0"/><n id="2" p="14.4 0"/>
            <b id="10" B="1" E="2" Order="2" Display="Wavy"/>
        </fragment></page></CDXML>"#;
        let gc = import_cdxml(cdxml).expect("CDXML wavy double bond");
        assert_eq!(gc.bonds[0].order, BondOrder::Double);
        assert_eq!(gc.bonds[0].stereo, BondStereo::Wavy);
    }
}
