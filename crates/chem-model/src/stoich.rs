//! Automatic reaction stoichiometry & lab-notebook calculator.
//!
//! Inspects a [`SceneGraph`] containing one or more [`SchemeArrow`]s, extracts connected
//! molecular components on the reactant vs. product sides of the primary reaction arrow
//! (matching nearby [`TextBox`] compound labels), calculates molecular formulas and
//! IUPAC average / monoisotopic exact molecular weights directly in pure Rust (handling
//! implicit hydrogens, formal charges, isotopes, and common organic superatom abbreviations),
//! and computes limiting-reagent stoichiometry, mass/volume requirements, theoretical &
//! isolated % yields, and publication/ELN Markdown, CSV, and TSV tables.
//!
//! [`parse_salt_formula`] handles dotted salts, hydrates, and solvates;
//! [`compute_bench_stoichiometry`] adds molar / weight-percent stock solutions and reaction
//! solvent volume; [`compute_multi_step_yield`] propagates amounts through a linear sequence.

use std::collections::{BTreeMap, BTreeSet, VecDeque};
use std::fmt::Write as _;

use serde::{Deserialize, Serialize};

use crate::ids::AtomId;
use crate::scene::{BondOrder, Point2D, SceneAtom, SceneBond, SceneGraph, SuperatomGroup};
use crate::scheme::{ArrowKind, SchemeArrow};
use crate::study::{Compound, SaltForm};

/// CODATA 2022 proton mass (`m(1H) - m(e-)`) in unified atomic mass units (Da) for `[M + H]+` HRMS.
pub const PROTON_EXACT_MASS_DA: f64 = 1.007_276_466_621;
/// CODATA 2022 sodium cation mass (`m(23Na) - m(e-)`) in unified atomic mass units (Da) for `[M + Na]+` HRMS.
pub const SODIUM_ION_EXACT_MASS_DA: f64 = 22.989_220_702_09;

/// Maximum recursion depth when expanding condensed superatom formulas.
const MAX_FORMULA_PARSE_DEPTH: usize = 8;

/// Maximum multiplier allowed in a single condensed formula token to prevent overflow/DoS.
const MAX_FORMULA_MULTIPLIER: u32 = 10_000;

/// Role of a component in a reaction stoichiometry table.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum StoichRole {
    Reactant,
    Reagent,
    Product,
}

impl StoichRole {
    /// Plain-English display label for table exports.
    #[must_use]
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Reactant => "Reactant",
            Self::Reagent => "Reagent",
            Self::Product => "Product",
        }
    }

    const fn sort_rank(self) -> u8 {
        match self {
            Self::Reactant => 0,
            Self::Reagent => 1,
            Self::Product => 2,
        }
    }
}

/// Pure-Rust molecular formula and molecular weight summary for a molecule or component.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct FormulaSummary {
    /// Hill-system molecular formula (e.g., `"C7H7BrO"`, `"C6H7BO2"`).
    pub formula: String,
    /// IUPAC standard average molecular weight (Da / g·mol⁻¹).
    pub average_mw: f64,
    /// Monoisotopic exact mass (Da).
    pub exact_mass: f64,
    /// Net formal charge summed over all atoms in the component.
    pub net_charge: i32,
    /// Elemental composition map (element symbol -> count).
    pub element_counts: BTreeMap<String, u32>,
}

/// Editable stoichiometry row input extracted from a [`SceneGraph`] or supplied by a chemist.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct StoichRowInput {
    pub component_id: String,
    pub name: String,
    pub role: StoichRole,
    pub formula: String,
    pub mw: f64,
    pub equivalents: f64,
    pub density_g_ml: Option<f64>,
    pub molarity_m: Option<f64>,
    pub purity_pct: f64,
    pub is_limiting: bool,
}

/// Computed stoichiometry row in a [`StoichTable`].
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct StoichRowResult {
    pub component_id: String,
    pub name: String,
    pub role: StoichRole,
    pub formula: String,
    pub mw: f64,
    pub equivalents: f64,
    pub density_g_ml: Option<f64>,
    pub molarity_m: Option<f64>,
    pub purity_pct: f64,
    pub is_limiting: bool,
    pub mmol: f64,
    pub mass_mg: f64,
    pub volume_ul: Option<f64>,
    pub theoretical_mass_mg: Option<f64>,
    pub isolated_mass_mg: Option<f64>,
    pub yield_pct: Option<f64>,
}

/// Complete reaction stoichiometry calculation with publication/ELN table exports.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct StoichTable {
    pub scale_mmol: f64,
    pub limiting_id: String,
    pub rows: Vec<StoichRowResult>,
    pub markdown: String,
    pub csv: String,
    pub tsv: String,
}

/// Optional text conditions attached above/below a reaction arrow.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct ArrowCondition {
    pub arrow_id: String,
    pub above: Option<String>,
    pub below: Option<String>,
}

/// Extracts non-empty condition strings attached above/below arrows in a [`SceneGraph`].
#[must_use]
pub fn extract_arrow_conditions(scene: &SceneGraph) -> Vec<ArrowCondition> {
    let mut out = Vec::new();
    for arr in &scene.arrows {
        let above = arr
            .above_label
            .as_ref()
            .map(|rt| rt.plain_text().trim().to_owned())
            .filter(|s| !s.is_empty());
        let below = arr
            .below_label
            .as_ref()
            .map(|rt| rt.plain_text().trim().to_owned())
            .filter(|s| !s.is_empty());
        if above.is_some() || below.is_some() {
            out.push(ArrowCondition {
                arrow_id: arr.id.to_string(),
                above,
                below,
            });
        }
    }
    out
}

/// Calculates the Hill-system formula, average MW, and monoisotopic exact mass for all atoms
/// in `scene` combined.
#[must_use]
pub fn calculate_scene_formula(scene: &SceneGraph) -> FormulaSummary {
    let all_ids: Vec<AtomId> = scene.atoms.iter().map(|a| a.id).collect();
    calculate_component_formula(scene, &all_ids)
}

/// Calculates the Hill-system formula, average MW, and monoisotopic exact mass for the subset
/// of atoms `atom_ids` within `scene`.
#[must_use]
pub fn calculate_component_formula(scene: &SceneGraph, atom_ids: &[AtomId]) -> FormulaSummary {
    let member_set: BTreeSet<AtomId> = atom_ids.iter().copied().collect();
    let atom_map: BTreeMap<AtomId, &SceneAtom> = scene
        .atoms
        .iter()
        .filter(|a| member_set.contains(&a.id))
        .map(|a| (a.id, a))
        .collect();

    let mut superatoms: BTreeMap<AtomId, &SuperatomGroup> = BTreeMap::new();
    for sup in &scene.superatoms {
        if member_set.contains(&sup.attachment_atom) {
            superatoms.insert(sup.attachment_atom, sup);
        }
    }

    // Sum bond orders * 2 per atom (Single=2, Double=4, Triple=6, Quadruple=8, Aromatic=3).
    let mut bo_x2: BTreeMap<AtomId, u32> = BTreeMap::new();
    for bond in &scene.bonds {
        if bond.begin == bond.end
            || !atom_map.contains_key(&bond.begin)
            || !atom_map.contains_key(&bond.end)
        {
            continue;
        }
        let w = bond_order_x2(bond.order);
        *bo_x2.entry(bond.begin).or_insert(0) += w;
        *bo_x2.entry(bond.end).or_insert(0) += w;
    }
    for rcb in &scene.ring_crossing_bonds {
        if atom_map.contains_key(&rcb.external_atom) {
            *bo_x2.entry(rcb.external_atom).or_insert(0) += bond_order_x2(rcb.order);
        }
    }

    let inferred_nh =
        infer_aromatic_five_ring_nh_atoms(&atom_map, &scene.bonds, &bo_x2, &superatoms);
    let mut acc = FormulaAccumulator::default();

    for (&id, atom) in &atom_map {
        let extra_h = u32::from(inferred_nh.contains(&id));
        // 1. Attached SuperatomGroup takes precedence over dummy attachment atom.
        //    Only add placeholder `atom.formal_charge` when internal subgraph atoms are all
        //    neutral so charged superatoms do not double-count charge.
        if let Some(sup) = superatoms.get(&id) {
            let subgraph_all_neutral = sup
                .internal_subgraph
                .atoms
                .iter()
                .all(|a| a.formal_charge == 0);
            if accumulate_superatom_label(&sup.display_formula, &mut acc) {
                if subgraph_all_neutral {
                    acc.net_charge += i32::from(atom.formal_charge);
                } else {
                    for sub_atom in &sup.internal_subgraph.atoms {
                        acc.net_charge += i32::from(sub_atom.formal_charge);
                    }
                }
            } else {
                if subgraph_all_neutral {
                    acc.net_charge += i32::from(atom.formal_charge);
                }
                accumulate_superatom_subgraph(sup, &mut acc);
            }
            continue;
        }

        acc.net_charge += i32::from(atom.formal_charge);
        let atom_bo = bo_x2.get(&id).copied().unwrap_or(0);

        // 2. Check label_override: bare element symbols (excluding priority organic superatoms
        //    Ac/Ts/Pr) are resolved first so implicit H and isotope metadata are preserved.
        if let Some(ref lbl) = atom.label_override {
            let trimmed = lbl.trim();
            if !trimmed.is_empty() {
                if trimmed == "Ar" && atom_bo > 0 {
                    continue;
                }
                if !is_priority_organic_superatom(trimmed)
                    && let Some(canonical) = canonical_element_symbol(trimmed)
                {
                    acc.add_atom_with_h(canonical, atom, atom_bo, extra_h);
                    continue;
                }
                if accumulate_superatom_label(trimmed, &mut acc) {
                    continue;
                }
            }
        }

        let elem_trimmed = atom.element.trim();
        if elem_trimmed.is_empty() || elem_trimmed == "*" {
            continue;
        }
        // Bonded "Ar" denotes a generic aryl substituent, not noble-gas Argon.
        if elem_trimmed == "Ar" && atom_bo > 0 {
            continue;
        }

        // 3. Check organic superatom abbreviations BEFORE periodic table for organic staples
        //    such as "Ac" (acetyl, not actinium), "Ts" (tosyl, not tennessine), and monovalent
        //    "Pr" (propyl, not praseodymium). Multi-valent or charged `Pr` (e.g. `PrCl3`, `Pr3+`)
        //    resolves to the lanthanide element Praseodymium.
        let treat_as_priority_superatom = match elem_trimmed {
            "Pr" => atom_bo == 2 && atom.formal_charge == 0,
            other => is_priority_organic_superatom(other),
        };
        if treat_as_priority_superatom
            && accumulate_superatom_label(elem_trimmed, &mut acc)
        {
            continue;
        }

        // 4. Standard periodic table element (including D / T).
        if let Some(canonical) = canonical_element_symbol(elem_trimmed) {
            acc.add_atom_with_h(canonical, atom, atom_bo, extra_h);
            continue;
        }

        // 5. Fallback: inline superatom abbreviation or condensed formula on atom.element
        //    (e.g. "OMe", "Boc", "B(OH)2", "CO2Me", "CF3", "Ph").
        let _ = accumulate_superatom_label(elem_trimmed, &mut acc);
    }

    acc.finish()
}

/// Extracts connected molecular components from a [`SceneGraph`], classifies them into
/// Reactants (left of the primary reaction arrow), Reagents (positioned above/below the
/// arrow shaft), and Products (right of the arrow), computes formulas and average MWs,
/// and matches nearby [`TextBox`] labels (such as `"1a"` or `"2a (94%)"`) when present.
#[must_use]
pub fn extract_reaction_components(scene: &SceneGraph) -> Vec<StoichRowInput> {
    if scene.atoms.is_empty() {
        return Vec::new();
    }

    let atom_map: BTreeMap<AtomId, &SceneAtom> = scene.atoms.iter().map(|a| (a.id, a)).collect();

    // Build undirected adjacency graph across bonds + ring-crossing bonds.
    let mut adj: BTreeMap<AtomId, Vec<AtomId>> = BTreeMap::new();
    for atom in &scene.atoms {
        adj.entry(atom.id).or_default();
    }
    for bond in &scene.bonds {
        if bond.begin == bond.end
            || !atom_map.contains_key(&bond.begin)
            || !atom_map.contains_key(&bond.end)
        {
            continue;
        }
        adj.entry(bond.begin).or_default().push(bond.end);
        adj.entry(bond.end).or_default().push(bond.begin);
    }
    for rcb in &scene.ring_crossing_bonds {
        if !atom_map.contains_key(&rcb.external_atom) {
            continue;
        }
        for &ring_atom in &rcb.ring_atom_ids {
            if ring_atom != rcb.external_atom && atom_map.contains_key(&ring_atom) {
                adj.entry(rcb.external_atom).or_default().push(ring_atom);
                adj.entry(ring_atom).or_default().push(rcb.external_atom);
            }
        }
    }

    // BFS connected components.
    let mut visited: BTreeSet<AtomId> = BTreeSet::new();
    let mut raw_components: Vec<ComponentGeom> = Vec::new();

    for &start_id in atom_map.keys() {
        if !visited.insert(start_id) {
            continue;
        }
        let mut queue = VecDeque::new();
        queue.push_back(start_id);
        let mut members = Vec::new();

        while let Some(curr) = queue.pop_front() {
            members.push(curr);
            if let Some(neighbors) = adj.get(&curr) {
                for &next in neighbors {
                    if visited.insert(next) {
                        queue.push_back(next);
                    }
                }
            }
        }
        members.sort();

        let (min_pt, max_pt, centroid) = component_geometry(&members, &atom_map);
        let summary = calculate_component_formula(scene, &members);
        raw_components.push(ComponentGeom {
            min_atom_id: members[0],
            min_pt,
            max_pt,
            centroid,
            summary,
            role: StoichRole::Reactant,
            matched_label: None,
        });
    }

    // Identify primary reaction arrow and classify each component.
    let primary_arrow = select_primary_reaction_arrow(&scene.arrows);
    if let Some(arrow) = primary_arrow {
        for comp in &mut raw_components {
            comp.role = classify_component_role(comp.centroid, arrow);
        }
    }

    // Match nearby TextBox labels to the closest molecular component.
    match_text_box_labels(scene, &mut raw_components, primary_arrow);

    // Deterministic ordering: Reactants -> Reagents -> Products, then left-to-right (X, Y, min_atom_id).
    raw_components.sort_by(|a, b| {
        a.role
            .sort_rank()
            .cmp(&b.role.sort_rank())
            .then_with(|| a.centroid.x.total_cmp(&b.centroid.x))
            .then_with(|| a.centroid.y.total_cmp(&b.centroid.y))
            .then_with(|| a.min_atom_id.cmp(&b.min_atom_id))
    });

    let mut reactant_idx = 0usize;
    let mut reagent_idx = 0usize;
    let mut product_idx = 0usize;
    let mut assigned_limiting = false;

    raw_components
        .into_iter()
        .map(|comp| {
            let (component_id, default_name) = match comp.role {
                StoichRole::Reactant => {
                    reactant_idx += 1;
                    (
                        format!("reactant_{reactant_idx}"),
                        format!("Reactant {reactant_idx}"),
                    )
                }
                StoichRole::Reagent => {
                    reagent_idx += 1;
                    (
                        format!("reagent_{reagent_idx}"),
                        format!("Reagent {reagent_idx}"),
                    )
                }
                StoichRole::Product => {
                    product_idx += 1;
                    (
                        format!("product_{product_idx}"),
                        format!("Product {product_idx}"),
                    )
                }
            };

            let is_limiting = if !assigned_limiting && comp.role == StoichRole::Reactant {
                assigned_limiting = true;
                true
            } else {
                false
            };

            let name = comp.matched_label.unwrap_or(default_name);

            StoichRowInput {
                component_id,
                name,
                role: comp.role,
                formula: comp.summary.formula,
                mw: round4(comp.summary.average_mw),
                equivalents: 1.0,
                density_g_ml: None,
                molarity_m: None,
                purity_pct: 100.0,
                is_limiting,
            }
        })
        .collect()
}

/// Computes a full stoichiometry table from `rows` at `scale_mmol` (limiting reagent scale in
/// mmol), with optional `isolated_product_mg` to compute isolated % yield on the primary product.
///
/// Guards safely against non-finite, negative, or zero MW, equivalents, density, molarity,
/// purity, scale, and isolated mass so no `NaN` or `Inf` can ever be emitted.
#[must_use]
pub fn compute_stoichiometry(
    rows: &[StoichRowInput],
    scale_mmol: f64,
    isolated_product_mg: Option<f64>,
) -> StoichTable {
    let safe_scale = sanitize_non_negative(scale_mmol);
    let safe_isolated = isolated_product_mg.and_then(sanitize_optional_non_negative);

    // Select a single limiting row: explicit `is_limiting` first, else first Reactant, else first row.
    let limiting_idx = rows
        .iter()
        .position(|r| r.is_limiting)
        .or_else(|| rows.iter().position(|r| r.role == StoichRole::Reactant))
        .or_else(|| (!rows.is_empty()).then_some(0));

    let limiting_id = limiting_idx
        .map(|i| rows[i].component_id.clone())
        .unwrap_or_default();

    let limiting_equiv = limiting_idx
        .map(|i| sanitize_positive(rows[i].equivalents))
        .unwrap_or(0.0);

    let primary_product_idx = rows.iter().position(|r| r.role == StoichRole::Product);

    let mut results = Vec::with_capacity(rows.len());

    for (idx, row) in rows.iter().enumerate() {
        let is_limiting = limiting_idx == Some(idx);
        let safe_mw = sanitize_positive(row.mw);
        let safe_equiv = sanitize_positive(row.equivalents);
        let safe_density = row.density_g_ml.and_then(sanitize_optional_positive);
        let safe_molarity = row.molarity_m.and_then(sanitize_optional_positive);
        let safe_purity = sanitize_purity_pct(row.purity_pct);

        let mmol = if safe_scale > 0.0 && safe_equiv > 0.0 && limiting_equiv > 0.0 {
            let val = safe_scale * (safe_equiv / limiting_equiv);
            if val.is_finite() && val >= 0.0 {
                val
            } else {
                0.0
            }
        } else {
            0.0
        };

        let (mass_mg, volume_ul, theoretical_mass_mg, isolated_mass_mg, yield_pct) = match row.role
        {
            StoichRole::Reactant | StoichRole::Reagent => {
                let gross_mass_mg = if safe_mw > 0.0 && safe_purity > 0.0 && mmol > 0.0 {
                    let raw = mmol * safe_mw / (safe_purity / 100.0);
                    sanitize_non_negative(raw)
                } else {
                    0.0
                };

                // Molarity (mol/L = mmol/mL) takes priority for stock solutions:
                //   V(mL) = mmol / M  =>  V(uL) = (mmol / M) * 1000
                // Otherwise neat liquid density (g/mL = mg/uL):
                //   V(mL) = mass_g / d  =>  V(uL) = mass_mg / d
                let vol_ul = if let Some(m) = safe_molarity {
                    sanitize_optional_non_negative((mmol / m) * 1000.0)
                } else if let Some(d) = safe_density {
                    if gross_mass_mg > 0.0 || safe_scale == 0.0 {
                        sanitize_optional_non_negative(gross_mass_mg / d)
                    } else {
                        None
                    }
                } else {
                    None
                };

                (gross_mass_mg, vol_ul, None, None, None)
            }
            StoichRole::Product => {
                let theo_mg = if safe_mw > 0.0 {
                    Some(sanitize_non_negative(mmol * safe_mw))
                } else {
                    None
                };

                let iso_mg = if primary_product_idx == Some(idx) {
                    safe_isolated
                } else {
                    None
                };

                let yld = match (iso_mg, theo_mg) {
                    (Some(iso), Some(theo)) if theo > 0.0 => {
                        sanitize_optional_non_negative((iso / theo) * 100.0)
                    }
                    _ => None,
                };

                let vol_ul = match (theo_mg, safe_density) {
                    (Some(m), Some(d)) if m > 0.0 => sanitize_optional_non_negative(m / d),
                    _ => None,
                };

                (theo_mg.unwrap_or(0.0), vol_ul, theo_mg, iso_mg, yld)
            }
        };

        results.push(StoichRowResult {
            component_id: row.component_id.clone(),
            name: row.name.clone(),
            role: row.role,
            formula: row.formula.clone(),
            mw: safe_mw,
            equivalents: safe_equiv,
            density_g_ml: safe_density,
            molarity_m: safe_molarity,
            purity_pct: safe_purity,
            is_limiting,
            mmol,
            mass_mg,
            volume_ul,
            theoretical_mass_mg,
            isolated_mass_mg,
            yield_pct,
        });
    }

    let markdown = format_markdown(&results, safe_scale);
    let csv = format_delimited(&results, ',', true);
    let tsv = format_delimited(&results, '\t', false);

    StoichTable {
        scale_mmol: safe_scale,
        limiting_id,
        rows: results,
        markdown,
        csv,
        tsv,
    }
}

// ---------------------------------------------------------------------------
// Salts, hydrates & solvates
// ---------------------------------------------------------------------------

/// Longest dotted salt/hydrate formula accepted by [`parse_salt_formula`], in bytes.
const MAX_SALT_FORMULA_LEN: usize = 512;

/// Largest count of a single element accepted in one salt/hydrate fragment.
const MAX_FRAGMENT_ELEMENT_COUNT: u32 = 1_000_000;

/// Why a dotted salt/hydrate formula could not be interpreted.
#[derive(Debug, Clone, PartialEq, Eq, thiserror::Error)]
pub enum SaltFormulaError {
    #[error("formula is empty")]
    Empty,
    #[error("formula is longer than {MAX_SALT_FORMULA_LEN} bytes")]
    TooLong,
    #[error("missing component next to a salt/hydrate separator")]
    EmptyFragment,
    #[error("invalid stoichiometric coefficient in `{0}`")]
    InvalidCoefficient(String),
    #[error("unrecognized or ambiguous formula fragment `{0}`")]
    UnrecognizedFragment(String),
}

/// One component of a salt, hydrate, or solvate (e.g. the `5H2O` in `CuSO4·5H2O`).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct FormulaFragment {
    /// Component as written, without its coefficient (e.g. `"TFA"`, `"H2O"`).
    pub label: String,
    /// Stoichiometric coefficient; may be fractional (e.g. `0.5` for a hemisolvate).
    pub coefficient: f64,
    /// Composition and masses of a single unit of this component.
    pub summary: FormulaSummary,
}

/// Composition and molecular weight of a (possibly fractional) salt, hydrate, or solvate.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SaltFormula {
    /// Normalized dotted notation (e.g. `"CuSO4·5H2O"`).
    pub formula: String,
    /// Combined Hill-system formula; counts may be fractional (e.g. `"C10H15O1.5"`).
    pub hill_formula: String,
    /// Average molecular weight of the whole formula unit (g·mol⁻¹); use this for weighing.
    pub average_mw: f64,
    /// Coefficient-weighted sum of component monoisotopic masses (Da). For the ion observed by
    /// MS, use the parent component's own `summary.exact_mass` instead.
    pub exact_mass: f64,
    /// Combined elemental composition (element symbol -> possibly fractional count).
    pub element_counts: BTreeMap<String, f64>,
    /// Components in written order; the parent compound is conventionally first.
    pub fragments: Vec<FormulaFragment>,
}

/// Parses a dotted salt, hydrate, or solvate formula such as `C10H15N·HCl`, `CuSO4·5H2O`,
/// `C12H18N2O·2TFA`, or `C8H10O·0.5Et2O`. Undotted formulas are accepted as one component.
///
/// Components are separated by `·`, `*`, or `.`. A `.` is a decimal point only inside a leading
/// coefficient, so `CuSO4.5H2O` is a pentahydrate and `C8H10O.0.5Et2O` a hemietherate.
///
/// # Errors
///
/// Returns [`SaltFormulaError`] if any part is missing, ambiguous, or unrecognized. A partial
/// molecular weight is never returned.
pub fn parse_salt_formula(input: &str) -> Result<SaltFormula, SaltFormulaError> {
    if input.len() > MAX_SALT_FORMULA_LEN {
        return Err(SaltFormulaError::TooLong);
    }
    let raw_fragments = split_salt_fragments(input);
    if raw_fragments.iter().all(String::is_empty) {
        return Err(SaltFormulaError::Empty);
    }

    let mut formula = String::new();
    let mut element_counts: BTreeMap<String, f64> = BTreeMap::new();
    let mut average_mw = 0.0;
    let mut exact_mass = 0.0;
    let mut fragments = Vec::with_capacity(raw_fragments.len());

    for raw in &raw_fragments {
        if raw.is_empty() {
            return Err(SaltFormulaError::EmptyFragment);
        }
        let (coefficient, body) = split_coefficient(raw)
            .ok_or_else(|| SaltFormulaError::InvalidCoefficient(raw.clone()))?;
        if body.is_empty() {
            return Err(SaltFormulaError::EmptyFragment);
        }
        let summary = summarize_fragment(body)
            .ok_or_else(|| SaltFormulaError::UnrecognizedFragment(body.to_owned()))?;

        average_mw += coefficient * summary.average_mw;
        exact_mass += coefficient * summary.exact_mass;
        for (sym, &cnt) in &summary.element_counts {
            *element_counts.entry(sym.clone()).or_insert(0.0) += coefficient * f64::from(cnt);
        }

        if !formula.is_empty() {
            formula.push('·');
        }
        push_fractional_count(&mut formula, coefficient);
        formula.push_str(body);

        fragments.push(FormulaFragment {
            label: body.to_owned(),
            coefficient,
            summary,
        });
    }

    Ok(SaltFormula {
        formula,
        hill_formula: format_fractional_hill(&element_counts),
        average_mw,
        exact_mass,
        element_counts,
        fragments,
    })
}

/// Split mass summary separating the **dissociated parent free-base exact mass** (for HRMS
/// `[M + H]+` / `[M + Na]+` / `[M - H]-` verification) from the **full salt + solvate average MW**
/// (for bench weighing, molar equivalents, and isolated % yield calculations).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ParentSaltMassSummary {
    /// Hill-system formula of the parent free-base structure alone (e.g., `"C12H18N2O"`).
    pub parent_formula: String,
    /// Human-readable dotted salt notation (e.g., `"C12H18N2O·1.4TFA"`).
    pub salt_display_formula: String,
    /// Combined fractional Hill-system formula across parent + all counterions/solvates.
    pub combined_hill_formula: String,
    /// Monoisotopic exact mass (Da) of the parent free base ONLY (used for HRMS!).
    pub free_base_exact_mass: f64,
    /// Theoretical HRMS `[M + H]+` exact *m*/*z* of the parent free base.
    pub free_base_m_plus_h_mz: f64,
    /// Theoretical HRMS `[M + Na]+` exact *m*/*z* of the parent free base.
    pub free_base_m_plus_na_mz: f64,
    /// Theoretical HRMS `[M - H]-` exact *m*/*z* of the parent free base.
    pub free_base_m_minus_h_mz: f64,
    /// IUPAC average molecular weight (g·mol⁻¹) of the parent free base alone.
    pub free_base_average_mw: f64,
    /// Effective bench molecular weight (g·mol⁻¹) including all counterions and solvates
    /// (`parent_mw + sum(equiv_i * counterion_mw_i)`), used for weighing and % yield.
    pub bench_salt_mw: f64,
}

/// Computes parent free-base HRMS exact masses alongside full salt+solvate bench molecular weight
/// from a parent [`SceneGraph`] and its attached [`SaltForm`] records (e.g. `1.4 equiv TFA` from
/// `19F qNMR`).
///
/// # Errors
/// Returns [`SaltFormulaError`] if any `SaltForm` has a non-finite or non-positive `equivalents`
/// or an unrecognized counterion/solvate formula.
pub fn compute_parent_salt_masses(
    parent_scene: &SceneGraph,
    salt_forms: &[SaltForm],
) -> Result<ParentSaltMassSummary, SaltFormulaError> {
    let parent = calculate_scene_formula(parent_scene);
    let mut element_counts: BTreeMap<String, f64> = parent
        .element_counts
        .iter()
        .map(|(k, &v)| (k.clone(), f64::from(v)))
        .collect();
    let mut bench_salt_mw = parent.average_mw;
    let mut salt_display_formula = parent.formula.clone();

    for sf in salt_forms {
        let eq = sf.equivalents;
        if !eq.is_finite() || eq < 1e-4 || eq > f64::from(MAX_FORMULA_MULTIPLIER) {
            return Err(SaltFormulaError::InvalidCoefficient(format!(
                "{} {}",
                eq, sf.counterion_formula
            )));
        }
        let parsed = parse_salt_formula(sf.counterion_formula.trim())?;
        bench_salt_mw += eq * parsed.average_mw;
        for (sym, &cnt) in &parsed.element_counts {
            *element_counts.entry(sym.clone()).or_insert(0.0) += eq * cnt;
        }
        if !salt_display_formula.is_empty() {
            salt_display_formula.push('·');
        }
        push_fractional_count(&mut salt_display_formula, eq);
        salt_display_formula.push_str(&parsed.formula);
    }

    let free_base_exact = parent.exact_mass;
    Ok(ParentSaltMassSummary {
        parent_formula: parent.formula,
        salt_display_formula,
        combined_hill_formula: format_fractional_hill(&element_counts),
        free_base_exact_mass: free_base_exact,
        free_base_m_plus_h_mz: sanitize_non_negative(free_base_exact + PROTON_EXACT_MASS_DA),
        free_base_m_plus_na_mz: sanitize_non_negative(free_base_exact + SODIUM_ION_EXACT_MASS_DA),
        free_base_m_minus_h_mz: sanitize_non_negative(free_base_exact - PROTON_EXACT_MASS_DA),
        free_base_average_mw: parent.average_mw,
        bench_salt_mw: sanitize_non_negative(bench_salt_mw),
    })
}

/// Convenience wrapper computing [`ParentSaltMassSummary`] directly for a [`Compound`].
pub fn compute_compound_masses(
    compound: &Compound,
) -> Result<ParentSaltMassSummary, SaltFormulaError> {
    compute_parent_salt_masses(&compound.structure, &compound.meta.salt_forms)
}

/// Builds a [`StoichRowInput`] for `compound` using its **salt + solvate bench MW**
/// (`ParentSaltMassSummary::bench_salt_mw`) and optional `qnmr_purity_pct` from
/// `compound.meta.characterization`, so reaction weighing and isolated % yield properly account
/// for fractional salts (e.g., `1.4 equiv TFA`) while `compound` retains its free-base HRMS mass.
pub fn stoich_row_from_compound(
    compound: &Compound,
    role: StoichRole,
    equivalents: f64,
    is_limiting: bool,
) -> Result<StoichRowInput, SaltFormulaError> {
    let masses = compute_compound_masses(compound)?;
    let purity_pct = compound
        .meta
        .characterization
        .as_ref()
        .and_then(|c| c.qnmr_purity_pct)
        .filter(|p| p.is_finite() && *p > 0.0 && *p <= 100.0)
        .unwrap_or(100.0);
    let name = compound
        .meta
        .name
        .clone()
        .unwrap_or_else(|| compound.meta.display_label.clone());
    Ok(StoichRowInput {
        component_id: compound.meta.id.clone(),
        name,
        role,
        formula: masses.salt_display_formula,
        mw: round4(masses.bench_salt_mw),
        equivalents,
        density_g_ml: None,
        molarity_m: None,
        purity_pct,
        is_limiting,
    })
}

/// Normalizes a dotted formula and splits it into raw `coefficient + body` components.
fn split_salt_fragments(input: &str) -> Vec<String> {
    let mut out = Vec::new();
    let mut current = String::new();
    // A `.` seen before the first letter of a component belongs to its coefficient.
    let mut body_started = false;

    for ch in input.chars() {
        match ch {
            '·' | '•' | '⋅' | '∙' | '*' => {
                out.push(std::mem::take(&mut current));
                body_started = false;
            }
            '.' if body_started => {
                out.push(std::mem::take(&mut current));
                body_started = false;
            }
            '_' => {}
            c if c.is_whitespace() => {}
            '₀'..='₉' => {
                current.extend(char::from_digit(u32::from(ch) - u32::from('₀'), 10));
            }
            '[' | '{' | '(' => {
                current.push('(');
                body_started = true;
            }
            ']' | '}' => current.push(')'),
            _ => {
                body_started |= ch.is_ascii_alphabetic();
                current.push(ch);
            }
        }
    }
    out.push(current);
    out
}

/// Splits a leading `5`, `0.5`, `1/2`, `½`, or `1½` coefficient from a component; defaults to 1.
fn split_coefficient(fragment: &str) -> Option<(f64, &str)> {
    let digit_len = |s: &str| s.bytes().take_while(u8::is_ascii_digit).count();

    let int_len = digit_len(fragment);
    let (whole, rest) = fragment.split_at(int_len);

    let (value, body) = if let Some(body) = rest.strip_prefix('½') {
        let base = if whole.is_empty() { 0.0 } else { whole.parse::<f64>().ok()? };
        (base + 0.5, body)
    } else if whole.is_empty() {
        return Some((1.0, fragment));
    } else if let Some(after) = rest.strip_prefix('.') {
        let frac_len = digit_len(after);
        if frac_len == 0 {
            return None;
        }
        let number_len = int_len + 1 + frac_len;
        (fragment[..number_len].parse::<f64>().ok()?, &fragment[number_len..])
    } else if let Some(after) = rest.strip_prefix('/') {
        let den_len = digit_len(after);
        let den = after[..den_len].parse::<f64>().ok()?;
        (whole.parse::<f64>().ok()? / den, &after[den_len..])
    } else {
        (whole.parse::<f64>().ok()?, rest)
    };

    (value.is_finite() && value >= 1e-4 && value <= f64::from(MAX_FORMULA_MULTIPLIER))
        .then_some((value, body))
}

/// Computes composition and masses for one component, or `None` if any part is not understood.
fn summarize_fragment(body: &str) -> Option<FormulaSummary> {
    let bad_count = |run: &str| {
        run.starts_with('0') || run.parse::<u32>().map_or(true, |n| n > MAX_FORMULA_MULTIPLIER)
    };
    if body
        .split(|c: char| !c.is_ascii_digit())
        .any(|run| !run.is_empty() && bad_count(run))
        || is_ambiguous_acronym(body)
    {
        return None;
    }

    let mut counts: BTreeMap<&'static str, u32> = BTreeMap::new();
    if !parse_condensed_formula(&expand_component_aliases(body), 0, &mut counts)
        || counts.values().any(|&n| n > MAX_FRAGMENT_ELEMENT_COUNT)
        // `Ar` inside a larger formula is a generic aryl group, not argon.
        || (counts.contains_key("Ar") && body != "Ar")
    {
        return None;
    }

    let mut acc = FormulaAccumulator::default();
    for (sym, cnt) in counts {
        acc.add_element(sym, cnt, None);
    }
    Some(acc.finish())
}

/// Reagent acronyms such as `NBS`, `DBU`, or `DCC` spell valid element symbols and would parse to
/// a plausible but wrong weight, so all-caps words need to be a known alias or genuine formula.
fn is_ambiguous_acronym(body: &str) -> bool {
    const GENUINE: &[&str] = &[
        "KOH", "HOH", "HDO", "HOD", "KOD", "HCN", "KCN", "DCN", "KSCN", "HSCN", "KOCN", "HOCN",
        "HNCO", "OCS", "COS", "HCOOH", "HOOH", "HCOOD", "DCOOH", "DCOOD",
    ];
    body.len() >= 3
        && body.bytes().all(|b| b.is_ascii_uppercase())
        && lookup_component_alias(body).is_none()
        && !GENUINE.contains(&body)
}

/// Molecular formulas of solvates, counterions, and neutral ligands whose usual lab names are not
/// themselves parseable formulas. (`HCl`, `AcOH`, `TsOH`, `Et2O`, `EtOAc`, `MeCN`, ... already are.)
fn lookup_component_alias(name: &str) -> Option<&'static str> {
    Some(match name {
        "TFA" => "C2HF3O2",
        "THF" | "thf" => "C4H8O",
        "DCM" => "CH2Cl2",
        "DMF" | "dmf" => "C3H7NO",
        "DMSO" | "dmso" => "C2H6OS",
        "ACN" => "C2H3N",
        "Toluene" | "toluene" => "C7H8",
        "Hexane" | "hexane" | "Hexanes" | "hexanes" => "C6H14",
        "Dioxane" | "dioxane" => "C4H8O2",
        "dba" => "C17H14O",
        "dppf" => "C34H28FeP2",
        "cod" | "COD" => "C8H12",
        _ => return None,
    })
}

/// Replaces a component alias, or aliases written as whole `(...)` groups, with their formulas
/// (e.g. `Pd2(dba)3` -> `Pd2(C17H14O)3`).
fn expand_component_aliases(body: &str) -> String {
    if let Some(formula) = lookup_component_alias(body) {
        return formula.to_owned();
    }
    let mut out = String::with_capacity(body.len());
    let mut rest = body;
    while let Some(open) = rest.find('(') {
        let (head, tail) = rest.split_at(open + 1);
        out.push_str(head);
        rest = tail;
        if let Some(close) = tail.find(')')
            && let Some(formula) = lookup_component_alias(&tail[..close])
        {
            out.push_str(formula);
            rest = &tail[close..];
        }
    }
    out.push_str(rest);
    out
}

fn push_fractional_count(out: &mut String, count: f64) {
    let rounded = round4(count);
    if rounded != 1.0 {
        let _ = write!(out, "{rounded}");
    }
}

fn format_fractional_hill(counts: &BTreeMap<String, f64>) -> String {
    let mut out = String::new();
    let leading: &[&str] = if counts.contains_key("C") { &["C", "H"] } else { &[] };
    for &sym in leading {
        if let Some(&n) = counts.get(sym) {
            out.push_str(sym);
            push_fractional_count(&mut out, n);
        }
    }
    for (sym, &n) in counts {
        if !leading.contains(&sym.as_str()) {
            out.push_str(sym);
            push_fractional_count(&mut out, n);
        }
    }
    out
}

/// Adds a drawn `·`-separated label (e.g. `CuSO4·5H2O`) to `acc`. Returns `false` without
/// changing `acc` if the label is not a fully understood salt with whole-number coefficients.
fn accumulate_dotted_label(raw: &str, acc: &mut FormulaAccumulator) -> bool {
    let Ok(salt) = parse_salt_formula(raw) else {
        return false;
    };
    if salt.fragments.iter().any(|f| f.coefficient.fract() != 0.0) {
        return false;
    }
    for fragment in &salt.fragments {
        // Bounded by MAX_FORMULA_MULTIPLIER in `split_coefficient`.
        let multiplier = fragment.coefficient as u32;
        for (sym, &cnt) in &fragment.summary.element_counts {
            acc.add_element(sym, cnt.saturating_mul(multiplier), None);
        }
    }
    true
}

// ---------------------------------------------------------------------------
// Stock solutions, dispersions & reaction solvent volume
// ---------------------------------------------------------------------------

/// A [`StoichRowInput`] plus how the material is supplied: a molar stock solution
/// (`2.5 M n-BuLi in hexanes`) or a weight-percent solution/dispersion (`30% aq. H2O2`,
/// `60% NaH in mineral oil`).
///
/// If `row.mw` is not positive, the MW is taken from `row.formula`, including salts and hydrates.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct BenchRowInput {
    #[serde(flatten)]
    pub row: StoichRowInput,
    /// Stock molarity (mol/L). Overrides `row.molarity_m` and takes priority over
    /// `wt_percent` + density when computing the volume.
    #[serde(default)]
    pub molarity_mol_per_l: Option<f64>,
    /// Weight percent of active compound, in `(0, 100]`. Replaces `row.purity_pct`.
    #[serde(default)]
    pub wt_percent: Option<f64>,
    /// Density of the material as dispensed (g/mL). Overrides `row.density_g_ml`.
    #[serde(default)]
    pub density_g_per_ml: Option<f64>,
}

impl From<StoichRowInput> for BenchRowInput {
    fn from(row: StoichRowInput) -> Self {
        Self {
            row,
            molarity_mol_per_l: None,
            wt_percent: None,
            density_g_per_ml: None,
        }
    }
}

/// Amounts to weigh or measure for one row of a [`BenchStoichTable`].
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct BenchDispense {
    pub component_id: String,
    pub molarity_mol_per_l: Option<f64>,
    pub wt_percent: Option<f64>,
    pub density_g_per_ml: Option<f64>,
    /// Mass of the pure active compound (mg).
    pub active_mass_mg: f64,
    /// Total mass of the weight-percent solution/dispersion containing it (mg).
    pub gross_mass_mg: Option<f64>,
    pub volume_ml: Option<f64>,
    pub volume_ul: Option<f64>,
}

/// Stoichiometry table with stock-solution dispensing amounts and reaction solvent volume.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct BenchStoichTable {
    /// Core table, usable wherever a [`StoichTable`] is. For weight-percent rows, `mass_mg` is
    /// the gross mass and `purity_pct` the weight percent.
    pub table: StoichTable,
    /// Dispensing amounts, parallel to `table.rows`.
    #[serde(default)]
    pub dispensing: Vec<BenchDispense>,
    /// Target reaction molarity in the limiting reagent.
    #[serde(default)]
    pub target_concentration_m: Option<f64>,
    /// Solvent needed to reach `target_concentration_m` (mL). Volumes contributed by reagent
    /// solutions are not subtracted.
    #[serde(default)]
    pub solvent_volume_ml: Option<f64>,
    /// Inputs that were ignored or missing, so no wrong amount is reported silently.
    #[serde(default)]
    pub warnings: Vec<String>,
}

/// Solvent volume (mL) that dissolves `limiting_mmol` at `target_concentration_m` (mol/L).
///
/// Returns `None` for a non-positive or non-finite concentration or a negative/non-finite amount.
#[must_use]
pub fn solvent_volume_ml(limiting_mmol: f64, target_concentration_m: f64) -> Option<f64> {
    let mmol = sanitize_optional_non_negative(limiting_mmol)?;
    let molarity = sanitize_optional_positive(target_concentration_m)?;
    // mol/L == mmol/mL
    sanitize_optional_non_negative(mmol / molarity)
}

/// Like [`compute_stoichiometry`], with support for molar and weight-percent stock solutions,
/// MW lookup from salt/hydrate formulas, and solvent volume from a target reaction molarity.
#[must_use]
pub fn compute_bench_stoichiometry(
    rows: &[BenchRowInput],
    scale_mmol: f64,
    isolated_product_mg: Option<f64>,
    target_concentration_m: Option<f64>,
) -> BenchStoichTable {
    let mut warnings = Vec::new();
    let mut core_rows = Vec::with_capacity(rows.len());
    let mut wt_percents = Vec::with_capacity(rows.len());

    for input in rows {
        let mut row = input.row.clone();
        let name = &input.row.name;
        let mut accept = |field: &str, value: Option<f64>, max: f64| {
            let v = value?;
            let valid = sanitize_optional_positive(v).filter(|&v| v <= max);
            if valid.is_none() {
                warnings.push(format!("{name}: ignored invalid {field} ({v})"));
            }
            valid
        };

        let molarity = accept("molarity_mol_per_l", input.molarity_mol_per_l, f64::MAX);
        let density = accept("density_g_per_ml", input.density_g_per_ml, f64::MAX);
        let wt_percent = accept("wt_percent", input.wt_percent, 100.0)
            .filter(|_| row.role != StoichRole::Product);

        row.molarity_m = molarity.or(row.molarity_m);
        row.density_g_ml = density.or(row.density_g_ml);
        row.purity_pct = wt_percent.unwrap_or(row.purity_pct);

        if sanitize_positive(row.mw) == 0.0 {
            match parse_salt_formula(&row.formula) {
                Ok(salt) => row.mw = round4(salt.average_mw),
                Err(e) => warnings.push(format!("{name}: no MW, so no mass ({e})")),
            }
        }
        core_rows.push(row);
        wt_percents.push(wt_percent);
    }

    let mut table = compute_stoichiometry(&core_rows, scale_mmol, isolated_product_mg);

    let dispensing = table
        .rows
        .iter()
        .zip(wt_percents)
        .map(|(r, wt_percent)| BenchDispense {
            component_id: r.component_id.clone(),
            molarity_mol_per_l: r.molarity_m,
            wt_percent,
            density_g_per_ml: r.density_g_ml,
            active_mass_mg: sanitize_non_negative(r.mmol * r.mw),
            gross_mass_mg: wt_percent.and(
                (r.mass_mg > 0.0 || (r.mw > 0.0 && table.scale_mmol == 0.0)).then_some(r.mass_mg),
            ),
            volume_ml: r.volume_ul.map(|ul| ul / 1000.0),
            volume_ul: r.volume_ul,
        })
        .collect();

    let target = target_concentration_m.and_then(sanitize_optional_positive);
    if let (Some(raw), None) = (target_concentration_m, target) {
        warnings.push(format!("ignored invalid target_concentration_m ({raw})"));
    }
    let solvent_volume = target.and_then(|m| {
        let limiting = table.rows.iter().find(|r| r.is_limiting)?;
        solvent_volume_ml(limiting.mmol, m)
    });
    if let (Some(m), Some(ml)) = (target, solvent_volume) {
        let _ = writeln!(table.markdown, "\nSolvent: {ml:.3} mL ({m} M in limiting reagent)");
    }

    BenchStoichTable {
        table,
        dispensing,
        target_concentration_m: target,
        solvent_volume_ml: solvent_volume,
        warnings,
    }
}

// ---------------------------------------------------------------------------
// Multi-step schemes & overall yield
// ---------------------------------------------------------------------------

/// One linear step of a multi-step synthesis.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SchemeStepInput {
    pub name: String,
    /// Reaction components. From step 2 on, the limiting row is the intermediate carried over
    /// from the previous step; the first `Product` row is the intermediate passed on.
    pub rows: Vec<BenchRowInput>,
    /// Isolated product mass (mg). Takes priority over `yield_pct`.
    #[serde(default)]
    pub isolated_product_mg: Option<f64>,
    /// Reported or assumed yield (%), used when no isolated mass is available.
    #[serde(default)]
    pub yield_pct: Option<f64>,
    #[serde(default)]
    pub target_concentration_m: Option<f64>,
}

/// Computed amounts for one step of a [`MultiStepSchemeTable`].
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SchemeStepResult {
    /// 1-based step number.
    pub step: usize,
    pub name: String,
    pub stoichiometry: BenchStoichTable,
    pub limiting_mmol: f64,
    pub limiting_mass_mg: f64,
    pub theoretical_product_mmol: f64,
    pub theoretical_product_mg: f64,
    /// Product actually obtained; `None` if the step has no isolated mass or yield.
    pub actual_product_mmol: Option<f64>,
    pub actual_product_mg: Option<f64>,
    pub step_yield_pct: Option<f64>,
    /// Yield over this and all earlier steps; `None` once any step's yield is unknown.
    pub cumulative_yield_pct: Option<f64>,
}

/// Linear multi-step scheme with amounts propagated from step to step.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct MultiStepSchemeTable {
    pub initial_scale_mmol: f64,
    pub steps: Vec<SchemeStepResult>,
    #[serde(default)]
    pub final_product_mmol: Option<f64>,
    #[serde(default)]
    pub final_product_mg: Option<f64>,
    /// Product of all step yields (%); `None` if any step's yield is unknown.
    #[serde(default)]
    pub overall_yield_pct: Option<f64>,
    pub markdown: String,
    #[serde(default)]
    pub warnings: Vec<String>,
}

/// Computes a linear multi-step scheme starting from `initial_scale_mmol` of step 1's limiting
/// reagent.
///
/// The product obtained in each step sets the limiting-reagent scale of the next. Moles are
/// carried rather than mass, so an intermediate may be isolated as a salt and used as its free
/// base. A step without an isolated mass or yield passes on its theoretical amount for planning,
/// and leaves the overall yield as `None` rather than assuming 100%.
#[must_use]
pub fn compute_multi_step_yield(
    steps: &[SchemeStepInput],
    initial_scale_mmol: f64,
) -> MultiStepSchemeTable {
    let initial_scale = sanitize_non_negative(initial_scale_mmol);
    let mut scale = initial_scale;
    let mut cumulative = Some(100.0);
    let mut previous_product_mw: Option<f64> = None;
    let mut warnings = Vec::new();
    let mut results: Vec<SchemeStepResult> = Vec::with_capacity(steps.len());

    for (idx, input) in steps.iter().enumerate() {
        let step = idx + 1;
        let mut warn = |msg: String| warnings.push(format!("Step {step}: {msg}"));

        let bench = compute_bench_stoichiometry(
            &input.rows,
            scale,
            input.isolated_product_mg,
            input.target_concentration_m,
        );
        for w in &bench.warnings {
            warn(w.clone());
        }

        let limiting = bench.table.rows.iter().find(|r| r.is_limiting);
        let (limiting_mmol, limiting_mass_mg) =
            limiting.map_or((0.0, 0.0), |r| (r.mmol, r.mass_mg));
        if let (Some(prev), Some(r)) = (previous_product_mw, limiting)
            && prev > 0.0
            && r.mw > 0.0
            && (r.mw - prev).abs() > 0.005 * prev
        {
            warn(format!(
                "limiting reagent `{}` (MW {:.2}) differs from the previous product (MW {prev:.2}); \
                 check that it is the carried intermediate or its salt/free base",
                r.name, r.mw
            ));
        }

        let product = bench.table.rows.iter().find(|r| r.role == StoichRole::Product);
        if product.is_none() {
            warn("no product row, so nothing is carried forward".to_owned());
        }
        let theoretical_mmol = product.map_or(0.0, |r| r.mmol);
        let theoretical_mg_opt = product.and_then(|r| r.theoretical_mass_mg);
        let theoretical_mg = theoretical_mg_opt.unwrap_or(0.0);

        let valid_iso = input
            .isolated_product_mg
            .and_then(sanitize_optional_non_negative);
        if let Some(raw_iso) = input.isolated_product_mg
            && valid_iso.is_none()
        {
            warn(format!("ignored invalid isolated_product_mg ({raw_iso})"));
        }
        let valid_yld = input.yield_pct.and_then(sanitize_optional_non_negative);
        if let Some(raw_yld) = input.yield_pct
            && valid_yld.is_none()
        {
            warn(format!("ignored invalid yield_pct ({raw_yld})"));
        }

        let mut warned_missing_yield = false;
        let step_yield = product.and_then(|r| {
            if let Some(iso) = valid_iso {
                if let Some(y) = r.yield_pct {
                    Some(y)
                } else if r.theoretical_mass_mg.is_none() {
                    if theoretical_mmol == 0.0 && iso == 0.0 {
                        Some(0.0)
                    } else {
                        warn(
                            "product MW is unknown; cannot compute % yield from isolated_product_mg"
                                .to_owned(),
                        );
                        warned_missing_yield = true;
                        None
                    }
                } else if theoretical_mmol == 0.0 || r.theoretical_mass_mg == Some(0.0) {
                    if iso == 0.0 {
                        Some(0.0)
                    } else {
                        warn(format!(
                            "isolated_product_mg ({iso:.2} mg) exceeds 0.00 mg theoretical product"
                        ));
                        warned_missing_yield = true;
                        None
                    }
                } else {
                    None
                }
            } else {
                r.yield_pct.or(valid_yld)
            }
        });
        match step_yield {
            None if !warned_missing_yield => {
                warn("no usable isolated mass or yield; overall yield is unknown".to_owned());
            }
            Some(y) if y > 100.05 => {
                warn(format!("yield of {y:.1}% exceeds 100%; check product purity"));
            }
            _ => {}
        }

        let actual_mmol =
            step_yield.and_then(|y| sanitize_optional_non_negative(theoretical_mmol * (y / 100.0)));
        let actual_mg = theoretical_mg_opt
            .zip(step_yield)
            .and_then(|(theo, y)| sanitize_optional_non_negative(theo * (y / 100.0)));
        cumulative = cumulative
            .zip(step_yield)
            .and_then(|(c, y)| sanitize_optional_non_negative(c * (y / 100.0)));
        scale = actual_mmol.unwrap_or(theoretical_mmol);
        previous_product_mw = product.map(|r| r.mw);

        results.push(SchemeStepResult {
            step,
            name: input.name.clone(),
            stoichiometry: bench,
            limiting_mmol,
            limiting_mass_mg,
            theoretical_product_mmol: theoretical_mmol,
            theoretical_product_mg: theoretical_mg,
            actual_product_mmol: actual_mmol,
            actual_product_mg: actual_mg,
            step_yield_pct: step_yield,
            cumulative_yield_pct: cumulative,
        });
    }

    let last = results.last();
    let overall_yield_pct = last.and_then(|s| s.cumulative_yield_pct);
    MultiStepSchemeTable {
        initial_scale_mmol: initial_scale,
        final_product_mmol: last.and_then(|s| s.actual_product_mmol),
        final_product_mg: last.and_then(|s| s.actual_product_mg),
        overall_yield_pct,
        markdown: format_scheme_markdown(&results, overall_yield_pct),
        steps: results,
        warnings,
    }
}

fn format_scheme_markdown(steps: &[SchemeStepResult], overall_yield_pct: Option<f64>) -> String {
    let mut out = String::from(
        "| Step | Reaction | Limiting (mmol) | Limiting (mg) | Theoretical (mg) | Actual (mg) | Yield (%) | Cumulative (%) |\n\
         | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: |\n",
    );
    for s in steps {
        let _ = writeln!(
            out,
            "| {} | {} | {:.2} | {:.2} | {:.2} | {} | {} | {} |",
            s.step,
            escape_md_cell(&s.name),
            s.limiting_mmol,
            s.limiting_mass_mg,
            s.theoretical_product_mg,
            fmt_opt_md(s.actual_product_mg, 2),
            fmt_opt_md(s.step_yield_pct, 1),
            fmt_opt_md(s.cumulative_yield_pct, 1),
        );
    }
    if let Some(y) = overall_yield_pct {
        let _ = writeln!(out, "\nOverall yield: {y:.1}% over {} step(s)", steps.len());
    }
    out
}

// ---------------------------------------------------------------------------
// Internal geometry & component classification
// ---------------------------------------------------------------------------

struct ComponentGeom {
    min_atom_id: AtomId,
    min_pt: Point2D,
    max_pt: Point2D,
    centroid: Point2D,
    summary: FormulaSummary,
    role: StoichRole,
    matched_label: Option<String>,
}

fn component_geometry(
    members: &[AtomId],
    atom_map: &BTreeMap<AtomId, &SceneAtom>,
) -> (Point2D, Point2D, Point2D) {
    let mut min_x = f64::INFINITY;
    let mut min_y = f64::INFINITY;
    let mut max_x = f64::NEG_INFINITY;
    let mut max_y = f64::NEG_INFINITY;
    let mut sum_x = 0.0;
    let mut sum_y = 0.0;
    let mut count = 0usize;

    for &id in members {
        if let Some(atom) = atom_map.get(&id)
            && atom.position.is_finite()
        {
            min_x = min_x.min(atom.position.x);
            min_y = min_y.min(atom.position.y);
            max_x = max_x.max(atom.position.x);
            max_y = max_y.max(atom.position.y);
            sum_x += atom.position.x;
            sum_y += atom.position.y;
            count += 1;
        }
    }

    if count == 0 {
        let z = Point2D::new(0.0, 0.0);
        return (z, z, z);
    }

    let n = count as f64;
    (
        Point2D::new(min_x, min_y),
        Point2D::new(max_x, max_y),
        Point2D::new(sum_x / n, sum_y / n),
    )
}

fn arrow_length_sq(arr: &SchemeArrow) -> f64 {
    if !arr.start.is_finite() || !arr.end.is_finite() {
        return 0.0;
    }
    let dx = arr.end.x - arr.start.x;
    let dy = arr.end.y - arr.start.y;
    let lsq = dx * dx + dy * dy;
    if lsq.is_finite() { lsq } else { 0.0 }
}

fn arrow_priority(kind: ArrowKind) -> u8 {
    match kind {
        ArrowKind::Straight => 3,
        ArrowKind::Equilibrium | ArrowKind::BlockWide => 2,
        ArrowKind::Retrosynthetic => 1,
        ArrowKind::Resonance
        | ArrowKind::CurvedMechanism
        | ArrowKind::CurvedByproduct
        | ArrowKind::CurvedFishhook => 0,
    }
}

fn select_primary_reaction_arrow(arrows: &[SchemeArrow]) -> Option<&SchemeArrow> {
    arrows
        .iter()
        .filter(|a| arrow_priority(a.kind) > 0 && arrow_length_sq(a) > 1e-6)
        .max_by(|a, b| {
            arrow_priority(a.kind)
                .cmp(&arrow_priority(b.kind))
                .then_with(|| arrow_length_sq(a).total_cmp(&arrow_length_sq(b)))
                .then_with(|| b.start.x.total_cmp(&a.start.x))
        })
}

fn classify_component_role(centroid: Point2D, arrow: &SchemeArrow) -> StoichRole {
    let dx = arrow.end.x - arrow.start.x;
    let dy = arrow.end.y - arrow.start.y;
    let len_sq = dx * dx + dy * dy;
    if !len_sq.is_finite() || len_sq <= 1e-9 {
        return StoichRole::Reactant;
    }
    let len = len_sq.sqrt();
    let ux = dx / len;
    let uy = dy / len;

    let rx = centroid.x - arrow.start.x;
    let ry = centroid.y - arrow.start.y;
    let along = rx * ux + ry * uy;
    let t = along / len;
    let perp = (rx * (-uy) + ry * ux).abs();

    // Small structure drawn directly above or below the reaction arrow shaft -> Reagent.
    // Cap perpendicular distance (`perp <= 120.0`) so structures in other rows of a multi-row
    // reaction scheme are not misclassified as reagents of this arrow.
    if (0.05..=0.95).contains(&t) && perp > 5.0 && perp <= 120.0 {
        return StoichRole::Reagent;
    }

    let is_before_mid = t < 0.5;
    match arrow.kind {
        ArrowKind::Retrosynthetic => {
            if is_before_mid {
                StoichRole::Product
            } else {
                StoichRole::Reactant
            }
        }
        _ => {
            if is_before_mid {
                StoichRole::Reactant
            } else {
                StoichRole::Product
            }
        }
    }
}

fn distance_to_box(p: Point2D, min_pt: Point2D, max_pt: Point2D) -> f64 {
    let dx = if p.x < min_pt.x {
        min_pt.x - p.x
    } else if p.x > max_pt.x {
        p.x - max_pt.x
    } else {
        0.0
    };
    let dy = if p.y < min_pt.y {
        min_pt.y - p.y
    } else if p.y > max_pt.y {
        p.y - max_pt.y
    } else {
        0.0
    };
    (dx * dx + dy * dy).sqrt()
}

fn is_trivial_scheme_symbol(s: &str) -> bool {
    matches!(s, "+" | "-" | "−" | "–" | "=" | "→" | "->" | "=>" | "⇄")
}

fn match_text_box_labels(
    scene: &SceneGraph,
    components: &mut [ComponentGeom],
    primary_arrow: Option<&SchemeArrow>,
) {
    if components.is_empty() || scene.text_boxes.is_empty() {
        return;
    }

    let arrow_mid = primary_arrow.map(|a| {
        Point2D::new(
            0.5 * (a.start.x + a.end.x),
            0.5 * (a.start.y + a.end.y),
        )
    });

    // Collect candidate (distance, comp_idx, text) pairs and assign greedily closest-first
    // so each TextBox attaches to at most one component and each component gets its best label.
    let mut candidates: Vec<(f64, usize, usize, String)> = Vec::new();

    for (tb_idx, tb) in scene.text_boxes.iter().enumerate() {
        if !tb.pos.is_finite() {
            continue;
        }
        let text = tb.content.plain_text().trim().to_owned();
        if text.is_empty() || is_trivial_scheme_symbol(&text) {
            continue;
        }

        let arrow_dist = arrow_mid.map(|m| {
            let dx = tb.pos.x - m.x;
            let dy = tb.pos.y - m.y;
            (dx * dx + dy * dy).sqrt()
        });

        for (comp_idx, comp) in components.iter().enumerate() {
            let span_x = (comp.max_pt.x - comp.min_pt.x).abs();
            let span_y = (comp.max_pt.y - comp.min_pt.y).abs();
            let max_dist = (span_x.max(span_y) * 1.6).max(70.0);

            let d_box = distance_to_box(tb.pos, comp.min_pt, comp.max_pt);
            if d_box > max_dist {
                continue;
            }
            // Skip labels clearly closer to the arrow midpoint (condition text) than to this molecule.
            if let Some(d_arr) = arrow_dist
                && d_arr + 2.0 < d_box
            {
                continue;
            }
            candidates.push((d_box, comp_idx, tb_idx, text.clone()));
        }
    }

    candidates.sort_by(|a, b| {
        a.0.total_cmp(&b.0)
            .then_with(|| a.1.cmp(&b.1))
            .then_with(|| a.2.cmp(&b.2))
    });

    let mut used_tb = BTreeSet::new();
    for (_, comp_idx, tb_idx, text) in candidates {
        if components[comp_idx].matched_label.is_none() && used_tb.insert(tb_idx) {
            components[comp_idx].matched_label = Some(text);
        }
    }
}

// ---------------------------------------------------------------------------
// Molecular formula, implicit H, isotopes, and superatom engine
// ---------------------------------------------------------------------------

#[derive(Default)]
struct FormulaAccumulator {
    counts: BTreeMap<String, u32>,
    average_mw: f64,
    exact_mass: f64,
    net_charge: i32,
}

impl FormulaAccumulator {
    fn add_element(&mut self, symbol: &str, count: u32, isotope: Option<u16>) {
        if count == 0 {
            return;
        }
        let Some(data) = lookup_element_data(symbol) else {
            return;
        };
        let formula_key = match (symbol, isotope) {
            ("H", Some(2)) | ("D", _) => "D",
            ("H", Some(3)) | ("T", _) => "T",
            _ => data.symbol,
        };
        let entry = self.counts.entry(formula_key.to_owned()).or_insert(0);
        *entry = entry.saturating_add(count);

        let (avg_m, exact_m) = match isotope {
            Some(mass_num) => {
                let iso_m = isotope_mass(data.symbol, mass_num);
                (iso_m, iso_m)
            }
            None => (data.average_weight, data.monoisotopic_mass),
        };
        self.average_mw += avg_m * f64::from(count);
        self.exact_mass += exact_m * f64::from(count);
    }

    fn add_atom_with_h(
        &mut self,
        canonical_symbol: &str,
        atom: &SceneAtom,
        atom_bo_x2: u32,
        extra_aromatic_nh: u32,
    ) {
        self.add_element(canonical_symbol, 1, atom.isotope);

        let attached_h = if atom.implicit_h > 0 || atom.explicit_h > 0 {
            u32::from(atom.implicit_h).saturating_add(u32::from(atom.explicit_h))
        } else {
            compute_implicit_h(
                canonical_symbol,
                atom_bo_x2,
                atom.formal_charge,
                atom.radical_electrons,
            )
            .saturating_add(extra_aromatic_nh)
        };
        if attached_h > 0 {
            self.add_element("H", attached_h, None);
        }
    }

    fn finish(self) -> FormulaSummary {
        /// CODATA 2022 electron rest mass in unified atomic mass units (Da).
        const ELECTRON_MASS_DA: f64 = 0.000_548_579_909_065;
        let formula = format_hill_formula(&self.counts, self.net_charge);
        FormulaSummary {
            formula,
            average_mw: sanitize_non_negative(self.average_mw),
            exact_mass: sanitize_non_negative(
                self.exact_mass - f64::from(self.net_charge) * ELECTRON_MASS_DA,
            ),
            net_charge: self.net_charge,
            element_counts: self.counts,
        }
    }
}

/// Identifies uncharged aromatic nitrogens in 5-membered all-aromatic rings (e.g. pyrrole,
/// indole, carbazole, imidazole, triazole, tetrazole) that require 1 implicit H to satisfy
/// Hückel's 6 pi-electron rule when drawn solely with `BondOrder::Aromatic` bonds and no
/// explicit/implicit hydrogen counts. Pyridine-like 6-membered ring nitrogens and azoles
/// already saturated by O/S/N-R lone pairs receive 0 additional hydrogens.
fn infer_aromatic_five_ring_nh_atoms(
    atom_map: &BTreeMap<AtomId, &SceneAtom>,
    bonds: &[SceneBond],
    bo_x2: &BTreeMap<AtomId, u32>,
    superatoms: &BTreeMap<AtomId, &SuperatomGroup>,
) -> BTreeSet<AtomId> {
    let mut adj: BTreeMap<AtomId, Vec<AtomId>> = BTreeMap::new();
    for bond in bonds {
        if bond.order != BondOrder::Aromatic
            || bond.begin == bond.end
            || !atom_map.contains_key(&bond.begin)
            || !atom_map.contains_key(&bond.end)
            || superatoms.contains_key(&bond.begin)
            || superatoms.contains_key(&bond.end)
        {
            continue;
        }
        adj.entry(bond.begin).or_default().push(bond.end);
        adj.entry(bond.end).or_default().push(bond.begin);
    }
    if adj.len() < 5 {
        return BTreeSet::new();
    }
    for neighbors in adj.values_mut() {
        neighbors.sort();
        neighbors.dedup();
    }

    // Enumerate unique 5-membered all-aromatic rings canonically (start atom is minimum ID).
    // Bound aromatic degree (`<= 6`) and total loop budget to prevent O(V*d^4) clique DoS.
    const MAX_AROMATIC_FIVE_RING_DEGREE: usize = 6;
    const MAX_AROMATIC_FIVE_RING_STEPS: usize = 100_000;
    let mut cycles: BTreeSet<[AtomId; 5]> = BTreeSet::new();
    let mut steps: usize = 0;
    let nodes: Vec<AtomId> = adj.keys().copied().collect();
    'outer: for &v0 in &nodes {
        let Some(n0) = adj.get(&v0) else { continue };
        if n0.len() > MAX_AROMATIC_FIVE_RING_DEGREE {
            continue;
        }
        for &v1 in n0 {
            if v1 <= v0 {
                continue;
            }
            let Some(n1) = adj.get(&v1) else { continue };
            if n1.len() > MAX_AROMATIC_FIVE_RING_DEGREE {
                continue;
            }
            for &v2 in n1 {
                if v2 <= v0 || v2 == v1 {
                    continue;
                }
                let Some(n2) = adj.get(&v2) else { continue };
                if n2.len() > MAX_AROMATIC_FIVE_RING_DEGREE {
                    continue;
                }
                for &v3 in n2 {
                    if v3 <= v0 || v3 == v1 || v3 == v2 {
                        continue;
                    }
                    let Some(n3) = adj.get(&v3) else { continue };
                    if n3.len() > MAX_AROMATIC_FIVE_RING_DEGREE {
                        continue;
                    }
                    for &v4 in n3 {
                        steps += 1;
                        if steps > MAX_AROMATIC_FIVE_RING_STEPS {
                            break 'outer;
                        }
                        if v4 <= v0 || v4 == v1 || v4 == v2 || v4 == v3 || v4 <= v1 {
                            continue;
                        }
                        if n0.contains(&v4) {
                            let mut key = [v0, v1, v2, v3, v4];
                            key.sort();
                            cycles.insert(key);
                        }
                    }
                }
            }
        }
    }

    let effective_symbol = |atom: &SceneAtom| -> Option<&'static str> {
        if let Some(ref lbl) = atom.label_override {
            let trimmed = lbl.trim();
            if !trimmed.is_empty() && !is_priority_organic_superatom(trimmed)
                && let Some(sym) = canonical_element_symbol(trimmed)
            {
                return Some(sym);
            }
        }
        canonical_element_symbol(atom.element.trim())
    };

    let mut inferred_nh = BTreeSet::new();
    for cycle in cycles {
        let mut fixed_pi = 0usize;
        let mut ambig_n = Vec::new();
        let mut supported = true;

        for id in cycle {
            let Some(atom) = atom_map.get(&id) else {
                supported = false;
                break;
            };
            let Some(sym) = effective_symbol(atom) else {
                supported = false;
                break;
            };
            if inferred_nh.contains(&id) {
                fixed_pi += 2;
                continue;
            }
            let h_sum = atom.implicit_h.saturating_add(atom.explicit_h);
            let total_bo = bo_x2.get(&id).copied().unwrap_or(0);
            match (sym, atom.formal_charge, total_bo, h_sum) {
                ("C" | "Si", _, _, _) => fixed_pi += 1,
                ("O" | "S" | "Se", 0, _, 0) => fixed_pi += 2,
                ("N", 0, 6, 0) if atom.radical_electrons == 0 => ambig_n.push(id),
                ("N", _, _, _) => fixed_pi += 2,
                _ => {
                    supported = false;
                    break;
                }
            }
        }

        if supported && !ambig_n.is_empty() && fixed_pi + ambig_n.len() < 6 {
            let needed = (6 - fixed_pi - ambig_n.len()).min(ambig_n.len());
            for id in ambig_n.into_iter().take(needed) {
                inferred_nh.insert(id);
            }
        }
    }

    inferred_nh
}

fn bond_order_x2(order: BondOrder) -> u32 {
    match order {
        BondOrder::Single => 2,
        BondOrder::Double => 4,
        BondOrder::Triple => 6,
        BondOrder::Quadruple => 8,
        BondOrder::Aromatic => 3,
    }
}

/// Computes implicit hydrogens for neutral/charged organic & main-group elements from
/// standard IUPAC/Daylight valences when `atom.implicit_h == 0 && atom.explicit_h == 0`.
fn compute_implicit_h(
    element: &str,
    bo_x2: u32,
    formal_charge: i8,
    radical_electrons: u8,
) -> u32 {
    let used = bo_x2.div_ceil(2).saturating_add(u32::from(radical_electrons));
    let q = i32::from(formal_charge);

    match element {
        "C" | "Si" => {
            let target = (4 - q.abs()).max(0) as u32;
            target.saturating_sub(used)
        }
        "B" => {
            let target = (3 - q).max(0) as u32;
            target.saturating_sub(used)
        }
        "N" => {
            let target = (3 + q).max(0) as u32;
            target.saturating_sub(used)
        }
        "P" => {
            let allowed: &[u32] = match q {
                0 => &[3, 5],
                1 => &[4],
                -1 => &[2],
                _ => &[],
            };
            min_valence_gap(allowed, used)
        }
        "O" => {
            let target = (2 + q).max(0) as u32;
            target.saturating_sub(used)
        }
        "S" | "Se" => {
            let allowed: &[u32] = match q {
                0 => &[2, 4, 6],
                1 => &[3, 5],
                -1 => &[1],
                _ => &[],
            };
            min_valence_gap(allowed, used)
        }
        "F" | "Cl" | "Br" | "I" | "At" => match q {
            0 => 1u32.saturating_sub(used),
            1 => 2u32.saturating_sub(used),
            _ => 0,
        },
        _ => 0,
    }
}

fn min_valence_gap(allowed: &[u32], used: u32) -> u32 {
    for &v in allowed {
        if v >= used {
            return v - used;
        }
    }
    0
}

fn format_hill_formula(counts: &BTreeMap<String, u32>, net_charge: i32) -> String {
    if counts.is_empty() {
        return String::new();
    }
    let mut out = String::new();
    let has_carbon = counts.get("C").copied().unwrap_or(0) > 0;

    if has_carbon {
        if let Some(&c) = counts.get("C")
            && c > 0
        {
            push_elem_count(&mut out, "C", c);
        }
        if let Some(&h) = counts.get("H")
            && h > 0
        {
            push_elem_count(&mut out, "H", h);
        }
        for (sym, &cnt) in counts {
            if cnt == 0 || sym == "C" || sym == "H" {
                continue;
            }
            push_elem_count(&mut out, sym, cnt);
        }
    } else {
        for (sym, &cnt) in counts {
            if cnt == 0 {
                continue;
            }
            push_elem_count(&mut out, sym, cnt);
        }
    }

    if net_charge > 0 {
        if net_charge > 1 {
            let _ = write!(out, "{net_charge}+");
        } else {
            out.push('+');
        }
    } else if net_charge < 0 {
        let mag = net_charge.unsigned_abs();
        if mag > 1 {
            let _ = write!(out, "{mag}-");
        } else {
            out.push('-');
        }
    }

    out
}

fn push_elem_count(out: &mut String, sym: &str, count: u32) {
    out.push_str(sym);
    if count > 1 {
        let _ = write!(out, "{count}");
    }
}

/// Elements whose symbol collides with a far more common organic superatom abbreviation
/// (`Ac` = acetyl, `Ts` = tosyl, `Pr` = propyl).
fn is_priority_organic_superatom(s: &str) -> bool {
    matches!(s, "Ac" | "Ts" | "Pr")
}

/// Expands a known organic superatom abbreviation or condensed formula into `acc`.
/// Returns `true` if at least one atom was added.
fn accumulate_superatom_label(raw: &str, acc: &mut FormulaAccumulator) -> bool {
    // Must run before normalization, which drops `·` and would merge `CuSO4·5H2O` into `CuSO45H2O`.
    if raw.contains(['·', '•', '⋅', '∙', '*', '.']) && accumulate_dotted_label(raw, acc) {
        return true;
    }

    let cleaned = normalize_superatom_text(raw);
    if cleaned.is_empty() {
        return false;
    }

    if let Some(composition) = lookup_superatom(&cleaned) {
        for &(sym, cnt) in composition {
            acc.add_element(sym, cnt, None);
        }
        return true;
    }

    let mut parsed: BTreeMap<&'static str, u32> = BTreeMap::new();
    if parse_condensed_formula(&cleaned, 0, &mut parsed) && !parsed.is_empty() {
        for (sym, cnt) in parsed {
            acc.add_element(sym, cnt, None);
        }
        return true;
    }
    false
}

/// Evaluates a `SuperatomGroup::internal_subgraph` when its `display_formula` is not a
/// built-in superatom abbreviation.
fn accumulate_superatom_subgraph(sup: &SuperatomGroup, acc: &mut FormulaAccumulator) {
    let sub = &sup.internal_subgraph;
    if sub.atoms.is_empty() {
        return;
    }
    let atom_map: BTreeMap<AtomId, &SceneAtom> = sub.atoms.iter().map(|a| (a.id, a)).collect();
    let mut bo_x2: BTreeMap<AtomId, u32> = BTreeMap::new();
    for bond in &sub.bonds {
        if bond.begin == bond.end
            || !atom_map.contains_key(&bond.begin)
            || !atom_map.contains_key(&bond.end)
        {
            continue;
        }
        let w = bond_order_x2(bond.order);
        *bo_x2.entry(bond.begin).or_insert(0) += w;
        *bo_x2.entry(bond.end).or_insert(0) += w;
    }
    // Account for the single bond connecting internal_attachment_atom to the parent graph.
    *bo_x2.entry(sub.internal_attachment_atom).or_insert(0) += 2;

    let empty_superatoms: BTreeMap<AtomId, &SuperatomGroup> = BTreeMap::new();
    let inferred_nh =
        infer_aromatic_five_ring_nh_atoms(&atom_map, &sub.bonds, &bo_x2, &empty_superatoms);

    for (&id, atom) in &atom_map {
        acc.net_charge += i32::from(atom.formal_charge);
        let elem = atom.element.trim();
        if let Some(canonical) = canonical_element_symbol(elem) {
            let w = bo_x2.get(&id).copied().unwrap_or(0);
            acc.add_atom_with_h(canonical, atom, w, u32::from(inferred_nh.contains(&id)));
        }
    }
}

fn normalize_superatom_text(raw: &str) -> String {
    let mut out = String::with_capacity(raw.len());
    for ch in raw.trim().chars() {
        match ch {
            // Strip leading/trailing attachment dashes or markup underscores.
            '_' | ' ' | '\t' | '·' => {}
            '₀' => out.push('0'),
            '₁' => out.push('1'),
            '₂' => out.push('2'),
            '₃' => out.push('3'),
            '₄' => out.push('4'),
            '₅' => out.push('5'),
            '₆' => out.push('6'),
            '₇' => out.push('7'),
            '₈' => out.push('8'),
            '₉' => out.push('9'),
            _ => out.push(ch),
        }
    }
    out.trim_matches(|c| matches!(c, '-' | '–' | '−')).to_owned()
}

/// Curated monovalent organic superatom & functional-group table (both LTR and RTL forms).
fn lookup_superatom(key: &str) -> Option<&'static [(&'static str, u32)]> {
    match key {
        // Hydrocarbons & aryls
        "Me" | "CH3" | "H3C" => Some(&[("C", 1), ("H", 3)]),
        "Et" | "C2H5" | "H5C2" => Some(&[("C", 2), ("H", 5)]),
        "Pr" | "nPr" | "n-Pr" | "iPr" | "i-Pr" | "C3H7" => Some(&[("C", 3), ("H", 7)]),
        "Bu" | "nBu" | "n-Bu" | "iBu" | "i-Bu" | "sBu" | "s-Bu" | "tBu" | "t-Bu" | "C4H9" => {
            Some(&[("C", 4), ("H", 9)])
        }
        "Ph" | "C6H5" | "H5C6" => Some(&[("C", 6), ("H", 5)]),
        "C6F5" => Some(&[("C", 6), ("F", 5)]),
        "Bn" | "Tol" | "CH2Ph" => Some(&[("C", 7), ("H", 7)]),
        "Cy" | "cHex" => Some(&[("C", 6), ("H", 11)]),
        "Mes" => Some(&[("C", 9), ("H", 11)]),
        "Py" | "2-Py" | "3-Py" | "4-Py" => Some(&[("C", 5), ("H", 4), ("N", 1)]),
        "All" | "Allyl" => Some(&[("C", 3), ("H", 5)]),
        "Vin" | "Vinyl" => Some(&[("C", 2), ("H", 3)]),

        // Protecting groups
        "Boc" => Some(&[("C", 5), ("H", 9), ("O", 2)]),
        "Fmoc" => Some(&[("C", 15), ("H", 11), ("O", 2)]),
        "Cbz" | "Z" => Some(&[("C", 8), ("H", 7), ("O", 2)]),
        "TBS" | "TBDMS" | "TES" => Some(&[("C", 6), ("H", 15), ("Si", 1)]),
        "TIPS" => Some(&[("C", 9), ("H", 21), ("Si", 1)]),
        "TMS" | "SiMe3" => Some(&[("C", 3), ("H", 9), ("Si", 1)]),
        "TBDPS" => Some(&[("C", 16), ("H", 19), ("Si", 1)]),
        "PMB" => Some(&[("C", 8), ("H", 9), ("O", 1)]),
        "MOM" => Some(&[("C", 2), ("H", 5), ("O", 1)]),
        "THP" => Some(&[("C", 5), ("H", 9), ("O", 1)]),
        "Ts" | "Tos" => Some(&[("C", 7), ("H", 7), ("O", 2), ("S", 1)]),
        "Ms" => Some(&[("C", 1), ("H", 3), ("O", 2), ("S", 1)]),
        "Tf" => Some(&[("C", 1), ("F", 3), ("O", 2), ("S", 1)]),
        "Ac" => Some(&[("C", 2), ("H", 3), ("O", 1)]),
        "Bz" => Some(&[("C", 7), ("H", 5), ("O", 1)]),
        "Piv" => Some(&[("C", 5), ("H", 9), ("O", 1)]),

        // Alkoxy / aryloxy / acyloxy / sulfonyloxy / silyloxy
        "OH" | "HO" => Some(&[("H", 1), ("O", 1)]),
        "OMe" | "MeO" | "OCH3" | "H3CO" | "CH2OH" | "HOCH2" => {
            Some(&[("C", 1), ("H", 3), ("O", 1)])
        }
        "OEt" | "EtO" => Some(&[("C", 2), ("H", 5), ("O", 1)]),
        "OiPr" | "iPrO" | "OPr" => Some(&[("C", 3), ("H", 7), ("O", 1)]),
        "OtBu" | "tBuO" | "OBu" => Some(&[("C", 4), ("H", 9), ("O", 1)]),
        "OPh" | "PhO" => Some(&[("C", 6), ("H", 5), ("O", 1)]),
        "OBn" | "BnO" => Some(&[("C", 7), ("H", 7), ("O", 1)]),
        "OPMB" | "PMBO" => Some(&[("C", 8), ("H", 9), ("O", 2)]),
        "OMOM" | "MOMO" => Some(&[("C", 2), ("H", 5), ("O", 2)]),
        "OTHP" | "THPO" => Some(&[("C", 5), ("H", 9), ("O", 2)]),
        "OAc" | "AcO" => Some(&[("C", 2), ("H", 3), ("O", 2)]),
        "OBz" | "BzO" => Some(&[("C", 7), ("H", 5), ("O", 2)]),
        "OPiv" | "PivO" => Some(&[("C", 5), ("H", 9), ("O", 2)]),
        "OTs" | "TsO" => Some(&[("C", 7), ("H", 7), ("O", 3), ("S", 1)]),
        "OMs" | "MsO" => Some(&[("C", 1), ("H", 3), ("O", 3), ("S", 1)]),
        "OTf" | "TfO" => Some(&[("C", 1), ("F", 3), ("O", 3), ("S", 1)]),
        "OTBS" | "TBSO" | "OTBDMS" => Some(&[("C", 6), ("H", 15), ("O", 1), ("Si", 1)]),
        "OTMS" | "TMSO" => Some(&[("C", 3), ("H", 9), ("O", 1), ("Si", 1)]),
        "OTIPS" | "TIPSO" => Some(&[("C", 9), ("H", 21), ("O", 1), ("Si", 1)]),
        "OCF3" | "F3CO" => Some(&[("C", 1), ("F", 3), ("O", 1)]),

        // Carbonyls, esters, nitriles, nitro, haloalkyl
        "CHO" | "OHC" => Some(&[("C", 1), ("H", 1), ("O", 1)]),
        "CO2H" | "COOH" | "HO2C" | "HOOC" => Some(&[("C", 1), ("H", 1), ("O", 2)]),
        "CO2Me" | "COOMe" | "MeO2C" | "MeOOC" => Some(&[("C", 2), ("H", 3), ("O", 2)]),
        "CO2Et" | "COOEt" | "EtO2C" | "EtOOC" => Some(&[("C", 3), ("H", 5), ("O", 2)]),
        "CO2iPr" | "COOiPr" => Some(&[("C", 4), ("H", 7), ("O", 2)]),
        "CO2tBu" | "COOtBu" | "tBuO2C" => Some(&[("C", 5), ("H", 9), ("O", 2)]),
        "CO2Bn" | "COOBn" | "BnO2C" => Some(&[("C", 8), ("H", 7), ("O", 2)]),
        "CONH2" | "H2NOC" => Some(&[("C", 1), ("H", 2), ("N", 1), ("O", 1)]),
        "CF3" | "F3C" => Some(&[("C", 1), ("F", 3)]),
        "CHF2" | "F2HC" => Some(&[("C", 1), ("H", 1), ("F", 2)]),
        "CCl3" | "Cl3C" => Some(&[("C", 1), ("Cl", 3)]),
        "CN" | "NC" => Some(&[("C", 1), ("N", 1)]),
        "NO2" | "O2N" => Some(&[("N", 1), ("O", 2)]),
        "N3" => Some(&[("N", 3)]),

        // Amines, amides, protected amines
        "NH2" | "H2N" => Some(&[("H", 2), ("N", 1)]),
        "NHMe" | "MeHN" => Some(&[("C", 1), ("H", 4), ("N", 1)]),
        "NMe2" | "Me2N" => Some(&[("C", 2), ("H", 6), ("N", 1)]),
        "NEt2" | "Et2N" => Some(&[("C", 4), ("H", 10), ("N", 1)]),
        "NHPh" | "PhHN" => Some(&[("C", 6), ("H", 6), ("N", 1)]),
        "NHAc" | "AcHN" => Some(&[("C", 2), ("H", 4), ("N", 1), ("O", 1)]),
        "NHBz" | "BzHN" => Some(&[("C", 7), ("H", 6), ("N", 1), ("O", 1)]),
        "NHBoc" | "BocHN" => Some(&[("C", 5), ("H", 10), ("N", 1), ("O", 2)]),
        "NHFmoc" | "FmocHN" => Some(&[("C", 15), ("H", 12), ("N", 1), ("O", 2)]),
        "NHCbz" | "CbzHN" => Some(&[("C", 8), ("H", 8), ("N", 1), ("O", 2)]),
        "NHTs" | "TsHN" => Some(&[("C", 7), ("H", 8), ("N", 1), ("O", 2), ("S", 1)]),

        // Boron, sulfur, phosphorus
        "B(OH)2" | "(HO)2B" => Some(&[("B", 1), ("H", 2), ("O", 2)]),
        "Bpin" | "BPin" => Some(&[("B", 1), ("C", 6), ("H", 12), ("O", 2)]),
        "BF3K" => Some(&[("B", 1), ("F", 3), ("K", 1)]),
        "SH" | "HS" => Some(&[("H", 1), ("S", 1)]),
        "SMe" | "MeS" => Some(&[("C", 1), ("H", 3), ("S", 1)]),
        "SEt" | "EtS" => Some(&[("C", 2), ("H", 5), ("S", 1)]),
        "SPh" | "PhS" => Some(&[("C", 6), ("H", 5), ("S", 1)]),
        "SO3H" | "HO3S" => Some(&[("H", 1), ("O", 3), ("S", 1)]),
        "SO2Me" | "MeO2S" => Some(&[("C", 1), ("H", 3), ("O", 2), ("S", 1)]),
        "SO2NH2" | "H2NO2S" => Some(&[("H", 2), ("N", 1), ("O", 2), ("S", 1)]),
        "PPh2" => Some(&[("C", 12), ("H", 10), ("P", 1)]),
        "PPh3" => Some(&[("C", 18), ("H", 15), ("P", 1)]),

        _ => None,
    }
}

/// Parses a condensed chemical formula (e.g. `"B(OH)2"`, `"C(CH3)3"`, `"SiMe3"`) into elemental
/// counts. Returns `false` if any token is unrecognized or parentheses are unbalanced.
fn parse_condensed_formula(
    input: &str,
    depth: usize,
    out: &mut BTreeMap<&'static str, u32>,
) -> bool {
    if depth > MAX_FORMULA_PARSE_DEPTH || input.is_empty() {
        return false;
    }

    let bytes = input.as_bytes();
    let mut i = 0;

    while i < bytes.len() {
        if bytes[i] == b'(' {
            // Find matching closing ')'.
            let mut nest = 0usize;
            let mut close = None;
            for (j, &b) in bytes.iter().enumerate().skip(i) {
                match b {
                    b'(' => nest += 1,
                    b')' => {
                        nest -= 1;
                        if nest == 0 {
                            close = Some(j);
                            break;
                        }
                    }
                    _ => {}
                }
            }
            let Some(close_idx) = close else {
                return false;
            };
            let inner = &input[i + 1..close_idx];
            let mut sub_counts: BTreeMap<&'static str, u32> = BTreeMap::new();
            if let Some(sup) = lookup_superatom(inner) {
                for &(sym, cnt) in sup {
                    if let Some(ed) = lookup_element_data(sym) {
                        let e = sub_counts.entry(ed.symbol).or_insert(0);
                        *e = e.saturating_add(cnt);
                    }
                }
            } else if !parse_condensed_formula(inner, depth + 1, &mut sub_counts) {
                return false;
            }
            i = close_idx + 1;
            let mult = parse_count(bytes, &mut i);
            for (sym, cnt) in sub_counts {
                let added = cnt.saturating_mul(mult);
                let e = out.entry(sym).or_insert(0);
                *e = e.saturating_add(added);
            }
            continue;
        }

        if bytes[i] == b')' {
            return false;
        }

        // Try matching known multi-letter superatom prefix first (e.g. "Me", "Et", "Ph", "tBu", "iPr").
        if let Some((sup_len, sup_comp)) = match_inline_abbrev(&input[i..]) {
            i += sup_len;
            let mult = parse_count(bytes, &mut i);
            for &(sym, cnt) in sup_comp {
                if let Some(ed) = lookup_element_data(sym) {
                    let e = out.entry(ed.symbol).or_insert(0);
                    *e = e.saturating_add(cnt.saturating_mul(mult));
                }
            }
            continue;
        }

        // Standard 2-letter or 1-letter element symbol (Uppercase followed by optional lowercase).
        if bytes[i].is_ascii_uppercase() {
            let mut matched_elem: Option<(usize, &'static str)> = None;
            if i + 2 <= bytes.len()
                && bytes[i + 1].is_ascii_lowercase()
                && let Some(ed) = lookup_element_data(&input[i..i + 2])
            {
                matched_elem = Some((2, ed.symbol));
            }
            if matched_elem.is_none()
                && let Some(ed) = lookup_element_data(&input[i..i + 1])
            {
                matched_elem = Some((1, ed.symbol));
            }
            let Some((len, sym)) = matched_elem else {
                return false;
            };
            i += len;
            let mult = parse_count(bytes, &mut i);
            let e = out.entry(sym).or_insert(0);
            *e = e.saturating_add(mult);
            continue;
        }

        return false;
    }

    true
}

fn match_inline_abbrev(rest: &str) -> Option<(usize, &'static [(&'static str, u32)])> {
    const PREFIXES: &[&str] = &[
        "TBDMS", "TBDPS", "Fmoc", "TIPS", "Bpin", "Boc", "Cbz", "TBS", "TMS", "TES", "PMB", "MOM",
        "THP", "Piv", "iPr", "tBu", "nBu", "sBu", "iBu", "nPr", "Mes", "Tol", "Ph", "Me", "Et",
        "Bn", "Bz", "Ts", "Ms", "Tf", "Ac", "Cy", "Bu",
    ];
    for &p in PREFIXES {
        if rest.starts_with(p)
            && let Some(comp) = lookup_superatom(p)
        {
            return Some((p.len(), comp));
        }
    }
    None
}

fn parse_count(bytes: &[u8], i: &mut usize) -> u32 {
    let start = *i;
    let mut val: u32 = 0;
    while *i < bytes.len() && bytes[*i].is_ascii_digit() {
        let d = u32::from(bytes[*i] - b'0');
        val = val
            .saturating_mul(10)
            .saturating_add(d)
            .min(MAX_FORMULA_MULTIPLIER);
        *i += 1;
    }
    if *i == start { 1 } else { val }
}

// ---------------------------------------------------------------------------
// IUPAC standard atomic weights & monoisotopic exact masses
// ---------------------------------------------------------------------------

#[derive(Clone, Copy)]
struct ElementData {
    symbol: &'static str,
    average_weight: f64,
    monoisotopic_mass: f64,
}

const ELEMENTS: &[ElementData] = &[
    ElementData { symbol: "H", average_weight: 1.008, monoisotopic_mass: 1.007_825_032 },
    ElementData { symbol: "D", average_weight: 2.014_102, monoisotopic_mass: 2.014_101_778 },
    ElementData { symbol: "T", average_weight: 3.016_049, monoisotopic_mass: 3.016_049_282 },
    ElementData { symbol: "He", average_weight: 4.0026, monoisotopic_mass: 4.002_603_254 },
    ElementData { symbol: "Li", average_weight: 6.94, monoisotopic_mass: 7.016_003_437 },
    ElementData { symbol: "Be", average_weight: 9.0122, monoisotopic_mass: 9.012_183_065 },
    ElementData { symbol: "B", average_weight: 10.81, monoisotopic_mass: 11.009_305_36 },
    ElementData { symbol: "C", average_weight: 12.011, monoisotopic_mass: 12.0 },
    ElementData { symbol: "N", average_weight: 14.007, monoisotopic_mass: 14.003_074_004 },
    ElementData { symbol: "O", average_weight: 15.999, monoisotopic_mass: 15.994_914_619 },
    ElementData { symbol: "F", average_weight: 18.998, monoisotopic_mass: 18.998_403_163 },
    ElementData { symbol: "Ne", average_weight: 20.180, monoisotopic_mass: 19.992_440_176 },
    ElementData { symbol: "Na", average_weight: 22.990, monoisotopic_mass: 22.989_769_282 },
    ElementData { symbol: "Mg", average_weight: 24.305, monoisotopic_mass: 23.985_041_697 },
    ElementData { symbol: "Al", average_weight: 26.982, monoisotopic_mass: 26.981_538_41 },
    ElementData { symbol: "Si", average_weight: 28.085, monoisotopic_mass: 27.976_926_535 },
    ElementData { symbol: "P", average_weight: 30.974, monoisotopic_mass: 30.973_761_998 },
    ElementData { symbol: "S", average_weight: 32.06, monoisotopic_mass: 31.972_071_174 },
    ElementData { symbol: "Cl", average_weight: 35.45, monoisotopic_mass: 34.968_852_682 },
    ElementData { symbol: "Ar", average_weight: 39.95, monoisotopic_mass: 39.962_383_124 },
    ElementData { symbol: "K", average_weight: 39.098, monoisotopic_mass: 38.963_706_486 },
    ElementData { symbol: "Ca", average_weight: 40.078, monoisotopic_mass: 39.962_590_863 },
    ElementData { symbol: "Sc", average_weight: 44.956, monoisotopic_mass: 44.955_908_28 },
    ElementData { symbol: "Ti", average_weight: 47.867, monoisotopic_mass: 47.947_941_98 },
    ElementData { symbol: "V", average_weight: 50.942, monoisotopic_mass: 50.943_957_04 },
    ElementData { symbol: "Cr", average_weight: 51.996, monoisotopic_mass: 51.940_506_23 },
    ElementData { symbol: "Mn", average_weight: 54.938, monoisotopic_mass: 54.938_043_91 },
    ElementData { symbol: "Fe", average_weight: 55.845, monoisotopic_mass: 55.934_936_33 },
    ElementData { symbol: "Co", average_weight: 58.933, monoisotopic_mass: 58.933_194_29 },
    ElementData { symbol: "Ni", average_weight: 58.693, monoisotopic_mass: 57.935_342_41 },
    ElementData { symbol: "Cu", average_weight: 63.546, monoisotopic_mass: 62.929_597_72 },
    ElementData { symbol: "Zn", average_weight: 65.38, monoisotopic_mass: 63.929_142_01 },
    ElementData { symbol: "Ga", average_weight: 69.723, monoisotopic_mass: 68.925_573_5 },
    ElementData { symbol: "Ge", average_weight: 72.630, monoisotopic_mass: 73.921_177_76 },
    ElementData { symbol: "As", average_weight: 74.922, monoisotopic_mass: 74.921_594_57 },
    ElementData { symbol: "Se", average_weight: 78.971, monoisotopic_mass: 79.916_521_8 },
    ElementData { symbol: "Br", average_weight: 79.904, monoisotopic_mass: 78.918_337_6 },
    ElementData { symbol: "Kr", average_weight: 83.798, monoisotopic_mass: 83.911_497_73 },
    ElementData { symbol: "Rb", average_weight: 85.468, monoisotopic_mass: 84.911_789_74 },
    ElementData { symbol: "Sr", average_weight: 87.62, monoisotopic_mass: 87.905_612_5 },
    ElementData { symbol: "Y", average_weight: 88.906, monoisotopic_mass: 88.905_840_3 },
    ElementData { symbol: "Zr", average_weight: 91.224, monoisotopic_mass: 89.904_697_7 },
    ElementData { symbol: "Nb", average_weight: 92.906, monoisotopic_mass: 92.906_373_0 },
    ElementData { symbol: "Mo", average_weight: 95.95, monoisotopic_mass: 97.905_404_82 },
    ElementData { symbol: "Tc", average_weight: 98.0, monoisotopic_mass: 97.907_212_4 },
    ElementData { symbol: "Ru", average_weight: 101.07, monoisotopic_mass: 101.904_344_1 },
    ElementData { symbol: "Rh", average_weight: 102.91, monoisotopic_mass: 102.905_498_0 },
    ElementData { symbol: "Pd", average_weight: 106.42, monoisotopic_mass: 105.903_480_4 },
    ElementData { symbol: "Ag", average_weight: 107.87, monoisotopic_mass: 106.905_091_6 },
    ElementData { symbol: "Cd", average_weight: 112.41, monoisotopic_mass: 113.903_365_09 },
    ElementData { symbol: "In", average_weight: 114.82, monoisotopic_mass: 114.903_878_78 },
    ElementData { symbol: "Sn", average_weight: 118.71, monoisotopic_mass: 119.902_201_63 },
    ElementData { symbol: "Sb", average_weight: 121.76, monoisotopic_mass: 120.903_812_0 },
    ElementData { symbol: "Te", average_weight: 127.60, monoisotopic_mass: 129.906_222_75 },
    ElementData { symbol: "I", average_weight: 126.904, monoisotopic_mass: 126.904_471_9 },
    ElementData { symbol: "Xe", average_weight: 131.29, monoisotopic_mass: 131.904_155_09 },
    ElementData { symbol: "Cs", average_weight: 132.91, monoisotopic_mass: 132.905_451_96 },
    ElementData { symbol: "Ba", average_weight: 137.33, monoisotopic_mass: 137.905_247_0 },
    ElementData { symbol: "La", average_weight: 138.91, monoisotopic_mass: 138.906_356_3 },
    ElementData { symbol: "Ce", average_weight: 140.12, monoisotopic_mass: 139.905_443_1 },
    ElementData { symbol: "Pr", average_weight: 140.91, monoisotopic_mass: 140.907_657_6 },
    ElementData { symbol: "Nd", average_weight: 144.24, monoisotopic_mass: 141.907_729_0 },
    ElementData { symbol: "Pm", average_weight: 145.0, monoisotopic_mass: 144.912_755_9 },
    ElementData { symbol: "Sm", average_weight: 150.36, monoisotopic_mass: 151.919_739_7 },
    ElementData { symbol: "Eu", average_weight: 151.96, monoisotopic_mass: 152.921_238_0 },
    ElementData { symbol: "Gd", average_weight: 157.25, monoisotopic_mass: 157.924_112_3 },
    ElementData { symbol: "Tb", average_weight: 158.93, monoisotopic_mass: 158.925_354_7 },
    ElementData { symbol: "Dy", average_weight: 162.50, monoisotopic_mass: 163.929_181_9 },
    ElementData { symbol: "Ho", average_weight: 164.93, monoisotopic_mass: 164.930_328_8 },
    ElementData { symbol: "Er", average_weight: 167.26, monoisotopic_mass: 165.930_299_5 },
    ElementData { symbol: "Tm", average_weight: 168.93, monoisotopic_mass: 168.934_217_9 },
    ElementData { symbol: "Yb", average_weight: 173.05, monoisotopic_mass: 173.938_866_4 },
    ElementData { symbol: "Lu", average_weight: 174.97, monoisotopic_mass: 174.940_775_2 },
    ElementData { symbol: "Hf", average_weight: 178.49, monoisotopic_mass: 179.946_557_0 },
    ElementData { symbol: "Ta", average_weight: 180.95, monoisotopic_mass: 180.947_995_8 },
    ElementData { symbol: "W", average_weight: 183.84, monoisotopic_mass: 183.950_930_92 },
    ElementData { symbol: "Re", average_weight: 186.21, monoisotopic_mass: 186.955_750_1 },
    ElementData { symbol: "Os", average_weight: 190.23, monoisotopic_mass: 191.961_477_0 },
    ElementData { symbol: "Ir", average_weight: 192.22, monoisotopic_mass: 192.962_921_6 },
    ElementData { symbol: "Pt", average_weight: 195.08, monoisotopic_mass: 194.964_791_7 },
    ElementData { symbol: "Au", average_weight: 196.97, monoisotopic_mass: 196.966_568_79 },
    ElementData { symbol: "Hg", average_weight: 200.59, monoisotopic_mass: 201.970_643_4 },
    ElementData { symbol: "Tl", average_weight: 204.38, monoisotopic_mass: 204.974_427_8 },
    ElementData { symbol: "Pb", average_weight: 207.2, monoisotopic_mass: 207.976_652_5 },
    ElementData { symbol: "Bi", average_weight: 208.98, monoisotopic_mass: 208.980_399_1 },
    ElementData { symbol: "Po", average_weight: 209.0, monoisotopic_mass: 208.982_430_8 },
    ElementData { symbol: "At", average_weight: 210.0, monoisotopic_mass: 209.987_147_9 },
    ElementData { symbol: "Rn", average_weight: 222.0, monoisotopic_mass: 222.017_578_2 },
    ElementData { symbol: "Fr", average_weight: 223.0, monoisotopic_mass: 223.019_736_0 },
    ElementData { symbol: "Ra", average_weight: 226.0, monoisotopic_mass: 226.025_410_3 },
    ElementData { symbol: "Ac", average_weight: 227.0, monoisotopic_mass: 227.027_752_3 },
    ElementData { symbol: "Th", average_weight: 232.04, monoisotopic_mass: 232.038_055_8 },
    ElementData { symbol: "Pa", average_weight: 231.04, monoisotopic_mass: 231.035_884_2 },
    ElementData { symbol: "U", average_weight: 238.03, monoisotopic_mass: 238.050_786_9 },
    ElementData { symbol: "Np", average_weight: 237.0, monoisotopic_mass: 237.048_173_6 },
    ElementData { symbol: "Pu", average_weight: 244.0, monoisotopic_mass: 244.064_205_3 },
    ElementData { symbol: "Am", average_weight: 243.0, monoisotopic_mass: 243.061_381_3 },
    ElementData { symbol: "Cm", average_weight: 247.0, monoisotopic_mass: 247.070_354_1 },
    ElementData { symbol: "Bk", average_weight: 247.0, monoisotopic_mass: 247.070_307_3 },
    ElementData { symbol: "Cf", average_weight: 251.0, monoisotopic_mass: 251.079_588_6 },
    ElementData { symbol: "Es", average_weight: 252.0, monoisotopic_mass: 252.082_980_0 },
    ElementData { symbol: "Fm", average_weight: 257.0, monoisotopic_mass: 257.095_106_1 },
    ElementData { symbol: "Md", average_weight: 258.0, monoisotopic_mass: 258.098_431_5 },
    ElementData { symbol: "No", average_weight: 259.0, monoisotopic_mass: 259.101_000_0 },
    ElementData { symbol: "Lr", average_weight: 266.0, monoisotopic_mass: 266.119_830_0 },
    ElementData { symbol: "Rf", average_weight: 267.0, monoisotopic_mass: 267.121_790_0 },
    ElementData { symbol: "Db", average_weight: 268.0, monoisotopic_mass: 268.125_670_0 },
    ElementData { symbol: "Sg", average_weight: 269.0, monoisotopic_mass: 269.128_630_0 },
    ElementData { symbol: "Bh", average_weight: 270.0, monoisotopic_mass: 270.133_360_0 },
    ElementData { symbol: "Hs", average_weight: 277.0, monoisotopic_mass: 277.151_900_0 },
    ElementData { symbol: "Mt", average_weight: 278.0, monoisotopic_mass: 278.156_310_0 },
    ElementData { symbol: "Ds", average_weight: 281.0, monoisotopic_mass: 281.164_510_0 },
    ElementData { symbol: "Rg", average_weight: 282.0, monoisotopic_mass: 282.169_120_0 },
    ElementData { symbol: "Cn", average_weight: 285.0, monoisotopic_mass: 285.177_120_0 },
    ElementData { symbol: "Nh", average_weight: 286.0, monoisotopic_mass: 286.182_210_0 },
    ElementData { symbol: "Fl", average_weight: 289.0, monoisotopic_mass: 289.190_420_0 },
    ElementData { symbol: "Mc", average_weight: 290.0, monoisotopic_mass: 290.195_980_0 },
    ElementData { symbol: "Lv", average_weight: 293.0, monoisotopic_mass: 293.204_490_0 },
    ElementData { symbol: "Ts", average_weight: 294.0, monoisotopic_mass: 294.210_460_0 },
    ElementData { symbol: "Og", average_weight: 294.0, monoisotopic_mass: 294.213_920_0 },
];

fn lookup_element_data(symbol: &str) -> Option<ElementData> {
    ELEMENTS.iter().copied().find(|e| e.symbol == symbol)
}

fn canonical_element_symbol(symbol: &str) -> Option<&'static str> {
    lookup_element_data(symbol).map(|e| e.symbol)
}

fn isotope_mass(symbol: &str, mass_number: u16) -> f64 {
    match (symbol, mass_number) {
        ("H", 1) => 1.007_825_032,
        ("H", 2) | ("D", 2) => 2.014_101_778,
        ("H", 3) | ("T", 3) => 3.016_049_282,
        ("B", 10) => 10.012_936_95,
        ("B", 11) => 11.009_305_36,
        ("C", 12) => 12.0,
        ("C", 13) => 13.003_354_835,
        ("C", 14) => 14.003_241_988,
        ("N", 14) => 14.003_074_004,
        ("N", 15) => 15.000_108_899,
        ("O", 16) => 15.994_914_619,
        ("O", 17) => 16.999_131_756,
        ("O", 18) => 17.999_159_613,
        ("F", 18) => 18.000_937_33,
        ("F", 19) => 18.998_403_163,
        ("Si", 28) => 27.976_926_535,
        ("Si", 29) => 28.976_494_665,
        ("Si", 30) => 29.973_770_137,
        ("P", 31) => 30.973_761_998,
        ("S", 32) => 31.972_071_174,
        ("S", 33) => 32.971_458_91,
        ("S", 34) => 33.967_867_01,
        ("Cl", 35) => 34.968_852_682,
        ("Cl", 37) => 36.965_902_602,
        ("Br", 79) => 78.918_337_6,
        ("Br", 81) => 80.916_289_7,
        ("I", 127) => 126.904_471_9,
        _ => f64::from(mass_number),
    }
}

// ---------------------------------------------------------------------------
// Numeric sanitization & publication / ELN formatting
// ---------------------------------------------------------------------------

fn sanitize_non_negative(v: f64) -> f64 {
    if v.is_finite() && v > 0.0 { v } else { 0.0 }
}

fn sanitize_positive(v: f64) -> f64 {
    if v.is_finite() && v > 0.0 { v } else { 0.0 }
}

fn sanitize_optional_non_negative(v: f64) -> Option<f64> {
    if v.is_finite() && v >= 0.0 {
        // Normalize -0.0 to 0.0.
        Some(if v == 0.0 { 0.0 } else { v })
    } else {
        None
    }
}

fn sanitize_optional_positive(v: f64) -> Option<f64> {
    if v.is_finite() && v > 0.0 {
        Some(v)
    } else {
        None
    }
}

fn sanitize_purity_pct(v: f64) -> f64 {
    if v.is_finite() && v > 0.0 {
        v.min(100.0)
    } else {
        0.0
    }
}

fn round4(v: f64) -> f64 {
    if v.is_finite() {
        (v * 10_000.0).round() / 10_000.0
    } else {
        0.0
    }
}

fn escape_md_cell(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    for ch in s.chars() {
        match ch {
            '|' => out.push_str("\\|"),
            '\r' | '\n' => out.push(' '),
            _ => out.push(ch),
        }
    }
    out
}

/// Neutralizes spreadsheet formula injection (CWE-1236) in text cells by prefixing a
/// leading single quote `'` whenever the cell (ignoring leading ASCII spaces) begins with
/// `=`, `+`, `-`, `@`, `\t`, or `\r`.
fn neutralize_spreadsheet_formula(s: &str) -> std::borrow::Cow<'_, str> {
    let first = s.trim_start_matches(' ').chars().next();
    if matches!(first, Some('=' | '+' | '-' | '@' | '\t' | '\r')) {
        std::borrow::Cow::Owned(format!("'{s}"))
    } else {
        std::borrow::Cow::Borrowed(s)
    }
}

fn escape_csv_field(s: &str) -> String {
    if s.contains([',', '"', '\n', '\r']) {
        let mut out = String::with_capacity(s.len() + 2);
        out.push('"');
        for ch in s.chars() {
            if ch == '"' {
                out.push('"');
            }
            out.push(ch);
        }
        out.push('"');
        out
    } else {
        s.to_owned()
    }
}

fn sanitize_tsv_field(s: &str) -> String {
    s.chars()
        .map(|c| match c {
            '\t' | '\r' | '\n' => ' ',
            _ => c,
        })
        .collect()
}

fn fmt_opt_f64(v: Option<f64>, decimals: usize) -> String {
    match v {
        Some(x) if x.is_finite() => format!("{x:.decimals$}"),
        _ => String::new(),
    }
}

fn fmt_opt_md(v: Option<f64>, decimals: usize) -> String {
    match v {
        Some(x) if x.is_finite() => format!("{x:.decimals$}"),
        _ => "—".to_owned(),
    }
}

fn format_markdown(rows: &[StoichRowResult], scale_mmol: f64) -> String {
    let mut out = String::new();
    let _ = writeln!(out, "Scale: {scale_mmol:.2} mmol\n");
    out.push_str(
        "| Compound | Role | Formula | MW (g/mol) | Equiv | mmol | Mass (mg) | Volume (µL) | Purity (%) | Yield (%) |\n",
    );
    out.push_str(
        "| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |\n",
    );

    for r in rows {
        let role_label = if r.is_limiting {
            format!("{} (limiting)", r.role.as_str())
        } else {
            r.role.as_str().to_owned()
        };
        let vol = fmt_opt_md(r.volume_ul, 1);
        let yld = match r.yield_pct {
            Some(y) if y.is_finite() => format!("{y:.1}%"),
            _ => "—".to_owned(),
        };
        let _ = writeln!(
            out,
            "| {} | {} | {} | {:.2} | {:.2} | {:.2} | {:.2} | {} | {:.1} | {} |",
            escape_md_cell(&r.name),
            role_label,
            escape_md_cell(&r.formula),
            r.mw,
            r.equivalents,
            r.mmol,
            r.mass_mg,
            vol,
            r.purity_pct,
            yld,
        );
    }

    out
}

fn format_delimited(rows: &[StoichRowResult], sep: char, is_csv: bool) -> String {
    let headers = [
        "Compound",
        "Role",
        "Limiting",
        "Formula",
        "MW (g/mol)",
        "Equiv",
        "mmol",
        "Mass (mg)",
        "Volume (uL)",
        "Purity (%)",
        "Theoretical Mass (mg)",
        "Isolated Mass (mg)",
        "Yield (%)",
    ];

    let mut out = String::new();
    for (idx, h) in headers.iter().enumerate() {
        if idx > 0 {
            out.push(sep);
        }
        out.push_str(h);
    }
    out.push('\n');

    for r in rows {
        let fields = [
            neutralize_spreadsheet_formula(&r.name).into_owned(),
            neutralize_spreadsheet_formula(r.role.as_str()).into_owned(),
            if r.is_limiting { "yes" } else { "no" }.to_owned(),
            neutralize_spreadsheet_formula(&r.formula).into_owned(),
            format!("{:.2}", r.mw),
            format!("{:.2}", r.equivalents),
            format!("{:.3}", r.mmol),
            format!("{:.2}", r.mass_mg),
            fmt_opt_f64(r.volume_ul, 1),
            format!("{:.1}", r.purity_pct),
            fmt_opt_f64(r.theoretical_mass_mg, 2),
            fmt_opt_f64(r.isolated_mass_mg, 2),
            fmt_opt_f64(r.yield_pct, 1),
        ];

        for (idx, f) in fields.iter().enumerate() {
            if idx > 0 {
                out.push(sep);
            }
            if is_csv {
                out.push_str(&escape_csv_field(f));
            } else {
                // Re-neutralize after tab/CR replacement in case a leading `\t`/`\r` was
                // stripped before `=`, `+`, `-`, `@`.
                let cleaned = sanitize_tsv_field(f);
                out.push_str(&neutralize_spreadsheet_formula(&cleaned));
            }
        }
        out.push('\n');
    }

    out
}
