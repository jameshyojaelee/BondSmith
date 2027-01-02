//! Serde adapter DTOs and pure-Rust conversion helpers for BondSmith v0.4.0 IPC commands.
//!
//! Every JSON field name and casing (`snake_case` vs `camelCase`) matches
//! `apps/desktop/src/ipc/client.ts` and the React components byte-for-byte.

use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::f64::consts::PI;
use std::fs;
use std::path::Path;

use chem_model::conformer::{Conformer3D, export_xyz};
use chem_model::naming::{NameLookupHit, NameResolution};
use chem_model::stoich::{StoichRole, StoichRowInput, StoichTable};
use chem_model::templates::ChemTemplate;
use chem_model::{AtomId, BondId, BondOrder, BondStereo, Point2D, SceneAtom, SceneBond, SceneGraph};
use chem_rdkit_bridge::descriptors::{
    DescriptorAtom, DescriptorGraph, PhyschemDescriptors, PkaKind,
};
use chem_rdkit_bridge::isotope::{IsotopeAdduct, IsotopePattern};
use chem_rdkit_bridge::BondKind;
use nmr_dsp::predict::{NmrPredictionReport, PredictAtom, PredictBond, PredictBondOrder, PredictMolecule};
use serde::{Deserialize, Serialize};
use spectra_io::{
    AcquisitionParams, Bruker1D, ByteOrder, Complex64, ParamSet, ProcessedSpectrum,
    ProcessingParams, RawDigests, SampleType, sha256_hex,
};
use uuid::Uuid;

use crate::backend::{CompoundPropertiesDto, SpectraLoadedDto, StudyStateDto};
use crate::bruker_import::BrukerExperimentDto;
use crate::draw_ops;
use crate::multi_spectra_import::{DetectedVendorFormat, ImportedSpectrum1D};

// =============================================================================
// 1. Name / CAS / Templates / Quick Insert
// =============================================================================

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct QuickInsertHitDto {
    pub id: String,
    pub name: String,
    pub smiles: String,
    pub cas: Option<String>,
    pub category: String,
    pub formula: Option<String>,
    pub mw: Option<f64>,
    pub aliases: Vec<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct NameResolutionDto {
    pub name: String,
    pub smiles: String,
    pub cas: Option<String>,
    pub category: Option<String>,
    pub formula: Option<String>,
    pub mw: Option<f64>,
    pub source: Option<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ChemTemplateDto {
    pub id: String,
    pub abbr: String,
    pub name: String,
    pub category: String,
    pub smiles: String,
    pub formula: Option<String>,
    pub description: Option<String>,
}

#[derive(Debug, Clone, Deserialize)]
pub struct QuickInsertPayloadDto {
    #[serde(default)]
    pub smiles: Option<String>,
    #[serde(default)]
    pub name: Option<String>,
    #[serde(default)]
    pub template_id: Option<String>,
    #[serde(default = "default_insert_mode")]
    pub mode: String,
}

fn default_insert_mode() -> String {
    "insert".to_owned()
}

#[derive(Debug, Clone, Serialize)]
pub struct SceneRefreshDto {
    pub ok: bool,
    pub message: String,
    pub atoms: usize,
    pub bonds: usize,
    pub properties: CompoundPropertiesDto,
    pub label: Option<String>,
    pub smiles: Option<String>,
    pub elapsed_ms: Option<f64>,
}

// =============================================================================
// 2. Med-Chem Descriptors & High-Res Isotope Pattern
// =============================================================================

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PkaEstimateDto {
    pub kind: String,
    pub value: f64,
    pub group: String,
    pub atom_id: Option<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct StructuralAlertDto {
    pub id: String,
    pub family: String,
    pub name: String,
    pub description: String,
    pub severity: String,
    pub atom_ids: Vec<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PhyschemDescriptorsDto {
    pub clogp: f64,
    pub tpsa: f64,
    pub hbd: u32,
    pub hba: u32,
    pub rot_bonds: u32,
    pub fsp3: f64,
    pub qed: f64,
    pub mw: f64,
    pub lipinski_violations: u32,
    pub lipinski_pass: bool,
    pub veber_pass: bool,
    pub pka_estimates: Vec<PkaEstimateDto>,
    pub structural_alerts: Vec<StructuralAlertDto>,
    pub iupac_name: Option<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct IsotopePeakDto {
    pub mz: f64,
    pub rel_intensity: f64,
    pub probability: Option<f64>,
    pub nominal_offset: Option<i32>,
    pub label: Option<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct IsotopeEnvelopePointDto {
    pub mz: f64,
    pub intensity: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct IsotopePatternDto {
    pub adduct: String,
    pub formula: Option<String>,
    pub charge: i32,
    pub monoisotopic_mz: f64,
    pub base_peak_mz: f64,
    pub fwhm_da: Option<f64>,
    pub peaks: Vec<IsotopePeakDto>,
    pub envelope: Vec<IsotopeEnvelopePointDto>,
}

// =============================================================================
// 3. Reaction Stoichiometry
// =============================================================================

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct StoichRowInputDto {
    pub id: String,
    pub role: String,
    pub name: String,
    pub formula: String,
    pub mw: f64,
    pub equivalents: f64,
    #[serde(default)]
    pub density_g_ml: Option<f64>,
    #[serde(default)]
    pub molarity_m: Option<f64>,
    #[serde(default)]
    pub concentration_unit: Option<String>,
    #[serde(default)]
    pub is_limiting: bool,
    #[serde(default = "default_purity")]
    pub purity_pct: f64,
    #[serde(default)]
    pub smiles: Option<String>,
    #[serde(default)]
    pub source_component_id: Option<String>,
}

fn default_purity() -> f64 {
    100.0
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct StoichRowResultDto {
    pub id: String,
    pub role: String,
    pub name: String,
    pub formula: String,
    pub mw: f64,
    pub equivalents: f64,
    pub density_g_ml: Option<f64>,
    pub molarity_m: Option<f64>,
    pub concentration_unit: Option<String>,
    pub is_limiting: bool,
    pub purity_pct: f64,
    pub smiles: Option<String>,
    pub source_component_id: Option<String>,
    pub mmol: f64,
    pub mass_mg: f64,
    pub vol_ul: Option<f64>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct StoichTableDto {
    pub scale_mmol: f64,
    pub isolated_mg: Option<f64>,
    pub theoretical_yield_mg: Option<f64>,
    pub yield_pct: Option<f64>,
    pub has_reaction_arrow: bool,
    pub rows: Vec<StoichRowResultDto>,
    pub markdown: Option<String>,
    pub csv: Option<String>,
    pub tsv: Option<String>,
}

// =============================================================================
// 4. 3D Conformer & Chemical Interchange Dialogs
// =============================================================================

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Atom3DDto {
    pub id: String,
    pub element: String,
    pub atomic_number: u8,
    pub x: f64,
    pub y: f64,
    pub z: f64,
    pub formal_charge: i8,
    pub cpk_color_hex: String,
    pub covalent_radius_ang: f64,
    pub vdw_radius_ang: f64,
    pub is_chiral_center: bool,
    pub cip_label: Option<String>,
    pub is_implicit_h: bool,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Bond3DDto {
    pub from_index: usize,
    pub to_index: usize,
    pub order: f64,
    pub is_aromatic: bool,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Conformer3DDto {
    pub atoms: Vec<Atom3DDto>,
    pub bonds: Vec<Bond3DDto>,
    pub heavy_atom_count: usize,
    pub total_atom_count: usize,
    pub energy_kcal_mol: Option<f64>,
    pub method: Option<String>,
    pub xyz_text: Option<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ChemicalExportDialogResult {
    pub ok: bool,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub path: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub cancelled: Option<bool>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub error: Option<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ChemicalCopyTextResult {
    pub ok: bool,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub text: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub error: Option<String>,
}

// =============================================================================
// 5. NMR Shift Prediction, Hungarian Auto-Assign, Multi-Vendor & Overlay Spectra
// =============================================================================

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PredictedShiftDto {
    pub atom_id: String,
    pub atom_label: String,
    pub nucleus: String,
    pub shift_ppm: f64,
    pub uncertainty_ppm: Option<f64>,
    pub h_count: Option<u8>,
    pub multiplicity: Option<String>,
    pub environment: Option<String>,
    pub confidence: Option<f64>,
    pub equivalent_group: Option<u32>,
}

/// Exact camelCase mirror of `PredictedShiftItem` in `AssignWorkbench.tsx`.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct PredictedShiftItemDto {
    pub atom_id: String,
    pub atom_label: String,
    pub shift_ppm: f64,
    pub nucleus: String,
    pub multiplicity: Option<String>,
    pub confidence: Option<f64>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct NmrPredictionReportDto {
    pub proton_shifts: Vec<PredictedShiftDto>,
    pub carbon_shifts: Vec<PredictedShiftDto>,
    pub items: Vec<PredictedShiftItemDto>,
    pub method: Option<String>,
    pub elapsed_ms: Option<f64>,
}

/// Exact camelCase mirror of `AutoAssignSuggestion` in `AssignWorkbench.tsx`.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct AutoAssignSuggestionDto {
    pub atom_id: String,
    #[serde(rename = "atomIds")]
    pub atom_ids: Vec<String>,
    pub atom_label: String,
    pub multiplet_id: String,
    pub predicted_ppm: f64,
    pub experimental_ppm: f64,
    pub delta_ppm: f64,
    pub score: f64,
}

#[derive(Debug, Clone, Serialize)]
pub struct SpectraLoadResultDto {
    #[serde(flatten)]
    pub loaded: SpectraLoadedDto,
    pub vendor: DetectedVendorFormat,
    pub vendor_label: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub experiments: Option<Vec<BrukerExperimentDto>>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub cancelled: Option<bool>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub message: Option<String>,
}

/// Exact camelCase mirror of `SpectraOverlayTrace` in `SpectraCanvas.tsx`.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct SpectraOverlayTraceDto {
    pub id: String,
    pub label: String,
    pub color: String,
    pub visible: bool,
    pub ppm_points: Vec<f64>,
    pub intensities: Vec<f64>,
    pub offset_y: Option<f64>,
}

// =============================================================================
// 6. 1-Click Curated Lab Examples
// =============================================================================

#[derive(Debug, Clone, Serialize)]
pub struct LabExampleLoadResultDto {
    pub id: String,
    pub title: String,
    pub mode: String,
    pub study: StudyStateDto,
    pub spectra: Option<SpectraLoadedDto>,
    pub open_stoichiometry: Option<bool>,
    pub toast_message: String,
}

// =============================================================================
// Adapter Mappers
// =============================================================================

/// Maps Rust curated naming categories to clean UI `QuickInsertCategory` badges.
#[must_use]
pub fn map_quick_insert_category(raw: &str) -> String {
    match raw.trim().to_ascii_lowercase().as_str() {
        "drug" | "drugs" | "pharmaceutical" | "medicine" => "Drug".to_owned(),
        "amino_acid" | "amino acid" | "amino acids" => "Amino Acid".to_owned(),
        "reagent" | "reagents" | "catalyst" | "ligand" | "acid" | "base" => "Reagent".to_owned(),
        "solvent" | "solvents" | "nmr_solvent" => "Solvent".to_owned(),
        "iupac" | "systematic" => "IUPAC".to_owned(),
        "" => "IUPAC".to_owned(),
        other => {
            let mut out = String::new();
            for (idx, word) in other.split(['_', ' ']).filter(|w| !w.is_empty()).enumerate() {
                if idx > 0 {
                    out.push(' ');
                }
                let mut ch = word.chars();
                if let Some(first) = ch.next() {
                    out.extend(first.to_uppercase());
                    out.push_str(ch.as_str());
                }
            }
            if out.is_empty() { "IUPAC".to_owned() } else { out }
        }
    }
}

#[must_use]
pub fn slugify(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    let mut last_dash = false;
    for c in s.chars() {
        if c.is_ascii_alphanumeric() {
            out.push(c.to_ascii_lowercase());
            last_dash = false;
        } else if !last_dash && !out.is_empty() {
            out.push('-');
            last_dash = true;
        }
    }
    out.trim_matches('-').to_owned()
}

#[must_use]
pub fn adapt_name_hit(hit: NameLookupHit) -> QuickInsertHitDto {
    QuickInsertHitDto {
        id: format!("chem-{}", slugify(&hit.canonical_name)),
        name: hit.canonical_name,
        smiles: hit.smiles,
        cas: hit.cas,
        category: map_quick_insert_category(&hit.category),
        formula: None,
        mw: None,
        aliases: hit.aliases,
    }
}

#[must_use]
pub fn adapt_name_resolution(res: NameResolution) -> NameResolutionDto {
    NameResolutionDto {
        name: res.canonical_name,
        smiles: res.smiles,
        cas: res.cas,
        category: Some(
            res.category
                .as_deref()
                .map(map_quick_insert_category)
                .unwrap_or_else(|| "IUPAC".to_owned()),
        ),
        formula: None,
        mw: None,
        source: Some(res.source),
    }
}

/// Maps Rust `chem_model::templates` categories to valid `TemplateCategory` values in
/// `QuickInsertModal.tsx`.
#[must_use]
pub fn map_template_category(raw: &str) -> &'static str {
    match raw.trim().to_ascii_lowercase().as_str() {
        "protecting groups" => "Protecting Groups",
        "catalyst ligands" | "ligands" => "Ligands",
        "bicyclics & rings" => "Bicyclics & Rings",
        "amino acids" => "Amino Acids",
        "nucleobases" => "Nucleobases",
        "sugars" => "Sugars",
        "heterocycles" | "functional scaffolds" => "Heterocycles",
        _ => "Heterocycles",
    }
}

#[must_use]
pub fn adapt_template(t: &ChemTemplate) -> ChemTemplateDto {
    let description = if t.tags.is_empty() {
        None
    } else {
        Some(
            t.tags
                .iter()
                .take(4)
                .copied()
                .collect::<Vec<_>>()
                .join(" · "),
        )
    };
    ChemTemplateDto {
        id: t.id.to_owned(),
        abbr: t.abbrev.to_owned(),
        name: t.name.to_owned(),
        category: map_template_category(t.category).to_owned(),
        smiles: t.smiles.to_owned(),
        formula: (!t.formula_hint.is_empty()).then(|| t.formula_hint.to_owned()),
        description,
    }
}

/// Parses UI ESI adduct strings (`"M+H"`, `"M+Na"`, `"M-H"`, `"M+Cl"`, etc.) into
/// `(IsotopeAdduct, canonical_ui_adduct_str)`.
#[must_use]
pub fn parse_esi_adduct(raw: &str) -> (IsotopeAdduct, &'static str) {
    let norm: String = raw
        .trim()
        .to_ascii_uppercase()
        .chars()
        .filter(|c| !c.is_whitespace() && *c != '[' && *c != ']')
        .collect();
    match norm.as_str() {
        "M+H" | "M+H+" | "M_PLUS_H" => (IsotopeAdduct::MPlusH, "M+H"),
        "M+NA" | "M+NA+" | "M_PLUS_NA" => (IsotopeAdduct::MPlusNa, "M+Na"),
        "M-H" | "M-H-" | "M−H" | "M−H−" | "M_MINUS_H" => (IsotopeAdduct::MMinusH, "M-H"),
        "M+CL" | "M+CL-" | "M_PLUS_CL" => (IsotopeAdduct::MPlusCl, "M+Cl"),
        "M+K" | "M+K+" => (IsotopeAdduct::MPlusK, "M+K"),
        "M+2H" | "M+2H2+" => (IsotopeAdduct::MPlus2H, "M+2H"),
        "M" | "NEUTRAL" => (IsotopeAdduct::Neutral, "M"),
        _ => (IsotopeAdduct::MPlusH, "M+H"),
    }
}

#[must_use]
pub fn adapt_isotope_pattern(
    pat: IsotopePattern,
    ui_adduct: &str,
    eff_resolution: f64,
) -> IsotopePatternDto {
    let fwhm_da = if eff_resolution.is_finite() && eff_resolution > 0.0 && pat.monoisotopic_mz > 0.0
    {
        Some(pat.monoisotopic_mz / eff_resolution)
    } else {
        Some(0.018)
    };
    let peaks = pat
        .peaks
        .into_iter()
        .map(|p| {
            let label = match p.nominal_shift {
                0 => "M".to_owned(),
                n if n > 0 => format!("M+{n}"),
                n => format!("M{n}"),
            };
            IsotopePeakDto {
                mz: p.mz,
                rel_intensity: p.relative_intensity,
                probability: Some(p.probability),
                nominal_offset: Some(p.nominal_shift),
                label: Some(label),
            }
        })
        .collect();
    let envelope = pat
        .profile_mz
        .into_iter()
        .zip(pat.profile_intensity)
        .map(|(mz, intensity)| IsotopeEnvelopePointDto { mz, intensity })
        .collect();

    IsotopePatternDto {
        adduct: ui_adduct.to_owned(),
        formula: (!pat.formula.is_empty()).then_some(pat.formula),
        charge: pat.charge,
        monoisotopic_mz: pat.monoisotopic_mz,
        base_peak_mz: pat.base_peak_mz,
        fwhm_da,
        peaks,
        envelope,
    }
}

#[must_use]
pub fn adapt_descriptors(
    desc: PhyschemDescriptors,
    atom_index_to_id: &[String],
    iupac_name: Option<String>,
) -> PhyschemDescriptorsDto {
    let pka_estimates = desc
        .pka_estimates
        .into_iter()
        .map(|p| PkaEstimateDto {
            kind: match p.kind {
                PkaKind::Acidic => "acidic".to_owned(),
                PkaKind::Basic => "basic".to_owned(),
            },
            value: (p.pka * 100.0).round() / 100.0,
            group: p.group_name,
            atom_id: atom_index_to_id.get(p.atom_index).cloned(),
        })
        .collect();

    let structural_alerts = desc
        .structural_alerts
        .into_iter()
        .enumerate()
        .map(|(i, a)| {
            let severity = match a.severity.trim().to_ascii_lowercase().as_str() {
                "high" | "error" => "error",
                "medium" | "warning" => "warning",
                _ => "info",
            };
            StructuralAlertDto {
                id: format!("alert_{}_{}", i + 1, slugify(&a.name)),
                family: "MedChem".to_owned(),
                name: a.name,
                description: a.description,
                severity: severity.to_owned(),
                atom_ids: Vec::new(),
            }
        })
        .collect();

    PhyschemDescriptorsDto {
        clogp: desc.clogp,
        tpsa: desc.tpsa,
        hbd: desc.hbd,
        hba: desc.hba,
        rot_bonds: desc.rotatable_bonds,
        fsp3: desc.fsp3,
        qed: desc.qed,
        mw: desc.molecular_weight,
        lipinski_violations: desc.lipinski_violations,
        lipinski_pass: desc.lipinski_pass,
        veber_pass: desc.veber_pass,
        pka_estimates,
        structural_alerts,
        iupac_name,
    }
}

/// Maps UI stoichiometry role strings (`"reactant" | "reagent" | "catalyst" | "solvent" | "product"`)
/// into core `chem_model::stoich::StoichRole`.
#[must_use]
pub fn map_ui_stoich_role(raw: &str) -> StoichRole {
    match raw.trim().to_ascii_lowercase().as_str() {
        "reactant" => StoichRole::Reactant,
        "product" => StoichRole::Product,
        _ => StoichRole::Reagent,
    }
}

#[must_use]
pub fn core_stoich_role_str(role: StoichRole) -> &'static str {
    match role {
        StoichRole::Reactant => "reactant",
        StoichRole::Reagent => "reagent",
        StoichRole::Product => "product",
    }
}

/// Builds core `StoichRowInput` records from UI overrides while preserving original UI metadata
/// (role strings like `"catalyst"` / `"solvent"`, `concentration_unit`, `smiles`, `source_component_id`).
#[must_use]
pub fn prepare_stoich_inputs_from_overrides(
    overrides: &[StoichRowInputDto],
) -> Vec<StoichRowInput> {
    overrides
        .iter()
        .map(|row| {
            let unit = row.concentration_unit.as_deref().unwrap_or(
                if row.molarity_m.is_some_and(|m| m.is_finite() && m > 0.0) {
                    "molar"
                } else {
                    "g_ml"
                },
            );
            let (density_g_ml, molarity_m) = if unit == "molar" {
                (None, row.molarity_m)
            } else {
                (row.density_g_ml, None)
            };
            StoichRowInput {
                component_id: row.id.clone(),
                name: row.name.clone(),
                role: map_ui_stoich_role(&row.role),
                formula: row.formula.clone(),
                mw: row.mw,
                equivalents: row.equivalents,
                density_g_ml,
                molarity_m,
                purity_pct: row.purity_pct,
                is_limiting: row.is_limiting,
            }
        })
        .collect()
}

/// Adapts core `StoichTable` into exact UI `StoichTableDto`, echoing original UI role strings
/// (`"catalyst"`, `"solvent"`, etc.) when overrides were supplied.
#[must_use]
pub fn adapt_stoich_table(
    table: StoichTable,
    overrides: Option<&[StoichRowInputDto]>,
    isolated_mg: Option<f64>,
    has_reaction_arrow: bool,
) -> StoichTableDto {
    let mut theoretical_yield_mg: Option<f64> = None;
    let mut yield_pct: Option<f64> = None;

    let rows: Vec<StoichRowResultDto> = table
        .rows
        .into_iter()
        .enumerate()
        .map(|(idx, r)| {
            let orig = overrides.and_then(|o| o.get(idx));
            if r.role == StoichRole::Product && theoretical_yield_mg.is_none() {
                theoretical_yield_mg = r.theoretical_mass_mg.or((r.mass_mg > 0.0).then_some(r.mass_mg));
                yield_pct = r.yield_pct;
            }
            let ui_role = orig
                .map(|o| o.role.clone())
                .unwrap_or_else(|| core_stoich_role_str(r.role).to_owned());
            let unit = orig.and_then(|o| o.concentration_unit.clone()).or_else(|| {
                if r.molarity_m.is_some() {
                    Some("molar".to_owned())
                } else {
                    Some("g_ml".to_owned())
                }
            });
            StoichRowResultDto {
                id: r.component_id.clone(),
                role: ui_role,
                name: r.name,
                formula: r.formula,
                mw: r.mw,
                equivalents: r.equivalents,
                density_g_ml: orig.and_then(|o| o.density_g_ml).or(r.density_g_ml),
                molarity_m: r.molarity_m,
                concentration_unit: unit,
                is_limiting: r.is_limiting,
                purity_pct: r.purity_pct,
                smiles: orig.and_then(|o| o.smiles.clone()),
                source_component_id: orig
                    .and_then(|o| o.source_component_id.clone())
                    .or(Some(r.component_id)),
                mmol: r.mmol,
                mass_mg: r.mass_mg,
                vol_ul: r.volume_ul,
            }
        })
        .collect();

    StoichTableDto {
        scale_mmol: table.scale_mmol,
        isolated_mg,
        theoretical_yield_mg,
        yield_pct,
        has_reaction_arrow,
        rows,
        markdown: Some(table.markdown),
        csv: Some(table.csv),
        tsv: Some(table.tsv),
    }
}

#[must_use]
pub fn adapt_conformer_3d(conf: &Conformer3D, scene: &SceneGraph, title: &str) -> Conformer3DDto {
    let cip_by_id: HashMap<u64, String> = scene
        .atoms
        .iter()
        .filter_map(|a| a.cip.as_ref().map(|c| (a.id.0, c.clone())))
        .collect();

    let atoms = conf
        .atoms
        .iter()
        .map(|a| {
            let id = if a.is_implicit_h {
                format!("h_{}", a.id)
            } else {
                format!("a_{}", a.id)
            };
            let cip_label = if a.is_implicit_h {
                None
            } else {
                cip_by_id.get(&a.id).cloned()
            };
            Atom3DDto {
                id,
                element: a.element.clone(),
                atomic_number: element_atomic_number(&a.element),
                x: a.x,
                y: a.y,
                z: a.z,
                formal_charge: a.formal_charge,
                cpk_color_hex: a.cpk_color_hex.clone(),
                covalent_radius_ang: a.covalent_radius_a,
                vdw_radius_ang: a.vdw_radius_a,
                is_chiral_center: a.is_chiral_center,
                cip_label,
                is_implicit_h: a.is_implicit_h,
            }
        })
        .collect();

    let bonds = conf
        .bonds
        .iter()
        .map(|b| {
            let is_aromatic = b.order == 4;
            let order = if is_aromatic {
                1.5
            } else {
                f64::from(b.order.max(1))
            };
            Bond3DDto {
                from_index: b.begin_idx,
                to_index: b.end_idx,
                order,
                is_aromatic,
            }
        })
        .collect();

    Conformer3DDto {
        atoms,
        bonds,
        heavy_atom_count: conf.heavy_atom_count,
        total_atom_count: conf.atom_count,
        energy_kcal_mol: Some(conf.energy_kcal),
        method: Some("BondSmith UFF-lite".to_owned()),
        xyz_text: Some(export_xyz(conf, title)),
    }
}

#[must_use]
pub fn adapt_nmr_prediction(
    report: &NmrPredictionReport,
    elapsed_ms: f64,
) -> NmrPredictionReportDto {
    let map_shift = |s: &nmr_dsp::predict::PredictedShift, scale: f64| -> PredictedShiftDto {
        let atom_id = format!("a_{}", s.atom_id);
        let short_env = s
            .environment
            .split(['(', ',', ';'])
            .next()
            .map(str::trim)
            .filter(|t| !t.is_empty())
            .unwrap_or(&s.multiplicity_hint);
        let atom_label = format!("{short_env} ({atom_id})");
        let confidence = (1.0 - (s.uncertainty_ppm / scale).min(0.45)).clamp(0.60, 0.98);
        PredictedShiftDto {
            atom_id,
            atom_label,
            nucleus: s.nucleus.clone(),
            shift_ppm: (s.shift_ppm * 100.0).round() / 100.0,
            uncertainty_ppm: Some((s.uncertainty_ppm * 100.0).round() / 100.0),
            h_count: Some(s.h_count),
            multiplicity: Some(s.multiplicity_hint.clone()),
            environment: Some(s.environment.clone()),
            confidence: Some((confidence * 100.0).round() / 100.0),
            equivalent_group: Some(s.equivalent_group),
        }
    };

    let proton_shifts: Vec<PredictedShiftDto> = report
        .proton_shifts
        .iter()
        .map(|s| map_shift(s, 2.0))
        .collect();
    let carbon_shifts: Vec<PredictedShiftDto> = report
        .carbon_shifts
        .iter()
        .map(|s| map_shift(s, 15.0))
        .collect();

    let items: Vec<PredictedShiftItemDto> = proton_shifts
        .iter()
        .chain(carbon_shifts.iter())
        .map(|s| PredictedShiftItemDto {
            atom_id: s.atom_id.clone(),
            atom_label: s.atom_label.clone(),
            shift_ppm: s.shift_ppm,
            nucleus: s.nucleus.clone(),
            multiplicity: s.multiplicity.clone(),
            confidence: s.confidence,
        })
        .collect();

    NmrPredictionReportDto {
        proton_shifts,
        carbon_shifts,
        items,
        method: Some("additive_pretsch_hoese_v1".to_owned()),
        elapsed_ms: Some(elapsed_ms),
    }
}

// =============================================================================
// Graph & Chemistry Helpers (DescriptorGraph, PredictMolecule, SMILES Fallback)
// =============================================================================

#[must_use]
pub fn element_atomic_number(symbol: &str) -> u8 {
    let s = symbol.trim();
    match s {
        "H" | "D" | "T" => 1,
        "He" => 2,
        "Li" => 3,
        "Be" => 4,
        "B" => 5,
        "C" => 6,
        "N" => 7,
        "O" => 8,
        "F" => 9,
        "Ne" => 10,
        "Na" => 11,
        "Mg" => 12,
        "Al" => 13,
        "Si" => 14,
        "P" => 15,
        "S" => 16,
        "Cl" => 17,
        "Ar" => 18,
        "K" => 19,
        "Ca" => 20,
        "Ti" => 22,
        "V" => 23,
        "Cr" => 24,
        "Mn" => 25,
        "Fe" => 26,
        "Co" => 27,
        "Ni" => 28,
        "Cu" => 29,
        "Zn" => 30,
        "Ga" => 31,
        "Ge" => 32,
        "As" => 33,
        "Se" => 34,
        "Br" => 35,
        "Mo" => 42,
        "Ru" => 44,
        "Rh" => 45,
        "Pd" => 46,
        "Ag" => 47,
        "Cd" => 48,
        "Sn" => 50,
        "Sb" => 51,
        "Te" => 52,
        "I" => 53,
        "Cs" => 55,
        "Ba" => 56,
        "W" => 74,
        "Ir" => 77,
        "Pt" => 78,
        "Au" => 79,
        "Hg" => 80,
        "Pb" => 82,
        "Bi" => 83,
        _ => {
            // Case-insensitive retry for lowercase aromatic symbols
            let lower = s.to_ascii_lowercase();
            match lower.as_str() {
                "c" => 6,
                "n" => 7,
                "o" => 8,
                "s" => 16,
                "p" => 15,
                "b" => 5,
                "f" => 9,
                "cl" => 17,
                "br" => 35,
                "i" => 53,
                "h" => 1,
                _ => 0,
            }
        }
    }
}

/// Perceives aromatic 5- and 6-membered Kekulé rings on a `SceneGraph` so pure-Rust
/// `DescriptorGraph` calculations get exact aromatic ring counts, cLogP, TPSA, and QED
/// even when RDKit is not loaded.
fn perceive_aromatic_atoms_and_bonds(scene: &SceneGraph) -> (BTreeSet<AtomId>, BTreeSet<BondId>) {
    let mut arom_atoms = BTreeSet::new();
    let mut arom_bonds = BTreeSet::new();

    for b in &scene.bonds {
        if b.order == BondOrder::Aromatic {
            arom_atoms.insert(b.begin);
            arom_atoms.insert(b.end);
            arom_bonds.insert(b.id);
        }
    }

    const MAX_AROM_ATOMS: usize = 2_000;
    const MAX_DFS_STEPS: usize = 50_000;
    if scene.atoms.len() > MAX_AROM_ATOMS {
        return (arom_atoms, arom_bonds);
    }

    let atom_by_id: HashMap<AtomId, &SceneAtom> = scene.atoms.iter().map(|a| (a.id, a)).collect();
    let mut adj: HashMap<AtomId, Vec<(AtomId, BondId, BondOrder)>> = HashMap::new();
    for b in &scene.bonds {
        if b.begin == b.end {
            continue;
        }
        adj.entry(b.begin).or_default().push((b.end, b.id, b.order));
        adj.entry(b.end).or_default().push((b.begin, b.id, b.order));
    }

    // Detect 6-membered alternating Kekulé aromatic rings (benzene, pyridine, pyrimidine, etc.)
    // and 5-membered conjugated heteroaromatic rings (pyrrole, furan, thiophene, imidazole, oxazole, thiazole).
    let mut all_ids: Vec<AtomId> = scene.atoms.iter().map(|a| a.id).collect();
    all_ids.sort_by_key(|id| id.0);

    let is_arom_elem = |id: AtomId| -> bool {
        atom_by_id.get(&id).is_some_and(|a| {
            matches!(a.element.as_str(), "C" | "N" | "O" | "S" | "Se" | "P" | "B")
        })
    };

    let mut dfs_steps = 0usize;
    for &start in &all_ids {
        if dfs_steps >= MAX_DFS_STEPS {
            break;
        }
        if !is_arom_elem(start) {
            continue;
        }
        // Bounded DFS for simple cycles of length 5 or 6 starting at `start` (canonicalized so start is min id).
        let mut path_atoms: Vec<AtomId> = vec![start];
        let mut path_bonds: Vec<(BondId, BondOrder)> = Vec::new();
        dfs_arom_cycles(
            start,
            start,
            &adj,
            &atom_by_id,
            &mut path_atoms,
            &mut path_bonds,
            &mut arom_atoms,
            &mut arom_bonds,
            &mut dfs_steps,
            MAX_DFS_STEPS,
        );
    }

    (arom_atoms, arom_bonds)
}

#[allow(clippy::too_many_arguments)]
fn dfs_arom_cycles(
    start: AtomId,
    cur: AtomId,
    adj: &HashMap<AtomId, Vec<(AtomId, BondId, BondOrder)>>,
    atom_by_id: &HashMap<AtomId, &SceneAtom>,
    path_atoms: &mut Vec<AtomId>,
    path_bonds: &mut Vec<(BondId, BondOrder)>,
    arom_atoms: &mut BTreeSet<AtomId>,
    arom_bonds: &mut BTreeSet<BondId>,
    dfs_steps: &mut usize,
    max_steps: usize,
) {
    if *dfs_steps >= max_steps {
        return;
    }
    let Some(nbrs) = adj.get(&cur) else {
        return;
    };
    let depth = path_atoms.len();
    for &(next, bid, order) in nbrs {
        if *dfs_steps >= max_steps {
            return;
        }
        *dfs_steps += 1;
        if !matches!(order, BondOrder::Single | BondOrder::Double | BondOrder::Aromatic) {
            continue;
        }
        if next == start && (depth == 5 || depth == 6) {
            path_bonds.push((bid, order));
            if is_kekule_aromatic_ring(path_atoms, path_bonds, atom_by_id, adj) {
                for &aid in path_atoms.iter() {
                    arom_atoms.insert(aid);
                }
                for &(rbid, _) in path_bonds.iter() {
                    arom_bonds.insert(rbid);
                }
            }
            path_bonds.pop();
            continue;
        }
        if depth >= 6 || next.0 <= start.0 || path_atoms.contains(&next) {
            continue;
        }
        let ok_elem = atom_by_id.get(&next).is_some_and(|a| {
            matches!(a.element.as_str(), "C" | "N" | "O" | "S" | "Se" | "P" | "B")
        });
        if !ok_elem {
            continue;
        }
        path_atoms.push(next);
        path_bonds.push((bid, order));
        dfs_arom_cycles(
            start,
            next,
            adj,
            atom_by_id,
            path_atoms,
            path_bonds,
            arom_atoms,
            arom_bonds,
            dfs_steps,
            max_steps,
        );
        path_atoms.pop();
        path_bonds.pop();
    }
}

fn is_kekule_aromatic_ring(
    atoms: &[AtomId],
    bonds: &[(BondId, BondOrder)],
    atom_by_id: &HashMap<AtomId, &SceneAtom>,
    adj: &HashMap<AtomId, Vec<(AtomId, BondId, BondOrder)>>,
) -> bool {
    let n = atoms.len();
    if bonds.len() != n {
        return false;
    }
    let ring_set: BTreeSet<AtomId> = atoms.iter().copied().collect();
    let mut pi_electrons = 0u32;

    for (i, &aid) in atoms.iter().enumerate() {
        let Some(atom) = atom_by_id.get(&aid) else {
            return false;
        };
        let b_prev = bonds[(i + n - 1) % n].1;
        let b_next = bonds[i].1;
        let has_in_ring_double = b_prev == BondOrder::Double || b_next == BondOrder::Double;
        let has_in_ring_arom = b_prev == BondOrder::Aromatic || b_next == BondOrder::Aromatic;
        let has_exo_double_o = adj.get(&aid).is_some_and(|nbrs| {
            nbrs.iter().any(|&(nb, _, ord)| {
                !ring_set.contains(&nb)
                    && ord == BondOrder::Double
                    && atom_by_id
                        .get(&nb)
                        .is_some_and(|na| matches!(na.element.as_str(), "O" | "S" | "N"))
            })
        });

        match atom.element.as_str() {
            "C" => {
                if has_in_ring_double || has_in_ring_arom {
                    pi_electrons += 1;
                } else if has_exo_double_o {
                    // Pyridone / xanthine / coumarin carbonyl carbon contributes 0 pi e-
                } else {
                    return false;
                }
            }
            "N" => {
                if has_in_ring_double || has_in_ring_arom {
                    pi_electrons += 1;
                } else if atom.formal_charge == 0 {
                    pi_electrons += 2;
                } else {
                    return false;
                }
            }
            "O" | "S" | "Se"
                if (!has_in_ring_double && atom.formal_charge == 0) || has_in_ring_arom =>
            {
                pi_electrons += 2;
            }
            _ => return false,
        }
    }

    pi_electrons == 6
}

/// Converts a `SceneGraph` into a `DescriptorGraph` + atom-index-to-id lookup table.
#[must_use]
pub fn scene_to_descriptor_graph(scene: &SceneGraph) -> (DescriptorGraph, Vec<String>) {
    let mut work = scene.clone();
    draw_ops::recompute_implicit_h(&mut work);
    let (arom_atoms, arom_bonds) = perceive_aromatic_atoms_and_bonds(&work);

    let mut graph = DescriptorGraph::new();
    let mut id_to_idx: HashMap<AtomId, usize> = HashMap::new();
    let mut idx_to_id_str: Vec<String> = Vec::with_capacity(work.atoms.len());

    for a in &work.atoms {
        let z = element_atomic_number(&a.element);
        let num_hs = u32::from(a.implicit_h) + u32::from(a.explicit_h);
        let is_arom = arom_atoms.contains(&a.id);
        let idx = graph.add_atom(DescriptorAtom {
            atomic_num: z,
            isotope: a.isotope.unwrap_or(0),
            formal_charge: i32::from(a.formal_charge),
            num_hs,
            aromatic: is_arom,
        });
        id_to_idx.insert(a.id, idx);
        idx_to_id_str.push(a.id.to_string());
    }

    for b in &work.bonds {
        if let (Some(&u), Some(&v)) = (id_to_idx.get(&b.begin), id_to_idx.get(&b.end)) {
            let is_arom = b.order == BondOrder::Aromatic || arom_bonds.contains(&b.id);
            let kind = match b.order {
                BondOrder::Single => BondKind::Single,
                BondOrder::Double => BondKind::Double,
                BondOrder::Triple => BondKind::Triple,
                BondOrder::Quadruple => BondKind::Triple,
                BondOrder::Aromatic => BondKind::Aromatic,
            };
            graph.add_bond(u, v, kind, is_arom);
        }
    }

    (graph, idx_to_id_str)
}

/// Converts a `SceneGraph` into `nmr_dsp::predict::PredictMolecule`.
#[must_use]
pub fn scene_to_predict_molecule(scene: &SceneGraph) -> PredictMolecule {
    let mut work = scene.clone();
    draw_ops::recompute_implicit_h(&mut work);
    let (arom_atoms, arom_bonds) = perceive_aromatic_atoms_and_bonds(&work);

    let atoms = work
        .atoms
        .iter()
        .map(|a| PredictAtom {
            id: a.id.0,
            element: a.element.clone(),
            formal_charge: a.formal_charge,
            implicit_h: a.implicit_h,
            explicit_h_count: a.explicit_h,
            is_aromatic: arom_atoms.contains(&a.id),
        })
        .collect();

    let bonds = work
        .bonds
        .iter()
        .map(|b| PredictBond {
            begin: b.begin.0,
            end: b.end.0,
            order: if b.order == BondOrder::Aromatic || arom_bonds.contains(&b.id) {
                PredictBondOrder::Aromatic
            } else {
                match b.order {
                    BondOrder::Single => PredictBondOrder::Single,
                    BondOrder::Double => PredictBondOrder::Double,
                    BondOrder::Triple | BondOrder::Quadruple => PredictBondOrder::Triple,
                    BondOrder::Aromatic => PredictBondOrder::Aromatic,
                }
            },
        })
        .collect();

    PredictMolecule { atoms, bonds }
}

// =============================================================================
// Pure-Rust SMILES -> 2D SceneGraph Fallback (when RDKit bridge is unavailable)
// =============================================================================

#[derive(Clone)]
struct SmilesAtom {
    element: String,
    formal_charge: i8,
    explicit_h: u8,
    aromatic: bool,
}

#[derive(Clone, Copy)]
struct SmilesBond {
    a: usize,
    b: usize,
    order: BondOrder,
}

/// A drawing of `smiles` made without RDKit, and a note for the user when it leaves something out.
///
/// Uses the pure-Rust 2D layout engine of `chem_model::naming` on all platforms (desktop and WASM)
/// whenever RDKit is unavailable, refusing inputs that cannot be parsed cleanly.
pub fn scene_without_rdkit(
    smiles: &str,
    style_id: &str,
    bond_len_pt: f64,
) -> Result<(SceneGraph, String), String> {
    let drawing = chem_model::naming::scene_from_smiles(smiles, style_id, bond_len_pt)
        .ok_or_else(|| format!("`{}` is not a known name or a readable SMILES", smiles.trim()))?;
    let note = match drawing.omitted_stereo {
        0 => String::new(),
        n => format!(". The configuration of {n} stereocenter(s) or double bond(s) is not shown"),
    };
    Ok((drawing.scene, note))
}

/// Lightweight pure-Rust SMILES parser + deterministic 2D coordinate layout fallback used ONLY
/// when `libchem_rdkit` is unavailable (e.g. offline test environments without the native dylib).
pub fn fallback_scene_from_smiles(
    smiles: &str,
    style_id: &str,
    bond_len_pt: f64,
) -> Result<SceneGraph, String> {
    const MAX_SMILES_BYTES: usize = 8_192;
    const MAX_SMILES_ATOMS: usize = 1_000;

    let bytes = smiles.trim().as_bytes();
    if bytes.is_empty() {
        return Err("SMILES is empty".into());
    }
    if bytes.len() > MAX_SMILES_BYTES {
        return Err(format!(
            "SMILES exceeds maximum length ({} > {MAX_SMILES_BYTES} bytes)",
            bytes.len()
        ));
    }

    let mut atoms: Vec<SmilesAtom> = Vec::new();
    let mut bonds: Vec<SmilesBond> = Vec::new();
    let mut stack: Vec<usize> = Vec::new();
    let mut ring_open: HashMap<u32, (usize, Option<BondOrder>)> = HashMap::new();
    let mut prev: Option<usize> = None;
    let mut pending_order: Option<BondOrder> = None;

    let mut i = 0usize;
    while i < bytes.len() {
        let ch = bytes[i] as char;
        match ch {
            ' ' | '\t' | '\n' | '\r' => {
                break;
            }
            '.' => {
                prev = None;
                pending_order = None;
                i += 1;
            }
            '(' => {
                if let Some(p) = prev {
                    stack.push(p);
                }
                i += 1;
            }
            ')' => {
                prev = stack.pop();
                pending_order = None;
                i += 1;
            }
            '-' => {
                pending_order = Some(BondOrder::Single);
                i += 1;
            }
            '=' => {
                pending_order = Some(BondOrder::Double);
                i += 1;
            }
            '#' => {
                pending_order = Some(BondOrder::Triple);
                i += 1;
            }
            ':' => {
                pending_order = Some(BondOrder::Aromatic);
                i += 1;
            }
            '/' | '\\' => {
                i += 1;
            }
            '0'..='9' | '%' => {
                let ring_num: u32 = if ch == '%' {
                    if i + 2 >= bytes.len() {
                        return Err("truncated %NN ring closure in SMILES".into());
                    }
                    let d1 = (bytes[i + 1] as char).to_digit(10);
                    let d2 = (bytes[i + 2] as char).to_digit(10);
                    i += 3;
                    match (d1, d2) {
                        (Some(a), Some(b)) => a * 10 + b,
                        _ => return Err("invalid %NN ring closure in SMILES".into()),
                    }
                } else {
                    i += 1;
                    ch.to_digit(10).unwrap_or(0)
                };
                let cur = prev.ok_or_else(|| "ring closure with no preceding atom".to_owned())?;
                if let Some((open_idx, open_ord)) = ring_open.remove(&ring_num) {
                    if open_idx != cur {
                        let ord = pending_order
                            .or(open_ord)
                            .unwrap_or_else(|| {
                                if atoms[open_idx].aromatic && atoms[cur].aromatic {
                                    BondOrder::Aromatic
                                } else {
                                    BondOrder::Single
                                }
                            });
                        bonds.push(SmilesBond {
                            a: open_idx,
                            b: cur,
                            order: ord,
                        });
                    }
                } else {
                    ring_open.insert(ring_num, (cur, pending_order));
                }
                pending_order = None;
            }
            '[' => {
                if atoms.len() >= MAX_SMILES_ATOMS {
                    return Err(format!(
                        "SMILES exceeds maximum atom count ({MAX_SMILES_ATOMS})"
                    ));
                }
                let end = bytes[i + 1..]
                    .iter()
                    .position(|&b| b == b']')
                    .map(|p| i + 1 + p)
                    .ok_or_else(|| "unclosed `[` in SMILES".to_owned())?;
                let inner = std::str::from_utf8(&bytes[i + 1..end])
                    .map_err(|_| "invalid UTF-8 in SMILES bracket atom".to_owned())?;
                let parsed = parse_bracket_atom(inner)?;
                let idx = atoms.len();
                atoms.push(parsed);
                if let Some(p) = prev {
                    let ord = pending_order.unwrap_or_else(|| {
                        if atoms[p].aromatic && atoms[idx].aromatic {
                            BondOrder::Aromatic
                        } else {
                            BondOrder::Single
                        }
                    });
                    bonds.push(SmilesBond {
                        a: p,
                        b: idx,
                        order: ord,
                    });
                }
                prev = Some(idx);
                pending_order = None;
                i = end + 1;
            }
            '*' => {
                if atoms.len() >= MAX_SMILES_ATOMS {
                    return Err(format!(
                        "SMILES exceeds maximum atom count ({MAX_SMILES_ATOMS})"
                    ));
                }
                let idx = atoms.len();
                atoms.push(SmilesAtom {
                    element: "*".to_owned(),
                    formal_charge: 0,
                    explicit_h: 0,
                    aromatic: false,
                });
                if let Some(p) = prev {
                    bonds.push(SmilesBond {
                        a: p,
                        b: idx,
                        order: pending_order.unwrap_or(BondOrder::Single),
                    });
                }
                prev = Some(idx);
                pending_order = None;
                i += 1;
            }
            'A'..='Z' | 'a'..='z' => {
                if atoms.len() >= MAX_SMILES_ATOMS {
                    return Err(format!(
                        "SMILES exceeds maximum atom count ({MAX_SMILES_ATOMS})"
                    ));
                }
                let (elem, aromatic, consumed) = if ch.is_ascii_lowercase() {
                    let e = match ch {
                        'c' => "C",
                        'n' => "N",
                        'o' => "O",
                        's' => "S",
                        'p' => "P",
                        'b' => "B",
                        _ => return Err(format!("unsupported aromatic SMILES atom `{ch}`")),
                    };
                    (e.to_owned(), true, 1)
                } else if i + 1 < bytes.len() && matches!(&bytes[i..i + 2], b"Cl" | b"Br") {
                    let elem = if &bytes[i..i + 2] == b"Cl" { "Cl" } else { "Br" };
                    (elem.to_owned(), false, 2)
                } else {
                    (ch.to_string(), false, 1)
                };
                let idx = atoms.len();
                atoms.push(SmilesAtom {
                    element: elem,
                    formal_charge: 0,
                    explicit_h: 0,
                    aromatic,
                });
                if let Some(p) = prev {
                    let ord = pending_order.unwrap_or_else(|| {
                        if atoms[p].aromatic && atoms[idx].aromatic {
                            BondOrder::Aromatic
                        } else {
                            BondOrder::Single
                        }
                    });
                    bonds.push(SmilesBond {
                        a: p,
                        b: idx,
                        order: ord,
                    });
                }
                prev = Some(idx);
                pending_order = None;
                i += consumed;
            }
            other => {
                return Err(format!("unexpected character `{other}` in SMILES"));
            }
        }
    }

    if atoms.is_empty() {
        return Err("SMILES parsed to zero atoms".into());
    }

    // Simple deterministic radial / polygon-aware BFS 2D placement.
    let n = atoms.len();
    let mut adj: Vec<Vec<usize>> = vec![Vec::new(); n];
    for b in &bonds {
        adj[b.a].push(b.b);
        adj[b.b].push(b.a);
    }

    let mut placed: Vec<Option<Point2D>> = vec![None; n];
    let mut incoming_angle: Vec<f64> = vec![0.0; n];
    let mut comp_x_offset = 0.0_f64;

    for start in 0..n {
        if placed[start].is_some() {
            continue;
        }
        placed[start] = Some(Point2D::new(comp_x_offset, 0.0));
        incoming_angle[start] = 0.0;
        let mut queue = std::collections::VecDeque::new();
        queue.push_back(start);

        while let Some(u) = queue.pop_front() {
            let pu = placed[u].unwrap_or_default();
            let base = incoming_angle[u];
            let unplaced: Vec<usize> = adj[u]
                .iter()
                .copied()
                .filter(|&v| placed[v].is_none())
                .collect();
            let deg = unplaced.len();
            for (k, v) in unplaced.into_iter().enumerate() {
                let angle = if u == start {
                    (k as f64) * (2.0 * PI / (deg.max(1) as f64))
                } else {
                    let spread = 2.0 * PI / 3.0; // 120° organic zig-zag
                    let offset = if deg == 1 {
                        if u % 2 == 0 { spread / 2.0 } else { -spread / 2.0 }
                    } else {
                        ((k as f64) - 0.5 * ((deg - 1) as f64)) * spread
                    };
                    base + offset
                };
                placed[v] = Some(Point2D::new(
                    pu.x + bond_len_pt * angle.cos(),
                    pu.y + bond_len_pt * angle.sin(),
                ));
                incoming_angle[v] = angle;
                queue.push_back(v);
            }
        }
        comp_x_offset += bond_len_pt * 4.5;
    }

    // Light spring relaxation (20 iterations) to untangle ring closures and avoid overlaps.
    let mut pts: Vec<Point2D> = placed.into_iter().map(|p| p.unwrap_or_default()).collect();
    for _ in 0..24 {
        let mut forces = vec![Point2D::new(0.0, 0.0); n];
        for b in &bonds {
            let dx = pts[b.b].x - pts[b.a].x;
            let dy = pts[b.b].y - pts[b.a].y;
            let d = dx.hypot(dy).max(1e-3);
            let f = 0.25 * (d - bond_len_pt) / d;
            forces[b.a].x += dx * f;
            forces[b.a].y += dy * f;
            forces[b.b].x -= dx * f;
            forces[b.b].y -= dy * f;
        }
        let min_rep = bond_len_pt * 0.95;
        for a in 0..n {
            for b in (a + 1)..n {
                let dx = pts[b].x - pts[a].x;
                let dy = pts[b].y - pts[a].y;
                let d = dx.hypot(dy).max(1e-2);
                if d < min_rep {
                    let push = 0.2 * (min_rep - d) / d;
                    forces[a].x -= dx * push;
                    forces[a].y -= dy * push;
                    forces[b].x += dx * push;
                    forces[b].y += dy * push;
                }
            }
        }
        for idx in 0..n {
            pts[idx].x += forces[idx].x.clamp(-bond_len_pt * 0.4, bond_len_pt * 0.4);
            pts[idx].y += forces[idx].y.clamp(-bond_len_pt * 0.4, bond_len_pt * 0.4);
        }
    }

    let mut scene = SceneGraph::new(style_id);
    for (idx, sa) in atoms.into_iter().enumerate() {
        let mut atom = SceneAtom::new(AtomId(idx as u64 + 1), &sa.element, pts[idx].x, pts[idx].y);
        atom.formal_charge = sa.formal_charge;
        atom.explicit_h = sa.explicit_h;
        scene.atoms.push(atom);
    }
    for (idx, sb) in bonds.into_iter().enumerate() {
        let mut bond = SceneBond::new(
            BondId(idx as u64 + 1),
            AtomId(sb.a as u64 + 1),
            AtomId(sb.b as u64 + 1),
            sb.order,
        );
        bond.stereo = BondStereo::None;
        scene.bonds.push(bond);
    }
    draw_ops::recompute_implicit_h(&mut scene);
    scene
        .validate()
        .map_err(|e| format!("fallback SMILES scene invalid: {e}"))?;
    Ok(scene)
}

fn parse_bracket_atom(inner: &str) -> Result<SmilesAtom, String> {
    let bytes = inner.as_bytes();
    let mut i = 0usize;
    while i < bytes.len() && bytes[i].is_ascii_digit() {
        i += 1;
    }
    if i >= bytes.len() {
        return Err(format!("missing element in SMILES bracket `[{inner}]`"));
    }
    let first = bytes[i] as char;
    let aromatic = first.is_ascii_lowercase();
    let mut elem = String::new();
    elem.extend(first.to_uppercase());
    i += 1;
    if !aromatic && i < bytes.len() && (bytes[i] as char).is_ascii_lowercase() {
        elem.push(bytes[i] as char);
        i += 1;
    }
    let mut explicit_h = 0u8;
    let mut formal_charge = 0i8;
    while i < bytes.len() {
        let c = bytes[i] as char;
        match c {
            '@' => i += 1,
            'H' => {
                i += 1;
                if i < bytes.len() && bytes[i].is_ascii_digit() {
                    explicit_h = (bytes[i] - b'0').min(4);
                    i += 1;
                } else {
                    explicit_h = 1;
                }
            }
            '+' | '-' => {
                let sign: i8 = if c == '+' { 1 } else { -1 };
                i += 1;
                if i < bytes.len() && bytes[i].is_ascii_digit() {
                    let mag = (bytes[i] - b'0').min(8) as i8;
                    formal_charge = sign * mag;
                    i += 1;
                } else {
                    let mut count = 1i8;
                    while i < bytes.len() && (bytes[i] as char) == c && count < 8 {
                        count += 1;
                        i += 1;
                    }
                    formal_charge = sign * count;
                }
            }
            ':' => break, // atom map number
            _ => i += 1,
        }
    }
    Ok(SmilesAtom {
        element: elem,
        formal_charge,
        explicit_h,
        aromatic,
    })
}

// =============================================================================
// ImportedSpectrum1D -> Bruker1D Adapter & Overlay Trace Builder
// =============================================================================

fn is_uniform_ppm_axis(ppm: &[f64]) -> bool {
    let n = ppm.len();
    if n < 2 {
        return false;
    }
    let mut steps: Vec<f64> = ppm.windows(2).map(|w| (w[0] - w[1]).abs()).collect();
    steps.sort_by(f64::total_cmp);
    let med = steps[steps.len() / 2];
    if !med.is_finite() || med <= 1e-12 {
        return false;
    }
    steps.iter().all(|&d| (d - med).abs() <= 0.01 * med)
}

/// Resamples a non-uniformly spaced 1D spectrum (`##PEAK TABLE`, `##XYPOINTS`, or gapped CSV)
/// onto a monotonically descending uniform ppm grid so `Processed1D::ppm_at(k)` places every
/// signal at its exact chemical shift.
///
/// - Sparse peak tables (`n <= 256` with non-uniform spacing or `n == 1`) are synthesized as
///   narrow Lorentzian sticks on an 8192-point grid.
/// - Dense/continuous non-uniform traces (`n > 256`) are linearly interpolated onto a uniform
///   grid of `n` points.
fn resample_non_uniform_to_uniform(
    ppm_axis: &[f64],
    intensities: &[f64],
    is_c13: bool,
) -> (f64, f64, Vec<f64>) {
    let n = ppm_axis.len().min(intensities.len());
    let mut pairs: Vec<(f64, f64)> = ppm_axis[..n]
        .iter()
        .copied()
        .zip(intensities[..n].iter().copied())
        .filter(|(p, y)| p.is_finite() && y.is_finite())
        .collect();
    // Ensure descending chemical shift order (high ppm -> low ppm).
    if !pairs.windows(2).all(|w| w[0].0 >= w[1].0) {
        pairs.sort_by(|a, b| b.0.total_cmp(&a.0));
    }
    if pairs.is_empty() {
        return (if is_c13 { 200.0 } else { 10.0 }, if is_c13 { 200.0 } else { 10.0 }, vec![0.0; 2]);
    }
    let hi = pairs[0].0;
    let lo = pairs[pairs.len() - 1].0;

    if pairs.len() <= 256 {
        // Sparse peak table -> narrow Lorentzian stick spectrum on uniform grid.
        let raw_span = (hi - lo).abs();
        let pad = (raw_span * 0.05).max(if is_c13 { 5.0 } else { 0.5 });
        let grid_hi = hi + pad;
        let grid_lo = lo - pad;
        let m: usize = 8_192;
        let step = (grid_hi - grid_lo) / ((m - 1) as f64);
        let sw_ppm = (grid_hi - grid_lo) * (m as f64 / (m - 1) as f64);
        let gamma = (if is_c13 { 0.04_f64 } else { 0.005_f64 }).max(step * 2.0);
        let half_win = ((80.0 * gamma) / step).ceil() as isize;
        let mut out = vec![0.0_f64; m];
        for &(pk_ppm, pk_amp) in &pairs {
            let k0 = ((grid_hi - pk_ppm) / step).round() as isize;
            let k_start = (k0 - half_win).max(0) as usize;
            let k_end = (k0 + half_win).min((m - 1) as isize) as usize;
            for (k, dst) in out.iter_mut().enumerate().take(k_end + 1).skip(k_start) {
                let x_ppm = grid_hi - (k as f64) * step;
                let dx = (x_ppm - pk_ppm) / gamma;
                *dst += pk_amp / (1.0 + dx * dx);
            }
        }
        (grid_hi, sw_ppm, out)
    } else {
        // Dense continuous non-uniform trace -> O(M + N) linear interpolation onto uniform grid.
        let m = pairs
            .len()
            .clamp(256, crate::multi_spectra_import::MAX_IMPORT_POINTS);
        let span = (hi - lo).abs().max(1e-3);
        let step = span / ((m - 1) as f64);
        let sw_ppm = span * (m as f64 / (m - 1) as f64);
        let mut out = Vec::with_capacity(m);
        let mut j = 0usize;
        for k in 0..m {
            let target_ppm = hi - (k as f64) * step;
            while j + 1 < pairs.len() && pairs[j + 1].0 >= target_ppm {
                j += 1;
            }
            let y = if j + 1 < pairs.len() {
                let (x0, y0) = pairs[j];
                let (x1, y1) = pairs[j + 1];
                let dx = x0 - x1;
                if dx.abs() > 1e-15 {
                    let t = ((x0 - target_ppm) / dx).clamp(0.0, 1.0);
                    y0 + t * (y1 - y0)
                } else {
                    y0
                }
            } else {
                pairs[j].1
            };
            out.push(y);
        }
        (hi, sw_ppm, out)
    }
}

/// Builds an in-memory [`Bruker1D`] container from any normalized [`ImportedSpectrum1D`]
/// (JCAMP-DX, CSV/TSV, Varian/Agilent, or synthetic reference spectra), supporting both
/// processed-only frequency-domain spectra and raw complex FIDs.
/// Best-effort extraction of `(d1_s, aq_s, ns, pulprog)` from Varian `procpar` or JCAMP headers
/// when `source_path` is readable on disk.
fn extract_vendor_acq_meta(
    vendor: DetectedVendorFormat,
    source_path: &Path,
) -> (Option<f64>, Option<f64>, Option<u32>, Option<String>) {
    use std::io::Read as _;
    match vendor {
        DetectedVendorFormat::VarianAgilent => {
            let procpar = if source_path.is_dir() {
                source_path.join("procpar")
            } else if source_path
                .file_name()
                .and_then(|n| n.to_str())
                .is_some_and(|n| n.eq_ignore_ascii_case("procpar"))
            {
                source_path.to_path_buf()
            } else if let Some(parent) = source_path.parent() {
                parent.join("procpar")
            } else {
                return (None, None, None, None);
            };
            let Ok(file) = std::fs::File::open(&procpar) else {
                return (None, None, None, None);
            };
            let mut buf = Vec::new();
            if file.take(2 * 1024 * 1024).read_to_end(&mut buf).is_err() {
                return (None, None, None, None);
            }
            let text: String = buf.iter().map(|&b| char::from(b)).collect();
            let Ok(params) = spectra_io::varian::parse_procpar(&text) else {
                return (None, None, None, None);
            };
            let d1_s = params
                .raw
                .get("d1")
                .and_then(|v| v.first())
                .and_then(|s| s.trim().parse::<f64>().ok())
                .filter(|v| v.is_finite() && *v >= 0.0);
            let aq_s = params.at.filter(|v| v.is_finite() && *v > 0.0);
            let ns = params
                .raw
                .get("nt")
                .or_else(|| params.raw.get("ct"))
                .and_then(|v| v.first())
                .and_then(|s| s.trim().parse::<f64>().ok())
                .filter(|v| v.is_finite() && *v >= 1.0 && *v <= u32::MAX as f64)
                .map(|v| v.round() as u32);
            let pulprog = (!params.seqfil.trim().is_empty()).then(|| params.seqfil.trim().to_owned());
            (d1_s, aq_s, ns, pulprog)
        }
        DetectedVendorFormat::JcampDx => {
            let Ok(file) = std::fs::File::open(source_path) else {
                return (None, None, None, None);
            };
            let mut buf = Vec::new();
            if file.take(64 * 1024).read_to_end(&mut buf).is_err() {
                return (None, None, None, None);
            }
            let text = String::from_utf8_lossy(&buf);
            let mut d1_s = None;
            let mut aq_s = None;
            let mut ns = None;
            let mut pulprog = None;
            for raw_line in text.lines() {
                let line = raw_line.trim();
                if !line.starts_with("##") {
                    continue;
                }
                let Some((k_raw, v_raw)) = line[2..].split_once('=') else {
                    continue;
                };
                let key = k_raw.trim().to_ascii_uppercase();
                if key == "XYDATA" || key == "PEAK TABLE" || key == "DATA TABLE" || key == "END" {
                    break;
                }
                let val = v_raw.trim().trim_matches(['<', '>']);
                let first_num = val
                    .split_whitespace()
                    .next()
                    .and_then(|tok| tok.parse::<f64>().ok())
                    .filter(|v| v.is_finite());
                match key.as_str() {
                    "$D1" | ".RELAXATION DELAY" | "RELAXATION DELAY" => {
                        if let Some(v) = first_num.filter(|v| *v >= 0.0) {
                            d1_s = Some(v);
                        }
                    }
                    "$AQ" | ".ACQUISITION TIME" | "ACQUISITION TIME" => {
                        if let Some(v) = first_num.filter(|v| *v > 0.0) {
                            aq_s = Some(v);
                        }
                    }
                    "$NS" | ".NUMBER OF SCANS" | "NUMBER OF SCANS" | ".AVERAGES" => {
                        if let Some(v) = first_num.filter(|v| *v >= 1.0 && *v <= u32::MAX as f64) {
                            ns = Some(v.round() as u32);
                        }
                    }
                    "$PULPROG" | ".PULSE SEQUENCE" | ".PULSESEQUENCE" | "PULSE SEQUENCE"
                        if !val.is_empty() =>
                    {
                        pulprog = Some(val.to_owned());
                    }
                    _ => {}
                }
            }
            (d1_s, aq_s, ns, pulprog)
        }
        _ => (None, None, None, None),
    }
}

pub fn imported_spectrum_to_bruker_compat(
    spec: &ImportedSpectrum1D,
    source_path: &Path,
) -> Result<(Bruker1D, bool), String> {
    let nuc = if spec.nucleus.trim().is_empty() {
        "1H"
    } else {
        spec.nucleus.trim()
    };
    let nuc_upper = nuc.to_ascii_uppercase();
    let is_c13 = nuc_upper == "C" || nuc_upper.contains("13C") || nuc_upper.contains("C13");
    let solvent = spec.solvent.as_deref().unwrap_or("").trim();
    let sf_mhz = if spec.spectrometer_mhz.is_finite() && spec.spectrometer_mhz > 0.0 {
        spec.spectrometer_mhz
    } else if is_c13 {
        125.77
    } else {
        500.13
    };
    let (meta_d1_s, meta_aq_s, meta_ns, meta_pulprog) =
        extract_vendor_acq_meta(spec.vendor, source_path);
    let pulprog = spec
        .pulprog
        .as_deref()
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .or(meta_pulprog.as_deref())
        .unwrap_or("zg30");
    let te_kelvin = spec
        .te_kelvin
        .filter(|t| t.is_finite() && *t > 0.0)
        .or(Some(298.15));

    let has_freq = spec.is_frequency_domain
        && !spec.ppm_axis.is_empty()
        && spec.ppm_axis.len() == spec.intensities.len();
    let has_raw_fid = spec
        .raw_fid_re
        .as_ref()
        .is_some_and(|r| !r.is_empty());

    if !has_freq && !has_raw_fid {
        return Err("imported spectrum contains neither frequency-domain data nor a raw FID".into());
    }

    // Preserve raw complex FID whenever available (e.g. Varian `.fid` folders and JCAMP FIDs)
    // so interactive drag-phasing, LB, ZF, baseline correction, and DEPT work natively!
    let use_processed_only = !has_raw_fid;

    let (offset_ppm, sw_ppm, processed_real_opt) = if use_processed_only {
        let n = spec.ppm_axis.len();
        if n >= 2 && is_uniform_ppm_axis(&spec.ppm_axis) {
            let hi = spec.ppm_axis[0].max(spec.ppm_axis[n - 1]);
            let lo = spec.ppm_axis[0].min(spec.ppm_axis[n - 1]);
            let span = (hi - lo).abs().max(1e-3);
            // Scale by N/(N-1) so `Processed1D::ppm_at(N - 1) = offset_ppm - ((N-1)/N)*sw_ppm == lo`.
            let sw = span * (n as f64 / (n - 1) as f64);
            (hi, sw, Some(spec.intensities.clone()))
        } else {
            let (grid_hi, grid_sw, resampled) =
                resample_non_uniform_to_uniform(&spec.ppm_axis, &spec.intensities, is_c13);
            (grid_hi, grid_sw, Some(resampled))
        }
    } else {
        let default_sw_ppm = if is_c13 { 200.0 } else { 12.0 };
        let sw_hz_raw = spec
            .sweep_width_hz
            .filter(|v| v.is_finite() && *v > 0.0)
            .unwrap_or(sf_mhz * default_sw_ppm);
        let sw_p = sw_hz_raw / sf_mhz;
        let default_o1p = if is_c13 { 100.0 } else { 5.0 };
        let center = spec.o1p_ppm.filter(|v| v.is_finite()).unwrap_or(default_o1p);
        (center + 0.5 * sw_p, sw_p, None)
    };
    let sw_hz = sw_ppm * sf_mhz;
    let o1p = offset_ppm - 0.5 * sw_ppm;
    let o1 = o1p * sf_mhz;
    let sfo1 = sf_mhz + o1 / 1e6;

    let td_real = if use_processed_only {
        0usize
    } else {
        spec.raw_fid_re.as_ref().map_or(0, |r| r.len() * 2)
    };
    let resolved_aq_s = meta_aq_s.or_else(|| {
        (!use_processed_only && td_real >= 2 && sw_hz.is_finite() && sw_hz > 0.0)
            .then(|| td_real as f64 / (2.0 * sw_hz))
    });

    let mut extra_params = String::new();
    if let Some(d1) = meta_d1_s {
        extra_params.push_str(&format!("##$D1= {d1:.6}\n"));
    }
    if let Some(aq) = resolved_aq_s {
        extra_params.push_str(&format!("##$AQ= {aq:.6}\n"));
    }
    if let Some(ns_val) = meta_ns {
        extra_params.push_str(&format!("##$NS= {ns_val}\n"));
    }

    let acqus_text = format!(
        "##TITLE= {}\n\
         ##$TD= {}\n\
         ##$DTYPA= 2\n\
         ##$BYTORDA= 0\n\
         ##$NC= 0\n\
         ##$SW= {:.12}\n\
         ##$SW_h= {:.12}\n\
         ##$SFO1= {:.12}\n\
         ##$BF1= {:.12}\n\
         ##$O1= {:.12}\n\
         ##$O1P= {:.12}\n\
         ##$DIGMOD= 0\n\
         ##$AQ_mod= 3\n\
         ##$NUC1= <{}>\n\
         ##$SOLVENT= <{}>\n\
         ##$PULPROG= <{}>\n\
         ##$TE= {:.2}\n\
         {}\
         ##END=\n",
        spec.title.replace(['\r', '\n'], " "),
        td_real.max(2),
        sw_ppm,
        sw_hz,
        sfo1,
        sf_mhz,
        o1,
        o1p,
        nuc,
        solvent,
        pulprog,
        te_kelvin.unwrap_or(298.15),
        extra_params,
    );
    let acqus_raw = ParamSet::parse(&acqus_text);
    let acqus = AcquisitionParams {
        td: td_real,
        dtypa: SampleType::F64,
        bytorda: ByteOrder::Little,
        nc: 0,
        sw_ppm,
        sw_hz,
        sfo1,
        bf1: sf_mhz,
        o1,
        o1p,
        dspfvs: 0,
        decim: 0,
        grpdly: Some(0.0),
        digmod: 0,
        aq_mod: 3,
        nuc1: nuc.to_owned(),
        solvent: solvent.to_owned(),
        pulprog: pulprog.to_owned(),
        te_kelvin,
    };

    let acqus_sha256 = sha256_hex(acqus_text.as_bytes());
    let mut bruker = if use_processed_only {
        let real = processed_real_opt.unwrap_or_else(|| spec.intensities.clone());
        let n = real.len();
        let procs = ProcessingParams {
            si: n,
            dtypp: SampleType::F64,
            bytordp: ByteOrder::Little,
            nc_proc: 0,
            sw_p_hz: sw_hz,
            sf: sf_mhz,
            offset_ppm,
            phc0: 0.0,
            phc1: 0.0,
            lb: 0.0,
            gb: 0.0,
            ssb: 0.0,
            wdw: 0,
            bc_mod: 0,
            pknl: false,
            fcor: 0.5,
        };
        use sha2::{Digest as _, Sha256};
        // Stream ALL samples into SHA-256 (never truncate to 4,096 samples) and bind
        // `fid_acqus_sha256 = sha256(data_bytes || acqus_bytes)` matching `spectra-io`.
        let mut h_data = Sha256::new();
        for &v in &real {
            h_data.update(v.to_le_bytes());
        }
        let mut h_both = h_data.clone();
        h_both.update(acqus_text.as_bytes());
        let data_hex = format!("{:x}", h_data.finalize());
        let combined_hex = format!("{:x}", h_both.finalize());
        let mut b = Bruker1D::from_in_memory(
            source_path.to_path_buf(),
            acqus,
            acqus_raw,
            Vec::new(),
            RawDigests {
                fid_sha256: data_hex,
                acqus_sha256,
                fid_acqus_sha256: combined_hex,
            },
        );
        b.processed = Some(ProcessedSpectrum {
            procs,
            procs_raw: ParamSet::parse(""),
            real_unscaled: real.clone(),
            real,
            imag: None,
        });
        b
    } else {
        let re = spec.raw_fid_re.as_deref().unwrap_or(&[]);
        let im = spec.raw_fid_im.as_deref();
        let fid: Vec<Complex64> = re
            .iter()
            .enumerate()
            .map(|(k, &r)| Complex64::new(r, im.and_then(|v| v.get(k).copied()).unwrap_or(0.0)))
            .collect();
        use sha2::{Digest as _, Sha256};
        let mut h_fid = Sha256::new();
        for z in &fid {
            h_fid.update(z.re.to_le_bytes());
            h_fid.update(z.im.to_le_bytes());
        }
        let mut h_both = h_fid.clone();
        h_both.update(acqus_text.as_bytes());
        let fid_hex = format!("{:x}", h_fid.finalize());
        let combined_hex = format!("{:x}", h_both.finalize());
        Bruker1D::from_in_memory(
            source_path.to_path_buf(),
            acqus,
            acqus_raw,
            fid,
            RawDigests {
                fid_sha256: fid_hex,
                acqus_sha256,
                fid_acqus_sha256: combined_hex,
            },
        )
    };
    bruker.acq_params.d1_s = meta_d1_s;
    bruker.acq_params.aq_s = resolved_aq_s;

    Ok((bruker, use_processed_only))
}

/// An imported spectrum as the files of a Bruker experiment, so that a saved study holds its data and
/// opens it again like any other. Samples are 64-bit floats, so nothing is lost. Empty when it is
/// larger than what a study embeds.
pub(crate) fn imported_raw_files(exp: &Bruker1D) -> BTreeMap<String, Vec<u8>> {
    const MAX_EMBED_BYTES: usize = 32 * 1024 * 1024;
    let clean = |s: &str| s.replace(['\r', '\n', '<', '>'], " ");
    let bytes = |values: &mut dyn Iterator<Item = f64>| -> Vec<u8> {
        values.flat_map(f64::to_le_bytes).collect()
    };
    let a = &exp.acqus;
    let mut acqus = format!(
        "##TITLE= {}\n##$TD= {}\n##$DTYPA= 2\n##$BYTORDA= 0\n##$NC= 0\n##$SW= {}\n##$SW_h= {}\n\
         ##$SFO1= {}\n##$BF1= {}\n##$O1= {}\n##$O1P= {}\n##$DIGMOD= 0\n##$AQ_mod= {}\n\
         ##$NUC1= <{}>\n##$SOLVENT= <{}>\n##$PULPROG= <{}>\n",
        clean(exp.acqus_raw.get_str("TITLE").unwrap_or("")),
        a.td.max(2),
        a.sw_ppm,
        a.sw_hz,
        a.sfo1,
        a.bf1,
        a.o1,
        a.o1p,
        a.aq_mod,
        clean(&a.nuc1),
        clean(&a.solvent),
        clean(&a.pulprog),
    );
    let more = [
        ("TE", a.te_kelvin),
        ("D1", exp.acq_params.d1_s),
        ("AQ", exp.acq_params.aq_s),
        ("NS", exp.acqus_raw.get_f64("NS")),
    ];
    for (key, value) in more {
        if let Some(v) = value.filter(|v| v.is_finite()) {
            acqus.push_str(&format!("##${key}= {v}\n"));
        }
    }
    acqus.push_str("##END=\n");

    let mut files = BTreeMap::new();
    files.insert("acqus".to_owned(), acqus.into_bytes());
    if !exp.fid.is_empty() {
        let fid = bytes(&mut exp.fid.iter().flat_map(|z| [z.re, z.im]));
        files.insert("fid".to_owned(), fid);
    } else if let Some(p) = &exp.processed {
        let procs = format!(
            "##TITLE= procs\n##$SI= {}\n##$DTYPP= 2\n##$BYTORDP= 0\n##$NC_proc= 0\n##$SW_p= {}\n\
             ##$SF= {}\n##$OFFSET= {}\n##END=\n",
            p.real.len(),
            p.procs.sw_p_hz,
            p.procs.sf,
            p.procs.offset_ppm,
        );
        files.insert("pdata/1/procs".to_owned(), procs.into_bytes());
        files.insert("pdata/1/1r".to_owned(), bytes(&mut p.real.iter().copied()));
    }
    if files.values().map(Vec::len).sum::<usize>() > MAX_EMBED_BYTES {
        files.clear();
    }
    files
}

/// Converts a loaded `ImportedSpectrum1D` into a peak-preserving, normalized `SpectraOverlayTraceDto`.
pub fn imported_spectrum_to_overlay_trace(
    spec: &ImportedSpectrum1D,
    color: &str,
) -> Result<SpectraOverlayTraceDto, String> {
    if !spec.is_frequency_domain || spec.ppm_axis.is_empty() || spec.intensities.is_empty() {
        return Err("overlay spectrum must contain frequency-domain data".into());
    }
    let n = spec.ppm_axis.len().min(spec.intensities.len());
    const MAX_OVERLAY_POINTS: usize = 2048;

    let (ppm_points, raw_y): (Vec<f64>, Vec<f64>) = if n <= MAX_OVERLAY_POINTS {
        (spec.ppm_axis[..n].to_vec(), spec.intensities[..n].to_vec())
    } else {
        // Peak-preserving min/max bucket decimation (2 points per bin = <= 2048 pts).
        let bins = MAX_OVERLAY_POINTS / 2;
        let mut out_x = Vec::with_capacity(bins * 2);
        let mut out_y = Vec::with_capacity(bins * 2);
        for b in 0..bins {
            let start = (b * n) / bins;
            let end = (((b + 1) * n) / bins).max(start + 1).min(n);
            let mut min_idx = start;
            let mut max_idx = start;
            for k in start..end {
                if spec.intensities[k] < spec.intensities[min_idx] {
                    min_idx = k;
                }
                if spec.intensities[k] > spec.intensities[max_idx] {
                    max_idx = k;
                }
            }
            let (first, second) = if min_idx <= max_idx {
                (min_idx, max_idx)
            } else {
                (max_idx, min_idx)
            };
            out_x.push(spec.ppm_axis[first]);
            out_y.push(spec.intensities[first]);
            if second != first {
                out_x.push(spec.ppm_axis[second]);
                out_y.push(spec.intensities[second]);
            }
        }
        (out_x, out_y)
    };

    let max_abs = raw_y
        .iter()
        .map(|v| v.abs())
        .fold(0.0_f64, f64::max)
        .max(1e-12);
    let intensities: Vec<f64> = raw_y.into_iter().map(|v| v / max_abs).collect();

    let label = if spec.nucleus.trim().is_empty() {
        spec.title.clone()
    } else {
        format!("{} ({})", spec.title, spec.nucleus.trim())
    };

    Ok(SpectraOverlayTraceDto {
        id: format!("overlay_{}", Uuid::now_v7().simple()),
        label,
        color: color.to_owned(),
        visible: true,
        ppm_points,
        intensities,
        offset_y: Some(0.0),
    })
}

pub fn is_macos_system_dir_symlink(anc: &Path) -> bool {
    #[cfg(target_os = "macos")]
    {
        if anc == Path::new("/tmp") {
            return fs::canonicalize(anc).ok().as_deref() == Some(Path::new("/private/tmp"));
        }
        if anc == Path::new("/var") {
            return fs::canonicalize(anc).ok().as_deref() == Some(Path::new("/private/var"));
        }
        false
    }
    #[cfg(not(target_os = "macos"))]
    {
        let _ = anc;
        false
    }
}

/// Symlink-safe atomic file write: strictly refuses to overwrite through a leaf target symlink
/// (before and after temp-file write) or through a user symlinked parent directory (while
/// canonicalizing existing parent directories so legitimate macOS `/tmp` and `/var` paths work),
/// writes to a fresh sibling temp file using `create_new(true)`, and atomically renames into place.
pub fn symlink_safe_atomic_write(path: &Path, bytes: &[u8]) -> Result<(), String> {
    if let Ok(meta) = fs::symlink_metadata(path)
        && meta.file_type().is_symlink()
    {
        return Err(format!(
            "refusing to write through symbolic link `{}`",
            path.display()
        ));
    }

    let file_name = path
        .file_name()
        .ok_or_else(|| format!("invalid file path `{}`", path.display()))?;

    let canon_parent = if let Some(parent) = path.parent()
        && !parent.as_os_str().is_empty()
    {
        for anc in parent.ancestors() {
            if anc.as_os_str().is_empty() || anc == Path::new("/") {
                break;
            }
            if let Ok(pmeta) = fs::symlink_metadata(anc)
                && pmeta.file_type().is_symlink()
                && !is_macos_system_dir_symlink(anc)
            {
                return Err(format!(
                    "refusing to write into symbolic link directory `{}`",
                    anc.display()
                ));
            }
        }
        fs::create_dir_all(parent)
            .map_err(|e| format!("create parent dir {}: {e}", parent.display()))?;
        fs::canonicalize(parent)
            .map_err(|e| format!("canonicalize parent dir {}: {e}", parent.display()))?
    } else {
        fs::canonicalize(".")
            .map_err(|e| format!("canonicalize current dir: {e}"))?
    };

    let target = canon_parent.join(file_name);
    if let Ok(meta) = fs::symlink_metadata(&target)
        && meta.file_type().is_symlink()
    {
        return Err(format!(
            "refusing to write through symbolic link `{}`",
            path.display()
        ));
    }

    let tmp_name = format!(
        ".{}.{}.bondsmith-tmp",
        file_name.to_string_lossy(),
        Uuid::now_v7()
    );
    let tmp = canon_parent.join(tmp_name);

    use std::io::Write as _;
    let mut open_opts = fs::OpenOptions::new();
    open_opts.write(true).create_new(true);
    #[cfg(unix)]
    {
        use std::os::unix::fs::OpenOptionsExt as _;
        open_opts.mode(0o600);
    }
    let write_res = open_opts
        .open(&tmp)
        .and_then(|mut f| f.write_all(bytes).and_then(|()| f.sync_all()));
    if let Err(e) = write_res {
        let _ = fs::remove_file(&tmp);
        return Err(format!("write {}: {e}", tmp.display()));
    }

    if fs::symlink_metadata(&target)
        .ok()
        .is_some_and(|m| m.file_type().is_symlink())
        || fs::symlink_metadata(path)
            .ok()
            .is_some_and(|m| m.file_type().is_symlink())
    {
        let _ = fs::remove_file(&tmp);
        return Err(format!(
            "refusing to replace symbolic link `{}`",
            path.display()
        ));
    }

    if let Err(e) = fs::rename(&tmp, &target) {
        let _ = fs::remove_file(&tmp);
        return Err(format!("finalize {}: {e}", path.display()));
    }
    Ok(())
}

/// Checks if a SMILES string is a real structure rather than a UI placeholder (`"—"`, `"N/A"`, etc.)
/// and rejects control characters / SDF record delimiters (`$$$$`).
#[must_use]
pub fn clean_live_smiles(raw: &str) -> Option<&str> {
    let s = raw.trim();
    if s.is_empty()
        || s == "—"
        || s.starts_with("N/A")
        || s.starts_with("RDKit")
        || s.starts_with("pending")
        || s.chars().any(char::is_control)
        || s.contains("$$$$")
    {
        None
    } else {
        Some(s)
    }
}

/// Curated starter hits returned by `chem_search_names` when the query is blank so the
/// Quick Insert modal opens with high-value organic/med-chem entries immediately.
pub const DEFAULT_QUICK_SEARCH_QUERIES: [&str; 10] = [
    "aspirin",
    "ibuprofen",
    "caffeine",
    "4-bromoanisole",
    "phenylboronic acid",
    "acetaminophen",
    "phenylacetaldehyde",
    "paclitaxel",
    "L-alanine",
    "tetrahydrofuran",
];

/// OSI v2 default Okabe–Ito colorblind-safe categorical overlay palette (matching `App.tsx`).
pub const OVERLAY_TRACE_PALETTE: [&str; 8] = [
    "#E69F00",
    "#56B4E9",
    "#009E73",
    "#0072B2",
    "#D55E00",
    "#CC79A7",
    "#F0E442",
    "#000000",
];

/// Computes Hill formula and CIAAW average MW from a `SceneGraph` (helper for SDF export properties).
#[must_use]
pub fn scene_sdf_properties(scene: &SceneGraph, smiles: Option<&str>, inchikey: Option<&str>) -> Vec<(String, String)> {
    let summary = chem_model::stoich::calculate_scene_formula(scene);
    let mut props = Vec::new();
    if !summary.formula.is_empty() {
        props.push(("FORMULA".to_owned(), summary.formula));
    }
    if summary.average_mw > 0.0 && summary.average_mw.is_finite() {
        props.push(("MW".to_owned(), format!("{:.4}", summary.average_mw)));
    }
    if let Some(s) = smiles.and_then(clean_live_smiles) {
        props.push(("SMILES".to_owned(), s.to_owned()));
    }
    if let Some(ik) = inchikey.map(str::trim).filter(|k| k.len() == 27) {
        props.push(("INCHIKEY".to_owned(), ik.to_owned()));
    }
    props
}

#[cfg(test)]
mod provenance_hash_tests {
    use super::*;

    #[test]
    fn imported_spectrum_hashes_all_samples_beyond_4096_and_binds_acqus() {
        let mut intensities = vec![0.0_f64; 8192];
        let ppm_axis: Vec<f64> = (0..8192)
            .map(|i| 12.0 - 12.0 * (i as f64) / 8191.0)
            .collect();
        let make_spec = |mhz: f64, vals: Vec<f64>| ImportedSpectrum1D {
            title: "Spectrum Provenance Test".to_owned(),
            vendor: crate::multi_spectra_import::DetectedVendorFormat::JcampDx,
            source_label: "test.jdx".to_owned(),
            nucleus: "1H".to_owned(),
            spectrometer_mhz: mhz,
            solvent: Some("CDCl3".to_owned()),
            pulprog: Some("zg30".to_owned()),
            te_kelvin: Some(298.15),
            is_frequency_domain: true,
            ppm_axis: ppm_axis.clone(),
            intensities: vals,
            raw_fid_re: None,
            raw_fid_im: None,
            sweep_width_hz: None,
            o1p_ppm: None,
        };

        let s1 = make_spec(500.13, intensities.clone());
        intensities[6000] = 42.5;
        let s2 = make_spec(500.13, intensities.clone());
        let s3 = make_spec(600.13, intensities);

        let (b1, _) = imported_spectrum_to_bruker_compat(&s1, Path::new("s1.jdx")).unwrap();
        let (b2, _) = imported_spectrum_to_bruker_compat(&s2, Path::new("s2.jdx")).unwrap();
        let (b3, _) = imported_spectrum_to_bruker_compat(&s3, Path::new("s3.jdx")).unwrap();

        assert_ne!(
            b1.digests.fid_sha256, b2.digests.fid_sha256,
            "mutating sample #6000 (past 4096) must change fid_sha256"
        );
        assert_ne!(
            b1.digests.fid_acqus_sha256, b2.digests.fid_acqus_sha256,
            "mutating sample #6000 must change fid_acqus_sha256"
        );
        assert_eq!(
            b2.digests.fid_sha256, b3.digests.fid_sha256,
            "same intensity array must keep same fid_sha256"
        );
        assert_ne!(
            b2.digests.fid_acqus_sha256, b3.digests.fid_acqus_sha256,
            "changing spectrometer_mhz must change combined fid_acqus_sha256"
        );
    }

    #[test]
    fn clean_live_smiles_rejects_newlines_and_sdf_delimiters() {
        assert_eq!(clean_live_smiles("CCO"), Some("CCO"));
        assert_eq!(clean_live_smiles("CCO\n> <EVIL>\n"), None);
        assert_eq!(clean_live_smiles("CCO$$$$"), None);
    }
}
