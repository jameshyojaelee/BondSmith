//! Semantic Study, Structure (`SceneGraph`), and `DspRecipe` Diff Engine.
//!
//! Compares two `.chem`/`.chemz` [`Study`] documents (or two `(SceneGraph, DspRecipe)` snapshots),
//! surfacing added/removed/changed atoms, bonds, and stereocenters (with explicit highlighting of
//! flipped wedges `SolidWedge <-> HashedWedge`), compound label renumberings, `DspRecipe` deltas
//! (`Δph0`, `Δph1`, `Δlb_hz`, moved integral bounds), and `raw_sha256` FID changes in both
//! canonical structured JSON and human-readable Markdown.

use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;

use chem_model::{
    ApodizationFunction, AtomId, BondId, BondOrder, BondStereo, Compound, DspRecipe,
    MultipletRecord, SceneAtom, SceneBond, SceneGraph, SpectrumRecord, Study,
    to_canonical_json_string,
};
use serde::{Deserialize, Serialize};

const FLOAT_EPS: f64 = 1e-6;

/// Summary of an atom field modification between two [`SceneGraph`] snapshots.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct AtomChange {
    pub atom_id: String,
    pub element_before: String,
    pub element_after: String,
    pub changed_fields: Vec<String>,
}

/// Summary of a bond modification between two [`SceneGraph`] snapshots.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct BondChange {
    pub bond_id: String,
    pub begin_before: String,
    pub end_before: String,
    pub begin_after: String,
    pub end_after: String,
    pub order_before: BondOrder,
    pub order_after: BondOrder,
    pub stereo_before: BondStereo,
    pub stereo_after: BondStereo,
    pub changed_fields: Vec<String>,
}

/// High-salience stereochemical difference (flipped wedge, changed CIP label, or reversed wedge).
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct StereocenterDelta {
    /// Target identifier (`"b_10"` for a wedge bond or `"a_2"` for a CIP atom label).
    pub target_id: String,
    /// `true` when a bond wedge explicitly inverted (`SolidWedge <-> HashedWedge`) or reversed endpoints.
    pub is_wedge_flip: bool,
    pub before: String,
    pub after: String,
    pub summary: String,
}

/// Semantic chemical structure diff between two [`SceneGraph`] snapshots.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct SceneDiff {
    pub added_atoms: Vec<String>,
    pub removed_atoms: Vec<String>,
    pub changed_atoms: Vec<AtomChange>,
    pub added_bonds: Vec<String>,
    pub removed_bonds: Vec<String>,
    pub changed_bonds: Vec<BondChange>,
    pub stereocenter_changes: Vec<StereocenterDelta>,
}

impl SceneDiff {
    /// Returns `true` when no semantic atom, bond, or stereocenter differences were detected.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.added_atoms.is_empty()
            && self.removed_atoms.is_empty()
            && self.changed_atoms.is_empty()
            && self.added_bonds.is_empty()
            && self.removed_bonds.is_empty()
            && self.changed_bonds.is_empty()
            && self.stereocenter_changes.is_empty()
    }
}

/// Difference in a single `DspRecipe` processing pipeline.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct DspRecipeDiff {
    pub delta_ph0_deg: f64,
    pub delta_ph1_deg: f64,
    pub delta_pivot_ppm: f64,
    pub ph0_before: f64,
    pub ph0_after: f64,
    pub ph1_before: f64,
    pub ph1_after: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub delta_lb_hz: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub apodization_before: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub apodization_after: Option<String>,
    pub zero_fill_changed: bool,
    pub digital_filter_changed: bool,
    pub baseline_changed: bool,
    pub auto_reference_changed: bool,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub delta_manual_ppm: Option<f64>,
}

impl DspRecipeDiff {
    /// Returns `true` when no recipe parameters changed above floating-point epsilon.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.delta_ph0_deg.abs() <= FLOAT_EPS
            && self.delta_ph1_deg.abs() <= FLOAT_EPS
            && self.delta_pivot_ppm.abs() <= FLOAT_EPS
            && self.delta_lb_hz.is_none_or(|d| d.abs() <= FLOAT_EPS)
            && self.apodization_before.is_none()
            && !self.zero_fill_changed
            && !self.digital_filter_changed
            && !self.baseline_changed
            && !self.auto_reference_changed
            && self.delta_manual_ppm.is_none_or(|d| d.abs() <= FLOAT_EPS)
    }
}

/// Difference in a 1D NMR multiplet / integral region.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct IntegralBoundDelta {
    pub multiplet_id: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub label: Option<String>,
    pub ppm_high_before: f64,
    pub ppm_high_after: f64,
    pub ppm_low_before: f64,
    pub ppm_low_after: f64,
    pub delta_ppm_high: f64,
    pub delta_ppm_low: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub delta_n_h: Option<f64>,
    pub multiplicity_changed: bool,
}

/// Semantic diff for a single spectrum record within a compound.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct SpectrumDiff {
    pub spectrum_id: String,
    pub nucleus: String,
    pub raw_fid_changed: bool,
    pub raw_sha256_before: String,
    pub raw_sha256_after: String,
    pub recipe_diff: DspRecipeDiff,
    pub added_multiplets: Vec<String>,
    pub removed_multiplets: Vec<String>,
    pub moved_integrals: Vec<IntegralBoundDelta>,
}

impl SpectrumDiff {
    /// Returns `true` when raw FID, recipe, and multiplets are identical.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        !self.raw_fid_changed
            && self.recipe_diff.is_empty()
            && self.added_multiplets.is_empty()
            && self.removed_multiplets.is_empty()
            && self.moved_integrals.is_empty()
    }
}

/// Display-label renumbering of an immutable symbolic `compound_id`.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct CompoundRenumbering {
    pub compound_id: String,
    pub old_label: String,
    pub new_label: String,
}

/// Semantic diff for a single compound present in both studies.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct CompoundDiff {
    pub compound_id: String,
    pub label_before: String,
    pub label_after: String,
    pub scene_diff: SceneDiff,
    pub added_spectra: Vec<String>,
    pub removed_spectra: Vec<String>,
    pub spectrum_diffs: Vec<SpectrumDiff>,
}

impl CompoundDiff {
    /// Returns `true` when the compound has no label, structure, or spectrum changes.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.label_before == self.label_after
            && self.scene_diff.is_empty()
            && self.added_spectra.is_empty()
            && self.removed_spectra.is_empty()
            && self.spectrum_diffs.is_empty()
    }
}

/// Complete semantic diff between two BondSmith [`Study`] documents.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct StudyDiffReport {
    pub title_before: String,
    pub title_after: String,
    pub has_changes: bool,
    pub has_flipped_wedges: bool,
    pub has_raw_fid_changes: bool,
    pub renumbered_compounds: Vec<CompoundRenumbering>,
    pub added_compounds: Vec<String>,
    pub removed_compounds: Vec<String>,
    pub compound_diffs: Vec<CompoundDiff>,
}

impl StudyDiffReport {
    /// Serializes this diff report to canonical, key-sorted pretty JSON.
    pub fn to_canonical_json(&self) -> Result<String, serde_json::Error> {
        to_canonical_json_string(self)
    }

    /// Formats this diff report as clean, reviewer-ready Markdown.
    #[must_use]
    pub fn to_markdown(&self) -> String {
        let mut out = String::new();
        let _ = writeln!(
            out,
            "# BondSmith Study Diff: `{}` -> `{}`",
            self.title_before, self.title_after
        );
        let _ = writeln!(out);
        if !self.has_changes {
            let _ = writeln!(out, "No semantic differences detected.");
            return out;
        }
        if self.has_flipped_wedges {
            let _ = writeln!(
                out,
                "> **WARNING — FLIPPED STEREOCENTER WEDGE DETECTED**: Review stereochemistry changes below carefully."
            );
            let _ = writeln!(out);
        }
        if self.has_raw_fid_changes {
            let _ = writeln!(
                out,
                "> **PROVENANCE NOTICE**: One or more raw spectrometer FID `raw_sha256` digests changed."
            );
            let _ = writeln!(out);
        }

        if !self.renumbered_compounds.is_empty() {
            let _ = writeln!(out, "## Compound Label Renumberings");
            for r in &self.renumbered_compounds {
                let _ = writeln!(
                    out,
                    "- `{}`: **{}** -> **{}**",
                    r.compound_id, r.old_label, r.new_label
                );
            }
            let _ = writeln!(out);
        }

        if !self.added_compounds.is_empty() || !self.removed_compounds.is_empty() {
            let _ = writeln!(out, "## Added / Removed Compounds");
            for cid in &self.added_compounds {
                let _ = writeln!(out, "- Added compound `{cid}`");
            }
            for cid in &self.removed_compounds {
                let _ = writeln!(out, "- Removed compound `{cid}`");
            }
            let _ = writeln!(out);
        }

        for cd in &self.compound_diffs {
            let _ = writeln!(
                out,
                "## Compound `{}` (`{}` -> `{}`)",
                cd.compound_id, cd.label_before, cd.label_after
            );
            write_scene_diff_markdown(&mut out, &cd.scene_diff);
            for sid in &cd.added_spectra {
                let _ = writeln!(out, "- Added spectrum `{sid}`");
            }
            for sid in &cd.removed_spectra {
                let _ = writeln!(out, "- Removed spectrum `{sid}`");
            }
            for sd in &cd.spectrum_diffs {
                let _ = writeln!(out, "### Spectrum `{}` ({})", sd.spectrum_id, sd.nucleus);
                if sd.raw_fid_changed {
                    let _ = writeln!(
                        out,
                        "- **raw_sha256 CHANGED**: `{}` -> `{}`",
                        sd.raw_sha256_before, sd.raw_sha256_after
                    );
                }
                write_recipe_diff_markdown(&mut out, &sd.recipe_diff);
                for mid in &sd.added_multiplets {
                    let _ = writeln!(out, "- Added multiplet/integral `{mid}`");
                }
                for mid in &sd.removed_multiplets {
                    let _ = writeln!(out, "- Removed multiplet/integral `{mid}`");
                }
                for mv in &sd.moved_integrals {
                    let lbl = mv.label.as_deref().unwrap_or(&mv.multiplet_id);
                    let _ = writeln!(
                        out,
                        "- Moved integral `{lbl}`: [{:.3}..{:.3}] -> [{:.3}..{:.3}] ppm (Δhigh={:+.4}, Δlow={:+.4})",
                        mv.ppm_high_before,
                        mv.ppm_low_before,
                        mv.ppm_high_after,
                        mv.ppm_low_after,
                        mv.delta_ppm_high,
                        mv.delta_ppm_low
                    );
                }
            }
            let _ = writeln!(out);
        }
        out
    }
}

/// Snapshot diff comparing a single `(SceneGraph, DspRecipe)` pair against another.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct SnapshotDiffReport {
    pub has_changes: bool,
    pub has_flipped_wedges: bool,
    pub scene_diff: SceneDiff,
    pub recipe_diff: DspRecipeDiff,
}

impl SnapshotDiffReport {
    /// Serializes this snapshot diff to canonical JSON.
    pub fn to_canonical_json(&self) -> Result<String, serde_json::Error> {
        to_canonical_json_string(self)
    }

    /// Formats this snapshot diff as readable Markdown.
    #[must_use]
    pub fn to_markdown(&self) -> String {
        let mut out = String::new();
        let _ = writeln!(out, "# BondSmith Snapshot Diff");
        let _ = writeln!(out);
        if !self.has_changes {
            let _ = writeln!(out, "No semantic differences detected.");
            return out;
        }
        if self.has_flipped_wedges {
            let _ = writeln!(out, "> **WARNING — FLIPPED STEREOCENTER WEDGE DETECTED**");
            let _ = writeln!(out);
        }
        write_scene_diff_markdown(&mut out, &self.scene_diff);
        write_recipe_diff_markdown(&mut out, &self.recipe_diff);
        out
    }
}

/// Computes the complete semantic diff between two [`Study`] documents.
#[must_use]
pub fn diff_studies(study_a: &Study, study_b: &Study) -> StudyDiffReport {
    let mut renumbered_compounds = Vec::new();
    let mut all_ids: BTreeSet<String> = BTreeSet::new();
    all_ids.extend(study_a.compounds.keys().cloned());
    all_ids.extend(study_b.compounds.keys().cloned());
    all_ids.extend(study_a.manifest.compound_labels.keys().cloned());
    all_ids.extend(study_b.manifest.compound_labels.keys().cloned());

    let mut added_compounds = Vec::new();
    let mut removed_compounds = Vec::new();
    let mut compound_diffs = Vec::new();

    for cid in all_ids {
        let lbl_a = study_a
            .manifest
            .compound_labels
            .get(&cid)
            .or_else(|| study_a.compounds.get(&cid).map(|c| &c.meta.display_label));
        let lbl_b = study_b
            .manifest
            .compound_labels
            .get(&cid)
            .or_else(|| study_b.compounds.get(&cid).map(|c| &c.meta.display_label));

        if let (Some(la), Some(lb)) = (lbl_a, lbl_b)
            && la != lb
        {
            renumbered_compounds.push(CompoundRenumbering {
                compound_id: cid.clone(),
                old_label: la.clone(),
                new_label: lb.clone(),
            });
        }

        match (study_a.compounds.get(&cid), study_b.compounds.get(&cid)) {
            (None, Some(_)) => added_compounds.push(cid),
            (Some(_), None) => removed_compounds.push(cid),
            (Some(ca), Some(cb)) => {
                let cd = diff_compounds(ca, cb);
                if !cd.is_empty() {
                    compound_diffs.push(cd);
                }
            }
            (None, None) => {}
        }
    }

    let has_flipped_wedges = compound_diffs.iter().any(|cd| {
        cd.scene_diff
            .stereocenter_changes
            .iter()
            .any(|s| s.is_wedge_flip)
    });
    let has_raw_fid_changes = compound_diffs
        .iter()
        .any(|cd| cd.spectrum_diffs.iter().any(|sd| sd.raw_fid_changed));
    let has_changes = study_a.manifest.title != study_b.manifest.title
        || !renumbered_compounds.is_empty()
        || !added_compounds.is_empty()
        || !removed_compounds.is_empty()
        || !compound_diffs.is_empty();

    StudyDiffReport {
        title_before: study_a.manifest.title.clone(),
        title_after: study_b.manifest.title.clone(),
        has_changes,
        has_flipped_wedges,
        has_raw_fid_changes,
        renumbered_compounds,
        added_compounds,
        removed_compounds,
        compound_diffs,
    }
}

/// Computes the semantic diff between two `(SceneGraph, DspRecipe)` snapshots.
#[must_use]
pub fn diff_snapshots(
    scene_a: &SceneGraph,
    recipe_a: &DspRecipe,
    scene_b: &SceneGraph,
    recipe_b: &DspRecipe,
) -> SnapshotDiffReport {
    let scene_diff = diff_scenes(scene_a, scene_b);
    let recipe_diff = diff_dsp_recipes(recipe_a, recipe_b);
    let has_flipped_wedges = scene_diff
        .stereocenter_changes
        .iter()
        .any(|s| s.is_wedge_flip);
    let has_changes = !scene_diff.is_empty() || !recipe_diff.is_empty();
    SnapshotDiffReport {
        has_changes,
        has_flipped_wedges,
        scene_diff,
        recipe_diff,
    }
}

/// Computes atom, bond, and stereocenter diffs between two [`SceneGraph`] structures.
#[must_use]
pub fn diff_scenes(scene_a: &SceneGraph, scene_b: &SceneGraph) -> SceneDiff {
    let mut diff = SceneDiff::default();

    let atoms_a: BTreeMap<AtomId, &SceneAtom> = scene_a.atoms.iter().map(|a| (a.id, a)).collect();
    let atoms_b: BTreeMap<AtomId, &SceneAtom> = scene_b.atoms.iter().map(|a| (a.id, a)).collect();

    for (&id, &a) in &atoms_a {
        match atoms_b.get(&id) {
            None => diff.removed_atoms.push(id.to_string()),
            Some(&b) => {
                let mut changed = Vec::new();
                if a.element != b.element {
                    changed.push("element".to_owned());
                }
                if a.isotope != b.isotope {
                    changed.push("isotope".to_owned());
                }
                if a.formal_charge != b.formal_charge {
                    changed.push("formal_charge".to_owned());
                }
                if a.explicit_h != b.explicit_h || a.implicit_h != b.implicit_h {
                    changed.push("hydrogens".to_owned());
                }
                if a.label_override != b.label_override {
                    changed.push("label_override".to_owned());
                }
                if a.atom_number != b.atom_number {
                    changed.push("atom_number".to_owned());
                }
                if a.cip != b.cip {
                    changed.push("cip".to_owned());
                    diff.stereocenter_changes.push(StereocenterDelta {
                        target_id: id.to_string(),
                        is_wedge_flip: false,
                        before: a.cip.clone().unwrap_or_else(|| "none".to_owned()),
                        after: b.cip.clone().unwrap_or_else(|| "none".to_owned()),
                        summary: format!(
                            "Atom {} ({}) stereodescriptor changed: {} -> {}",
                            id,
                            b.element,
                            a.cip.as_deref().unwrap_or("none"),
                            b.cip.as_deref().unwrap_or("none"),
                        ),
                    });
                }
                if (a.position.x - b.position.x).abs() > 1e-3
                    || (a.position.y - b.position.y).abs() > 1e-3
                {
                    changed.push("position".to_owned());
                }
                if !changed.is_empty() {
                    diff.changed_atoms.push(AtomChange {
                        atom_id: id.to_string(),
                        element_before: a.element.clone(),
                        element_after: b.element.clone(),
                        changed_fields: changed,
                    });
                }
            }
        }
    }
    for &id in atoms_b.keys() {
        if !atoms_a.contains_key(&id) {
            diff.added_atoms.push(id.to_string());
        }
    }

    let bonds_a: BTreeMap<BondId, &SceneBond> = scene_a.bonds.iter().map(|b| (b.id, b)).collect();
    let bonds_b: BTreeMap<BondId, &SceneBond> = scene_b.bonds.iter().map(|b| (b.id, b)).collect();

    for (&id, &a) in &bonds_a {
        match bonds_b.get(&id) {
            None => diff.removed_bonds.push(id.to_string()),
            Some(&b) => {
                let mut changed = Vec::new();
                let reversed_endpoints = a.begin == b.end && a.end == b.begin;
                if a.begin != b.begin || a.end != b.end {
                    changed.push(if reversed_endpoints {
                        "endpoints_reversed".to_owned()
                    } else {
                        "endpoints".to_owned()
                    });
                }
                if a.order != b.order {
                    changed.push("order".to_owned());
                }
                if a.stereo != b.stereo {
                    changed.push("stereo".to_owned());
                }
                if a.cip != b.cip {
                    changed.push("cip".to_owned());
                }

                let wedge_inverted = matches!(
                    (a.stereo, b.stereo),
                    (BondStereo::SolidWedge, BondStereo::HashedWedge)
                        | (BondStereo::HashedWedge, BondStereo::SolidWedge)
                );
                let wedge_reversed = reversed_endpoints
                    && matches!(a.stereo, BondStereo::SolidWedge | BondStereo::HashedWedge)
                    && matches!(b.stereo, BondStereo::SolidWedge | BondStereo::HashedWedge);
                let any_stereo_change = a.stereo != b.stereo || wedge_reversed || a.cip != b.cip;

                if any_stereo_change {
                    let is_wedge_flip = wedge_inverted || wedge_reversed;
                    let summary = if wedge_inverted {
                        format!(
                            "FLIPPED WEDGE on bond {} ({} -> {}): {:?} -> {:?}",
                            id, b.begin, b.end, a.stereo, b.stereo
                        )
                    } else if wedge_reversed {
                        format!(
                            "REVERSED WEDGE DIRECTION on bond {}: ({} -> {}) -> ({} -> {})",
                            id, a.begin, a.end, b.begin, b.end
                        )
                    } else {
                        format!(
                            "Bond {} stereo/CIP changed: {:?}/{:?} -> {:?}/{:?}",
                            id, a.stereo, a.cip, b.stereo, b.cip
                        )
                    };
                    diff.stereocenter_changes.push(StereocenterDelta {
                        target_id: id.to_string(),
                        is_wedge_flip,
                        before: format!("{:?}", a.stereo),
                        after: format!("{:?}", b.stereo),
                        summary,
                    });
                }

                if !changed.is_empty() {
                    diff.changed_bonds.push(BondChange {
                        bond_id: id.to_string(),
                        begin_before: a.begin.to_string(),
                        end_before: a.end.to_string(),
                        begin_after: b.begin.to_string(),
                        end_after: b.end.to_string(),
                        order_before: a.order,
                        order_after: b.order,
                        stereo_before: a.stereo,
                        stereo_after: b.stereo,
                        changed_fields: changed,
                    });
                }
            }
        }
    }
    for &id in bonds_b.keys() {
        if !bonds_a.contains_key(&id) {
            diff.added_bonds.push(id.to_string());
        }
    }

    diff
}

/// Computes parameter deltas (`Δph0`, `Δph1`, `Δlb_hz`, baseline, referencing) between two [`DspRecipe`]s.
#[must_use]
pub fn diff_dsp_recipes(a: &DspRecipe, b: &DspRecipe) -> DspRecipeDiff {
    let delta_ph0_deg = b.phase.ph0_deg - a.phase.ph0_deg;
    let delta_ph1_deg = b.phase.ph1_deg - a.phase.ph1_deg;
    let delta_pivot_ppm = b.phase.pivot_ppm - a.phase.pivot_ppm;

    let lb_a = apodization_lb_hz(a.apodization);
    let lb_b = apodization_lb_hz(b.apodization);
    let delta_lb_hz = match (lb_a, lb_b) {
        (Some(x), Some(y)) if (y - x).abs() > FLOAT_EPS => Some(y - x),
        (None, Some(y)) => Some(y),
        (Some(x), None) => Some(-x),
        _ => None,
    };

    let (apod_before, apod_after) = if a.apodization != b.apodization {
        (
            Some(format!("{:?}", a.apodization)),
            Some(format!("{:?}", b.apodization)),
        )
    } else {
        (None, None)
    };

    let delta_manual_ppm = match (a.manual_delta_ppm, b.manual_delta_ppm) {
        (Some(x), Some(y)) if (y - x).abs() > FLOAT_EPS => Some(y - x),
        (None, Some(y)) if y.abs() > FLOAT_EPS => Some(y),
        (Some(x), None) if x.abs() > FLOAT_EPS => Some(-x),
        _ => None,
    };

    DspRecipeDiff {
        delta_ph0_deg,
        delta_ph1_deg,
        delta_pivot_ppm,
        ph0_before: a.phase.ph0_deg,
        ph0_after: b.phase.ph0_deg,
        ph1_before: a.phase.ph1_deg,
        ph1_after: b.phase.ph1_deg,
        delta_lb_hz,
        apodization_before: apod_before,
        apodization_after: apod_after,
        zero_fill_changed: a.zero_fill_factor != b.zero_fill_factor
            || a.zero_fill_size != b.zero_fill_size,
        digital_filter_changed: a.digital_filter != b.digital_filter,
        baseline_changed: a.baseline != b.baseline,
        auto_reference_changed: a.auto_reference != b.auto_reference
            || a.solvent_ref != b.solvent_ref,
        delta_manual_ppm,
    }
}

fn apodization_lb_hz(apod: ApodizationFunction) -> Option<f64> {
    match apod {
        ApodizationFunction::Exponential { lb_hz }
        | ApodizationFunction::Gaussian { lb_hz, .. }
        | ApodizationFunction::Traf { lb_hz } => Some(lb_hz),
        ApodizationFunction::None
        | ApodizationFunction::SineBell { .. }
        | ApodizationFunction::SquaredSineBell { .. } => None,
    }
}

fn diff_compounds(ca: &Compound, cb: &Compound) -> CompoundDiff {
    let scene_diff = diff_scenes(&ca.structure, &cb.structure);
    let mut added_spectra = Vec::new();
    let mut removed_spectra = Vec::new();
    let mut spectrum_diffs = Vec::new();

    let mut all_sids: BTreeSet<String> = BTreeSet::new();
    all_sids.extend(ca.spectra.keys().cloned());
    all_sids.extend(cb.spectra.keys().cloned());

    for sid in all_sids {
        match (ca.spectra.get(&sid), cb.spectra.get(&sid)) {
            (None, Some(_)) => added_spectra.push(sid),
            (Some(_), None) => removed_spectra.push(sid),
            (Some(sa), Some(sb)) => {
                let sd = diff_spectrum_records(sa, sb);
                if !sd.is_empty() {
                    spectrum_diffs.push(sd);
                }
            }
            (None, None) => {}
        }
    }

    CompoundDiff {
        compound_id: ca.meta.id.clone(),
        label_before: ca.meta.display_label.clone(),
        label_after: cb.meta.display_label.clone(),
        scene_diff,
        added_spectra,
        removed_spectra,
        spectrum_diffs,
    }
}

fn diff_spectrum_records(sa: &SpectrumRecord, sb: &SpectrumRecord) -> SpectrumDiff {
    let sha_a = sa.meta.raw_sha256.trim().to_ascii_lowercase();
    let sha_b = sb.meta.raw_sha256.trim().to_ascii_lowercase();
    let raw_fid_changed = sha_a != sha_b;
    let recipe_diff = diff_dsp_recipes(&sa.recipe, &sb.recipe);

    let map_a: BTreeMap<String, &MultipletRecord> = sa
        .multiplets
        .iter()
        .map(|m| (m.id.to_string(), m))
        .collect();
    let map_b: BTreeMap<String, &MultipletRecord> = sb
        .multiplets
        .iter()
        .map(|m| (m.id.to_string(), m))
        .collect();

    let mut added_multiplets = Vec::new();
    let mut removed_multiplets = Vec::new();
    let mut moved_integrals = Vec::new();

    for (id, &ma) in &map_a {
        match map_b.get(id) {
            None => removed_multiplets.push(id.clone()),
            Some(&mb) => {
                let d_high = mb.ppm_high - ma.ppm_high;
                let d_low = mb.ppm_low - ma.ppm_low;
                let d_nh = match (ma.n_h, mb.n_h) {
                    (Some(x), Some(y)) if (y - x).abs() > FLOAT_EPS => Some(y - x),
                    (None, Some(y)) => Some(y),
                    (Some(x), None) => Some(-x),
                    _ => None,
                };
                let mult_changed = ma.multiplicity != mb.multiplicity;
                if d_high.abs() > FLOAT_EPS
                    || d_low.abs() > FLOAT_EPS
                    || d_nh.is_some()
                    || mult_changed
                {
                    moved_integrals.push(IntegralBoundDelta {
                        multiplet_id: id.clone(),
                        label: mb.label.clone().or_else(|| ma.label.clone()),
                        ppm_high_before: ma.ppm_high,
                        ppm_high_after: mb.ppm_high,
                        ppm_low_before: ma.ppm_low,
                        ppm_low_after: mb.ppm_low,
                        delta_ppm_high: d_high,
                        delta_ppm_low: d_low,
                        delta_n_h: d_nh,
                        multiplicity_changed: mult_changed,
                    });
                }
            }
        }
    }
    for id in map_b.keys() {
        if !map_a.contains_key(id) {
            added_multiplets.push(id.clone());
        }
    }

    SpectrumDiff {
        spectrum_id: sa.meta.id.clone(),
        nucleus: sb.meta.nucleus.clone(),
        raw_fid_changed,
        raw_sha256_before: sha_a,
        raw_sha256_after: sha_b,
        recipe_diff,
        added_multiplets,
        removed_multiplets,
        moved_integrals,
    }
}

fn write_scene_diff_markdown(out: &mut String, sd: &SceneDiff) {
    if sd.is_empty() {
        return;
    }
    for sc in &sd.stereocenter_changes {
        let prefix = if sc.is_wedge_flip {
            "**[FLIPPED WEDGE]**"
        } else {
            "**[STEREO]**"
        };
        let _ = writeln!(out, "- {prefix} {}", sc.summary);
    }
    if !sd.added_atoms.is_empty() {
        let _ = writeln!(out, "- Added atoms: {}", sd.added_atoms.join(", "));
    }
    if !sd.removed_atoms.is_empty() {
        let _ = writeln!(out, "- Removed atoms: {}", sd.removed_atoms.join(", "));
    }
    for ac in &sd.changed_atoms {
        let _ = writeln!(
            out,
            "- Changed atom `{}` ({} -> {}): {}",
            ac.atom_id,
            ac.element_before,
            ac.element_after,
            ac.changed_fields.join(", ")
        );
    }
    if !sd.added_bonds.is_empty() {
        let _ = writeln!(out, "- Added bonds: {}", sd.added_bonds.join(", "));
    }
    if !sd.removed_bonds.is_empty() {
        let _ = writeln!(out, "- Removed bonds: {}", sd.removed_bonds.join(", "));
    }
    for bc in &sd.changed_bonds {
        let _ = writeln!(
            out,
            "- Changed bond `{}` ({} -> {}): {}",
            bc.bond_id,
            bc.begin_after,
            bc.end_after,
            bc.changed_fields.join(", ")
        );
    }
}

fn write_recipe_diff_markdown(out: &mut String, rd: &DspRecipeDiff) {
    if rd.is_empty() {
        return;
    }
    if rd.delta_ph0_deg.abs() > FLOAT_EPS {
        let _ = writeln!(
            out,
            "- `Δph0`: {:+.2}° ({:.2}° -> {:.2}°)",
            rd.delta_ph0_deg, rd.ph0_before, rd.ph0_after
        );
    }
    if rd.delta_ph1_deg.abs() > FLOAT_EPS {
        let _ = writeln!(
            out,
            "- `Δph1`: {:+.2}° ({:.2}° -> {:.2}°)",
            rd.delta_ph1_deg, rd.ph1_before, rd.ph1_after
        );
    }
    if let Some(dlb) = rd.delta_lb_hz
        && dlb.abs() > FLOAT_EPS
    {
        let _ = writeln!(out, "- `Δlb_hz`: {dlb:+.3} Hz");
    }
    if let (Some(a), Some(b)) = (&rd.apodization_before, &rd.apodization_after) {
        let _ = writeln!(out, "- Apodization: `{a}` -> `{b}`");
    }
    if rd.zero_fill_changed {
        let _ = writeln!(out, "- Zero-fill parameters changed");
    }
    if rd.digital_filter_changed {
        let _ = writeln!(out, "- Digital filter mode changed");
    }
    if rd.baseline_changed {
        let _ = writeln!(out, "- Baseline correction parameters changed");
    }
    if rd.auto_reference_changed {
        let _ = writeln!(out, "- Solvent / auto-referencing parameters changed");
    }
    if let Some(dm) = rd.delta_manual_ppm {
        let _ = writeln!(out, "- Manual shift delta: {dm:+.4} ppm");
    }
}
