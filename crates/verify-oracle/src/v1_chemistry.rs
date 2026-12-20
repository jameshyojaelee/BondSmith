//! V1 Chemistry Oracle (`chem-rdkit-bridge` vs `tests/oracle/golden/v1_chemistry_oracle.json`).
//!
//! Verifies all 601 molecules across:
//! * Hill molecular formula (exact for carbon-containing natural molecules; isotope/charge normalized)
//! * CIAAW 2021 standard average MW (`<= 1e-4 Da`)
//! * CODATA 2022 / AME2020 monoisotopic exact mass (`<= 1e-6 Da`)
//! * ESI adducts `[M+H]+`, `[M+Na]+`, `[M+NH4]+`, `[M-H]-` (`<= 1e-6 Da`)
//! * IUPAC 2013 CIP stereochemistry (`R`/`S`, `r`/`s`, `E`/`Z`)
//! * Canonical isomeric SMILES & 27-character Standard InChIKey (exact)
//! * Schrodinger CoordGen 2D layout finite non-degenerate coordinates

use std::collections::BTreeMap;
use std::path::Path;

use chem_rdkit_bridge::{ELECTRON_MASS_U, Layout, StereoKind};
use serde_json::Value;

use crate::{OracleError, SuiteReport};

fn f(v: &Value) -> f64 {
    v.as_f64().unwrap_or_else(|| panic!("expected f64: {v}"))
}

/// Strip the exact PubChem-style charge suffix appended by `Composition::hill_formula`
/// (`+`, `-`, `2+`, `4-`, etc.) given the known `net_charge`.
fn strip_pubchem_charge_suffix(formula: &str, net_charge: i32) -> &str {
    match net_charge {
        0 => formula,
        1 => formula.strip_suffix('+').unwrap_or(formula),
        -1 => formula.strip_suffix('-').unwrap_or(formula),
        q if q > 1 => {
            let suffix = format!("{q}+");
            formula.strip_suffix(&suffix).unwrap_or(formula)
        }
        q => {
            let suffix = format!("{}-", -q);
            formula.strip_suffix(&suffix).unwrap_or(formula)
        }
    }
}

/// Run the full V1 Chemistry Oracle across all molecules in `v1_chemistry_oracle.json`.
///
/// # Errors
/// Returns [`OracleError`] on missing oracle file, unavailable `libchem_rdkit`, or assertion failures.
#[allow(clippy::too_many_lines)]
pub fn run_v1_chemistry(oracle_root: &Path) -> Result<SuiteReport, OracleError> {
    let bridge = chem_rdkit_bridge::bridge()?;
    let path = oracle_root.join("golden/v1_chemistry_oracle.json");
    let raw = std::fs::read_to_string(&path).map_err(|e| OracleError::Io { path, source: e })?;
    let root: Value = serde_json::from_str(&raw)?;
    let molecules = root["molecules"]
        .as_array()
        .ok_or_else(|| OracleError::Schema("v1 missing molecules array".into()))?;

    let mut assertions = 0usize;
    let mut failures: Vec<String> = Vec::new();
    let mut max_avg_mw_diff = 0.0_f64;
    let mut max_exact_mass_diff = 0.0_f64;
    let mut max_adduct_diff = 0.0_f64;
    let mut cip_atom_checked = 0usize;
    let mut cip_bond_checked = 0usize;
    let mut coordgen_checked = 0usize;

    for rec in molecules {
        let id = rec["id"].as_str().unwrap_or("?");
        let name = rec["name"].as_str().unwrap_or("?");
        let can_smi = rec["canonical_smiles"].as_str().unwrap_or("");
        let net_charge = rec["net_charge"].as_i64().unwrap_or(0) as i32;

        // Parse canonical SMILES via libchem_rdkit (runs CoordGen 2D + IUPAC 2013 CIP + InChI 1.07)
        let mol = match bridge.from_smiles(can_smi) {
            Ok(m) => m,
            Err(e) => {
                failures.push(format!("{id} ({name}): from_smiles({can_smi}) failed: {e}"));
                continue;
            }
        };
        let props = match mol.properties() {
            Ok(p) => p,
            Err(e) => {
                failures.push(format!("{id} ({name}): properties() failed: {e}"));
                continue;
            }
        };

        // 1. Canonical SMILES exact match
        if props.canonical_smiles != can_smi {
            failures.push(format!(
                "{id} ({name}): canonical_smiles mismatch got={} want={can_smi}",
                props.canonical_smiles
            ));
        }
        assertions += 1;

        // 2. Standard 27-char InChIKey exact match
        let want_ik = rec["inchikey"].as_str().unwrap_or("");
        match props.inchikey.as_deref() {
            Some(ik) if ik == want_ik && ik.len() == 27 => {}
            other => failures.push(format!(
                "{id} ({name}): inchikey mismatch got={other:?} want={want_ik}"
            )),
        }
        assertions += 1;

        // 3. Net charge & Hill formula check
        if props.net_charge != net_charge {
            failures.push(format!(
                "{id} ({name}): net_charge got={} want={net_charge}",
                props.net_charge
            ));
        }
        let want_hill = rec["hill_formula"].as_str().unwrap_or("");
        let want_iso = rec["isotopic_formula"].as_str().unwrap_or("");
        let is_isotopic = want_iso.contains('[');
        if !is_isotopic {
            let got_no_charge = strip_pubchem_charge_suffix(&props.hill_formula, net_charge);
            if got_no_charge != want_hill {
                failures.push(format!(
                    "{id} ({name}): hill_formula got={} (stripped={got_no_charge}) want={want_hill}",
                    props.hill_formula
                ));
            }
        } else {
            // Isotopic species: verify non-empty and isotope token present (`D` or `[...`)
            if !(props.hill_formula.contains('D') || props.hill_formula.contains('[')) {
                failures.push(format!(
                    "{id} ({name}): isotopic hill_formula missing isotope label: {}",
                    props.hill_formula
                ));
            }
        }
        assertions += 2;

        // 4. CIAAW 2021 average MW (<= 1e-4 Da; note Composition::average_mass uses neutral
        //    molar-mass convention while v1 oracle includes -net_charge*m_e)
        let got_avg_charged = props.average_mw - f64::from(net_charge) * ELECTRON_MASS_U;
        let want_avg = f(&rec["avg_mw_ciaaw2021"]);
        let avg_diff = (got_avg_charged - want_avg).abs();
        max_avg_mw_diff = max_avg_mw_diff.max(avg_diff);
        if avg_diff > 1e-4 {
            failures.push(format!(
                "{id} ({name}): avg_mw_ciaaw2021 diff={avg_diff:.6} > 1e-4 (got={got_avg_charged:.6} want={want_avg:.6})"
            ));
        }
        assertions += 1;

        // 5. CODATA 2022 / AME2020 monoisotopic exact mass (<= 1e-6 Da)
        let want_exact = f(&rec["exact_mass_codata2022"]);
        let exact_diff = (props.monoisotopic_mass - want_exact).abs();
        max_exact_mass_diff = max_exact_mass_diff.max(exact_diff);
        if exact_diff > 1e-6 {
            failures.push(format!(
                "{id} ({name}): exact_mass diff={exact_diff:.9} > 1e-6 (got={:.9} want={want_exact:.9})",
                props.monoisotopic_mass
            ));
        }
        assertions += 1;

        // 6. ESI Adducts ([M+H]+, [M+Na]+, [M+NH4]+, [M-H]-) (<= 1e-6 Da)
        if let Some(want_adducts) = rec["esi_adducts"].as_object() {
            if let Some(got_a) = props.adducts {
                for (label, got_val) in [
                    ("[M+H]+", got_a.m_plus_h),
                    ("[M+Na]+", got_a.m_plus_na),
                    ("[M+NH4]+", got_a.m_plus_nh4),
                    ("[M-H]-", got_a.m_minus_h),
                ] {
                    let want_val = f(&want_adducts[label]);
                    let d = (got_val - want_val).abs();
                    max_adduct_diff = max_adduct_diff.max(d);
                    if d > 1e-6 {
                        failures.push(format!(
                            "{id} ({name}): adduct {label} diff={d:.9} > 1e-6 (got={got_val:.9} want={want_val:.9})"
                        ));
                    }
                    assertions += 1;
                }
            } else {
                failures.push(format!("{id} ({name}): missing adducts on neutral molecule"));
            }
        }

        // 7. IUPAC 2013 CIP atom & bond labels (exact match on atom/bond index & label!)
        let got_atom_cip: BTreeMap<u32, String> = props
            .cip
            .iter()
            .filter(|c| c.kind == StereoKind::Atom)
            .map(|c| (c.index, String::from(c.label.clone())))
            .collect();
        let want_atom_cip: BTreeMap<u32, String> = rec["cip_atoms"]
            .as_array()
            .unwrap()
            .iter()
            .map(|a| {
                (
                    a["atom_idx"].as_u64().unwrap() as u32,
                    a["cip"].as_str().unwrap().to_string(),
                )
            })
            .collect();
        if got_atom_cip != want_atom_cip {
            failures.push(format!(
                "{id} ({name}): CIP atom mismatch got={got_atom_cip:?} want={want_atom_cip:?}"
            ));
        }
        cip_atom_checked += want_atom_cip.len();
        assertions += 1 + want_atom_cip.len();

        let got_bond_cip: BTreeMap<u32, String> = props
            .cip
            .iter()
            .filter(|c| c.kind == StereoKind::Bond)
            .map(|c| (c.index, String::from(c.label.clone())))
            .collect();
        let want_bond_cip: BTreeMap<u32, String> = rec["cip_bonds"]
            .as_array()
            .unwrap()
            .iter()
            .map(|b| {
                (
                    b["bond_idx"].as_u64().unwrap() as u32,
                    b["cip"].as_str().unwrap().to_string(),
                )
            })
            .collect();
        if got_bond_cip != want_bond_cip {
            failures.push(format!(
                "{id} ({name}): CIP bond mismatch got={got_bond_cip:?} want={want_bond_cip:?}"
            ));
        }
        cip_bond_checked += want_bond_cip.len();
        assertions += 1 + want_bond_cip.len();

        // 8. CoordGen 2D coordinate validity (finite coordinates, non-zero bond lengths)
        if mol.layout != Layout::Coordgen {
            failures.push(format!("{id} ({name}): expected CoordGen layout"));
        }
        let all_finite = mol.atoms.iter().all(|a| a.x.is_finite() && a.y.is_finite());
        if !all_finite {
            failures.push(format!("{id} ({name}): non-finite 2D coordinates"));
        }
        let mut bad_bond = false;
        for b in &mol.bonds {
            let a1 = &mol.atoms[b.begin as usize];
            let a2 = &mol.atoms[b.end as usize];
            let len = (a2.x - a1.x).hypot(a2.y - a1.y);
            if !len.is_finite() || len < 0.05 {
                bad_bond = true;
                break;
            }
        }
        if bad_bond {
            failures.push(format!("{id} ({name}): degenerate zero-length 2D bond"));
        }
        coordgen_checked += 1;
        assertions += 2;
    }

    let mut metrics = BTreeMap::new();
    metrics.insert("molecules_tested".into(), molecules.len().to_string());
    metrics.insert("coordgen_layouts_verified".into(), coordgen_checked.to_string());
    metrics.insert("cip_atom_labels_verified".into(), cip_atom_checked.to_string());
    metrics.insert("cip_bond_labels_verified".into(), cip_bond_checked.to_string());
    metrics.insert("max_avg_mw_diff_da".into(), format!("{max_avg_mw_diff:.2e}"));
    metrics.insert("max_exact_mass_diff_da".into(), format!("{max_exact_mass_diff:.2e}"));
    metrics.insert("max_adduct_diff_da".into(), format!("{max_adduct_diff:.2e}"));

    Ok(SuiteReport {
        suite: "V1_chemistry_oracle".into(),
        passed: failures.is_empty(),
        assertions,
        failures,
        metrics,
    })
}
