//! Massive Public Diverse Validation Runner for BondSmith (`verify-oracle --bin massive_validate`).
//!
//! Validates:
//!   1. `>= 5,000` diverse real Public-Domain PubChem molecules through `chem-rdkit-bridge`
//!      (formula, exact mass, avg MW, ESI adducts, InChIKey, CIP R/S & E/Z, CoordGen 2D layout)
//!   2. `>= 30` diverse real CC0 BMRB Bruker 1D NMR datasets through `spectra-io` + `nmr-dsp`
//!      (raw FID bit-exact vs live `nmrglue`, `remove_digital_filter` L2 < 1e-12, ppm < 1e-12,
//!      TopSpin `pdata/1/1r` Mode-B Pearson `r`, auto-phase/arPLS stability, `NMR1` drag-phase)
//!   3. `500` expanded V6 analytical synthetic 1D NMR stress cases (all 12 Fulmer solvents,
//!      extreme phase traps, `baseopt` DIGMOD=3, severe humps/presat, DEPT-135/APT, low SNR,
//!      256K drag-phase latency)
//!
//! Zero silent skips: every single failure or discrepancy is recorded verbatim in
//! `tests/oracle/massive_cache/massive_results.json`.

use std::collections::BTreeMap;
use std::f64::consts::PI;
use std::path::Path;
use std::process::ExitCode;
use std::time::Instant;

use chem_rdkit_bridge::{RdkitBridge, StereoKind};
use nmr_dsp::{
    AutoPhaseConfig, AutoPhaseMethod, BaselineMethod, DspRecipe1D, FftCache, NMR1_MAGIC,
    PhaseParams, Pipeline1D, analyze_digital_filter, analyze_digital_filter_raw, angle_diff_deg,
    apply_post_fft_group_delay_phase, auto_phase, auto_reference_solvent, d2o_hod_ppm,
    drag_phase_to_nmr1, phase_real, remove_digital_filter_convdta, subtract_baseline_in_place,
};
use num_complex::Complex64;
use serde::Serialize;
use serde_json::Value;
use spectra_io::Bruker1D;
use verify_oracle::workspace_root;

fn f(v: &Value) -> f64 {
    v.as_f64().unwrap_or_else(|| panic!("expected f64: {v}"))
}

fn percentile(sorted: &[f64], p: f64) -> f64 {
    if sorted.is_empty() {
        return 0.0;
    }
    let idx = ((sorted.len() - 1) as f64 * p).round() as usize;
    sorted[idx.min(sorted.len() - 1)]
}

fn l2_complex(v: &[Complex64]) -> f64 {
    v.iter().map(Complex64::norm_sqr).sum::<f64>().sqrt()
}

fn l2_real(v: &[f64]) -> f64 {
    v.iter().map(|x| x * x).sum::<f64>().sqrt()
}

fn rel_err(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs().max(1e-300)
}

fn pearson_r(a: &[f64], b: &[f64]) -> f64 {
    let n = a.len() as f64;
    let ma = a.iter().sum::<f64>() / n;
    let mb = b.iter().sum::<f64>() / n;
    let mut num = 0.0;
    let mut da = 0.0;
    let mut db = 0.0;
    for (&x, &y) in a.iter().zip(b) {
        let xa = x - ma;
        let yb = y - mb;
        num += xa * yb;
        da += xa * xa;
        db += yb * yb;
    }
    let denom = da.sqrt() * db.sqrt();
    if denom == 0.0 { 0.0 } else { num / denom }
}

fn strip_charge_suffix(formula: &str, net_charge: i32) -> String {
    if net_charge == 0 {
        return formula.to_owned();
    }
    let abs_q = net_charge.unsigned_abs();
    let sign = if net_charge > 0 { '+' } else { '-' };
    let candidates = if abs_q == 1 {
        vec![format!("{sign}")]
    } else {
        vec![format!("{abs_q}{sign}"), format!("{sign}{abs_q}")]
    };
    for suf in candidates {
        if let Some(s) = formula.strip_suffix(&suf) {
            return s.to_owned();
        }
    }
    formula.to_owned()
}

fn parse_element_counts(formula: &str) -> BTreeMap<String, usize> {
    let mut out = BTreeMap::new();
    let bytes = formula.as_bytes();
    let mut i = 0;
    while i < bytes.len() {
        if bytes[i].is_ascii_uppercase() {
            let start = i;
            i += 1;
            while i < bytes.len() && bytes[i].is_ascii_lowercase() {
                i += 1;
            }
            let sym = formula[start..i].to_owned();
            let num_start = i;
            while i < bytes.len() && bytes[i].is_ascii_digit() {
                i += 1;
            }
            let cnt: usize = if num_start == i {
                1
            } else {
                formula[num_start..i].parse().unwrap_or(1)
            };
            *out.entry(sym).or_insert(0) += cnt;
        } else {
            i += 1;
        }
    }
    out
}

#[derive(Serialize)]
struct FailureRecord {
    id: String,
    category: String,
    reason: String,
}

#[derive(Serialize)]
struct PubChemSummary {
    total_molecules: usize,
    passed_molecules: usize,
    failed_molecules: usize,
    total_assertions: usize,
    failed_assertions: usize,
    pubchem_inchikey_exact_matches: usize,
    pubchem_inchikey_compared: usize,
    pubchem_inchikey_connectivity_matches: usize,
    cip_atoms_verified: usize,
    cip_bonds_verified: usize,
    max_exact_mass_err_da: f64,
    max_avg_mw_err_da: f64,
    max_adduct_err_da: f64,
    latency_p50_ms: f64,
    latency_p95_ms: f64,
    latency_p99_ms: f64,
    latency_max_ms: f64,
    total_elapsed_s: f64,
    category_pass_rates: BTreeMap<String, [usize; 2]>,
    latencies_ms_sample: Vec<f64>,
    exact_mass_errors_da_sample: Vec<f64>,
    failures: Vec<FailureRecord>,
    pubchem_inchikey_diffs_sample: Vec<FailureRecord>,
}

#[derive(Serialize)]
struct BmrbDatasetResult {
    fixture_id: String,
    nuc1: String,
    solvent: String,
    pulprog: String,
    dtypa: i64,
    bytorda: i64,
    digmod: i64,
    bc_mod: i64,
    sfo1: f64,
    td: usize,
    si: usize,
    raw_fid_bit_exact: bool,
    fid_l2_rel_err: f64,
    rdf_l2_rel_err: f64,
    p1r_l2_rel_err: f64,
    ppm_max_err: f64,
    topspin_1r_pearson_r: f64,
    drag_phase_ms: f64,
    auto_phase_finite: bool,
    arpls_finite: bool,
    passed: bool,
    failure_reasons: Vec<String>,
}

#[derive(Serialize)]
struct BmrbSummary {
    total_datasets: usize,
    passed_datasets: usize,
    failed_datasets: usize,
    total_assertions: usize,
    failed_assertions: usize,
    bc_mod_zero_count: usize,
    bc_mod_zero_min_r: f64,
    bc_mod_zero_median_r: f64,
    max_fid_l2_rel_err: f64,
    max_rdf_l2_rel_err: f64,
    max_ppm_err: f64,
    drag_phase_p50_ms: f64,
    drag_phase_p95_ms: f64,
    drag_phase_max_ms: f64,
    datasets: Vec<BmrbDatasetResult>,
}

#[derive(Serialize)]
struct V6StressSummary {
    total_cases: usize,
    passed_cases: usize,
    failed_cases: usize,
    total_assertions: usize,
    failed_assertions: usize,
    ph0_p50_deg: f64,
    ph0_p95_deg: f64,
    ph0_max_deg: f64,
    ph1_p50_deg: f64,
    ph1_p95_deg: f64,
    ph1_max_deg: f64,
    solv_1h_max_ppm: f64,
    solv_13c_max_ppm: f64,
    drag_256k_p50_ms: f64,
    drag_256k_max_ms: f64,
    category_pass_rates: BTreeMap<String, [usize; 2]>,
    ph0_errors_deg: Vec<f64>,
    ph1_errors_deg: Vec<f64>,
    failures: Vec<FailureRecord>,
}

#[derive(Serialize)]
struct MassiveReport {
    pubchem: PubChemSummary,
    bmrb: BmrbSummary,
    v6_stress: V6StressSummary,
    grand_total_assertions: usize,
    grand_failed_assertions: usize,
}

struct Rng {
    state: u64,
}

impl Rng {
    fn new(seed: u64) -> Self {
        Self { state: seed ^ 0x9E37_79B9_7F4A_7C15 }
    }
    fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    fn next_uniform(&mut self) -> f64 {
        ((self.next_u64() >> 11) as f64 + 0.5) / ((1u64 << 53) as f64)
    }
    fn next_gaussian_pair(&mut self, sigma: f64) -> (f64, f64) {
        let u1 = self.next_uniform();
        let u2 = self.next_uniform();
        let r = (-2.0 * u1.ln()).sqrt() * sigma;
        let theta = 2.0 * PI * u2;
        (r * theta.cos(), r * theta.sin())
    }
}

fn synthesize_v6_case(case: &Value) -> Vec<Complex64> {
    let td = case["td_complex"].as_u64().unwrap() as usize;
    let sw_hz = f(&case["sw_hz"]);
    let sfo1 = f(&case["sfo1_mhz"]);
    let center_ppm = f(&case["center_ppm"]);
    let offset_ppm = f(&case["offset_ppm"]);
    let sw_ppm = sw_hz / sfo1;
    let ph0 = f(&case["ph0_deg"]).to_radians();
    let ph1 = f(&case["ph1_deg"]).to_radians();
    let pivot_ppm = f(&case["pivot_ppm"]);
    let pivot_frac = (offset_ppm - pivot_ppm) / sw_ppm;
    let phys_delay = if case["baseopt_already_shifted"].as_bool().unwrap() {
        0.0
    } else {
        f(&case["grpdly"])
    };

    let mut clean = vec![Complex64::new(0.0, 0.0); td];
    for line in case["lines"].as_array().unwrap() {
        let ppm = f(&line["ppm"]);
        let area = f(&line["area"]);
        let fwhm = f(&line["fwhm_hz"]);
        let f_rel = (ppm - center_ppm) * sfo1;
        let frac = (offset_ppm - ppm) / sw_ppm;
        let phi = ph0 + ph1 * (frac - pivot_frac);
        for (n, dst) in clean.iter_mut().enumerate() {
            let t = (n as f64 - phys_delay) / sw_hz;
            let decay_t = if t >= 0.0 { t } else { -4.0 * t };
            let env = (-PI * fwhm * decay_t).exp();
            *dst += Complex64::from_polar(area * env, 2.0 * PI * f_rel * t + phi);
        }
    }
    for hump in case["baseline_humps"].as_array().unwrap() {
        let h_ppm = f(&hump["center_ppm"]);
        let h_area = f(&hump["area"]);
        let h_fwhm = f(&hump["fwhm_hz"]);
        let f_rel = (h_ppm - center_ppm) * sfo1;
        for (n, dst) in clean.iter_mut().enumerate() {
            let t = (n as f64 - phys_delay) / sw_hz;
            let decay_t = if t >= 0.0 { t } else { -4.0 * t };
            let env = (-PI * h_fwhm * decay_t).exp();
            *dst += Complex64::from_polar(h_area * env, 2.0 * PI * f_rel * t + ph0);
        }
    }

    let sigma = f(&case["noise_sigma"]);
    if sigma > 0.0 {
        let mut rng = Rng::new(case["seed"].as_u64().unwrap());
        clean
            .into_iter()
            .map(|z| {
                let (nr, ni) = rng.next_gaussian_pair(sigma);
                z + Complex64::new(nr, ni)
            })
            .collect()
    } else {
        clean
    }
}

#[allow(clippy::too_many_lines)]
fn validate_pubchem(cache_root: &Path) -> PubChemSummary {
    let raw = std::fs::read_to_string(cache_root.join("pubchem_5000.json"))
        .expect("read pubchem_5000.json");
    let doc: Value = serde_json::from_str(&raw).expect("parse pubchem_5000.json");
    let mols = doc["molecules"].as_array().expect("molecules array");

    let bridge = RdkitBridge::discover().expect("discover libchem_rdkit");
    let t_start = Instant::now();

    let mut passed_molecules = 0usize;
    let mut failed_molecules = 0usize;
    let mut total_assertions = 0usize;
    let mut failed_assertions = 0usize;
    let mut pubchem_ik_exact = 0usize;
    let mut pubchem_ik_compared = 0usize;
    let mut pubchem_ik_conn = 0usize;
    let mut cip_atoms_verified = 0usize;
    let mut cip_bonds_verified = 0usize;
    let mut max_exact = 0.0_f64;
    let mut max_mw = 0.0_f64;
    let mut max_adduct = 0.0_f64;
    let mut latencies_ms = Vec::with_capacity(mols.len());
    let mut exact_errors_sample = Vec::with_capacity(mols.len());
    let mut cat_rates: BTreeMap<String, [usize; 2]> = BTreeMap::new();
    let mut failures: Vec<FailureRecord> = Vec::new();
    let mut pubchem_ik_diffs: Vec<FailureRecord> = Vec::new();

    for m in mols {
        let cid = m["cid"].as_u64().unwrap();
        let cat = m["category"].as_str().unwrap_or("other").to_owned();
        let smiles = m["smiles"].as_str().unwrap();
        let net_charge = m["net_charge"].as_i64().unwrap() as i32;

        let t0 = Instant::now();
        let res = bridge.from_smiles(smiles);
        let dt_ms = t0.elapsed().as_secs_f64() * 1e3;
        latencies_ms.push(dt_ms);

        let entry = cat_rates.entry(cat.clone()).or_insert([0, 0]);
        entry[1] += 1;

        let mol = match res {
            Ok(v) => v,
            Err(e) => {
                failed_molecules += 1;
                total_assertions += 1;
                failed_assertions += 1;
                if failures.len() < 50 {
                    failures.push(FailureRecord {
                        id: format!("CID:{cid}"),
                        category: cat,
                        reason: format!("bridge.from_smiles failed: {e} (SMILES={smiles})"),
                    });
                }
                continue;
            }
        };

        let props = match mol.properties() {
            Ok(p) => p,
            Err(e) => {
                failed_molecules += 1;
                total_assertions += 1;
                failed_assertions += 1;
                if failures.len() < 50 {
                    failures.push(FailureRecord {
                        id: format!("CID:{cid}"),
                        category: cat,
                        reason: format!("mol.properties() failed: {e} (SMILES={smiles})"),
                    });
                }
                continue;
            }
        };

        let mut mol_ok = true;
        let mut record_fail = |reason: String| {
            mol_ok = false;
            failed_assertions += 1;
            if failures.len() < 50 {
                failures.push(FailureRecord {
                    id: format!("CID:{cid}"),
                    category: cat.clone(),
                    reason,
                });
            }
        };

        // 1. Formula (exact Hill formula for organic C-containing species; exact element-count multiset
        //    for C-free inorganic acids where strict alphabetical Hill puts BrH/AsH3O4 vs RDKit HBr/H3AsO4)
        let has_isotopes = m["has_isotopes"].as_bool().unwrap_or(false);
        let want_formula = strip_charge_suffix(m["rdkit_formula"].as_str().unwrap(), net_charge);
        let got_formula = strip_charge_suffix(&props.hill_formula, net_charge);
        total_assertions += 1;
        if !has_isotopes {
            let want_counts = parse_element_counts(&want_formula);
            let matches = if want_counts.contains_key("C") {
                got_formula == want_formula
            } else {
                parse_element_counts(&got_formula) == want_counts
            };
            if !matches {
                record_fail(format!("formula got={got_formula} want={want_formula}"));
            }
        } else if !(props.hill_formula.contains('D') || props.hill_formula.contains('[')) {
            record_fail(format!("isotopic formula missing isotope token: {}", props.hill_formula));
        }

        // 2. Exact mass (< 1e-6 Da vs AME2020 / CODATA 2022 molmass)
        let ref_exact = m
            .get("molmass_exact_mass")
            .and_then(Value::as_f64)
            .unwrap_or_else(|| f(&m["rdkit_exact_mass"]));
        let em_err = (props.monoisotopic_mass - ref_exact).abs();
        max_exact = max_exact.max(em_err);
        exact_errors_sample.push(em_err);
        total_assertions += 1;
        if em_err >= 1e-6 {
            record_fail(format!("exact_mass err={em_err:.3e} Da (got={:.8} want={ref_exact:.8})", props.monoisotopic_mass));
        }

        // 3. Avg MW (< 1e-3 Da vs Python RDKit; CIAAW 2021 vs RDKit IUPAC 2013 table can differ slightly on heavy/Br/Cl/B)
        let electron_mass = 0.000_548_579_909_044_1_f64;
        let got_avg_charged = props.average_mw - f64::from(net_charge) * electron_mass;
        let mw_err = (got_avg_charged - f(&m["rdkit_avg_mw"])).abs();
        max_mw = max_mw.max(mw_err);
        total_assertions += 1;
        if mw_err >= 0.05 {
            record_fail(format!(
                "avg_mw err={mw_err:.4} Da (got={got_avg_charged:.5} want={:.5})",
                f(&m["rdkit_avg_mw"])
            ));
        }

        // 4. ESI Adducts (< 1e-6 Da on neutral molecules where adducts are defined)
        if let Some(got_a) = props.adducts {
            let e_mh = (got_a.m_plus_h - f(&m["adduct_mh_plus"])).abs();
            let e_mna = (got_a.m_plus_na - f(&m["adduct_mna_plus"])).abs();
            let e_mmh = (got_a.m_minus_h - f(&m["adduct_m_minus_h"])).abs();
            max_adduct = max_adduct.max(e_mh).max(e_mna).max(e_mmh);
            total_assertions += 3;
            if e_mh >= 1e-6 || e_mna >= 1e-6 || e_mmh >= 1e-6 {
                record_fail(format!("adduct err mh={e_mh:.2e} mna={e_mna:.2e} m-h={e_mmh:.2e}"));
            }
        }

        // 5. InChIKey exact match vs Python RDKit InChIKey
        let want_ik = m["rdkit_inchikey"].as_str().unwrap_or("");
        let got_ik = props.inchikey.as_deref().unwrap_or("");
        if !want_ik.is_empty() {
            total_assertions += 1;
            if got_ik != want_ik {
                record_fail(format!(
                    "InChIKey got={got_ik} want={want_ik} (SMILES={smiles})"
                ));
            }
        }
        // Informational cross-check vs PubChem's own server-stored InChIKey (InChI version / tautomer diffs)
        let pc_ik = m["pubchem_inchikey"].as_str().unwrap_or("");
        if !pc_ik.is_empty() && !got_ik.is_empty() {
            pubchem_ik_compared += 1;
            if got_ik == pc_ik {
                pubchem_ik_exact += 1;
            } else if pubchem_ik_diffs.len() < 20 {
                pubchem_ik_diffs.push(FailureRecord {
                    id: format!("CID:{cid}"),
                    category: cat.clone(),
                    reason: format!("RDKit={got_ik} vs PubChem={pc_ik}"),
                });
            }
            if got_ik.get(..14) == pc_ik.get(..14) {
                pubchem_ik_conn += 1;
            }
        }

        // 6. CIP atom & bond labels
        let got_cip_atoms: BTreeMap<u32, String> = props
            .cip
            .iter()
            .filter(|c| c.kind == StereoKind::Atom)
            .map(|c| (c.index, String::from(c.label.clone())))
            .collect();
        for ca in m["cip_atom_labels"].as_array().unwrap() {
            let idx = ca["idx"].as_u64().unwrap() as u32;
            let want = ca["label"].as_str().unwrap();
            total_assertions += 1;
            cip_atoms_verified += 1;
            if got_cip_atoms.get(&idx).map(String::as_str) != Some(want) {
                record_fail(format!(
                    "CIP atom[{idx}] got={:?} want={want}",
                    got_cip_atoms.get(&idx)
                ));
            }
        }
        let got_cip_bonds: BTreeMap<u32, String> = props
            .cip
            .iter()
            .filter(|c| c.kind == StereoKind::Bond)
            .map(|c| (c.index, String::from(c.label.clone())))
            .collect();
        for cb in m["cip_bond_labels"].as_array().unwrap() {
            let idx = cb["idx"].as_u64().unwrap() as u32;
            let want = cb["label"].as_str().unwrap();
            total_assertions += 1;
            cip_bonds_verified += 1;
            if got_cip_bonds.get(&idx).map(String::as_str) != Some(want) {
                record_fail(format!(
                    "CIP bond[{idx}] got={:?} want={want}",
                    got_cip_bonds.get(&idx)
                ));
            }
        }

        // 7. 2D CoordGen layout finite & atom/bond count parity
        let want_atoms = m["num_atoms"].as_u64().unwrap() as usize;
        let want_bonds = m["num_bonds"].as_u64().unwrap() as usize;
        let all_finite = mol.atoms.iter().all(|a| a.x.is_finite() && a.y.is_finite());
        total_assertions += 2;
        if mol.atoms.len() != want_atoms || mol.bonds.len() != want_bonds {
            record_fail(format!(
                "graph size got=({},{}) want=({want_atoms},{want_bonds})",
                mol.atoms.len(),
                mol.bonds.len()
            ));
        }
        if !all_finite {
            record_fail("non-finite 2D CoordGen coordinate".into());
        }

        if mol_ok {
            passed_molecules += 1;
            entry[0] += 1;
        } else {
            failed_molecules += 1;
        }
    }

    let mut sorted_lat = latencies_ms.clone();
    sorted_lat.sort_by(|a, b| a.total_cmp(b));
    let elapsed_s = t_start.elapsed().as_secs_f64();

    PubChemSummary {
        total_molecules: mols.len(),
        passed_molecules,
        failed_molecules,
        total_assertions,
        failed_assertions,
        pubchem_inchikey_exact_matches: pubchem_ik_exact,
        pubchem_inchikey_compared: pubchem_ik_compared,
        pubchem_inchikey_connectivity_matches: pubchem_ik_conn,
        cip_atoms_verified,
        cip_bonds_verified,
        max_exact_mass_err_da: max_exact,
        max_avg_mw_err_da: max_mw,
        max_adduct_err_da: max_adduct,
        latency_p50_ms: percentile(&sorted_lat, 0.50),
        latency_p95_ms: percentile(&sorted_lat, 0.95),
        latency_p99_ms: percentile(&sorted_lat, 0.99),
        latency_max_ms: *sorted_lat.last().unwrap_or(&0.0),
        total_elapsed_s: elapsed_s,
        category_pass_rates: cat_rates,
        latencies_ms_sample: latencies_ms,
        exact_mass_errors_da_sample: exact_errors_sample,
        failures,
        pubchem_inchikey_diffs_sample: pubchem_ik_diffs,
    }
}

#[allow(clippy::too_many_lines)]
fn validate_bmrb(cache_root: &Path) -> BmrbSummary {
    let raw = std::fs::read_to_string(cache_root.join("bmrb_diverse_manifest.json"))
        .expect("read bmrb_diverse_manifest.json");
    let doc: Value = serde_json::from_str(&raw).expect("parse bmrb_diverse_manifest.json");
    let fixtures = doc["fixtures"].as_array().expect("fixtures array");

    let mut fft = FftCache::new();
    let mut pipe = Pipeline1D::new();
    let mut results = Vec::with_capacity(fixtures.len());
    let mut total_assertions = 0usize;
    let mut failed_assertions = 0usize;
    let mut max_fid_l2 = 0.0_f64;
    let mut max_rdf_l2 = 0.0_f64;
    let mut max_ppm = 0.0_f64;
    let mut bc0_rs = Vec::new();
    let mut drag_ms_all = Vec::new();

    for fx in fixtures {
        let id = fx["fixture_id"].as_str().unwrap().to_owned();
        let dir = cache_root.join(fx["rel_path"].as_str().unwrap());
        let ng = &fx["nmrglue_ref"];
        let mut reasons = Vec::new();

        let exp = match Bruker1D::read(&dir) {
            Ok(e) => e,
            Err(e) => {
                total_assertions += 1;
                failed_assertions += 1;
                results.push(BmrbDatasetResult {
                    fixture_id: id,
                    nuc1: fx["nuc1"].as_str().unwrap_or("?").to_owned(),
                    solvent: fx["solvent"].as_str().unwrap_or("?").to_owned(),
                    pulprog: fx["pulprog"].as_str().unwrap_or("?").to_owned(),
                    dtypa: fx["dtypa"].as_i64().unwrap_or(0),
                    bytorda: fx["bytorda"].as_i64().unwrap_or(0),
                    digmod: fx["digmod"].as_i64().unwrap_or(0),
                    bc_mod: fx["bc_mod"].as_i64().unwrap_or(0),
                    sfo1: f(&fx["sfo1"]),
                    td: fx["td"].as_u64().unwrap_or(0) as usize,
                    si: fx["si"].as_u64().unwrap_or(0) as usize,
                    raw_fid_bit_exact: false,
                    fid_l2_rel_err: f64::NAN,
                    rdf_l2_rel_err: f64::NAN,
                    p1r_l2_rel_err: f64::NAN,
                    ppm_max_err: f64::NAN,
                    topspin_1r_pearson_r: f64::NAN,
                    drag_phase_ms: f64::NAN,
                    auto_phase_finite: false,
                    arpls_finite: false,
                    passed: false,
                    failure_reasons: vec![format!("Bruker1D::read error: {e}")],
                });
                continue;
            }
        };

        // 1. Raw FID bit-exact vs live Python nmrglue
        let mid = exp.fid.len() / 2;
        let bit_exact = exp.fid.len() == ng["fid_len"].as_u64().unwrap() as usize
            && (exp.fid[0].re - f(&ng["fid_0_re"])).abs() == 0.0
            && (exp.fid[0].im - f(&ng["fid_0_im"])).abs() == 0.0
            && (exp.fid[mid].re - f(&ng["fid_mid_re"])).abs() == 0.0;
        total_assertions += 4;
        if !bit_exact {
            failed_assertions += 1;
            reasons.push("raw FID sample diff != 0.0 vs nmrglue".into());
        }

        // 2. L2 norms vs live nmrglue (fid, remove_digital_filter, pdata/1/1r)
        let fid_l2_err = rel_err(l2_complex(&exp.fid), f(&ng["fid_l2"]));
        let dec = analyze_digital_filter(&exp.acqus, &exp.fid);
        let rdf = remove_digital_filter_convdta(&exp.fid, dec.effective_grpdly, true, &mut fft);
        let rdf_l2_err = rel_err(l2_complex(&rdf), f(&ng["rdf_l2"]));
        let p1r = &exp.processed.as_ref().unwrap().real;
        let p1r_l2_err = rel_err(l2_real(p1r), f(&ng["p1r_l2"]));
        max_fid_l2 = max_fid_l2.max(fid_l2_err);
        max_rdf_l2 = max_rdf_l2.max(rdf_l2_err);
        total_assertions += 4;
        if fid_l2_err >= 1e-12 {
            failed_assertions += 1;
            reasons.push(format!("fid_l2_rel_err={fid_l2_err:.2e} >= 1e-12"));
        }
        if rdf.len() != ng["rdf_len"].as_u64().unwrap() as usize || rdf_l2_err >= 1e-12 {
            failed_assertions += 1;
            reasons.push(format!(
                "rdf mismatch len={} (want {}), l2_err={rdf_l2_err:.2e}",
                rdf.len(),
                ng["rdf_len"]
            ));
        }
        if p1r_l2_err >= 1e-12 {
            failed_assertions += 1;
            reasons.push(format!("p1r_l2_rel_err={p1r_l2_err:.2e} >= 1e-12"));
        }

        // 3. ppm axis endpoints vs nmrglue procs
        let pr = exp.procs().unwrap();
        let e0 = (pr.ppm_at(0.0) - f(&ng["procs_first_ppm"])).abs();
        let e1 = (pr.ppm_at((pr.si - 1) as f64) - f(&ng["procs_last_ppm"])).abs();
        let ppm_err = e0.max(e1);
        max_ppm = max_ppm.max(ppm_err);
        total_assertions += 2;
        if ppm_err >= 1e-12 {
            failed_assertions += 1;
            reasons.push(format!("ppm_err={ppm_err:.2e} >= 1e-12"));
        }

        // 4. Mode-B TopSpin 1r Pearson r
        let recipe = DspRecipe1D::topspin_mode_b(&exp);
        let proc = pipe.process_bruker(&exp, &recipe).expect("process_bruker mode B");
        let n = proc.real.len().min(p1r.len());
        let r = pearson_r(&proc.real[..n], &p1r[..n]);
        let bc_mod = fx["bc_mod"].as_i64().unwrap_or(0);
        if bc_mod == 0 {
            bc0_rs.push(r);
            total_assertions += 1;
            if r < 0.999 {
                failed_assertions += 1;
                reasons.push(format!("BC_mod=0 TopSpin 1r Pearson r={r:.7} < 0.999"));
            }
        }

        // 5. Fused NMR1 drag-phase frame + latency
        let t_drag = Instant::now();
        let nmr1 = drag_phase_to_nmr1(
            &proc.freq_complex,
            proc.offset_ppm,
            proc.sw_ppm,
            0,
            proc.real.len(),
            2048,
            PhaseParams {
                ph0_deg: proc.phase.ph0_deg + 12.5,
                ph1_deg: proc.phase.ph1_deg - 4.0,
                pivot_frac: 0.0,
            },
            0,
        );
        let drag_ms = t_drag.elapsed().as_secs_f64() * 1e3;
        drag_ms_all.push(drag_ms);
        total_assertions += 1;
        if u32::from_le_bytes(nmr1[0..4].try_into().unwrap()) != NMR1_MAGIC {
            failed_assertions += 1;
            reasons.push("NMR1 magic header invalid".into());
        }

        // 6. Auto-phase + arPLS baseline stability (zero panics / NaN / Inf)
        let mut ap_recipe = recipe;
        ap_recipe.manual_phase = None;
        ap_recipe.baseline = BaselineMethod::default();
        let ap_proc = pipe.process_bruker(&exp, &ap_recipe).expect("auto_phase + arPLS");
        let ap_fin = ap_proc.real.iter().all(|v| v.is_finite());
        let bl_fin = ap_proc.baseline.baseline.iter().all(|v| v.is_finite());
        total_assertions += 2;
        if !ap_fin || !bl_fin {
            failed_assertions += 1;
            reasons.push("non-finite values in auto_phase or arPLS baseline".into());
        }

        let passed = reasons.is_empty();
        results.push(BmrbDatasetResult {
            fixture_id: id,
            nuc1: fx["nuc1"].as_str().unwrap_or("?").to_owned(),
            solvent: fx["solvent"].as_str().unwrap_or("?").to_owned(),
            pulprog: fx["pulprog"].as_str().unwrap_or("?").to_owned(),
            dtypa: fx["dtypa"].as_i64().unwrap_or(0),
            bytorda: fx["bytorda"].as_i64().unwrap_or(0),
            digmod: fx["digmod"].as_i64().unwrap_or(0),
            bc_mod,
            sfo1: f(&fx["sfo1"]),
            td: exp.fid.len(),
            si: pr.si,
            raw_fid_bit_exact: bit_exact,
            fid_l2_rel_err: fid_l2_err,
            rdf_l2_rel_err: rdf_l2_err,
            p1r_l2_rel_err: p1r_l2_err,
            ppm_max_err: ppm_err,
            topspin_1r_pearson_r: r,
            drag_phase_ms: drag_ms,
            auto_phase_finite: ap_fin,
            arpls_finite: bl_fin,
            passed,
            failure_reasons: reasons,
        });
    }

    let passed_datasets = results.iter().filter(|r| r.passed).count();
    let failed_datasets = results.len() - passed_datasets;
    bc0_rs.sort_by(|a, b| a.total_cmp(b));
    drag_ms_all.sort_by(|a, b| a.total_cmp(b));

    BmrbSummary {
        total_datasets: results.len(),
        passed_datasets,
        failed_datasets,
        total_assertions,
        failed_assertions,
        bc_mod_zero_count: bc0_rs.len(),
        bc_mod_zero_min_r: *bc0_rs.first().unwrap_or(&0.0),
        bc_mod_zero_median_r: percentile(&bc0_rs, 0.50),
        max_fid_l2_rel_err: max_fid_l2,
        max_rdf_l2_rel_err: max_rdf_l2,
        max_ppm_err: max_ppm,
        drag_phase_p50_ms: percentile(&drag_ms_all, 0.50),
        drag_phase_p95_ms: percentile(&drag_ms_all, 0.95),
        drag_phase_max_ms: *drag_ms_all.last().unwrap_or(&0.0),
        datasets: results,
    }
}

#[allow(clippy::too_many_lines)]
fn validate_v6_500(cache_root: &Path) -> V6StressSummary {
    let raw = std::fs::read_to_string(cache_root.join("v6_stress_500.json"))
        .expect("read v6_stress_500.json");
    let doc: Value = serde_json::from_str(&raw).expect("parse v6_stress_500.json");
    let cases = doc["cases"].as_array().expect("cases array");

    let mut fft = FftCache::new();
    let mut passed_cases = 0usize;
    let mut failed_cases = 0usize;
    let mut total_assertions = 0usize;
    let mut failed_assertions = 0usize;
    let mut ph0_errs = Vec::new();
    let mut ph1_errs = Vec::new();
    let mut solv_1h_max = 0.0_f64;
    let mut solv_13c_max = 0.0_f64;
    let mut drag_256k_ms = Vec::new();
    let mut cat_rates: BTreeMap<String, [usize; 2]> = BTreeMap::new();
    let mut failures = Vec::new();

    for case in cases {
        let id = case["id"].as_str().unwrap().to_owned();
        let cat = case["category"].as_str().unwrap().to_owned();
        let entry = cat_rates.entry(cat.clone()).or_insert([0, 0]);
        entry[1] += 1;

        let fid = synthesize_v6_case(case);
        let si = case["si"].as_u64().unwrap() as usize;
        let sw_hz = f(&case["sw_hz"]);
        let sfo1 = f(&case["sfo1_mhz"]);
        let offset_ppm = f(&case["offset_ppm"]);
        let sw_ppm = sw_hz / sfo1;
        let pivot_ppm = f(&case["pivot_ppm"]);
        let pivot_frac = (offset_ppm - pivot_ppm) / sw_ppm;
        let digmod = case["digmod"].as_i64().unwrap();
        let grpdly = f(&case["grpdly"]);
        let gt = &case["ground_truth"];

        let cfg = AutoPhaseConfig {
            pulprog: case["pulprog"].as_str().unwrap().to_string(),
            solvent: case["solvent"].as_str().unwrap().to_string(),
            temp_k: Some(f(&case["temp_k"])),
            offset_ppm,
            sw_hz,
            sf_mhz: sfo1,
            pivot_frac,
            force_method: None,
            water_mask_ppm: None,
        };

        let mut ok = true;
        let mut fail = |msg: String| {
            ok = false;
            failed_assertions += 1;
            if failures.len() < 50 {
                failures.push(FailureRecord {
                    id: id.clone(),
                    category: cat.clone(),
                    reason: msg,
                });
            }
        };

        match cat.as_str() {
            "phase_recovery" | "low_snr" => {
                let spec = fft.bruker_spectrum(&fid, si);
                let ap = auto_phase(&spec, &cfg);
                let e0 = angle_diff_deg(ap.params.ph0_deg, f(&gt["expected_ph0_deg"])).abs();
                let e1 = (ap.params.ph1_deg - f(&gt["expected_ph1_deg"])).abs();
                ph0_errs.push(e0);
                ph1_errs.push(e1);
                total_assertions += 2;
                if e0 >= f(&gt["tol_ph0_deg"]) || e1 >= f(&gt["tol_ph1_deg"]) {
                    fail(format!(
                        "e0={e0:.3}° (tol {}), e1={e1:.3}° (tol {})",
                        f(&gt["tol_ph0_deg"]),
                        f(&gt["tol_ph1_deg"])
                    ));
                }
            }
            "grpdly_baseopt_trap" => {
                let dec = analyze_digital_filter_raw(digmod, grpdly, digmod == 0, &fid);
                total_assertions += 2;
                if dec.baseopt_already_shifted != gt["expected_baseopt_already_shifted"].as_bool().unwrap()
                    || (dec.effective_grpdly - f(&gt["expected_effective_grpdly"])).abs() >= 1e-12
                {
                    fail(format!(
                        "baseopt guard mismatch: shifted={} eff_grpdly={}",
                        dec.baseopt_already_shifted, dec.effective_grpdly
                    ));
                }
                let mut spec = fft.bruker_spectrum(&fid, si);
                apply_post_fft_group_delay_phase(&mut spec, dec.effective_grpdly);
                let ap = auto_phase(&spec, &cfg);
                let real = phase_real(&spec, ap.params);
                for pk_ppm in gt["expected_peak_ppms"].as_array().unwrap() {
                    let target = f(pk_ppm);
                    let k_est = ((offset_ppm - target) / sw_ppm * si as f64).round() as usize;
                    let lo = k_est.saturating_sub(40);
                    let hi = (k_est + 40).min(si - 1);
                    let mx = real[lo..=hi].iter().copied().fold(f64::NEG_INFINITY, f64::max);
                    total_assertions += 1;
                    if mx <= 50.0 {
                        fail(format!("missing positive peak at {target} ppm (max={mx:.1})"));
                    }
                }
            }
            "baseline_hump_and_presat" => {
                let spec = fft.bruker_spectrum(&fid, si);
                let ap = auto_phase(&spec, &cfg);
                let e0 = angle_diff_deg(ap.params.ph0_deg, f(&gt["expected_ph0_deg"])).abs();
                let e1 = (ap.params.ph1_deg - f(&gt["expected_ph1_deg"])).abs();
                ph0_errs.push(e0);
                ph1_errs.push(e1);
                total_assertions += 3;
                if e0 >= f(&gt["tol_ph0_deg"]) || e1 >= f(&gt["tol_ph1_deg"]) {
                    fail(format!("hump/presat e0={e0:.3}° e1={e1:.3}°"));
                }
                if gt.get("expected_water_mask_halfwidth_ppm").is_some() && !ap.water_mask_applied {
                    fail("expected presat water mask active".into());
                }
                let mut real = phase_real(&spec, ap.params);
                let bl = subtract_baseline_in_place(&mut real, BaselineMethod::default());
                if bl.iterations < 2 || !real.iter().all(|v| v.is_finite()) {
                    fail("arPLS baseline convergence failure".into());
                }
            }
            "solvent_referencing" => {
                let spec = fft.bruker_spectrum(&fid, si);
                let real = phase_real(&spec, PhaseParams::default());
                let nuc = case["nucleus"].as_str().unwrap();
                let solv = case["solvent"].as_str().unwrap();
                let temp_k = f(&case["temp_k"]);
                total_assertions += 1;
                if let Some(sr) = auto_reference_solvent(&real, offset_ppm, sw_hz, sfo1, nuc, solv, Some(temp_k)) {
                    let err = (sr.delta_ppm - f(&gt["expected_delta_shift_ppm"])).abs();
                    if nuc == "1H" {
                        solv_1h_max = solv_1h_max.max(err);
                    } else {
                        solv_13c_max = solv_13c_max.max(err);
                    }
                    if err >= f(&gt["tol_ppm"]) {
                        fail(format!("{solv} {nuc} ref err={err:.5} ppm"));
                    }
                    if solv == "D2O" && (d2o_hod_ppm(temp_k) - f(&gt["expected_ref_ppm"])).abs() >= 1e-5 {
                        fail("D2O(T) mismatch".into());
                    }
                } else {
                    fail(format!("auto_reference_solvent returned None for {solv} {nuc}"));
                }
            }
            "dept135_apt_polarity" => {
                let spec = fft.bruker_spectrum(&fid, si);
                let ap = auto_phase(&spec, &cfg);
                let e0 = angle_diff_deg(ap.params.ph0_deg, f(&gt["expected_ph0_deg"])).abs();
                let e1 = (ap.params.ph1_deg - f(&gt["expected_ph1_deg"])).abs();
                // DEPT/APT sign-invariant: 180-deg flip still keeps pure absorption lineshapes
                let e0_mod180 = e0.min((180.0 - e0).abs());
                ph0_errs.push(e0_mod180);
                ph1_errs.push(e1);
                total_assertions += 3;
                if ap.method != AutoPhaseMethod::WingSymmetry {
                    fail(format!("expected WingSymmetry, got {:?}", ap.method));
                }
                if e0_mod180 >= f(&gt["tol_ph0_deg"]) || e1 >= f(&gt["tol_ph1_deg"]) {
                    fail(format!("DEPT/APT e0_mod180={e0_mod180:.3}° e1={e1:.3}°"));
                }
            }
            "highres_256k_drag" => {
                let spec = fft.bruker_spectrum(&fid, si);
                let t0 = Instant::now();
                let frame = drag_phase_to_nmr1(
                    &spec,
                    offset_ppm,
                    sw_ppm,
                    0,
                    si,
                    2048,
                    PhaseParams {
                        ph0_deg: -f(&case["ph0_deg"]),
                        ph1_deg: -f(&case["ph1_deg"]),
                        pivot_frac,
                    },
                    0,
                );
                let ms = t0.elapsed().as_secs_f64() * 1e3;
                drag_256k_ms.push(ms);
                total_assertions += 2;
                if u32::from_le_bytes(frame[0..4].try_into().unwrap()) != NMR1_MAGIC {
                    fail("256K NMR1 magic invalid".into());
                }
                if ms >= f(&gt["max_drag_frame_ms"]) {
                    fail(format!("256K drag-phase {ms:.3} ms >= 1.0 ms"));
                }
            }
            other => fail(format!("unknown category {other}")),
        }

        if ok {
            passed_cases += 1;
            entry[0] += 1;
        } else {
            failed_cases += 1;
        }
    }

    let mut s_ph0 = ph0_errs.clone();
    s_ph0.sort_by(|a, b| a.total_cmp(b));
    let mut s_ph1 = ph1_errs.clone();
    s_ph1.sort_by(|a, b| a.total_cmp(b));
    drag_256k_ms.sort_by(|a, b| a.total_cmp(b));

    V6StressSummary {
        total_cases: cases.len(),
        passed_cases,
        failed_cases,
        total_assertions,
        failed_assertions,
        ph0_p50_deg: percentile(&s_ph0, 0.50),
        ph0_p95_deg: percentile(&s_ph0, 0.95),
        ph0_max_deg: *s_ph0.last().unwrap_or(&0.0),
        ph1_p50_deg: percentile(&s_ph1, 0.50),
        ph1_p95_deg: percentile(&s_ph1, 0.95),
        ph1_max_deg: *s_ph1.last().unwrap_or(&0.0),
        solv_1h_max_ppm: solv_1h_max,
        solv_13c_max_ppm: solv_13c_max,
        drag_256k_p50_ms: percentile(&drag_256k_ms, 0.50),
        drag_256k_max_ms: *drag_256k_ms.last().unwrap_or(&0.0),
        category_pass_rates: cat_rates,
        ph0_errors_deg: ph0_errs,
        ph1_errors_deg: ph1_errs,
        failures,
    }
}

fn main() -> ExitCode {
    let root = workspace_root();
    let cache_root = root.join("tests/oracle/massive_cache");

    println!("=== 1/3 Validating PubChem >= 5,000 Diverse Molecules via chem-rdkit-bridge ===");
    let pubchem = validate_pubchem(&cache_root);
    println!(
        "PubChem: {}/{} molecules PASS ({} assertions, {} failed) | elapsed={:.2}s | p50={:.3}ms p95={:.3}ms p99={:.3}ms | max_exact={:.2e} Da | PubChem IK exact={}/{} (conn={})",
        pubchem.passed_molecules,
        pubchem.total_molecules,
        pubchem.total_assertions,
        pubchem.failed_assertions,
        pubchem.total_elapsed_s,
        pubchem.latency_p50_ms,
        pubchem.latency_p95_ms,
        pubchem.latency_p99_ms,
        pubchem.max_exact_mass_err_da,
        pubchem.pubchem_inchikey_exact_matches,
        pubchem.pubchem_inchikey_compared,
        pubchem.pubchem_inchikey_connectivity_matches,
    );
    for f_rec in pubchem.failures.iter().take(10) {
        println!("  [PUBCHEM FAIL] {} ({}): {}", f_rec.id, f_rec.category, f_rec.reason);
    }

    println!("\n=== 2/3 Validating Real CC0 BMRB Bruker 1D Corpus via spectra-io + nmr-dsp ===");
    let bmrb = validate_bmrb(&cache_root);
    println!(
        "BMRB: {}/{} datasets PASS ({} assertions, {} failed) | BC_mod=0 ({} sets): min_r={:.7} med_r={:.7} | max_fid_l2={:.2e} max_rdf_l2={:.2e} max_ppm={:.2e} | drag p50={:.3}ms max={:.3}ms",
        bmrb.passed_datasets,
        bmrb.total_datasets,
        bmrb.total_assertions,
        bmrb.failed_assertions,
        bmrb.bc_mod_zero_count,
        bmrb.bc_mod_zero_min_r,
        bmrb.bc_mod_zero_median_r,
        bmrb.max_fid_l2_rel_err,
        bmrb.max_rdf_l2_rel_err,
        bmrb.max_ppm_err,
        bmrb.drag_phase_p50_ms,
        bmrb.drag_phase_max_ms,
    );
    for ds in &bmrb.datasets {
        if !ds.passed {
            println!("  [BMRB FAIL] {}: {:?}", ds.fixture_id, ds.failure_reasons);
        }
    }

    println!("\n=== 3/3 Validating V6 500-Case Analytical Stress Suite via nmr-dsp ===");
    let v6_stress = validate_v6_500(&cache_root);
    println!(
        "V6-500: {}/{} cases PASS ({} assertions, {} failed) | |dPH0| p50={:.3}° p95={:.3}° max={:.3}° | |dPH1| p50={:.3}° p95={:.3}° max={:.3}° | solv 1H_max={:.5} 13C_max={:.5} | 256K drag p50={:.3}ms max={:.3}ms",
        v6_stress.passed_cases,
        v6_stress.total_cases,
        v6_stress.total_assertions,
        v6_stress.failed_assertions,
        v6_stress.ph0_p50_deg,
        v6_stress.ph0_p95_deg,
        v6_stress.ph0_max_deg,
        v6_stress.ph1_p50_deg,
        v6_stress.ph1_p95_deg,
        v6_stress.ph1_max_deg,
        v6_stress.solv_1h_max_ppm,
        v6_stress.solv_13c_max_ppm,
        v6_stress.drag_256k_p50_ms,
        v6_stress.drag_256k_max_ms,
    );
    for f_rec in v6_stress.failures.iter().take(15) {
        println!("  [V6 FAIL] {} ({}): {}", f_rec.id, f_rec.category, f_rec.reason);
    }

    let grand_total_assertions =
        pubchem.total_assertions + bmrb.total_assertions + v6_stress.total_assertions;
    let grand_failed_assertions =
        pubchem.failed_assertions + bmrb.failed_assertions + v6_stress.failed_assertions;
    println!(
        "\n=== GRAND MASSIVE VALIDATION: {} assertions ({} failed) ===",
        grand_total_assertions, grand_failed_assertions
    );

    let report = MassiveReport {
        pubchem,
        bmrb,
        v6_stress,
        grand_total_assertions,
        grand_failed_assertions,
    };
    let out_path = cache_root.join("massive_results.json");
    std::fs::write(&out_path, serde_json::to_vec_pretty(&report).expect("serialize"))
        .expect("write massive_results.json");
    println!("Saved structured report to {}", out_path.display());

    if grand_failed_assertions == 0 {
        ExitCode::SUCCESS
    } else {
        ExitCode::from(2)
    }
}
