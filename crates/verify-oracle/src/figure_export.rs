//! Deterministic verification figure data exporter (uses real Rust `chem-render` and
//! `nmr-dsp` pipelines — zero synthetic mock curves).

use std::f64::consts::PI;
use std::path::Path;

use nmr_dsp::{
    AutoPhaseConfig, BaselineMethod, DspRecipe1D, FftCache, Pipeline1D, auto_phase, phase_real,
    subtract_baseline_in_place,
};
use num_complex::Complex64;
use serde::Serialize;
use serde_json::Value;
use spectra_io::Bruker1D;

use crate::{OracleError, v7_layout_render};

#[derive(Serialize)]
struct BmrbPanel {
    fixture_id: String,
    pearson_r: f64,
    dtypa: String,
    digmod: i64,
    effective_grpdly: f64,
    baseopt_already_shifted: bool,
    ppm: Vec<f64>,
    topspin_1r: Vec<f64>,
    rust_nmr_dsp: Vec<f64>,
    residual: Vec<f64>,
}

#[derive(Serialize)]
struct ArplsPanel {
    case_id: String,
    iterations: usize,
    ph0_err_deg: f64,
    ph1_err_deg: f64,
    ppm: Vec<f64>,
    before_arpls: Vec<f64>,
    estimated_baseline: Vec<f64>,
    after_arpls: Vec<f64>,
}

#[derive(Serialize)]
struct NmrParityExport {
    bmse000427_1h: BmrbPanel,
    bmse012583_1h_baseopt: BmrbPanel,
    arpls_hump: ArplsPanel,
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
    num / (da.sqrt() * db.sqrt())
}

fn export_bmrb_panel(
    oracle_root: &Path,
    fixture_id: &str,
    pipe: &mut Pipeline1D,
) -> Result<BmrbPanel, OracleError> {
    let exp = Bruker1D::read(oracle_root.join("fixtures/bmrb").join(fixture_id))?;
    let recipe = DspRecipe1D::topspin_mode_b(&exp);
    let proc = pipe.process_bruker(&exp, &recipe)?;
    let pr = exp
        .procs()
        .ok_or_else(|| OracleError::Schema(format!("{fixture_id}: missing procs")))?;
    let p1r = &exp
        .processed
        .as_ref()
        .ok_or_else(|| OracleError::Schema(format!("{fixture_id}: missing 1r")))?
        .real;

    let n = proc.real.len().min(p1r.len());
    let r = pearson_r(&proc.real[..n], &p1r[..n]);
    let ppm: Vec<f64> = (0..n).map(|k| pr.ppm_at(k as f64)).collect();

    // Scale Rust spectrum linearly (zero-offset gain only) onto TopSpin 1r scale for residual visualization
    let max_1r = p1r[..n].iter().copied().map(f64::abs).fold(0.0_f64, f64::max).max(1e-30);
    let max_rust = proc.real[..n].iter().copied().map(f64::abs).fold(0.0_f64, f64::max).max(1e-30);
    let topspin_norm: Vec<f64> = p1r[..n].iter().map(|&v| v / max_1r).collect();
    let rust_norm: Vec<f64> = proc.real[..n].iter().map(|&v| v / max_rust).collect();
    let residual: Vec<f64> = rust_norm
        .iter()
        .zip(&topspin_norm)
        .map(|(&a, &b)| a - b)
        .collect();

    Ok(BmrbPanel {
        fixture_id: fixture_id.to_owned(),
        pearson_r: r,
        dtypa: format!("{:?}", exp.acqus.dtypa),
        digmod: exp.acqus.digmod,
        effective_grpdly: proc.digital_filter.effective_grpdly,
        baseopt_already_shifted: proc.digital_filter.baseopt_already_shifted,
        ppm,
        topspin_1r: topspin_norm,
        rust_nmr_dsp: rust_norm,
        residual,
    })
}

fn export_arpls_panel(oracle_root: &Path) -> Result<ArplsPanel, OracleError> {
    let path = oracle_root.join("golden/v6_synthetic_spec.json");
    let raw = std::fs::read_to_string(&path).map_err(|e| OracleError::Io { path, source: e })?;
    let spec: Value = serde_json::from_str(&raw)?;
    let cases = spec["cases"]
        .as_array()
        .ok_or_else(|| OracleError::Schema("v6 missing cases".into()))?;

    let case = cases
        .iter()
        .find(|c| {
            c["category"].as_str() == Some("baseline_hump_and_presat")
                && c["baseline_humps"].as_array().is_some_and(|a| !a.is_empty())
        })
        .ok_or_else(|| OracleError::Schema("no V6 baseline hump case found".into()))?;

    let td = case["td_complex"].as_u64().unwrap() as usize;
    let si = case["si"].as_u64().unwrap() as usize;
    let sw_hz = case["sw_hz"].as_f64().unwrap();
    let sfo1 = case["sfo1_mhz"].as_f64().unwrap();
    let center_ppm = case["center_ppm"].as_f64().unwrap();
    let offset_ppm = case["offset_ppm"].as_f64().unwrap();
    let sw_ppm = sw_hz / sfo1;
    let ph0 = case["ph0_deg"].as_f64().unwrap().to_radians();
    let ph1 = case["ph1_deg"].as_f64().unwrap().to_radians();
    let pivot_ppm = case["pivot_ppm"].as_f64().unwrap();
    let pivot_frac = (offset_ppm - pivot_ppm) / sw_ppm;

    let mut fid = vec![Complex64::new(0.0, 0.0); td];
    for line in case["lines"].as_array().unwrap() {
        let ppm = line["ppm"].as_f64().unwrap();
        let area = line["area"].as_f64().unwrap();
        let fwhm = line["fwhm_hz"].as_f64().unwrap();
        let f_rel = (ppm - center_ppm) * sfo1;
        let frac = (offset_ppm - ppm) / sw_ppm;
        let phi = ph0 + ph1 * (frac - pivot_frac);
        for (n, dst) in fid.iter_mut().enumerate() {
            let t = n as f64 / sw_hz;
            let env = (-PI * fwhm * t).exp();
            *dst += Complex64::from_polar(area * env, 2.0 * PI * f_rel * t + phi);
        }
    }
    for hump in case["baseline_humps"].as_array().unwrap() {
        let h_ppm = hump["center_ppm"].as_f64().unwrap();
        let h_area = hump["area"].as_f64().unwrap();
        let h_fwhm = hump["fwhm_hz"].as_f64().unwrap();
        let f_rel = (h_ppm - center_ppm) * sfo1;
        for (n, dst) in fid.iter_mut().enumerate() {
            let t = n as f64 / sw_hz;
            let env = (-PI * h_fwhm * t).exp();
            *dst += Complex64::from_polar(h_area * env, 2.0 * PI * f_rel * t + ph0);
        }
    }

    let mut fft = FftCache::new();
    let spec_c = fft.bruker_spectrum(&fid, si);
    let cfg = AutoPhaseConfig {
        pulprog: case["pulprog"].as_str().unwrap().to_string(),
        solvent: case["solvent"].as_str().unwrap().to_string(),
        temp_k: Some(case["temp_k"].as_f64().unwrap()),
        offset_ppm,
        sw_hz,
        sf_mhz: sfo1,
        pivot_frac,
        force_method: None,
        water_mask_ppm: None,
    };
    let ap = auto_phase(&spec_c, &cfg);
    let gt = &case["ground_truth"];
    let ph0_err_deg = nmr_dsp::angle_diff_deg(ap.params.ph0_deg, gt["expected_ph0_deg"].as_f64().unwrap());
    let ph1_err_deg = ap.params.ph1_deg - gt["expected_ph1_deg"].as_f64().unwrap();

    let before_arpls = phase_real(&spec_c, ap.params);
    let mut after_arpls = before_arpls.clone();
    let bl = subtract_baseline_in_place(&mut after_arpls, BaselineMethod::default());
    let ppm: Vec<f64> = (0..si)
        .map(|k| offset_ppm - (k as f64 / si as f64) * sw_ppm)
        .collect();

    Ok(ArplsPanel {
        case_id: case["id"].as_str().unwrap_or("v6_hump").to_owned(),
        iterations: bl.iterations,
        ph0_err_deg,
        ph1_err_deg,
        ppm,
        before_arpls,
        estimated_baseline: bl.baseline,
        after_arpls,
    })
}

/// Export both raw 600-DPI `chem-render` molecule PNGs and exact Rust `nmr-dsp` parity data.
///
/// # Errors
/// Returns [`OracleError`] on I/O, RDKit, render, or DSP errors.
pub fn export_verification_artifacts(repo_root: &Path, out_dir: &Path) -> Result<(), OracleError> {
    v7_layout_render::export_acs_molecule_pngs(repo_root, out_dir)?;

    let oracle_root = repo_root.join("tests/oracle");
    let mut pipe = Pipeline1D::new();
    let export = NmrParityExport {
        bmse000427_1h: export_bmrb_panel(&oracle_root, "bmse000427_1H", &mut pipe)?,
        bmse012583_1h_baseopt: export_bmrb_panel(&oracle_root, "bmse012583_1H_baseopt", &mut pipe)?,
        arpls_hump: export_arpls_panel(&oracle_root)?,
    };

    let json_path = out_dir.join("nmr_parity_data.json");
    let payload = serde_json::to_vec(&export)?;
    std::fs::write(&json_path, payload).map_err(|e| OracleError::Io {
        path: json_path,
        source: e,
    })?;
    Ok(())
}
