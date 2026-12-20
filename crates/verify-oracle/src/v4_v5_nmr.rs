//! V4 (`nmrglue` golden + live Python `.venv-oracle` cross-check) and V5 (real CC0 BMRB
//! Bruker TopSpin `1r` parity) oracle suites.

use std::collections::BTreeMap;
use std::path::Path;
use std::process::Command;

use nmr_dsp::{
    Apodization, AutoPhaseMethod, DspRecipe1D, FftCache, Pipeline1D, analyze_digital_filter,
    apply_apodization, remove_dc_offset, remove_digital_filter_convdta,
};
use num_complex::Complex64;
use serde_json::Value;
use spectra_io::{BRUKER_DSPFVS_TABLE, Bruker1D, ByteOrder, SampleType, dspfvs_group_delay};

use crate::{OracleError, SuiteReport};

fn f(v: &Value) -> f64 {
    v.as_f64().unwrap_or_else(|| panic!("expected f64: {v}"))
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
    num / (da.sqrt() * db.sqrt())
}

/// Run V4 offline deterministic `nmrglue` golden suite across all 7 BMRB fixtures & 75 DSPFVS rows.
///
/// # Errors
/// Returns [`OracleError`] on missing oracle files or JSON parse failure.
#[allow(clippy::too_many_lines)]
pub fn run_v4_nmrglue_golden(oracle_root: &Path) -> Result<SuiteReport, OracleError> {
    let path = oracle_root.join("golden/v4_nmrglue_golden.json");
    let raw = std::fs::read_to_string(&path).map_err(|e| OracleError::Io { path, source: e })?;
    let g: Value = serde_json::from_str(&raw)?;
    let tol_ppm = f(&g["tolerances"]["ppm_axis_abs_diff_ppm"]);
    let tol_l2 = f(&g["tolerances"]["dsp_relative_l2"]);

    let mut assertions = 0usize;
    let mut failures: Vec<String> = Vec::new();
    let mut max_rel_l2 = 0.0_f64;
    let mut max_ppm_err = 0.0_f64;

    // 1. All 75 Bruker DSPFVS 10-13 lookup table entries bit-exact
    let table = g["bruker_dspfvs_table"]
        .as_object()
        .ok_or_else(|| OracleError::Schema("v4 missing bruker_dspfvs_table".into()))?;
    for (dspfvs, decims) in table {
        for (decim, val) in decims.as_object().unwrap() {
            let d: i64 = dspfvs.parse().unwrap();
            let m: i64 = decim.parse().unwrap();
            match dspfvs_group_delay(d, m) {
                Some(v) if v.to_bits() == f(val).to_bits() => {}
                other => failures.push(format!("DSPFVS {d} DECIM {m}: got {other:?} want {}", f(val))),
            }
            assertions += 1;
        }
    }
    if BRUKER_DSPFVS_TABLE.len() != 75 {
        failures.push(format!("expected 75 DSPFVS rows, got {}", BRUKER_DSPFVS_TABLE.len()));
    }
    assertions += 1;

    // 2. All 7 BMRB fixtures: raw FID bit-exact, ppm axis < 1e-12, rdf/DC/EM/FFT L2 < 1e-12
    let mut fft = FftCache::new();
    let fixtures = g["fixtures"]
        .as_array()
        .ok_or_else(|| OracleError::Schema("v4 missing fixtures array".into()))?;

    for fx in fixtures {
        let id = fx["fixture_id"].as_str().unwrap_or("?");
        let exp = Bruker1D::read(oracle_root.join(fx["fixture_rel_path"].as_str().unwrap()))?;
        let pr = exp.procs().ok_or_else(|| OracleError::Schema(format!("{id}: missing procs")))?;

        // Metadata checks
        let a = &fx["metadata"]["acqus"];
        let dtypa_code = match exp.acqus.dtypa {
            SampleType::I32 => 0,
            SampleType::F32 => 1,
            SampleType::F64 => 2,
        };
        if dtypa_code != a["DTYPA"].as_i64().unwrap()
            || i64::from(exp.acqus.bytorda == ByteOrder::Big) != a["BYTORDA"].as_i64().unwrap()
            || i64::from(exp.acqus.nc) != a["NC"].as_i64().unwrap()
            || i64::from(pr.nc_proc) != fx["metadata"]["procs"]["NC_proc"].as_i64().unwrap()
        {
            failures.push(format!("{id}: metadata DTYPA/BYTORDA/NC/NC_proc mismatch"));
        }
        assertions += 4;

        // Raw FID bit-exact sample diff == 0.0
        for cp in fx["raw_fid"]["checkpoints"].as_array().unwrap() {
            let i = cp["idx"].as_u64().unwrap() as usize;
            if (exp.fid[i].re - f(&cp["re"])).abs() != 0.0 || (exp.fid[i].im - f(&cp["im"])).abs() != 0.0 {
                failures.push(format!("{id}: raw FID sample diff != 0.0 at idx {i}"));
            }
            assertions += 2;
        }

        // ppm axis < 1e-12 ppm
        let uc = exp.nmrglue_uc().unwrap();
        for cp in fx["ppm_axis"]["nmrglue_uc_checkpoints"].as_array().unwrap() {
            let idx = cp["idx"].as_f64().unwrap();
            let err = (uc.ppm(idx) - f(&cp["ppm"])).abs();
            max_ppm_err = max_ppm_err.max(err);
            if err >= tol_ppm {
                failures.push(format!("{id}: ppm drift {err:.2e} >= {tol_ppm:.2e} at {idx}"));
            }
            assertions += 1;
        }
        let first_err = (pr.ppm_at(0.0) - f(&fx["ppm_axis"]["procs_si_first_ppm"])).abs();
        let last_err = (pr.ppm_at((pr.si - 1) as f64) - f(&fx["ppm_axis"]["procs_si_last_ppm"])).abs();
        max_ppm_err = max_ppm_err.max(first_err).max(last_err);
        if first_err >= tol_ppm || last_err >= tol_ppm {
            failures.push(format!("{id}: procs ppm endpoint drift"));
        }
        assertions += 2;

        // remove_digital_filter (truncate=true/false), DC, EM, ZF+FFT L2 < 1e-12
        let dec = analyze_digital_filter(&exp.acqus, &exp.fid);
        let rdf_t = remove_digital_filter_convdta(&exp.fid, dec.effective_grpdly, true, &mut fft);
        let rdf_e = remove_digital_filter_convdta(&exp.fid, dec.effective_grpdly, false, &mut fft);

        for (lbl, got, node) in [
            ("rdf_trunc", &rdf_t, &fx["remove_digital_filter"]["truncate_true"]),
            ("rdf_exact", &rdf_e, &fx["remove_digital_filter"]["truncate_false"]),
        ] {
            let e = rel_err(l2_complex(got), f(&node["l2_norm"]));
            max_rel_l2 = max_rel_l2.max(e);
            if e >= tol_l2 {
                failures.push(format!("{id} {lbl} L2 rel err {e:.2e} >= {tol_l2:.2e}"));
            }
            let norm_w = f(&node["l2_norm"]).max(1.0);
            for cp in node["checkpoints"].as_array().unwrap() {
                let i = cp["idx"].as_u64().unwrap() as usize;
                let want = Complex64::new(f(&cp["re"]), f(&cp["im"]));
                let ce = (got[i] - want).norm() / norm_w;
                max_rel_l2 = max_rel_l2.max(ce);
                if ce >= tol_l2 {
                    failures.push(format!("{id} {lbl}[{i}] err {ce:.2e}"));
                }
                assertions += 2;
            }
            assertions += 1;
        }

        let dsp = &fx["dsp_reference_pipeline"];
        let mut fid_work = rdf_t;
        let _ = remove_dc_offset(&mut fid_work, false);
        let dc_e = rel_err(l2_complex(&fid_work), f(&dsp["dc_tail_eighth"]["l2_norm"]));
        max_rel_l2 = max_rel_l2.max(dc_e);
        if dc_e >= tol_l2 {
            failures.push(format!("{id} dc L2 err {dc_e:.2e}"));
        }

        let lb_hz = f(&dsp["em_apodize"]["lb_hz"]);
        apply_apodization(&mut fid_work, exp.acqus.sw_hz, Apodization::Em { lb_hz });
        let em_e = rel_err(l2_complex(&fid_work), f(&dsp["em_apodize"]["l2_norm"]));
        max_rel_l2 = max_rel_l2.max(em_e);
        if em_e >= tol_l2 {
            failures.push(format!("{id} em L2 err {em_e:.2e}"));
        }

        let si = dsp["zf_fft_nmrglue"]["si"].as_u64().unwrap() as usize;
        let ng_fft = fft.nmrglue_spectrum(&fid_work, si);
        let ng_e = rel_err(l2_complex(&ng_fft), f(&dsp["zf_fft_nmrglue"]["l2_norm"]));
        max_rel_l2 = max_rel_l2.max(ng_e);
        if ng_e >= tol_l2 {
            failures.push(format!("{id} ng_fft L2 err {ng_e:.2e}"));
        }
        let br_ifft = fft.bruker_spectrum(&fid_work, si);
        let br_e = rel_err(l2_complex(&br_ifft), f(&dsp["zf_ifft_bruker_ordered"]["l2_norm"]));
        max_rel_l2 = max_rel_l2.max(br_e);
        if br_e >= tol_l2 {
            failures.push(format!("{id} bruker_ifft L2 err {br_e:.2e}"));
        }
        assertions += 4;
    }

    let mut metrics = BTreeMap::new();
    metrics.insert("fixtures_verified".into(), fixtures.len().to_string());
    metrics.insert("dspfvs_entries_verified".into(), "75".into());
    metrics.insert("max_dsp_rel_l2".into(), format!("{max_rel_l2:.2e}"));
    metrics.insert("max_ppm_axis_err".into(), format!("{max_ppm_err:.2e}"));

    Ok(SuiteReport {
        suite: "V4_nmrglue_golden".into(),
        passed: failures.is_empty(),
        assertions,
        failures,
        metrics,
    })
}

/// Run a live `.venv-oracle/bin/python` `nmrglue` cross-check against Rust `spectra-io` + `nmr-dsp`
/// on the BMRB fixtures (verifies live `nmrglue.bruker.read` + `remove_digital_filter` L2 < 1e-12).
///
/// # Errors
/// Returns [`OracleError`] on subprocess or parsing errors.
pub fn run_v4_live_python_nmrglue(repo_root: &Path) -> Result<SuiteReport, OracleError> {
    let py = repo_root.join(".venv-oracle/bin/python");
    let oracle_root = repo_root.join("tests/oracle");
    if !py.is_file() {
        return Err(OracleError::Schema(format!(
            "live Python oracle env missing at {}",
            py.display()
        )));
    }

    let script = r#"
import json, sys, warnings, nmrglue as ng, numpy as np
from pathlib import Path
root = Path(sys.argv[1]) / "fixtures" / "bmrb"
out = []
for d in sorted(p for p in root.iterdir() if p.is_dir()):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        dic, fid = ng.bruker.read(str(d), read_pulseprogram=False)
        _, p1r = ng.bruker.read_pdata(str(d / "pdata" / "1"), scale_data=True)
    fid = np.asarray(fid, dtype=np.complex128)
    digmod = int(dic["acqus"].get("DIGMOD", 0))
    rdf = fid if digmod == 0 else np.asarray(ng.bruker.remove_digital_filter(dic, fid, truncate=True), dtype=np.complex128)
    out.append({
        "id": d.name,
        "fid_len": len(fid),
        "fid_l2": float(np.linalg.norm(fid)),
        "fid_0_re": float(fid[0].real),
        "fid_mid_re": float(fid[len(fid)//2].real),
        "rdf_len": len(rdf),
        "rdf_l2": float(np.linalg.norm(rdf)),
        "p1r_l2": float(np.linalg.norm(p1r)),
    })
print(json.dumps(out))
"#;

    let output = Command::new(&py)
        .env("PYTHONDONTWRITEBYTECODE", "1")
        .arg("-c")
        .arg(script)
        .arg(&oracle_root)
        .output()
        .map_err(|e| OracleError::Io { path: py, source: e })?;

    if !output.status.success() {
        return Err(OracleError::Subprocess(
            String::from_utf8_lossy(&output.stderr).into_owned(),
        ));
    }

    let rows: Vec<Value> = serde_json::from_slice(&output.stdout)?;
    let mut fft = FftCache::new();
    let mut assertions = 0usize;
    let mut failures: Vec<String> = Vec::new();
    let mut max_rel_l2 = 0.0_f64;

    for row in &rows {
        let id = row["id"].as_str().unwrap();
        let exp = Bruker1D::read(oracle_root.join("fixtures/bmrb").join(id))?;
        let dec = analyze_digital_filter(&exp.acqus, &exp.fid);
        let rdf = remove_digital_filter_convdta(&exp.fid, dec.effective_grpdly, true, &mut fft);
        let p1r = &exp.processed.as_ref().unwrap().real;

        if exp.fid.len() as u64 != row["fid_len"].as_u64().unwrap()
            || rdf.len() as u64 != row["rdf_len"].as_u64().unwrap()
        {
            failures.push(format!("{id}: live nmrglue len mismatch"));
        }
        if (exp.fid[0].re - f(&row["fid_0_re"])).abs() != 0.0
            || (exp.fid[exp.fid.len() / 2].re - f(&row["fid_mid_re"])).abs() != 0.0
        {
            failures.push(format!("{id}: live nmrglue raw sample diff != 0.0"));
        }
        let e_fid = rel_err(l2_complex(&exp.fid), f(&row["fid_l2"]));
        let e_rdf = rel_err(l2_complex(&rdf), f(&row["rdf_l2"]));
        let e_1r = rel_err(l2_real(p1r), f(&row["p1r_l2"]));
        max_rel_l2 = max_rel_l2.max(e_fid).max(e_rdf).max(e_1r);
        if e_fid >= 1e-12 || e_rdf >= 1e-12 || e_1r >= 1e-12 {
            failures.push(format!(
                "{id}: live nmrglue L2 drift fid={e_fid:.2e} rdf={e_rdf:.2e} 1r={e_1r:.2e}"
            ));
        }
        assertions += 7;
    }

    let mut metrics = BTreeMap::new();
    metrics.insert("live_fixtures_verified".into(), rows.len().to_string());
    metrics.insert("max_live_rel_l2".into(), format!("{max_rel_l2:.2e}"));

    Ok(SuiteReport {
        suite: "V4_live_python_nmrglue".into(),
        passed: failures.is_empty(),
        assertions,
        failures,
        metrics,
    })
}

/// Run V5 real CC0 BMRB TopSpin `1r` parity suite across all 7 BMRB fixtures.
///
/// # Errors
/// Returns [`OracleError`] on I/O or JSON errors.
pub fn run_v5_bmrb_topspin(oracle_root: &Path) -> Result<SuiteReport, OracleError> {
    let path = oracle_root.join("golden/v4_nmrglue_golden.json");
    let raw = std::fs::read_to_string(&path).map_err(|e| OracleError::Io { path, source: e })?;
    let g: Value = serde_json::from_str(&raw)?;
    let fixtures = g["fixtures"]
        .as_array()
        .ok_or_else(|| OracleError::Schema("v5 missing fixtures array".into()))?;

    let mut pipe = Pipeline1D::new();
    let mut assertions = 0usize;
    let mut failures: Vec<String> = Vec::new();
    let mut metrics = BTreeMap::new();

    for fx in fixtures {
        let id = fx["fixture_id"].as_str().unwrap_or("?");
        let exp = Bruker1D::read(oracle_root.join(fx["fixture_rel_path"].as_str().unwrap()))?;
        let recipe = DspRecipe1D::topspin_mode_b(&exp);
        let proc = pipe.process_bruker(&exp, &recipe)?;

        let p1r = &exp.processed.as_ref().unwrap().real;
        let r = pearson_r(&proc.real, p1r);
        let want_r = f(&fx["dsp_reference_pipeline"]["topspin_mode_b_efp_vs_1r"]["pearson_r"]);
        metrics.insert(format!("r_{id}"), format!("{r:.7}"));

        if (r - want_r).abs() >= 1e-10 {
            failures.push(format!("{id}: Pearson r={r:.9} != golden {want_r:.9}"));
        }
        assertions += 1;

        if matches!(id, "bmse000001_13C" | "bmse000427_1H") {
            if r <= 0.999_99 {
                failures.push(format!("{id}: expected TopSpin 1r r > 0.99999, got {r:.9}"));
            }
            assertions += 1;
        }
        if id == "bmse012583_1H_baseopt" {
            if exp.acqus.dtypa != SampleType::F64
                || exp.acqus.digmod != 3
                || proc.digital_filter.baseopt_already_shifted
                || (proc.digital_filter.effective_grpdly - 76.0).abs() > 1e-12
            {
                failures.push(format!("{id}: baseopt DIGMOD=3 / DTYPA=2 guard check failed"));
            }
            assertions += 4;
        }
        if id == "bmse000427_DEPT135" {
            let mut auto_recipe = recipe.clone();
            auto_recipe.manual_phase = None;
            let ap_proc = pipe.process_bruker(&exp, &auto_recipe)?;
            let method = ap_proc.auto_phase.map(|a| a.method);
            let mn = ap_proc.real.iter().copied().fold(f64::INFINITY, f64::min);
            let mx = ap_proc.real.iter().copied().fold(f64::NEG_INFINITY, f64::max);
            if method != Some(AutoPhaseMethod::WingSymmetry) || mn >= -0.10 * mx {
                failures.push(format!(
                    "{id}: DEPT-135 WingSymmetry polarity check failed (method={method:?}, min={mn}, max={mx})"
                ));
            }
            assertions += 2;
        }

        // Verify BLAKE3 stage cache hits on a phase-only change
        let mut tweaked = recipe;
        tweaked.manual_phase = Some(nmr_dsp::PhaseParams {
            ph0_deg: proc.phase.ph0_deg + 1.0,
            ph1_deg: proc.phase.ph1_deg,
            pivot_frac: 0.0,
        });
        let proc2 = pipe.process_bruker(&exp, &tweaked)?;
        if proc2.cache_hits != 2 {
            failures.push(format!("{id}: expected 2 BLAKE3 cache hits, got {}", proc2.cache_hits));
        }
        assertions += 1;
    }

    Ok(SuiteReport {
        suite: "V5_bmrb_topspin_1r".into(),
        passed: failures.is_empty(),
        assertions,
        failures,
        metrics,
    })
}
