//! V4 (`nmrglue` L2 < 1e-12) and V5 (real CC0 BMRB Bruker TopSpin `1r` parity) oracle tests.

use std::path::PathBuf;

use nmr_dsp::{
    Apodization, AutoPhaseConfig, AutoPhaseMethod, DspRecipe1D, FftCache, Pipeline1D,
    analyze_digital_filter, apply_apodization, auto_phase, phase_real, remove_dc_offset,
    remove_digital_filter_convdta,
};
use num_complex::Complex64;
use serde_json::Value;
use spectra_io::Bruker1D;

fn oracle_root() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../tests/oracle")
}

fn golden_v4() -> Value {
    let p = oracle_root().join("golden/v4_nmrglue_golden.json");
    serde_json::from_str(&std::fs::read_to_string(p).expect("v4 golden")).expect("json")
}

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
    assert_eq!(a.len(), b.len());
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

#[test]
#[allow(clippy::too_many_lines)]
fn v4_nmrglue_dsp_parity_under_1e_12_across_all_bmrb_fixtures() {
    let g = golden_v4();
    let tol_l2 = f(&g["tolerances"]["dsp_relative_l2"]);
    let fixtures = g["fixtures"].as_array().unwrap();
    assert_eq!(fixtures.len(), 7);

    let mut fft = FftCache::new();
    let mut assertions = 0usize;

    for fx in fixtures {
        let id = fx["fixture_id"].as_str().unwrap();
        let exp = Bruker1D::read(oracle_root().join(fx["fixture_rel_path"].as_str().unwrap()))
            .unwrap_or_else(|e| panic!("{id}: {e}"));

        // 1. Digital filter decision + baseopt guard
        let df_meta = &fx["metadata"]["digital_filter"];
        let dec = analyze_digital_filter(&exp.acqus, &exp.fid);
        assert_eq!(dec.impulse_peak_idx as u64, df_meta["impulse_peak_idx_first_256"].as_u64().unwrap(), "{id} impulse_idx");
        assert_eq!(dec.baseopt_already_shifted, df_meta["baseopt_already_shifted"].as_bool().unwrap(), "{id} baseopt");
        assert!((dec.effective_grpdly - f(&df_meta["effective_grpdly"])).abs() < 1e-12, "{id} effective_grpdly");
        assertions += 3;

        // 2. remove_digital_filter (truncate=true AND truncate=false) vs nmrglue L2 < 1e-12
        let rdf_node = &fx["remove_digital_filter"];
        let rdf_trunc = remove_digital_filter_convdta(&exp.fid, dec.effective_grpdly, true, &mut fft);
        let rdf_exact = remove_digital_filter_convdta(&exp.fid, dec.effective_grpdly, false, &mut fft);

        for (label, got, node) in [
            ("trunc", &rdf_trunc, &rdf_node["truncate_true"]),
            ("exact", &rdf_exact, &rdf_node["truncate_false"]),
        ] {
            assert_eq!(got.len() as u64, node["complex_len"].as_u64().unwrap(), "{id} rdf {label} len");
            let norm_got = l2_complex(got);
            let norm_want = f(&node["l2_norm"]);
            assert!(
                rel_err(norm_got, norm_want) < tol_l2,
                "{id} rdf {label} L2 drift: got={norm_got} want={norm_want} rel={}",
                rel_err(norm_got, norm_want)
            );
            for cp in node["checkpoints"].as_array().unwrap() {
                let idx = cp["idx"].as_u64().unwrap() as usize;
                let want = Complex64::new(f(&cp["re"]), f(&cp["im"]));
                let err = (got[idx] - want).norm() / norm_want.max(1.0);
                assert!(err < tol_l2, "{id} rdf {label}[{idx}]: got={} want={} err={err}", got[idx], want);
                assertions += 2;
            }
            assertions += 2;
        }

        // 3. Deterministic f64 reference pipeline (DC tail 1/8 -> EM -> ZF -> nmrglue FFT & Bruker IFFT)
        let dsp = &fx["dsp_reference_pipeline"];
        let mut fid_dc = rdf_trunc.clone();
        let dc_rep = remove_dc_offset(&mut fid_dc, false);
        let dc_node = &dsp["dc_tail_eighth"];
        assert_eq!(dc_rep.tail_points as u64, dc_node["tail_points"].as_u64().unwrap());
        let dc_norm_want = f(&dc_node["l2_norm"]);
        assert!(rel_err(l2_complex(&fid_dc), dc_norm_want) < tol_l2, "{id} dc l2");
        assert!((dc_rep.mean.re - f(&dc_node["mean_re"])).abs() <= tol_l2 * dc_norm_want.max(1.0));
        assert!((dc_rep.mean.im - f(&dc_node["mean_im"])).abs() <= tol_l2 * dc_norm_want.max(1.0));
        assertions += 4;

        let em_node = &dsp["em_apodize"];
        let lb_hz = f(&em_node["lb_hz"]);
        let mut fid_em = fid_dc;
        apply_apodization(&mut fid_em, exp.acqus.sw_hz, Apodization::Em { lb_hz });
        let em_norm_want = f(&em_node["l2_norm"]);
        assert!(rel_err(l2_complex(&fid_em), em_norm_want) < tol_l2, "{id} em l2");
        for cp in em_node["checkpoints"].as_array().unwrap() {
            let idx = cp["idx"].as_u64().unwrap() as usize;
            let want = Complex64::new(f(&cp["re"]), f(&cp["im"]));
            let err = (fid_em[idx] - want).norm() / em_norm_want.max(1.0);
            assert!(err < tol_l2, "{id} em[{idx}]: err={err}");
            assertions += 2;
        }

        let si = dsp["zf_fft_nmrglue"]["si"].as_u64().unwrap() as usize;
        let ng_fft = fft.nmrglue_spectrum(&fid_em, si);
        let ng_norm_want = f(&dsp["zf_fft_nmrglue"]["l2_norm"]);
        assert!(rel_err(l2_complex(&ng_fft), ng_norm_want) < tol_l2, "{id} ng_fft l2");
        for cp in dsp["zf_fft_nmrglue"]["checkpoints"].as_array().unwrap() {
            let idx = cp["idx"].as_u64().unwrap() as usize;
            let want = Complex64::new(f(&cp["re"]), f(&cp["im"]));
            let err = (ng_fft[idx] - want).norm() / ng_norm_want.max(1.0);
            assert!(err < tol_l2, "{id} ng_fft[{idx}]: err={err}");
            assertions += 2;
        }

        let br_ifft = fft.bruker_spectrum(&fid_em, si);
        let br_norm_want = f(&dsp["zf_ifft_bruker_ordered"]["l2_norm"]);
        assert!(rel_err(l2_complex(&br_ifft), br_norm_want) < tol_l2, "{id} bruker_ifft l2");
        for cp in dsp["zf_ifft_bruker_ordered"]["checkpoints"].as_array().unwrap() {
            let idx = cp["idx"].as_u64().unwrap() as usize;
            let want = Complex64::new(f(&cp["re"]), f(&cp["im"]));
            let err = (br_ifft[idx] - want).norm() / br_norm_want.max(1.0);
            assert!(err < tol_l2, "{id} bruker_ifft[{idx}]: err={err}");
            assertions += 2;
        }
    }

    eprintln!("nmr-dsp V4 nmrglue parity assertions passed: {assertions}");
    assert!(assertions > 1500);
}

#[test]
fn v5_topspin_1r_mode_b_parity_and_blake3_cache() {
    let g = golden_v4();
    let fixtures = g["fixtures"].as_array().unwrap();
    let mut pipe = Pipeline1D::new();

    for fx in fixtures {
        let id = fx["fixture_id"].as_str().unwrap();
        let exp = Bruker1D::read(oracle_root().join(fx["fixture_rel_path"].as_str().unwrap())).unwrap();
        let recipe = DspRecipe1D::topspin_mode_b(&exp);

        let proc1 = pipe.process_bruker(&exp, &recipe).unwrap();
        assert_eq!(proc1.cache_hits, 0);

        // Second run with modified phase MUST hit both td_cache and freq_cache (zero re-FFT!)
        let mut recipe2 = recipe.clone();
        recipe2.manual_phase = Some(nmr_dsp::PhaseParams {
            ph0_deg: proc1.phase.ph0_deg + 5.0,
            ph1_deg: proc1.phase.ph1_deg,
            pivot_frac: 0.0,
        });
        let proc2 = pipe.process_bruker(&exp, &recipe2).unwrap();
        assert_eq!(proc2.cache_hits, 2, "{id} should hit both td and freq BLAKE3 caches");

        // Compare Mode B output to golden Mode B checkpoints (< 1e-12) AND real TopSpin 1r
        let mb_node = &fx["dsp_reference_pipeline"]["topspin_mode_b_efp_vs_1r"];
        let norm_want = f(&mb_node["l2_norm"]);
        assert!(rel_err(l2_real(&proc1.real), norm_want) < 1e-12, "{id} mode B l2");
        for cp in mb_node["checkpoints"].as_array().unwrap() {
            let idx = cp["idx"].as_u64().unwrap() as usize;
            let want = f(&cp["val"]);
            assert!(
                (proc1.real[idx] - want).abs() <= 1e-12 * norm_want.max(1.0),
                "{id} mode B[{idx}]: got={} want={want}",
                proc1.real[idx]
            );
        }

        let p1r = &exp.processed.as_ref().unwrap().real;
        let r = pearson_r(&proc1.real, p1r);
        let want_r = f(&mb_node["pearson_r"]);
        assert!((r - want_r).abs() < 1e-10, "{id} pearson r={r} vs golden {want_r}");

        // Clean BC_mod=0 fixtures hit r > 0.99999!
        if matches!(id, "bmse000001_13C" | "bmse000427_1H") {
            assert!(r > 0.999_99, "{id} TopSpin 1r parity expected r > 0.99999, got {r}");
        }
        if id == "bmse012583_1H_baseopt" {
            assert_eq!(exp.acqus.digmod, 3);
            assert!(!proc1.digital_filter.baseopt_already_shifted);
            assert!((proc1.digital_filter.effective_grpdly - 76.0).abs() < 1e-12);
            assert!(r > 0.998, "bmse012583_1H_baseopt r={r}");
        }
    }
}

#[test]
fn v5_bmrb_dept135_dispatches_wing_symmetry_and_preserves_ch_ch2_polarity() {
    let exp = Bruker1D::read(oracle_root().join("fixtures/bmrb/bmse000427_DEPT135")).unwrap();
    let mut pipe = Pipeline1D::new();
    let mut recipe = DspRecipe1D::topspin_mode_b(&exp);
    recipe.manual_phase = None; // Exercise automatic DEPT-135 dispatch!
    let proc = pipe.process_bruker(&exp, &recipe).unwrap();

    let ap = proc.auto_phase.expect("auto phase ran");
    assert_eq!(ap.method, AutoPhaseMethod::WingSymmetry);

    // Per-peak polarity vs TopSpin's own phased 1r (golden top peaks with |val| >= 15% of max):
    // a global 180 deg flip would satisfy the mixed-sign check below, but fails here.
    let golden = golden_v4();
    let fx = golden["fixtures"]
        .as_array()
        .unwrap()
        .iter()
        .find(|x| x["fixture_id"] == "bmse000427_DEPT135")
        .unwrap();
    let peaks = fx["pdata_1r"]["top10_peaks"].as_array().unwrap();
    let vmax = peaks.iter().map(|p| f(&p["val"]).abs()).fold(0.0_f64, f64::max);
    let n = proc.real.len();
    let mut checked = 0;
    for p in peaks.iter().filter(|p| f(&p["val"]).abs() >= 0.15 * vmax) {
        let ppm = f(&p["ppm"]);
        let k = ((proc.offset_ppm - ppm) / proc.sw_ppm * n as f64).round() as usize;
        let (lo, hi) = (k.saturating_sub(4), (k + 5).min(n));
        let local = proc.real[lo..hi].iter().copied().max_by(|a, b| a.abs().total_cmp(&b.abs())).unwrap();
        assert_eq!(
            local.signum(),
            f(&p["val"]).signum(),
            "DEPT-135 polarity at {ppm:.2} ppm: ours {local:.3e}, TopSpin {:.3e}",
            f(&p["val"])
        );
        checked += 1;
    }
    assert!(checked >= 6, "expected >= 6 strong DEPT peaks, got {checked}");

    // Verify genuine mixed polarity (strong positive CH and strong negative CH2 peaks!)
    let mn = proc.real.iter().copied().fold(f64::INFINITY, f64::min);
    let mx = proc.real.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    assert!(mx > 0.0 && mn < -0.10 * mx, "DEPT-135 must preserve negative CH2 peaks: min={mn}, max={mx}");

    // Also verify direct auto_phase API call preserves both positive and negative peaks
    let pr = exp.procs().unwrap();
    let ap2 = auto_phase(
        &proc.freq_complex,
        &AutoPhaseConfig {
            pulprog: exp.acqus.pulprog.clone(),
            solvent: exp.acqus.solvent.clone(),
            temp_k: exp.acqus.te_kelvin,
            offset_ppm: pr.offset_ppm,
            sw_hz: pr.sw_p_hz,
            sf_mhz: pr.sf,
            pivot_frac: 0.0,
            force_method: None,
            water_mask_ppm: None,
        },
    );
    let r2 = phase_real(&proc.freq_complex, ap2.params);
    let mn2 = r2.iter().copied().fold(f64::INFINITY, f64::min);
    let mx2 = r2.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    assert!(mx2 > 0.0 && mn2 < -0.10 * mx2);
}
