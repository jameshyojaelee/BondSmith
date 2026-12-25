//! V4/V5 oracle: Bruker 1D reader vs live-nmrglue golden vectors and pinned SHA-256 manifest.

use std::path::PathBuf;

use serde_json::Value;
use spectra_io::{BRUKER_DSPFVS_TABLE, Bruker1D, ByteOrder, GroupDelaySource, SampleType, sha256_hex};

fn oracle_root() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../tests/oracle")
}

fn golden() -> Value {
    let p = oracle_root().join("golden/v4_nmrglue_golden.json");
    serde_json::from_str(&std::fs::read_to_string(p).expect("golden")).expect("json")
}

fn f(v: &Value) -> f64 {
    v.as_f64().unwrap_or_else(|| panic!("not a number: {v}"))
}

fn rel_close(a: f64, b: f64, tol: f64) -> bool {
    (a - b).abs() <= tol * b.abs().max(1e-300)
}

fn l2(z: &[num_complex::Complex64]) -> f64 {
    z.iter().map(|c| c.norm_sqr()).sum::<f64>().sqrt()
}

fn source_label(s: GroupDelaySource) -> String {
    match s {
        GroupDelaySource::AnalogDigmod0 => "analog_digmod_0".into(),
        GroupDelaySource::AcqusGrpdly => "acqus_grpdly".into(),
        GroupDelaySource::DspfvsTable { dspfvs, decim } => format!("dspfvs_{dspfvs}_decim_{decim}"),
        GroupDelaySource::DspfvsNoCorrection | GroupDelaySource::Unresolved => "none".into(),
    }
}

#[test]
fn dspfvs_table_has_75_exact_entries() {
    let g = golden();
    let table = g["bruker_dspfvs_table"].as_object().unwrap();
    let mut n = 0;
    for (dspfvs, decims) in table {
        for (decim, val) in decims.as_object().unwrap() {
            let d: i64 = dspfvs.parse().unwrap();
            let m: i64 = decim.parse().unwrap();
            let ours = spectra_io::dspfvs_group_delay(d, m).expect("entry present");
            assert_eq!(ours.to_bits(), f(val).to_bits(), "DSPFVS {d} DECIM {m}");
            n += 1;
        }
    }
    assert_eq!(n, 75);
    assert_eq!(BRUKER_DSPFVS_TABLE.len(), 75);
    assert_eq!(g["summary"]["dsp_table_entries"].as_u64(), Some(75));
}

#[test]
fn raw_digests_match_pinned_manifest() {
    let manifest: Value = serde_json::from_str(
        &std::fs::read_to_string(oracle_root().join("manifest.json")).unwrap(),
    )
    .unwrap();
    let mut checked = 0;
    for fx in manifest["fixtures"]["bmrb"].as_array().unwrap() {
        let id = fx["id"].as_str().unwrap();
        let exp = Bruker1D::read(oracle_root().join("fixtures/bmrb").join(id)).unwrap();
        for file in fx["files"].as_array().unwrap() {
            let path = file["path"].as_str().unwrap();
            let want = file["sha256"].as_str().unwrap();
            if path.ends_with("/fid") {
                assert_eq!(exp.digests.fid_sha256, want, "{id} fid");
                checked += 1;
            } else if path.ends_with("/acqus") {
                assert_eq!(exp.digests.acqus_sha256, want, "{id} acqus");
                checked += 1;
            }
        }
        let mut both = std::fs::read(exp.dir.join("fid")).unwrap();
        both.extend(std::fs::read(exp.dir.join("acqus")).unwrap());
        assert_eq!(exp.digests.fid_acqus_sha256, sha256_hex(&both));
    }
    assert_eq!(checked, 14);
}

#[test]
#[allow(clippy::too_many_lines)]
fn all_bmrb_fixtures_match_nmrglue_golden() {
    let g = golden();
    let tol_ppm = f(&g["tolerances"]["ppm_axis_abs_diff_ppm"]);
    let fixtures = g["fixtures"].as_array().unwrap();
    assert_eq!(fixtures.len(), 7);
    let mut assertions = 0usize;
    for fx in fixtures {
        let id = fx["fixture_id"].as_str().unwrap();
        let exp = Bruker1D::read(oracle_root().join(fx["fixture_rel_path"].as_str().unwrap()))
            .unwrap_or_else(|e| panic!("{id}: {e}"));
        let a = &fx["metadata"]["acqus"];
        let acq = &exp.acqus;
        let dtypa = match acq.dtypa {
            SampleType::I32 => 0,
            SampleType::F32 => 1,
            SampleType::F64 => 2,
        };
        assert_eq!(dtypa, a["DTYPA"].as_i64().unwrap(), "{id} DTYPA");
        assert_eq!(i64::from(acq.bytorda == ByteOrder::Big), a["BYTORDA"].as_i64().unwrap());
        assert_eq!(i64::from(acq.nc), a["NC"].as_i64().unwrap(), "{id} NC");
        assert_eq!(acq.td as i64, a["TD"].as_i64().unwrap());
        assert_eq!(acq.sw_ppm, f(&a["SW"]));
        assert_eq!(acq.sw_hz, f(&a["SW_h"]));
        assert_eq!(acq.sfo1, f(&a["SFO1"]));
        assert_eq!(acq.bf1, f(&a["BF1"]));
        assert_eq!(acq.o1, f(&a["O1"]));
        assert_eq!(acq.o1p, f(&a["O1P"]), "{id} O1P");
        assert_eq!(acq.dspfvs, a["DSPFVS"].as_i64().unwrap());
        assert_eq!(acq.decim, a["DECIM"].as_i64().unwrap());
        assert_eq!(acq.grpdly, a["GRPDLY"].as_f64());
        assert_eq!(acq.digmod, a["DIGMOD"].as_i64().unwrap());
        assert_eq!(acq.aq_mod, a["AQ_mod"].as_i64().unwrap());
        assert_eq!(acq.nuc1, a["NUC1"].as_str().unwrap());
        assert_eq!(acq.solvent, a["SOLVENT"].as_str().unwrap());
        assert_eq!(acq.pulprog, a["PULPROG"].as_str().unwrap());
        assert_eq!(acq.te_kelvin, Some(f(&a["TE"])));
        assertions += 19;

        let p = &fx["metadata"]["procs"];
        let pr = exp.procs().expect("procs");
        assert_eq!(pr.si as i64, p["SI"].as_i64().unwrap());
        assert_eq!(i64::from(pr.bytordp == ByteOrder::Big), p["BYTORDP"].as_i64().unwrap());
        assert_eq!(i64::from(pr.nc_proc), p["NC_proc"].as_i64().unwrap(), "{id} NC_proc");
        assert_eq!(pr.sw_p_hz, f(&p["SW_p"]));
        assert_eq!(pr.sf, f(&p["SF"]));
        assert_eq!(pr.offset_ppm, f(&p["OFFSET"]));
        assert_eq!(pr.phc0, f(&p["PHC0"]));
        assert_eq!(pr.phc1, f(&p["PHC1"]));
        assert_eq!(pr.lb, f(&p["LB"]));
        assert_eq!(pr.wdw, p["WDW"].as_i64().unwrap());
        assert_eq!(pr.bc_mod, p["BC_mod"].as_i64().unwrap());
        assert_eq!(pr.pknl, p["PKNL"].as_bool().unwrap());
        assert_eq!(pr.fcor, f(&p["FCOR"]));
        assertions += 13;

        // Group delay resolution (parameter-only part).
        let df = &fx["metadata"]["digital_filter"];
        let (gd, src) = exp.group_delay();
        assert_eq!(gd, f(&df["resolved_grpdly"]), "{id} grpdly");
        assert_eq!(source_label(src), df["grpdly_source"].as_str().unwrap(), "{id} source");
        assertions += 2;

        // Raw FID: full stored length (incl. 1024-byte block padding), bit-exact samples.
        let rf = &fx["raw_fid"];
        assert_eq!(exp.fid.len() as u64, rf["complex_len"].as_u64().unwrap(), "{id} len");
        assert_eq!(acq.td_complex() as u64, rf["td_complex_len"].as_u64().unwrap());
        assert_eq!(exp.is_block_padded(), rf["is_1024b_padded_beyond_td"].as_bool().unwrap());
        for cp in rf["checkpoints"].as_array().unwrap() {
            let i = cp["idx"].as_u64().unwrap() as usize;
            assert_eq!((exp.fid[i].re - f(&cp["re"])).abs(), 0.0, "{id} fid re[{i}]");
            assert_eq!((exp.fid[i].im - f(&cp["im"])).abs(), 0.0, "{id} fid im[{i}]");
            assertions += 2;
        }
        assert!(rel_close(l2(&exp.fid), f(&rf["l2_norm"]), 1e-12), "{id} fid l2");
        assert!(rel_close(l2(&exp.fid_nc_scaled()), f(&rf["l2_norm_nc_scaled"]), 1e-12));
        assertions += 5;

        // ppm axes.
        let pa = &fx["ppm_axis"];
        let si = pr.si as f64;
        assert!((pr.ppm_at(0.0) - f(&pa["procs_si_first_ppm"])).abs() < tol_ppm);
        assert!((pr.ppm_at(si - 1.0) - f(&pa["procs_si_last_ppm"])).abs() < tol_ppm);
        assert!((pr.ppm_step() - f(&pa["procs_si_step_ppm"])).abs() < tol_ppm);
        let axis = pr.ppm_axis();
        assert!((axis[pr.si - 1] - f(&pa["procs_si_last_ppm"])).abs() < tol_ppm);
        let sim1_last = pr.offset_ppm - (pr.sw_p_hz / pr.sf);
        assert!((sim1_last - f(&pa["procs_sim1_last_ppm"])).abs() < tol_ppm);
        let uc = exp.nmrglue_uc().unwrap();
        for cp in pa["nmrglue_uc_checkpoints"].as_array().unwrap() {
            let i = cp["idx"].as_f64().unwrap();
            assert!((uc.ppm(i) - f(&cp["ppm"])).abs() < tol_ppm, "{id} uc ppm[{i}]");
            assertions += 1;
        }
        let (l, r) = acq.raw_ppm_limits();
        assert!((acq.carrier_ppm() - f(&pa["raw_acqus_center_ppm"])).abs() < tol_ppm);
        assert!((l - f(&pa["raw_acqus_left_ppm"])).abs() < tol_ppm);
        assert!((r - f(&pa["raw_acqus_right_ppm"])).abs() < tol_ppm);
        assert!((acq.sw_ppm_bf1() - f(&pa["raw_acqus_sw_ppm"])).abs() < tol_ppm);
        assertions += 9;

        // Processed 1r/1i with 2^NC_proc scaling (and BYTORDP independent of BYTORDA).
        let pd = &fx["pdata_1r"];
        let proc = exp.processed.as_ref().unwrap();
        assert_eq!(proc.real.len() as u64, pd["len"].as_u64().unwrap());
        let n2 = |v: &[f64]| v.iter().map(|x| x * x).sum::<f64>().sqrt();
        assert!(rel_close(n2(&proc.real), f(&pd["l2_norm_nc_proc_scaled"]), 1e-12), "{id} 1r");
        assert!(rel_close(n2(&proc.real_unscaled), f(&pd["l2_norm_unscaled"]), 1e-12));
        let mn = proc.real.iter().copied().fold(f64::INFINITY, f64::min);
        let mx = proc.real.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        assert_eq!(mn, f(&pd["min_val"]));
        assert_eq!(mx, f(&pd["max_val"]));
        let argmax = proc
            .real
            .iter()
            .enumerate()
            .fold((0, 0.0_f64), |(bi, bv), (i, v)| if v.abs() > bv { (i, v.abs()) } else { (bi, bv) })
            .0;
        assert_eq!(argmax as u64, pd["argmax_abs_idx"].as_u64().unwrap());
        for cp in pd["checkpoints"].as_array().unwrap() {
            let i = cp["idx"].as_u64().unwrap() as usize;
            assert_eq!(proc.real[i], f(&cp["val"]), "{id} 1r[{i}]");
            assertions += 1;
        }
        for pk in pd["top10_peaks"].as_array().unwrap() {
            let i = pk["idx"].as_u64().unwrap() as usize;
            assert_eq!(proc.real[i], f(&pk["val"]));
            assert!((pr.ppm_at(i as f64) - f(&pk["ppm"])).abs() < tol_ppm);
            assertions += 2;
        }
        if let Some(want) = pd["pdata_1i_l2_norm_scaled"].as_f64() {
            assert!(rel_close(n2(proc.imag.as_ref().unwrap()), want, 1e-12));
            assertions += 1;
        }
        assertions += 6;
    }
    eprintln!("spectra-io V4 reader assertions passed: {assertions}");
    assert!(assertions > 500);
}

#[test]
fn mixed_endianness_and_f64_fixtures_decode() {
    let root = oracle_root().join("fixtures/bmrb");
    let be = Bruker1D::read(root.join("bmse000427_1H")).unwrap();
    assert_eq!(be.acqus.bytorda, ByteOrder::Big);
    assert_eq!(be.procs().unwrap().bytordp, ByteOrder::Little);
    let f64fid = Bruker1D::read(root.join("bmse012583_1H_baseopt")).unwrap();
    assert_eq!(f64fid.acqus.dtypa, SampleType::F64);
    assert_eq!(f64fid.acqus.digmod, 3);
    assert_eq!(f64fid.fid_scale(), 1.0);
    let padded = Bruker1D::read(root.join("bmse000001_1H")).unwrap();
    assert_eq!(padded.acqus.td, 19478);
    assert_eq!(padded.fid.len(), 9856);
    assert_eq!(padded.fid_td().len(), 9739);
    assert!(padded.fid[9739..].iter().all(|z| z.re == 0.0 && z.im == 0.0));
    assert_eq!(padded.acqus.nc, -6);
    assert_eq!(padded.procs().unwrap().nc_proc, -7);
}

#[test]
fn lazy_pdata_and_single_pass_digests_match_eager_read() {
    let dir = oracle_root().join("fixtures/bmrb/bmse000001_1H");
    let eager = Bruker1D::read(&dir).unwrap();
    let mut fast = Bruker1D::read_fast(&dir).unwrap();

    // Digests, FID, acqus, and lightweight procs metadata match eagerly loaded experiment.
    assert_eq!(fast.digests, eager.digests);
    assert_eq!(fast.fid, eager.fid);
    assert_eq!(fast.acqus, eager.acqus);
    assert!(fast.processed.is_none(), "read_fast must defer 1r/1i decode when fid exists");
    assert!(fast.pdata_1r_available(), "pdata_1r_available must stay accurate before lazy decode");
    assert_eq!(fast.procs(), eager.procs(), "procs metadata must stay available before lazy decode");

    // Materialize pdata on demand and verify full equality with eager read.
    let loaded = fast.load_pdata_if_needed().unwrap().expect("lazy pdata loaded");
    assert_eq!(loaded, eager.processed.as_ref().unwrap());
    assert_eq!(fast, eager);

    // Calling load_pdata_if_needed a second time is a cheap no-op returning the same slice.
    assert!(fast.load_pdata_if_needed().unwrap().is_some());

    // Processed-1r-only folder (without raw fid) still loads pdata eagerly under read_fast!
    let tmp = std::env::temp_dir().join(format!("bondsmith-fast-1r-only-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&tmp);
    let p1 = tmp.join("pdata").join("1");
    std::fs::create_dir_all(&p1).unwrap();
    std::fs::copy(dir.join("acqus"), tmp.join("acqus")).unwrap();
    std::fs::copy(dir.join("pdata/1/procs"), p1.join("procs")).unwrap();
    std::fs::copy(dir.join("pdata/1/1r"), p1.join("1r")).unwrap();
    let fast_1r = Bruker1D::read_fast(&tmp).unwrap();
    assert!(!fast_1r.has_fid());
    assert!(fast_1r.pdata_1r_available());
    assert!(fast_1r.processed.is_some());
    assert_eq!(
        fast_1r.processed.as_ref().unwrap().real,
        eager.processed.as_ref().unwrap().real
    );
    let _ = std::fs::remove_dir_all(&tmp);
}

#[test]
fn extended_acqus_and_procs_metadata_parses_with_serde_default_backwards_compat() {
    use spectra_io::ParamSet;
    use spectra_io::bruker::{AcqusParams, BrukerAcqParams};

    // 1. Real BMRB bmse000001_1H fixture: D[1]=2 s, derived AQ, TE=298.16 K, SPOFFS(32), CNST[21]=1, SF & derived SR.
    let dir = oracle_root().join("fixtures/bmrb/bmse000001_1H");
    let exp = Bruker1D::read(&dir).unwrap();
    let ext = &exp.acq_params;
    assert_eq!(ext.bf1_mhz, 499.84);
    assert_eq!(ext.d1_s, Some(2.0));
    let expected_aq = 19478.0 / (2.0 * 6493.50649350649);
    assert!((ext.aq_s.unwrap() - expected_aq).abs() < 1e-12);
    assert_eq!(ext.te_k, Some(298.16));
    assert!(
        ext.fq1list_hz.is_empty(),
        "placeholder <freqlist> without companion file must yield empty fq1list_hz"
    );
    assert_eq!(ext.spoffs_hz.len(), 32);
    assert!(ext.spoffs_hz.iter().all(|&v| v == 0.0));
    assert_eq!(ext.cnst21_ppm, Some(1.0));
    assert_eq!(ext.sf_mhz, Some(499.839931909633));
    let expected_sr = (499.839931909633 - 499.84) * 1.0e6;
    assert!((ext.sr_hz.unwrap() - expected_sr).abs() < 1e-6);

    // 2. Synthetic acqus + procs with explicit $AQ, multi-frequency $FQ1LIST, $SPOFFS, $CNST[21], and explicit $SR.
    let mut cnst_items: Vec<String> = (0..32).map(|i| format!("{i}.0")).collect();
    cnst_items[21] = "3.825".to_string();
    let acqus_txt = format!(
        "##$TD= 32768\n\
         ##$SW= 16.0\n\
         ##$SW_h= 8000.0\n\
         ##$SFO1= 500.132350\n\
         ##$BF1= 500.130000\n\
         ##$O1= 2350.0\n\
         ##$AQ= 2.048\n\
         ##$TE= 303.15\n\
         ##$D= (0..3)\n\
         0.00002 15.5 0.0 0.0\n\
         ##$FQ1LIST= (0..2)\n\
         -615.0 0.0 420.5\n\
         ##$SPOFFS= (0..3)\n\
         0.0 -125.5 340.25 0.0\n\
         ##$CNST= (0..31)\n\
         {}\n\
         ##END=\n",
        cnst_items.join(" ")
    );
    let procs_txt = "##$SI= 65536\n\
                     ##$SW_p= 8000.0\n\
                     ##$SF= 500.129950\n\
                     ##$SR= -50.0\n\
                     ##$OFFSET= 12.7\n\
                     ##END=\n";
    let parsed = BrukerAcqParams::from_raw_params(
        &ParamSet::parse(&acqus_txt),
        Some(&ParamSet::parse(procs_txt)),
    );
    assert_eq!(parsed.bf1_mhz, 500.13);
    assert_eq!(parsed.d1_s, Some(15.5));
    assert_eq!(parsed.aq_s, Some(2.048));
    assert_eq!(parsed.te_k, Some(303.15));
    assert_eq!(parsed.fq1list_hz, vec![-615.0, 0.0, 420.5]);
    assert_eq!(parsed.spoffs_hz, vec![0.0, -125.5, 340.25, 0.0]);
    assert_eq!(parsed.cnst21_ppm, Some(3.825));
    assert_eq!(parsed.sf_mhz, Some(500.129950));
    assert_eq!(parsed.sr_hz, Some(-50.0));

    // 3. Companion fq1list file on disk inside a Bruker directory + #[serde(default)] backwards compatibility.
    let tmp = std::env::temp_dir().join(format!("bondsmith-w2-fq1list-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&tmp);
    std::fs::create_dir_all(&tmp).unwrap();
    std::fs::copy(dir.join("fid"), tmp.join("fid")).unwrap();
    let base_acqus = std::fs::read_to_string(dir.join("acqus"))
        .unwrap()
        .replace("##$FQ1LIST= <freqlist>", "##$FQ1LIST= <wet_dual>");
    std::fs::write(tmp.join("acqus"), base_acqus).unwrap();
    std::fs::write(tmp.join("wet_dual"), "# WET offsets relative to O1 (Hz)\n-735.0\n410.25\n").unwrap();
    let wet_exp = Bruker1D::read(&tmp).unwrap();
    assert_eq!(wet_exp.acq_params.fq1list_hz, vec![-735.0, 410.25]);
    assert_eq!(wet_exp.acq_params.sf_mhz, None);
    assert_eq!(wet_exp.acq_params.sr_hz, None);
    let _ = std::fs::remove_dir_all(&tmp);

    // Empty JSON object deserializes cleanly via #[serde(default)] on AcqusParams / BrukerAcqParams.
    let empty_deser: AcqusParams = serde_json::from_str("{}").unwrap();
    assert_eq!(empty_deser, BrukerAcqParams::default());
}
