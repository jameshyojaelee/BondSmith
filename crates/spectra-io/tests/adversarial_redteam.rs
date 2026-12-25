//! Adversarial red-team regression tests for the Bruker 1D reader: empty / truncated / odd
//! FIDs, unsupported or float sample types, and missing / hostile `acqus` parameters must be
//! rejected with typed errors (or read losslessly), never panic.

use std::path::PathBuf;

use spectra_io::{
    Bruker1D, ByteOrder, GroupDelaySource, MAX_BRUKER_FID_BYTES, MAX_BRUKER_PARAM_BYTES,
    SampleType, SpectraIoError, decode_samples, find_dir_case_insensitive,
    find_file_case_insensitive, resolve_pdata_dir, sha256_hex,
};

fn scratch(tag: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!(
        "bondsmith-redteam-sio-{tag}-{}",
        std::process::id()
    ));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

fn acqus(td: &str, dtypa: &str, extra: &str) -> String {
    format!(
        "##TITLE= x\n##$TD= {td}\n##$SW= 20.0\n##$SW_h= 8000.0\n##$SFO1= 400.13\n##$BF1= 400.13\n\
         ##$DTYPA= {dtypa}\n##$BYTORDA= 0\n##$NC= 0\n{extra}##END=\n"
    )
}

fn exp(tag: &str, acq: &str, fid: &[u8]) -> Result<Bruker1D, SpectraIoError> {
    let d = scratch(tag);
    std::fs::write(d.join("acqus"), acq).unwrap();
    std::fs::write(d.join("fid"), fid).unwrap();
    let r = Bruker1D::read(&d);
    let _ = std::fs::remove_dir_all(&d);
    r
}

#[test]
fn empty_truncated_and_odd_fids() {
    // Empty fid file -> zero complex points, no panic; fid_td() is empty.
    let e = exp("empty", &acqus("0", "0", ""), &[]).expect("empty fid reads");
    assert!(e.fid.is_empty() && e.fid_td().is_empty());
    // Truncated: not a multiple of the 4-byte sample width.
    assert!(matches!(
        exp("trunc", &acqus("4", "0", ""), &[1, 2, 3, 4, 5]),
        Err(SpectraIoError::Truncated { .. })
    ));
    // Odd number of samples (no imaginary partner).
    assert!(matches!(
        exp("odd", &acqus("3", "0", ""), &[0u8; 12]),
        Err(SpectraIoError::OddSampleCount(3))
    ));
    // Odd TD with an even sample count: td_complex floors, fid_td never over-slices.
    let e = exp("oddtd", &acqus("7", "0", ""), &[0u8; 32]).expect("odd TD");
    assert_eq!(e.fid_td().len(), 3);
    // TD larger than the data: fid_td is clamped to what exists.
    let e = exp("bigtd", &acqus("1000000", "0", ""), &[0u8; 32]).expect("big TD");
    assert_eq!(e.fid_td().len(), 4);
}

#[test]
fn float_and_unsupported_sample_types() {
    let mut valid_f32_bytes = Vec::new();
    for v in [1.5f32, -2.25, 0.75, -0.5] {
        valid_f32_bytes.extend_from_slice(&v.to_le_bytes());
    }
    let e = exp("f32", &acqus("4", "1", ""), &valid_f32_bytes).expect("finite DTYPA=1");
    assert_eq!(e.fid.len(), 2);
    assert_eq!(e.fid[0].re, 1.5);
    // f32 data is never 2^NC-scaled.
    assert_eq!(e.fid_scale(), 1.0);

    // P1-BS-1: Non-finite F32 samples (NaN / Inf) MUST be rejected rather than poisoning FFT.
    let mut nan_f32_bytes = Vec::new();
    for v in [1.5f32, -2.25, f32::NAN, f32::INFINITY] {
        nan_f32_bytes.extend_from_slice(&v.to_le_bytes());
    }
    assert!(
        exp("f32-nan", &acqus("4", "1", ""), &nan_f32_bytes).is_err(),
        "DTYPA=1 FID with NaN/Inf must be rejected"
    );
    for bad in ["3", "-1", "99999999999"] {
        assert!(
            exp("badtype", &acqus("4", bad, ""), &[0u8; 16]).is_err(),
            "DTYPA={bad}"
        );
    }
    assert!(decode_samples(&[0u8; 7], SampleType::F64, ByteOrder::Big, "x").is_err());
}

#[test]
fn missing_and_hostile_acqus_parameters() {
    let fid = [0u8; 16];
    // Missing required keys.
    for drop in [
        "##$TD= 4\n",
        "##$SW_h= 8000.0\n",
        "##$SFO1= 400.13\n",
        "##$BF1= 400.13\n",
        "##$SW= 20.0\n",
    ] {
        let a = acqus("4", "0", "").replace(drop, "");
        assert!(
            matches!(
                exp("missing", &a, &fid),
                Err(SpectraIoError::MissingParameter { .. })
            ),
            "dropped {drop:?}"
        );
    }
    // Negative TD.
    assert!(exp("negtd", &acqus("-4", "0", ""), &fid).is_err());
    // Absurd NC does not overflow the integer conversion.
    let e = exp("nc", &acqus("4", "0", "##$NC= 99999999999\n"), &fid).expect("NC clamp");
    assert!(e.fid_scale().is_finite());
    // Garbage / binary acqus never panics.
    let _ = exp(
        "garbage",
        "\u{0}\u{1}##=##$=\n##$TD=\n##$TD= (0..3)\n",
        &fid,
    );
    // Missing directory / files.
    assert!(Bruker1D::read(scratch("nofiles")).is_err());
}

fn procs_text(si: usize, dtypp: i32, nc_proc: i32) -> String {
    format!(
        "##TITLE= procs\n##$SI= {si}\n##$DTYPP= {dtypp}\n##$BYTORDP= 0\n##$NC_proc= {nc_proc}\n\
         ##$SW_p= 8000.0\n##$SF= 400.13\n##$OFFSET= 12.0\n##$PHC0= 0.0\n##$PHC1= 0.0\n\
         ##$LB= 0.3\n##$WDW= 1\n##$BC_mod= 0\n##$PKNL= yes\n##$FCOR= 0.5\n##END=\n"
    )
}

fn encode_i32_le(vals: &[i32]) -> Vec<u8> {
    let mut out = Vec::with_capacity(vals.len() * 4);
    for &v in vals {
        out.extend_from_slice(&v.to_le_bytes());
    }
    out
}

#[test]
fn pdata_1r_only_folder_reads_without_fid() {
    let d = scratch("1r-only");
    std::fs::write(d.join("acqus"), acqus("16", "0", "")).unwrap();
    let p1 = d.join("pdata").join("1");
    std::fs::create_dir_all(&p1).unwrap();
    std::fs::write(p1.join("procs"), procs_text(4, 0, -2)).unwrap();
    std::fs::write(p1.join("1r"), encode_i32_le(&[4, -8, 16, 32])).unwrap();

    let e = Bruker1D::read(&d).expect("1r-only Bruker folder must succeed without raw fid");
    assert!(!e.has_fid());
    assert!(e.fid.is_empty());
    assert!(e.pdata_1r_available());
    let proc = e.processed.as_ref().expect("processed spectrum");
    assert_eq!(proc.real, vec![1.0, -2.0, 4.0, 8.0]);
    let _ = std::fs::remove_dir_all(&d);

    // Neither fid nor pdata/<n>/1r present -> must still return a clear error.
    let d_empty = scratch("neither-fid-nor-1r");
    std::fs::write(d_empty.join("acqus"), acqus("16", "0", "")).unwrap();
    assert!(matches!(Bruker1D::read(&d_empty), Err(SpectraIoError::Io { .. })));
    let _ = std::fs::remove_dir_all(&d_empty);
}

#[test]
fn case_insensitive_filenames_and_lowest_numeric_procno_fallback() {
    let d = scratch("ci-procno");
    std::fs::write(d.join("ACQUS"), acqus("4", "0", "")).unwrap();
    // No pdata/1; create pdata/10 and pdata/2 (numeric order must prefer 2 over 10!).
    let p10 = d.join("PDATA").join("10");
    let p2 = d.join("PDATA").join("2");
    std::fs::create_dir_all(&p10).unwrap();
    std::fs::create_dir_all(&p2).unwrap();
    std::fs::write(p10.join("PROCS"), procs_text(4, 0, 0)).unwrap();
    std::fs::write(p10.join("1R"), encode_i32_le(&[100, 100, 100, 100])).unwrap();
    std::fs::write(p2.join("PROCS"), procs_text(4, 0, 0)).unwrap();
    std::fs::write(p2.join("1R"), encode_i32_le(&[2, 4, 6, 8])).unwrap();
    std::fs::write(p2.join("1I"), encode_i32_le(&[-1, -2, -3, -4])).unwrap();

    assert!(find_file_case_insensitive(&d, "acqus").is_some());
    assert!(find_file_case_insensitive(&p2, "procs").is_some());
    assert!(find_file_case_insensitive(&p2, "1r").is_some());
    assert!(find_file_case_insensitive(&p2, "1i").is_some());

    let e = Bruker1D::read(&d).expect("uppercase 1r-only with pdata/2 fallback must read");
    assert!(!e.has_fid());
    assert!(e.pdata_1r_available());
    let proc = e.processed.as_ref().unwrap();
    assert_eq!(proc.real, vec![2.0, 4.0, 6.0, 8.0]);
    assert_eq!(proc.imag.as_deref(), Some(&[-1.0, -2.0, -3.0, -4.0][..]));
    let _ = std::fs::remove_dir_all(&d);
}

#[test]
fn nc_and_nc_proc_overflow_and_grpdly_inf_guards() {
    // NC = 2000 and NC = -2000 on i32 FID must never yield Inf/NaN or zero out non-zero samples.
    let fid_bytes = encode_i32_le(&[0, 100, -50, i32::MAX]);
    for nc in [2000, -2000] {
        let e = exp(&format!("nc-{nc}"), &acqus("4", "0", &format!("##$NC= {nc}\n")), &fid_bytes)
            .expect("bounded NC reads");
        let scale = e.fid_scale();
        assert!(scale.is_finite() && scale > 0.0, "NC={nc}: bad scale {scale}");
        let scaled = e.fid_nc_scaled();
        assert!(
            scaled.iter().all(|z| z.re.is_finite() && z.im.is_finite()),
            "NC={nc}: non-finite scaled FID: {scaled:?}"
        );
        assert_eq!(scaled[0].re, 0.0, "NC={nc}: zero sample must remain 0.0, not NaN");
        assert!(scaled[0].im != 0.0, "NC={nc}: non-zero sample must not silently zero");
    }

    // NC_proc = 2000 / -2000 on i32 1r must stay finite and non-zero.
    for nc_proc in [2000, -2000] {
        let d = scratch(&format!("ncproc-{nc_proc}"));
        std::fs::write(d.join("acqus"), acqus("4", "0", "")).unwrap();
        let p1 = d.join("pdata").join("1");
        std::fs::create_dir_all(&p1).unwrap();
        std::fs::write(p1.join("procs"), procs_text(4, 0, nc_proc)).unwrap();
        std::fs::write(p1.join("1r"), encode_i32_le(&[0, 100, -50, i32::MAX])).unwrap();
        let e = Bruker1D::read(&d).expect("bounded NC_proc reads");
        let r = &e.processed.as_ref().unwrap().real;
        assert!(r.iter().all(|v| v.is_finite()), "NC_proc={nc_proc}: non-finite 1r");
        assert_eq!(r[0], 0.0);
        assert!(r[1] > 0.0 && r[2] < 0.0);
        let _ = std::fs::remove_dir_all(&d);
    }

    // f64 1r sample overflow under scaling must be rejected cleanly instead of emitting Inf.
    let d_ov = scratch("ncproc-f64-ov");
    std::fs::write(d_ov.join("acqus"), acqus("4", "0", "")).unwrap();
    let p1 = d_ov.join("pdata").join("1");
    std::fs::create_dir_all(&p1).unwrap();
    std::fs::write(p1.join("procs"), procs_text(2, 2, 500)).unwrap();
    let mut f64_raw = Vec::new();
    for v in [1.0e200_f64, -1.0e200_f64] {
        f64_raw.extend_from_slice(&v.to_le_bytes());
    }
    std::fs::write(p1.join("1r"), f64_raw).unwrap();
    assert!(Bruker1D::read(&d_ov).is_err(), "overflowing f64*2^NC_proc must fail cleanly");
    let _ = std::fs::remove_dir_all(&d_ov);

    // GRPDLY = inf / nan must never be returned as AcqusGrpdly.
    for bad_g in ["inf", "-inf", "nan"] {
        let e = exp(
            &format!("grpdly-{bad_g}"),
            &acqus("4", "0", &format!("##$DIGMOD= 1\n##$GRPDLY= {bad_g}\n")),
            &[0u8; 16],
        )
        .expect("read");
        let (gd, src) = e.group_delay();
        assert!(gd.is_finite(), "GRPDLY={bad_g} leaked non-finite {gd}");
        assert_ne!(src, GroupDelaySource::AcqusGrpdly);
    }

    // Huge NC_proc (99999) clamps to 64 so i32 1r values remain strictly within f32::MAX
    // (preventing f32 NMR1 overflow and arPLS squared-residual overflow).
    let d_huge = scratch("ncproc-99999");
    std::fs::write(d_huge.join("acqus"), acqus("4", "0", "")).unwrap();
    let p1 = d_huge.join("pdata").join("1");
    std::fs::create_dir_all(&p1).unwrap();
    std::fs::write(p1.join("procs"), procs_text(4, 0, 99_999)).unwrap();
    std::fs::write(p1.join("1r"), encode_i32_le(&[0, 100, -50, i32::MAX])).unwrap();
    let e_huge = Bruker1D::read(&d_huge).expect("clamped huge NC_proc reads");
    let pr_huge = e_huge.processed.as_ref().expect("processed");
    assert_eq!(pr_huge.procs.nc_proc, 64);
    assert!(
        pr_huge.real.iter().all(|v| v.is_finite() && v.abs() <= f64::from(f32::MAX)),
        "scaled 1r exceeded f32::MAX: {:?}",
        pr_huge.real
    );
    let _ = std::fs::remove_dir_all(&d_huge);
}

#[test]
fn valid_fid_remains_readable_when_secondary_pdata_is_corrupt() {
    let d = scratch("bad-pdata-good-fid");
    std::fs::write(d.join("acqus"), acqus("4", "0", "")).unwrap();
    std::fs::write(d.join("fid"), encode_i32_le(&[100, -20, 50, 10])).unwrap();
    // No pdata/1; corrupt pdata/2 with unsupported DTYPP=5.
    let p2 = d.join("pdata").join("2");
    std::fs::create_dir_all(&p2).unwrap();
    std::fs::write(p2.join("procs"), procs_text(4, 5, 0)).unwrap();
    std::fs::write(p2.join("1r"), encode_i32_le(&[1, 2, 3, 4])).unwrap();

    let e = Bruker1D::read(&d).expect("valid raw fid must succeed despite corrupt pdata/2");
    assert!(e.has_fid());
    assert_eq!(e.fid.len(), 2);
    assert!(e.processed.is_none(), "corrupt pdata should degrade to None");
    let _ = std::fs::remove_dir_all(&d);
}

#[test]
fn exported_dir_and_pdata_resolvers_and_read_fast_edge_cases() {
    // 1. Exported `find_dir_case_insensitive` & `resolve_pdata_dir` (case-insensitive + numeric fallback).
    let d_ci = scratch("r2-resolve-pdata");
    let p10 = d_ci.join("PDATA").join("10");
    let p2 = d_ci.join("PDATA").join("2");
    let p1_incomplete = d_ci.join("PDATA").join("1");
    std::fs::create_dir_all(&p10).unwrap();
    std::fs::create_dir_all(&p2).unwrap();
    std::fs::create_dir_all(&p1_incomplete).unwrap();
    // pdata/1 has procs only (no 1r) -> must be skipped!
    std::fs::write(p1_incomplete.join("PROCS"), procs_text(4, 0, 0)).unwrap();
    std::fs::write(p10.join("PROCS"), procs_text(4, 0, 0)).unwrap();
    std::fs::write(p10.join("1R"), encode_i32_le(&[10, 20, 30, 40])).unwrap();
    std::fs::write(p2.join("PROCS"), procs_text(4, 0, 0)).unwrap();
    std::fs::write(p2.join("1R"), encode_i32_le(&[1, 2, 3, 4])).unwrap();

    assert!(find_dir_case_insensitive(&d_ci, "pdata").is_some());
    let (num_any, path_any) = resolve_pdata_dir(&d_ci, None).expect("lowest valid numeric procno");
    assert_eq!(num_any, 2);
    assert_eq!(
        std::fs::canonicalize(&path_any).unwrap(),
        std::fs::canonicalize(&p2).unwrap()
    );
    let (num_pref, path_pref) = resolve_pdata_dir(&d_ci, Some(10)).expect("preferred procno 10");
    assert_eq!(num_pref, 10);
    assert_eq!(
        std::fs::canonicalize(&path_pref).unwrap(),
        std::fs::canonicalize(&p10).unwrap()
    );
    let (num_fb, path_fb) = resolve_pdata_dir(&d_ci, Some(1)).expect("fallback from incomplete 1 to 2");
    assert_eq!(num_fb, 2);
    assert_eq!(
        std::fs::canonicalize(&path_fb).unwrap(),
        std::fs::canonicalize(&p2).unwrap()
    );
    let _ = std::fs::remove_dir_all(&d_ci);

    // 2. `read_fast()` on 0-byte `fid` + valid `1r` must eagerly load `pdata`!
    let d_zero_fid = scratch("r2-zero-fid-fast");
    std::fs::write(d_zero_fid.join("acqus"), acqus("16", "0", "")).unwrap();
    std::fs::write(d_zero_fid.join("fid"), []).unwrap();
    let p1 = d_zero_fid.join("pdata").join("1");
    std::fs::create_dir_all(&p1).unwrap();
    std::fs::write(p1.join("procs"), procs_text(4, 0, 0)).unwrap();
    std::fs::write(p1.join("1r"), encode_i32_le(&[5, 10, 15, 20])).unwrap();

    let e_zero = Bruker1D::read_fast(&d_zero_fid).expect("read_fast on 0-byte fid + valid 1r");
    assert!(!e_zero.has_fid());
    assert!(e_zero.pdata_1r_available());
    let proc = e_zero.processed.as_ref().expect("pdata must be eagerly loaded when fid is 0 bytes");
    assert_eq!(proc.real, vec![5.0, 10.0, 15.0, 20.0]);
    let _ = std::fs::remove_dir_all(&d_zero_fid);

    // 3. `read_fast()` on non-empty `fid` with `TD = 0` + valid `1r` must eagerly load `pdata`!
    let d_td0 = scratch("r2-td0-fast");
    std::fs::write(d_td0.join("acqus"), acqus("0", "0", "")).unwrap();
    std::fs::write(d_td0.join("fid"), encode_i32_le(&[1, 2, 3, 4])).unwrap();
    let p1_td0 = d_td0.join("pdata").join("1");
    std::fs::create_dir_all(&p1_td0).unwrap();
    std::fs::write(p1_td0.join("procs"), procs_text(4, 0, 0)).unwrap();
    std::fs::write(p1_td0.join("1r"), encode_i32_le(&[7, 8, 9, 10])).unwrap();

    let e_td0 = Bruker1D::read_fast(&d_td0).expect("read_fast on TD=0 + valid 1r");
    assert!(e_td0.fid_td().is_empty());
    assert!(e_td0.processed.is_some(), "pdata must be eagerly loaded when acqus.td_complex() == 0");
    let _ = std::fs::remove_dir_all(&d_td0);

    // 4. `read_fast()` on valid `fid` + truncated `1r` must NOT report `pdata_1r_available() == true`.
    let d_trunc = scratch("r2-trunc-1r-fast");
    std::fs::write(d_trunc.join("acqus"), acqus("4", "0", "")).unwrap();
    std::fs::write(d_trunc.join("fid"), encode_i32_le(&[1, 2, 3, 4])).unwrap();
    let p1_tr = d_trunc.join("pdata").join("1");
    std::fs::create_dir_all(&p1_tr).unwrap();
    std::fs::write(p1_tr.join("procs"), procs_text(4, 0, 0)).unwrap();
    std::fs::write(p1_tr.join("1r"), [1u8, 2, 3, 4, 5]).unwrap(); // 5 bytes, not a multiple of 4!

    let e_trunc = Bruker1D::read_fast(&d_trunc).expect("read_fast with truncated 1r");
    assert!(e_trunc.has_fid());
    assert!(
        !e_trunc.pdata_1r_available(),
        "truncated 1r (len % sample_width != 0) must not report pdata_1r_available() == true"
    );
    let _ = std::fs::remove_dir_all(&d_trunc);

    // 5. `load_pdata_if_needed()` must NOT clear `lazy_pdata_dir` on error (repeat call must still fail!).
    let d_err = scratch("r2-lazy-err-repeat");
    std::fs::write(d_err.join("acqus"), acqus("4", "0", "")).unwrap();
    std::fs::write(d_err.join("fid"), encode_i32_le(&[1, 2, 3, 4])).unwrap();
    let p1_err = d_err.join("pdata").join("1");
    std::fs::create_dir_all(&p1_err).unwrap();
    std::fs::write(p1_err.join("procs"), procs_text(4, 0, 0)).unwrap();
    std::fs::write(p1_err.join("1r"), encode_i32_le(&[1, 2, 3, 4])).unwrap();
    // Corrupt 1i (truncated to 3 bytes) so read_procs_meta succeeds, but read_pdata fails!
    std::fs::write(p1_err.join("1i"), [1u8, 2, 3]).unwrap();

    let mut e_err = Bruker1D::read_fast(&d_err).expect("read_fast succeeds");
    assert!(e_err.pdata_1r_available());
    assert!(e_err.load_pdata_if_needed().is_err(), "first lazy load must return error");
    assert!(
        e_err.load_pdata_if_needed().is_err(),
        "second lazy load must NOT swallow the error and return Ok(None)"
    );
    // Fixing the corrupt 1i then allows a subsequent retry to succeed.
    std::fs::write(p1_err.join("1i"), encode_i32_le(&[0, 0, 0, 0])).unwrap();
    assert!(e_err.load_pdata_if_needed().expect("retry succeeds after repair").is_some());
    let _ = std::fs::remove_dir_all(&d_err);
}

#[test]
fn oversized_fid_and_param_files_are_rejected_without_allocating() {
    // 1. Sparse > 64 MiB `fid` must fail immediately with SpectraIoError::TooLarge.
    let d_fid = scratch("oversized-fid");
    std::fs::write(d_fid.join("acqus"), acqus("16", "0", "")).unwrap();
    let fid_file = std::fs::File::create(d_fid.join("fid")).unwrap();
    let over_fid = (MAX_BRUKER_FID_BYTES as u64) + 4096;
    fid_file.set_len(over_fid).unwrap();
    drop(fid_file);

    let err = Bruker1D::read(&d_fid).expect_err("oversized fid must be rejected");
    assert!(
        matches!(
            err,
            SpectraIoError::TooLarge {
                actual_bytes,
                max_bytes: MAX_BRUKER_FID_BYTES,
                ..
            } if actual_bytes == over_fid
        ),
        "unexpected error for oversized fid: {err:?}"
    );
    let _ = std::fs::remove_dir_all(&d_fid);

    // 2. Sparse > 16 MiB `acqus` must fail immediately with SpectraIoError::TooLarge.
    let d_acq = scratch("oversized-acqus");
    let acq_file = std::fs::File::create(d_acq.join("acqus")).unwrap();
    let over_param = (MAX_BRUKER_PARAM_BYTES as u64) + 1024;
    acq_file.set_len(over_param).unwrap();
    drop(acq_file);

    let err = Bruker1D::read(&d_acq).expect_err("oversized acqus must be rejected");
    assert!(
        matches!(
            err,
            SpectraIoError::TooLarge {
                actual_bytes,
                max_bytes: MAX_BRUKER_PARAM_BYTES,
                ..
            } if actual_bytes == over_param
        ),
        "unexpected error for oversized acqus: {err:?}"
    );
    let _ = std::fs::remove_dir_all(&d_acq);

    // 3. Sparse > 64 MiB `1r` in a 1r-only folder must fail with SpectraIoError::TooLarge.
    let d_1r = scratch("oversized-1r");
    std::fs::write(d_1r.join("acqus"), acqus("16", "0", "")).unwrap();
    let p1 = d_1r.join("pdata").join("1");
    std::fs::create_dir_all(&p1).unwrap();
    std::fs::write(p1.join("procs"), procs_text(4, 0, 0)).unwrap();
    let r_file = std::fs::File::create(p1.join("1r")).unwrap();
    r_file.set_len(over_fid).unwrap();
    drop(r_file);

    let err = Bruker1D::read(&d_1r).expect_err("oversized 1r must be rejected");
    assert!(
        matches!(
            err,
            SpectraIoError::TooLarge {
                actual_bytes,
                max_bytes: MAX_BRUKER_FID_BYTES,
                ..
            } if actual_bytes == over_fid
        ),
        "unexpected error for oversized 1r: {err:?}"
    );
    let _ = std::fs::remove_dir_all(&d_1r);
}

#[test]
fn tree_manifest_sha256_is_deterministic_and_tracks_acqus_fid_and_procs() {
    let d = scratch("tree-manifest");
    let acq_str = acqus("4", "0", "");
    let fid_bytes = encode_i32_le(&[1, 2, 3, 4]);
    std::fs::write(d.join("acqus"), &acq_str).unwrap();
    std::fs::write(d.join("fid"), &fid_bytes).unwrap();

    let no_procs = Bruker1D::read(&d).unwrap();
    assert!(no_procs.procs_sha256().is_none());
    let expected_no_procs = sha256_hex(
        format!(
            "acqus:{}\nfid:{}",
            no_procs.digests.acqus_sha256, no_procs.digests.fid_sha256
        )
        .as_bytes(),
    );
    assert_eq!(no_procs.tree_manifest_sha256(), expected_no_procs);

    // Adding pdata/1/procs updates the tree manifest hash deterministically for both read & read_fast.
    let p1 = d.join("pdata").join("1");
    std::fs::create_dir_all(&p1).unwrap();
    let procs_str = procs_text(4, 0, 0);
    std::fs::write(p1.join("procs"), &procs_str).unwrap();
    std::fs::write(p1.join("1r"), encode_i32_le(&[10, 20, 30, 40])).unwrap();

    let eager = Bruker1D::read(&d).unwrap();
    let fast = Bruker1D::read_fast(&d).unwrap();
    let procs_sha = sha256_hex(procs_str.as_bytes());
    assert_eq!(eager.procs_sha256(), Some(procs_sha.as_str()));
    assert_eq!(fast.procs_sha256(), Some(procs_sha.as_str()));

    let expected_with_procs = sha256_hex(
        format!(
            "acqus:{}\nfid:{}\nprocs:{procs_sha}",
            eager.digests.acqus_sha256, eager.digests.fid_sha256
        )
        .as_bytes(),
    );
    assert_eq!(eager.tree_manifest_sha256(), expected_with_procs);
    assert_eq!(fast.tree_manifest_sha256(), expected_with_procs);
    assert_ne!(eager.tree_manifest_sha256(), no_procs.tree_manifest_sha256());

    let _ = std::fs::remove_dir_all(&d);
}

#[test]
fn bruker_resource_caps_float_guards_and_1r_truncation() {
    use spectra_io::bruker::{
        AcquisitionParams, MAX_BRUKER_SPECTRUM_POINTS, ProcessingParams,
    };
    use spectra_io::jcamp::ParamSet;

    // 1. SI > MAX_BRUKER_SPECTRUM_POINTS (4 * 1024 * 1024) must be rejected so ppm_axis() cannot OOM.
    let bad_si = procs_text(MAX_BRUKER_SPECTRUM_POINTS + 1, 0, 0);
    assert!(matches!(
        ProcessingParams::from_params(&ParamSet::parse(&bad_si)),
        Err(SpectraIoError::MissingParameter { file: "procs", .. })
    ));
    let huge_si = procs_text(1_000_000_000, 0, 0);
    assert!(ProcessingParams::from_params(&ParamSet::parse(&huge_si)).is_err());

    // 2. TD > MAX_BRUKER_FID_BYTES / 4 must be rejected cleanly.
    let bad_td = acqus(&(MAX_BRUKER_FID_BYTES / 4 + 1).to_string(), "0", "");
    assert!(matches!(
        AcquisitionParams::from_params(&ParamSet::parse(&bad_td)),
        Err(SpectraIoError::MissingParameter { file: "acqus", .. })
    ));

    // 3. Non-finite or non-positive BF1/SFO1/SW/SW_h in acqus must be rejected.
    for (field, bad_val) in [
        ("BF1", "0.0"),
        ("BF1", "-400.13"),
        ("BF1", "NaN"),
        ("SFO1", "0.0"),
        ("SFO1", "inf"),
        ("SW", "0.0"),
        ("SW", "-20.0"),
        ("SW_h", "0.0"),
        ("SW_h", "-8000.0"),
        ("SW_h", "NaN"),
        ("O1", "inf"),
        ("O1P", "NaN"),
    ] {
        let mut text = acqus("16", "0", "##$O1= 0.0\n##$O1P= 0.0\n");
        let needle = format!("##${field}= ");
        text = text
            .lines()
            .map(|l| {
                if l.starts_with(&needle) {
                    format!("{needle}{bad_val}")
                } else {
                    l.to_string()
                }
            })
            .collect::<Vec<_>>()
            .join("\n");
        assert!(
            AcquisitionParams::from_params(&ParamSet::parse(&text)).is_err(),
            "acqus {field}={bad_val} must be rejected"
        );
    }

    // 4. Non-finite or non-positive SF/SW_p and non-finite OFFSET/PHC0 in procs must be rejected.
    for (field, bad_val) in [
        ("SF", "0.0"),
        ("SF", "-400.13"),
        ("SF", "NaN"),
        ("SW_p", "0.0"),
        ("SW_p", "-8000.0"),
        ("SW_p", "inf"),
        ("OFFSET", "NaN"),
        ("PHC0", "inf"),
    ] {
        let base = procs_text(4, 0, 0);
        let needle = format!("##${field}= ");
        let text = base
            .lines()
            .map(|l| {
                if l.starts_with(&needle) {
                    format!("{needle}{bad_val}")
                } else {
                    l.to_string()
                }
            })
            .collect::<Vec<_>>()
            .join("\n");
        assert!(
            ProcessingParams::from_params(&ParamSet::parse(&text)).is_err(),
            "procs {field}={bad_val} must be rejected"
        );
    }

    // 5. Processed 1r / 1i with more samples than procs.si must truncate cleanly to procs.si
    //    so real.len() == procs.ppm_axis().len().
    let d = scratch("1r-over-si");
    std::fs::write(d.join("acqus"), acqus("16", "0", "")).unwrap();
    let p1 = d.join("pdata").join("1");
    std::fs::create_dir_all(&p1).unwrap();
    std::fs::write(p1.join("procs"), procs_text(4, 0, 0)).unwrap();
    std::fs::write(p1.join("1r"), encode_i32_le(&[10, 20, 30, 40, 99, 100])).unwrap();
    std::fs::write(p1.join("1i"), encode_i32_le(&[1, 2, 3, 4, 5, 6])).unwrap();

    let e = Bruker1D::read(&d).expect("1r with trailing samples past SI must read cleanly");
    let pr = e.processed.as_ref().expect("processed");
    assert_eq!(pr.real.len(), pr.procs.ppm_axis().len());
    assert_eq!(pr.real, vec![10.0, 20.0, 30.0, 40.0]);
    assert_eq!(pr.real_unscaled, vec![10.0, 20.0, 30.0, 40.0]);
    assert_eq!(pr.imag.as_deref(), Some(&[1.0, 2.0, 3.0, 4.0][..]));
    let _ = std::fs::remove_dir_all(&d);
}
