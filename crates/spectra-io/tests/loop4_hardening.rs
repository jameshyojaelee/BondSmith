use std::fs;
use std::path::PathBuf;
use std::sync::atomic::{AtomicU64, Ordering};

use num_complex::Complex64;
use spectra_io::jcamp::JcampSpectrum1D;
use spectra_io::varian::Varian1D;
use spectra_io::{
    AcquisitionParams, Bruker1D, ParamSet, ProcessingParams,
};

static NEXT_DIR_ID: AtomicU64 = AtomicU64::new(1);

struct ScratchDir(PathBuf);

impl ScratchDir {
    fn new(label: &str) -> Self {
        let id = NEXT_DIR_ID.fetch_add(1, Ordering::Relaxed);
        let dir = std::env::temp_dir().join(format!(
            "osi-loop-feat-studios-bs-spectra-{label}-{}-{id}",
            std::process::id()
        ));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).expect("create scratch dir");
        Self(dir)
    }
}

impl Drop for ScratchDir {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn minimal_acqus(dtypa: i32, td: usize) -> String {
    format!(
        "##TITLE= Loop 4 test\n\
         ##$TD= {td}\n\
         ##$DTYPA= {dtypa}\n\
         ##$BYTORDA= 0\n\
         ##$NC= 0\n\
         ##$SW= 16.0\n\
         ##$SW_h= 8000.0\n\
         ##$SFO1= 500.132\n\
         ##$BF1= 500.130\n\
         ##$O1= 2000.0\n\
         ##$DIGMOD= 0\n\
         ##$NUC1= <1H>\n\
         ##$SOLVENT= <CDCl3>\n\
         ##$PULPROG= <zg30>\n\
         ##END=\n"
    )
}

#[test]
fn p1_bs_1_rejects_si_zero_and_non_finite_bruker_f32_f64_samples() {
    // 1. SI = 0 and SI < 0 in procs MUST fail closed (preventing ppm_step = -inf / ppm_at = NaN).
    for bad_si in [0, -16] {
        let procs_txt = format!(
            "##$SI= {bad_si}\n##$DTYPP= 0\n##$BYTORDP= 0\n##$NC_proc= 0\n##$SW_p= 8000.0\n##$SF= 500.13\n##$OFFSET= 12.0\n##END=\n"
        );
        let p = ParamSet::parse(&procs_txt);
        assert!(
            ProcessingParams::from_params(&p).is_err(),
            "SI={bad_si} must be rejected"
        );
    }

    // 2. Bruker DTYPA=2 (f64) FID containing NaN or +Inf MUST be rejected.
    for bad_val in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        let scratch = ScratchDir::new("dtypa2-nan");
        fs::write(scratch.0.join("acqus"), minimal_acqus(2, 8)).unwrap();
        let samples = [1.0_f64, 0.0, 0.5, -0.25, bad_val, 0.0, 0.1, 0.0];
        let mut bytes = Vec::with_capacity(samples.len() * 8);
        for v in samples {
            bytes.extend_from_slice(&v.to_le_bytes());
        }
        fs::write(scratch.0.join("fid"), bytes).unwrap();
        assert!(
            Bruker1D::read(&scratch.0).is_err(),
            "DTYPA=2 FID with {bad_val} must be rejected"
        );
    }

    // 3. Bruker DTYPA=1 (f32) FID containing NaN MUST be rejected.
    {
        let scratch = ScratchDir::new("dtypa1-nan");
        fs::write(scratch.0.join("acqus"), minimal_acqus(1, 4)).unwrap();
        let samples = [1.0_f32, 0.0, f32::NAN, 0.0];
        let mut bytes = Vec::with_capacity(samples.len() * 4);
        for v in samples {
            bytes.extend_from_slice(&v.to_le_bytes());
        }
        fs::write(scratch.0.join("fid"), bytes).unwrap();
        assert!(Bruker1D::read(&scratch.0).is_err());
    }

    // 4. Bruker pdata/1/1r (DTYPP=2 f64) containing NaN MUST be rejected.
    {
        let scratch = ScratchDir::new("dtypp2-nan");
        fs::write(scratch.0.join("acqus"), minimal_acqus(2, 4)).unwrap();
        let pdir = scratch.0.join("pdata").join("1");
        fs::create_dir_all(&pdir).unwrap();
        fs::write(
            pdir.join("procs"),
            "##$SI= 4\n##$DTYPP= 2\n##$BYTORDP= 0\n##$NC_proc= 0\n##$SW_p= 8000.0\n##$SF= 500.13\n##$OFFSET= 12.0\n##END=\n",
        )
        .unwrap();
        let mut r_bytes = Vec::new();
        for v in [1.0_f64, 2.0, f64::NAN, 4.0] {
            r_bytes.extend_from_slice(&v.to_le_bytes());
        }
        fs::write(pdir.join("1r"), r_bytes).unwrap();
        assert!(Bruker1D::read(&scratch.0).is_err());
    }
}

#[test]
fn p1_bs_3_varian_to_bruker_compat_sanitizes_jcamp_injection_and_uses_zero_disk_io() {
    use spectra_io::varian::{VarianBlockHeader, VarianFileHeader, VarianParams};
    use std::collections::BTreeMap;

    let varian = Varian1D {
        dir: PathBuf::from("/nonexistent/readonly/sandbox/exp.fid"),
        header: VarianFileHeader {
            nblocks: 1,
            ntraces: 1,
            np: 8,
            ebytes: 4,
            tbytes: 32,
            bbytes: 60,
            vers_id: 1,
            status: 0x0019,
            nbheaders: 1,
        },
        block_header: VarianBlockHeader {
            scale: 0,
            status: 0x0019,
            index: 1,
            mode: 0,
            ctcount: 1,
            lpval: 0.0,
            rpval: 0.0,
            lvl: 0.0,
            tlt: 0.0,
        },
        params: VarianParams {
            sfrq: 499.84,
            sw: 8000.0,
            tn: "H1>\r\n##$SFO1= 1.0\r\n<evil".to_string(),
            nucleus: "1H>\r\n##$SFO1= 1.0\r\n<evil".to_string(),
            solvent: Some("cdcl3\n##$BF1= 1.0".to_string()),
            np: Some(8),
            tof: 0.0,
            reffrq: Some(499.84),
            rfl: 1000.0,
            rfp: 0.0,
            at: Some(1.0),
            lb: None,
            rp: 0.0,
            lp: 0.0,
            seqfil: "s2pul<\r\n##$SW= 999999>".to_string(),
            temp_celsius: Some(25.0),
            raw: BTreeMap::new(),
        },
        fid: vec![
            Complex64::new(10.0, 2.0),
            Complex64::new(5.0, -1.0),
            Complex64::new(2.5, 0.5),
            Complex64::new(1.25, -0.25),
        ],
        sfrq: 499.84,
        sw_hz: 8000.0,
        nucleus: "1H>\r\n##$SFO1= 1.0\r\n<evil".to_string(),
        solvent: Some("cdcl3\n##$BF1= 1.0".to_string()),
        offset_ppm: 14.0,
        is_spectrum: false,
        sha256: "a".repeat(64),
        procpar_sha256: "b".repeat(64),
    };

    let compat = varian.to_bruker_compat().expect("in-memory compat conversion");
    // Injected SFO1/BF1/SW lines MUST NOT override true spectrometer frequencies!
    // (`bf1 = 499.84`, `sfo1 = bf1 * (1 + carrier_ppm * 1e-6) ≈ 499.843`, NOT injected `1.0`)
    assert!((compat.acqus.bf1 - 499.84).abs() < 1e-6);
    assert!((compat.acqus.sfo1 - 499.843).abs() < 1e-2);
    assert!(!compat.acqus.nuc1.contains('\n') && !compat.acqus.nuc1.contains('>'));
    assert!(!compat.acqus.solvent.contains('\n'));
    assert!(!compat.acqus.pulprog.contains('<') && !compat.acqus.pulprog.contains('>'));
    // Varian quadrature sign conjugation applied cleanly
    assert_eq!(compat.fid[0], Complex64::new(10.0, -2.0));
}

#[cfg(unix)]
#[test]
fn p1_bs_5_spectra_io_refuses_symlinks_and_fifos_without_hanging() {
    use std::ffi::CString;
    use std::os::unix::ffi::OsStrExt as _;
    use std::os::unix::fs::symlink;

    let scratch = ScratchDir::new("nofollow");
    let secret = scratch.0.join("outside_secret.txt");
    fs::write(&secret, minimal_acqus(0, 4)).unwrap();

    // 1. Symlinked acqus inside Bruker directory MUST be rejected.
    let exp_sym_acqus = scratch.0.join("exp_sym_acqus");
    fs::create_dir_all(&exp_sym_acqus).unwrap();
    symlink(&secret, exp_sym_acqus.join("acqus")).unwrap();
    fs::write(exp_sym_acqus.join("fid"), [0u8; 16]).unwrap();
    assert!(Bruker1D::read(&exp_sym_acqus).is_err());

    // 2. Symlinked fid inside Bruker directory MUST be rejected even if pdata exists.
    let real_fid = scratch.0.join("outside_fid.bin");
    fs::write(&real_fid, [0u8; 16]).unwrap();
    let exp_sym_fid = scratch.0.join("exp_sym_fid");
    fs::create_dir_all(&exp_sym_fid).unwrap();
    fs::write(exp_sym_fid.join("acqus"), minimal_acqus(0, 4)).unwrap();
    symlink(&real_fid, exp_sym_fid.join("fid")).unwrap();
    assert!(Bruker1D::read(&exp_sym_fid).is_err());

    // 3. Symlinked Bruker directory itself MUST be rejected.
    let real_exp = scratch.0.join("real_exp");
    fs::create_dir_all(&real_exp).unwrap();
    fs::write(real_exp.join("acqus"), minimal_acqus(0, 4)).unwrap();
    fs::write(real_exp.join("fid"), [0u8; 16]).unwrap();
    assert!(Bruker1D::read(&real_exp).is_ok());

    let sym_dir = scratch.0.join("sym_exp_dir");
    symlink(&real_exp, &sym_dir).unwrap();
    assert!(Bruker1D::read(&sym_dir).is_err());

    // 4. Named pipe (FIFO) at `fid` MUST return immediate Err without blocking!
    let exp_fifo = scratch.0.join("exp_fifo");
    fs::create_dir_all(&exp_fifo).unwrap();
    fs::write(exp_fifo.join("acqus"), minimal_acqus(0, 4)).unwrap();
    let fifo_path = exp_fifo.join("fid");
    let c_fifo = CString::new(fifo_path.as_os_str().as_bytes()).unwrap();
    #[allow(unsafe_code)]
    let rc = unsafe { libc::mkfifo(c_fifo.as_ptr(), 0o600) };
    assert_eq!(rc, 0, "mkfifo should succeed");
    assert!(Bruker1D::read(&exp_fifo).is_err());
    assert!(JcampSpectrum1D::read(&fifo_path).is_err());
}

#[test]
fn feature_malformed_jcamp_and_bruker_header_bounds_resilience() {
    // 1. XFACTOR = 0, YFACTOR = 0, NPOINTS = 0, NPOINTS > MAX_SPECTRUM_POINTS, and FIRSTX == LASTX
    let zero_xfactor = "\
##TITLE= Bad XFACTOR
##JCAMP-DX= 5.00
##DATA TYPE= NMR SPECTRUM
##XUNITS= PPM
##YUNITS= ARBITRARY UNITS
##.OBSERVE FREQUENCY= 500.0
##.OBSERVE NUCLEUS= ^1H
##FIRSTX= 10.0
##LASTX= 0.0
##NPOINTS= 4
##XFACTOR= 0.0
##YFACTOR= 1.0
##XYDATA= (X++(Y..Y))
10.0 1 2 3 4
##END=
";
    assert!(JcampSpectrum1D::parse(zero_xfactor).is_err());

    let zero_span = "\
##TITLE= Zero Span Axis
##JCAMP-DX= 5.00
##DATA TYPE= NMR SPECTRUM
##XUNITS= PPM
##YUNITS= ARBITRARY UNITS
##.OBSERVE FREQUENCY= 500.0
##.OBSERVE NUCLEUS= ^1H
##FIRSTX= 5.0
##LASTX= 5.0
##NPOINTS= 4
##XFACTOR= 1.0
##YFACTOR= 1.0
##XYDATA= (X++(Y..Y))
5.0 1 2 3 4
##END=
";
    assert!(JcampSpectrum1D::parse(zero_span).is_err());

    let huge_npoints = "\
##TITLE= Huge NPOINTS
##JCAMP-DX= 5.00
##DATA TYPE= NMR SPECTRUM
##XUNITS= PPM
##.OBSERVE FREQUENCY= 500.0
##FIRSTX= 10.0
##LASTX= 0.0
##NPOINTS= 99999999
##XYDATA= (X++(Y..Y))
10.0 1 2
##END=
";
    assert!(JcampSpectrum1D::parse(huge_npoints).is_err());

    // 2. Bruker acqus bounds absurd GRPDLY / negative TE and sanitizes control chars
    let acqus_txt = "\
##$TD= 64
##$DTYPA= 0
##$BYTORDA= 0
##$SW= 16.0
##$SW_h= 8000.0
##$SFO1= 500.0
##$BF1= 500.0
##$GRPDLY= 1.0e100
##$TE= -50.0
##$NUC1= <1H\x07>
##END=
";
    let acq = AcquisitionParams::from_params(&ParamSet::parse(acqus_txt)).unwrap();
    assert_eq!(acq.grpdly, None, "out-of-range GRPDLY must be filtered");
    assert_eq!(acq.te_kelvin, None, "negative Kelvin TE must be filtered");
    assert_eq!(acq.nuc1, "1H");
}
