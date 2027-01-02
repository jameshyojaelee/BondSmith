//! Multi-vendor 1D NMR I/O integration tests:
//! - JCAMP-DX 1D NMR spectra (AFFN, PAC, SQZ, DIF + checkpoint, DUP, NTUPLES REAL+IMAG,
//!   XYPOINTS, PEAK TABLE, HZ -> PPM conversion, malformed/hostile inputs)
//! - Varian / Agilent VNMR 1D FID + `procpar` (i16, i32, f32 `S_FLOAT`, Bruker compat, truncation)
//! - CSV / TSV / whitespace 1D spectra (headers, comments, 3-col imag, axis reversal, NaN/corrupt)

use std::fs;
use std::path::PathBuf;
use std::sync::atomic::{AtomicU64, Ordering};

use num_complex::Complex64;
use spectra_io::bruker::{GroupDelaySource, sha256_hex};
use spectra_io::SpectraIoError;
use spectra_io::csv_spectrum::{CsvSpectrum1D, parse_csv_spectrum};
use spectra_io::jcamp::{JcampSpectrum1D, ParamSet, parse_jcamp_1d};
use spectra_io::varian::{
    S_32, S_COMPLEX, S_DATA, S_FLOAT, VARIAN_BLOCK_HEADER_BYTES, VARIAN_FILE_HEADER_BYTES,
    Varian1D, normalize_varian_nucleus,
};

struct TempDir {
    path: PathBuf,
}

impl TempDir {
    fn new(tag: &str) -> Self {
        static NEXT_ID: AtomicU64 = AtomicU64::new(0);
        let id = NEXT_ID.fetch_add(1, Ordering::Relaxed);
        let path = std::env::temp_dir().join(format!(
            "bondsmith_spectra_io_test_{tag}_{}_{id}",
            std::process::id()
        ));
        fs::create_dir_all(&path).expect("create temp dir");
        Self { path }
    }
}

impl Drop for TempDir {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.path);
    }
}

fn approx_eq(a: f64, b: f64, tol: f64) -> bool {
    (a - b).abs() <= tol
}

// ============================================================================
// JCAMP-DX 1D NMR Tests
// ============================================================================

#[test]
fn jcamp_affn_and_pac_with_hz_to_ppm_conversion() {
    // 500 MHz spectrometer: 5000 Hz -> 10.0 ppm down to 0 Hz -> 0.0 ppm (5 points).
    let jdx = "\
##TITLE= Ethanol 1H AFFN
##JCAMP-DX= 5.01
##DATA TYPE= NMR SPECTRUM
##.OBSERVE FREQUENCY= 500.0
##.OBSERVE NUCLEUS= ^1H
##.SOLVENT NAME= CDCl3
##XUNITS= HZ
##YUNITS= ARBITRARY UNITS
##FIRSTX= 5000.0
##LASTX= 0.0
##XFACTOR= 1.0
##YFACTOR= 0.5
##NPOINTS= 5
##XYDATA= (X++(Y..Y))
5000.0 10.0 20.0 30.0
2000.0+40.0-10.0
##END=
";
    let spec = parse_jcamp_1d(jdx).expect("parse AFFN+PAC HZ JCAMP");
    assert_eq!(spec.title, "Ethanol 1H AFFN");
    assert_eq!(spec.nucleus, "1H");
    assert_eq!(spec.solvent.as_deref(), Some("CDCl3"));
    assert!(approx_eq(spec.observe_freq_mhz, 500.0, 1e-12));
    assert!(!spec.is_fid);
    assert!(spec.imag.is_none());
    assert_eq!(spec.ppm_axis.len(), 5);
    assert_eq!(spec.real.len(), 5);

    let expected_ppm = [10.0, 7.5, 5.0, 2.5, 0.0];
    let expected_y = [5.0, 10.0, 15.0, 20.0, -5.0];
    for i in 0..5 {
        assert!(
            approx_eq(spec.ppm_axis[i], expected_ppm[i], 1e-12),
            "ppm[{i}]: got {}, want {}",
            spec.ppm_axis[i],
            expected_ppm[i]
        );
        assert!(
            approx_eq(spec.real[i], expected_y[i], 1e-12),
            "real[{i}]: got {}, want {}",
            spec.real[i],
            expected_y[i]
        );
    }
    assert_eq!(spec.sha256, sha256_hex(jdx.as_bytes()));
}

#[test]
fn jcamp_sqz_and_dup_decompression() {
    // SQZ: A00=+100, @=0, b25=-225, I9=+99, a5=-15
    // DUP: U=3 (repeat -225 twice more -> 3 total), T=2 (repeat -15 once more -> 2 total)
    let jdx = "\
##TITLE= SQZ DUP Test
##DATA TYPE= NMR SPECTRUM
##.OBSERVE FREQUENCY= 400.13
##.OBSERVE NUCLEUS= ^13C
##XUNITS= PPM
##FIRSTX= 200.0
##LASTX= 0.0
##XFACTOR= 1.0
##YFACTOR= 2.0
##NPOINTS= 8
##XYDATA= (X++(Y..Y))
200.0A00@b25U
50.0I9a5T
##END=
";
    let spec = parse_jcamp_1d(jdx).expect("parse SQZ+DUP JCAMP");
    assert_eq!(spec.nucleus, "13C");
    let expected_unscaled = [100.0, 0.0, -225.0, -225.0, -225.0, 99.0, -15.0, -15.0];
    assert_eq!(spec.real.len(), expected_unscaled.len());
    for (got, want) in spec.real.iter().zip(expected_unscaled.iter()) {
        assert!(approx_eq(*got, want * 2.0, 1e-12), "got {got}, want {}", want * 2.0);
    }
}

#[test]
fn jcamp_dif_and_difdup_with_checkpoints() {
    // Sequence:
    // Line 1: A00 (100), N (+5 -> 105), T (repeat diff +5 -> 110), % (diff 0 -> 110), U (repeat diff 0 twice -> 110, 110)
    //   end of line 1: last_y = 110
    // Line 2: checkpoint A10 (110, NOT duplicated), j5 (-15 -> 95), n (-5 -> 90), T (repeat diff -5 -> 85)
    //   end of line 2: last_y = 85
    // Line 3: closing checkpoint H5 (85, NOT duplicated)
    let jdx = "\
##TITLE= DIF + DIFDUP Checkpoints
##DATA TYPE= NMR SPECTRUM
##.OBSERVE FREQUENCY= 600.0
##.OBSERVE NUCLEUS= ^1H
##XUNITS= PPM
##FIRSTX= 12.0
##LASTX= 0.0
##XFACTOR= 1.0
##YFACTOR= 1.0
##NPOINTS= 9
##XYDATA= (X++(Y..Y))
12.0A00NT%U
4.5A10j5nT
0.0H5
##END=
";
    let spec = parse_jcamp_1d(jdx).expect("parse DIF+DIFDUP");
    let expected = [100.0, 105.0, 110.0, 110.0, 110.0, 110.0, 95.0, 90.0, 85.0];
    assert_eq!(spec.real, expected);
    assert_eq!(spec.ppm_axis.len(), expected.len());
    assert!(approx_eq(spec.ppm_axis[0], 12.0, 1e-12));
    assert!(approx_eq(*spec.ppm_axis.last().unwrap(), 0.0, 1e-12));
}

#[test]
fn jcamp_dif_checkpoint_mismatch_is_rejected() {
    let bad_dif = "\
##TITLE= Corrupt DIF Checkpoint
##DATA TYPE= NMR SPECTRUM
##.OBSERVE FREQUENCY= 500.0
##XUNITS= PPM
##FIRSTX= 10.0
##LASTX= 0.0
##XYDATA= (X++(Y..Y))
10.0A00J0
5.0A15J0
##END=
";
    // Line 1 ends at 100 + 10 = 110, but line 2 checkpoint says A15 = 115 -> must fail!
    let err = parse_jcamp_1d(bad_dif).expect_err("corrupted DIF checkpoint must error");
    assert!(
        err.to_string().contains("checkpoint"),
        "expected checkpoint error, got: {err}"
    );
}

/// A line that only *contains* differences does not get its last value repeated on the next line;
/// it has to *end* in one. TopSpin writes both kinds of line in one file.
#[test]
fn jcamp_line_with_dif_that_ends_in_sqz_has_no_checkpoint() {
    // Line 1: 100, +5 -> 105, then 55 in full. Line 2 starts with a new point.
    // Line 2: 110, -15 -> 95, which line 3 repeats as its checkpoint.
    // No LASTX or DELTAX: the spacing has to come from the X of the first two lines.
    let jdx = "\
##TITLE= DIF then SQZ
##DATA TYPE= NMR SPECTRUM
##.OBSERVE FREQUENCY= 600.0
##.OBSERVE NUCLEUS= ^1H
##XUNITS= PPM
##XYDATA= (X++(Y..Y))
12.0A00NE5
3.0A10j5
0.0I5
##END=
";
    let spec = parse_jcamp_1d(jdx).expect("a line may end in SQZ after a DIF");
    assert_eq!(spec.real, [100.0, 105.0, 55.0, 110.0, 95.0]);
    for (x, want) in spec.ppm_axis.iter().zip([12.0, 9.0, 6.0, 3.0, 0.0]) {
        assert!(approx_eq(*x, want, 1e-12), "{:?}", spec.ppm_axis);
    }

    // The same when that last value is repeated: this DUP belongs to the SQZ, not to the DIF.
    let dup = jdx.replace("12.0A00NE5\n", "15.0A00NE5T\n");
    let spec = parse_jcamp_1d(&dup).expect("a line may end in SQZ and DUP after a DIF");
    assert_eq!(spec.real, [100.0, 105.0, 55.0, 55.0, 110.0, 95.0]);
}

const JCAMP_2D_BLOCK: &str = "\
##TITLE= COSY
##DATA TYPE= nD NMR SPECTRUM
##DATA CLASS= NTUPLES
##NUM DIM= 2
##.OBSERVE FREQUENCY= 600.0
##NTUPLES= nD NMR SPECTRUM
##VAR_NAME= FREQUENCY1, FREQUENCY2, SPECTRUM
##SYMBOL= F1, F2, Y
##VAR_DIM= 2, 3, 3
##UNITS= HZ, HZ, ARBITRARY UNITS
##FIRST= 1200.0, 1200.0, 1
##LAST= 600.0, 0.0, 3
##FACTOR= 1.0, 1.0, 1.0
##PAGE= F1= 1200.0
##DATA TABLE= (F2++(Y..Y)), PROFILE
1200 1 2 3
##PAGE= F1= 600.0
##DATA TABLE= (F2++(Y..Y)), PROFILE
1200 4 5 6
##END NTUPLES= nD NMR SPECTRUM
##END=
";

#[test]
fn jcamp_2d_is_refused_instead_of_shown_as_1d() {
    // Some writers give only the number of dimensions, others only the data type.
    let by_type = JCAMP_2D_BLOCK.replace("##NUM DIM= 2\n", "");
    let by_dim = JCAMP_2D_BLOCK
        .replace("##DATA TYPE= nD NMR SPECTRUM\n", "")
        .replace("##NUM DIM=", "##NUMDIM=");
    for text in [JCAMP_2D_BLOCK, &by_type, &by_dim] {
        let err = parse_jcamp_1d(text).expect_err("2D data is not a 1D spectrum");
        assert!(matches!(err, SpectraIoError::MultiDimensionalJcamp), "{err}");
        assert!(err.to_string().contains("2D"), "{err}");
    }
}

#[test]
fn jcamp_1d_is_found_beside_2d_in_one_file() {
    let text = format!(
        "##TITLE= Both\n##DATA TYPE= LINK\n##BLOCKS= 2\n{JCAMP_2D_BLOCK}\
##TITLE= Proton
##DATA TYPE= NMR SPECTRUM
##.OBSERVE FREQUENCY= 600.0
##XUNITS= PPM
##FIRSTX= 2.0
##LASTX= 0.0
##XYDATA= (X++(Y..Y))
2.0 7 8 9
##END=
##END=
"
    );
    let spec = parse_jcamp_1d(&text).expect("the 1D block can be read");
    assert_eq!((spec.title.as_str(), spec.real.as_slice()), ("Proton", &[7.0, 8.0, 9.0][..]));
}

#[test]
fn jcamp_ntuples_real_and_imag_pages() {
    let jdx = "\
##TITLE= Complex NTUPLES 1H Spectrum
##JCAMP-DX= 5.01
##DATA TYPE= NMR SPECTRUM
##.OBSERVE FREQUENCY= 500.0
##.OBSERVE NUCLEUS= ^1H
##.SOLVENT NAME= DMSO-d6
##NTUPLES= NMR SPECTRUM
##VAR_NAME= FREQUENCY, SPECTRUM/REAL, SPECTRUM/IMAG, PAGE NUMBER
##SYMBOL= X, R, I, N
##VAR_TYPE= INDEPENDENT, DEPENDENT, DEPENDENT, PAGE
##VAR_FORM= AFFN, ASDF, ASDF, AFFN
##VAR_DIM= 4, 4, 4, 2
##UNITS= HZ, ARBITRARY UNITS, ARBITRARY UNITS,
##FIRST= 5000.0, 0.0, 0.0, 1
##LAST= 2000.0, 0.0, 0.0, 2
##FACTOR= 1.0, 0.25, 0.5, 1
##PAGE= N=1
##DATA TABLE= (X++(R..R)), PROFILE
5000.0A00J0K0j5
##PAGE= N=2
##DATA TABLE= (X++(I..I)), PROFILE
5000.0@J5j5k0
##END NTUPLES= NMR SPECTRUM
##END=
";
    let dir = TempDir::new("jcamp_ntuples");
    let path = dir.path.join("complex.jdx");
    fs::write(&path, jdx).unwrap();

    let spec = JcampSpectrum1D::read(&path).expect("read NTUPLES JCAMP from disk");
    assert_eq!(spec.title, "Complex NTUPLES 1H Spectrum");
    assert_eq!(spec.nucleus, "1H");
    assert_eq!(spec.solvent.as_deref(), Some("DMSO-d6"));
    // HZ -> PPM: 5000/500 = 10.0 down to 2000/500 = 4.0 across 4 points (step -2.0)
    assert_eq!(spec.ppm_axis, vec![10.0, 8.0, 6.0, 4.0]);
    // Real unscaled: 100, 110, 130, 115 -> * 0.25
    assert_eq!(spec.real, vec![25.0, 27.5, 32.5, 28.75]);
    // Imag unscaled: 0, +15, 0, -20 -> * 0.5
    assert_eq!(spec.imag, Some(vec![0.0, 7.5, 0.0, -10.0]));
    assert_eq!(spec.sha256, sha256_hex(jdx.as_bytes()));
}

#[test]
fn jcamp_xypoints_and_peak_table() {
    let xypoints = "\
##TITLE= XYPOINTS Example
##DATA TYPE= NMR SPECTRUM
##.OBSERVE FREQUENCY= 400.0
##.OBSERVE NUCLEUS= ^1H
##XUNITS= PPM
##XFACTOR= 1.0
##YFACTOR= 10.0
##XYPOINTS= (XY..XY)
7.26, 1.0; 3.65, 2.5
1.20, 4.0
##END=
";
    let sp = parse_jcamp_1d(xypoints).expect("parse XYPOINTS");
    assert_eq!(sp.ppm_axis, vec![7.26, 3.65, 1.20]);
    assert_eq!(sp.real, vec![10.0, 25.0, 40.0]);

    let peak_table = "\
##TITLE= Peak Table Example
##DATA TYPE= NMR PEAK TABLE
##.OBSERVE FREQUENCY= 400.0
##.OBSERVE NUCLEUS= ^13C
##XUNITS= HZ
##PEAK TABLE= (XY..XY)
(20000.0, 50.0) (4000.0, 100.0)
##END=
";
    let pt = parse_jcamp_1d(peak_table).expect("parse PEAK TABLE");
    assert_eq!(pt.nucleus, "13C");
    assert_eq!(pt.ppm_axis, vec![50.0, 10.0]);
    assert_eq!(pt.real, vec![50.0, 100.0]);
}

#[test]
fn jcamp_malformed_and_hostile_inputs_never_panic() {
    // 1. DUP bomb attempting > 2M points
    let dup_bomb = "\
##TITLE= DUP Bomb
##XUNITS= PPM
##FIRSTX= 10.0
##LASTX= 0.0
##XYDATA= (X++(Y..Y))
10.0A00s9999999
##END=
";
    assert!(parse_jcamp_1d(dup_bomb).is_err());

    // 2. XUNITS=HZ without OBSERVE FREQUENCY
    let no_freq = "\
##TITLE= Missing Freq
##XUNITS= HZ
##FIRSTX= 5000.0
##LASTX= 0.0
##XYDATA= (X++(Y..Y))
5000.0 1.0 2.0
##END=
";
    assert!(parse_jcamp_1d(no_freq).is_err());

    // 3. Unexpected garbage character in ASDF
    let garbage = "\
##TITLE= Garbage
##XUNITS= PPM
##FIRSTX= 10.0
##LASTX= 0.0
##XYDATA= (X++(Y..Y))
10.0 A00 !?z
##END=
";
    assert!(parse_jcamp_1d(garbage).is_err());

    // 4. DIF token before any initial absolute Y
    let dif_first = "\
##TITLE= DIF First
##XUNITS= PPM
##FIRSTX= 10.0
##LASTX= 0.0
##XYDATA= (X++(Y..Y))
10.0 J5 K0
##END=
";
    assert!(parse_jcamp_1d(dif_first).is_err());

    // 5. Empty / header-only JCAMP
    assert!(parse_jcamp_1d("##TITLE= Empty\n##END=\n").is_err());

    // 6. Non-finite FIRSTX
    let nan_firstx = "\
##TITLE= NaN
##FIRSTX= NaN
##LASTX= 0.0
##XYDATA= (X++(Y..Y))
10.0 1.0 2.0
##END=
";
    assert!(parse_jcamp_1d(nan_firstx).is_err());

    // 7. Existing ParamSet API remains 100% intact
    let p = ParamSet::parse("##$TD= 32768\n##$NUC1= <1H>\n##END=\n");
    assert_eq!(p.get_i64("TD"), Some(32768));
    assert_eq!(p.get_str("NUC1"), Some("1H"));
}

// ============================================================================
// Varian / Agilent VNMR 1D FID Tests
// ============================================================================

fn build_synthetic_procpar(tn: &str, solvent: &str, np: usize, sfrq: f64, sw: f64) -> String {
    format!(
        "\
sfrq 1 1 1e+18 0 0 2 1 1 1 64
1 {sfrq}
0
sw 1 1 100000 100 0 2 1 1 1 64
1 {sw}
0
tn 2 2 8 0 0 2 1 1 1 64
1 \"{tn}\"
0
solvent 2 2 16 0 0 2 1 1 1 64
1 \"{solvent}\"
0
np 7 1 524288 32 2 2 1 1 1 64
1 {np}
0
tof 1 1 1e+06 -1e+06 0 2 1 1 1 64
1 250.5
0
reffrq 1 1 1e+18 0 0 2 1 1 1 64
1 500.0
0
rfl 1 1 1e+06 -1e+06 0 2 1 1 1 64
1 500.0
0
rfp 1 1 1e+06 -1e+06 0 2 1 1 1 64
1 0.0
0
at 1 1 100 0 0 2 1 1 1 64
1 2.048
0
lb 1 1 1000 -1000 0 2 1 1 1 64
1 0.3
0
rp 1 1 360 -360 0 2 1 1 1 64
1 12.5
0
lp 1 1 3600 -3600 0 2 1 1 1 64
1 -45.0
0
seqfil 2 2 32 0 0 2 1 1 1 64
1 \"s2pul\"
0
temp 1 1 150 -150 0 2 1 1 1 64
1 25.0
0
"
    )
}

fn encode_varian_fid_header(
    nblocks: i32,
    ntraces: i32,
    np: i32,
    ebytes: i32,
    status: u16,
    nbheaders: i32,
) -> Vec<u8> {
    let tbytes = np * ebytes;
    let bbytes = ntraces * tbytes + nbheaders * (VARIAN_BLOCK_HEADER_BYTES as i32);
    let mut out = Vec::with_capacity(VARIAN_FILE_HEADER_BYTES + VARIAN_BLOCK_HEADER_BYTES);
    out.extend_from_slice(&nblocks.to_be_bytes());
    out.extend_from_slice(&ntraces.to_be_bytes());
    out.extend_from_slice(&np.to_be_bytes());
    out.extend_from_slice(&ebytes.to_be_bytes());
    out.extend_from_slice(&tbytes.to_be_bytes());
    out.extend_from_slice(&bbytes.to_be_bytes());
    out.extend_from_slice(&69i16.to_be_bytes()); // vers_id
    out.extend_from_slice(&status.to_be_bytes());
    out.extend_from_slice(&nbheaders.to_be_bytes());
    // 28-byte block header
    out.extend_from_slice(&0i16.to_be_bytes()); // scale
    out.extend_from_slice(&status.to_be_bytes()); // block status
    out.extend_from_slice(&1i16.to_be_bytes()); // index
    out.extend_from_slice(&0i16.to_be_bytes()); // mode
    out.extend_from_slice(&16i32.to_be_bytes()); // ctcount
    out.extend_from_slice(&0.0f32.to_be_bytes()); // lpval
    out.extend_from_slice(&0.0f32.to_be_bytes()); // rpval
    out.extend_from_slice(&0.0f32.to_be_bytes()); // lvl
    out.extend_from_slice(&0.0f32.to_be_bytes()); // tlt
    out
}

#[test]
fn varian_i32_and_bruker_compat_roundtrip() {
    let dir = TempDir::new("varian_i32");
    let samples = vec![
        Complex64::new(1000.0, -500.0),
        Complex64::new(-250000.0, 123456.0),
        Complex64::new(0.0, 42.0),
        Complex64::new(i32::MAX as f64, i32::MIN as f64),
    ];
    let np = samples.len() * 2;
    let procpar = build_synthetic_procpar("H1", "cdcl3", np, 500.0025, 6000.0);
    fs::write(dir.path.join("procpar"), &procpar).unwrap();

    let mut fid_bytes =
        encode_varian_fid_header(1, 1, np as i32, 4, S_DATA | S_32 | S_COMPLEX, 1);
    for z in &samples {
        fid_bytes.extend_from_slice(&(z.re as i32).to_be_bytes());
        fid_bytes.extend_from_slice(&(z.im as i32).to_be_bytes());
    }
    fs::write(dir.path.join("fid"), &fid_bytes).unwrap();

    let v = Varian1D::read(&dir.path).expect("read synthetic Varian i32 fid");
    assert_eq!(v.fid, samples);
    assert!(approx_eq(v.sfrq, 500.0025, 1e-12));
    assert!(approx_eq(v.sw_hz, 6000.0, 1e-12));
    assert_eq!(v.params.tn, "H1");
    assert_eq!(v.nucleus, "1H");
    assert_eq!(v.solvent.as_deref(), Some("cdcl3"));
    assert_eq!(v.params.np, Some(np));
    assert!(approx_eq(v.params.tof, 250.5, 1e-12));
    assert_eq!(v.params.reffrq, Some(500.0));
    assert!(approx_eq(v.params.rfl, 500.0, 1e-12));
    assert!(approx_eq(v.params.rfp, 0.0, 1e-12));
    assert_eq!(v.params.at, Some(2.048));
    assert_eq!(v.params.lb, Some(0.3));
    assert!(approx_eq(v.params.rp, 12.5, 1e-12));
    assert!(approx_eq(v.params.lp, -45.0, 1e-12));
    assert_eq!(v.params.seqfil, "s2pul");
    // offset_ppm = (sw - rfl + rfp) / reffrq = (6000 - 500 + 0) / 500 = 11.0 ppm
    assert!(approx_eq(v.offset_ppm, 11.0, 1e-12));
    assert!(!v.is_spectrum);
    assert_eq!(v.sha256, sha256_hex(&fid_bytes));

    // Verify Bruker compatibility bridge for Pipeline1D: imaginary sign is conjugated from
    // Varian's raw sign convention into Bruker's orientation so positive frequency offsets land
    // at higher ppm.
    let expected_bruker_fid: Vec<Complex64> = samples.iter().map(Complex64::conj).collect();
    let bruker = v.to_bruker_compat().expect("convert Varian1D to Bruker1D");
    assert_eq!(bruker.fid, expected_bruker_fid);
    assert_eq!(bruker.fid_td(), expected_bruker_fid.as_slice());
    assert_eq!(bruker.acqus.nuc1, "1H");
    assert_eq!(bruker.acqus.solvent, "cdcl3");
    assert_eq!(bruker.acqus.pulprog, "s2pul");
    assert_eq!(bruker.group_delay(), (0.0, GroupDelaySource::AnalogDigmod0));
    let (left_ppm, right_ppm) = bruker.acqus.raw_ppm_limits();
    assert!(approx_eq(left_ppm, 11.0, 1e-9), "left_ppm={left_ppm}");
    assert!(approx_eq(right_ppm, -1.0, 1e-9), "right_ppm={right_ppm}");
}

#[test]
fn varian_f32_s_float_and_i16_modes() {
    // 1. S_FLOAT (f32) with C13 nucleus
    let dir_f32 = TempDir::new("varian_f32");
    let expected_f32 = vec![
        Complex64::new(1.5, -2.25),
        Complex64::new(1024.125, 0.0),
        Complex64::new(-0.0625, 33.75),
    ];
    let np = expected_f32.len() * 2;
    let procpar = build_synthetic_procpar("C13", "d2o", np, 125.758, 30000.0);
    fs::write(dir_f32.path.join("procpar"), &procpar).unwrap();

    let mut fid_bytes =
        encode_varian_fid_header(1, 1, np as i32, 4, S_DATA | S_FLOAT | S_COMPLEX, 1);
    for z in &expected_f32 {
        fid_bytes.extend_from_slice(&(z.re as f32).to_be_bytes());
        fid_bytes.extend_from_slice(&(z.im as f32).to_be_bytes());
    }
    fs::write(dir_f32.path.join("fid"), &fid_bytes).unwrap();

    let v = Varian1D::read(&dir_f32.path).expect("read synthetic Varian f32 fid");
    assert_eq!(v.nucleus, "13C");
    assert_eq!(v.solvent.as_deref(), Some("d2o"));
    assert_eq!(v.fid, expected_f32);

    // 2. 16-bit integer mode (ebytes = 2, S_32 unset, S_FLOAT unset)
    let dir_i16 = TempDir::new("varian_i16");
    let expected_i16 = vec![Complex64::new(32000.0, -32000.0), Complex64::new(-7.0, 19.0)];
    let np16 = expected_i16.len() * 2;
    fs::write(
        dir_i16.path.join("procpar"),
        build_synthetic_procpar("F19", "cdcl3", np16, 470.5, 50000.0),
    )
    .unwrap();
    let mut fid16 = encode_varian_fid_header(1, 1, np16 as i32, 2, S_DATA | S_COMPLEX, 1);
    for z in &expected_i16 {
        fid16.extend_from_slice(&(z.re as i16).to_be_bytes());
        fid16.extend_from_slice(&(z.im as i16).to_be_bytes());
    }
    fs::write(dir_i16.path.join("fid"), &fid16).unwrap();

    let v16 = Varian1D::read(&dir_i16.path).expect("read synthetic Varian i16 fid");
    assert_eq!(v16.nucleus, "19F");
    assert_eq!(v16.fid, expected_i16);
    assert_eq!(normalize_varian_nucleus("Si29"), "29Si");
}

#[test]
fn varian_to_bruker_compat_places_positive_offset_at_higher_ppm() {
    use std::f64::consts::PI;

    use spectra_io::varian2d::apply_varian_quadrature_sign;

    // 500 MHz 1H spectrum, SW = 6000 Hz (12.0 ppm), rfl = 500 Hz, rfp = 0 Hz:
    // left_ppm = 11.0 ppm, right_ppm = -1.0 ppm, carrier = 5.0 ppm.
    let n = 256usize;
    let sf_mhz = 500.0;
    let sw_hz = 6000.0;
    let carrier_ppm = 5.0;
    let peaks = [(7.26_f64, 1.0_f64), (1.20_f64, 0.6_f64)];

    // Synthesize in Varian raw stored convention: high ppm (positive offset above carrier)
    // rotates at negative frequency `exp(-i * 2 * pi * nu * t)`.
    let raw_fid: Vec<Complex64> = (0..n)
        .map(|k| {
            let t = k as f64 / sw_hz;
            let decay = (-PI * 12.0 * t).exp();
            peaks
                .iter()
                .map(|&(ppm, amp)| {
                    let nu_hz = (ppm - carrier_ppm) * sf_mhz;
                    Complex64::from_polar(amp * decay, -2.0 * PI * nu_hz * t)
                })
                .sum()
        })
        .collect();

    let dir = TempDir::new("varian_freq_sign");
    let np = n * 2;
    fs::write(
        dir.path.join("procpar"),
        build_synthetic_procpar("H1", "cdcl3", np, sf_mhz, sw_hz),
    )
    .unwrap();
    let mut fid_bytes =
        encode_varian_fid_header(1, 1, np as i32, 4, S_DATA | S_FLOAT | S_COMPLEX, 1);
    for z in &raw_fid {
        fid_bytes.extend_from_slice(&(z.re as f32).to_be_bytes());
        fid_bytes.extend_from_slice(&(z.im as f32).to_be_bytes());
    }
    fs::write(dir.path.join("fid"), &fid_bytes).unwrap();

    let v = Varian1D::read(&dir.path).expect("read synthetic Varian frequency-offset fid");
    let bruker = v.to_bruker_compat().expect("convert Varian1D to Bruker1D");

    // Must match Varian2D's proven `apply_varian_quadrature_sign(..., true)` convention.
    let mut expected_fid = v.fid.clone();
    apply_varian_quadrature_sign(&mut expected_fid, true);
    assert_eq!(bruker.fid, expected_fid);

    // Apply Bruker-order transform: `fftshift(unnormalized_inverse_dft(bruker.fid))`.
    let mut spec = vec![Complex64::new(0.0, 0.0); n];
    for (m, slot) in spec.iter_mut().enumerate() {
        let mut acc = Complex64::new(0.0, 0.0);
        for (k, &z) in bruker.fid.iter().enumerate() {
            let angle = 2.0 * PI * (m * k) as f64 / n as f64;
            acc += z * Complex64::from_polar(1.0, angle);
        }
        *slot = acc;
    }
    spec.rotate_right(n / 2);

    let (left_ppm, right_ppm) = bruker.acqus.raw_ppm_limits();
    let sw_ppm = left_ppm - right_ppm;
    let bin_ppm = sw_ppm / n as f64;
    let ppm_at = |idx: usize| left_ppm - sw_ppm * idx as f64 / n as f64;
    let nearest_idx = |target_ppm: f64| -> usize {
        (0..n)
            .min_by(|&a, &b| {
                (ppm_at(a) - target_ppm)
                    .abs()
                    .total_cmp(&(ppm_at(b) - target_ppm).abs())
            })
            .unwrap()
    };

    // Strongest peak (positive offset +2.26 ppm above 5.0 ppm carrier) MUST land at 7.26 ppm
    // (index < n/2, higher ppm), NOT mirrored to 2.74 ppm!
    let top_idx = (0..n)
        .max_by(|&a, &b| spec[a].norm().total_cmp(&spec[b].norm()))
        .unwrap();
    let top_ppm = ppm_at(top_idx);
    assert!(
        top_idx < n / 2 && (top_ppm - 7.26).abs() <= bin_ppm,
        "positive offset peak landed at {top_ppm:.3} ppm (idx={top_idx}), expected 7.26 ppm"
    );

    // Mirror position of 7.26 ppm (2.74 ppm) must have negligible signal.
    let mirror_726 = spec[nearest_idx(2.0 * carrier_ppm - 7.26)].norm();
    assert!(
        mirror_726 < 0.05 * spec[top_idx].norm(),
        "mirrored artifact at 2.74 ppm is too large: {mirror_726} vs {}",
        spec[top_idx].norm()
    );

    // Negative-offset peak (-3.80 ppm below carrier) MUST land at 1.20 ppm (idx > n/2),
    // NOT mirrored to 8.80 ppm!
    let idx_120 = nearest_idx(1.20);
    let local_120_idx = (idx_120.saturating_sub(3)..=(idx_120 + 3).min(n - 1))
        .max_by(|&a, &b| spec[a].norm().total_cmp(&spec[b].norm()))
        .unwrap();
    let ppm_120 = ppm_at(local_120_idx);
    assert!(
        local_120_idx > n / 2 && (ppm_120 - 1.20).abs() <= bin_ppm,
        "negative offset peak landed at {ppm_120:.3} ppm (idx={local_120_idx}), expected 1.20 ppm"
    );
    let mirror_120 = spec[nearest_idx(2.0 * carrier_ppm - 1.20)].norm();
    assert!(
        mirror_120 < 0.05 * spec[local_120_idx].norm(),
        "mirrored artifact at 8.80 ppm is too large: {mirror_120} vs {}",
        spec[local_120_idx].norm()
    );
}

#[test]
fn varian_truncated_and_corrupt_files_are_rejected() {
    let dir = TempDir::new("varian_trunc");
    fs::write(
        dir.path.join("procpar"),
        build_synthetic_procpar("H1", "cdcl3", 8, 500.0, 6000.0),
    )
    .unwrap();

    // 1. Truncated file header (< 32 bytes)
    fs::write(dir.path.join("fid"), [0u8; 20]).unwrap();
    assert!(Varian1D::read(&dir.path).is_err());

    // 2. Header declares np=8 (32 bytes of i32 data) but trace payload is truncated by 4 bytes
    let mut partial = encode_varian_fid_header(1, 1, 8, 4, S_DATA | S_32 | S_COMPLEX, 1);
    partial.extend_from_slice(&[0u8; 28]);
    fs::write(dir.path.join("fid"), &partial).unwrap();
    assert!(Varian1D::read(&dir.path).is_err());

    // 3. Odd np (cannot form complex pairs)
    let mut odd_np = encode_varian_fid_header(1, 1, 7, 4, S_DATA | S_32 | S_COMPLEX, 1);
    odd_np.extend_from_slice(&[0u8; 28]);
    fs::write(dir.path.join("fid"), &odd_np).unwrap();
    assert!(Varian1D::read(&dir.path).is_err());

    // 4. S_FLOAT containing NaN
    let mut nan_fid = encode_varian_fid_header(1, 1, 2, 4, S_DATA | S_FLOAT | S_COMPLEX, 1);
    nan_fid.extend_from_slice(&f32::NAN.to_be_bytes());
    nan_fid.extend_from_slice(&0.0f32.to_be_bytes());
    fs::write(dir.path.join("fid"), &nan_fid).unwrap();
    assert!(Varian1D::read(&dir.path).is_err());
}

// ============================================================================
// CSV / TSV / Whitespace 1D Spectrum Tests
// ============================================================================

#[test]
fn csv_tsv_whitespace_headers_comments_and_axis_normalization() {
    // 1. Comma CSV with comments, header, descending ppm
    let csv = "\
# Exported 1H NMR spectrum
# Solvent: CDCl3
ppm,intensity
10.0, 1.5
7.26, 100.0
0.0, 2.0
";
    let s1 = parse_csv_spectrum(csv).expect("parse comma CSV");
    assert_eq!(s1.ppm_axis, vec![10.0, 7.26, 0.0]);
    assert_eq!(s1.real, vec![1.5, 100.0, 2.0]);
    assert!(s1.imag.is_none());
    assert!(!s1.was_reversed);
    assert_eq!(s1.sha256, sha256_hex(csv.as_bytes()));

    // 2. Tab-delimited 3-column ascending ppm (must reverse to descending ppm!)
    let tsv = "\
# ascending axis
ppm\treal\timag
0.0\t10.0\t-1.0
5.0\t50.0\t2.5
10.0\t20.0\t0.5
";
    let dir = TempDir::new("csv_tsv");
    let path = dir.path.join("ethanol_1h.tsv");
    fs::write(&path, tsv).unwrap();

    let s2 = CsvSpectrum1D::read(&path).expect("read TSV from disk");
    assert_eq!(s2.title, "ethanol_1h");
    assert!(s2.was_reversed);
    assert_eq!(s2.ppm_axis, vec![10.0, 5.0, 0.0]);
    assert_eq!(s2.real, vec![20.0, 50.0, 10.0]);
    assert_eq!(s2.imag, Some(vec![0.5, 2.5, -1.0]));

    // 3. Whitespace-delimited without header
    let ws = "  12.0   1.0e2 \n  6.0   -2.5e1\n  0.0   0.0\n";
    let s3 = parse_csv_spectrum(ws).expect("parse whitespace spectrum");
    assert!(!s3.was_reversed);
    assert_eq!(s3.ppm_axis, vec![12.0, 6.0, 0.0]);
    assert_eq!(s3.real, vec![100.0, -25.0, 0.0]);
}

#[test]
fn csv_rejects_nan_inf_corrupt_and_inconsistent_rows() {
    // NaN intensity
    assert!(parse_csv_spectrum("ppm,intensity\n10.0,1.0\n5.0,NaN\n").is_err());
    // Infinity ppm
    assert!(parse_csv_spectrum("ppm,intensity\ninf,1.0\n5.0,2.0\n").is_err());
    // Corrupt text in data row
    assert!(parse_csv_spectrum("10.0,not_a_number\n5.0,2.0\n").is_err());
    // Inconsistent column count (2 cols then 3 cols)
    assert!(parse_csv_spectrum("10.0,1.0\n5.0,2.0,3.0\n").is_err());
    // Header-only / empty
    assert!(parse_csv_spectrum("# only comment\nppm,intensity\n").is_err());
    assert!(parse_csv_spectrum("   \n\n").is_err());
}

// ============================================================================
// JCAMP & Multi-Vendor Regression Tests
// ============================================================================

#[test]
fn jcamp_sqz_e_pseudo_digits_and_delta_x_and_ntuples_intensity() {
    // P1-5: SQZ 'E' (+5) and 'e' (-5) immediately following a decimal X value must NOT be
    // consumed as unsigned scientific exponents! Signed exponents (`1.5E-02`) still work.
    let sqz_e_jdx = "\
##TITLE= SQZ E After Decimal X
##DATA TYPE= NMR SPECTRUM
##.OBSERVE FREQUENCY= 500.0
##.OBSERVE NUCLEUS= ^1H
##XUNITS= PPM
##FIRSTX= 10.0
##LASTX= 8.0
##XFACTOR= 1.0
##YFACTOR= 1.0
##XYDATA= (X++(Y..Y))
10.00E25e10 1.5E-02
##END=
";
    let sp = parse_jcamp_1d(sqz_e_jdx).expect("parse SQZ E/e after decimal X");
    assert_eq!(sp.real.len(), 3);
    assert!(approx_eq(sp.real[0], 525.0, 1e-12));
    assert!(approx_eq(sp.real[1], -510.0, 1e-12));
    assert!(approx_eq(sp.real[2], 0.015, 1e-12));

    // P1-6a: Infer delta_x from (line2_x - line1_x) / line1_y_count when LASTX & DELTAX omitted.
    let no_lastx_jdx = "\
##TITLE= Omitted LASTX and DELTAX
##DATA TYPE= NMR SPECTRUM
##.OBSERVE FREQUENCY= 500.0
##.OBSERVE NUCLEUS= ^1H
##XUNITS= PPM
##FIRSTX= 10.0
##XFACTOR= 1.0
##YFACTOR= 1.0
##XYDATA= (X++(Y..Y))
10.0 1.0 2.0 3.0 4.0
6.0 5.0 6.0 7.0 8.0
##END=
";
    let sp_inferred = parse_jcamp_1d(no_lastx_jdx).expect("parse XYDATA without LASTX/DELTAX");
    assert_eq!(sp_inferred.ppm_axis, vec![10.0, 9.0, 8.0, 7.0, 6.0, 5.0, 4.0, 3.0]);
    assert_eq!(sp_inferred.real, vec![1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0]);

    // P1-6b: NTUPLES SYMBOL=I denoting Intensity (not Imaginary, no "R" symbol) routes to Real.
    let ntuples_intensity = "\
##TITLE= NTUPLES Intensity I
##DATA TYPE= NMR SPECTRUM
##.OBSERVE FREQUENCY= 400.0
##.OBSERVE NUCLEUS= ^1H
##NTUPLES= NMR SPECTRUM
##VAR_NAME= FREQUENCY, INTENSITY
##SYMBOL= X, I
##UNITS= PPM, ARBITRARY UNITS
##FIRST= 10.0, 0.0
##LAST= 4.0, 0.0
##FACTOR= 1.0, 1.0
##DATA TABLE= (X++(I..I)), PROFILE
10.0 10.0 20.0 30.0 40.0
##END NTUPLES= NMR SPECTRUM
##END=
";
    let sp_int = parse_jcamp_1d(ntuples_intensity).expect("parse NTUPLES with SYMBOL=I intensity");
    assert_eq!(sp_int.ppm_axis, vec![10.0, 8.0, 6.0, 4.0]);
    assert_eq!(sp_int.real, vec![10.0, 20.0, 30.0, 40.0]);
    assert!(sp_int.imag.is_none());
}

#[test]
fn varian_nbheaders_mask_and_real_only_spectrum_odd_np() {
    use spectra_io::varian::S_SPEC;

    // 1. nbheaders with upper flag bits set (0x0001_0001 -> low nibble = 1) reads cleanly.
    let dir_flags = TempDir::new("varian_nbhdr_mask");
    let samples = vec![Complex64::new(10.0, -20.0), Complex64::new(30.0, 40.0)];
    let np = samples.len() * 2;
    fs::write(
        dir_flags.path.join("procpar"),
        build_synthetic_procpar("H1", "cdcl3", np, 500.0, 6000.0),
    )
    .unwrap();
    let mut fid_bytes =
        encode_varian_fid_header(1, 1, np as i32, 4, S_DATA | S_FLOAT | S_COMPLEX, 1);
    // Patch bbytes (stays 1 block header) and set upper flag bits in nbheaders (0x0001_0001).
    fid_bytes[28..32].copy_from_slice(&0x0001_0001_i32.to_be_bytes());
    for z in &samples {
        fid_bytes.extend_from_slice(&(z.re as f32).to_be_bytes());
        fid_bytes.extend_from_slice(&(z.im as f32).to_be_bytes());
    }
    fs::write(dir_flags.path.join("fid"), &fid_bytes).unwrap();
    let v = Varian1D::read(&dir_flags.path).expect("masked nbheaders must succeed");
    assert_eq!(v.fid, samples);
    let _b1 = v.to_bruker_compat().expect("compat 1");
    let _b2 = v.to_bruker_compat().expect("compat 2");

    // 2. Real-only processed spectrum (S_SPEC != 0 && S_COMPLEX == 0) with odd np = 5
    //    decodes all 5 real values as Complex64::new(re, 0.0).
    let dir_real = TempDir::new("varian_real_spec");
    let real_vals = [1.5f32, -2.5, 10.0, 0.25, 42.0];
    fs::write(
        dir_real.path.join("procpar"),
        build_synthetic_procpar("H1", "cdcl3", real_vals.len(), 500.0, 6000.0),
    )
    .unwrap();
    let mut spec_bytes = encode_varian_fid_header(
        1,
        1,
        real_vals.len() as i32,
        4,
        S_DATA | S_SPEC | S_FLOAT,
        1,
    );
    for &r in &real_vals {
        spec_bytes.extend_from_slice(&r.to_be_bytes());
    }
    fs::write(dir_real.path.join("fid"), &spec_bytes).unwrap();
    let v_spec = Varian1D::read(&dir_real.path).expect("real-only S_SPEC with odd np must succeed");
    assert!(v_spec.is_spectrum);
    assert_eq!(v_spec.fid.len(), 5);
    for (got, &want) in v_spec.fid.iter().zip(real_vals.iter()) {
        assert_eq!(*got, Complex64::new(f64::from(want), 0.0));
    }
}

#[test]
fn csv_trailing_delimiter_title_header_and_nonmonotonic_sort() {
    // 1. Trailing empty field on comma/semicolon/tab lines + leading non-delimited title header.
    let csv = "\
Ethanol 1H NMR Spectrum
ppm,intensity,
10.0, 1.0,
7.26, 100.0,
0.0, 2.0,
";
    let s1 = parse_csv_spectrum(csv).expect("parse CSV with title header and trailing commas");
    assert_eq!(s1.ppm_axis, vec![10.0, 7.26, 0.0]);
    assert_eq!(s1.real, vec![1.0, 100.0, 2.0]);
    assert!(!s1.was_reversed);

    // Single-line title directly before data (no column header) must not lock delimiter to whitespace.
    let semi = "Sample Title\n5.0;50.0;\n10.0;10.0;\n";
    let s2 = parse_csv_spectrum(semi).expect("parse semicolon CSV after title");
    assert_eq!(s2.ppm_axis, vec![10.0, 5.0]);
    assert_eq!(s2.real, vec![10.0, 50.0]);
    assert!(s2.was_reversed);

    // 2. Non-monotonic ppm rows must be sorted descending while preserving (ppm, real, imag).
    let scrambled = "\
ppm\treal\timag\t
5.0\t50.0\t-5.0\t
10.0\t10.0\t-10.0\t
0.0\t0.5\t0.1\t
7.26\t100.0\t2.0\t
";
    let s3 = parse_csv_spectrum(scrambled).expect("parse non-monotonic 3-col TSV");
    assert!(s3.was_reversed);
    assert_eq!(s3.ppm_axis, vec![10.0, 7.26, 5.0, 0.0]);
    assert_eq!(s3.real, vec![10.0, 100.0, 50.0, 0.5]);
    assert_eq!(s3.imag, Some(vec![-10.0, 2.0, -5.0, 0.1]));
}

// ============================================================================
// Launch-Eve Fix-4 Regression Tests (AR-4b P1-3; AR-6 P0-3, P1-6, P2-2)
// ============================================================================

#[test]
fn jcamp_unsigned_scientific_notation_shift_reference_and_link_blocks() {
    // 1. Signed scientific notation (`1.23E+5`, `4.56e+2`, `100E+3`) in ASDF XYDATA without
    //    breaking SQZ `E5` (unsigned `[Ee]<digits>` in ASDF XYDATA is reserved for SQZ `+5`/`-5`).
    let sci_jdx = "\
##TITLE= Signed Scientific Notation in XYDATA
##DATA TYPE= NMR SPECTRUM
##.OBSERVE FREQUENCY= 500.0
##.OBSERVE NUCLEUS= ^1H
##XUNITS= PPM
##FIRSTX= 10.0
##LASTX= 0.0
##XFACTOR= 1.0
##YFACTOR= 1.0
##XYDATA= (X++(Y..Y))
10.0 1.23E+5 4.56e+2 100E+3
2.0 E5
##END=
";
    let sp_sci = parse_jcamp_1d(sci_jdx).expect("parse signed scientific notation");
    assert_eq!(sp_sci.real.len(), 4);
    assert!(approx_eq(sp_sci.real[0], 123_000.0, 1e-9));
    assert!(approx_eq(sp_sci.real[1], 456.0, 1e-9));
    assert!(approx_eq(sp_sci.real[2], 100_000.0, 1e-9));
    assert!(approx_eq(sp_sci.real[3], 55.0, 1e-9), "standalone SQZ E5 must still be +55");

    // Unsigned scientific notation (`1.23E5`, `4.56e2`, `100E3`) works in non-ASDF XYPOINTS.
    let sci_pts = "\
##TITLE= Unsigned Scientific Notation in XYPOINTS
##DATA TYPE= NMR SPECTRUM
##.OBSERVE FREQUENCY= 500.0
##.OBSERVE NUCLEUS= ^1H
##XUNITS= PPM
##XYPOINTS= (XY..XY)
10.0, 1.23E5; 6.0, 4.56e2; 2.0, 100E3
##END=
";
    let sp_pts = parse_jcamp_1d(sci_pts).expect("parse unsigned scientific notation in XYPOINTS");
    assert_eq!(sp_pts.real.len(), 3);
    assert!(approx_eq(sp_pts.real[0], 123_000.0, 1e-9));
    assert!(approx_eq(sp_pts.real[1], 456.0, 1e-9));
    assert!(approx_eq(sp_pts.real[2], 100_000.0, 1e-9));

    // Closing single-point DIF/SQZ checkpoint line `0.0E5` must still decode X=0.0, Y=55.0.
    let ckpt_jdx = "\
##TITLE= Closing SQZ E5 Checkpoint
##DATA TYPE= NMR SPECTRUM
##.OBSERVE FREQUENCY= 500.0
##XUNITS= PPM
##FIRSTX= 10.0
##LASTX= 0.0
##XYDATA= (X++(Y..Y))
10.0A00j5j5j5
0.0E5
##END=
";
    let sp_ckpt = parse_jcamp_1d(ckpt_jdx).expect("parse closing 0.0E5 DIF checkpoint");
    assert_eq!(sp_ckpt.real, vec![100.0, 85.0, 70.0, 55.0]);

    // 2. `##.SHIFT REFERENCE=` calibrates XUNITS=HZ to true ppm offset instead of raw Hz/SF.
    //    500 MHz, FIRSTX=5000 Hz, LASTX=0 Hz (raw 10.0..0.0 ppm, 5 points, step -2.5 ppm).
    //    Point 3 (1-based) is referenced to 7.26 ppm -> delta = +2.26 ppm -> [12.26, 9.76, 7.26, 4.76, 2.26].
    let ref_jdx = "\
##TITLE= Shift Reference HZ Calibration
##DATA TYPE= NMR SPECTRUM
##.OBSERVE FREQUENCY= 500.0
##.OBSERVE NUCLEUS= ^1H
##.SHIFT REFERENCE= INTERNAL, CDCl3, 3, 7.26
##XUNITS= HZ
##FIRSTX= 5000.0
##LASTX= 0.0
##XYDATA= (X++(Y..Y))
5000.0 1.0 2.0 3.0 4.0 5.0
##END=
";
    let sp_ref = parse_jcamp_1d(ref_jdx).expect("parse HZ with .SHIFT REFERENCE");
    let want_ref = [12.26, 9.76, 7.26, 4.76, 2.26];
    for (got, want) in sp_ref.ppm_axis.iter().zip(want_ref.iter()) {
        assert!(approx_eq(*got, *want, 1e-12), "got {got}, want {want}");
    }

    // 3. `##$OFFSET=` fallback calibrates XUNITS=HZ when `##.SHIFT REFERENCE=` is absent.
    let offset_jdx = "\
##TITLE= Bruker OFFSET Fallback
##DATA TYPE= NMR SPECTRUM
##.OBSERVE FREQUENCY= 500.0
##.OBSERVE NUCLEUS= ^1H
##$OFFSET= 12.5
##XUNITS= HZ
##FIRSTX= 5000.0
##LASTX= 0.0
##XYDATA= (X++(Y..Y))
5000.0 1.0 2.0 3.0 4.0 5.0
##END=
";
    let sp_off = parse_jcamp_1d(offset_jdx).expect("parse HZ with $OFFSET fallback");
    let want_off = [12.5, 10.0, 7.5, 5.0, 2.5];
    for (got, want) in sp_off.ppm_axis.iter().zip(want_off.iter()) {
        assert!(approx_eq(*got, *want, 1e-12), "got {got}, want {want}");
    }

    // 4. `##DATA TYPE= LINK` with NMR FID block followed by NMR SPECTRUM block prefers NMR SPECTRUM.
    let link_jdx = "\
##TITLE= TopSpin Compound Link
##JCAMP-DX= 5.01
##DATA TYPE= LINK
##BLOCKS= 2
##TITLE= Ethanol FID Block
##DATA TYPE= NMR FID
##.OBSERVE FREQUENCY= 500.0
##.OBSERVE NUCLEUS= ^1H
##.SOLVENT NAME= CDCl3
##XUNITS= SECONDS
##FIRSTX= 0.0
##LASTX= 1.0
##XYDATA= (X++(Y..Y))
0.0 100.0 50.0 25.0
##END=
##TITLE= Ethanol Spectrum Block
##DATA TYPE= NMR SPECTRUM
##.OBSERVE FREQUENCY= 500.0
##.OBSERVE NUCLEUS= ^1H
##.SOLVENT NAME= CDCl3
##.SHIFT REFERENCE= INTERNAL, TMS, 1, 11.0
##XUNITS= HZ
##FIRSTX= 5000.0
##LASTX= 0.0
##XYDATA= (X++(Y..Y))
5000.0 10.0 20.0 30.0 40.0 50.0
##END=
##END=
";
    let sp_link = parse_jcamp_1d(link_jdx).expect("parse LINK with FID + SPECTRUM");
    assert!(!sp_link.is_fid, "LINK must prefer NMR SPECTRUM over NMR FID");
    assert_eq!(sp_link.title, "Ethanol Spectrum Block");
    assert_eq!(sp_link.real, vec![10.0, 20.0, 30.0, 40.0, 50.0]);
    assert!(approx_eq(sp_link.ppm_axis[0], 11.0, 1e-12));
    assert!(approx_eq(*sp_link.ppm_axis.last().unwrap(), 1.0, 1e-12));

    // 5. Single-block FID file is still preserved as `is_fid == true`.
    let fid_only = "\
##TITLE= Single FID Block
##DATA TYPE= NMR FID
##.OBSERVE FREQUENCY= 500.0
##.OBSERVE NUCLEUS= ^1H
##XUNITS= SECONDS
##FIRSTX= 0.0
##LASTX= 1.0
##XYDATA= (X++(Y..Y))
0.0 100.0 50.0 25.0
##END=
";
    let sp_fid = parse_jcamp_1d(fid_only).expect("parse single-block FID");
    assert!(sp_fid.is_fid);
    assert_eq!(sp_fid.real, vec![100.0, 50.0, 25.0]);
}

#[test]
fn csv_deferred_delimiter_multi_header_and_topspin_4col() {
    // 1. Comma-containing title line above a TSV table with a units row must NOT lock Comma!
    let tsv_with_comma_title = "\
Ethanol, CDCl3, 500 MHz
ppm\tintensity
(ppm)\t(a.u.)
10.0\t1.0
5.0\t2.5
0.0\t0.5
";
    let s1 = parse_csv_spectrum(tsv_with_comma_title).expect("comma title above TSV");
    assert_eq!(s1.ppm_axis, vec![10.0, 5.0, 0.0]);
    assert_eq!(s1.real, vec![1.0, 2.5, 0.5]);
    assert!(s1.imag.is_none());

    // 2. Multiple consecutive leading non-numeric header/units rows in CSV.
    let multi_hdr = "\
ppm,intensity
(ppm),(a.u.)
10.0,1.0
5.0,2.0
";
    let s2 = parse_csv_spectrum(multi_hdr).expect("CSV with 2 header/units rows");
    assert_eq!(s2.ppm_axis, vec![10.0, 5.0]);
    assert_eq!(s2.real, vec![1.0, 2.0]);

    // 3. 4-column TopSpin `totxt` / `convbin2asc` rows `(index, ppm, real, imag)`.
    let topspin_4col = "\
# TopSpin convbin2asc output
index  ppm       real      imag
(idx)  (ppm)     (a.u.)    (a.u.)
0      12.000    10.5      -1.2
1       6.000    50.0       0.8
2       0.000     2.5      -0.3
";
    let s3 = parse_csv_spectrum(topspin_4col).expect("4-col TopSpin totxt");
    assert_eq!(s3.ppm_axis, vec![12.0, 6.0, 0.0]);
    assert_eq!(s3.real, vec![10.5, 50.0, 2.5]);
    assert_eq!(s3.imag, Some(vec![-1.2, 0.8, -0.3]));
    assert!(!s3.was_reversed);

    // 4-column row with non-integer col 0 must be rejected.
    assert!(parse_csv_spectrum("12.5, 10.0, 1.0, 2.0\n6.5, 5.0, 2.0, 3.0\n").is_err());
}

#[test]
fn bounded_streaming_reads_reject_oversized_jcamp_varian_and_csv() {
    use spectra_io::SpectraIoError;
    use spectra_io::csv_spectrum::MAX_CSV_BYTES;
    use spectra_io::jcamp::MAX_JCAMP_BYTES;
    use spectra_io::varian::MAX_PROCPAR_BYTES;

    let dir = TempDir::new("bounded_reads");

    // Oversized sparse JCAMP file -> TooLarge
    let jdx_path = dir.path.join("huge.jdx");
    let f = fs::File::create(&jdx_path).unwrap();
    f.set_len((MAX_JCAMP_BYTES as u64) + 1024).unwrap();
    drop(f);
    assert!(matches!(
        JcampSpectrum1D::read(&jdx_path),
        Err(SpectraIoError::TooLarge { max_bytes: MAX_JCAMP_BYTES, .. })
    ));

    // Oversized sparse CSV file -> TooLarge
    let csv_path = dir.path.join("huge.csv");
    let f = fs::File::create(&csv_path).unwrap();
    f.set_len((MAX_CSV_BYTES as u64) + 1024).unwrap();
    drop(f);
    assert!(matches!(
        CsvSpectrum1D::read(&csv_path),
        Err(SpectraIoError::TooLarge { max_bytes: MAX_CSV_BYTES, .. })
    ));

    // Oversized sparse Varian procpar -> TooLarge
    let vdir = dir.path.join("huge.fid");
    fs::create_dir_all(&vdir).unwrap();
    let f = fs::File::create(vdir.join("procpar")).unwrap();
    f.set_len((MAX_PROCPAR_BYTES as u64) + 1024).unwrap();
    drop(f);
    assert!(matches!(
        Varian1D::read(&vdir),
        Err(SpectraIoError::TooLarge { max_bytes: MAX_PROCPAR_BYTES, .. })
    ));
}

#[test]
fn varian_1d_applies_block_header_power_of_two_scale_for_integer_blocks() {
    // Regression for AR-V05-2 P2-13: Varian1D::read must scale i16/i32 integer blocks by
    // 2^(block_header.scale) (matching varian2d.rs), keep S_FLOAT unscaled, and reject
    // out-of-range integer scale exponents.
    let encode_hdr = |np: i32, ebytes: i32, status: u16, scale: i16| -> Vec<u8> {
        let mut hdr = encode_varian_fid_header(1, 1, np, ebytes, status, 1);
        // Block header starts at byte 32; `scale` is the first big-endian i16 (bytes 32..34).
        hdr[VARIAN_FILE_HEADER_BYTES..VARIAN_FILE_HEADER_BYTES + 2]
            .copy_from_slice(&scale.to_be_bytes());
        hdr
    };

    // 1. i32 positive scale (+3 -> * 8.0) and negative scale (-2 -> * 0.25)
    for (tag, scale_exp, factor) in [("i32_pos", 3i16, 8.0_f64), ("i32_neg", -2i16, 0.25_f64)] {
        let dir = TempDir::new(&format!("varian_scale_{tag}"));
        let raw_samples = [(100i32, -40i32), (256i32, 12i32)];
        let np = raw_samples.len() * 2;
        fs::write(
            dir.path.join("procpar"),
            build_synthetic_procpar("H1", "cdcl3", np, 500.0, 6000.0),
        )
        .unwrap();
        let mut fid = encode_hdr(np as i32, 4, S_DATA | S_32 | S_COMPLEX, scale_exp);
        for &(re, im) in &raw_samples {
            fid.extend_from_slice(&re.to_be_bytes());
            fid.extend_from_slice(&im.to_be_bytes());
        }
        fs::write(dir.path.join("fid"), &fid).unwrap();

        let v = Varian1D::read(&dir.path).expect("read scaled Varian i32 fid");
        assert_eq!(v.block_header.scale, scale_exp);
        let expected: Vec<Complex64> = raw_samples
            .iter()
            .map(|&(re, im)| Complex64::new(f64::from(re) * factor, f64::from(im) * factor))
            .collect();
        assert_eq!(v.fid, expected, "scaled i32 mismatch for {tag}");
    }

    // 2. i16 block with scale = 4 (* 16.0)
    let dir16 = TempDir::new("varian_scale_i16");
    let raw16 = [(50i16, -25i16), (120i16, 30i16)];
    let np16 = raw16.len() * 2;
    fs::write(
        dir16.path.join("procpar"),
        build_synthetic_procpar("H1", "cdcl3", np16, 500.0, 6000.0),
    )
    .unwrap();
    let mut fid16 = encode_hdr(np16 as i32, 2, S_DATA | S_COMPLEX, 4);
    for &(re, im) in &raw16 {
        fid16.extend_from_slice(&re.to_be_bytes());
        fid16.extend_from_slice(&im.to_be_bytes());
    }
    fs::write(dir16.path.join("fid"), &fid16).unwrap();

    let v16 = Varian1D::read(&dir16.path).expect("read scaled Varian i16 fid");
    assert_eq!(
        v16.fid,
        vec![
            Complex64::new(800.0, -400.0),
            Complex64::new(1920.0, 480.0),
        ]
    );

    // 3. S_FLOAT (f32) stays unscaled even if header scale != 0
    let dir_f32 = TempDir::new("varian_scale_f32");
    fs::write(
        dir_f32.path.join("procpar"),
        build_synthetic_procpar("H1", "cdcl3", 4, 500.0, 6000.0),
    )
    .unwrap();
    let mut fid_f32 = encode_hdr(4, 4, S_DATA | S_FLOAT | S_COMPLEX, 5);
    for val in [1.5f32, -2.5f32, 3.0f32, 4.25f32] {
        fid_f32.extend_from_slice(&val.to_be_bytes());
    }
    fs::write(dir_f32.path.join("fid"), &fid_f32).unwrap();
    let vf32 = Varian1D::read(&dir_f32.path).expect("read f32 Varian fid");
    assert_eq!(
        vf32.fid,
        vec![Complex64::new(1.5, -2.5), Complex64::new(3.0, 4.25)]
    );

    // 4. Out-of-range integer scale exponent (|scale| > 30) is rejected
    let dir_bad = TempDir::new("varian_scale_bad");
    fs::write(
        dir_bad.path.join("procpar"),
        build_synthetic_procpar("H1", "cdcl3", 2, 500.0, 6000.0),
    )
    .unwrap();
    let mut fid_bad = encode_hdr(2, 4, S_DATA | S_32 | S_COMPLEX, 31);
    fid_bad.extend_from_slice(&1i32.to_be_bytes());
    fid_bad.extend_from_slice(&2i32.to_be_bytes());
    fs::write(dir_bad.path.join("fid"), &fid_bad).unwrap();
    assert!(
        Varian1D::read(&dir_bad.path).is_err(),
        "out-of-range integer scale exponent must be rejected"
    );
}
