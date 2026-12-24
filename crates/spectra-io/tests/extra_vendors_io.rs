//! JEOL Delta `.jdf` 1D, Magritek Spinsolve 1D, and Varian / Agilent 2D reader tests.
//!
//! All inputs are synthetic. The byte offsets, unit codes, and frequency signs written by the
//! builders below were taken from real instrument files, not from the readers under test.

use std::f64::consts::PI;
use std::fs;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};

use num_complex::Complex64;
use spectra_io::bruker::{ByteOrder, SampleType, sha256_hex};
use spectra_io::error::SpectraIoError;
use spectra_io::jeol_jdf::{
    JeolBaseUnit, JeolJdf1D, JeolValue, MAX_JEOL_JDF_BYTES, MAX_JEOL_POINTS, normalize_jeol_nucleus,
};
use spectra_io::magritek::{
    MAX_MAGRITEK_BYTES, MAX_MAGRITEK_PAR_BYTES, Magritek1D, MagritekDataFile, MagritekParams,
};
use spectra_io::varian::{
    S_32, S_COMPLEX, S_DATA, S_FLOAT, S_HYPERCOMPLEX, S_SPEC, Varian1D,
};
use spectra_io::varian2d::{
    MAX_DIM_POINTS, MAX_VARIAN_2D_BYTES, Varian2D, VarianQuadrature, apply_varian_quadrature_sign,
};

struct TempDir {
    path: PathBuf,
}

impl TempDir {
    fn new(tag: &str) -> Self {
        static NEXT_ID: AtomicU64 = AtomicU64::new(0);
        let id = NEXT_ID.fetch_add(1, Ordering::Relaxed);
        let path = std::env::temp_dir()
            .join(format!("bondsmith_extra_vendors_{tag}_{}_{id}", std::process::id()));
        fs::create_dir_all(&path).expect("create temp dir");
        Self { path }
    }

    fn write(&self, name: &str, bytes: impl AsRef<[u8]>) -> PathBuf {
        let path = self.path.join(name);
        fs::write(&path, bytes).expect("write fixture");
        path
    }

    /// Create a sparse file of `len` bytes.
    fn sparse(&self, name: &str, len: usize) -> PathBuf {
        let path = self.path.join(name);
        fs::File::create(&path).expect("create").set_len(len as u64).expect("set_len");
        path
    }
}

impl Drop for TempDir {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.path);
    }
}

#[track_caller]
fn assert_close(got: f64, want: f64, tol: f64) {
    assert!((got - want).abs() <= tol, "got {got}, want {want} (tolerance {tol})");
}

#[track_caller]
fn assert_all_close(got: &[f64], want: &[f64], tol: f64) {
    assert_eq!(got.len(), want.len());
    for (g, w) in got.iter().zip(want) {
        assert_close(*g, *w, tol);
    }
}

#[track_caller]
fn assert_rejected<T: std::fmt::Debug>(result: Result<T, SpectraIoError>, needle: &str) {
    let message = result.expect_err("input must be rejected").to_string();
    assert!(message.contains(needle), "`{message}` does not mention `{needle}`");
}

/// Bruker-order transform: inverse DFT, then `fftshift`. Index 0 is the left (high ppm) edge.
fn bruker_dft(x: &[Complex64]) -> Vec<Complex64> {
    let n = x.len();
    (0..n)
        .map(|k| {
            let f = k as f64 - (n / 2) as f64;
            x.iter()
                .enumerate()
                .map(|(t, z)| z * Complex64::cis(2.0 * PI * f * t as f64 / n as f64))
                .sum()
        })
        .collect()
}

fn argmax(x: &[Complex64]) -> usize {
    (0..x.len()).max_by(|&a, &b| x[a].norm().total_cmp(&x[b].norm())).expect("non-empty")
}

/// Samples of a line `bins` DFT bins to the high-ppm side of the carrier, in the sign that JEOL,
/// Spinsolve, and Varian all store: high ppm at negative frequency.
fn stored_line(n: usize, bins: f64) -> Vec<Complex64> {
    (0..n).map(|t| Complex64::cis(-2.0 * PI * bins * t as f64 / n as f64)).collect()
}

// ============================================================================
// JEOL Delta .jdf
// ============================================================================

const SECOND: [u8; 2] = [0x01, 28];
const PPM: [u8; 2] = [0x01, 26];
const HERTZ: [u8; 2] = [0x01, 13];
const MEGAHERTZ: [u8; 2] = [0xE1, 13];
const KILOHERTZ: [u8; 2] = [0xF1, 13];

struct Jdf {
    little: bool,
    f32: bool,
    axis_type: u8,
    axis_unit: [u8; 2],
    axis: (f64, f64),
    offsets: (u32, u32),
    params: Vec<[u8; 64]>,
    real: Vec<f64>,
    imag: Option<Vec<f64>>,
}

impl Jdf {
    fn u32(&self, v: u32) -> [u8; 4] {
        if self.little { v.to_le_bytes() } else { v.to_be_bytes() }
    }

    fn param(&mut self, name: &str, unit: [u8; 2], scaler: i16, value: &JeolValue) {
        let mut rec = [0u8; 64];
        let i16b = |v: i16| if self.little { v.to_le_bytes() } else { v.to_be_bytes() };
        let f64b = |v: f64| if self.little { v.to_le_bytes() } else { v.to_be_bytes() };
        let i32b = |v: i32| if self.little { v.to_le_bytes() } else { v.to_be_bytes() };
        rec[4..6].copy_from_slice(&i16b(scaler));
        rec[6..8].copy_from_slice(&unit);
        let code = match value {
            JeolValue::Text(s) => {
                rec[16..32].fill(b' ');
                rec[16..16 + s.len()].copy_from_slice(s.as_bytes());
                0
            }
            JeolValue::Integer(i) => {
                rec[16..20].copy_from_slice(&i32b(*i));
                1
            }
            JeolValue::Float(f) => {
                rec[16..24].copy_from_slice(&f64b(*f));
                2
            }
            JeolValue::Complex(re, im) => {
                rec[16..24].copy_from_slice(&f64b(*re));
                rec[24..32].copy_from_slice(&f64b(*im));
                3
            }
            JeolValue::Infinity(i) => {
                rec[16..20].copy_from_slice(&i32b(*i));
                4
            }
        };
        rec[32..36].copy_from_slice(&i32b(code));
        rec[36..64].fill(b' ');
        rec[36..36 + name.len()].copy_from_slice(name.as_bytes());
        self.params.push(rec);
    }

    fn text(&mut self, name: &str, value: &str) {
        self.param(name, [0, 0], 0, &JeolValue::Text(value.to_string()));
    }

    fn float(&mut self, name: &str, unit: [u8; 2], value: f64) {
        self.param(name, unit, 0, &JeolValue::Float(value));
    }

    fn build(&self) -> Vec<u8> {
        let mut b = vec![0u8; 1360];
        b[..8].copy_from_slice(b"JEOL.NMR");
        b[8] = u8::from(self.little);
        b[9] = 1; // major version
        b[10..12].copy_from_slice(&2u16.to_be_bytes());
        b[12] = 1; // one dimension
        b[13] = 0x80; // the x axis
        b[14] = (u8::from(self.f32) << 6) | 1; // sample type, 1D layout
        b[24] = self.axis_type;
        b[32..34].copy_from_slice(&self.axis_unit);
        b[48..54].copy_from_slice(b"sample");
        // Everything in the header is big-endian, whatever the endianness byte says.
        for d in 0..8 {
            let points = if d == 0 { self.real.len() as u32 } else { 1 };
            b[176 + 4 * d..180 + 4 * d].copy_from_slice(&points.to_be_bytes());
        }
        b[208..212].copy_from_slice(&self.offsets.0.to_be_bytes());
        b[240..244].copy_from_slice(&self.offsets.1.to_be_bytes());
        b[272..280].copy_from_slice(&self.axis.0.to_be_bytes());
        b[336..344].copy_from_slice(&self.axis.1.to_be_bytes());

        let table = 16 + 64 * self.params.len();
        let data_start = (1360 + table).next_multiple_of(4096);
        let width = if self.f32 { 4 } else { 8 };
        let blocks = 1 + usize::from(self.imag.is_some());
        b[1212..1216].copy_from_slice(&1360u32.to_be_bytes());
        b[1216..1220].copy_from_slice(&(table as u32).to_be_bytes());
        b[1284..1288].copy_from_slice(&(data_start as u32).to_be_bytes());
        b[1288..1296]
            .copy_from_slice(&((self.real.len() * width * blocks) as u64).to_be_bytes());

        b.extend(self.u32(64));
        b.extend(self.u32(0));
        b.extend(self.u32(self.params.len() as u32 - 1)); // inclusive
        b.extend(self.u32(64 * self.params.len() as u32));
        for p in &self.params {
            b.extend(p);
        }
        b.resize(data_start, 0);
        for &v in self.real.iter().chain(self.imag.iter().flatten()) {
            match (self.f32, self.little) {
                (true, true) => b.extend((v as f32).to_le_bytes()),
                (true, false) => b.extend((v as f32).to_be_bytes()),
                (false, true) => b.extend(v.to_le_bytes()),
                (false, false) => b.extend(v.to_be_bytes()),
            }
        }
        b.extend([0xAA; 32]); // trailing context section
        b
    }
}

/// A 400 MHz proton FID of 16 points at 8 kHz (20 ppm) with the carrier at 5 ppm, holding a line
/// three bins (3.75 ppm) downfield of it.
fn jeol_fid(little: bool, f32: bool) -> Jdf {
    let z = stored_line(16, 3.0);
    let mut j = Jdf {
        little,
        f32,
        axis_type: 3,
        axis_unit: SECOND,
        axis: (0.0, 15.0 / 8000.0),
        offsets: (0, 15),
        params: Vec::new(),
        real: z.iter().map(|c| c.re).collect(),
        imag: Some(z.iter().map(|c| c.im).collect()),
    };
    j.float("X_FREQ", HERTZ, 400e6);
    j.float("x_sweep", HERTZ, 8000.0);
    j.float("x_offset", PPM, 5.0);
    j.text("X_DOMAIN", "Proton");
    j.text("IRR_DOMAIN", "Carbon13");
    j.text("orders", "2 54 73");
    j.text("factors", "8  2");
    // Last on purpose: the table's high index is inclusive.
    j.text("solvent", "CHLOROFORM-D");
    j
}

#[test]
fn jeol_complex_fid_in_both_byte_orders_and_precisions() {
    for (little, f32) in [(true, false), (false, false), (true, true), (false, true)] {
        let j = jeol_fid(little, f32);
        let bytes = j.build();
        let x = JeolJdf1D::parse_bytes(&bytes).expect("parse FID");

        let order = if little { ByteOrder::Little } else { ByteOrder::Big };
        assert_eq!(x.header.byte_order, order);
        assert_eq!(x.header.data_type, if f32 { SampleType::F32 } else { SampleType::F64 });
        assert_eq!((x.header.major_version, x.header.minor_version), (1, 2));
        assert_eq!(x.header.title, "sample");
        assert!(x.is_fid() && x.spectrum.is_none());
        assert_close(x.sfo1_mhz, 400.0, 1e-9);
        assert_close(x.sw_hz, 8000.0, 1e-9);
        assert_eq!(x.carrier_ppm, Some(5.0));
        assert_eq!(x.nucleus, "1H");
        assert_eq!(x.irradiation_nucleus.as_deref(), Some("13C"));
        assert_eq!(x.solvent.as_deref(), Some("CHLOROFORM-D"));
        assert_eq!(x.params.len(), 8);
        assert_eq!(x.sha256, sha256_hex(&bytes));
        // (54 - 1) / (8 * 2) / 2 + (73 - 1) / 2 / 2
        assert_close(x.digital_filter_points.expect("filter"), 19.65625, 1e-12);

        // Real and imaginary parts come from separate blocks, and the result is `re - i*im`.
        let fid = x.fid.as_deref().expect("fid");
        let stored = stored_line(16, 3.0);
        assert_eq!(fid.len(), 16);
        for (got, want) in fid.iter().zip(&stored) {
            assert_close(got.re, want.re, 1e-7);
            assert_close(got.im, -want.im, 1e-7);
        }
        // Its transform, read off the ppm axis, has the line where it belongs.
        assert_close(x.ppm_axis[0], 15.0, 1e-12);
        assert_close(x.ppm_axis[argmax(&bruker_dft(fid))], 8.75, 1e-12);
    }
}

#[test]
fn jeol_processed_spectrum_uses_axis_limits_of_the_valid_slice() {
    for little in [true, false] {
        let mut j = jeol_fid(little, false);
        // Ten stored points, of which 3..=7 are valid and span 9 to 1 ppm.
        j.axis_type = 1;
        j.axis_unit = PPM;
        j.axis = (9.0, 1.0);
        j.offsets = (3, 7);
        j.real = (0..10).map(f64::from).collect();
        j.imag = None;
        let x = JeolJdf1D::parse_bytes(&j.build()).expect("parse real spectrum");
        assert!(!x.is_fid());
        assert_all_close(&x.ppm_axis, &[9.0, 7.0, 5.0, 3.0, 1.0], 1e-12);
        let s = x.spectrum.expect("spectrum");
        assert_eq!(s.real, [3.0, 4.0, 5.0, 6.0, 7.0]);
        assert!(s.imag.is_none());
    }
}

#[test]
fn jeol_complex_spectrum_crops_both_blocks_and_orders_axis_descending() {
    let mut j = jeol_fid(true, true);
    j.axis_unit = HERTZ;
    j.axis = (400.0, 1600.0); // ascending, 1 to 4 ppm
    j.offsets = (1, 4);
    j.real = (0..6).map(f64::from).collect();
    j.imag = Some((10..16).map(f64::from).collect());
    let x = JeolJdf1D::parse_bytes(&j.build()).expect("parse complex spectrum");
    assert_all_close(&x.ppm_axis, &[4.0, 3.0, 2.0, 1.0], 1e-12);
    let s = x.spectrum.expect("spectrum");
    assert_eq!(s.real, [4.0, 3.0, 2.0, 1.0]);
    assert_eq!(s.imag.as_deref(), Some(&[-14.0, -13.0, -12.0, -11.0][..]));
}

#[test]
fn jeol_parameters_apply_prefix_and_scaler() {
    let mut j = jeol_fid(true, false);
    j.params.clear();
    j.float("x_freq", MEGAHERTZ, 100.5);
    j.param("x_sweep", KILOHERTZ, 1, &JeolValue::Integer(2)); // 2 x 10^1 kHz
    j.float("x_offset", HERTZ, 10050.0); // 100 ppm
    j.text("x_domain", "13C");
    j.text("irrad_domain", "Proton");
    j.param("noise", [0, 0], 0, &JeolValue::Complex(1.5, -2.5));
    j.param("limit", [0, 0], 0, &JeolValue::Infinity(1));
    let x = JeolJdf1D::parse_bytes(&j.build()).expect("parse");
    assert_close(x.sfo1_mhz, 100.5, 1e-9);
    assert_close(x.sw_hz, 20_000.0, 1e-9);
    assert_close(x.carrier_ppm.expect("carrier"), 100.0, 1e-9);
    assert_eq!(x.nucleus, "13C");
    assert_eq!(x.irradiation_nucleus.as_deref(), Some("1H"));
    assert_eq!(x.solvent, None);
    assert_eq!(x.digital_filter_points, None);
    assert_eq!(x.params["x_freq"].unit.prefix_exponent, 6);
    assert_eq!(x.params["x_freq"].unit.base, JeolBaseUnit::Hertz);
    assert_eq!(x.params["noise"].value, JeolValue::Complex(1.5, -2.5));
    assert_eq!(x.params["limit"].value, JeolValue::Infinity(1));
}

#[test]
fn jeol_nucleus_names() {
    for (name, want) in [
        ("Proton", "1H"),
        ("Deuterium", "2H"),
        ("Carbon13", "13C"),
        ("Fluorine19", "19F"),
        ("Phosphorus31", "31P"),
        ("Nitrogen15", "15N"),
        ("Tin119", "119Sn"),
        ("1H", "1H"),
        ("13C", "13C"),
        ("C13", "13C"),
        ("Unknown", "Unknown"),
    ] {
        assert_eq!(normalize_jeol_nucleus(name), want);
    }
}

#[test]
fn jeol_rejects_malformed_headers() {
    let good = jeol_fid(true, false).build();
    let patched = |offset: usize, bytes: &[u8]| {
        let mut b = good.clone();
        b[offset..offset + bytes.len()].copy_from_slice(bytes);
        JeolJdf1D::parse_bytes(&b)
    };
    assert_rejected(patched(0, b"JEOL.XXX"), "magic");
    assert_rejected(patched(8, &[2]), "endianness");
    assert_rejected(patched(12, &[2]), "only 1D");
    assert_rejected(patched(13, &[0xC0]), "only 1D");
    assert_rejected(patched(14, &[0x81]), "reserved data_type");
    assert_rejected(patched(14, &[0x02]), "data_format 2");
    // Codes 3 and 4 mean complex in the axis type, but 3D and 4D in the layout.
    assert_rejected(patched(14, &[0x03]), "data_format 3");
    assert_rejected(patched(24, &[5]), "data_axis_type 5");
    assert_rejected(patched(32, &[1, 14]), "unsupported data axis unit");
    assert_rejected(patched(172, &[0x10]), "evenly spaced");
    assert_rejected(patched(176, &0u32.to_be_bytes()), "data_points");
    assert_rejected(patched(176, &(MAX_JEOL_POINTS as u32 + 1).to_be_bytes()), "data_points");
    assert_rejected(patched(240, &16u32.to_be_bytes()), "data offsets");
    assert_rejected(patched(208, &16u32.to_be_bytes()), "data offsets");
    assert_rejected(patched(336, &f64::NAN.to_be_bytes()), "non-finite data_axis");
    assert_rejected(patched(1212, &8u32.to_be_bytes()), "param_start");
    assert_rejected(patched(1284, &8u32.to_be_bytes()), "data_start");
    assert_rejected(patched(1288, &255u64.to_be_bytes()), "truncated");
    // Parameter table: record size, then an index range running past the end of the file.
    assert_rejected(patched(1360, &32u32.to_le_bytes()), "record size");
    assert_rejected(patched(1368, &u32::MAX.to_le_bytes()), "parameter table is truncated");
}

#[test]
fn jeol_rejects_truncated_oversized_and_non_finite() {
    let good = jeol_fid(false, false).build();
    let data_end = good.len() - 32;
    for len in [0, 7, 8, 100, 1359, 1360, 1375, 1400, 4096, data_end - 1] {
        assert!(JeolJdf1D::parse_bytes(&good[..len]).is_err(), "prefix of {len} bytes accepted");
    }
    assert!(JeolJdf1D::parse_bytes(&good[..data_end]).is_ok());

    // Offsets near the top of the `u32` range must not wrap or allocate.
    for offset in [1212, 1284] {
        let mut b = good.clone();
        b[offset..offset + 4].copy_from_slice(&u32::MAX.to_be_bytes());
        assert_rejected(JeolJdf1D::parse_bytes(&b), "truncated");
    }

    let mut j = jeol_fid(true, false);
    j.real[5] = f64::NAN;
    assert_rejected(JeolJdf1D::parse_bytes(&j.build()), "non-finite sample");

    let mut j = jeol_fid(true, false);
    j.params.remove(0);
    assert_rejected(JeolJdf1D::parse_bytes(&j.build()), "x_freq");
    let mut j = jeol_fid(true, false);
    j.params.remove(2);
    assert_rejected(JeolJdf1D::parse_bytes(&j.build()), "x_offset");

    let dir = TempDir::new("jdf");
    let path = dir.write("ok.jdf", &good);
    assert_eq!(
        JeolJdf1D::read(&path).expect("read"),
        JeolJdf1D::parse_bytes(&good).expect("parse")
    );
    let big = dir.sparse("big.jdf", MAX_JEOL_JDF_BYTES + 1);
    assert!(matches!(JeolJdf1D::read(&big), Err(SpectraIoError::TooLarge { .. })));
    let missing = dir.path.join("missing.jdf");
    assert!(matches!(JeolJdf1D::read(&missing), Err(SpectraIoError::Io { .. })));
}

// ============================================================================
// Magritek Spinsolve
// ============================================================================

/// 60 MHz proton, 5 kHz sweep centred on 6 ppm.
const ACQU_PAR: &str = "\
Solvent                             = \"Water\"\r
b1Freq                              = 60.0d\r
bandwidth                           = 5\r
dwellTime                           = 200\r
nrPnts                              = 16\r
rxChannel                           = \"1H\"\r
rxGain                              = 25\r
lowestFrequency                     = -2.140000000000000e+003\r
graphTitle                          = \"a = b\"\r
userData                            = \"\"\r
";

fn spinsolve_1d(data_type: u32, dims: [u32; 4], values: &[f32]) -> Vec<u8> {
    let mut b = b"SORPATAD1.1V".to_vec();
    b.extend(data_type.to_le_bytes());
    for d in dims {
        b.extend(d.to_le_bytes());
    }
    for v in values {
        b.extend(v.to_le_bytes());
    }
    b
}

/// x axis followed by interleaved complex samples (type 504, what the instrument writes).
fn spinsolve_complex(x: &[f32], y: &[Complex64]) -> Vec<u8> {
    let mut values = x.to_vec();
    values.extend(y.iter().flat_map(|z| [z.re as f32, z.im as f32]));
    spinsolve_1d(504, [y.len() as u32, 1, 1, 1], &values)
}

fn spinsolve_fid() -> Vec<u8> {
    let time_ms: Vec<f32> = (0..16u8).map(|k| f32::from(k) * 0.2).collect();
    spinsolve_complex(&time_ms, &stored_line(16, 2.0))
}

#[test]
fn magritek_folder_with_fid_and_processed_spectrum() {
    let dir = TempDir::new("spinsolve");
    dir.write("acqu.par", ACQU_PAR);
    let fid_bytes = spinsolve_fid();
    dir.write("data.1d", &fid_bytes);
    let y: Vec<Complex64> = (0..4).map(|k| Complex64::new(f64::from(k), 10.0)).collect();
    // Processed data wins over the unprocessed transform, and is stored in ascending ppm.
    dir.write("spectrum.1d", spinsolve_complex(&[0.0, 1.0, 2.0, 3.0], &[Complex64::ZERO; 4]));
    dir.write("spectrum_processed.1d", spinsolve_complex(&[-1.0, 0.5, 2.0, 3.5], &y));

    let m = Magritek1D::read(&dir.path).expect("read folder");
    assert_close(m.sfo1_mhz, 60.0, 0.0);
    assert_close(m.sw_hz, 5000.0, 0.0);
    assert_eq!(m.nucleus, "1H");
    assert_eq!(m.solvent.as_deref(), Some("Water"));
    assert_eq!(m.params.nr_pnts, Some(16));
    assert_eq!(m.params.rx_gain, Some(25.0));
    assert_eq!(m.params.dwell_time_us, Some(200.0));
    assert_eq!(m.params.lowest_frequency_hz, Some(-2140.0));
    assert_eq!(m.params.get("graphtitle"), Some("a = b"));
    assert_eq!(m.sha256, sha256_hex(&fid_bytes));

    let s = m.spectrum.as_ref().expect("spectrum");
    assert_eq!(s.ppm_axis, [3.5, 2.0, 0.5, -1.0]);
    assert_eq!(s.real, [3.0, 2.0, 1.0, 0.0]);
    assert_eq!(s.imag.as_deref(), Some(&[-10.0; 4][..]));

    // Carrier at (-2140 + 2500) / 60 = 6 ppm; the line is 2 * 312.5 Hz downfield of it.
    let fid = m.fid.as_deref().expect("fid");
    let ppm = m.fid_ppm_axis().expect("axis");
    assert_close(ppm[8], 6.0, 1e-12);
    assert!(ppm.windows(2).all(|w| w[0] > w[1]));
    assert_close(ppm[argmax(&bruker_dft(fid))], 6.0 + 625.0 / 60.0, 1e-12);

    // The parameter file and the individual data files can be named directly.
    let via_par = Magritek1D::read(dir.path.join("acqu.par")).expect("read acqu.par");
    assert_eq!((&via_par.fid, &via_par.spectrum), (&m.fid, &m.spectrum));
    let one = Magritek1D::read(dir.path.join("spectrum_processed.1d")).expect("read spectrum");
    assert!(one.fid.is_none());
    assert_eq!(one.spectrum, m.spectrum);
    let one = Magritek1D::read(dir.path.join("data.1d")).expect("read fid");
    assert!(one.spectrum.is_none());
    assert_eq!(one.fid, m.fid);
}

#[test]
fn magritek_real_and_axis_free_files() {
    let dir = TempDir::new("spinsolve_real");
    dir.write("ACQU.PAR", ACQU_PAR);
    dir.write("fid.1d", spinsolve_1d(500, [3, 1, 1, 1], &[1.0, 2.0, 3.0]));
    dir.write("spectrum.1d", spinsolve_1d(500, [4, 1, 1, 1], &[1.0, 2.0, 3.0, 4.0]));
    let m = Magritek1D::read(&dir.path).expect("read real data");
    let fid = m.fid.expect("fid");
    assert_eq!(fid.iter().map(|z| z.re).collect::<Vec<_>>(), [1.0, 2.0, 3.0]);
    assert!(fid.iter().all(|z| z.im == 0.0));
    // Without a stored axis, points run up from `lowestFrequency` in steps of sw / n.
    let s = m.spectrum.expect("spectrum");
    assert_eq!(s.real, [4.0, 3.0, 2.0, 1.0]);
    assert!(s.imag.is_none());
    let lowest = -2140.0 / 60.0;
    let step = 1250.0 / 60.0;
    let want = [lowest + 3.0 * step, lowest + 2.0 * step, lowest + step, lowest];
    assert_all_close(&s.ppm_axis, &want, 1e-12);

    let file = MagritekDataFile::parse_bytes(&spinsolve_1d(501, [1, 1, 1, 1], &[1.0, 2.0]))
        .expect("complex without axis");
    assert_eq!((file.x_axis, file.samples), (None, vec![Complex64::new(1.0, 2.0)]));
    let file = MagritekDataFile::parse_bytes(&spinsolve_1d(503, [1, 1, 1, 1], &[7.0, 2.0]))
        .expect("real with axis");
    assert_eq!((file.x_axis, file.samples), (Some(vec![7.0]), vec![Complex64::new(2.0, 0.0)]));

    // Version 1.0 headers are one dimension shorter.
    let mut old = spinsolve_1d(500, [2, 1, 1, 1], &[4.0, 5.0]);
    old.drain(28..32);
    old[8..12].copy_from_slice(b"0.1V");
    let file = MagritekDataFile::parse_bytes(&old).expect("version 1.0");
    assert_eq!(file.samples, [Complex64::new(4.0, 0.0), Complex64::new(5.0, 0.0)]);
}

const SPINSOLVE_DX: &str = "\
##TITLE=1D-1H
##JCAMP-DX=5.01 $$ Spinsolve
##DATA TYPE=NMR FID
##DATA CLASS=NTUPLES
##.OBSERVE FREQUENCY=60.0
##.OBSERVE NUCLEUS=^1H
##.SOLVENT NAME=D2O
##NTUPLES=NMR FID
##VAR_NAME=TIME, FID/REAL, FID/IMAG, PAGE NUMBER
##SYMBOL=X, R, I, N
##VAR_TYPE=INDEPENDENT, DEPENDENT, DEPENDENT, PAGE
##VAR_FORM=AFFN, AFFN, AFFN, AFFN
##VAR_DIM=4, 4, 4, 2
##UNITS=SECONDS, ARBITRARY UNITS, ARBITRARY UNITS,
##FIRST=0, 1, 5, 1
##LAST=0.0006, 4, 8, 2
##FACTOR=0.0002, 1, 1, 1
##PAGE=N=1
##DATA TABLE=(X++(R..R)), XYDATA
0 1 2 3 4
##PAGE=N=2
##DATA TABLE=(X++(I..I)), XYDATA
0 5 6 7 8
##END NTUPLES=NMR FID
##END=
";

#[test]
fn magritek_falls_back_to_jcamp() {
    let dir = TempDir::new("spinsolve_dx");
    let dx = dir.write("nmr_fid.dx", SPINSOLVE_DX);
    let want: Vec<Complex64> =
        (1..5).map(|k| Complex64::new(f64::from(k), -f64::from(k + 4))).collect();

    // On its own, the file supplies the frequency and the 200 us sampling interval.
    let m = Magritek1D::read(&dir.path).expect("read folder without acqu.par");
    assert_eq!(m.fid.as_deref(), Some(&want[..]));
    assert_close(m.sfo1_mhz, 60.0, 0.0);
    assert_close(m.sw_hz, 5000.0, 1e-6);
    assert_eq!((m.nucleus.as_str(), m.solvent.as_deref()), ("1H", Some("D2O")));
    assert_eq!(m.fid_ppm_axis(), None);
    assert_eq!(m.fid_path.as_deref(), Some(dx.as_path()));

    // With `acqu.par`, the axis can be referenced; with `data.1d`, the export is not needed.
    dir.write("acqu.par", ACQU_PAR);
    let m = Magritek1D::read(&dir.path).expect("read folder with acqu.par");
    assert_eq!(m.fid.as_deref(), Some(&want[..]));
    assert_close(m.fid_ppm_axis().expect("axis")[2], 6.0, 1e-12);
    dir.write("data.1d", spinsolve_fid());
    let m = Magritek1D::read(&dir.path).expect("read full folder");
    assert_eq!(m.fid.map(|f| f.len()), Some(16));
}

#[test]
fn magritek_parameter_fallbacks() {
    let p = MagritekParams::parse(
        "b1Freq = 80\ndwellTime = 100.0\ncenterFreqPPM = 5\nNucleus = \"13C\"\nxAxis = \"ppm\"",
    )
    .expect("parse");
    assert_eq!(p.sw_hz(), Some(10_000.0));
    assert_eq!(p.lowest_frequency_hz, Some(-4600.0));
    assert_eq!((p.nucleus.as_str(), p.x_axis.as_deref()), ("13C", Some("ppm")));
    assert_eq!((p.solvent, p.rx_gain, p.nr_pnts), (None, None, None));

    for text in ["", "bandwidth = 5", "b1Freq = 0", "b1Freq = -4", "b1Freq = nan", "b1Freq = d"] {
        assert_rejected(MagritekParams::parse(text), "b1Freq");
    }
}

#[test]
fn magritek_rejects_malformed_truncated_and_oversized() {
    let good = spinsolve_fid();
    for len in [0, 11, 12, 31, 32, good.len() - 1] {
        assert_rejected(MagritekDataFile::parse_bytes(&good[..len]), "truncated");
    }
    let mut trailing = good.clone();
    trailing.push(0);
    assert_rejected(MagritekDataFile::parse_bytes(&trailing), "follow the 16 points");
    let mut bad = good.clone();
    bad[0] = b'X';
    assert_rejected(MagritekDataFile::parse_bytes(&bad), "signature");
    let parse = |ty, dims, values: &[f32]| {
        MagritekDataFile::parse_bytes(&spinsolve_1d(ty, dims, values))
    };
    assert_rejected(parse(999, [1, 1, 1, 1], &[0.0]), "data type 999");
    assert_rejected(parse(500, [1, 2, 1, 1], &[0.0; 2]), "not a 1D file");
    assert_rejected(parse(500, [0, 1, 1, 1], &[]), "point count 0");
    assert_rejected(parse(504, [u32::MAX, 1, 1, 1], &[]), "point count");
    assert_rejected(parse(500, [1, 1, 1, 1], &[f32::INFINITY]), "non-finite");

    let dir = TempDir::new("spinsolve_bad");
    assert_rejected(Magritek1D::read(&dir.path), "no .1d or JCAMP-DX data");
    let fid = dir.write("data.1d", &good);
    assert_rejected(Magritek1D::read(&dir.path), "no acqu.par");
    assert_rejected(Magritek1D::read(&fid), "no acqu.par");
    dir.write("acqu.par", "b1Freq = 60");
    assert_rejected(Magritek1D::read(&dir.path), "bandwidth or dwellTime");
    dir.write("acqu.par", ACQU_PAR);
    let zigzag = spinsolve_complex(&[0.0, 2.0, 1.0], &[Complex64::ZERO; 3]);
    let spectrum = dir.write("spectrum.1d", zigzag);
    assert_rejected(Magritek1D::read(&spectrum), "not monotonic");
    fs::remove_file(&spectrum).expect("remove");

    let other = dir.write("notes.txt", "x");
    assert_rejected(Magritek1D::read(&other), "expected a folder");
    let missing = dir.path.join("nowhere");
    assert!(matches!(Magritek1D::read(&missing), Err(SpectraIoError::Io { .. })));
    dir.sparse("data.1d", MAX_MAGRITEK_BYTES + 1);
    assert!(matches!(Magritek1D::read(&dir.path), Err(SpectraIoError::TooLarge { .. })));
    dir.sparse("acqu.par", MAX_MAGRITEK_PAR_BYTES + 1);
    assert!(matches!(Magritek1D::read(&dir.path), Err(SpectraIoError::TooLarge { .. })));
}

// ============================================================================
// Varian / Agilent 2D
// ============================================================================

const STATES_COEF: &str = "1 0 0 0 0 0 -1 0";
const ECHO_ANTIECHO_COEF: &str = "1 0 1 0 0 -1 0 1";

/// Direct dimension: 1H, 400 MHz, 4 kHz (10 ppm), left edge at 10 ppm. Indirect dimension: 13C,
/// 100 MHz, 10 kHz (100 ppm), left edge at 120 ppm.
fn procpar_2d(ni: usize, np: usize, edits: &[(&str, &str)]) -> String {
    let mut entries: Vec<(String, String)> = [
        ("sfrq", "400.0"),
        ("reffrq", "400.0"),
        ("sw", "4000"),
        ("rfl", "200"),
        ("rfp", "200"),
        ("dfrq", "100.0"),
        ("reffrq1", "100.0"),
        ("sw1", "10000"),
        ("rfl1", "1000"),
        ("rfp1", "3000"),
        ("tn", "\"H1\""),
        ("dn", "\"C13\""),
        ("refsource1", "\"dfrq\""),
        ("axis", "\"pd\""),
        ("array", "\"phase\""),
        ("phase", "1 2"),
        ("solvent", "\"cdcl3\""),
        ("seqfil", "\"gHSQCAD\""),
    ]
    .into_iter()
    .map(|(k, v)| (k.to_string(), v.to_string()))
    .collect();
    entries.push(("ni".to_string(), ni.to_string()));
    entries.push(("np".to_string(), np.to_string()));
    for (key, value) in edits {
        entries.retain(|(k, _)| k != key);
        if !value.is_empty() {
            entries.push(((*key).to_string(), (*value).to_string()));
        }
    }
    let mut out = String::new();
    for (key, value) in entries {
        let is_text = value.starts_with('"');
        let kind = if is_text { 2 } else { 1 };
        let count = if is_text { 1 } else { value.split(' ').count() };
        out += &format!("{key} {kind} {kind} 1e+18 -1e+18 0 2 1 0 1 64\n{count} {value} \n0 \n");
    }
    out
}

/// Encode traces, dividing each block by its `2^scale` so that the reader has to restore it.
struct VarianFid<'a> {
    status: u16,
    traces_per_block: usize,
    headers_per_block: usize,
    scales: &'a [i16],
    /// Blocks flagged as holding data.
    acquired: usize,
}

const FLOAT_FID: VarianFid<'static> = VarianFid {
    status: S_DATA | S_FLOAT,
    traces_per_block: 1,
    headers_per_block: 1,
    scales: &[0],
    acquired: usize::MAX,
};

impl VarianFid<'_> {
    fn build(&self, rows: &[Vec<Complex64>]) -> Vec<u8> {
        let np = rows[0].len() * 2;
        let ebytes = if self.status & (S_FLOAT | S_32) == 0 { 2 } else { 4 };
        let tbytes = np * ebytes;
        let bbytes = self.headers_per_block * 28 + self.traces_per_block * tbytes;
        let mut b = Vec::new();
        for v in [rows.len() / self.traces_per_block, self.traces_per_block, np, ebytes, tbytes, bbytes]
        {
            b.extend((v as i32).to_be_bytes());
        }
        b.extend(0i16.to_be_bytes());
        b.extend(self.status.to_be_bytes());
        b.extend((self.headers_per_block as i32).to_be_bytes());
        for (i, block) in rows.chunks(self.traces_per_block).enumerate() {
            let scale = self.scales[i % self.scales.len()];
            let status = if i < self.acquired { self.status } else { 0 };
            let mut head = [0u8; 28];
            head[..2].copy_from_slice(&scale.to_be_bytes());
            head[2..4].copy_from_slice(&status.to_be_bytes());
            head[4..6].copy_from_slice(&(i as i16 + 1).to_be_bytes());
            head[8..12].copy_from_slice(&4i32.to_be_bytes());
            b.extend(head);
            b.resize(b.len() + 28 * (self.headers_per_block - 1), 0);
            for v in block.iter().flatten().flat_map(|z| [z.re, z.im]) {
                if self.status & S_FLOAT != 0 {
                    b.extend((v as f32).to_be_bytes());
                } else {
                    let v = v / 2f64.powi(i32::from(scale));
                    if self.status & S_32 != 0 {
                        b.extend((v as i32).to_be_bytes());
                    } else {
                        b.extend((v as i16).to_be_bytes());
                    }
                }
            }
        }
        b
    }
}

/// Distinct multiples of 8, so integer formats survive scale exponents up to 3.
fn ramp_rows(rows: usize, cols: usize) -> Vec<Vec<Complex64>> {
    (0..rows)
        .map(|r| {
            (0..cols)
                .map(|c| {
                    let v = (8 * (r * cols + c + 1)) as f64;
                    Complex64::new(v, -v)
                })
                .collect()
        })
        .collect()
}

#[test]
fn varian2d_sample_types_block_scales_and_layouts() {
    let rows = ramp_rows(8, 4);
    let want: Vec<Complex64> = rows.iter().flatten().copied().collect();
    let procpar = procpar_2d(4, 8, &[]);
    for kind in [S_FLOAT, S_32, 0] {
        // Real files set neither flag; when they are set, the layout must not change.
        for flags in [0, S_COMPLEX | S_HYPERCOMPLEX] {
            for (traces_per_block, headers_per_block) in [(1, 1), (1, 2), (2, 1), (2, 2)] {
                let fid = VarianFid {
                    status: S_DATA | kind | flags,
                    traces_per_block,
                    headers_per_block,
                    scales: &[0, 3, -2, 1],
                    acquired: usize::MAX,
                }
                .build(&rows);
                let v = Varian2D::parse_bytes(procpar.as_bytes(), &fid).expect("parse 2D");
                assert_eq!((v.rows_f1, v.cols_f2, v.ni), (8, 4, 4));
                assert_eq!(v.data, want);
                assert_eq!(v.block_headers.len(), 8 / traces_per_block);
                assert_eq!(v.block_headers[1].scale, 3);
                assert_eq!(v.block_headers[1].ctcount, 4);
                assert!(!v.is_partial());
            }
        }
    }
}

#[test]
fn varian2d_reads_directory_with_referencing() {
    let dir = TempDir::new("varian2d");
    let procpar = procpar_2d(4, 8, &[("f1coef", &format!("\"{ECHO_ANTIECHO_COEF}\""))]);
    let fid = FLOAT_FID.build(&ramp_rows(8, 4));
    dir.write("procpar", &procpar);
    dir.write("FID", &fid);
    let v = Varian2D::read(&dir.path).expect("read 2D directory");
    assert_eq!(v.dir, dir.path);
    assert_eq!(v.phase, [1, 2]);
    assert_eq!(v.quadrature, VarianQuadrature::EchoAntiecho);
    assert_eq!(v.sha256, sha256_hex(&fid));
    assert_eq!(v.procpar_sha256, sha256_hex(procpar.as_bytes()));
    assert_eq!(v.row(1), Some(&v.data[4..8]));
    assert_eq!(v.row(8), None);

    assert_eq!(v.f2.nucleus, "1H");
    assert_all_close(&v.f2.ppm_axis(4), &[10.0, 7.5, 5.0, 2.5], 1e-12);
    assert_eq!(v.f1.nucleus, "13C");
    assert_close(v.f1.sw_hz, 10_000.0, 0.0);
    assert_all_close(&v.f1.ppm_axis(4), &[120.0, 95.0, 70.0, 45.0], 1e-12);

    // The 1D reader takes the first trace of the same directory; both must agree on F2.
    let one = Varian1D::read(&dir.path).expect("read first trace");
    assert_close(v.f2.left_ppm, one.offset_ppm, 1e-12);
    assert_eq!(v.row(0), Some(&one.fid[..]));
    let (acq, acq1) = (v.to_acquisition_params(), one.to_acquisition_params());
    assert_eq!(acq, acq1);
    assert_close(acq.raw_ppm_limits().0, 10.0, 1e-9);
}

#[test]
fn varian2d_indirect_channel_selection() {
    let fid = FLOAT_FID.build(&ramp_rows(8, 4));
    let f1 = |edits: &[(&str, &str)]| {
        Varian2D::parse_bytes(procpar_2d(4, 8, edits).as_bytes(), &fid).expect("parse").f1
    };
    // Homonuclear data still carries a decoupler nucleus; `refsource1`, then `axis`, decide.
    let homo = f1(&[("refsource1", "\"sfrq\""), ("reffrq1", "400.0"), ("sw1", "4000")]);
    assert_eq!((homo.nucleus.as_str(), homo.freq_mhz), ("1H", 400.0));
    let homo = f1(&[("refsource1", ""), ("axis", "\"pp\"")]);
    assert_eq!(homo.nucleus, "1H");
    assert_close(homo.ref_mhz, 400.0, 0.0); // a 100 MHz `reffrq1` is not for this channel
    assert_eq!(f1(&[("refsource1", "")]).nucleus, "13C");
    // Neither present: equal widths mean homonuclear.
    assert_eq!(f1(&[("refsource1", ""), ("axis", "")]).nucleus, "13C");
    assert_eq!(f1(&[("refsource1", ""), ("axis", ""), ("sw1", "4000")]).nucleus, "1H");
    let n15 = f1(&[("refsource1", "\"dfrq2\""), ("dn2", "\"N15\""), ("dfrq2", "40.0")]);
    assert_eq!((n15.nucleus.as_str(), n15.freq_mhz), ("15N", 40.0));
    // No reference line: centre the axis on the channel frequency.
    let c = f1(&[("rfl1", "0"), ("rfp1", "0"), ("dfrq", "100.007")]);
    assert_close(c.carrier_ppm(), 70.0, 1e-6);
}

/// Traces for one line `b2` bins downfield of the carrier in F2 and `b1` bins in F1, stored either
/// as cosine/sine or as echo/antiecho pairs.
///
/// The pairs are derived from the interferogram definition: with `f1coef = c`, it is
/// `c0 Re(A) + c1 Im(A) + c2 Re(B) + c3 Im(B)` and `i` times the same with `c4..c7`, where `A` and
/// `B` are the transformed traces, and it must equal `exp(+i w1 t1)` at the peak.
fn line_2d(ni: usize, cols: usize, b1: f64, b2: f64, echo_antiecho: bool) -> Vec<Vec<Complex64>> {
    let direct = stored_line(cols, b2);
    (0..ni)
        .flat_map(|t1| {
            let w = 2.0 * PI * b1 * t1 as f64 / ni as f64;
            let (a, b) = if echo_antiecho {
                // Re(A) + Re(B) = cos and Im(B) - Im(A) = sin
                (Complex64::cis(-w) * 0.5, Complex64::cis(w) * 0.5)
            } else {
                // Re(A) = cos and -Re(B) = sin
                (Complex64::new(w.cos(), 0.0), Complex64::new(-w.sin(), 0.0))
            };
            [a, b].map(|amp| direct.iter().map(|z| z * amp).collect::<Vec<_>>())
        })
        .collect()
}

#[test]
fn varian2d_states_and_echo_antiecho_place_the_peak() {
    let (ni, cols) = (16, 16);
    let states = format!("\"{STATES_COEF}\"");
    let echo = format!("\"{ECHO_ANTIECHO_COEF}\"");
    for (coef, echo_antiecho, quadrature) in [
        ("", false, VarianQuadrature::States),
        (states.as_str(), false, VarianQuadrature::States),
        (echo.as_str(), true, VarianQuadrature::EchoAntiecho),
    ] {
        let fid = FLOAT_FID.build(&line_2d(ni, cols, 5.0, 3.0, echo_antiecho));
        let procpar = procpar_2d(ni, cols * 2, &[("f1coef", coef)]);
        let v = Varian2D::parse_bytes(procpar.as_bytes(), &fid).expect("parse");
        assert_eq!(v.quadrature, quadrature);
        let s = v.to_states().expect("recombine");
        assert_eq!((s.rows_f1, s.cols_f2, s.data.len()), (32, 16, 512));

        let f2: Vec<Vec<Complex64>> = s.data.chunks_exact(cols).map(bruker_dft).collect();
        let k2 = argmax(&f2[0]);
        let interferogram: Vec<Complex64> =
            f2.as_chunks().0.iter().map(|[c, s]| Complex64::new(c[k2].re, s[k2].re)).collect();
        let k1 = argmax(&bruker_dft(&interferogram));
        // Left edge 10 ppm, 0.625 ppm per bin; left edge 120 ppm, 6.25 ppm per bin.
        assert_close(s.f2.ppm_axis(cols)[k2], 5.0 + 3.0 * 0.625, 1e-12);
        assert_close(s.f1.ppm_axis(ni)[k1], 70.0 + 5.0 * 6.25, 1e-12);
    }
}

#[test]
fn varian2d_phase_order_and_quadrature_classes() {
    let parse = |ni: usize, edits: &[(&str, &str)], rows: &[Vec<Complex64>]| {
        Varian2D::parse_bytes(procpar_2d(ni, 8, edits).as_bytes(), &FLOAT_FID.build(rows))
            .expect("parse")
    };
    // `phase=2,1` stores the sine trace first; the recombined data must not depend on that.
    let rows = ramp_rows(8, 4);
    let swapped: Vec<_> = rows.chunks(2).flat_map(|p| [p[1].clone(), p[0].clone()]).collect();
    let a = parse(4, &[], &rows).to_states().expect("1,2");
    let b = parse(4, &[("phase", "2 1")], &swapped).to_states().expect("2,1");
    assert_eq!(a, b);

    for (edits, want) in [
        (&[("phase", "1"), ("array", "\"\"")][..], VarianQuadrature::SinglePhase),
        (&[("phase", ""), ("array", "")][..], VarianQuadrature::SinglePhase),
        (&[("phase", "3")][..], VarianQuadrature::Tppi),
    ] {
        let v = parse(8, edits, &rows);
        assert_eq!((v.quadrature, v.rows_f1), (want, 8));
        assert_rejected(v.to_states(), "not hypercomplex");
    }
    // Coefficients that do not fit the phase array are not guessed at.
    let sixteen = "\"1 0 0 -1 -1 0 0 -1 0 -1 -1 0 0 -1 1 0\"";
    for coef in [sixteen, "\"1 0 x 0 0 -1 0 1\"", "\"1,0,1,0,0,-1,0,1\""] {
        let v = parse(4, &[("f1coef", coef)], &rows);
        assert_eq!(v.quadrature, VarianQuadrature::Other);
        assert_rejected(v.to_states(), "not hypercomplex");
    }
    let v = parse(2, &[("f1coef", sixteen), ("phase", "1 2 3 4")], &rows);
    assert_eq!(v.quadrature, VarianQuadrature::EchoAntiecho);
    assert_eq!(v.to_states().expect("four traces").rows_f1, 4);
}

#[test]
fn varian2d_quadrature_sign_helper() {
    let mut z = vec![Complex64::new(1.0, 2.0), Complex64::new(-3.0, -4.0)];
    let original = z.clone();
    apply_varian_quadrature_sign(&mut z, false);
    assert_eq!(z, original);
    apply_varian_quadrature_sign(&mut z, true);
    assert_eq!(z, [Complex64::new(1.0, -2.0), Complex64::new(-3.0, 4.0)]);

    let v = Varian2D::parse_bytes(
        procpar_2d(4, 8, &[]).as_bytes(),
        &FLOAT_FID.build(&ramp_rows(8, 4)),
    )
    .expect("parse");
    assert!(v.bruker_sign_data().iter().zip(&v.data).all(|(a, b)| *a == b.conj()));
}

#[test]
fn varian2d_reports_partial_acquisition() {
    let fid = VarianFid { acquired: 5, ..FLOAT_FID }.build(&ramp_rows(8, 4));
    let v = Varian2D::parse_bytes(procpar_2d(4, 8, &[]).as_bytes(), &fid).expect("parse");
    assert!(v.is_partial());
    assert_eq!((v.acquired_rows, v.rows_f1), (5, 8));
}

#[test]
fn varian2d_rejects_unsupported_layouts() {
    let fid = FLOAT_FID.build(&ramp_rows(8, 4));
    let parse =
        |edits: &[(&str, &str)]| Varian2D::parse_bytes(procpar_2d(4, 8, edits).as_bytes(), &fid);
    assert!(parse(&[]).is_ok());
    assert_rejected(parse(&[("ni", "")]), "ni");
    assert_rejected(parse(&[("ni", "1")]), "outside 2..=");
    assert_rejected(parse(&[("ni", "16385")]), "outside 2..=");
    assert_rejected(parse(&[("ni", "5")]), "do not match ni (5)");
    assert_rejected(parse(&[("ni2", "32")]), "more than two dimensions");
    assert_rejected(parse(&[("array", "\"d2,phase\"")]), "array over `d2`");
    assert_rejected(parse(&[("SPARSE", "\"y\"")]), "non-uniform");
    assert_rejected(parse(&[("sampling", "\"sparse\"")]), "non-uniform");
    assert_rejected(parse(&[("phase", "\"x\"")]), "phase");
    assert_rejected(parse(&[("np", "16")]), "differs from procpar np");
    assert_rejected(parse(&[("sw1", "")]), "sw1");
    assert_rejected(parse(&[("sw1", "-1")]), "sw1");
    assert_rejected(parse(&[("dfrq", "")]), "dfrq");
    assert_rejected(parse(&[("sfrq", "")]), "sfrq");
}

#[test]
fn varian2d_rejects_malformed_truncated_and_oversized() {
    let procpar = procpar_2d(4, 8, &[]);
    let good = FLOAT_FID.build(&ramp_rows(8, 4));
    let parse = |fid: &[u8]| Varian2D::parse_bytes(procpar.as_bytes(), fid);
    for len in [0, 31, 32, 60, good.len() / 2, good.len() - 1] {
        assert_rejected(parse(&good[..len]), "truncated");
    }
    let patched = |offset: usize, bytes: &[u8]| {
        let mut b = good.clone();
        b[offset..offset + bytes.len()].copy_from_slice(bytes);
        parse(&b)
    };
    assert_rejected(patched(0, &(-1i32).to_be_bytes()), "nblocks (-1)");
    assert_rejected(patched(0, &i32::MAX.to_be_bytes()), "exceed 16384");
    assert_rejected(patched(4, &0i32.to_be_bytes()), "ntraces (0)");
    assert_rejected(patched(8, &7i32.to_be_bytes()), "odd number");
    let too_wide = (2 * MAX_DIM_POINTS as i32 + 2).to_be_bytes();
    assert_rejected(patched(8, &too_wide), "complex points exceed");
    assert_rejected(patched(12, &2i32.to_be_bytes()), "ebytes");
    assert_rejected(patched(16, &16i32.to_be_bytes()), "tbytes");
    assert_rejected(patched(20, &64i32.to_be_bytes()), "bbytes");
    assert_rejected(patched(26, &0u16.to_be_bytes()), "S_DATA");
    assert_rejected(patched(26, &(S_DATA | S_FLOAT | S_SPEC).to_be_bytes()), "S_SPEC");
    // Out-of-range block scales are rejected for integer sample formats (I16/I32); S_FLOAT is unscaled.
    let int_fid = VarianFid { status: S_DATA | S_32, ..FLOAT_FID }.build(&ramp_rows(8, 4));
    let patched_int = |offset: usize, bytes: &[u8]| {
        let mut b = int_fid.clone();
        b[offset..offset + bytes.len()].copy_from_slice(bytes);
        parse(&b)
    };
    assert_rejected(patched_int(32, &i16::MIN.to_be_bytes()), "scale exponent -32768");
    assert_rejected(patched_int(32, &31i16.to_be_bytes()), "scale exponent 31");
    assert_rejected(patched(60, &f32::NAN.to_be_bytes()), "non-finite");

    let dir = TempDir::new("varian2d_big");
    dir.write("procpar", &procpar);
    let missing = |r: Result<Varian2D, SpectraIoError>| matches!(r, Err(SpectraIoError::Io { .. }));
    assert!(missing(Varian2D::read(&dir.path)));
    assert!(missing(Varian2D::read(Path::new("/nonexistent/bondsmith.fid"))));
    dir.sparse("fid", MAX_VARIAN_2D_BYTES + 1);
    assert!(matches!(Varian2D::read(&dir.path), Err(SpectraIoError::TooLarge { .. })));
}

#[test]
fn red02_jeol_magritek_and_varian_non_finite_and_edge_case_guards() {
    // 1. JEOL RED-02 P1-4: overflowing x_offset (Hz / sfo1_mhz), overflowing axis step, and
    //    overflowing derived sw_hz must never emit Inf or 0.0.
    let mut j_off_spec = jeol_fid(true, false);
    j_off_spec.axis_type = 1;
    j_off_spec.axis_unit = PPM;
    j_off_spec.axis = (10.0, 0.0);
    j_off_spec.imag = None;
    j_off_spec.params.clear();
    j_off_spec.float("x_freq", HERTZ, 1e-94); // sfo1_mhz = 1e-100
    j_off_spec.float("x_sweep", HERTZ, 1000.0);
    j_off_spec.float("x_offset", HERTZ, 1e308); // v / sfo1_mhz = +inf
    let parsed_spec = JeolJdf1D::parse_bytes(&j_off_spec.build()).expect("spectrum parses");
    assert_eq!(parsed_spec.carrier_ppm, None, "overflowing Hz x_offset must not yield Some(Inf)");

    // FID with overflowing x_offset -> Err.
    let mut j_off_fid = jeol_fid(true, false);
    j_off_fid.params.clear();
    j_off_fid.float("x_freq", HERTZ, 1e-94);
    j_off_fid.float("x_sweep", HERTZ, 1000.0);
    j_off_fid.float("x_offset", HERTZ, 1e308);
    assert_rejected(JeolJdf1D::parse_bytes(&j_off_fid.build()), "x_offset");

    // FID without x_sweep whose data_axis_start/stop overflow step to +inf -> Err (not sw_hz = 0.0!).
    let mut j_step_ov = jeol_fid(true, false);
    j_step_ov.axis = (-1e308, 1e308);
    j_step_ov.params.clear();
    j_step_ov.float("x_freq", HERTZ, 400e6);
    j_step_ov.float("x_offset", PPM, 5.0);
    assert_rejected(JeolJdf1D::parse_bytes(&j_step_ov.build()), "non-finite data axis");

    // Processed PPM spectrum without x_sweep where step * sfo1_mhz * n overflows to +inf -> Err.
    let mut j_sw_ov = jeol_fid(true, false);
    j_sw_ov.axis_type = 1;
    j_sw_ov.axis_unit = PPM;
    j_sw_ov.axis = (1e10, 0.0);
    j_sw_ov.imag = None;
    j_sw_ov.params.clear();
    j_sw_ov.float("x_freq", HERTZ, 1e306); // sfo1_mhz = 1e300
    assert_rejected(JeolJdf1D::parse_bytes(&j_sw_ov.build()), "x_sweep");

    // 2. JEOL RED-02 P2-1: non-X 1D axis (Y axis, data_dimension_exist = 0x40, slot dim = 1).
    let mut y_jdf = jeol_fid(true, false);
    y_jdf.axis_type = 1;
    y_jdf.axis_unit = PPM;
    y_jdf.axis = (8.0, 2.0);
    y_jdf.offsets = (0, 3);
    y_jdf.real = vec![1.0, 2.0, 3.0, 4.0];
    y_jdf.imag = None;
    y_jdf.params.clear();
    y_jdf.float("y_freq", HERTZ, 100e6);
    y_jdf.float("y_sweep", HERTZ, 1000.0);
    y_jdf.text("y_domain", "Carbon13");
    let mut y_bytes = y_jdf.build();
    // Move header arrays from slot 0 (X) to slot 1 (Y).
    y_bytes[13] = 0x40; // Y axis bit
    y_bytes[24] = 0;
    y_bytes[25] = 1; // data_axis_type[1] = real
    y_bytes[32..34].copy_from_slice(&[0, 0]);
    y_bytes[34..36].copy_from_slice(&PPM); // data_axis_units[1]
    y_bytes[176..180].copy_from_slice(&1u32.to_be_bytes());
    y_bytes[180..184].copy_from_slice(&4u32.to_be_bytes()); // data_points[1]
    y_bytes[208..212].copy_from_slice(&0u32.to_be_bytes());
    y_bytes[212..216].copy_from_slice(&0u32.to_be_bytes()); // offset_start[1]
    y_bytes[240..244].copy_from_slice(&0u32.to_be_bytes());
    y_bytes[244..248].copy_from_slice(&3u32.to_be_bytes()); // offset_stop[1]
    y_bytes[272..280].copy_from_slice(&0.0f64.to_be_bytes());
    y_bytes[280..288].copy_from_slice(&8.0f64.to_be_bytes()); // axis_start[1]
    y_bytes[336..344].copy_from_slice(&0.0f64.to_be_bytes());
    y_bytes[344..352].copy_from_slice(&2.0f64.to_be_bytes()); // axis_stop[1]
    let y_parsed = JeolJdf1D::parse_bytes(&y_bytes).expect("1D Y-axis .jdf parses");
    assert_eq!(y_parsed.nucleus, "13C");
    assert_all_close(&y_parsed.ppm_axis, &[8.0, 6.0, 4.0, 2.0], 1e-12);

    // 3. Magritek RED-02 P1-4 & P2-4: BOM + leading spaces, overflowing lowestFrequency/sw_hz/axis.
    let bom_par = MagritekParams::parse("\u{feff}   b1Freq = 60.0\nbandwidth = 5\n")
        .expect("BOM + spaces key parses");
    assert_close(bom_par.b1_freq_mhz, 60.0, 0.0);

    let ov_low = MagritekParams::parse("b1Freq = 1e100\nbandwidth = 5\ncenterFreqPPM = 1e300\n")
        .expect("params parse");
    assert_eq!(ov_low.lowest_frequency_hz, None, "overflowing lowest_frequency_hz must be None");

    let d_mag = TempDir::new("mag_ov");
    d_mag.write("acqu.par", "b1Freq = 1e-100\nbandwidth = 5\nlowestFrequency = 1e300\n");
    let spec1 = d_mag.write("spectrum.1d", spinsolve_1d(500, [1, 1, 1, 1], &[42.0]));
    assert_rejected(Magritek1D::read(&spec1), "ppm axis is not finite");

    let d_mag2 = TempDir::new("mag_sw_ov");
    d_mag2.write("acqu.par", "b1Freq = 1e305\n");
    let spec2 = d_mag2.write(
        "spectrum.1d",
        spinsolve_complex(&[0.0, 1e10], &[Complex64::new(1.0, 0.0), Complex64::new(2.0, 0.0)]),
    );
    assert_rejected(Magritek1D::read(&spec2), "bandwidth or dwellTime");

    // 4. Varian 1D & 2D RED-02 P2-2 & P2-3: non-finite referencing, oversized procpar, S_FLOAT scale.
    let d_v1 = TempDir::new("v1_nonfinite_ref");
    d_v1.write("procpar", procpar_2d(4, 8, &[("reffrq", "1e-100"), ("rfl", "1e308")]));
    d_v1.write("fid", FLOAT_FID.build(&ramp_rows(8, 4)));
    assert_rejected(Varian1D::read(&d_v1.path), "non-finite");
    assert_rejected(Varian2D::read(&d_v1.path), "non-finite");

    let d_v2_f1 = TempDir::new("v2_nonfinite_f1");
    d_v2_f1.write(
        "procpar",
        procpar_2d(4, 8, &[("dfrq", "1e-100"), ("reffrq1", "1e-100"), ("rfl1", "1e308")]),
    );
    d_v2_f1.write("fid", FLOAT_FID.build(&ramp_rows(8, 4)));
    assert_rejected(Varian2D::read(&d_v2_f1.path), "non-finite");

    // Oversized procpar rejected prior to String conversion.
    let huge_procpar = vec![b' '; spectra_io::varian::MAX_PROCPAR_BYTES + 1];
    assert!(matches!(
        Varian2D::parse_bytes(&huge_procpar, &[]),
        Err(SpectraIoError::TooLarge { .. })
    ));

    // Overflowing f1coef in to_states() rejected.
    let ov_coef = procpar_2d(4, 8, &[("f1coef", "\"1e308 0 0 0 0 0 -1e308 0\"")]);
    let v_ov = Varian2D::parse_bytes(ov_coef.as_bytes(), &FLOAT_FID.build(&ramp_rows(8, 4)))
        .expect("parse");
    assert_rejected(v_ov.to_states(), "non-finite");

    // S_FLOAT with nonzero scale stays unscaled in BOTH Varian1D and Varian2D (parity on trace 0!).
    let d_scale = TempDir::new("v_float_scale_parity");
    let p_str = procpar_2d(4, 8, &[]);
    let f_bytes = VarianFid { scales: &[5, -3], ..FLOAT_FID }.build(&ramp_rows(8, 4));
    d_scale.write("procpar", &p_str);
    d_scale.write("fid", &f_bytes);
    let v1_s = Varian1D::read(&d_scale.path).expect("Varian1D f32 nonzero scale");
    let v2_s = Varian2D::read(&d_scale.path).expect("Varian2D f32 nonzero scale");
    assert_eq!(v2_s.row(0), Some(v1_s.fid.as_slice()));
}
