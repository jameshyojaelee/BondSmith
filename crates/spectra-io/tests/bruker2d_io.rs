//! Integration and adversarial tests for Bruker 2D (`ser`, `acqus`, `acqu2s`,
//! `pdata/<n>/{procs,proc2s,2rr,2ri,2ir,2ii}`) and NMRPipe 2D readers.

use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};

use spectra_io::bruker::{ByteOrder, SampleType};
use spectra_io::bruker2d::{
    Bruker2D, Experiment2DType, FnMode2D, MAX_2D_BYTES, MAX_2D_DIM, MAX_BRUKER_2D_BYTES,
    MAX_DIM_POINTS, Processed2DMatrix, Ser2D, classify_experiment_2d, is_2d_experiment_dir,
    classify_from_pulse_program, fn_mode_from_pulse_program, parse_nuslist,
};
use spectra_io::nmrpipe2d::{
    MAX_2D_BYTES as PIPE_MAX_2D_BYTES, MAX_2D_DIM as PIPE_MAX_2D_DIM, MAX_NMRPIPE_BYTES,
    NMRPIPE_HEADER_BYTES, NmrPipe2D,
};
use spectra_io::{Complex64, SpectraIoError};

static SCRATCH_SEQ: AtomicU64 = AtomicU64::new(0);

struct TempDir {
    path: PathBuf,
}

impl TempDir {
    fn new(tag: &str) -> Self {
        let id = SCRATCH_SEQ.fetch_add(1, Ordering::Relaxed);
        let path = std::env::temp_dir().join(format!(
            "bondsmith-bruker2d-test-{tag}-{}-{id}",
            std::process::id()
        ));
        let _ = std::fs::remove_dir_all(&path);
        std::fs::create_dir_all(&path).expect("create temp test dir");
        Self { path }
    }

    fn path(&self) -> &Path {
        &self.path
    }
}

impl Drop for TempDir {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.path);
    }
}

fn acqus_text(
    td: usize,
    dtypa: i64,
    bytorda: i64,
    nc: i32,
    pulprog: &str,
    nuc1: &str,
    extra: &str,
) -> String {
    format!(
        "##TITLE= Synthetic Bruker 2D\n\
         ##$TD= {td}\n\
         ##$DTYPA= {dtypa}\n\
         ##$BYTORDA= {bytorda}\n\
         ##$NC= {nc}\n\
         ##$SW= 12.0\n\
         ##$SW_h= 6001.56\n\
         ##$SFO1= 500.13235\n\
         ##$BF1= 500.13\n\
         ##$O1= 2350.0\n\
         ##$NUC1= <{nuc1}>\n\
         ##$PULPROG= <{pulprog}>\n\
         ##$SOLVENT= <CDCl3>\n\
         {extra}\
         ##END=\n"
    )
}

fn acqu2s_text(td: usize, fn_mode: i64, nuc1: &str, extra: &str) -> String {
    format!(
        "##TITLE= Synthetic Bruker 2D Indirect\n\
         ##$TD= {td}\n\
         ##$SW= 160.0\n\
         ##$SW_h= 20121.6\n\
         ##$SFO1= 125.76\n\
         ##$BF1= 125.757789\n\
         ##$O1= 9432.0\n\
         ##$NUC1= <{nuc1}>\n\
         ##$FnMODE= {fn_mode}\n\
         {extra}\
         ##END=\n"
    )
}

#[allow(clippy::too_many_arguments)]
fn procs_text(
    si: usize,
    xdim: Option<i64>,
    dtypp: i64,
    bytordp: i64,
    nc_proc: i32,
    sw_p: f64,
    sf: f64,
    offset: f64,
    axnuc: &str,
    extra: &str,
) -> String {
    let xdim_line = match xdim {
        Some(x) => format!("##$XDIM= {x}\n"),
        None => String::new(),
    };
    format!(
        "##TITLE= Synthetic Procs\n\
         ##$SI= {si}\n\
         {xdim_line}\
         ##$DTYPP= {dtypp}\n\
         ##$BYTORDP= {bytordp}\n\
         ##$NC_proc= {nc_proc}\n\
         ##$SW_p= {sw_p}\n\
         ##$SF= {sf}\n\
         ##$OFFSET= {offset}\n\
         ##$AXNUC= <{axnuc}>\n\
         {extra}\
         ##END=\n"
    )
}

fn encode_sample(v: f64, ty: SampleType, order: ByteOrder, out: &mut Vec<u8>) {
    match (ty, order) {
        (SampleType::I32, ByteOrder::Little) => {
            #[allow(clippy::cast_possible_truncation)]
            out.extend_from_slice(&(v as i32).to_le_bytes());
        }
        (SampleType::I32, ByteOrder::Big) => {
            #[allow(clippy::cast_possible_truncation)]
            out.extend_from_slice(&(v as i32).to_be_bytes());
        }
        (SampleType::F32, ByteOrder::Little) => {
            #[allow(clippy::cast_possible_truncation)]
            out.extend_from_slice(&(v as f32).to_le_bytes());
        }
        (SampleType::F32, ByteOrder::Big) => {
            #[allow(clippy::cast_possible_truncation)]
            out.extend_from_slice(&(v as f32).to_be_bytes());
        }
        (SampleType::F64, ByteOrder::Little) => out.extend_from_slice(&v.to_le_bytes()),
        (SampleType::F64, ByteOrder::Big) => out.extend_from_slice(&v.to_be_bytes()),
    }
}

/// Build a 1024-byte-aligned Bruker `ser` buffer from row-major complex FIDs.
fn encode_ser(
    rows: &[Vec<Complex64>],
    ty: SampleType,
    order: ByteOrder,
    pad_last_row: bool,
) -> Vec<u8> {
    let cols = rows.first().map_or(0, Vec::len);
    let row_bytes = cols * 2 * ty.width();
    let stride = row_bytes.next_multiple_of(1024);
    let mut out = Vec::with_capacity(rows.len() * stride);
    for (idx, row) in rows.iter().enumerate() {
        assert_eq!(row.len(), cols);
        let start = out.len();
        for z in row {
            encode_sample(z.re, ty, order, &mut out);
            encode_sample(z.im, ty, order, &mut out);
        }
        let written = out.len() - start;
        assert_eq!(written, row_bytes);
        if pad_last_row || idx + 1 < rows.len() {
            // Fill padding with non-zero sentinel bytes to verify padding is skipped, not decoded.
            out.resize(start + stride, 0xAA);
        }
    }
    out
}

/// Encode a row-major `(rows_f1 x cols_f2)` matrix into Bruker submatrix tile order
/// (`tile_rows = XDIM_F1`, `tile_cols = XDIM_F2`).
fn encode_bruker_submatrix(
    matrix: &[f64],
    rows_f1: usize,
    cols_f2: usize,
    xdim_f1: usize,
    xdim_f2: usize,
    ty: SampleType,
    order: ByteOrder,
) -> Vec<u8> {
    assert_eq!(matrix.len(), rows_f1 * cols_f2);
    assert!(rows_f1.is_multiple_of(xdim_f1));
    assert!(cols_f2.is_multiple_of(xdim_f2));
    let mut out = Vec::with_capacity(rows_f1 * cols_f2 * ty.width());
    for tile_top in (0..rows_f1).step_by(xdim_f1) {
        for tile_left in (0..cols_f2).step_by(xdim_f2) {
            for r in tile_top..tile_top + xdim_f1 {
                for c in tile_left..tile_left + xdim_f2 {
                    encode_sample(matrix[r * cols_f2 + c], ty, order, &mut out);
                }
            }
        }
    }
    out
}

/// Raw NMRPipe 512-float (2048-byte) header builder using `fdatap.h` word indices directly.
struct RawPipeBuilder {
    words: [u8; NMRPIPE_HEADER_BYTES],
    order: ByteOrder,
}

impl RawPipeBuilder {
    fn new(order: ByteOrder) -> Self {
        let mut b = Self { words: [0u8; NMRPIPE_HEADER_BYTES], order };
        b.set_f32(0, 0.0); // FDMAGIC
        b.set_f32(1, 4_008_636_160.0); // FDFLTFORMAT (0xeeeeeeee)
        b.set_f32(2, 2.345); // FDFLTORDER
        b.set_f32(9, 2.0); // FDDIMCOUNT
        b.set_label(16, "1H"); // FDF2LABEL
        b.set_label(18, "13C"); // FDF1LABEL
        b.set_f32(24, 2.0); // FDDIMORDER1 (F2 along vectors)
        b.set_f32(55, 1.0); // FDF1QUADFLAG (real)
        b.set_f32(56, 1.0); // FDF2QUADFLAG (real)
        b.set_f32(100, 6000.0); // FDF2SW
        b.set_f32(101, 500.0); // FDF2ORIG
        b.set_f32(106, 1.0); // FDQUADFLAG (all real)
        b.set_f32(119, 500.0); // FDF2OBS
        b.set_f32(218, 125.0); // FDF1OBS
        b.set_f32(220, 1.0); // FDF2FTFLAG (freq)
        b.set_f32(221, 0.0); // FDTRANSPOSED
        b.set_f32(222, 1.0); // FDF1FTFLAG (freq)
        b.set_f32(229, 20_000.0); // FDF1SW
        b.set_f32(249, 1250.0); // FDF1ORIG
        b
    }

    fn set_f32(&mut self, word_idx: usize, val: f32) {
        let bytes = match self.order {
            ByteOrder::Little => val.to_le_bytes(),
            ByteOrder::Big => val.to_be_bytes(),
        };
        self.words[word_idx * 4..word_idx * 4 + 4].copy_from_slice(&bytes);
    }

    fn set_raw_word(&mut self, word_idx: usize, raw: [u8; 4]) {
        self.words[word_idx * 4..word_idx * 4 + 4].copy_from_slice(&raw);
    }

    fn set_label(&mut self, word_idx: usize, label: &str) {
        self.words[word_idx * 4..word_idx * 4 + 8].fill(0);
        let bytes = label.as_bytes();
        let n = bytes.len().min(8);
        self.words[word_idx * 4..word_idx * 4 + n].copy_from_slice(&bytes[..n]);
    }

    fn build(&self, body_floats: &[f32]) -> Vec<u8> {
        let mut out = Vec::with_capacity(NMRPIPE_HEADER_BYTES + body_floats.len() * 4);
        out.extend_from_slice(&self.words);
        for &f in body_floats {
            let bytes = match self.order {
                ByteOrder::Little => f.to_le_bytes(),
                ByteOrder::Big => f.to_be_bytes(),
            };
            out.extend_from_slice(&bytes);
        }
        out
    }
}

// ============================================================================
// 1. Constants & Bruker 2D raw `ser` tests
// ============================================================================

#[test]
fn resource_limit_constants_match_spec() {
    assert_eq!(MAX_2D_BYTES, 256 * 1024 * 1024);
    assert_eq!(MAX_BRUKER_2D_BYTES, 256 * 1024 * 1024);
    assert_eq!(MAX_2D_DIM, 16_384);
    assert_eq!(MAX_DIM_POINTS, 16_384);
    assert_eq!(PIPE_MAX_2D_BYTES, 256 * 1024 * 1024);
    assert_eq!(MAX_NMRPIPE_BYTES, 256 * 1024 * 1024);
    assert_eq!(PIPE_MAX_2D_DIM, 16_384);
}

#[test]
fn bruker_2d_ser_states_tppi_le_i32_with_1024_byte_row_padding() {
    let td_f2 = 16usize; // 8 complex points -> 64 bytes/row, padded to 1024 bytes!
    let td_f1 = 6usize; // 3 States-TPPI pairs
    let cols = td_f2 / 2;
    let rows: Vec<Vec<Complex64>> = (0..td_f1)
        .map(|r| {
            (0..cols)
                .map(|c| {
                    let sign = if (r / 2) % 2 == 1 { -1.0 } else { 1.0 };
                    Complex64::new(sign * ((r * 100 + c) as f64), -((r * 10 + c + 1) as f64))
                })
                .collect()
        })
        .collect();

    let dir = TempDir::new("ser-states-tppi-le-i32");
    std::fs::write(
        dir.path().join("acqus"),
        acqus_text(td_f2, 0, 0, -2, "hsqcedetgpsisp2.3", "1H", ""),
    )
    .unwrap();
    std::fs::write(dir.path().join("acqu2s"), acqu2s_text(td_f1, 5, "13C", "")).unwrap();
    std::fs::write(
        dir.path().join("ser"),
        encode_ser(&rows, SampleType::I32, ByteOrder::Little, true),
    )
    .unwrap();

    assert!(is_2d_experiment_dir(dir.path()));
    let exp = Bruker2D::read(dir.path()).expect("read States-TPPI LE i32 ser");
    assert_eq!(exp.fn_mode, FnMode2D::StatesTppi);
    assert!(exp.fn_mode.uses_row_pairs());
    assert_eq!(exp.experiment_type, Experiment2DType::MultiplicityEditedHSQC);
    assert_eq!(exp.ser_scale(), 0.25); // 2^-2
    assert!(exp.warnings.is_empty(), "unexpected warnings: {:?}", exp.warnings);

    let ser = exp.ser.as_ref().expect("ser present");
    assert_eq!(ser.rows_f1, td_f1);
    assert_eq!(ser.cols_f2, cols);
    assert_eq!(ser.declared_rows_f1, td_f1);
    assert!(!ser.is_partial());
    for (r, expected_row) in rows.iter().enumerate() {
        assert_eq!(ser.row(r).expect("row in range"), expected_row.as_slice());
    }
    assert!(ser.row(td_f1).is_none());
}

#[test]
fn bruker_2d_ser_echo_antiecho_be_f64() {
    let td_f2 = 20usize; // 10 complex f64 points -> 160 bytes/row, padded to 1024 bytes
    let td_f1 = 8usize;
    let cols = td_f2 / 2;
    let rows: Vec<Vec<Complex64>> = (0..td_f1)
        .map(|r| {
            (0..cols)
                .map(|c| Complex64::new(r as f64 + 0.125 * c as f64, -(r as f64) * 2.5 + 0.5))
                .collect()
        })
        .collect();

    let dir = TempDir::new("ser-ea-be-f64");
    std::fs::write(
        dir.path().join("acqus"),
        acqus_text(td_f2, 2, 1, 5, "hsqcetgpsisp2.2", "1H", ""),
    )
    .unwrap();
    std::fs::write(dir.path().join("acqu2s"), acqu2s_text(td_f1, 6, "13C", "")).unwrap();
    std::fs::write(
        dir.path().join("ser"),
        encode_ser(&rows, SampleType::F64, ByteOrder::Big, true),
    )
    .unwrap();

    let exp = Bruker2D::read(dir.path()).expect("read Echo-AntiEcho BE f64 ser");
    assert_eq!(exp.fn_mode, FnMode2D::EchoAntiecho);
    assert!(exp.fn_mode.uses_row_pairs());
    assert_eq!(exp.experiment_type, Experiment2DType::HSQC);
    // DTYPA=2 (f64) is never scaled by 2^NC.
    assert_eq!(exp.ser_scale(), 1.0);
    assert_eq!(exp.acqus.dtypa, SampleType::F64);
    assert_eq!(exp.acqus.bytorda, ByteOrder::Big);

    let ser = exp.ser.as_ref().expect("ser present");
    assert_eq!(ser.rows_f1, td_f1);
    assert_eq!(ser.cols_f2, cols);
    for (r, expected_row) in rows.iter().enumerate() {
        assert_eq!(ser.row(r).unwrap(), expected_row.as_slice());
    }
}

#[test]
fn bruker_2d_ser_qf_be_i32_multiblock_stride_and_f32() {
    // TD_F2 = 300 real i32 samples = 1200 bytes -> stride = 2048 bytes (2 blocks per row).
    let td_f2 = 300usize;
    let td_f1 = 5usize; // Odd F1 row count is valid for QF (non-paired).
    let cols = td_f2 / 2;
    let rows: Vec<Vec<Complex64>> = (0..td_f1)
        .map(|r| {
            (0..cols)
                .map(|c| Complex64::new((r * 1000 + c) as f64, -((c * 3 + r) as f64)))
                .collect()
        })
        .collect();

    let dir = TempDir::new("ser-qf-be-i32");
    std::fs::write(
        dir.path().join("acqus"),
        acqus_text(td_f2, 0, 1, 3, "cosygpqf", "1H", ""),
    )
    .unwrap();
    std::fs::write(dir.path().join("acqu2s"), acqu2s_text(td_f1, 1, "1H", "")).unwrap();
    // Leave final row unpadded to verify unpadded final row still counts when complete.
    std::fs::write(
        dir.path().join("ser"),
        encode_ser(&rows, SampleType::I32, ByteOrder::Big, false),
    )
    .unwrap();

    let exp = Bruker2D::read(dir.path()).expect("read QF BE i32 ser");
    assert_eq!(exp.fn_mode, FnMode2D::QF);
    assert!(!exp.fn_mode.uses_row_pairs());
    assert_eq!(exp.experiment_type, Experiment2DType::COSY);
    assert_eq!(exp.ser_scale(), 8.0); // 2^3
    let ser = exp.ser.as_ref().unwrap();
    assert_eq!(ser.rows_f1, td_f1);
    assert_eq!(ser.cols_f2, cols);
    for (r, expected_row) in rows.iter().enumerate() {
        assert_eq!(ser.row(r).unwrap(), expected_row.as_slice());
    }

    // Also verify DTYPA=1 (f32) LE and BE.
    for (bytorda, order) in [(0, ByteOrder::Little), (1, ByteOrder::Big)] {
        let d_f32 = TempDir::new(&format!("ser-f32-{bytorda}"));
        let small_rows = vec![
            vec![Complex64::new(1.25, -2.5), Complex64::new(3.75, 0.5)],
            vec![Complex64::new(-4.0, 6.25), Complex64::new(0.0, -1.5)],
        ];
        std::fs::write(
            d_f32.path().join("acqus"),
            acqus_text(4, 1, bytorda, 4, "noesygpph", "1H", ""),
        )
        .unwrap();
        std::fs::write(d_f32.path().join("acqu2s"), acqu2s_text(2, 3, "1H", "")).unwrap();
        std::fs::write(
            d_f32.path().join("ser"),
            encode_ser(&small_rows, SampleType::F32, order, true),
        )
        .unwrap();
        let e = Bruker2D::read(d_f32.path()).expect("read f32 ser");
        assert_eq!(e.fn_mode, FnMode2D::TPPI);
        assert_eq!(e.ser_scale(), 1.0);
        let s = e.ser.as_ref().unwrap();
        assert_eq!(s.row(0).unwrap(), small_rows[0].as_slice());
        assert_eq!(s.row(1).unwrap(), small_rows[1].as_slice());
    }
}

#[test]
fn bruker_2d_fnmode_mc2_fallback_and_partial_acquisition() {
    assert_eq!(FnMode2D::from_code(0), FnMode2D::Undefined);
    assert_eq!(FnMode2D::from_code(1), FnMode2D::QF);
    assert_eq!(FnMode2D::from_code(2), FnMode2D::QSEQ);
    assert_eq!(FnMode2D::from_code(3), FnMode2D::TPPI);
    assert_eq!(FnMode2D::from_code(4), FnMode2D::States);
    assert_eq!(FnMode2D::from_code(5), FnMode2D::StatesTppi);
    assert_eq!(FnMode2D::from_code(6), FnMode2D::EchoAntiecho);
    assert_eq!(FnMode2D::from_code(99), FnMode2D::Undefined);
    assert_eq!(FnMode2D::from_mc2_code(0), FnMode2D::QF);
    assert_eq!(FnMode2D::from_mc2_code(3), FnMode2D::States);
    assert_eq!(FnMode2D::from_mc2_code(4), FnMode2D::StatesTppi);
    assert_eq!(FnMode2D::from_mc2_code(5), FnMode2D::EchoAntiecho);

    // FnMODE=0 in acqu2s + MC2=4 (States-TPPI) in pdata/1/proc2s, with 5 of 8 rows on disk:
    // the 5th unpaired row is dropped -> 4 rows loaded, is_partial() == true, warning recorded.
    let dir = TempDir::new("mc2-fallback-partial");
    let rows: Vec<Vec<Complex64>> = (0..5)
        .map(|r| vec![Complex64::new(r as f64, 1.0), Complex64::new(2.0, -(r as f64))])
        .collect();
    std::fs::write(
        dir.path().join("acqus"),
        acqus_text(4, 0, 0, 0, "noesygpphpp", "1H", ""),
    )
    .unwrap();
    std::fs::write(dir.path().join("acqu2s"), acqu2s_text(8, 0, "1H", "")).unwrap();
    std::fs::write(
        dir.path().join("ser"),
        encode_ser(&rows, SampleType::I32, ByteOrder::Little, true),
    )
    .unwrap();
    let pdata = dir.path().join("pdata/1");
    std::fs::create_dir_all(&pdata).unwrap();
    std::fs::write(
        pdata.join("procs"),
        procs_text(8, Some(4), 0, 0, 0, 6000.0, 500.0, 10.0, "1H", ""),
    )
    .unwrap();
    std::fs::write(
        pdata.join("proc2s"),
        procs_text(8, Some(4), 0, 0, 0, 6000.0, 500.0, 10.0, "1H", "##$MC2= 4\n"),
    )
    .unwrap();

    let exp = Bruker2D::read(dir.path()).expect("partial ser with MC2 fallback");
    assert_eq!(exp.acqu2s.fn_mode, FnMode2D::Undefined);
    assert_eq!(exp.fn_mode, FnMode2D::StatesTppi);
    let ser = exp.ser.as_ref().unwrap();
    assert_eq!(ser.rows_f1, 4);
    assert_eq!(ser.declared_rows_f1, 8);
    assert!(ser.is_partial());
    assert!(exp.warnings.iter().any(|w| w.contains("Partial 2D acquisition")));

    // Single-row unpadded ser (QF) must succeed cleanly.
    let d1 = TempDir::new("single-row-unpadded");
    let one_row = vec![vec![Complex64::new(42.0, -7.0), Complex64::new(3.0, 9.0)]];
    std::fs::write(
        d1.path().join("acqus"),
        acqus_text(4, 0, 0, 0, "cosygpqf", "1H", ""),
    )
    .unwrap();
    std::fs::write(d1.path().join("acqu2s"), acqu2s_text(1, 1, "1H", "")).unwrap();
    std::fs::write(
        d1.path().join("ser"),
        encode_ser(&one_row, SampleType::I32, ByteOrder::Little, false),
    )
    .unwrap();
    let e1 = Bruker2D::read(d1.path()).expect("single-row unpadded ser reads");
    assert_eq!(e1.ser.as_ref().unwrap().row(0).unwrap(), one_row[0].as_slice());
}

// ============================================================================
// 2. Synthetic Bruker `2rr` / `2ri` / `2ir` / `2ii` submatrix tiling tests
// ============================================================================

#[test]
fn bruker_2d_2rr_submatrix_untiling_recovers_exact_f1_f2_coordinates() {
    // Asymmetric matrix (6 x 12) tiled into 3 x 4 = 12 submatrices of size (XDIM_F1=2, XDIM_F2=3).
    // Every (f1, f2) encodes a unique integer `(f1 + 1) * 1000 + (f2 + 1)` so any row/col swap,
    // tile transposition, or stride bug immediately fails!
    let rows_f1 = 6usize;
    let cols_f2 = 12usize;
    let xdim_f1 = 2usize;
    let xdim_f2 = 3usize;
    let nc_proc = -3i32; // scale = 2^-3 = 0.125
    let scale = 2.0_f64.powi(nc_proc);

    let mut expected_unscaled = vec![0.0; rows_f1 * cols_f2];
    for r in 0..rows_f1 {
        for c in 0..cols_f2 {
            // Signed values to also test negative intensities (multiplicity-edited CH2 cross-peaks).
            let sign = if (r + c) % 3 == 0 { -1.0 } else { 1.0 };
            expected_unscaled[r * cols_f2 + c] = sign * (((r + 1) * 1000 + (c + 1)) as f64);
        }
    }

    for (bytordp, order, dtypp, ty) in [
        (0, ByteOrder::Little, 0, SampleType::I32),
        (1, ByteOrder::Big, 0, SampleType::I32),
        (1, ByteOrder::Big, 2, SampleType::F64),
    ] {
        let dir = TempDir::new(&format!("2rr-tiled-{bytordp}-{dtypp}"));
        std::fs::write(
            dir.path().join("acqus"),
            acqus_text(32, 0, 0, 0, "hsqcedetgpsisp2.3", "1H", ""),
        )
        .unwrap();
        std::fs::write(dir.path().join("acqu2s"), acqu2s_text(16, 6, "13C", "")).unwrap();
        let pdata = dir.path().join("pdata/1");
        std::fs::create_dir_all(&pdata).unwrap();
        std::fs::write(
            pdata.join("procs"),
            procs_text(
                cols_f2,
                Some(xdim_f2 as i64),
                dtypp,
                bytordp,
                nc_proc,
                6000.0,
                500.0,
                10.0,
                "1H",
                "",
            ),
        )
        .unwrap();
        std::fs::write(
            pdata.join("proc2s"),
            procs_text(
                rows_f1,
                Some(xdim_f1 as i64),
                dtypp,
                bytordp,
                nc_proc,
                20_000.0,
                125.0,
                150.0,
                "13C",
                "",
            ),
        )
        .unwrap();
        let tiled = encode_bruker_submatrix(
            &expected_unscaled,
            rows_f1,
            cols_f2,
            xdim_f1,
            xdim_f2,
            ty,
            order,
        );
        std::fs::write(pdata.join("2rr"), tiled).unwrap();

        assert!(is_2d_experiment_dir(dir.path()));
        let exp = Bruker2D::read(dir.path()).expect("read processed-only tiled 2rr");
        assert!(exp.ser.is_none());
        assert_eq!(exp.procno, Some(1));
        assert!(exp.warnings.is_empty(), "warnings: {:?}", exp.warnings);

        let mat = exp.processed.as_ref().expect("processed matrix");
        assert_eq!(mat.rows_f1, rows_f1);
        assert_eq!(mat.cols_f2, cols_f2);
        assert_eq!(mat.f2_nucleus, "1H");
        assert_eq!(mat.f1_nucleus, "13C");
        assert!(mat.is_phase_edited);

        // Verify exact coordinate-by-coordinate untiling and 2^NC_proc scaling.
        for r in 0..rows_f1 {
            for c in 0..cols_f2 {
                let got = mat.get(r, c).expect("in bounds");
                let want = expected_unscaled[r * cols_f2 + c] * scale;
                assert!(
                    (got - want).abs() <= 1e-12,
                    "mismatch at (f1={r}, f2={c}): got {got}, want {want}"
                );
            }
        }
        assert!(mat.get(rows_f1, 0).is_none());
        assert!(mat.get(0, cols_f2).is_none());

        // Verify ppm axes: OFFSET - (k / SI) * (SW_p / SF), monotonically decreasing.
        assert_eq!(mat.f2_ppm_axis.len(), cols_f2);
        assert_eq!(mat.f1_ppm_axis.len(), rows_f1);
        assert!((mat.f2_ppm_axis[0] - 10.0).abs() < 1e-12);
        assert!((mat.f2_ppm_axis[cols_f2 - 1] - (10.0 - 11.0 / 12.0 * 12.0)).abs() < 1e-12);
        assert!((mat.f1_ppm_axis[0] - 150.0).abs() < 1e-12);
        assert!((mat.f1_ppm_axis[rows_f1 - 1] - (150.0 - 5.0 / 6.0 * 160.0)).abs() < 1e-12);
        assert!(mat.f2_ppm_axis.windows(2).all(|w| w[0] > w[1]));
        assert!(mat.f1_ppm_axis.windows(2).all(|w| w[0] > w[1]));
    }
}

#[test]
fn bruker_2d_full_quadrature_planes_2rr_2ri_2ir_2ii_and_procno_fallback() {
    let rows_f1 = 8usize;
    let cols_f2 = 12usize;
    let xdim_f1 = 4usize;
    let xdim_f2 = 4usize;
    let nc_proc = 2i32; // scale = 4.0

    let plane = |tag: usize| -> Vec<f64> {
        (0..rows_f1)
            .flat_map(|r| (0..cols_f2).map(move |c| (tag * 10_000 + r * 100 + c) as f64))
            .collect()
    };
    let rr = plane(1);
    let ri = plane(2);
    let ir = plane(3);
    let ii = plane(4);

    let dir = TempDir::new("quad-planes-procno-fallback");
    // Use uppercase filenames to exercise case-insensitive lookup too.
    std::fs::write(
        dir.path().join("ACQUS"),
        acqus_text(16, 0, 0, 0, "hmbcgplpndqf", "1H", ""),
    )
    .unwrap();
    std::fs::write(dir.path().join("ACQU2S"), acqu2s_text(8, 1, "13C", "")).unwrap();

    // Place processed data under PDATA/2 (no pdata/1) to verify fallback to lowest numeric procno.
    let pdata = dir.path().join("PDATA/2");
    std::fs::create_dir_all(&pdata).unwrap();
    // AXNUC=<off> tests fallback to acqus/acqu2s NUC1.
    std::fs::write(
        pdata.join("PROCS"),
        procs_text(cols_f2, Some(xdim_f2 as i64), 0, 0, nc_proc, 6000.0, 500.0, 11.0, "off", ""),
    )
    .unwrap();
    std::fs::write(
        pdata.join("PROC2S"),
        procs_text(rows_f1, Some(xdim_f1 as i64), 0, 0, nc_proc, 25_000.0, 125.0, 200.0, "", ""),
    )
    .unwrap();
    for (fname, data) in [("2RR", &rr), ("2RI", &ri), ("2IR", &ir), ("2II", &ii)] {
        std::fs::write(
            pdata.join(fname),
            encode_bruker_submatrix(
                data,
                rows_f1,
                cols_f2,
                xdim_f1,
                xdim_f2,
                SampleType::I32,
                ByteOrder::Little,
            ),
        )
        .unwrap();
    }

    let exp = Bruker2D::read(dir.path()).expect("read full quadrature pdata/2");
    assert_eq!(exp.procno, Some(2));
    assert_eq!(exp.experiment_type, Experiment2DType::HMBC);
    assert!(exp.has_full_quadrature());
    let mat = exp.processed.as_ref().unwrap();
    assert_eq!(mat.f2_nucleus, "1H");
    assert_eq!(mat.f1_nucleus, "13C");
    assert!(!mat.is_phase_edited);

    let scale = 4.0;
    let check_plane = |got: &[f64], raw: &[f64], label: &str| {
        assert_eq!(got.len(), raw.len(), "{label} len");
        for (i, (&g, &w)) in got.iter().zip(raw).enumerate() {
            assert!((g - w * scale).abs() <= 1e-12, "{label}[{i}]: {g} vs {}", w * scale);
        }
    };
    check_plane(&mat.data, &rr, "2rr");
    check_plane(exp.processed_2ri.as_deref().unwrap(), &ri, "2ri");
    check_plane(exp.processed_2ir.as_deref().unwrap(), &ir, "2ir");
    check_plane(exp.processed_2ii.as_deref().unwrap(), &ii, "2ii");
}

#[test]
fn bruker_2d_untiled_2rr_xdim_zero_or_absent_has_no_warnings() {
    let rows_f1 = 4usize;
    let cols_f2 = 6usize;
    let raw: Vec<f64> = (0..rows_f1 * cols_f2).map(|i| (i as f64) * 1.5 - 5.0).collect();

    for xdim in [None, Some(0)] {
        let dir = TempDir::new(&format!("untiled-{xdim:?}"));
        std::fs::write(
            dir.path().join("acqus"),
            acqus_text(8, 0, 0, 0, "cosygpqf", "1H", ""),
        )
        .unwrap();
        std::fs::write(dir.path().join("acqu2s"), acqu2s_text(4, 1, "1H", "")).unwrap();
        let pdata = dir.path().join("pdata/1");
        std::fs::create_dir_all(&pdata).unwrap();
        std::fs::write(
            pdata.join("procs"),
            procs_text(cols_f2, xdim, 2, 0, 0, 5000.0, 500.0, 10.0, "1H", ""),
        )
        .unwrap();
        std::fs::write(
            pdata.join("proc2s"),
            procs_text(rows_f1, xdim, 2, 0, 0, 5000.0, 500.0, 10.0, "1H", ""),
        )
        .unwrap();
        let bytes = encode_bruker_submatrix(
            &raw,
            rows_f1,
            cols_f2,
            rows_f1,
            cols_f2,
            SampleType::F64,
            ByteOrder::Little,
        );
        std::fs::write(pdata.join("2rr"), bytes).unwrap();

        let exp = Bruker2D::read(dir.path()).expect("untiled 2rr reads");
        assert!(exp.warnings.is_empty(), "warnings for xdim={xdim:?}: {:?}", exp.warnings);
        assert_eq!(exp.processed.as_ref().unwrap().data, raw);
    }
}

// ============================================================================
// 3. Experiment classification tests
// ============================================================================

#[test]
fn experiment_classification_covers_all_2d_families() {
    let cases = [
        // HSQC (non-edited)
        ("hsqcetgpsi", "1H", "13C", Experiment2DType::HSQC, false),
        ("hsqcetgpsisp2.2", "1H", "13C", Experiment2DType::HSQC, false),
        ("hsqcgpph", "1H", "15N", Experiment2DType::HSQC, false),
        ("hmqcgpqf", "1H", "13C", Experiment2DType::HSQC, false),
        // Multiplicity-edited HSQC
        ("hsqcedetgpsisp2.3", "1H", "13C", Experiment2DType::MultiplicityEditedHSQC, true),
        ("hsqcdiedetgpsisp.1", "1H", "13C", Experiment2DType::MultiplicityEditedHSQC, true),
        ("hsqcedgp", "1H", "13C", Experiment2DType::MultiplicityEditedHSQC, true),
        ("HSQC_EDITED", "1H", "13C", Experiment2DType::MultiplicityEditedHSQC, true),
        ("mehsqc", "1H", "13C", Experiment2DType::MultiplicityEditedHSQC, true),
        // HMBC
        ("hmbcgplpndqf", "1H", "13C", Experiment2DType::HMBC, false),
        ("hmbcetgpl3nd", "1H", "13C", Experiment2DType::HMBC, false),
        ("cigar2j3jgp", "1H", "13C", Experiment2DType::HMBC, false),
        // COSY
        ("cosygpqf", "1H", "1H", Experiment2DType::COSY, false),
        ("cosydfgpph19", "1H", "1H", Experiment2DType::COSY, false),
        ("cosy45", "1H", "1H", Experiment2DType::COSY, false),
        // NOESY & ROESY
        ("noesygpphpp", "1H", "1H", Experiment2DType::NOESY, false),
        ("noesyph", "1H", "1H", Experiment2DType::NOESY, false),
        ("roesygpph19", "1H", "1H", Experiment2DType::ROESY, false),
        ("roesyph.2", "1H", "1H", Experiment2DType::ROESY, false),
        // TOCSY
        ("dipsi2gpphzs", "1H", "1H", Experiment2DType::TOCSY, false),
        ("mlevgpph19", "1H", "1H", Experiment2DType::TOCSY, false),
        ("tocsyph", "1H", "1H", Experiment2DType::TOCSY, false),
        // DOSY
        ("ledbpgp2s", "1H", "off", Experiment2DType::DOSY, false),
        ("stebpgp1s", "1H", "off", Experiment2DType::DOSY, false),
        ("dstebpgp3s", "1H", "off", Experiment2DType::DOSY, false),
        ("dosy_led", "1H", "off", Experiment2DType::DOSY, false),
        // Pseudo2D
        ("t1ir", "1H", "off", Experiment2DType::Pseudo2D, false),
        ("t2cpmg", "1H", "off", Experiment2DType::Pseudo2D, false),
        ("zg2d", "1H", "off", Experiment2DType::Pseudo2D, false),
        ("zg30", "1H", "off", Experiment2DType::Pseudo2D, false),
        // Unknown2D
        ("custom_seq_v1", "1H", "13C", Experiment2DType::Unknown2D, false),
        ("", "1H", "13C", Experiment2DType::Unknown2D, false),
    ];

    for (pulprog, f2, f1, want, edited) in cases {
        let got = classify_experiment_2d(pulprog, f2, f1);
        assert_eq!(got, want, "pulprog={pulprog:?}, f2={f2:?}, f1={f1:?}");
        assert_eq!(got.is_multiplicity_edited(), edited, "edited for {pulprog:?}");
    }

    assert_eq!(Experiment2DType::from_pulprog("hsqcedetgpsisp2.3"), Experiment2DType::MultiplicityEditedHSQC);
    assert!(Experiment2DType::HSQC.is_heteronuclear());
    assert!(Experiment2DType::HMBC.is_heteronuclear());
    assert!(Experiment2DType::COSY.is_homonuclear());
    assert!(Experiment2DType::TOCSY.is_homonuclear());
    assert!(!Experiment2DType::DOSY.is_homonuclear());
    assert!(!Experiment2DType::DOSY.is_heteronuclear());

    // End-to-end Bruker2D::read EXP fallback when PULPROG is generic.
    let dir = TempDir::new("classify-exp-fallback");
    std::fs::write(
        dir.path().join("acqus"),
        acqus_text(4, 0, 0, 0, "custom_seq", "1H", "##$EXP= <DOSY_LED>\n"),
    )
    .unwrap();
    std::fs::write(dir.path().join("acqu2s"), acqu2s_text(2, 1, "off", "")).unwrap();
    std::fs::write(
        dir.path().join("ser"),
        encode_ser(
            &[
                vec![Complex64::new(1.0, 0.0), Complex64::new(2.0, 0.0)],
                vec![Complex64::new(3.0, 0.0), Complex64::new(4.0, 0.0)],
            ],
            SampleType::I32,
            ByteOrder::Little,
            true,
        ),
    )
    .unwrap();
    let exp = Bruker2D::read(dir.path()).expect("EXP fallback reads");
    assert_eq!(exp.experiment_type, Experiment2DType::DOSY);
}

// ============================================================================
// 4. NMRPipe 2D header + matrix round-trip tests (LE and BE)
// ============================================================================

#[test]
fn nmrpipe_2d_real_le_and_be_round_trip_and_ppm_axes() {
    let rows_f1 = 4usize;
    let cols_f2 = 6usize;
    let body: Vec<f32> = (0..rows_f1 * cols_f2)
        .map(|i| (i as f32) * 2.5 - 10.0)
        .collect();

    for order in [ByteOrder::Little, ByteOrder::Big] {
        let mut builder = RawPipeBuilder::new(order);
        builder.set_f32(99, cols_f2 as f32); // FDSIZE
        builder.set_f32(219, rows_f1 as f32); // FDSPECNUM
        let raw_bytes = builder.build(&body);

        let parsed = NmrPipe2D::from_bytes(&raw_bytes).expect("parse raw NMRPipe");
        assert_eq!(parsed.header.byte_order, order);
        assert!(!parsed.header.transposed);
        assert!(parsed.is_frequency_domain());
        assert!(parsed.imag.is_none());
        assert_eq!(parsed.matrix.rows_f1, rows_f1);
        assert_eq!(parsed.matrix.cols_f2, cols_f2);
        assert_eq!(parsed.matrix.f2_nucleus, "1H");
        assert_eq!(parsed.matrix.f1_nucleus, "13C");

        for (i, &want) in body.iter().enumerate() {
            assert_eq!(parsed.matrix.data[i], f64::from(want));
        }

        // Verify NMRPipe ppm axis formula: (ORIG + SW * (N - 1 - k) / N) / OBS.
        // F2: ORIG=500, SW=6000, OBS=500, N=6 -> last=1.0 ppm, first=(500 + 5000)/500=11.0 ppm.
        assert!((parsed.matrix.f2_ppm_axis[0] - 11.0).abs() < 1e-12);
        assert!((parsed.matrix.f2_ppm_axis[cols_f2 - 1] - 1.0).abs() < 1e-12);
        // F1: ORIG=1250, SW=20000, OBS=125, N=4 -> last=10.0 ppm, first=(1250 + 15000)/125=130.0 ppm.
        assert!((parsed.matrix.f1_ppm_axis[0] - 130.0).abs() < 1e-12);
        assert!((parsed.matrix.f1_ppm_axis[rows_f1 - 1] - 10.0).abs() < 1e-12);

        // Full to_bytes() -> disk -> NmrPipe2D::read() round-trip.
        let encoded = parsed.to_bytes().expect("to_bytes");
        let dir = TempDir::new(&format!("pipe-rt-{order:?}"));
        let file = dir.path().join("test.ft2");
        std::fs::write(&file, &encoded).unwrap();
        let reparsed = NmrPipe2D::read(&file).expect("read round-tripped NMRPipe");
        assert_eq!(reparsed, parsed);
    }
}

#[test]
fn nmrpipe_2d_quadrature_and_transposed_round_trip_le_and_be() {
    // 1. Complex F2 (real + imag halves per vector), non-transposed, BE.
    let rows_f1 = 3usize;
    let cols_f2 = 4usize;
    let mut body = Vec::new();
    let mut want_real = Vec::new();
    let mut want_imag = Vec::new();
    for r in 0..rows_f1 {
        for c in 0..cols_f2 {
            let v = (r * 10 + c) as f32;
            body.push(v);
            want_real.push(f64::from(v));
        }
        for c in 0..cols_f2 {
            let v = -((r * 10 + c + 1) as f32) * 0.5;
            body.push(v);
            want_imag.push(f64::from(v));
        }
    }
    let mut b = RawPipeBuilder::new(ByteOrder::Big);
    b.set_f32(99, cols_f2 as f32);
    b.set_f32(219, rows_f1 as f32);
    b.set_f32(56, 0.0); // FDF2QUADFLAG = complex
    b.set_f32(106, 0.0); // FDQUADFLAG = complex
    b.set_f32(220, 0.0); // FDF2FTFLAG = time domain
    // Test byte-swapped NUL-prefixed label ("1H\0\0" swapped -> "\0\0H1") recovery.
    b.set_raw_word(16, [0, 0, b'H', b'1']);
    b.set_raw_word(17, [0, 0, 0, 0]);
    let pipe = NmrPipe2D::from_bytes(&b.build(&body)).expect("parse complex F2 BE");
    assert!(!pipe.is_frequency_domain());
    assert_eq!(pipe.matrix.f2_nucleus, "1H");
    assert_eq!(pipe.matrix.data, want_real);
    assert_eq!(pipe.imag.as_deref(), Some(want_imag.as_slice()));
    let rt = NmrPipe2D::from_bytes(&pipe.to_bytes().unwrap()).expect("round-trip complex F2");
    assert_eq!(rt, pipe);

    // 2. Transposed hypercomplex (both F1 and F2 complex, FDTRANSPOSED=1, FDDIMORDER1=1), LE & BE.
    for order in [ByteOrder::Little, ByteOrder::Big] {
        let f1_cplx = 3usize; // rows_f1 = 6 (alternating F1-re, F1-im)
        let f2_cplx = 2usize; // cols_f2 = 2 (F2-re + F2-im vectors => 4 vectors)
        let mut tbody = Vec::new();
        for c in 0..f2_cplx {
            for f2_part in 0..2 {
                // F1 real half, then F1 imag half.
                for f1_part in 0..2 {
                    for k in 0..f1_cplx {
                        let r = k * 2 + f1_part;
                        let val = (f2_part * 1000 + r * 10 + c) as f32;
                        tbody.push(val);
                    }
                }
            }
        }
        let mut tb = RawPipeBuilder::new(order);
        tb.set_f32(24, 1.0); // FDDIMORDER1 = F1 along vectors
        tb.set_f32(221, 1.0); // FDTRANSPOSED = 1
        tb.set_f32(55, 0.0); // F1 complex
        tb.set_f32(56, 0.0); // F2 complex
        tb.set_f32(106, 0.0); // FDQUADFLAG = complex
        tb.set_f32(99, f1_cplx as f32); // FDSIZE = F1 complex points
        tb.set_f32(219, (f2_cplx * 2) as f32); // FDSPECNUM = F2 real+imag vectors
        let tp = NmrPipe2D::from_bytes(&tb.build(&tbody)).expect("parse transposed hypercomplex");
        assert!(tp.header.transposed);
        assert_eq!(tp.matrix.rows_f1, f1_cplx * 2);
        assert_eq!(tp.matrix.cols_f2, f2_cplx);
        for r in 0..f1_cplx * 2 {
            for c in 0..f2_cplx {
                assert_eq!(tp.matrix.get(r, c), Some((r * 10 + c) as f64));
                assert_eq!(tp.imag.as_ref().unwrap()[r * f2_cplx + c], (1000 + r * 10 + c) as f64);
            }
        }
        let tp_rt = NmrPipe2D::from_bytes(&tp.to_bytes().unwrap()).expect("round-trip transposed");
        assert_eq!(tp_rt.matrix, tp.matrix);
        assert_eq!(tp_rt.imag, tp.imag);
        assert_eq!(tp_rt.header.fd_spec_num, f2_cplx);
        assert_eq!(
            NmrPipe2D::from_bytes(&tp_rt.to_bytes().unwrap()).expect("canonical round-trip"),
            tp_rt
        );
    }

    // 3. Endian auto-detection via FDFLTFORMAT alone (when FDFLTORDER is unset = 0.0).
    let mut fmt_only = RawPipeBuilder::new(ByteOrder::Big);
    fmt_only.set_f32(2, 0.0); // FDFLTORDER unset
    fmt_only.set_f32(99, 2.0);
    fmt_only.set_f32(219, 2.0);
    let p_fmt = NmrPipe2D::from_bytes(&fmt_only.build(&[1.0, 2.0, 3.0, 4.0]))
        .expect("detect BE from FDFLTFORMAT alone");
    assert_eq!(p_fmt.header.byte_order, ByteOrder::Big);
    assert_eq!(p_fmt.matrix.data, vec![1.0, 2.0, 3.0, 4.0]);
}

// ============================================================================
// 5. Adversarial bounds & error-handling tests
// ============================================================================

#[test]
fn adversarial_truncated_ser_and_2rr_and_2ri() {
    // 5a. Truncated ser: not a multiple of sample width (5 bytes).
    let d1 = TempDir::new("adv-ser-partial-sample");
    std::fs::write(d1.path().join("acqus"), acqus_text(8, 0, 0, 0, "cosygpqf", "1H", "")).unwrap();
    std::fs::write(d1.path().join("acqu2s"), acqu2s_text(4, 1, "1H", "")).unwrap();
    std::fs::write(d1.path().join("ser"), [0u8; 5]).unwrap();
    assert!(matches!(Bruker2D::read(d1.path()), Err(SpectraIoError::Truncated { .. })));

    // 5b. Truncated ser: mid-row truncation (1 complete row + 100 bytes < 1024-byte row_bytes).
    let d2 = TempDir::new("adv-ser-mid-row");
    std::fs::write(d2.path().join("acqus"), acqus_text(256, 0, 0, 0, "cosygpqf", "1H", "")).unwrap();
    std::fs::write(d2.path().join("acqu2s"), acqu2s_text(4, 1, "1H", "")).unwrap();
    std::fs::write(d2.path().join("ser"), vec![0u8; 1024 + 100]).unwrap();
    assert!(matches!(Bruker2D::read(d2.path()), Err(SpectraIoError::Truncated { .. })));

    // 5c. Truncated ser: only 1 row present for States-TPPI (needs row pairs -> 0 complete increments).
    let d3 = TempDir::new("adv-ser-single-pair");
    std::fs::write(d3.path().join("acqus"), acqus_text(8, 0, 0, 0, "hsqcetgpsi", "1H", "")).unwrap();
    std::fs::write(d3.path().join("acqu2s"), acqu2s_text(4, 5, "13C", "")).unwrap();
    std::fs::write(d3.path().join("ser"), vec![0u8; 1024]).unwrap();
    assert!(matches!(Bruker2D::read(d3.path()), Err(SpectraIoError::Truncated { .. })));

    // 5d. Unaligned multi-row ser (4 rows * 64 bytes = 256 bytes without 1024-byte stride).
    let d4 = TempDir::new("adv-ser-unaligned");
    std::fs::write(d4.path().join("acqus"), acqus_text(16, 0, 0, 0, "cosygpqf", "1H", "")).unwrap();
    std::fs::write(d4.path().join("acqu2s"), acqu2s_text(4, 1, "1H", "")).unwrap();
    std::fs::write(d4.path().join("ser"), vec![0u8; 256]).unwrap();
    assert!(matches!(Bruker2D::read(d4.path()), Err(SpectraIoError::MissingParameter { .. })));

    // 5e. Truncated 2rr (expects 4 * 4 * 4 = 64 bytes, only 48 bytes present).
    let d5 = TempDir::new("adv-2rr-trunc");
    std::fs::write(d5.path().join("acqus"), acqus_text(8, 0, 0, 0, "cosygpqf", "1H", "")).unwrap();
    std::fs::write(d5.path().join("acqu2s"), acqu2s_text(4, 1, "1H", "")).unwrap();
    let p5 = d5.path().join("pdata/1");
    std::fs::create_dir_all(&p5).unwrap();
    std::fs::write(p5.join("procs"), procs_text(4, Some(2), 0, 0, 0, 5000.0, 500.0, 10.0, "1H", "")).unwrap();
    std::fs::write(p5.join("proc2s"), procs_text(4, Some(2), 0, 0, 0, 5000.0, 500.0, 10.0, "1H", "")).unwrap();
    std::fs::write(p5.join("2rr"), vec![0u8; 48]).unwrap();
    assert!(matches!(Bruker2D::read(d5.path()), Err(SpectraIoError::Truncated { .. })));

    // 5f. Oversized 2rr (extra trailing bytes) and truncated 2ri.
    std::fs::write(p5.join("2rr"), vec![0u8; 80]).unwrap();
    assert!(matches!(Bruker2D::read(d5.path()), Err(SpectraIoError::MissingParameter { .. })));
    std::fs::write(p5.join("2rr"), vec![0u8; 64]).unwrap();
    std::fs::write(p5.join("2ri"), vec![0u8; 32]).unwrap();
    assert!(matches!(Bruker2D::read(d5.path()), Err(SpectraIoError::Truncated { .. })));

    // 5g. Non-dividing XDIM (XDIM=3 does not divide SI=4).
    let _ = std::fs::remove_file(p5.join("2ri"));
    std::fs::write(p5.join("procs"), procs_text(4, Some(3), 0, 0, 0, 5000.0, 500.0, 10.0, "1H", "")).unwrap();
    assert!(matches!(Bruker2D::read(d5.path()), Err(SpectraIoError::MissingParameter { .. })));
}

#[test]
fn adversarial_oversized_dimensions_over_16384_rejected() {
    // Bruker acqus TD > 16384.
    let d_td = TempDir::new("adv-td-f2-over");
    std::fs::write(
        d_td.path().join("acqus"),
        acqus_text(MAX_2D_DIM + 2, 0, 0, 0, "cosygpqf", "1H", ""),
    )
    .unwrap();
    std::fs::write(d_td.path().join("acqu2s"), acqu2s_text(4, 1, "1H", "")).unwrap();
    std::fs::write(d_td.path().join("ser"), vec![0u8; 1024]).unwrap();
    assert!(matches!(Bruker2D::read(d_td.path()), Err(SpectraIoError::MissingParameter { file: "acqus", .. })));

    // Bruker acqu2s TD > 16384.
    let d_td1 = TempDir::new("adv-td-f1-over");
    std::fs::write(d_td1.path().join("acqus"), acqus_text(8, 0, 0, 0, "cosygpqf", "1H", "")).unwrap();
    std::fs::write(d_td1.path().join("acqu2s"), acqu2s_text(MAX_2D_DIM + 1, 1, "1H", "")).unwrap();
    std::fs::write(d_td1.path().join("ser"), vec![0u8; 1024]).unwrap();
    assert!(matches!(Bruker2D::read(d_td1.path()), Err(SpectraIoError::MissingParameter { file: "acqu2s", .. })));

    // Bruker procs SI > 16384 and proc2s SI > 16384.
    for (si_f2, si_f1, bad_file) in [
        (MAX_2D_DIM + 1, 4, "procs"),
        (4, MAX_2D_DIM + 1, "proc2s"),
        (0, 4, "procs"),
    ] {
        let d_si = TempDir::new(&format!("adv-si-{si_f2}-{si_f1}"));
        std::fs::write(d_si.path().join("acqus"), acqus_text(8, 0, 0, 0, "cosygpqf", "1H", "")).unwrap();
        std::fs::write(d_si.path().join("acqu2s"), acqu2s_text(4, 1, "1H", "")).unwrap();
        let p = d_si.path().join("pdata/1");
        std::fs::create_dir_all(&p).unwrap();
        std::fs::write(p.join("procs"), procs_text(si_f2, None, 0, 0, 0, 5000.0, 500.0, 10.0, "1H", "")).unwrap();
        std::fs::write(p.join("proc2s"), procs_text(si_f1, None, 0, 0, 0, 5000.0, 500.0, 10.0, "1H", "")).unwrap();
        std::fs::write(p.join("2rr"), vec![0u8; 64]).unwrap();
        assert!(
            matches!(
                Bruker2D::read(d_si.path()),
                Err(SpectraIoError::MissingParameter { file, .. }) if file == bad_file
            ),
            "expected {bad_file} error for SI=({si_f2}, {si_f1})"
        );
    }

    // NMRPipe FDSIZE > 16384 and FDSPECNUM > 16384.
    for (fd_size, fd_spec_num) in [(MAX_2D_DIM + 1, 1), (1, MAX_2D_DIM + 1)] {
        let mut b = RawPipeBuilder::new(ByteOrder::Little);
        b.set_f32(99, fd_size as f32);
        b.set_f32(219, fd_spec_num as f32);
        let bytes = b.build(&vec![0.0; fd_size * fd_spec_num]);
        assert!(matches!(
            NmrPipe2D::from_bytes(&bytes),
            Err(SpectraIoError::MissingParameter { .. })
        ));
    }
}

#[test]
fn adversarial_nan_inf_params_and_samples_rejected() {
    // 1. Bruker acqus NaN / Inf params.
    for extra in [
        "##$GRPDLY= NaN\n",
        "##$TE= inf\n",
    ] {
        let d = TempDir::new("adv-acqus-nan");
        std::fs::write(d.path().join("acqus"), acqus_text(8, 0, 0, 0, "cosygpqf", "1H", extra)).unwrap();
        std::fs::write(d.path().join("acqu2s"), acqu2s_text(2, 1, "1H", "")).unwrap();
        std::fs::write(d.path().join("ser"), vec![0u8; 2048]).unwrap();
        assert!(Bruker2D::read(d.path()).is_err(), "expected err for {extra:?}");
    }

    // 2. Bruker acqu2s NaN / Inf / overflow params.
    for bad_acqu2s in [
        "##$TD= 4\n##$SW= NaN\n##$SFO1= 125.0\n##$BF1= 125.0\n##END=\n",
        "##$TD= 4\n##$SW_h= inf\n##$SFO1= 125.0\n##$BF1= 125.0\n##END=\n",
        "##$TD= 4\n##$SW= 100.0\n##$SFO1= -inf\n##$BF1= 125.0\n##END=\n",
        "##$TD= 4\n##$SW= 100.0\n##$SFO1= 125.0\n##$O1= NaN\n##END=\n",
        // Overflow: SW * SFO1 -> +inf
        "##$TD= 4\n##$SW= 1e308\n##$SFO1= 500.0\n##$BF1= 500.0\n##END=\n",
    ] {
        let d = TempDir::new("adv-acqu2s-nan");
        std::fs::write(d.path().join("acqus"), acqus_text(8, 0, 0, 0, "cosygpqf", "1H", "")).unwrap();
        std::fs::write(d.path().join("acqu2s"), bad_acqu2s).unwrap();
        std::fs::write(d.path().join("ser"), vec![0u8; 4096]).unwrap();
        assert!(
            matches!(Bruker2D::read(d.path()), Err(SpectraIoError::MissingParameter { .. })),
            "expected err for {bad_acqu2s:?}"
        );
    }

    // 3. Bruker procs NaN / Inf / extreme NC_proc.
    for bad_procs in [
        "##$SI= 4\n##$DTYPP= 0\n##$BYTORDP= 0\n##$NC_proc= 0\n##$SW_p= NaN\n##$SF= 500.0\n##$OFFSET= 10.0\n##END=\n",
        "##$SI= 4\n##$DTYPP= 0\n##$BYTORDP= 0\n##$NC_proc= 0\n##$SW_p= 5000.0\n##$SF= inf\n##$OFFSET= 10.0\n##END=\n",
        "##$SI= 4\n##$DTYPP= 0\n##$BYTORDP= 0\n##$NC_proc= 0\n##$SW_p= 5000.0\n##$SF= 500.0\n##$OFFSET= -inf\n##END=\n",
        "##$SI= 4\n##$DTYPP= 0\n##$BYTORDP= 0\n##$NC_proc= 999\n##$SW_p= 5000.0\n##$SF= 500.0\n##$OFFSET= 10.0\n##END=\n",
    ] {
        let d = TempDir::new("adv-procs-nan");
        std::fs::write(d.path().join("acqus"), acqus_text(8, 0, 0, 0, "cosygpqf", "1H", "")).unwrap();
        std::fs::write(d.path().join("acqu2s"), acqu2s_text(4, 1, "1H", "")).unwrap();
        let p = d.path().join("pdata/1");
        std::fs::create_dir_all(&p).unwrap();
        std::fs::write(p.join("procs"), bad_procs).unwrap();
        std::fs::write(p.join("proc2s"), procs_text(4, None, 0, 0, 0, 5000.0, 500.0, 10.0, "1H", "")).unwrap();
        std::fs::write(p.join("2rr"), vec![0u8; 64]).unwrap();
        assert!(
            matches!(Bruker2D::read(d.path()), Err(SpectraIoError::MissingParameter { .. })),
            "expected err for {bad_procs:?}"
        );
    }

    // 4. Non-finite binary samples in ser (f64 NaN/Inf) and 2rr (f64 NaN/Inf).
    for bad_val in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        let d_ser = TempDir::new("adv-ser-nan-sample");
        std::fs::write(d_ser.path().join("acqus"), acqus_text(4, 2, 0, 0, "cosygpqf", "1H", "")).unwrap();
        std::fs::write(d_ser.path().join("acqu2s"), acqu2s_text(1, 1, "1H", "")).unwrap();
        let rows = vec![vec![Complex64::new(1.0, bad_val), Complex64::new(2.0, 3.0)]];
        std::fs::write(
            d_ser.path().join("ser"),
            encode_ser(&rows, SampleType::F64, ByteOrder::Little, true),
        )
        .unwrap();
        assert!(matches!(
            Bruker2D::read(d_ser.path()),
            Err(SpectraIoError::MissingParameter { file: "ser", .. })
        ));

        let d_2rr = TempDir::new("adv-2rr-nan-sample");
        std::fs::write(d_2rr.path().join("acqus"), acqus_text(4, 0, 0, 0, "cosygpqf", "1H", "")).unwrap();
        std::fs::write(d_2rr.path().join("acqu2s"), acqu2s_text(2, 1, "1H", "")).unwrap();
        let p = d_2rr.path().join("pdata/1");
        std::fs::create_dir_all(&p).unwrap();
        std::fs::write(p.join("procs"), procs_text(2, None, 2, 0, 0, 5000.0, 500.0, 10.0, "1H", "")).unwrap();
        std::fs::write(p.join("proc2s"), procs_text(2, None, 2, 0, 0, 5000.0, 500.0, 10.0, "1H", "")).unwrap();
        let bytes = encode_bruker_submatrix(
            &[1.0, bad_val, 2.0, 3.0],
            2,
            2,
            2,
            2,
            SampleType::F64,
            ByteOrder::Little,
        );
        std::fs::write(p.join("2rr"), bytes).unwrap();
        assert!(matches!(
            Bruker2D::read(d_2rr.path()),
            Err(SpectraIoError::MissingParameter { file: "2rr", .. })
        ));
    }

    // 5. NMRPipe header NaN/Inf and body NaN/Inf.
    for (word_idx, bad_val) in [
        (100, f32::NAN),      // FDF2SW
        (101, f32::INFINITY), // FDF2ORIG
        (119, f32::NAN),      // FDF2OBS
        (218, f32::NEG_INFINITY), // FDF1OBS
        (229, f32::INFINITY), // FDF1SW
        (249, f32::NAN),      // FDF1ORIG
        (106, f32::NAN),      // FDQUADFLAG
        (220, f32::NAN),      // FDF2FTFLAG
    ] {
        let mut b = RawPipeBuilder::new(ByteOrder::Little);
        b.set_f32(99, 2.0);
        b.set_f32(219, 2.0);
        b.set_f32(word_idx, bad_val);
        assert!(
            matches!(
                NmrPipe2D::from_bytes(&b.build(&[1.0, 2.0, 3.0, 4.0])),
                Err(SpectraIoError::MissingParameter { .. })
            ),
            "expected error for NMRPipe word {word_idx} = {bad_val}"
        );
    }

    for bad_body in [f32::NAN, f32::INFINITY, f32::NEG_INFINITY] {
        let mut b = RawPipeBuilder::new(ByteOrder::Little);
        b.set_f32(99, 2.0);
        b.set_f32(219, 2.0);
        assert!(matches!(
            NmrPipe2D::from_bytes(&b.build(&[1.0, bad_body, 3.0, 4.0])),
            Err(SpectraIoError::MissingParameter { file: "nmrpipe data", .. })
        ));
    }
}

#[test]
fn adversarial_invalid_nmrpipe_magic_header_and_bruker_edge_cases() {
    // 1. Invalid FDMAGIC: non-zero, -0.0, NaN.
    for bad_magic in [1.0f32.to_le_bytes(), (-0.0f32).to_le_bytes(), f32::NAN.to_le_bytes()] {
        let mut b = RawPipeBuilder::new(ByteOrder::Little);
        b.set_f32(99, 2.0);
        b.set_f32(219, 2.0);
        b.set_raw_word(0, bad_magic);
        assert!(matches!(
            NmrPipe2D::from_bytes(&b.build(&[1.0, 2.0, 3.0, 4.0])),
            Err(SpectraIoError::MissingParameter { .. })
        ));
    }

    // 2. Bogus FDFLTFORMAT + bogus FDFLTORDER (must NOT silently succeed via fallback).
    let mut bogus_fmt = RawPipeBuilder::new(ByteOrder::Little);
    bogus_fmt.set_f32(1, 999.0);
    bogus_fmt.set_f32(2, 123.0);
    bogus_fmt.set_f32(99, 2.0);
    bogus_fmt.set_f32(219, 2.0);
    assert!(matches!(
        NmrPipe2D::from_bytes(&bogus_fmt.build(&[1.0, 2.0, 3.0, 4.0])),
        Err(SpectraIoError::MissingParameter { .. })
    ));

    // 3. Non-2D FDDIMCOUNT (1D or 3D).
    for dims in [1.0f32, 3.0f32] {
        let mut b = RawPipeBuilder::new(ByteOrder::Little);
        b.set_f32(9, dims);
        b.set_f32(99, 2.0);
        b.set_f32(219, 2.0);
        assert!(matches!(
            NmrPipe2D::from_bytes(&b.build(&[1.0, 2.0, 3.0, 4.0])),
            Err(SpectraIoError::MissingParameter { .. })
        ));
    }

    // 4. Contradictory FDDIMORDER1 vs FDTRANSPOSED.
    let mut contra = RawPipeBuilder::new(ByteOrder::Little);
    contra.set_f32(24, 1.0); // says F1 fast (transposed)
    contra.set_f32(221, 0.0); // says NOT transposed
    contra.set_f32(99, 2.0);
    contra.set_f32(219, 2.0);
    assert!(matches!(
        NmrPipe2D::from_bytes(&contra.build(&[1.0, 2.0, 3.0, 4.0])),
        Err(SpectraIoError::MissingParameter { .. })
    ));

    // 5. Truncated NMRPipe header (< 2048 bytes), partial float, and truncated body.
    assert!(matches!(
        NmrPipe2D::from_bytes(&[0u8; 1024]),
        Err(SpectraIoError::Truncated { width: NMRPIPE_HEADER_BYTES, .. })
    ));
    let mut b_short = RawPipeBuilder::new(ByteOrder::Little);
    b_short.set_f32(99, 4.0);
    b_short.set_f32(219, 4.0);
    assert!(matches!(
        NmrPipe2D::from_bytes(&b_short.build(&[1.0, 2.0])),
        Err(SpectraIoError::Truncated { .. })
    ));
    let mut partial_float = b_short.build(&[1.0, 2.0, 3.0, 4.0]);
    partial_float.push(0xFF);
    assert!(matches!(
        NmrPipe2D::from_bytes(&partial_float),
        Err(SpectraIoError::Truncated { width: 4, .. })
    ));

    // 6. Bruker unsupported DTYPA, odd TD, and empty directory (neither ser nor 2rr).
    let d_bad = TempDir::new("adv-bruker-misc");
    std::fs::write(d_bad.path().join("acqus"), acqus_text(8, 3, 0, 0, "cosygpqf", "1H", "")).unwrap();
    std::fs::write(d_bad.path().join("acqu2s"), acqu2s_text(4, 1, "1H", "")).unwrap();
    std::fs::write(d_bad.path().join("ser"), vec![0u8; 1024]).unwrap();
    assert!(matches!(Bruker2D::read(d_bad.path()), Err(SpectraIoError::UnsupportedDataType(3))));

    std::fs::write(d_bad.path().join("acqus"), acqus_text(15, 0, 0, 0, "cosygpqf", "1H", "")).unwrap();
    assert!(matches!(Bruker2D::read(d_bad.path()), Err(SpectraIoError::OddSampleCount(15))));

    let d_empty = TempDir::new("adv-bruker-no-data");
    std::fs::write(d_empty.path().join("acqus"), acqus_text(8, 0, 0, 0, "cosygpqf", "1H", "")).unwrap();
    std::fs::write(d_empty.path().join("acqu2s"), acqu2s_text(4, 1, "1H", "")).unwrap();
    assert!(!is_2d_experiment_dir(d_empty.path()));
    assert!(matches!(Bruker2D::read(d_empty.path()), Err(SpectraIoError::Io { .. })));
}

#[test]
fn adversarial_256_mib_size_cap_enforced_without_allocating() {
    let over = MAX_2D_BYTES as u64 + 1;

    // 1. Oversized sparse Bruker `ser` (> 256 MiB) -> TooLarge.
    let d_ser = TempDir::new("adv-too-large-ser");
    std::fs::write(d_ser.path().join("acqus"), acqus_text(256, 0, 0, 0, "cosygpqf", "1H", "")).unwrap();
    std::fs::write(d_ser.path().join("acqu2s"), acqu2s_text(16, 1, "1H", "")).unwrap();
    let f_ser = std::fs::File::create(d_ser.path().join("ser")).unwrap();
    f_ser.set_len(over).unwrap();
    assert!(matches!(
        Bruker2D::read(d_ser.path()),
        Err(SpectraIoError::TooLarge { max_bytes, .. }) if max_bytes == MAX_2D_BYTES
    ));

    // 2. Oversized sparse Bruker `2rr` (> 256 MiB) -> TooLarge.
    let d_2rr = TempDir::new("adv-too-large-2rr");
    std::fs::write(d_2rr.path().join("acqus"), acqus_text(256, 0, 0, 0, "cosygpqf", "1H", "")).unwrap();
    std::fs::write(d_2rr.path().join("acqu2s"), acqu2s_text(16, 1, "1H", "")).unwrap();
    let p = d_2rr.path().join("pdata/1");
    std::fs::create_dir_all(&p).unwrap();
    std::fs::write(p.join("procs"), procs_text(16, None, 0, 0, 0, 5000.0, 500.0, 10.0, "1H", "")).unwrap();
    std::fs::write(p.join("proc2s"), procs_text(16, None, 0, 0, 0, 5000.0, 500.0, 10.0, "1H", "")).unwrap();
    let f_2rr = std::fs::File::create(p.join("2rr")).unwrap();
    f_2rr.set_len(over).unwrap();
    assert!(matches!(
        Bruker2D::read(d_2rr.path()),
        Err(SpectraIoError::TooLarge { max_bytes, .. }) if max_bytes == MAX_2D_BYTES
    ));

    // 3. Oversized sparse NMRPipe file (> 256 MiB) -> TooLarge.
    let d_pipe = TempDir::new("adv-too-large-pipe");
    let pipe_path = d_pipe.path().join("huge.ft2");
    let f_pipe = std::fs::File::create(&pipe_path).unwrap();
    f_pipe.set_len(over).unwrap();
    assert!(matches!(
        NmrPipe2D::read(&pipe_path),
        Err(SpectraIoError::TooLarge { max_bytes, .. }) if max_bytes == PIPE_MAX_2D_BYTES
    ));
}

#[test]
fn bruker_2d_acqu2s_derives_carrier_offset_from_sfo1_minus_bf1_even_when_o1_is_zero() {
    // Regression for AR-V05-2 P1-7: Bruker acqu2s frequently stores `##$O1= 0` while the true
    // indirect 13C transmitter frequency is encoded in SFO1 vs BF1 (~100 ppm -> ~12576 Hz).
    let dir = TempDir::new("acqu2s-sfo1-bf1-carrier");
    let sfo1 = 125.770_365_f64;
    let bf1 = 125.757_789_f64;
    let expected_o1_hz = (sfo1 - bf1) * 1e6;
    let expected_carrier_ppm = expected_o1_hz / bf1;
    assert!(
        (expected_carrier_ppm - 100.0).abs() < 0.05,
        "sanity: ~100 ppm carrier"
    );

    std::fs::write(
        dir.path().join("acqus"),
        acqus_text(8, 0, 0, 0, "hsqcedetgpsisp2.3", "1H", ""),
    )
    .unwrap();
    std::fs::write(
        dir.path().join("acqu2s"),
        format!(
            "##TITLE= Indirect 13C with O1=0\n\
             ##$TD= 4\n\
             ##$SW= 160.0\n\
             ##$SW_h= 20121.6\n\
             ##$SFO1= {sfo1}\n\
             ##$BF1= {bf1}\n\
             ##$O1= 0\n\
             ##$NUC1= <13C>\n\
             ##$FnMODE= 5\n\
             ##END=\n"
        ),
    )
    .unwrap();
    let rows = vec![vec![Complex64::new(1.0, 0.0); 4]; 4];
    std::fs::write(
        dir.path().join("ser"),
        encode_ser(&rows, SampleType::I32, ByteOrder::Little, true),
    )
    .unwrap();

    let exp = Bruker2D::read(dir.path()).expect("read Bruker 2D with acqu2s O1=0");
    assert!(
        (exp.acqu2s.o1 - expected_o1_hz).abs() < 1e-6,
        "acqu2s.o1 must come from (SFO1 - BF1) * 1e6 ({expected_o1_hz:.3} Hz), got {}",
        exp.acqu2s.o1
    );
    assert!(
        (exp.acqu2s.carrier_ppm() - expected_carrier_ppm).abs() < 1e-6,
        "acqu2s.carrier_ppm() must match ~100 ppm, got {}",
        exp.acqu2s.carrier_ppm()
    );
    assert!(
        (exp.acqu2s.o1 / exp.acqu2s.bf1 - expected_carrier_ppm).abs() < 1e-6,
        "o1 / bf1 must center F1 near ~100 ppm instead of 0 ppm"
    );

    // Fallback check: when BF1 is absent, derive BF1 = SFO1 - O1 * 1e-6 and retain raw O1.
    let dir_no_bf1 = TempDir::new("acqu2s-missing-bf1-fallback");
    std::fs::write(
        dir_no_bf1.path().join("acqus"),
        acqus_text(8, 0, 0, 0, "hsqcedetgpsisp2.3", "1H", ""),
    )
    .unwrap();
    std::fs::write(
        dir_no_bf1.path().join("acqu2s"),
        "##TITLE= Indirect 13C without BF1\n\
         ##$TD= 4\n\
         ##$SW= 160.0\n\
         ##$SW_h= 20121.6\n\
         ##$SFO1= 125.770365\n\
         ##$O1= 12576.0\n\
         ##$NUC1= <13C>\n\
         ##$FnMODE= 5\n\
         ##END=\n",
    )
    .unwrap();
    std::fs::write(
        dir_no_bf1.path().join("ser"),
        encode_ser(&rows, SampleType::I32, ByteOrder::Little, true),
    )
    .unwrap();

    let exp_fallback = Bruker2D::read(dir_no_bf1.path()).expect("read Bruker 2D without BF1");
    assert!((exp_fallback.acqu2s.o1 - 12576.0).abs() < 1e-6);
    assert!((exp_fallback.acqu2s.bf1 - 125.757_789).abs() < 1e-6);
}

#[test]
fn nmrpipe_2d_complex_f1_ft1_and_transposed_real_f1_complex_f2_round_trip() {
    // Regression for RED-01 P1-1 & P1-2:
    // 1. Standard .ft1 (non-transposed, F2 real, F1 complex): FDSPECNUM = N1 (complex F1 pts),
    //    rows_f1 = 2 * N1, f1_ppm_axis pairs each complex point across (Re[k], Im[k]),
    //    is_frequency_domain() == false, and to_bytes() writes FDSPECNUM = N1 + FDDIMORDER2..4 + FDFILECOUNT.
    let n1_complex = 4usize;
    let cols_f2 = 6usize;
    let rows_f1 = n1_complex * 2;
    let body: Vec<f32> = (0..rows_f1 * cols_f2).map(|i| (i as f32) * 0.5 - 3.0).collect();

    let mut ft1 = RawPipeBuilder::new(ByteOrder::Little);
    ft1.set_f32(99, cols_f2 as f32); // FDSIZE = 6
    ft1.set_f32(219, n1_complex as f32); // FDSPECNUM = 4 complex F1 pts (8 vectors on disk)
    ft1.set_f32(55, 0.0); // FDF1QUADFLAG = complex
    ft1.set_f32(56, 1.0); // FDF2QUADFLAG = real
    ft1.set_f32(106, 0.0); // FDQUADFLAG = complex
    ft1.set_f32(220, 1.0); // FDF2FTFLAG = freq
    ft1.set_f32(222, 1.0); // FDF1FTFLAG = freq
    let parsed = NmrPipe2D::from_bytes(&ft1.build(&body)).expect("parse .ft1");
    assert_eq!(parsed.header.fd_spec_num, n1_complex);
    assert_eq!(parsed.matrix.rows_f1, rows_f1);
    assert_eq!(parsed.matrix.cols_f2, cols_f2);
    assert!(!parsed.is_frequency_domain(), "complex F1 matrix is not a real spectrum");

    // F1: ORIG=1250, SW=20000, OBS=125, N1=4 -> complex pts at [130, 90, 50, 10] ppm, paired!
    let expected_f1_ppm = [130.0, 130.0, 90.0, 90.0, 50.0, 50.0, 10.0, 10.0];
    assert_eq!(parsed.matrix.f1_ppm_axis.len(), rows_f1);
    for (got, want) in parsed.matrix.f1_ppm_axis.iter().zip(expected_f1_ppm) {
        assert!((got - want).abs() < 1e-12, "f1_ppm mismatch: got {got}, want {want}");
    }

    let encoded = parsed.to_bytes().expect("to_bytes .ft1");
    let word_le = |idx: usize| f32::from_le_bytes(encoded[idx * 4..idx * 4 + 4].try_into().unwrap());
    assert_eq!(word_le(24), 2.0); // FDDIMORDER1
    assert_eq!(word_le(25), 1.0); // FDDIMORDER2
    assert_eq!(word_le(26), 3.0); // FDDIMORDER3
    assert_eq!(word_le(27), 4.0); // FDDIMORDER4
    assert_eq!(word_le(219), n1_complex as f32); // FDSPECNUM = N1 (not 2*N1!)
    assert_eq!(word_le(442), 1.0); // FDFILECOUNT = 1

    let reparsed = NmrPipe2D::from_bytes(&encoded).expect("reparse .ft1");
    assert_eq!(reparsed, parsed);

    // 2. Transposed real-F1 / complex-F2: fast=F1 real, slow=F2 complex -> FDSPECNUM = cols (not 2*cols).
    let t_rows = 4usize;
    let t_cols = 5usize;
    let mut tbody = Vec::new();
    for c in 0..t_cols {
        for part in 0..2 {
            for r in 0..t_rows {
                tbody.push((part * 100 + r * 10 + c) as f32);
            }
        }
    }
    let mut tr = RawPipeBuilder::new(ByteOrder::Big);
    tr.set_f32(24, 1.0); // FDDIMORDER1 = F1 fast
    tr.set_f32(221, 1.0); // FDTRANSPOSED = 1
    tr.set_f32(55, 1.0); // F1 real
    tr.set_f32(56, 0.0); // F2 complex
    tr.set_f32(106, 0.0); // FDQUADFLAG = complex
    tr.set_f32(99, t_rows as f32); // FDSIZE = 4
    tr.set_f32(219, t_cols as f32); // FDSPECNUM = 5 complex F2 pts (10 vectors on disk)
    let tp = NmrPipe2D::from_bytes(&tr.build(&tbody)).expect("parse transposed real-F1 complex-F2");
    assert_eq!(tp.header.fd_spec_num, t_cols);
    assert_eq!((tp.matrix.rows_f1, tp.matrix.cols_f2), (t_rows, t_cols));
    assert!(tp.is_frequency_domain());
    let tp_enc = tp.to_bytes().expect("to_bytes transposed real-F1 complex-F2");
    let word_be = |idx: usize| f32::from_be_bytes(tp_enc[idx * 4..idx * 4 + 4].try_into().unwrap());
    assert_eq!(word_be(24), 1.0); // FDDIMORDER1
    assert_eq!(word_be(25), 2.0); // FDDIMORDER2
    assert_eq!(word_be(26), 3.0); // FDDIMORDER3
    assert_eq!(word_be(27), 4.0); // FDDIMORDER4
    assert_eq!(word_be(219), t_cols as f32); // FDSPECNUM = cols
    assert_eq!(word_be(442), 1.0); // FDFILECOUNT
    let tp_reparsed = NmrPipe2D::from_bytes(&tp_enc).expect("reparse transposed");
    assert_eq!(tp_reparsed, tp);

    // 3. to_bytes() rejects odd complex F1 row count even when !transposed.
    let mut bad_odd = parsed;
    bad_odd.matrix.rows_f1 = 3;
    bad_odd.matrix.data.truncate(3 * cols_f2);
    assert!(bad_odd.to_bytes().is_err());
}

#[test]
fn nmrpipe_2d_adversarial_complex_f1_bounds_and_header_flags() {
    // Regression for RED-01 P1-3, P2-1, P2-3:
    // 1. Non-transposed complex-F1 with odd FDSPECNUM = 3 (unpaired vector) must be rejected.
    let mut odd_f1 = RawPipeBuilder::new(ByteOrder::Little);
    odd_f1.set_f32(55, 0.0); // F1 complex
    odd_f1.set_f32(56, 1.0); // F2 real
    odd_f1.set_f32(106, 0.0);
    odd_f1.set_f32(99, 2.0); // FDSIZE = 2
    odd_f1.set_f32(219, 3.0); // 3 vectors (odd!)
    assert!(matches!(
        NmrPipe2D::from_bytes(&odd_f1.build(&[0.0; 6])),
        Err(SpectraIoError::MissingParameter { .. })
    ));

    // 2. Complex-F1 rows_f1 = 32768 > MAX_2D_DIM must be rejected BEFORE arrange() allocates.
    let mut over_nt = RawPipeBuilder::new(ByteOrder::Little);
    over_nt.set_f32(55, 0.0); // F1 complex
    over_nt.set_f32(56, 1.0); // F2 real
    over_nt.set_f32(106, 0.0);
    over_nt.set_f32(99, 1.0); // FDSIZE = 1
    over_nt.set_f32(219, MAX_2D_DIM as f32); // 16384 complex => 32768 vectors > MAX_2D_DIM
    assert!(matches!(
        NmrPipe2D::from_bytes(&over_nt.build(&vec![0.0; MAX_2D_DIM * 2])),
        Err(SpectraIoError::MissingParameter { key, .. }) if key == "FDSPECNUM"
    ));

    let mut over_tr = RawPipeBuilder::new(ByteOrder::Little);
    over_tr.set_f32(24, 1.0);
    over_tr.set_f32(221, 1.0);
    over_tr.set_f32(55, 0.0); // F1 complex
    over_tr.set_f32(56, 1.0); // F2 real
    over_tr.set_f32(106, 0.0);
    over_tr.set_f32(99, MAX_2D_DIM as f32); // FDSIZE = 16384 complex => rows_f1 = 32768 > MAX_2D_DIM
    over_tr.set_f32(219, 1.0);
    assert!(matches!(
        NmrPipe2D::from_bytes(&over_tr.build(&vec![0.0; MAX_2D_DIM * 2])),
        Err(SpectraIoError::MissingParameter { key, .. }) if key == "FDSIZE"
    ));

    // 3. P2-1: All-real file with FDQUADFLAG == 0.0 and 2x body must NOT silently double FDSPECNUM.
    let mut all_real_2x = RawPipeBuilder::new(ByteOrder::Little);
    all_real_2x.set_f32(55, 1.0); // F1 real
    all_real_2x.set_f32(56, 1.0); // F2 real
    all_real_2x.set_f32(106, 0.0); // FDQUADFLAG unset/0
    all_real_2x.set_f32(99, 2.0);
    all_real_2x.set_f32(219, 2.0);
    assert!(NmrPipe2D::from_bytes(&all_real_2x.build(&[0.0; 8])).is_err());

    // 4. P2-3: Non-boolean FDTRANSPOSED and invalid FDDIMORDER1 rejected.
    for bad_tr in [2.0f32, -1.0f32] {
        let mut b = RawPipeBuilder::new(ByteOrder::Little);
        b.set_f32(24, 0.0);
        b.set_f32(221, bad_tr);
        b.set_f32(99, 2.0);
        b.set_f32(219, 2.0);
        assert!(NmrPipe2D::from_bytes(&b.build(&[0.0; 4])).is_err());
    }
    for bad_order in [3.0f32, 99.0f32, -1.0f32] {
        let mut b = RawPipeBuilder::new(ByteOrder::Little);
        b.set_f32(24, bad_order);
        b.set_f32(221, 0.0);
        b.set_f32(99, 2.0);
        b.set_f32(219, 2.0);
        assert!(NmrPipe2D::from_bytes(&b.build(&[0.0; 4])).is_err());
    }
}

#[test]
fn bruker_2d_rejects_extreme_sfo1_bf1_overflow_and_preserves_mc2_on_corrupt_2rr() {
    // Regression for RED-01 P1-4: extreme finite SFO1/BF1 overflowing carrier_ppm() / sw_ppm_bf1() -> Err.
    let d_ov1 = TempDir::new("adv-acqu2s-bf1-overflow");
    std::fs::write(d_ov1.path().join("acqus"), acqus_text(8, 0, 0, 0, "cosygpqf", "1H", "")).unwrap();
    std::fs::write(
        d_ov1.path().join("acqu2s"),
        "##$TD= 4\n##$SW= 100.0\n##$SFO1= 1e200\n##$BF1= 1e-200\n##END=\n",
    )
    .unwrap();
    std::fs::write(d_ov1.path().join("ser"), vec![0u8; 4096]).unwrap();
    assert!(matches!(
        Bruker2D::read(d_ov1.path()),
        Err(SpectraIoError::MissingParameter { file: "acqu2s", .. })
    ));

    let d_ov2 = TempDir::new("adv-acqus-bf1-overflow");
    std::fs::write(
        d_ov2.path().join("acqus"),
        "##$TD= 8\n##$DTYPA= 0\n##$BYTORDA= 0\n##$NC= 0\n\
         ##$SW= 10.0\n##$SW_h= 1e200\n##$SFO1= 1e200\n##$BF1= 1e-200\n##$O1= 0.0\n##$O1P= 0.0\n##END=\n",
    )
    .unwrap();
    std::fs::write(d_ov2.path().join("acqu2s"), acqu2s_text(4, 1, "1H", "")).unwrap();
    std::fs::write(d_ov2.path().join("ser"), vec![0u8; 4096]).unwrap();
    assert!(matches!(
        Bruker2D::read(d_ov2.path()),
        Err(SpectraIoError::MissingParameter { file: "acqus", .. })
    ));

    // Regression for RED-01 P1-5: corrupt 2rr alongside valid ser + procs/proc2s must preserve
    // procs, proc2s, and legacy MC2 fn_mode fallback without leaking tile warnings.
    let d_mc2 = TempDir::new("corrupt-2rr-preserves-mc2");
    let rows: Vec<Vec<Complex64>> = (0..5)
        .map(|r| vec![Complex64::new(r as f64, 1.0), Complex64::new(2.0, -(r as f64))])
        .collect();
    std::fs::write(d_mc2.path().join("acqus"), acqus_text(4, 0, 0, 0, "noesygpphpp", "1H", ""))
        .unwrap();
    std::fs::write(d_mc2.path().join("acqu2s"), acqu2s_text(8, 0, "1H", "")).unwrap();
    std::fs::write(
        d_mc2.path().join("ser"),
        encode_ser(&rows, SampleType::I32, ByteOrder::Little, true),
    )
    .unwrap();
    let p = d_mc2.path().join("pdata/1");
    std::fs::create_dir_all(&p).unwrap();
    // XDIM = 999 > SI = 4 would push a tile warning if not buffered; truncated 2rr fails load.
    std::fs::write(
        p.join("procs"),
        procs_text(4, Some(999), 0, 0, 0, 6000.0, 500.0, 10.0, "1H", ""),
    )
    .unwrap();
    std::fs::write(
        p.join("proc2s"),
        procs_text(4, Some(4), 0, 0, 0, 6000.0, 500.0, 10.0, "1H", "##$MC2= 4\n"),
    )
    .unwrap();
    std::fs::write(p.join("2rr"), vec![0u8; 16]).unwrap();

    let exp = Bruker2D::read(d_mc2.path()).expect("valid ser succeeds despite truncated 2rr");
    assert_eq!(exp.fn_mode, FnMode2D::StatesTppi, "MC2 fallback must survive corrupt 2rr");
    assert_eq!(exp.ser.as_ref().unwrap().rows_f1, 4, "StatesTppi drops unpaired 5th row");
    assert!(exp.procs.is_some());
    assert!(exp.proc2s.is_some());
    assert_eq!(exp.procno, Some(1));
    assert!(exp.processed.is_none());
    assert!(
        exp.warnings.iter().any(|w| w.contains("Processed 2D data could not be read")),
        "missing processed warning: {:?}",
        exp.warnings
    );
    assert!(
        !exp.warnings.iter().any(|w| w.contains("XDIM = 999")),
        "tile warning leaked on failed 2rr load: {:?}",
        exp.warnings
    );

    // Regression for RED-01 P2-2: checked_add prevents panic on synthetic huge cols_f2.
    let huge_ser = Ser2D {
        rows_f1: 2,
        cols_f2: usize::MAX,
        declared_rows_f1: 2,
        data: Vec::new(),
    };
    assert!(huge_ser.row(1).is_none());
    let huge_mat = Processed2DMatrix {
        rows_f1: 2,
        cols_f2: usize::MAX,
        f2_ppm_axis: Vec::new(),
        f1_ppm_axis: Vec::new(),
        data: Vec::new(),
        f2_nucleus: String::new(),
        f1_nucleus: String::new(),
        is_phase_edited: false,
    };
    assert!(huge_mat.row(1).is_none());

    // Regression for RED-01 P2-4: English -ed prefixes are not multiplicity-edited HSQC.
    for plain in ["decoupled_hsqc", "sampled_hsqc", "delayed_hsqc"] {
        assert_eq!(
            classify_experiment_2d(plain, "1H", "13C"),
            Experiment2DType::HSQC,
            "{plain} should not be multiplicity-edited"
        );
    }
    for edited in ["edhsqc", "13c_ed_hsqc", "ed-hsqc"] {
        assert_eq!(
            classify_experiment_2d(edited, "1H", "13C"),
            Experiment2DType::MultiplicityEditedHSQC,
            "{edited} should be multiplicity-edited"
        );
    }
}

// ============================================================================
// 8. Bruker 2D Non-Uniform Sampling (`FnTYPE=2`, `nuslist`) & `IN0`/`D0` tests
// ============================================================================

#[test]
fn bruker_2d_nus_fntype2_nuslist_and_in0_half_dwell_parsing() {
    // Full indirect grid: 128 complex increments (acqu2s TD = 256 States-TPPI rows).
    // 25% NUS: 32 complex increments -> 64 ser rows on disk.
    // SW_h = 20121.6 Hz -> DW1 = 49.6978 us; split-d0 sequence IN[0] = 24.8489 us,
    // half-dwell D[0] = 12.4244 us (= 0.5 * IN[0]).
    let td_f2 = 16usize;
    let td_f1_full = 256usize;
    let cols = td_f2 / 2;
    let schedule: Vec<usize> = (0..32).map(|k| (k * 4).min(127)).collect();
    let nuslist_body = schedule
        .iter()
        .enumerate()
        .map(|(i, idx)| {
            if i % 5 == 4 {
                format!("{idx}\n")
            } else {
                format!("{idx} ")
            }
        })
        .collect::<String>();

    let acquired_rows = schedule.len() * 2;
    let rows: Vec<Vec<Complex64>> = (0..acquired_rows)
        .map(|r| {
            (0..cols)
                .map(|c| Complex64::new((r * 10 + c) as f64, -((c + 1) as f64)))
                .collect()
        })
        .collect();

    let dir = TempDir::new("nus-fntype2-half-dwell");
    std::fs::write(
        dir.path().join("acqus"),
        acqus_text(
            td_f2,
            0,
            0,
            0,
            "hsqcedetgpsisp2.3",
            "1H",
            "##$FnTYPE= 2\n\
             ##$IN= (0..3)\n\
             0.0000248489 0.01 0.01 0.01\n\
             ##$D= (0..3)\n\
             0.0000124244 1.5 0.003 0.0\n",
        ),
    )
    .unwrap();
    std::fs::write(
        dir.path().join("acqu2s"),
        acqu2s_text(td_f1_full, 5, "13C", "##$NusAMOUNT= 25.0\n"),
    )
    .unwrap();
    std::fs::write(dir.path().join("nuslist"), format!("{nuslist_body}\n")).unwrap();
    std::fs::write(
        dir.path().join("ser"),
        encode_ser(&rows, SampleType::I32, ByteOrder::Little, true),
    )
    .unwrap();

    let exp = Bruker2D::read(dir.path()).expect("read Bruker 2D NUS dataset");
    assert!(exp.is_nus());
    assert!(exp.acqu2s.is_nus());
    assert_eq!(exp.fn_type, Some(2));
    assert_eq!(exp.acqu2s.fn_type, Some(2));
    assert_eq!(exp.nus_amount_pct, Some(25.0));
    assert_eq!(exp.acqu2s.nus_amount_pct, Some(25.0));
    assert_eq!(exp.nus_schedule.as_deref(), Some(schedule.as_slice()));
    assert_eq!(exp.acqu2s.nus_schedule.as_deref(), Some(schedule.as_slice()));
    assert!((exp.in0_s.unwrap() - 2.48489e-5).abs() < 1e-11);
    assert!(exp.initial_delay_half_dwell);
    assert!(exp.acqu2s.initial_delay_half_dwell);
    assert!(
        exp.warnings.is_empty(),
        "complete 25% NUS ser should not emit partial-acquisition warnings: {:?}",
        exp.warnings
    );
    let ser = exp.ser.as_ref().expect("ser loaded");
    assert_eq!(ser.rows_f1, acquired_rows);
    assert!(!ser.is_partial());

    // Zero-delay control (D[0] = 3 us hardware switching minimum) + traditional FnTYPE=0
    // with template NusAMOUNT=25 must NOT trigger is_nus() or initial_delay_half_dwell!
    let d_zero = TempDir::new("uniform-fntype0-d0-3u");
    let uniform_rows = vec![vec![Complex64::new(1.0, -1.0); cols]; 8];
    std::fs::write(
        d_zero.path().join("acqus"),
        acqus_text(
            td_f2,
            0,
            0,
            0,
            "hsqcedetgpsisp2.3",
            "1H",
            "##$FnTYPE= 0\n\
             ##$NusAMOUNT= 25\n\
             ##$IN= (0..1)\n\
             0.0000248489 0.01\n\
             ##$D= (0..1)\n\
             0.000003 1.5\n",
        ),
    )
    .unwrap();
    std::fs::write(d_zero.path().join("acqu2s"), acqu2s_text(8, 5, "13C", "")).unwrap();
    std::fs::write(
        d_zero.path().join("ser"),
        encode_ser(&uniform_rows, SampleType::I32, ByteOrder::Little, true),
    )
    .unwrap();
    let uniform_exp = Bruker2D::read(d_zero.path()).expect("read uniform FnTYPE=0");
    assert!(!uniform_exp.is_nus());
    assert!(!uniform_exp.acqu2s.is_nus());
    assert_eq!(uniform_exp.fn_type, Some(0));
    assert!(uniform_exp.nus_schedule.is_none());
    assert!(!uniform_exp.initial_delay_half_dwell);

    // FnTYPE=2 without nuslist records fn_type=Some(2), is_nus()==true, nus_schedule==None, and warns.
    let d_missing_list = TempDir::new("nus-fntype2-missing-nuslist");
    std::fs::write(
        d_missing_list.path().join("acqus"),
        acqus_text(td_f2, 0, 0, 0, "hsqcetgpsisp2.2", "1H", ""),
    )
    .unwrap();
    std::fs::write(
        d_missing_list.path().join("acqu2s"),
        acqu2s_text(8, 5, "13C", "##$FnTYPE= 2\n"),
    )
    .unwrap();
    std::fs::write(
        d_missing_list.path().join("ser"),
        encode_ser(&uniform_rows, SampleType::I32, ByteOrder::Little, true),
    )
    .unwrap();
    let missing_exp = Bruker2D::read(d_missing_list.path()).expect("read FnTYPE=2 without nuslist");
    assert!(missing_exp.is_nus());
    assert_eq!(missing_exp.fn_type, Some(2));
    assert!(missing_exp.nus_schedule.is_none());
    assert!(
        missing_exp
            .warnings
            .iter()
            .any(|w| w.contains("no nuslist")),
        "expected missing nuslist warning, got {:?}",
        missing_exp.warnings
    );
}

#[test]
fn bruker_2d_nuslist_and_in0_adversarial_validation() {
    // Direct unit checks on parse_nuslist.
    assert_eq!(
        parse_nuslist("0 2\n5\t11 # comment\n$$ jcamp comment\n", Some(16)).unwrap(),
        vec![0, 2, 5, 11]
    );
    // TopSpin measures in random order and writes the list that way.
    assert_eq!(parse_nuslist("0 5 3 8", Some(16)).unwrap(), vec![0, 5, 3, 8]);
    for bad in [
        "",
        "   \n# only comment\n",
        "0 2 2 5",
        "-1 2 4",
        "0 1.5 3",
        "0 NaN 3",
        "0 16",
    ] {
        assert!(
            matches!(
                parse_nuslist(bad, Some(16)),
                Err(SpectraIoError::MissingParameter { file: "nuslist", .. })
            ),
            "expected nuslist error for {bad:?}"
        );
    }

    // End-to-end Bruker2D::read rejection of out-of-bounds nuslist index and corrupt IN/D/NusAMOUNT.
    let cols = 4usize;
    let rows = vec![vec![Complex64::new(1.0, 0.0); cols]; 4];

    let d_oob = TempDir::new("nus-oob-index");
    std::fs::write(
        d_oob.path().join("acqus"),
        acqus_text(8, 0, 0, 0, "hsqcetgpsisp2.2", "1H", ""),
    )
    .unwrap();
    // TD = 16 States-TPPI rows -> 8 full t1 increments (valid indices 0..8); index 9 is OOB!
    std::fs::write(
        d_oob.path().join("acqu2s"),
        acqu2s_text(16, 5, "13C", "##$FnTYPE= 2\n"),
    )
    .unwrap();
    std::fs::write(d_oob.path().join("nuslist"), "0\n9\n").unwrap();
    std::fs::write(
        d_oob.path().join("ser"),
        encode_ser(&rows, SampleType::I32, ByteOrder::Little, true),
    )
    .unwrap();
    assert!(matches!(
        Bruker2D::read(d_oob.path()),
        Err(SpectraIoError::MissingParameter { file: "nuslist", .. })
    ));

    for bad_extra in [
        "##$FnTYPE= -1\n",
        "##$FnTYPE= 2\n##$NusAMOUNT= 120.0\n",
        "##$FnTYPE= 2\n##$NusAMOUNT= 0.0\n",
        "##$IN= (0..1)\n-0.001 0.01\n",
        "##$D= (0..1)\nNaN 1.0\n",
    ] {
        let d_bad = TempDir::new("nus-bad-header");
        std::fs::write(
            d_bad.path().join("acqus"),
            acqus_text(8, 0, 0, 0, "hsqcetgpsisp2.2", "1H", bad_extra),
        )
        .unwrap();
        std::fs::write(d_bad.path().join("acqu2s"), acqu2s_text(4, 5, "13C", "")).unwrap();
        std::fs::write(
            d_bad.path().join("ser"),
            encode_ser(&rows, SampleType::I32, ByteOrder::Little, true),
        )
        .unwrap();
        assert!(
            matches!(
                Bruker2D::read(d_bad.path()),
                Err(SpectraIoError::MissingParameter { .. })
            ),
            "expected header rejection for {bad_extra:?}"
        );
    }
}

// ============================================================================
// 9. What real Bruker folders do that the parameters alone do not tell
// ============================================================================

const TOCSY_PROGRAM: &str = "# 1 \"/opt/xwinnmr/exp/stan/nmr/lists/pp/mlev\"\n\
    ;avance-version\n\
    ;homonuclear Hartman-Hahn transfer using MLEV17 sequence\n\
    ;phase sensitive using States-TPPI\n\n\
    # 1 \"Avance.incl\" 1\n;this file mentions HMBC\n1 ze\n";

fn write_2d(dir: &Path, pulprog: &str, td1: usize, fn_mode: i64, sw: &str, ser_rows: &[Vec<Complex64>]) {
    let cols = ser_rows[0].len();
    std::fs::write(dir.join("acqus"), acqus_text(cols * 2, 0, 0, 0, pulprog, "1H", "")).unwrap();
    let text = acqu2s_text(td1, fn_mode, "13C", "").replace("##$SW_h= 20121.6", sw);
    std::fs::write(dir.join("acqu2s"), text).unwrap();
    let bytes = encode_ser(ser_rows, SampleType::I32, ByteOrder::Little, true);
    std::fs::write(dir.join("ser"), bytes).unwrap();
}

/// Rows that carry their own number.
fn numbered_rows(n: usize) -> Vec<Vec<Complex64>> {
    (0..n).map(|r| vec![Complex64::new(r as f64, 1.0); 8]).collect()
}

#[test]
fn f1_width_comes_from_sw_when_sw_h_is_left_over_from_a_template() {
    let dir = TempDir::new("stale-sw-h");
    write_2d(dir.path(), "hsqcetgp", 4, 6, "##$SW_h= 2000.0", &numbered_rows(4));
    let exp = Bruker2D::read(dir.path()).unwrap();
    assert!((exp.acqu2s.sw_hz - 160.0 * 125.76).abs() < 1e-6, "{}", exp.acqu2s.sw_hz);
}

#[test]
fn f1_mode_and_kind_are_read_from_the_pulse_program_when_nothing_else_tells() {
    let dir = TempDir::new("pulse-program");
    write_2d(dir.path(), "own.name", 4, 0, "", &numbered_rows(4));
    let exp = Bruker2D::read(dir.path()).unwrap();
    assert_eq!(exp.fn_mode, FnMode2D::Undefined);
    assert!(exp.warnings.iter().any(|w| w.contains("magnitude")), "{:?}", exp.warnings);

    std::fs::write(dir.path().join("pulseprogram"), TOCSY_PROGRAM).unwrap();
    let exp = Bruker2D::read(dir.path()).unwrap();
    assert_eq!(exp.fn_mode, FnMode2D::StatesTppi);
    assert_eq!(exp.experiment_type, Experiment2DType::TOCSY);

    // What the parameters do say goes before the text.
    write_2d(dir.path(), "own.name", 4, 4, "", &numbered_rows(4));
    assert_eq!(Bruker2D::read(dir.path()).unwrap().fn_mode, FnMode2D::States);
}

#[test]
fn pulse_program_texts() {
    let mode = |t: &str| fn_mode_from_pulse_program(t);
    assert_eq!(mode("; dimension 2 aq-mode (F2) undefined (F1) QF  \n"), FnMode2D::QF);
    assert_eq!(mode("; dimension 2 aq-mode (F2) undefined (F1) States-TPPI\n"), FnMode2D::StatesTppi);
    assert_eq!(
        mode(";phase sensitive using Echo/Antiecho gradient selection\n"),
        FnMode2D::EchoAntiecho
    );
    assert_eq!(mode(";phase sensitive using TPPI\n"), FnMode2D::TPPI);
    assert_eq!(mode(";a note on States and TPPI\n1 ze\n"), FnMode2D::Undefined);
    let kind = classify_from_pulse_program;
    assert_eq!(kind(";inv4gplplrndqf\n;HMBC\n;2D H-1/X correlation\n"), Experiment2DType::HMBC);
    assert_eq!(
        kind(";2D H-1/X correlation via double inept transfer\n"),
        Experiment2DType::HSQC
    );
    assert_eq!(kind("1 ze\n2 d1\n"), Experiment2DType::Unknown2D);
}

#[test]
fn randomly_ordered_nus_rows_are_put_in_the_order_of_t1() {
    let dir = TempDir::new("nus-random");
    // Two rows, echo and antiecho, for each of the four increments measured.
    write_2d(dir.path(), "hsqcetgp", 8, 6, "", &numbered_rows(8));
    std::fs::write(dir.path().join("nuslist"), "0\n11\n3\n7\n").unwrap();
    let exp = Bruker2D::read(dir.path()).unwrap();
    assert_eq!(exp.nus_schedule.as_deref(), Some([0, 3, 7, 11].as_slice()));
    let ser = exp.ser.unwrap();
    let order: Vec<f64> = (0..8).map(|r| ser.row(r).unwrap()[0].re).collect();
    assert_eq!(order, [0.0, 1.0, 4.0, 5.0, 6.0, 7.0, 2.0, 3.0]);
}

#[test]
fn nus_stopped_early_keeps_the_increments_that_were_measured() {
    let dir = TempDir::new("nus-partial");
    write_2d(dir.path(), "hsqcetgp", 8, 6, "", &numbered_rows(5));
    std::fs::write(dir.path().join("nuslist"), "0\n11\n3\n7\n").unwrap();
    let exp = Bruker2D::read(dir.path()).unwrap();
    assert_eq!(exp.nus_schedule.as_deref(), Some([0, 11].as_slice()));
    assert_eq!(exp.ser.unwrap().rows_f1, 4);
    assert!(!exp.warnings.is_empty());
}
