//! Adversarial red-team regression tests for the Bruker 1D reader: empty / truncated / odd
//! FIDs, unsupported or float sample types, and missing / hostile `acqus` parameters must be
//! rejected with typed errors (or read losslessly), never panic.

use std::path::PathBuf;

use spectra_io::{Bruker1D, ByteOrder, SampleType, SpectraIoError, decode_samples};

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
    let mut f32_bytes = Vec::new();
    for v in [1.5f32, -2.25, f32::NAN, f32::INFINITY] {
        f32_bytes.extend_from_slice(&v.to_le_bytes());
    }
    let e = exp("f32", &acqus("4", "1", ""), &f32_bytes).expect("DTYPA=1");
    assert_eq!(e.fid.len(), 2);
    assert_eq!(e.fid[0].re, 1.5);
    assert!(e.fid[1].re.is_nan() && e.fid[1].im.is_infinite());
    // f32 data is never 2^NC-scaled.
    assert_eq!(e.fid_scale(), 1.0);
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
