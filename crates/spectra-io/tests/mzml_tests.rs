//! Integration and adversarial security tests for the pure-Rust `.mzML` LC-MS / HRMS reader.

use std::io::Write;
use std::path::PathBuf;

use base64::Engine as _;
use base64::engine::general_purpose::STANDARD as BASE64_STANDARD;
use flate2::Compression;
use flate2::write::ZlibEncoder;
use spectra_io::mzml::{
    ChromatogramKind, ChromatogramTrace, EicTolerance, HrmsMatchReport, MAX_ARRAY_BYTES,
    MAX_PARAM_GROUP_BYTES, MAX_SPECTRA, MAX_TOTAL_DECODED_BYTES, MAX_TOTAL_EXPANDED_BYTES,
    MAX_TOTAL_EXPANDED_PARAMS, MAX_XML_DEPTH, MsSpectrum, MzmlRun, Polarity,
    SpectrumRepresentation, match_hrms_isotope_envelope,
};
use spectra_io::{SpectraIoError, sha256_hex};

fn encode_f64_raw(values: &[f64]) -> String {
    let mut buf = Vec::with_capacity(values.len() * 8);
    for &v in values {
        buf.extend_from_slice(&v.to_le_bytes());
    }
    BASE64_STANDARD.encode(&buf)
}

fn encode_f32_raw(values: &[f64]) -> String {
    let mut buf = Vec::with_capacity(values.len() * 4);
    for &v in values {
        #[allow(clippy::cast_possible_truncation)]
        buf.extend_from_slice(&(v as f32).to_le_bytes());
    }
    BASE64_STANDARD.encode(&buf)
}

fn encode_f32_zlib(values: &[f64]) -> String {
    let mut raw = Vec::with_capacity(values.len() * 4);
    for &v in values {
        #[allow(clippy::cast_possible_truncation)]
        raw.extend_from_slice(&(v as f32).to_le_bytes());
    }
    let mut enc = ZlibEncoder::new(Vec::new(), Compression::default());
    enc.write_all(&raw).unwrap();
    let compressed = enc.finish().unwrap();
    BASE64_STANDARD.encode(&compressed)
}

fn encode_f64_zlib(values: &[f64]) -> String {
    let mut raw = Vec::with_capacity(values.len() * 8);
    for &v in values {
        raw.extend_from_slice(&v.to_le_bytes());
    }
    let mut enc = ZlibEncoder::new(Vec::new(), Compression::default());
    enc.write_all(&raw).unwrap();
    let compressed = enc.finish().unwrap();
    BASE64_STANDARD.encode(&compressed)
}

/// Exact monoisotopic + isotope envelope of 4-bromoacetophenone `[M+H]+` (`C8H8BrO+`).
const BR_THEORETICAL: [(f64, f64); 4] = [
    (198.975_304, 100.0), // M   (12C8 1H8 79Br 16O)+
    (199.978_659, 8.78),  // M+1 (13C1 79Br)
    (200.973_256, 97.30), // M+2 (81Br)
    (201.976_611, 8.54),  // M+3 (13C1 81Br)
];

/// Build a synthetic `.mzML` LC-HRMS run with a brominated analyte eluting around `rt = 4.20 min`,
/// alternating uncompressed `f64` (RT in minutes) and zlib-compressed `f32` (RT in seconds) scans,
/// plus a background co-eluting ion and an interleaved MS2 scan.
fn build_brominated_elution_mzml() -> String {
    let apex_rt = 4.20_f64;
    let sigma_rt = 0.15_f64;
    let apex_amp = 100_000.0_f64;
    // Simulate a realistic +0.6 ppm instrument mass calibration drift.
    let drift_factor = 1.0 + 0.6e-6;
    let bg_mz = 301.141_020_f64;
    let bg_intensity = 15_000.0_f64;

    let mut spectra_xml = String::new();
    let mut scan_idx = 0usize;

    for step in 0..13 {
        let rt_min = 3.60 + (step as f64) * 0.10;
        let z = (rt_min - apex_rt) / sigma_rt;
        let envelope = (-0.5 * z * z).exp();
        let scale = apex_amp * envelope;

        let mz = vec![
            BR_THEORETICAL[0].0 * drift_factor,
            BR_THEORETICAL[1].0 * drift_factor,
            BR_THEORETICAL[2].0 * drift_factor,
            BR_THEORETICAL[3].0 * drift_factor,
            bg_mz,
        ];
        let intensities = vec![
            scale * (BR_THEORETICAL[0].1 / 100.0),
            scale * (BR_THEORETICAL[1].1 / 100.0),
            scale * (BR_THEORETICAL[2].1 / 100.0),
            scale * (BR_THEORETICAL[3].1 / 100.0),
            bg_intensity,
        ];

        let tic: f64 = intensities.iter().sum();
        let (bp_mz, bp_int) = mz
            .iter()
            .zip(&intensities)
            .max_by(|a, b| a.1.total_cmp(b.1))
            .map(|(&m, &i)| (m, i))
            .unwrap();

        let use_zlib_f32 = step % 2 == 1;
        let (mz_b64, int_b64, mz_params, int_params, rt_cv) = if use_zlib_f32 {
            (
                encode_f32_zlib(&mz),
                encode_f32_zlib(&intensities),
                r#"<referenceableParamGroupRef ref="mz_f32_zlib"/>"#.to_string(),
                r#"<cvParam cvRef="MS" accession="MS:1000515" name="intensity array"/>
                   <cvParam cvRef="MS" accession="MS:1000521" name="32-bit float"/>
                   <cvParam cvRef="MS" accession="MS:1000574" name="zlib compression"/>"#
                    .to_string(),
                format!(
                    r#"<cvParam cvRef="MS" accession="MS:1000016" name="scan start time" value="{:.4}" unitCvRef="UO" unitAccession="UO:0000010" unitName="second"/>"#,
                    rt_min * 60.0
                ),
            )
        } else {
            (
                encode_f64_raw(&mz),
                encode_f64_raw(&intensities),
                r#"<cvParam cvRef="MS" accession="MS:1000514" name="m/z array"/>
                   <cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/>
                   <cvParam cvRef="MS" accession="MS:1000576" name="no compression"/>"#
                    .to_string(),
                r#"<cvParam cvRef="MS" accession="MS:1000515" name="intensity array"/>
                   <cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/>
                   <cvParam cvRef="MS" accession="MS:1000576" name="no compression"/>"#
                    .to_string(),
                format!(
                    r#"<cvParam cvRef="MS" accession="MS:1000016" name="scan start time" value="{rt_min:.4}" unitCvRef="UO" unitAccession="UO:0000031" unitName="minute"/>"#
                ),
            )
        };

        spectra_xml.push_str(&format!(
            r#"
        <spectrum index="{scan_idx}" id="scan={id}" defaultArrayLength="{n}">
          <cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="1"/>
          <cvParam cvRef="MS" accession="MS:1000130" name="positive scan"/>
          <cvParam cvRef="MS" accession="MS:1000127" name="centroid spectrum"/>
          <cvParam cvRef="MS" accession="MS:1000285" name="total ion current" value="{tic:.4}"/>
          <cvParam cvRef="MS" accession="MS:1000504" name="base peak m/z" value="{bp_mz:.6}"/>
          <cvParam cvRef="MS" accession="MS:1000505" name="base peak intensity" value="{bp_int:.4}"/>
          <scanList count="1">
            <scan>
              {rt_cv}
            </scan>
          </scanList>
          <binaryDataArrayList count="2">
            <binaryDataArray encodedLength="{mz_len}">
              {mz_params}
              <binary>{mz_b64}</binary>
            </binaryDataArray>
            <binaryDataArray encodedLength="{int_len}">
              {int_params}
              <binary>{int_b64}</binary>
            </binaryDataArray>
          </binaryDataArrayList>
        </spectrum>"#,
            id = scan_idx + 1,
            n = mz.len(),
            mz_len = mz_b64.len(),
            int_len = int_b64.len(),
        ));
        scan_idx += 1;

        // Interleave an MS2 tandem spectrum right next to the elution apex (rt = 4.21 min).
        if step == 6 {
            let frag_mz = vec![154.949_09, 180.964_74, 198.975_30];
            let frag_int = vec![42_000.0, 28_000.0, 5_000.0];
            let fmz_b64 = encode_f64_raw(&frag_mz);
            let fint_b64 = encode_f64_raw(&frag_int);
            spectra_xml.push_str(&format!(
                r#"
        <spectrum index="{scan_idx}" id="scan={id}" defaultArrayLength="3">
          <cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="2"/>
          <cvParam cvRef="MS" accession="MS:1000130" name="positive scan"/>
          <cvParam cvRef="MS" accession="MS:1000127" name="centroid spectrum"/>
          <scanList count="1">
            <scan>
              <cvParam cvRef="MS" accession="MS:1000016" name="scan start time" value="4.2100" unitCvRef="UO" unitAccession="UO:0000031" unitName="minute"/>
            </scan>
          </scanList>
          <precursorList count="1">
            <precursor>
              <selectedIonList count="1">
                <selectedIon>
                  <cvParam cvRef="MS" accession="MS:1000744" name="selected ion m/z" value="198.975423"/>
                </selectedIon>
              </selectedIonList>
            </precursor>
          </precursorList>
          <binaryDataArrayList count="2">
            <binaryDataArray>
              <cvParam cvRef="MS" accession="MS:1000514" name="m/z array"/>
              <cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/>
              <cvParam cvRef="MS" accession="MS:1000576" name="no compression"/>
              <binary>{fmz_b64}</binary>
            </binaryDataArray>
            <binaryDataArray>
              <cvParam cvRef="MS" accession="MS:1000515" name="intensity array"/>
              <cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/>
              <cvParam cvRef="MS" accession="MS:1000576" name="no compression"/>
              <binary>{fint_b64}</binary>
            </binaryDataArray>
          </binaryDataArrayList>
        </spectrum>"#,
                id = scan_idx + 1,
            ));
            scan_idx += 1;
        }
    }

    format!(
        r#"<?xml version="1.0" encoding="utf-8"?>
<indexedmzML xmlns="http://psi.hupo.org/ms/mzml">
  <mzML xmlns="http://psi.hupo.org/ms/mzml" version="1.1.0">
    <!-- Synthetic brominated LC-HRMS fixture -->
    <referenceableParamGroupList count="1">
      <referenceableParamGroup id="mz_f32_zlib">
        <cvParam cvRef="MS" accession="MS:1000514" name="m/z array"/>
        <cvParam cvRef="MS" accession="MS:1000521" name="32-bit float"/>
        <cvParam cvRef="MS" accession="MS:1000574" name="zlib compression"/>
      </referenceableParamGroup>
    </referenceableParamGroupList>
    <run id="br_acetophenone_run" startTimeStamp="2026-12-24T09:00:00Z">
      <spectrumList count="{scan_idx}">{spectra_xml}
      </spectrumList>
    </run>
  </mzML>
  <indexList count="0"/>
</indexedmzML>"#
    )
}

#[test]
fn synthetic_brominated_lcms_uncompressed_f64_and_zlib_f32_elution_peak() {
    let xml = build_brominated_elution_mzml();
    let run = MzmlRun::parse_bytes(xml.as_bytes()).expect("valid synthetic mzML parses");

    assert_eq!(run.run_id, "br_acetophenone_run");
    assert_eq!(
        run.start_time_stamp.as_deref(),
        Some("2026-12-24T09:00:00Z")
    );
    assert_eq!(run.spectra.len(), 14);
    assert_eq!(run.ms1_spectra().count(), 13);
    assert_eq!(run.ms2_spectra().count(), 1);
    assert_eq!(run.sha256, sha256_hex(xml.as_bytes()));

    // Verify interleaved MS2 scan metadata (including computed TIC when MS:1000285 is omitted).
    let ms2 = run.ms2_spectra().next().unwrap();
    assert_eq!(ms2.ms_level, 2);
    assert!((ms2.retention_time_min - 4.21).abs() < 1e-6);
    assert!((ms2.precursor_mz.unwrap() - 198.975_423).abs() < 1e-6);
    assert!((ms2.tic - 75_000.0).abs() < 1e-6);
    assert_eq!(ms2.base_peak(), Some((154.949_09, 42_000.0)));

    // Synthesized TIC and BPC from the 13 MS1 scans.
    assert!(run.tic_synthesized);
    assert!(run.bpc_synthesized);
    assert_eq!(run.tic.kind, ChromatogramKind::Tic);
    assert_eq!(run.bpc.kind, ChromatogramKind::Bpc);
    assert_eq!(run.tic.len(), 13);
    assert_eq!(run.bpc.len(), 13);
    assert!((run.tic.apex_rt_min.unwrap() - 4.20).abs() < 1e-6);
    assert!((run.bpc.apex_rt_min.unwrap() - 4.20).abs() < 1e-6);
    assert!((run.bpc.apex_intensity.unwrap() - 100_000.0).abs() < 1e-2);

    // EIC extraction (both ppm and Da tolerances) for monoisotopic [M+H]+.
    let eic_ppm = run.extract_eic(BR_THEORETICAL[0].0, EicTolerance::Ppm(5.0));
    let eic_da = run.extract_eic(BR_THEORETICAL[0].0, EicTolerance::Da(0.002));
    assert_eq!(eic_ppm.kind, ChromatogramKind::Eic);
    assert_eq!(eic_ppm.len(), 13);
    assert!((eic_ppm.apex_rt_min.unwrap() - 4.20).abs() < 1e-6);
    assert!((eic_ppm.apex_intensity.unwrap() - 100_000.0).abs() < 1e-2);
    assert!((eic_ppm.total_area - eic_da.total_area).abs() < 1e-3);
    // Gaussian area integral ≈ amplitude * sigma * sqrt(2*pi) = 100_000 * 0.15 * 2.5066 = 37,599.
    let expected_gaussian_area = 100_000.0 * 0.15 * (2.0 * std::f64::consts::PI).sqrt();
    assert!(
        (eic_ppm.total_area - expected_gaussian_area).abs() / expected_gaussian_area < 0.01,
        "EIC trapezoidal area {} should match Gaussian integral {}",
        eic_ppm.total_area,
        expected_gaussian_area
    );
    assert!(run.tic.total_area > eic_ppm.total_area);

    let peak = eic_ppm.main_peak().expect("main elution peak detected");
    assert!((peak.apex_rt_min - 4.20).abs() < 1e-6);
    assert!(peak.area > 0.95 * eic_ppm.total_area);
    let fwhm = peak.fwhm_min.expect("FWHM computable");
    let expected_fwhm = 2.0 * (2.0_f64.ln() * 2.0).sqrt() * 0.15;
    assert!((fwhm - expected_fwhm).abs() < 0.03, "FWHM {fwhm} vs {expected_fwhm}");

    // EIC for absent m/z has zero area and no apex.
    let empty_eic = run.extract_eic(555.5555, EicTolerance::Ppm(5.0));
    assert_eq!(empty_eic.len(), 13);
    assert_eq!(empty_eic.apex_rt_min, None);
    assert_eq!(empty_eic.apex_intensity, None);
    assert_eq!(empty_eic.total_area, 0.0);

    // ms1_at_rt must ignore the interleaved MS2 scan at 4.21 min and return the 4.20 min MS1 scan.
    let apex_f64 = run.ms1_at_rt(4.21).expect("apex MS1 found");
    assert_eq!(apex_f64.ms_level, 1);
    assert_eq!(apex_f64.polarity, Polarity::Positive);
    assert_eq!(apex_f64.representation, SpectrumRepresentation::Centroid);
    assert!((apex_f64.retention_time_min - 4.20).abs() < 1e-6);

    // Also inspect an adjacent zlib-compressed f32 scan (step 7, rt = 4.30 min, stored in seconds).
    let near_f32 = run.ms1_at_rt(4.30).expect("zlib f32 MS1 found");
    assert!((near_f32.retention_time_min - 4.30).abs() < 1e-6);

    // HRMS isotope envelope check on BOTH uncompressed f64 apex scan and zlib-compressed f32 scan.
    for (label, spec) in [("f64_apex", apex_f64), ("f32_zlib_4.30", near_f32)] {
        let report = match_hrms_isotope_envelope(spec, &BR_THEORETICAL, 5.0);
        assert!(report.passed, "{label} should pass: {}", report.summary);
        assert_eq!(report.matched_peaks, 4, "{label} matched peaks");
        assert!(
            report.monoisotopic_error_ppm.unwrap().abs() < 2.0,
            "{label} mono error {:?}",
            report.monoisotopic_error_ppm
        );
        assert!(
            report.mean_abs_error_ppm.unwrap() < 2.0,
            "{label} mean error {:?}",
            report.mean_abs_error_ppm
        );
        assert!(
            report.max_abs_error_ppm.unwrap() < 2.0,
            "{label} max error {:?}",
            report.max_abs_error_ppm
        );
        assert!(
            report.isotope_cosine > 0.999,
            "{label} cosine {}",
            report.isotope_cosine
        );
    }

    // Window-averaged MS1 spectrum across [4.00, 4.40] min (5 MS1 scans) preserves sub-2-ppm HRMS!
    let averaged = run.average_ms1_window(4.00, 4.40, 0.01);
    assert_eq!(averaged.len(), 5);
    let avg_spec = MsSpectrum {
        id: "avg_4.00_4.40".to_string(),
        index: 0,
        ms_level: 1,
        retention_time_min: 4.20,
        polarity: Polarity::Positive,
        representation: SpectrumRepresentation::Centroid,
        tic: averaged.iter().map(|(_, i)| i).sum(),
        base_peak_mz: None,
        base_peak_intensity: None,
        precursor_mz: None,
        mz: averaged.iter().map(|&(m, _)| m).collect(),
        intensities: averaged.iter().map(|&(_, i)| i).collect(),
    };
    let avg_report = avg_spec.match_isotope_envelope(&BR_THEORETICAL, 5.0);
    assert!(avg_report.passed, "averaged HRMS failed: {}", avg_report.summary);
    assert!(avg_report.monoisotopic_error_ppm.unwrap().abs() < 2.0);
    assert!(avg_report.isotope_cosine > 0.999);
}

#[test]
fn parsed_chromatogram_list_tic_and_bpc_with_seconds_conversion() {
    let tic_time_sec = [60.0, 120.0, 180.0]; // 1.0, 2.0, 3.0 min
    let tic_int = [100.0, 500.0, 100.0];
    let bpc_time_min = [1.0, 2.0, 3.0];
    let bpc_int = [80.0, 320.0, 60.0];

    let xml = format!(
        r#"<?xml version="1.0" encoding="utf-8"?>
<mzML xmlns="http://psi.hupo.org/ms/mzml" version="1.1.0">
  <run id="neg_mode_with_chroms">
    <spectrumList count="1">
      <spectrum index="0" id="scan=1" defaultArrayLength="2">
        <cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="1"/>
        <cvParam cvRef="MS" accession="MS:1000129" name="negative scan"/>
        <cvParam cvRef="MS" accession="MS:1000128" name="profile spectrum"/>
        <scanList count="1">
          <scan>
            <cvParam cvRef="MS" accession="MS:1000016" name="scan start time" value="120.0" unitAccession="UO:0000010" unitName="second"/>
          </scan>
        </scanList>
        <binaryDataArrayList count="2">
          <binaryDataArray>
            <cvParam cvRef="MS" accession="MS:1000514" name="m/z array"/>
            <cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/>
            <cvParam cvRef="MS" accession="MS:1000576" name="no compression"/>
            <binary>{mz}</binary>
          </binaryDataArray>
          <binaryDataArray>
            <cvParam cvRef="MS" accession="MS:1000515" name="intensity array"/>
            <cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/>
            <cvParam cvRef="MS" accession="MS:1000576" name="no compression"/>
            <binary>{inten}</binary>
          </binaryDataArray>
        </binaryDataArrayList>
      </spectrum>
    </spectrumList>
    <chromatogramList count="2">
      <chromatogram index="0" id="TIC" defaultArrayLength="3">
        <cvParam cvRef="MS" accession="MS:1000235" name="total ion current chromatogram"/>
        <binaryDataArrayList count="2">
          <binaryDataArray>
            <cvParam cvRef="MS" accession="MS:1000595" name="time array" unitAccession="UO:0000010" unitName="second"/>
            <cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/>
            <cvParam cvRef="MS" accession="MS:1000574" name="zlib compression"/>
            <binary>{tic_t}</binary>
          </binaryDataArray>
          <binaryDataArray>
            <cvParam cvRef="MS" accession="MS:1000515" name="intensity array"/>
            <cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/>
            <cvParam cvRef="MS" accession="MS:1000574" name="zlib compression"/>
            <binary>{tic_y}</binary>
          </binaryDataArray>
        </binaryDataArrayList>
      </chromatogram>
      <chromatogram index="1" id="BPC" defaultArrayLength="3">
        <cvParam cvRef="MS" accession="MS:1000628" name="basepeak chromatogram"/>
        <binaryDataArrayList count="2">
          <binaryDataArray>
            <cvParam cvRef="MS" accession="MS:1000595" name="time array" unitAccession="UO:0000031" unitName="minute"/>
            <cvParam cvRef="MS" accession="MS:1000521" name="32-bit float"/>
            <cvParam cvRef="MS" accession="MS:1000576" name="no compression"/>
            <binary>{bpc_t}</binary>
          </binaryDataArray>
          <binaryDataArray>
            <cvParam cvRef="MS" accession="MS:1000515" name="intensity array"/>
            <cvParam cvRef="MS" accession="MS:1000521" name="32-bit float"/>
            <cvParam cvRef="MS" accession="MS:1000576" name="no compression"/>
            <binary>{bpc_y}</binary>
          </binaryDataArray>
        </binaryDataArrayList>
      </chromatogram>
    </chromatogramList>
  </run>
</mzML>"#,
        mz = encode_f64_raw(&[245.0512, 246.0545]),
        inten = encode_f64_raw(&[320.0, 45.0]),
        tic_t = encode_f64_zlib(&tic_time_sec),
        tic_y = encode_f64_zlib(&tic_int),
        bpc_t = encode_f32_raw(&bpc_time_min),
        bpc_y = encode_f32_raw(&bpc_int),
    );

    let run = MzmlRun::parse_bytes(xml.as_bytes()).expect("mzML with chromatogramList parses");
    assert!(!run.tic_synthesized);
    assert!(!run.bpc_synthesized);
    assert_eq!(run.chromatograms.len(), 2);
    assert_eq!(run.spectra[0].polarity, Polarity::Negative);
    assert_eq!(run.spectra[0].representation, SpectrumRepresentation::Profile);
    assert!((run.spectra[0].retention_time_min - 2.0).abs() < 1e-9);

    // TIC times converted from [60, 120, 180] sec -> [1.0, 2.0, 3.0] min.
    assert_eq!(run.tic.rt_min, vec![1.0, 2.0, 3.0]);
    assert_eq!(run.tic.apex_rt_min, Some(2.0));
    assert_eq!(run.tic.apex_intensity, Some(500.0));
    // Area = 0.5*(100+500)*1 + 0.5*(500+100)*1 = 600.0
    assert!((run.tic.total_area - 600.0).abs() < 1e-9);
    // Sub-window [1.5, 2.5]: y(1.5)=300, y(2.0)=500, y(2.5)=300 -> 2 * 0.5*(300+500)*0.5 = 400.0
    assert!((run.tic.integrate_window(1.5, 2.5) - 400.0).abs() < 1e-9);
    assert_eq!(run.tic.apex_in_window(1.0, 2.5), Some((2.0, 500.0)));

    assert_eq!(run.bpc.apex_rt_min, Some(2.0));
    assert!((run.bpc.apex_intensity.unwrap() - 320.0).abs() < 1e-4);
}

#[test]
fn read_from_disk_and_serde_json_roundtrip() {
    let xml = build_brominated_elution_mzml();
    let path: PathBuf = std::env::temp_dir().join(format!(
        "bondsmith-mzml-test-{}.mzML",
        std::process::id()
    ));
    std::fs::write(&path, xml.as_bytes()).unwrap();
    let run = MzmlRun::read(&path).expect("MzmlRun::read succeeds");
    let _ = std::fs::remove_file(&path);

    let json = serde_json::to_string(&run).expect("MzmlRun serializes");
    let decoded: MzmlRun = serde_json::from_str(&json).expect("MzmlRun deserializes");
    assert_eq!(run, decoded);

    let apex = run.ms1_at_rt(4.20).unwrap();
    let report = match_hrms_isotope_envelope(apex, &BR_THEORETICAL, 5.0);
    let rjson = serde_json::to_string(&report).expect("HrmsMatchReport serializes");
    let rdec: HrmsMatchReport = serde_json::from_str(&rjson).expect("HrmsMatchReport deserializes");
    assert_eq!(report, rdec);
}

#[test]
fn hrms_isotope_envelope_rejects_wrong_formula_and_excess_mass_error() {
    // Spectrum with ONLY M and M+1 (no M+2 brominated peak) must fail brominated envelope check.
    let no_br_spec = MsSpectrum {
        id: "no_br".to_string(),
        index: 0,
        ms_level: 1,
        retention_time_min: 1.0,
        polarity: Polarity::Positive,
        representation: SpectrumRepresentation::Centroid,
        tic: 108_780.0,
        base_peak_mz: Some(BR_THEORETICAL[0].0),
        base_peak_intensity: Some(100_000.0),
        precursor_mz: None,
        mz: vec![BR_THEORETICAL[0].0, BR_THEORETICAL[1].0],
        intensities: vec![100_000.0, 8_780.0],
    };
    let report = match_hrms_isotope_envelope(&no_br_spec, &BR_THEORETICAL, 5.0);
    assert!(!report.passed, "missing M+2 must fail: {}", report.summary);
    assert!(report.isotope_cosine < 0.80);

    // Spectrum shifted by +12 ppm must fail a ±5 ppm tolerance check.
    let shifted_spec = MsSpectrum {
        mz: BR_THEORETICAL.iter().map(|&(m, _)| m * (1.0 + 12e-6)).collect(),
        intensities: BR_THEORETICAL.iter().map(|&(_, i)| i * 1000.0).collect(),
        ..no_br_spec.clone()
    };
    let shifted_report = match_hrms_isotope_envelope(&shifted_spec, &BR_THEORETICAL, 5.0);
    assert!(!shifted_report.passed);
    assert_eq!(shifted_report.matched_peaks, 0);
    assert_eq!(shifted_report.monoisotopic_error_ppm, None);

    // Distorted M:M+2 intensity ratio (100:10 vs 100:97.3) must fail cosine threshold.
    let wrong_ratio_spec = MsSpectrum {
        mz: BR_THEORETICAL.iter().map(|&(m, _)| m).collect(),
        intensities: vec![100_000.0, 8_780.0, 10_000.0, 850.0],
        ..no_br_spec.clone()
    };
    let ratio_report = match_hrms_isotope_envelope(&wrong_ratio_spec, &BR_THEORETICAL, 5.0);
    assert!(!ratio_report.passed);
    assert!(ratio_report.isotope_cosine < 0.90);

    // Edge cases: empty theoretical peaks and invalid tolerances never panic.
    assert!(!match_hrms_isotope_envelope(&no_br_spec, &[], 5.0).passed);
    assert!(!match_hrms_isotope_envelope(&no_br_spec, &BR_THEORETICAL, 0.0).passed);
    assert!(!match_hrms_isotope_envelope(&no_br_spec, &BR_THEORETICAL, f64::NAN).passed);
    assert!(!match_hrms_isotope_envelope(&no_br_spec, &BR_THEORETICAL, -5.0).passed);
}

#[test]
fn rejects_xxe_doctype_entity_and_billion_laughs() {
    let xxe_internal = br#"<?xml version="1.0"?>
<!DOCTYPE mzML [
  <!ENTITY xxe SYSTEM "file:///etc/passwd">
]>
<mzML><run id="&xxe;"><spectrumList count="0"/></run></mzML>"#;
    assert!(MzmlRun::parse_bytes(xxe_internal).is_err());

    let billion_laughs = br#"<?xml version="1.0"?>
<!DOCTYPE lolz [
  <!ENTITY lol "lol">
  <!ENTITY lol2 "&lol;&lol;&lol;&lol;&lol;&lol;&lol;&lol;&lol;&lol;">
]>
<mzML><run id="&lol2;"><spectrumList count="0"/></run></mzML>"#;
    assert!(MzmlRun::parse_bytes(billion_laughs).is_err());

    let external_dtd = br#"<?xml version="1.0"?>
<!DOCTYPE mzML SYSTEM "http://evil.invalid/schema.dtd">
<mzML><run id="r"><spectrumList count="0"/></run></mzML>"#;
    assert!(MzmlRun::parse_bytes(external_dtd).is_err());

    let lowercase_entity = br#"<!doctype mzML [ <!entity a "b"> ]><mzML/>"#;
    assert!(MzmlRun::parse_bytes(lowercase_entity).is_err());

    // Undeclared custom entity inside attribute or element text must also fail.
    let unknown_attr_entity = br#"<mzML><run id="&secret;"><spectrumList count="0"/></run></mzML>"#;
    assert!(MzmlRun::parse_bytes(unknown_attr_entity).is_err());

    let unknown_text_entity = br#"<mzML><run id="ok"><note>&secret;</note></run></mzML>"#;
    assert!(MzmlRun::parse_bytes(unknown_text_entity).is_err());

    // Standard XML predefined entities and numeric references remain valid.
    let valid_entities =
        br#"<mzML><run id="A&amp;B &lt;1&gt; &#65; &#x42;"><spectrumList count="0"/></run></mzML>"#;
    let run = MzmlRun::parse_bytes(valid_entities).expect("predefined entities allowed");
    assert_eq!(run.run_id, "A&B <1> A B");
}

#[test]
fn rejects_zlib_bomb_exceeding_max_array_bytes() {
    // 24 MiB of zeros compresses to ~24 KiB in zlib, well above MAX_ARRAY_BYTES (16 MiB).
    let bomb_plain = vec![0u8; MAX_ARRAY_BYTES + 8 * 1024 * 1024];
    let mut enc = ZlibEncoder::new(Vec::new(), Compression::best());
    enc.write_all(&bomb_plain).unwrap();
    let compressed = enc.finish().unwrap();
    assert!(compressed.len() < 128 * 1024, "sanity: bomb payload is tiny");
    let bomb_b64 = BASE64_STANDARD.encode(&compressed);

    let xml = format!(
        r#"<?xml version="1.0" encoding="utf-8"?>
<mzML xmlns="http://psi.hupo.org/ms/mzml">
  <run id="bomb">
    <spectrumList count="1">
      <spectrum index="0" id="scan=1">
        <binaryDataArrayList count="1">
          <binaryDataArray>
            <cvParam accession="MS:1000514" name="m/z array"/>
            <cvParam accession="MS:1000523" name="64-bit float"/>
            <cvParam accession="MS:1000574" name="zlib compression"/>
            <binary>{bomb_b64}</binary>
          </binaryDataArray>
        </binaryDataArrayList>
      </spectrum>
    </spectrumList>
  </run>
</mzML>"#
    );

    let err = MzmlRun::parse_bytes(xml.as_bytes()).expect_err("zlib bomb must be rejected");
    assert!(
        matches!(err, SpectraIoError::TooLarge { max_bytes, .. } if max_bytes == MAX_ARRAY_BYTES),
        "expected TooLarge(MAX_ARRAY_BYTES), got {err:?}"
    );

    // Uncompressed base64 exceeding MAX_ARRAY_BYTES is also rejected prior to full allocation.
    let huge_b64 = "A".repeat(((MAX_ARRAY_BYTES + 16) / 3) * 4);
    let raw_xml = format!(
        r#"<mzML><run id="huge"><spectrumList count="1"><spectrum index="0" id="s0">
        <binaryDataArrayList count="1"><binaryDataArray>
          <cvParam accession="MS:1000514"/>
          <cvParam accession="MS:1000523"/>
          <cvParam accession="MS:1000576"/>
          <binary>{huge_b64}</binary>
        </binaryDataArray></binaryDataArrayList>
        </spectrum></spectrumList></run></mzML>"#
    );
    let raw_err = MzmlRun::parse_bytes(raw_xml.as_bytes()).expect_err("oversized raw array fails");
    assert!(
        matches!(raw_err, SpectraIoError::TooLarge { max_bytes, .. } if max_bytes == MAX_ARRAY_BYTES),
        "expected TooLarge(MAX_ARRAY_BYTES), got {raw_err:?}"
    );
}

#[test]
fn edge_cases_missing_file_out_of_order_rt_and_window_bounds() {
    // Non-existent path returns SpectraIoError::Io cleanly.
    let missing = std::env::temp_dir().join("bondsmith-nonexistent-mzml-file.mzML");
    let _ = std::fs::remove_file(&missing);
    assert!(matches!(MzmlRun::read(&missing), Err(SpectraIoError::Io { .. })));

    // Out-of-order RT scans still yield ascending TIC/EIC traces with exact integration.
    let xml = format!(
        r#"<mzML><run id="unordered"><spectrumList count="3">
        <spectrum index="0" id="s2">
          <cvParam accession="MS:1000511" value="1"/>
          <scanList><scan><cvParam accession="MS:1000016" value="3.0" unitName="minute"/></scan></scanList>
          <binaryDataArrayList>
            <binaryDataArray><cvParam accession="MS:1000514"/><cvParam accession="MS:1000523"/><cvParam accession="MS:1000576"/><binary>{mz}</binary></binaryDataArray>
            <binaryDataArray><cvParam accession="MS:1000515"/><cvParam accession="MS:1000523"/><cvParam accession="MS:1000576"/><binary>{y_edge}</binary></binaryDataArray>
          </binaryDataArrayList>
        </spectrum>
        <spectrum index="1" id="s0">
          <cvParam accession="MS:1000511" value="1"/>
          <scanList><scan><cvParam accession="MS:1000016" value="1.0" unitName="minute"/></scan></scanList>
          <binaryDataArrayList>
            <binaryDataArray><cvParam accession="MS:1000514"/><cvParam accession="MS:1000523"/><cvParam accession="MS:1000576"/><binary>{mz}</binary></binaryDataArray>
            <binaryDataArray><cvParam accession="MS:1000515"/><cvParam accession="MS:1000523"/><cvParam accession="MS:1000576"/><binary>{y_edge}</binary></binaryDataArray>
          </binaryDataArrayList>
        </spectrum>
        <spectrum index="2" id="s1">
          <cvParam accession="MS:1000511" value="1"/>
          <scanList><scan><cvParam accession="MS:1000016" value="2.0" unitName="minute"/></scan></scanList>
          <binaryDataArrayList>
            <binaryDataArray><cvParam accession="MS:1000514"/><cvParam accession="MS:1000523"/><cvParam accession="MS:1000576"/><binary>{mz}</binary></binaryDataArray>
            <binaryDataArray><cvParam accession="MS:1000515"/><cvParam accession="MS:1000523"/><cvParam accession="MS:1000576"/><binary>{y_mid}</binary></binaryDataArray>
          </binaryDataArrayList>
        </spectrum>
        </spectrumList></run></mzML>"#,
        mz = encode_f64_raw(&[220.957_25]), // [M+Na]+ adduct
        y_edge = encode_f64_raw(&[0.0]),
        y_mid = encode_f64_raw(&[200.0]),
    );
    let run = MzmlRun::parse_bytes(xml.as_bytes()).expect("unordered RT mzML parses");
    assert_eq!(run.tic.rt_min, vec![1.0, 2.0, 3.0]);
    assert_eq!(run.tic.apex_rt_min, Some(2.0));
    assert!((run.tic.total_area - 200.0).abs() < 1e-9);

    let eic = run.extract_eic(220.957_25, EicTolerance::Ppm(5.0));
    assert_eq!(eic.rt_min, vec![1.0, 2.0, 3.0]);
    assert!((eic.total_area - 200.0).abs() < 1e-9);

    // average_ms1_window handles inverted bounds, empty windows, and invalid bin sizes cleanly.
    assert_eq!(run.average_ms1_window(3.0, 1.0, 0.01).len(), 1);
    assert!(run.average_ms1_window(10.0, 12.0, 0.01).is_empty());
    assert!(run.average_ms1_window(1.0, 3.0, 0.0).is_empty());
    assert!(run.average_ms1_window(1.0, 3.0, f64::NAN).is_empty());
    assert!(run.ms1_at_rt(f64::NAN).is_none());
}

#[test]
fn rejects_malformed_base64_corrupt_zlib_truncated_and_non_finite_binaries() {
    let wrap = |precision: &str, compression: &str, mz_b64: &str, int_b64: &str| {
        format!(
            r#"<mzML><run id="t"><spectrumList count="1"><spectrum index="0" id="s0">
            <binaryDataArrayList count="2">
              <binaryDataArray>
                <cvParam accession="MS:1000514"/>
                <cvParam accession="{precision}"/>
                <cvParam accession="{compression}"/>
                <binary>{mz_b64}</binary>
              </binaryDataArray>
              <binaryDataArray>
                <cvParam accession="MS:1000515"/>
                <cvParam accession="{precision}"/>
                <cvParam accession="{compression}"/>
                <binary>{int_b64}</binary>
              </binaryDataArray>
            </binaryDataArrayList>
            </spectrum></spectrumList></run></mzML>"#
        )
    };

    // Malformed base64 characters & invalid padding/lengths.
    for bad_b64 in ["!!!not_base64!!!", "ABC", "AA===", "A=AA"] {
        let xml = wrap("MS:1000523", "MS:1000576", bad_b64, "");
        assert!(
            MzmlRun::parse_bytes(xml.as_bytes()).is_err(),
            "bad base64 {bad_b64:?} must fail"
        );
    }

    // Valid base64 but corrupt zlib stream.
    let corrupt_zlib_b64 = BASE64_STANDARD.encode(b"this is definitely not a zlib stream");
    let xml = wrap("MS:1000521", "MS:1000574", &corrupt_zlib_b64, "");
    assert!(MzmlRun::parse_bytes(xml.as_bytes()).is_err());

    // Truncated f32 binary (5 bytes is not a multiple of 4).
    let trunc_f32 = BASE64_STANDARD.encode([1u8, 2, 3, 4, 5]);
    let err = MzmlRun::parse_bytes(
        wrap("MS:1000521", "MS:1000576", &trunc_f32, &trunc_f32).as_bytes(),
    )
    .expect_err("truncated f32 must fail");
    assert!(matches!(err, SpectraIoError::Truncated { width: 4, .. }));

    // Truncated f64 binary (12 bytes is not a multiple of 8).
    let trunc_f64 = BASE64_STANDARD.encode([0u8; 12]);
    let err = MzmlRun::parse_bytes(
        wrap("MS:1000523", "MS:1000576", &trunc_f64, &trunc_f64).as_bytes(),
    )
    .expect_err("truncated f64 must fail");
    assert!(matches!(err, SpectraIoError::Truncated { width: 8, .. }));

    // Mismatched m/z vs intensity lengths.
    let one = encode_f64_raw(&[100.0]);
    let two = encode_f64_raw(&[100.0, 200.0]);
    assert!(
        MzmlRun::parse_bytes(wrap("MS:1000523", "MS:1000576", &one, &two).as_bytes()).is_err()
    );

    // Non-finite floats (NaN, Infinity) inside binary arrays.
    let nan_b64 = encode_f64_raw(&[f64::NAN]);
    let inf_b64 = encode_f64_raw(&[f64::INFINITY]);
    assert!(
        MzmlRun::parse_bytes(wrap("MS:1000523", "MS:1000576", &nan_b64, &one).as_bytes()).is_err()
    );
    assert!(
        MzmlRun::parse_bytes(wrap("MS:1000523", "MS:1000576", &one, &inf_b64).as_bytes()).is_err()
    );

    // Unsupported MS-Numpress compression must fail cleanly rather than mis-decode.
    assert!(
        MzmlRun::parse_bytes(wrap("MS:1000523", "MS:1002312", &one, &one).as_bytes()).is_err()
    );

    // Line-wrapped base64 with whitespace and empty zlib arrays remain valid.
    let wrapped_mz = format!("  {}\n  {}  ", &two[..8], &two[8..]);
    let ok = MzmlRun::parse_bytes(wrap("MS:1000523", "MS:1000576", &wrapped_mz, &two).as_bytes())
        .expect("whitespace-wrapped base64 parses");
    assert_eq!(ok.spectra[0].mz, vec![100.0, 200.0]);

    let empty_zlib = MzmlRun::parse_bytes(wrap("MS:1000521", "MS:1000574", "", "").as_bytes())
        .expect("empty zlib binary parses to 0 peaks");
    assert!(empty_zlib.spectra[0].mz.is_empty());
}

#[test]
fn rejects_excess_spectra_deep_nesting_and_malformed_xml_without_panicking() {
    // Exceed MAX_SPECTRA (20,001 tiny empty spectra).
    let mut many = String::with_capacity(MAX_SPECTRA * 24 + 128);
    many.push_str(r#"<mzML><run id="many"><spectrumList>"#);
    for _ in 0..=MAX_SPECTRA {
        many.push_str(r#"<spectrum id="s"/>"#);
    }
    many.push_str("</spectrumList></run></mzML>");
    assert!(MzmlRun::parse_bytes(many.as_bytes()).is_err());

    // Exceed MAX_XML_DEPTH.
    let mut deep = String::new();
    for _ in 0..=MAX_XML_DEPTH + 4 {
        deep.push_str("<a>");
    }
    for _ in 0..=MAX_XML_DEPTH + 4 {
        deep.push_str("</a>");
    }
    assert!(MzmlRun::parse_bytes(deep.as_bytes()).is_err());

    // Malformed XML / non-mzML / non-UTF-8 inputs must never panic.
    let adversarial: &[&[u8]] = &[
        b"",
        b"   \n\t  ",
        b"\xff\xfe\x00\x00",
        b"<foo><bar/></foo>",
        b"<mzML><run></mzML>",
        b"<mzML><run>",
        b"<mzML><!-- unterminated comment",
        b"<mzML><![CDATA[unterminated",
        b"<?xml version='1.0'",
        b"<mzML attr=\"unterminated>",
        b"<mzML attr=\"a<b\"/>",
        b"<mzML><run id=\"1\"x=\"2\"/></mzML>",
        b"<mzML/><extra/>",
        b"junk<mzML/>",
    ];
    for payload in adversarial {
        assert!(
            MzmlRun::parse_bytes(payload).is_err(),
            "adversarial payload {:?} should fail cleanly",
            String::from_utf8_lossy(payload)
        );
    }
}

#[test]
fn rejects_adversarial_referenceable_param_group_fanout_in_bounded_time_and_memory() {
    // Regression for AR-V05-1 P2-7: a single 256-param <referenceableParamGroup> referenced
    // thousands of times must NOT clone Vec<CvParam> per ref and must trip MAX_TOTAL_EXPANDED_PARAMS.
    let group_size = 256usize;
    let mut group_xml = String::from(r#"<referenceableParamGroup id="heavy">"#);
    group_xml.push_str(r#"<cvParam accession="MS:1000511" value="1"/>"#);
    group_xml.push_str(r#"<cvParam accession="MS:1000130"/>"#);
    for i in 2..group_size {
        group_xml.push_str(&format!(
            r#"<cvParam accession="MS:9999999" value="filler_{i}"/>"#
        ));
    }
    group_xml.push_str("</referenceableParamGroup>");

    // 1. Moderate fanout under the cap parses cleanly and quickly via shared Arc<[CvParam]>.
    let ok_refs = 200usize;
    let mut ok_xml = format!(
        r#"<mzML><referenceableParamGroupList>{group_xml}</referenceableParamGroupList><run id="ok"><spectrumList><spectrum index="0" id="s0">"#
    );
    for _ in 0..ok_refs {
        ok_xml.push_str(r#"<referenceableParamGroupRef ref="heavy"/>"#);
    }
    ok_xml.push_str("</spectrum></spectrumList></run></mzML>");
    let ok_run = MzmlRun::parse_bytes(ok_xml.as_bytes()).expect("moderate fanout parses");
    assert_eq!(ok_run.spectra.len(), 1);
    assert_eq!(ok_run.spectra[0].ms_level, 1);
    assert_eq!(ok_run.spectra[0].polarity, Polarity::Positive);

    // 2. Adversarial fanout exceeding MAX_TOTAL_EXPANDED_PARAMS fails fast.
    let bomb_refs = (MAX_TOTAL_EXPANDED_PARAMS / group_size) + 10;
    let mut bomb_xml = String::with_capacity(group_xml.len() + bomb_refs * 42 + 256);
    bomb_xml.push_str(r#"<mzML><referenceableParamGroupList>"#);
    bomb_xml.push_str(&group_xml);
    bomb_xml.push_str(r#"</referenceableParamGroupList><run id="bomb"><spectrumList><spectrum index="0" id="s0">"#);
    for _ in 0..bomb_refs {
        bomb_xml.push_str(r#"<referenceableParamGroupRef ref="heavy"/>"#);
    }
    bomb_xml.push_str("</spectrum></spectrumList></run></mzML>");

    let started = std::time::Instant::now();
    let err = MzmlRun::parse_bytes(bomb_xml.as_bytes())
        .expect_err("adversarial param-group fanout must be rejected");
    let elapsed = started.elapsed();
    assert!(
        err.to_string().contains("referenceableParamGroup"),
        "expected param-group expansion cap error, got: {err}"
    );
    assert!(
        elapsed < std::time::Duration::from_secs(2),
        "param-group fanout rejection should be fast, took {elapsed:?}"
    );
}

#[test]
fn rejects_nested_referenceable_param_group_ref_oom_bomb() {
    // Regression for RED-03 P0-1: nested <referenceableParamGroupRef> inside
    // <referenceableParamGroup> enabled exponential memory amplification.
    let big_val = "A".repeat(32 * 1024);
    let mut g1_refs = String::new();
    for _ in 0..16 {
        g1_refs.push_str(r#"<referenceableParamGroupRef ref="g0"/>"#);
    }
    let nested_bomb = format!(
        r#"<mzML>
          <referenceableParamGroupList>
            <referenceableParamGroup id="g0">
              <cvParam accession="MS:9999999" value="{big_val}"/>
            </referenceableParamGroup>
            <referenceableParamGroup id="g1">
              {g1_refs}
            </referenceableParamGroup>
          </referenceableParamGroupList>
          <run id="bomb"><spectrumList count="0"/></run>
        </mzML>"#
    );
    let err = MzmlRun::parse_bytes(nested_bomb.as_bytes())
        .expect_err("nested referenceableParamGroupRef must be rejected");
    assert!(
        err.to_string().contains("nested referenceableParamGroupRef"),
        "unexpected error: {err}"
    );

    // Even a reference to an unknown/forward group inside a param group must be rejected.
    let forward_ref = br#"<mzML>
      <referenceableParamGroupList>
        <referenceableParamGroup id="g0">
          <referenceableParamGroupRef ref="missing"/>
        </referenceableParamGroup>
      </referenceableParamGroupList>
      <run id="r"><spectrumList count="0"/></run>
    </mzML>"#;
    assert!(MzmlRun::parse_bytes(forward_ref).is_err());
}

#[test]
fn enforces_max_param_group_bytes_cap() {
    // Regression for RED-03 P1-1: oversized string values/unit names inside param groups
    // must be rejected before fanout can cause CPU/memory-bandwidth DoS.
    let huge_unit = "x".repeat(MAX_PARAM_GROUP_BYTES + 1024);
    let xml = format!(
        r#"<mzML>
          <referenceableParamGroupList>
            <referenceableParamGroup id="g_huge">
              <cvParam accession="MS:1000595" unitName="{huge_unit}"/>
            </referenceableParamGroup>
          </referenceableParamGroupList>
          <run id="r"><spectrumList count="0"/></run>
        </mzML>"#
    );
    let err = MzmlRun::parse_bytes(xml.as_bytes())
        .expect_err("oversized referenceableParamGroup metadata must fail");
    assert!(
        err.to_string().contains("referenceableParamGroup total bytes"),
        "unexpected error: {err}"
    );

    // Whitespace-padded values inside param groups are also bounded by MAX_PARAM_GROUP_BYTES.
    let padded = format!("{}1", " ".repeat(MAX_PARAM_GROUP_BYTES + 64));
    let padded_xml = format!(
        r#"<mzML>
          <referenceableParamGroupList>
            <referenceableParamGroup id="g_pad">
              <cvParam accession="MS:1000511" value="{padded}"/>
            </referenceableParamGroup>
          </referenceableParamGroupList>
          <run id="r"><spectrumList count="0"/></run>
        </mzML>"#
    );
    assert!(MzmlRun::parse_bytes(padded_xml.as_bytes()).is_err());
}

#[test]
fn sticky_unsupported_compression_rejects_numpress_followed_by_zlib_or_missing_width() {
    // Regression for RED-03 P1-2: MS-Numpress followed by zlib/no-compression must stay
    // Compression::Unsupported, and unsupported compression must be reported before missing width.
    let data_b64 = encode_f64_zlib(&[100.0, 200.0]);
    let raw_b64 = encode_f64_raw(&[100.0, 200.0]);

    let numpress_then_zlib = format!(
        r#"<mzML><run id="np"><spectrumList count="1"><spectrum index="0" id="s0">
          <binaryDataArrayList count="2">
            <binaryDataArray>
              <cvParam accession="MS:1000514"/>
              <cvParam accession="MS:1000523"/>
              <cvParam accession="MS:1002312"/>
              <cvParam accession="MS:1000574"/>
              <binary>{data_b64}</binary>
            </binaryDataArray>
            <binaryDataArray>
              <cvParam accession="MS:1000515"/>
              <cvParam accession="MS:1000523"/>
              <cvParam accession="MS:1000574"/>
              <binary>{data_b64}</binary>
            </binaryDataArray>
          </binaryDataArrayList>
        </spectrum></spectrumList></run></mzML>"#
    );
    let err = MzmlRun::parse_bytes(numpress_then_zlib.as_bytes())
        .expect_err("MS-Numpress followed by zlib must fail");
    assert!(
        err.to_string().contains("unsupported binaryDataArray compression"),
        "unexpected error: {err}"
    );

    let numpress_then_none = format!(
        r#"<mzML><run id="np2"><spectrumList count="1"><spectrum index="0" id="s0">
          <binaryDataArrayList count="1">
            <binaryDataArray>
              <cvParam accession="MS:1000514"/>
              <cvParam accession="MS:1000523"/>
              <cvParam accession="MS:1002313"/>
              <cvParam accession="MS:1000576"/>
              <binary>{raw_b64}</binary>
            </binaryDataArray>
          </binaryDataArrayList>
        </spectrum></spectrumList></run></mzML>"#
    );
    let err2 = MzmlRun::parse_bytes(numpress_then_none.as_bytes())
        .expect_err("MS-Numpress followed by no-compression must fail");
    assert!(err2.to_string().contains("unsupported binaryDataArray compression"));

    // Numpress without float precision CV must still report unsupported compression, not missing width.
    let numpress_no_width = format!(
        r#"<mzML><run id="np3"><spectrumList count="1"><spectrum index="0" id="s0">
          <binaryDataArrayList count="1">
            <binaryDataArray>
              <cvParam accession="MS:1000514"/>
              <cvParam accession="MS:1002314"/>
              <binary>{raw_b64}</binary>
            </binaryDataArray>
          </binaryDataArrayList>
        </spectrum></spectrumList></run></mzML>"#
    );
    let err3 = MzmlRun::parse_bytes(numpress_no_width.as_bytes())
        .expect_err("MS-Numpress without width must report unsupported compression");
    assert!(
        err3.to_string().contains("unsupported binaryDataArray compression"),
        "unexpected error: {err3}"
    );
}

#[test]
fn rt_unit_conversions_ms_hours_and_hour_overflow_rejection() {
    // Regression for RED-03 P1-3: UO:0000028 (ms) and UO:0000032 (hour) convert accurately,
    // and finite hour values that overflow * 60.0 to ±Inf are rejected cleanly.
    let valid_xml = format!(
        r#"<mzML><run id="units">
          <spectrumList count="2">
            <spectrum index="0" id="s_ms">
              <cvParam accession="MS:1000511" value="1"/>
              <scanList><scan>
                <cvParam accession="MS:1000016" value="120000.0" unitAccession="UO:0000028" unitName="millisecond"/>
              </scan></scanList>
            </spectrum>
            <spectrum index="1" id="s_hr">
              <cvParam accession="MS:1000511" value="1"/>
              <scanList><scan>
                <cvParam accession="MS:1000016" value="0.5" unitAccession="UO:0000032" unitName="hour"/>
              </scan></scanList>
            </spectrum>
          </spectrumList>
          <chromatogramList count="1">
            <chromatogram index="0" id="TIC">
              <cvParam accession="MS:1000235"/>
              <binaryDataArrayList count="2">
                <binaryDataArray>
                  <cvParam accession="MS:1000595" unitName="  HoUrS  "/>
                  <cvParam accession="MS:1000523"/>
                  <cvParam accession="MS:1000576"/>
                  <binary>{t_hr}</binary>
                </binaryDataArray>
                <binaryDataArray>
                  <cvParam accession="MS:1000515"/>
                  <cvParam accession="MS:1000523"/>
                  <cvParam accession="MS:1000576"/>
                  <binary>{y_hr}</binary>
                </binaryDataArray>
              </binaryDataArrayList>
            </chromatogram>
          </chromatogramList>
        </run></mzML>"#,
        t_hr = encode_f64_raw(&[0.25, 0.5]),
        y_hr = encode_f64_raw(&[10.0, 20.0]),
    );
    let run = MzmlRun::parse_bytes(valid_xml.as_bytes()).expect("ms and hour RT units parse");
    assert!((run.spectra[0].retention_time_min - 2.0).abs() < 1e-12);
    assert!((run.spectra[1].retention_time_min - 30.0).abs() < 1e-12);
    assert_eq!(run.tic.rt_min, vec![15.0, 30.0]);

    // Overflowing scan start time in hours -> Err.
    for attr in [
        r#"unitAccession="UO:0000032""#,
        r#"unitName="hour""#,
        r#"unitName="H""#,
    ] {
        let bad_scan = format!(
            r#"<mzML><run id="ov"><spectrumList count="1"><spectrum index="0" id="s0">
              <scanList><scan>
                <cvParam accession="MS:1000016" value="1e308" {attr}/>
              </scan></scanList>
            </spectrum></spectrumList></run></mzML>"#
        );
        assert!(
            MzmlRun::parse_bytes(bad_scan.as_bytes()).is_err(),
            "hour RT overflow with {attr} must fail"
        );
    }

    // Overflowing chromatogram time array in hours -> Err.
    let bad_chrom = format!(
        r#"<mzML><run id="ov_c"><chromatogramList count="1"><chromatogram index="0" id="TIC">
          <cvParam accession="MS:1000235"/>
          <binaryDataArrayList count="2">
            <binaryDataArray>
              <cvParam accession="MS:1000595" unitAccession="UO:0000032"/>
              <cvParam accession="MS:1000523"/>
              <cvParam accession="MS:1000576"/>
              <binary>{t_ov}</binary>
            </binaryDataArray>
            <binaryDataArray>
              <cvParam accession="MS:1000515"/>
              <cvParam accession="MS:1000523"/>
              <cvParam accession="MS:1000576"/>
              <binary>{y_ov}</binary>
            </binaryDataArray>
          </binaryDataArrayList>
        </chromatogram></chromatogramList></run></mzML>"#,
        t_ov = encode_f64_raw(&[1e308]),
        y_ov = encode_f64_raw(&[1.0]),
    );
    assert!(MzmlRun::parse_bytes(bad_chrom.as_bytes()).is_err());
}

#[test]
fn hrms_isotope_cosine_extreme_intensities_tol_overflow_and_negative_ppm_sign() {
    // Regression for RED-03 P1-4: normalize before squaring so extreme finite intensities never
    // overflow to NaN or underflow to 0.0, and huge tol_ppm never produces Inf ppm errors.
    let base_spec = |mz: Vec<f64>, intensities: Vec<f64>| MsSpectrum {
        id: "extreme".to_string(),
        index: 0,
        ms_level: 1,
        retention_time_min: 1.0,
        polarity: Polarity::Positive,
        representation: SpectrumRepresentation::Centroid,
        tic: 1.0,
        base_peak_mz: None,
        base_peak_intensity: None,
        precursor_mz: None,
        mz,
        intensities,
    };

    // 1. Huge observed intensities (1e200) vs normal theoretical (100.0).
    let huge_obs = base_spec(
        BR_THEORETICAL.iter().map(|&(m, _)| m).collect(),
        BR_THEORETICAL.iter().map(|&(_, i)| i * 1e200).collect(),
    );
    let r1 = match_hrms_isotope_envelope(&huge_obs, &BR_THEORETICAL, 5.0);
    assert!(r1.passed, "huge obs should pass: {}", r1.summary);
    assert!(r1.isotope_cosine.is_finite() && r1.isotope_cosine > 0.999_999);

    // 2. Huge BOTH observed (1e200) and theoretical (1e200) -> previously NaN!
    let huge_theo: Vec<(f64, f64)> = BR_THEORETICAL
        .iter()
        .map(|&(m, i)| (m, i * 1e200))
        .collect();
    let r2 = match_hrms_isotope_envelope(&huge_obs, &huge_theo, 5.0);
    assert!(r2.passed, "huge both should pass: {}", r2.summary);
    assert!(r2.isotope_cosine.is_finite() && r2.isotope_cosine > 0.999_999);
    assert!(r2.mean_abs_error_ppm.is_some_and(f64::is_finite));

    // 3. Tiny sub-underflow intensities (1e-200) -> previously 0.0!
    let tiny_obs = base_spec(
        BR_THEORETICAL.iter().map(|&(m, _)| m).collect(),
        BR_THEORETICAL.iter().map(|&(_, i)| i * 1e-200).collect(),
    );
    let tiny_theo: Vec<(f64, f64)> = BR_THEORETICAL
        .iter()
        .map(|&(m, i)| (m, i * 1e-200))
        .collect();
    let r3 = match_hrms_isotope_envelope(&tiny_obs, &tiny_theo, 5.0);
    assert!(r3.passed, "tiny intensities should pass: {}", r3.summary);
    assert!(r3.isotope_cosine.is_finite() && r3.isotope_cosine > 0.999_999);

    // 4. Huge tol_ppm never emits Some(f64::INFINITY) in mass_error_ppm or mass_error_mda.
    let extreme_mz_spec = base_spec(vec![1e305], vec![100.0]);
    let r4 = match_hrms_isotope_envelope(&extreme_mz_spec, &[(200.0, 100.0)], f64::MAX);
    assert_eq!(r4.matched_peaks, 0);
    assert!(r4.monoisotopic_error_ppm.is_none());
    let r5 = match_hrms_isotope_envelope(&extreme_mz_spec, &[(200.0, 100.0)], 1e308);
    assert_eq!(r5.matched_peaks, 0);
    assert!(r5.monoisotopic_error_ppm.is_none());

    // 5. Negative signed mass error (-1.5 ppm) preserves exact negative sign.
    let neg_drift = 1.0 - 1.5e-6;
    let neg_spec = base_spec(
        BR_THEORETICAL.iter().map(|&(m, _)| m * neg_drift).collect(),
        BR_THEORETICAL.iter().map(|&(_, i)| i * 500.0).collect(),
    );
    let r_neg = match_hrms_isotope_envelope(&neg_spec, &BR_THEORETICAL, 5.0);
    assert!(r_neg.passed);
    let mono_err = r_neg.monoisotopic_error_ppm.expect("mono matched");
    assert!((mono_err - (-1.5)).abs() < 1e-6, "got {mono_err}");
}

#[test]
fn mzml_p2_chromatogram_bounds_eic_tol_cumulative_cap_and_xml_hardening() {
    // P2-1: Mismatched ChromatogramTrace vector lengths and +Inf rt_min never panic or emit Inf.
    let mismatched = ChromatogramTrace {
        id: "bad".to_string(),
        kind: ChromatogramKind::Tic,
        rt_min: vec![0.0, 1.0, 2.0, 3.0],
        intensities: vec![0.0, 100.0],
        target_mz: None,
        apex_rt_min: None,
        apex_intensity: None,
        total_area: 0.0,
    };
    assert!((mismatched.integrate_window(0.0, 3.0) - 50.0).abs() < 1e-12);
    assert!(mismatched.fwhm_min().is_none());
    assert!(mismatched.main_peak().is_some());

    let inf_rt = ChromatogramTrace {
        id: "inf_rt".to_string(),
        kind: ChromatogramKind::Tic,
        rt_min: vec![0.0, 1.0, f64::INFINITY],
        intensities: vec![0.0, 100.0, 0.0],
        target_mz: None,
        apex_rt_min: Some(1.0),
        apex_intensity: Some(100.0),
        total_area: 0.0,
    };
    assert!(inf_rt.fwhm_min().is_none(), "fwhm_min must not return Some(Inf)");

    // P2-2: Negative or non-finite EicTolerance returns an empty trace.
    let run = MzmlRun::parse_bytes(build_brominated_elution_mzml().as_bytes()).unwrap();
    for bad_tol in [
        EicTolerance::Ppm(f64::NAN),
        EicTolerance::Ppm(f64::INFINITY),
        EicTolerance::Ppm(-5.0),
        EicTolerance::Da(f64::NAN),
        EicTolerance::Da(f64::INFINITY),
        EicTolerance::Da(-0.01),
    ] {
        let eic = run.extract_eic(BR_THEORETICAL[0].0, bad_tol);
        assert!(eic.is_empty(), "bad tolerance {bad_tol:?} should return empty EIC");
        assert_eq!(eic.total_area, 0.0);
    }

    // P2-3: Cumulative MAX_TOTAL_DECODED_BYTES charges widened f64 memory (f32 -> 2x).
    // 17 arrays of 16 MiB f32 = 272 MiB raw, but 544 MiB widened Vec<f64> > 512 MiB cap!
    let raw_f32_chunk = vec![0u8; MAX_ARRAY_BYTES];
    let mut enc = ZlibEncoder::new(Vec::new(), Compression::fast());
    enc.write_all(&raw_f32_chunk).unwrap();
    let chunk_b64 = BASE64_STANDARD.encode(enc.finish().unwrap());
    let mut cum_xml = String::from(r#"<mzML><run id="cum"><spectrumList>"#);
    for i in 0..9 {
        cum_xml.push_str(&format!(
            r#"<spectrum index="{i}" id="s{i}"><binaryDataArrayList>
              <binaryDataArray>
                <cvParam accession="MS:1000514"/>
                <cvParam accession="MS:1000521"/>
                <cvParam accession="MS:1000574"/>
                <binary>{chunk_b64}</binary>
              </binaryDataArray>
              <binaryDataArray>
                <cvParam accession="MS:1000515"/>
                <cvParam accession="MS:1000521"/>
                <cvParam accession="MS:1000574"/>
                <binary>{chunk_b64}</binary>
              </binaryDataArray>
            </binaryDataArrayList></spectrum>"#
        ));
    }
    cum_xml.push_str("</spectrumList></run></mzML>");
    let cum_err = MzmlRun::parse_bytes(cum_xml.as_bytes())
        .expect_err("widened f32 arrays exceeding MAX_TOTAL_DECODED_BYTES must fail");
    assert!(
        matches!(cum_err, SpectraIoError::TooLarge { max_bytes, .. } if max_bytes == MAX_TOTAL_DECODED_BYTES),
        "expected TooLarge(MAX_TOTAL_DECODED_BYTES), got {cum_err:?}"
    );

    // P2-4a: Self-closing tag at depth MAX_XML_DEPTH + 1 is rejected.
    let mut exact_plus_self = String::new();
    for _ in 0..MAX_XML_DEPTH {
        exact_plus_self.push_str("<a>");
    }
    exact_plus_self.push_str("<leaf/>");
    for _ in 0..MAX_XML_DEPTH {
        exact_plus_self.push_str("</a>");
    }
    assert!(MzmlRun::parse_bytes(exact_plus_self.as_bytes()).is_err());

    // P2-4b: xmlns:id does not shadow id attribute, and whitespace between xmlns & attr is required.
    let ns_ok = br#"<mzML xmlns="http://psi.hupo.org/ms/mzml"><run xmlns:id="http://evil.invalid" id="real_run"><spectrumList count="0"/></run></mzML>"#;
    let ns_run = MzmlRun::parse_bytes(ns_ok).expect("xmlns:id ignored cleanly");
    assert_eq!(ns_run.run_id, "real_run");
    let ns_missing_ws = br#"<mzML xmlns="http://a"version="1.1.0"><run id="r"/></mzML>"#;
    assert!(MzmlRun::parse_bytes(ns_missing_ws).is_err());

    // P2-4c: Nested container elements are rejected cleanly.
    for nested in [
        r#"<mzML><run id="r"><spectrumList><spectrum id="a"><spectrum id="b"/></spectrum></spectrumList></run></mzML>"#,
        r#"<mzML><run id="r"><spectrumList><spectrum id="a"><chromatogram id="c"/></spectrum></spectrumList></run></mzML>"#,
        r#"<mzML><run id="r"><spectrumList><spectrum id="a"><binaryDataArrayList><binaryDataArray><binaryDataArray/></binaryDataArray></binaryDataArrayList></spectrum></spectrumList></run></mzML>"#,
        r#"<mzML><referenceableParamGroupList><referenceableParamGroup id="a"><referenceableParamGroup id="b"/></referenceableParamGroup></referenceableParamGroupList><run id="r"/></mzML>"#,
    ] {
        assert!(
            MzmlRun::parse_bytes(nested.as_bytes()).is_err(),
            "nested container must be rejected: {nested}"
        );
    }
}

#[test]
fn vfy01_p1_1_rejects_large_digit_param_group_fanout_and_oversized_numeric_cv() {
    // Regression for VFY-01 P1-1: a single <referenceableParamGroup> holding a ~200 KiB
    // digit string (under MAX_PARAM_GROUP_BYTES = 256 KiB) referenced many times must trip
    // MAX_TOTAL_EXPANDED_BYTES (16 MiB) fast rather than parsing gigabytes of expanded digits,
    // and numeric CV parsers (parse_finite_f64 / parse::<u8>()) must reject strings > 128 bytes.
    let big_digits = format!("{}1", "0".repeat(200 * 1024));

    // 1. Non-numeric CV in param group referenced 100x (~20 MiB > 16 MiB, only 100 params << 1M):
    //    specifically exercises MAX_TOTAL_EXPANDED_BYTES in on_start_element("referenceableParamGroupRef").
    let ref_count = (MAX_TOTAL_EXPANDED_BYTES / big_digits.len()) + 5;
    let mut byte_fanout_xml = String::with_capacity(big_digits.len() + ref_count * 44 + 256);
    byte_fanout_xml.push_str(
        r#"<mzML><referenceableParamGroupList><referenceableParamGroup id="digits_non_num"><cvParam accession="MS:9999999" value=""#,
    );
    byte_fanout_xml.push_str(&big_digits);
    byte_fanout_xml.push_str(
        r#""/></referenceableParamGroup></referenceableParamGroupList><run id="fanout"><spectrumList><spectrum index="0" id="s0">"#,
    );
    for _ in 0..ref_count {
        byte_fanout_xml.push_str(r#"<referenceableParamGroupRef ref="digits_non_num"/>"#);
    }
    byte_fanout_xml.push_str("</spectrum></spectrumList></run></mzML>");

    let t0 = std::time::Instant::now();
    let err = MzmlRun::parse_bytes(byte_fanout_xml.as_bytes())
        .expect_err("large param-group byte fanout must fail");
    assert!(
        matches!(err, SpectraIoError::TooLarge { max_bytes, .. } if max_bytes == MAX_TOTAL_EXPANDED_BYTES),
        "expected TooLarge(MAX_TOTAL_EXPANDED_BYTES), got {err:?}"
    );
    assert!(
        t0.elapsed() < std::time::Duration::from_secs(1),
        "byte fanout rejection took {:?}",
        t0.elapsed()
    );

    // 2. Numeric CV (MS:1000511 ms level -> u8, MS:1000285 TIC -> f64) with 200 KiB digit string
    //    referenced many times fails immediately on both numeric length guard (>128) and byte cap.
    for (acc, label) in [("MS:1000511", "ms_level_u8"), ("MS:1000285", "tic_f64")] {
        let mut num_fanout_xml = String::with_capacity(big_digits.len() + ref_count * 44 + 256);
        num_fanout_xml.push_str(&format!(
            r#"<mzML><referenceableParamGroupList><referenceableParamGroup id="g_num"><cvParam accession="{acc}" value="{big_digits}"/></referenceableParamGroup></referenceableParamGroupList><run id="r"><spectrumList><spectrum index="0" id="s0">"#
        ));
        for _ in 0..ref_count {
            num_fanout_xml.push_str(r#"<referenceableParamGroupRef ref="g_num"/>"#);
        }
        num_fanout_xml.push_str("</spectrum></spectrumList></run></mzML>");

        let started = std::time::Instant::now();
        let num_err = MzmlRun::parse_bytes(num_fanout_xml.as_bytes())
            .expect_err("oversized numeric CV fanout must fail");
        assert!(
            num_err.to_string().contains("maximum length"),
            "{label}: expected numeric length guard error, got: {num_err}"
        );
        assert!(
            started.elapsed() < std::time::Duration::from_secs(1),
            "{label}: rejection took {:?}",
            started.elapsed()
        );
    }

    // 3. Direct 129-digit CV strings are rejected while 128-byte (or normal) numeric strings succeed.
    let len_129 = format!("{}1", "0".repeat(128));
    let direct_u8 = format!(
        r#"<mzML><run id="r"><spectrumList><spectrum index="0" id="s0"><cvParam accession="MS:1000511" value="{len_129}"/></spectrum></spectrumList></run></mzML>"#
    );
    assert!(MzmlRun::parse_bytes(direct_u8.as_bytes()).is_err());

    let direct_f64 = format!(
        r#"<mzML><run id="r"><spectrumList><spectrum index="0" id="s0"><cvParam accession="MS:1000285" value="{len_129}"/></spectrum></spectrumList></run></mzML>"#
    );
    assert!(MzmlRun::parse_bytes(direct_f64.as_bytes()).is_err());
}
