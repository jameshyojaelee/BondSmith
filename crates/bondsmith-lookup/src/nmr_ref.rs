use serde::{Deserialize, Serialize};

use crate::error::LookupError;
use crate::license_firewall::DataLicense;
use crate::privacy::{LookupPrivacyMode, validate_inchikey};
use crate::shards::{IsolatedShardManager, SHARD_OPEN_NMR_CC0_CCBY};

/// Standard reference overlay disclaimer displayed in `SpectraCanvas`.
pub const NMR_OVERLAY_DISCLAIMER: &str = "Reference literature peak stick overlay from open BMRB / CC BY 4.0 data; chemical shifts may vary with solvent, concentration, temperature, and field strength. Verify against experimental 1D/2D FID.";

/// Single reference NMR peak for 1-click `[Overlay on Active FID]` rendering.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct LitNmrPeak {
    pub ppm: f64,
    pub multiplicity: String,
    #[serde(default)]
    pub j_hz: Vec<f64>,
    pub integration: Option<f64>,
    pub assignment: Option<String>,
}

/// Complete reference NMR overlay specification ready for BondSmith's `SpectraCanvas`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct LitNmrOverlaySpec {
    pub spectrum_id: String,
    pub compound_name: String,
    pub inchikey: String,
    /// `"1H"` or `"13C"`.
    pub nucleus: String,
    pub solvent: String,
    pub frequency_mhz: f64,
    pub peaks: Vec<LitNmrPeak>,
    pub source_id: String,
    pub source_doi: String,
    pub license: DataLicense,
    pub attribution: String,
    pub overlay_disclaimer: String,
    /// Peak-list similarity score in `[0.0, 1.0]` when `target_peaks_ppm` is provided.
    pub match_score: Option<f64>,
}

/// Query parameters for [`lookup_reference_nmr`].
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct NmrRefLookupQuery {
    pub inchikey: Option<String>,
    pub compound_name: Option<String>,
    /// Optional nucleus filter: `"1H"` or `"13C"`.
    pub nucleus: Option<String>,
    /// Optional solvent filter (e.g. `"CDCl3"`, `"DMSO-d6"`).
    pub solvent: Option<String>,
    /// Optional list of observed chemical shifts (ppm) for peak-list similarity ranking.
    #[serde(default)]
    pub target_peaks_ppm: Vec<f64>,
    /// Tolerance in ppm for peak-list matching (defaults to `0.15` for `1H`, `1.5` for `13C`).
    pub ppm_tolerance: Option<f64>,
    pub limit: Option<usize>,
}

/// Response from [`lookup_reference_nmr`].
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct NmrRefLookupResponse {
    pub overlays: Vec<LitNmrOverlaySpec>,
    pub source_shard: String,
    pub privacy_mode_used: LookupPrivacyMode,
}

/// Lookup open `¹H` / `¹³C` reference NMR peak overlays from `open_nmr_cc0_ccby.sqlite`
/// (BMRB PD / CC BY 4.0 — strictly zero ODbL / NMRShiftDB2 / NP-MRD data!).
pub fn lookup_reference_nmr(
    shards: &IsolatedShardManager,
    query: &NmrRefLookupQuery,
) -> Result<NmrRefLookupResponse, LookupError> {
    let norm_ik = match query.inchikey.as_deref() {
        Some(raw) if !raw.trim().is_empty() => Some(validate_inchikey(raw)?),
        _ => None,
    };
    let norm_name = query
        .compound_name
        .as_deref()
        .map(|s| s.trim().to_ascii_lowercase())
        .filter(|s| !s.is_empty());
    let norm_nuc = query
        .nucleus
        .as_deref()
        .map(|s| s.trim().to_ascii_uppercase())
        .filter(|s| !s.is_empty());
    let norm_solv = query
        .solvent
        .as_deref()
        .map(|s| s.trim().to_ascii_lowercase())
        .filter(|s| !s.is_empty());

    let mut stmt = shards.open_nmr_cc0_ccby.prepare(
        "SELECT spectrum_id, compound_name, inchikey, connectivity_layer, nucleus, solvent,
                frequency_mhz, peaks_json, source_id, source_doi, license, attribution_tasl
         FROM reference_nmr_spectra",
    )?;

    let rows = stmt.query_map([], |row| {
        Ok((
            row.get::<_, String>(0)?,
            row.get::<_, String>(1)?,
            row.get::<_, String>(2)?,
            row.get::<_, String>(3)?,
            row.get::<_, String>(4)?,
            row.get::<_, String>(5)?,
            row.get::<_, f64>(6)?,
            row.get::<_, String>(7)?,
            row.get::<_, String>(8)?,
            row.get::<_, String>(9)?,
            row.get::<_, String>(10)?,
            row.get::<_, String>(11)?,
        ))
    })?;

    let mut overlays = Vec::new();
    for r in rows {
        let (
            spectrum_id,
            compound_name,
            inchikey,
            conn_layer,
            nucleus,
            solvent,
            frequency_mhz,
            peaks_json,
            source_id,
            source_doi,
            lic_raw,
            attribution,
        ) = r?;

        if let Some(ref ik) = norm_ik
            && inchikey != *ik
            && conn_layer != ik[0..14]
        {
            continue;
        }
        if let Some(ref nm) = norm_name
            && !compound_name.to_ascii_lowercase().contains(nm)
        {
            continue;
        }
        if let Some(ref nuc) = norm_nuc
            && nucleus.to_ascii_uppercase() != *nuc
        {
            continue;
        }
        if let Some(ref solv) = norm_solv
            && !solvent.to_ascii_lowercase().contains(solv)
        {
            continue;
        }

        let peaks: Vec<LitNmrPeak> = serde_json::from_str(&peaks_json)?;
        let match_score = if query.target_peaks_ppm.is_empty() {
            None
        } else {
            let tol = query.ppm_tolerance.unwrap_or_else(|| {
                if nucleus.eq_ignore_ascii_case("13C") {
                    1.5
                } else {
                    0.15
                }
            });
            let score = score_peak_overlap(&query.target_peaks_ppm, &peaks, tol);
            if score <= 0.0 && norm_ik.is_none() && norm_name.is_none() {
                continue;
            }
            Some(score)
        };

        overlays.push(LitNmrOverlaySpec {
            spectrum_id,
            compound_name,
            inchikey,
            nucleus,
            solvent,
            frequency_mhz,
            peaks,
            source_id,
            source_doi,
            license: DataLicense::parse_tag(&lic_raw),
            attribution,
            overlay_disclaimer: NMR_OVERLAY_DISCLAIMER.to_string(),
            match_score,
        });
    }

    overlays.sort_by(|a, b| {
        b.match_score
            .unwrap_or(-1.0)
            .total_cmp(&a.match_score.unwrap_or(-1.0))
            .then_with(|| a.compound_name.cmp(&b.compound_name))
            .then_with(|| a.nucleus.cmp(&b.nucleus))
    });

    if let Some(limit) = query.limit {
        overlays.truncate(limit);
    }

    Ok(NmrRefLookupResponse {
        overlays,
        source_shard: SHARD_OPEN_NMR_CC0_CCBY.to_string(),
        privacy_mode_used: shards.privacy_mode(),
    })
}

fn score_peak_overlap(target_ppm: &[f64], ref_peaks: &[LitNmrPeak], tol: f64) -> f64 {
    if target_ppm.is_empty() || ref_peaks.is_empty() {
        return 0.0;
    }
    let matched = target_ppm
        .iter()
        .filter(|&&tp| ref_peaks.iter().any(|rp| (rp.ppm - tp).abs() <= tol))
        .count();
    matched as f64 / target_ppm.len() as f64
}
