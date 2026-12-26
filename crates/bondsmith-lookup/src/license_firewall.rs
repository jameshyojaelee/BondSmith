use std::collections::BTreeMap;
use std::path::Path;

use serde::{Deserialize, Serialize};

use crate::error::LookupError;

/// Canonical license classification enforced by the BondSmith Legal Data Firewall.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum DataLicense {
    Cc0,
    UsGovPublicDomain,
    CcBy4,
    CcBySa3,
    CcBySa4,
    CcByNc,
    CcByNd,
    Odbl,
    AllRightsReserved,
    Unknown,
}

impl DataLicense {
    /// Canonical SPDX-like identifier string for metadata storage and UI badges.
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Cc0 => "CC0-1.0",
            Self::UsGovPublicDomain => "US-Gov-PD",
            Self::CcBy4 => "CC-BY-4.0",
            Self::CcBySa3 => "CC-BY-SA-3.0",
            Self::CcBySa4 => "CC-BY-SA-4.0",
            Self::CcByNc => "CC-BY-NC",
            Self::CcByNd => "CC-BY-ND",
            Self::Odbl => "ODbL-1.0",
            Self::AllRightsReserved => "All-Rights-Reserved",
            Self::Unknown => "Unknown",
        }
    }

    /// Parse a raw license string from bulk dumps, XML `<license>` tags, or SQLite metadata.
    pub fn parse_tag(raw: &str) -> Self {
        let norm = raw.trim().to_ascii_lowercase().replace(['_', ' '], "-");
        if norm.contains("odbl") || norm.contains("open-database-license") {
            return Self::Odbl;
        }
        if norm.contains("cc-by-nc") || norm.contains("by-nc") || norm.contains("noncommercial") {
            return Self::CcByNc;
        }
        if norm.contains("cc-by-nd") || norm.contains("by-nd") || norm.contains("noderivs") {
            return Self::CcByNd;
        }
        if norm.contains("cc-by-sa-4") || norm.contains("by-sa/4") || norm.contains("cc-by-sa-4.0")
        {
            return Self::CcBySa4;
        }
        if norm.contains("cc-by-sa-3") || norm.contains("by-sa/3") || norm.contains("cc-by-sa-3.0")
        {
            return Self::CcBySa3;
        }
        if norm.contains("cc-by-4")
            || norm.contains("cc-by")
            || norm.contains("by/4.0")
            || norm.contains("creative-commons-attribution")
        {
            return Self::CcBy4;
        }
        if norm.contains("cc0") || norm.contains("cc-zero") || norm.contains("publicdomain/zero") {
            return Self::Cc0;
        }
        if norm.contains("us-gov") || norm.contains("public-domain") || norm == "pd" {
            return Self::UsGovPublicDomain;
        }
        if norm.contains("all-rights-reserved") || norm.contains("proprietary") || norm == "copyright"
        {
            return Self::AllRightsReserved;
        }
        Self::Unknown
    }

    /// True if this license requires physical Collective Database isolation (`CC BY-SA`).
    pub fn is_share_alike(self) -> bool {
        matches!(self, Self::CcBySa3 | Self::CcBySa4)
    }

    /// True if this license permits direct clean-shard storage without ShareAlike isolation.
    pub fn is_permissive_clean(self) -> bool {
        matches!(self, Self::Cc0 | Self::UsGovPublicDomain | Self::CcBy4)
    }
}

/// Physical and legal isolation tier assigned by the License Firewall.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ShardIsolationTier {
    /// Clean permissive shards (`USPTO/Lowe CC0`, `OpenAlex CC0`, `SureChEMBL CC BY 4.0`, `BMRB`, scrubbed `Wikidata CC0`).
    GreenClean,
    /// Physically isolated read-only ShareAlike SQLite shards (`ORD CC BY-SA 4.0`, `ChEMBL CC BY-SA 3.0`).
    GreenIsolatedShareAlike,
    /// Metadata link-only (`CC0` DOI/title/journal pointers; zero procedure text or bulk re-hosting).
    YellowMetadataLinkOnly,
    /// Hard-banned at compile, ingestion, and runtime.
    HardRedBanned,
}

/// Deterministic decision returned by [`enforce_ingestion_policy`].
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct FirewallDecision {
    pub source: String,
    pub license: DataLicense,
    pub tier: ShardIsolationTier,
    pub allowed_to_store_body: bool,
    pub demoted_to_metadata_link_only: bool,
    pub strip_procedure_text: bool,
    pub target_shard_name: String,
    pub badge_label: String,
    pub reason: String,
}

/// Paywalled publishers whose full-text or SI PDFs are strictly hard-rejected.
const PAYWALLED_PUBLISHER_TOKENS: &[&str] = &[
    "acs",
    "american chemical society",
    "wiley",
    "elsevier",
    "rsc",
    "royal society of chemistry",
    "thieme",
    "springer nature paywalled",
];

fn normalize_source(source: &str) -> String {
    source.trim().to_ascii_lowercase()
}

fn is_paywalled_publisher(norm_source: &str) -> bool {
    PAYWALLED_PUBLISHER_TOKENS.iter().any(|tok| {
        if *tok == "acs" || *tok == "rsc" {
            // Avoid matching unrelated words containing "acs" or "rsc" as substrings.
            norm_source == *tok
                || norm_source.starts_with(&format!("{tok}_"))
                || norm_source.starts_with(&format!("{tok}-"))
                || norm_source.starts_with(&format!("{tok} "))
                || norm_source.contains(&format!(" {tok} "))
                || norm_source.ends_with(&format!(" {tok}"))
                || norm_source.contains(&format!("{tok}_si"))
                || norm_source.contains(&format!("{tok}_fulltext"))
        } else {
            norm_source.contains(tok)
        }
    })
}

fn is_organic_syntheses(norm_source: &str) -> bool {
    norm_source.contains("organic syntheses")
        || norm_source.contains("organic_syntheses")
        || norm_source.contains("orgsynth")
        || norm_source.contains("org. synth")
}

fn is_epmc_or_chemrxiv(norm_source: &str) -> bool {
    norm_source.contains("europe pmc")
        || norm_source.contains("europe_pmc")
        || norm_source.contains("europepmc")
        || norm_source.contains("epmc")
        || norm_source.contains("chemrxiv")
}

fn is_zinc(norm_source: &str) -> bool {
    norm_source.contains("zinc22") || norm_source == "zinc" || norm_source.starts_with("zinc_")
}

/// Enforce the BondSmith Legal Data Firewall on a candidate source/record.
///
/// - **Hard Red (returns `Err(LookupError::LicenseFirewallRejected)`)**:
///   - Bulk CAS Registry Numbers (`contains_bulk_cas_rn == true`, Wikidata `P231`, CAS Common Chemistry)
///   - `ODbL` (e.g. `NMRShiftDB2`)
///   - `NP-MRD` (`CC BY-NC 4.0`)
///   - Paywalled publisher full-text / SI PDFs (`ACS`, `Wiley`, `Elsevier`, `RSC`, `Thieme`)
///   - Unknown license with procedure/body text
/// - **Yellow (demoted to `YellowMetadataLinkOnly`, `allowed_to_store_body = false`, `strip_procedure_text = true`)**:
///   - `Organic Syntheses` (`AllRightsReserved` -> `[OrgSynth Checked — External DOI]` metadata link only)
///   - `Europe PMC OA` / `ChemRxiv` records tagged `CC BY-NC` or `CC BY-ND`
///   - `ZINC22` (no bulk re-hosting; use local BYOC `.sdf`/`.smi` loader)
/// - **Green Isolated ShareAlike (`GreenIsolatedShareAlike`)**:
///   - `ORD` (`CC BY-SA 4.0`) -> `ord_cc_by_sa_4.sqlite`
///   - `ChEMBL` (`CC BY-SA 3.0`) -> `chembl_cc_by_sa_3.sqlite`
/// - **Green Clean (`GreenClean`)**:
///   - `USPTO/Lowe` (`US-Gov-PD`/`CC0`), `OpenAlex` (`CC0`), `SureChEMBL` (`CC BY 4.0`), `BMRB`, scrubbed `Wikidata` (`CC0`)
pub fn enforce_ingestion_policy(
    source: &str,
    license: DataLicense,
    has_procedure_text: bool,
    contains_bulk_cas_rn: bool,
) -> Result<FirewallDecision, LookupError> {
    let norm = normalize_source(source);

    // 1. HARD RED: bulk CAS Registry Numbers (Wikidata P231, CAS Common Chemistry, etc.)
    if contains_bulk_cas_rn
        || norm.contains("cas_common_chemistry")
        || norm.contains("cas common chemistry")
        || norm.contains("cas-common")
        || norm.contains("wikidata_p231")
    {
        return Err(LookupError::LicenseFirewallRejected {
            source_name: source.to_string(),
            license: license.as_str().to_string(),
            reason: "Bulk CAS Registry Numbers (including Wikidata P231 and CAS Common Chemistry) are HARD RED; strip P231/CAS fields before ingestion and standardize on InChIKey/PubChem CID/ChEMBL ID/DOCDB/DOI.".to_string(),
        });
    }

    // 2. HARD RED: ODbL / NMRShiftDB2 banned from MIT core.
    if license == DataLicense::Odbl || norm.contains("nmrshiftdb") {
        return Err(LookupError::LicenseFirewallRejected {
            source_name: source.to_string(),
            license: license.as_str().to_string(),
            reason: "ODbL datasets (including NMRShiftDB2) are HARD RED and banned from BondSmith core shards.".to_string(),
        });
    }

    // 3. HARD RED: NP-MRD (CC BY-NC 4.0) banned from core.
    if norm.contains("np-mrd") || norm.contains("npmrd") || norm.contains("np_mrd") {
        return Err(LookupError::LicenseFirewallRejected {
            source_name: source.to_string(),
            license: license.as_str().to_string(),
            reason: "NP-MRD (CC BY-NC 4.0) is HARD RED and banned from BondSmith core shards."
                .to_string(),
        });
    }

    // 4. HARD RED: Paywalled publisher full-text / SI PDFs.
    if is_paywalled_publisher(&norm) {
        return Err(LookupError::LicenseFirewallRejected {
            source_name: source.to_string(),
            license: license.as_str().to_string(),
            reason: "Paywalled publisher full-text and Supporting Information PDFs (ACS, Wiley, Elsevier, RSC, Thieme) are HARD RED; store only CC0 OpenAlex DOI pointers.".to_string(),
        });
    }

    // 5. YELLOW: Organic Syntheses — NEVER ingest procedure text; demote to CC0 DOI pointer.
    if is_organic_syntheses(&norm) {
        return Ok(FirewallDecision {
            source: source.to_string(),
            license: DataLicense::AllRightsReserved,
            tier: ShardIsolationTier::YellowMetadataLinkOnly,
            allowed_to_store_body: false,
            demoted_to_metadata_link_only: true,
            strip_procedure_text: true,
            target_shard_name: "openalex_cc0_meta.sqlite".to_string(),
            badge_label: "[OrgSynth Checked — External DOI]".to_string(),
            reason: if has_procedure_text {
                "Organic Syntheses procedure text stripped; demoted to CC0 DOI metadata link-only."
                    .to_string()
            } else {
                "Organic Syntheses metadata pointer allowed as external DOI link-only.".to_string()
            },
        });
    }

    // 6. YELLOW: ZINC22 — no bulk re-hosting; direct to BYOC .sdf/.smi local loader.
    if is_zinc(&norm) {
        return Ok(FirewallDecision {
            source: source.to_string(),
            license,
            tier: ShardIsolationTier::YellowMetadataLinkOnly,
            allowed_to_store_body: false,
            demoted_to_metadata_link_only: true,
            strip_procedure_text: true,
            target_shard_name: "byoc_user_catalog.sqlite".to_string(),
            badge_label: "[BYOC Local Catalog Only]".to_string(),
            reason: "ZINC22 bulk re-hosting is disabled; load catalogs via local BYOC .sdf/.smi."
                .to_string(),
        });
    }

    // 7. YELLOW: Europe PMC OA & ChemRxiv record-level license filtering.
    if is_epmc_or_chemrxiv(&norm) {
        match license {
            DataLicense::Cc0 | DataLicense::UsGovPublicDomain | DataLicense::CcBy4 => {
                return Ok(FirewallDecision {
                    source: source.to_string(),
                    license,
                    tier: ShardIsolationTier::GreenClean,
                    allowed_to_store_body: true,
                    demoted_to_metadata_link_only: false,
                    strip_procedure_text: false,
                    target_shard_name: "openalex_cc0_meta.sqlite".to_string(),
                    badge_label: format!("[{} OA]", license.as_str()),
                    reason: "Record-level XML/API license verified permissive (CC0/CC BY)."
                        .to_string(),
                });
            }
            DataLicense::CcBySa3 | DataLicense::CcBySa4 => {
                return Ok(FirewallDecision {
                    source: source.to_string(),
                    license,
                    tier: ShardIsolationTier::GreenIsolatedShareAlike,
                    allowed_to_store_body: true,
                    demoted_to_metadata_link_only: false,
                    strip_procedure_text: false,
                    target_shard_name: "ord_cc_by_sa_4.sqlite".to_string(),
                    badge_label: format!("[{} Isolated SA]", license.as_str()),
                    reason: "Record-level XML/API license is ShareAlike; routed to isolated read-only SA shard.".to_string(),
                });
            }
            DataLicense::CcByNc
            | DataLicense::CcByNd
            | DataLicense::AllRightsReserved
            | DataLicense::Unknown => {
                return Ok(FirewallDecision {
                    source: source.to_string(),
                    license,
                    tier: ShardIsolationTier::YellowMetadataLinkOnly,
                    allowed_to_store_body: false,
                    demoted_to_metadata_link_only: true,
                    strip_procedure_text: true,
                    target_shard_name: "openalex_cc0_meta.sqlite".to_string(),
                    badge_label: "[OpenAlex CC0 — External DOI]".to_string(),
                    reason: format!(
                        "Record license '{}' is NC/ND/restricted; full text stripped and demoted to CC0 DOI link.",
                        license.as_str()
                    ),
                });
            }
            DataLicense::Odbl => unreachable!("ODbL rejected earlier"),
        }
    }

    // 8. General license policy for all other sources.
    match license {
        DataLicense::Cc0 | DataLicense::UsGovPublicDomain | DataLicense::CcBy4 => {
            let target_shard = if norm.contains("uspto") || norm.contains("lowe") {
                "uspto_cc0.sqlite"
            } else if norm.contains("surechembl") {
                "surechembl_cc_by_4.sqlite"
            } else if norm.contains("bmrb") || norm.contains("nmr") {
                "open_nmr_cc0_ccby.sqlite"
            } else {
                "openalex_cc0_meta.sqlite"
            };
            Ok(FirewallDecision {
                source: source.to_string(),
                license,
                tier: ShardIsolationTier::GreenClean,
                allowed_to_store_body: true,
                demoted_to_metadata_link_only: false,
                strip_procedure_text: false,
                target_shard_name: target_shard.to_string(),
                badge_label: format!("[{}]", license.as_str()),
                reason: "Permissive Green Clean shard eligible.".to_string(),
            })
        }
        DataLicense::CcBySa4 => Ok(FirewallDecision {
            source: source.to_string(),
            license,
            tier: ShardIsolationTier::GreenIsolatedShareAlike,
            allowed_to_store_body: true,
            demoted_to_metadata_link_only: false,
            strip_procedure_text: false,
            target_shard_name: "ord_cc_by_sa_4.sqlite".to_string(),
            badge_label: "[CC-BY-SA-4.0 Isolated]".to_string(),
            reason: "CC BY-SA 4.0 routed to physically isolated read-only ORD shard (Collective Database Isolation).".to_string(),
        }),
        DataLicense::CcBySa3 => Ok(FirewallDecision {
            source: source.to_string(),
            license,
            tier: ShardIsolationTier::GreenIsolatedShareAlike,
            allowed_to_store_body: true,
            demoted_to_metadata_link_only: false,
            strip_procedure_text: false,
            target_shard_name: "chembl_cc_by_sa_3.sqlite".to_string(),
            badge_label: "[CC-BY-SA-3.0 Isolated]".to_string(),
            reason: "CC BY-SA 3.0 routed to physically isolated read-only ChEMBL shard (Collective Database Isolation).".to_string(),
        }),
        DataLicense::CcByNc | DataLicense::CcByNd => {
            if has_procedure_text {
                Ok(FirewallDecision {
                    source: source.to_string(),
                    license,
                    tier: ShardIsolationTier::YellowMetadataLinkOnly,
                    allowed_to_store_body: false,
                    demoted_to_metadata_link_only: true,
                    strip_procedure_text: true,
                    target_shard_name: "openalex_cc0_meta.sqlite".to_string(),
                    badge_label: "[Metadata Link-Only — External DOI]".to_string(),
                    reason: format!(
                        "{} prohibits commercial redistribution of full text; stripped and demoted to DOI link-only.",
                        license.as_str()
                    ),
                })
            } else {
                Ok(FirewallDecision {
                    source: source.to_string(),
                    license,
                    tier: ShardIsolationTier::YellowMetadataLinkOnly,
                    allowed_to_store_body: false,
                    demoted_to_metadata_link_only: true,
                    strip_procedure_text: true,
                    target_shard_name: "openalex_cc0_meta.sqlite".to_string(),
                    badge_label: "[Metadata Link-Only — External DOI]".to_string(),
                    reason: "NC/ND source restricted to CC0 bibliographic metadata pointer."
                        .to_string(),
                })
            }
        }
        DataLicense::AllRightsReserved | DataLicense::Unknown => {
            Err(LookupError::LicenseFirewallRejected {
                source_name: source.to_string(),
                license: license.as_str().to_string(),
                reason: "Unverified or All-Rights-Reserved source cannot be ingested into BondSmith shards.".to_string(),
            })
        }
        DataLicense::Odbl => unreachable!("ODbL rejected earlier"),
    }
}

/// Raw ingestion record carrying open primary IDs, provenance, and optional raw metadata fields.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct ProvenanceRecord {
    pub source: String,
    pub license: DataLicense,
    pub attribution_tasl: String,
    pub doi_or_patent: String,
    pub inchikey: Option<String>,
    pub pubchem_cid: Option<u64>,
    pub chembl_id: Option<String>,
    pub docdb_family_id: Option<String>,
    /// Arbitrary upstream key-value metadata (e.g. Wikidata claims or dump columns).
    #[serde(default)]
    pub extra_identifiers: BTreeMap<String, String>,
}

/// Audit summary returned by [`strip_banned_identifiers`].
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct IdentifierStripAudit {
    pub stripped_keys: Vec<String>,
    pub clean_provenance_valid: bool,
    pub missing_provenance_fields: Vec<String>,
    pub primary_open_ids_present: Vec<String>,
}

/// Returns true if `value` matches the standard CAS Registry Number syntax (`2-7 digits - 2 digits - 1 check digit`).
pub fn looks_like_cas_rn(value: &str) -> bool {
    let trimmed = value.trim();
    let parts: Vec<&str> = trimmed.split('-').collect();
    if parts.len() != 3 {
        return false;
    }
    let (p1, p2, p3) = (parts[0], parts[1], parts[2]);
    (2..=7).contains(&p1.len())
        && p2.len() == 2
        && p3.len() == 1
        && p1.bytes().all(|b| b.is_ascii_digit())
        && p2.bytes().all(|b| b.is_ascii_digit())
        && p3.bytes().all(|b| b.is_ascii_digit())
}

fn is_banned_identifier_key(key: &str) -> bool {
    let k = key.trim().to_ascii_lowercase();
    k == "p231"
        || k == "wikidata_p231"
        || k == "cas"
        || k == "cas_rn"
        || k == "casrn"
        || k == "cas_number"
        || k == "cas_registry_number"
        || k.contains("p231")
        || k.starts_with("cas_")
        || k.ends_with("_cas")
}

/// Removes any banned proprietary identifiers (`wikidata_p231`, `P231`, bulk CAS RN keys/values)
/// from `record` and audits clean provenance (`source`, `license`, `attribution_tasl`, `doi_or_patent`).
pub fn strip_banned_identifiers(record: &mut ProvenanceRecord) -> IdentifierStripAudit {
    let mut stripped_keys = Vec::new();
    let keys_to_remove: Vec<String> = record
        .extra_identifiers
        .iter()
        .filter(|(k, v)| is_banned_identifier_key(k) || looks_like_cas_rn(v))
        .map(|(k, _)| k.clone())
        .collect();

    for key in keys_to_remove {
        record.extra_identifiers.remove(&key);
        stripped_keys.push(key);
    }

    let mut missing_provenance_fields = Vec::new();
    if record.source.trim().is_empty() {
        missing_provenance_fields.push("source".to_string());
    }
    if matches!(
        record.license,
        DataLicense::Unknown | DataLicense::Odbl | DataLicense::AllRightsReserved
    ) {
        missing_provenance_fields.push("license".to_string());
    }
    if record.attribution_tasl.trim().is_empty() {
        missing_provenance_fields.push("attribution_tasl".to_string());
    }
    if record.doi_or_patent.trim().is_empty() {
        missing_provenance_fields.push("doi_or_patent".to_string());
    }

    let mut primary_open_ids_present = Vec::new();
    if record
        .inchikey
        .as_deref()
        .is_some_and(|s| !s.trim().is_empty())
    {
        primary_open_ids_present.push("inchikey".to_string());
    }
    if record.pubchem_cid.is_some() {
        primary_open_ids_present.push("pubchem_cid".to_string());
    }
    if record
        .chembl_id
        .as_deref()
        .is_some_and(|s| !s.trim().is_empty())
    {
        primary_open_ids_present.push("chembl_id".to_string());
    }
    if record
        .docdb_family_id
        .as_deref()
        .is_some_and(|s| !s.trim().is_empty())
    {
        primary_open_ids_present.push("docdb_family_id".to_string());
    }
    if !record.doi_or_patent.trim().is_empty() {
        primary_open_ids_present.push("doi_or_patent".to_string());
    }

    IdentifierStripAudit {
        stripped_keys,
        clean_provenance_valid: missing_provenance_fields.is_empty(),
        missing_provenance_fields,
        primary_open_ids_present,
    }
}

/// Validates that all named SQLite shard paths are physically distinct files so ShareAlike
/// shards (`ord_cc_by_sa_4.sqlite`, `chembl_cc_by_sa_3.sqlite`), clean shards, and user BYOC
/// shards are never merged into the same SQLite database file.
pub fn verify_physical_shard_separation(named_paths: &[(&str, &Path)]) -> Result<(), LookupError> {
    for i in 0..named_paths.len() {
        for j in (i + 1)..named_paths.len() {
            let (name_a, path_a) = named_paths[i];
            let (name_b, path_b) = named_paths[j];
            let canon_a = path_a
                .canonicalize()
                .unwrap_or_else(|_| path_a.to_path_buf());
            let canon_b = path_b
                .canonicalize()
                .unwrap_or_else(|_| path_b.to_path_buf());
            if canon_a == canon_b {
                return Err(LookupError::ShardIsolationViolation {
                    message: format!(
                        "Shards '{}' and '{}' resolve to the same physical SQLite file '{}'; Collective Database Isolation requires physically separate SQLite files.",
                        name_a,
                        name_b,
                        canon_a.display()
                    ),
                });
            }
        }
    }
    Ok(())
}
