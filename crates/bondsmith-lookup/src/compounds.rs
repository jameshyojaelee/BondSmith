use std::collections::BTreeSet;

use rusqlite::params;
use serde::{Deserialize, Serialize};

use crate::byoc::ByocCatalogEntry;
use crate::error::LookupError;
use crate::license_firewall::DataLicense;
use crate::privacy::{LookupPrivacyMode, validate_inchikey};
use crate::shards::IsolatedShardManager;

/// Query for [`lookup_compound_novelty`].
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CompoundLookupQuery {
    pub inchikey: Option<String>,
    pub smiles: Option<String>,
    pub name: Option<String>,
    /// Match on 14-char InChIKey connectivity layer (`InChIKey[0..14]`) for tautomer/salt/stereo-agnostic prior art.
    #[serde(default = "default_true")]
    pub include_connectivity_layer_matches: bool,
    /// Query attached local BYOC `.sdf`/`.smi` catalog handle if present (never mixed with ShareAlike!).
    #[serde(default = "default_true")]
    pub include_byoc: bool,
    /// Query physically isolated `chembl_cc_by_sa_3.sqlite` shard (default `true`).
    #[serde(default = "default_true")]
    pub include_chembl_share_alike: bool,
}

impl Default for CompoundLookupQuery {
    fn default() -> Self {
        Self {
            inchikey: None,
            smiles: None,
            name: None,
            include_connectivity_layer_matches: true,
            include_byoc: true,
            include_chembl_share_alike: true,
        }
    }
}

fn default_true() -> bool {
    true
}

/// Novelty determination across local patent and open chemistry shards.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum NoveltyStatus {
    ExactPriorArtFound,
    ConnectivityLayerMatchOnly,
    NoLocalPriorArtFound,
}

/// Patent prior-art hit from `surechembl_cc_by_4.sqlite` (`CC BY 4.0`).
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct PatentCompoundHit {
    pub record_id: String,
    pub inchikey: String,
    pub connectivity_layer: String,
    pub match_type: String,
    pub preferred_name: String,
    pub surechembl_id: String,
    pub pubchem_cid: Option<u64>,
    pub docdb_family_id: String,
    pub patent_id: String,
    pub priority_year: i32,
    pub patent_family_count: usize,
    pub license: DataLicense,
    pub attribution_tasl: String,
}

/// Bioactivity & clinical phase summary from physically isolated `chembl_cc_by_sa_3.sqlite` (`CC BY-SA 3.0`).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ChemblBioactiveSummary {
    pub chembl_id: String,
    pub inchikey: String,
    pub preferred_name: String,
    pub max_phase: f64,
    pub target_count: usize,
    pub bioactivity_count: usize,
    pub top_target_summary: String,
    pub pubchem_cid: Option<u64>,
    pub license: DataLicense,
    pub license_badge: String,
    pub attribution_tasl: String,
}

/// External compound identifier link (strictly open IDs: PubChem CID, ChEMBL ID, SureChEMBL, DOI — NEVER CAS RN).
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
pub struct ExternalCompoundLink {
    pub id_type: String,
    pub identifier: String,
    pub url: String,
}

/// Unified novelty & bioactivity response from [`lookup_compound_novelty`].
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CompoundLookupResponse {
    pub query_inchikey: Option<String>,
    pub connectivity_layer: Option<String>,
    pub exact_match: bool,
    pub novelty_status: NoveltyStatus,
    pub patent_family_count: usize,
    pub earliest_priority_year: Option<i32>,
    pub surechembl_hits: Vec<PatentCompoundHit>,
    pub uspto_reaction_count: usize,
    pub chembl_summary: Option<ChemblBioactiveSummary>,
    pub byoc_hits: Vec<ByocCatalogEntry>,
    pub external_links: Vec<ExternalCompoundLink>,
    pub privacy_mode_used: LookupPrivacyMode,
}

/// Lookup compound novelty, patent family priority, USPTO reaction occurrences, ChEMBL bioactivity
/// (`CC BY-SA 3.0` isolated shard), and optional local BYOC catalog entries.
pub fn lookup_compound_novelty(
    shards: &IsolatedShardManager,
    query: &CompoundLookupQuery,
) -> Result<CompoundLookupResponse, LookupError> {
    let validated_ik = match query.inchikey.as_deref() {
        Some(raw) if !raw.trim().is_empty() => Some(validate_inchikey(raw)?),
        _ => None,
    };

    // If no InChIKey was passed, attempt resolution via name or SMILES in SureChEMBL/ChEMBL.
    let resolved_ik = if validated_ik.is_some() {
        validated_ik
    } else {
        resolve_inchikey_from_name_or_smiles(shards, query.name.as_deref(), query.smiles.as_deref())?
    };

    let conn_layer = resolved_ik.as_deref().map(|ik| ik[0..14].to_string());

    // 1. SureChEMBL CC BY 4.0 patent novelty lookup
    let mut surechembl_hits = Vec::new();
    if let Some(ref ik) = resolved_ik {
        let mut stmt = shards.surechembl_cc_by_4.prepare(
            "SELECT record_id, inchikey, connectivity_layer, preferred_name, surechembl_id,
                    pubchem_cid, docdb_family_id, patent_id, priority_year, patent_family_count,
                    license, attribution_tasl
             FROM patent_compounds
             WHERE inchikey = ?1 OR (?2 = 1 AND connectivity_layer = ?3)
             ORDER BY (CASE WHEN inchikey = ?1 THEN 0 ELSE 1 END), priority_year ASC",
        )?;
        let include_conn = if query.include_connectivity_layer_matches {
            1
        } else {
            0
        };
        let rows = stmt.query_map(params![ik, include_conn, &ik[0..14]], |row| {
            let hit_ik: String = row.get(1)?;
            let lic_raw: String = row.get(10)?;
            let cid: Option<i64> = row.get(5)?;
            Ok(PatentCompoundHit {
                record_id: row.get(0)?,
                match_type: if hit_ik == *ik {
                    "exact_inchikey".to_string()
                } else {
                    "connectivity_layer".to_string()
                },
                inchikey: hit_ik,
                connectivity_layer: row.get(2)?,
                preferred_name: row.get(3)?,
                surechembl_id: row.get(4)?,
                pubchem_cid: cid.map(|v| v as u64),
                docdb_family_id: row.get(6)?,
                patent_id: row.get(7)?,
                priority_year: row.get(8)?,
                patent_family_count: row.get::<_, i64>(9)? as usize,
                license: DataLicense::parse_tag(&lic_raw),
                attribution_tasl: row.get(11)?,
            })
        })?;
        for r in rows {
            surechembl_hits.push(r?);
        }
    }

    // 2. USPTO CC0 reaction occurrences (distinct DOCDB families citing this compound)
    let uspto_reaction_count = if let Some(ref conn) = conn_layer {
        let pattern = format!("%{conn}%");
        let cnt: i64 = shards.uspto_cc0.query_row(
            "SELECT COUNT(DISTINCT docdb_family_id) FROM reactions
             WHERE product_inchikey LIKE ?1 OR reactant_inchikeys LIKE ?1",
            params![pattern],
            |r| r.get(0),
        )?;
        cnt as usize
    } else {
        0
    };

    // 3. Physically isolated ChEMBL CC BY-SA 3.0 bioactive summary
    let chembl_summary = if query.include_chembl_share_alike
        && let Some(ref ik) = resolved_ik
    {
        let include_conn = if query.include_connectivity_layer_matches {
            1
        } else {
            0
        };
        let mut stmt = shards.chembl_cc_by_sa_3.prepare(
            "SELECT chembl_id, inchikey, preferred_name, max_phase, target_count,
                    bioactivity_count, top_target_summary, pubchem_cid, license, attribution_tasl
             FROM chembl_compounds
             WHERE inchikey = ?1 OR (?2 = 1 AND connectivity_layer = ?3)
             ORDER BY (CASE WHEN inchikey = ?1 THEN 0 ELSE 1 END), max_phase DESC, target_count DESC
             LIMIT 1",
        )?;
        let mut rows = stmt.query_map(params![ik, include_conn, &ik[0..14]], |row| {
            let cid: Option<i64> = row.get(7)?;
            let lic_raw: String = row.get(8)?;
            Ok(ChemblBioactiveSummary {
                chembl_id: row.get(0)?,
                inchikey: row.get(1)?,
                preferred_name: row.get(2)?,
                max_phase: row.get(3)?,
                target_count: row.get::<_, i64>(4)? as usize,
                bioactivity_count: row.get::<_, i64>(5)? as usize,
                top_target_summary: row.get(6)?,
                pubchem_cid: cid.map(|v| v as u64),
                license: DataLicense::parse_tag(&lic_raw),
                license_badge: "CC BY-SA 3.0 (Isolated)".to_string(),
                attribution_tasl: row.get(9)?,
            })
        })?;
        rows.next().transpose()?
    } else {
        None
    };

    // 4. Optional local BYOC catalog handle (strictly isolated from ShareAlike!)
    let byoc_hits = if query.include_byoc
        && let Some(byoc) = shards.byoc()
    {
        byoc.lookup(
            resolved_ik.as_deref(),
            if query.include_connectivity_layer_matches {
                conn_layer.as_deref()
            } else {
                None
            },
            query.smiles.as_deref(),
        )?
    } else {
        Vec::new()
    };

    // Aggregate novelty metrics & external open links (ZERO CAS RN!).
    let exact_match = surechembl_hits
        .iter()
        .any(|h| h.match_type == "exact_inchikey")
        || chembl_summary
            .as_ref()
            .zip(resolved_ik.as_ref())
            .is_some_and(|(c, ik)| c.inchikey == *ik);

    let novelty_status = if exact_match {
        NoveltyStatus::ExactPriorArtFound
    } else if !surechembl_hits.is_empty() || chembl_summary.is_some() || uspto_reaction_count > 0 {
        NoveltyStatus::ConnectivityLayerMatchOnly
    } else {
        NoveltyStatus::NoLocalPriorArtFound
    };

    let patent_family_count: usize = surechembl_hits.iter().map(|h| h.patent_family_count).sum();
    let earliest_priority_year = surechembl_hits.iter().map(|h| h.priority_year).min();

    let mut link_set = BTreeSet::new();
    for hit in &surechembl_hits {
        link_set.insert(ExternalCompoundLink {
            id_type: "SureChEMBL".to_string(),
            identifier: hit.surechembl_id.clone(),
            url: format!("https://www.surechembl.org/chemical/{}", hit.surechembl_id),
        });
        if let Some(cid) = hit.pubchem_cid {
            link_set.insert(ExternalCompoundLink {
                id_type: "PubChem CID".to_string(),
                identifier: cid.to_string(),
                url: format!("https://pubchem.ncbi.nlm.nih.gov/compound/{cid}"),
            });
        }
    }
    if let Some(ref c) = chembl_summary {
        link_set.insert(ExternalCompoundLink {
            id_type: "ChEMBL ID".to_string(),
            identifier: c.chembl_id.clone(),
            url: format!("https://www.ebi.ac.uk/chembl/compound_report_card/{}/", c.chembl_id),
        });
        if let Some(cid) = c.pubchem_cid {
            link_set.insert(ExternalCompoundLink {
                id_type: "PubChem CID".to_string(),
                identifier: cid.to_string(),
                url: format!("https://pubchem.ncbi.nlm.nih.gov/compound/{cid}"),
            });
        }
    }

    Ok(CompoundLookupResponse {
        query_inchikey: resolved_ik,
        connectivity_layer: conn_layer,
        exact_match,
        novelty_status,
        patent_family_count,
        earliest_priority_year,
        surechembl_hits,
        uspto_reaction_count,
        chembl_summary,
        byoc_hits,
        external_links: link_set.into_iter().collect(),
        privacy_mode_used: shards.privacy_mode(),
    })
}

fn resolve_inchikey_from_name_or_smiles(
    shards: &IsolatedShardManager,
    name: Option<&str>,
    smiles: Option<&str>,
) -> Result<Option<String>, LookupError> {
    if let Some(smi) = smiles
        && !smi.trim().is_empty()
    {
        let mut stmt = shards
            .surechembl_cc_by_4
            .prepare("SELECT inchikey FROM patent_compounds WHERE smiles = ?1 LIMIT 1")?;
        if let Some(ik) = stmt
            .query_map(params![smi.trim()], |r| r.get::<_, String>(0))?
            .next()
            .transpose()?
        {
            return Ok(Some(ik));
        }
    }

    if let Some(nm) = name
        && !nm.trim().is_empty()
    {
        let pat = format!("%{}%", nm.trim().to_ascii_lowercase());
        let mut stmt = shards.surechembl_cc_by_4.prepare(
            "SELECT inchikey FROM patent_compounds WHERE LOWER(preferred_name) LIKE ?1 LIMIT 1",
        )?;
        if let Some(ik) = stmt
            .query_map(params![pat], |r| r.get::<_, String>(0))?
            .next()
            .transpose()?
        {
            return Ok(Some(ik));
        }

        let mut stmt_chembl = shards.chembl_cc_by_sa_3.prepare(
            "SELECT inchikey FROM chembl_compounds WHERE LOWER(preferred_name) LIKE ?1 LIMIT 1",
        )?;
        if let Some(ik) = stmt_chembl
            .query_map(params![pat], |r| r.get::<_, String>(0))?
            .next()
            .transpose()?
        {
            return Ok(Some(ik));
        }

        let mut stmt_nmr = shards.open_nmr_cc0_ccby.prepare(
            "SELECT inchikey FROM reference_nmr_spectra WHERE LOWER(compound_name) LIKE ?1 LIMIT 1",
        )?;
        if let Some(ik) = stmt_nmr
            .query_map(params![pat], |r| r.get::<_, String>(0))?
            .next()
            .transpose()?
        {
            return Ok(Some(ik));
        }
    }

    Ok(None)
}
