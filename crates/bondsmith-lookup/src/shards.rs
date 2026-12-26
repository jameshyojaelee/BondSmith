use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

use rusqlite::{Connection, OpenFlags};
use serde::{Deserialize, Serialize};

use crate::byoc::ByocCatalog;
use crate::error::LookupError;
use crate::license_firewall::{
    DataLicense, ShardIsolationTier, enforce_ingestion_policy, verify_physical_shard_separation,
};
use crate::privacy::LookupPrivacyMode;

/// Canonical filenames for the 6 physically isolated SQLite shards.
pub const SHARD_USPTO_CC0: &str = "uspto_cc0.sqlite";
pub const SHARD_ORD_CC_BY_SA_4: &str = "ord_cc_by_sa_4.sqlite";
pub const SHARD_CHEMBL_CC_BY_SA_3: &str = "chembl_cc_by_sa_3.sqlite";
pub const SHARD_SURECHEMBL_CC_BY_4: &str = "surechembl_cc_by_4.sqlite";
pub const SHARD_OPEN_NMR_CC0_CCBY: &str = "open_nmr_cc0_ccby.sqlite";
pub const SHARD_OPENALEX_CC0_META: &str = "openalex_cc0_meta.sqlite";

/// Paths to the 6 physically isolated SQLite shard files.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct ShardPaths {
    pub uspto_cc0: PathBuf,
    pub ord_cc_by_sa_4: PathBuf,
    pub chembl_cc_by_sa_3: PathBuf,
    pub surechembl_cc_by_4: PathBuf,
    pub open_nmr_cc0_ccby: PathBuf,
    pub openalex_cc0_meta: PathBuf,
}

impl ShardPaths {
    /// Construct canonical shard paths inside a directory `pack_dir`.
    pub fn from_dir(pack_dir: &Path) -> Self {
        Self {
            uspto_cc0: pack_dir.join(SHARD_USPTO_CC0),
            ord_cc_by_sa_4: pack_dir.join(SHARD_ORD_CC_BY_SA_4),
            chembl_cc_by_sa_3: pack_dir.join(SHARD_CHEMBL_CC_BY_SA_3),
            surechembl_cc_by_4: pack_dir.join(SHARD_SURECHEMBL_CC_BY_4),
            open_nmr_cc0_ccby: pack_dir.join(SHARD_OPEN_NMR_CC0_CCBY),
            openalex_cc0_meta: pack_dir.join(SHARD_OPENALEX_CC0_META),
        }
    }

    /// Validates that every shard path points to a distinct physical SQLite file.
    pub fn verify_separation(&self, optional_byoc: Option<&Path>) -> Result<(), LookupError> {
        let mut pairs: Vec<(&str, &Path)> = vec![
            (SHARD_USPTO_CC0, self.uspto_cc0.as_path()),
            (SHARD_ORD_CC_BY_SA_4, self.ord_cc_by_sa_4.as_path()),
            (SHARD_CHEMBL_CC_BY_SA_3, self.chembl_cc_by_sa_3.as_path()),
            (SHARD_SURECHEMBL_CC_BY_4, self.surechembl_cc_by_4.as_path()),
            (SHARD_OPEN_NMR_CC0_CCBY, self.open_nmr_cc0_ccby.as_path()),
            (SHARD_OPENALEX_CC0_META, self.openalex_cc0_meta.as_path()),
        ];
        if let Some(byoc) = optional_byoc {
            pairs.push(("byoc_user_catalog.sqlite", byoc));
        }
        verify_physical_shard_separation(&pairs)
    }
}

/// Verified metadata read from a shard's `_shard_meta` table.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct ShardAuditMeta {
    pub shard_name: String,
    pub source: String,
    pub license: DataLicense,
    pub isolation_tier: ShardIsolationTier,
    pub attribution_tasl: String,
    pub schema_version: String,
    pub read_only_handle: bool,
}

/// Manages physically isolated read-only SQLite handles for all 6 open shards plus an optional
/// strictly separate user BYOC catalog handle.
///
/// Collective Database Isolation guarantees:
/// - `ord_cc_by_sa_4.sqlite` (`CC BY-SA 4.0`) and `chembl_cc_by_sa_3.sqlite` (`CC BY-SA 3.0`)
///   are ALWAYS separate read-only SQLite files/connections.
/// - `ATTACH DATABASE` is NEVER used across ShareAlike and Clean/User handles.
/// - Every shard's `_shard_meta` table is audited by [`enforce_ingestion_policy`] on open.
pub struct IsolatedShardManager {
    pub(crate) uspto_cc0: Connection,
    pub(crate) ord_cc_by_sa_4: Connection,
    pub(crate) chembl_cc_by_sa_3: Connection,
    pub(crate) surechembl_cc_by_4: Connection,
    pub(crate) open_nmr_cc0_ccby: Connection,
    pub(crate) openalex_cc0_meta: Connection,
    pub(crate) byoc: Option<ByocCatalog>,
    pub(crate) paths: Option<ShardPaths>,
    pub(crate) privacy_mode: LookupPrivacyMode,
    pub(crate) audit_meta: Vec<ShardAuditMeta>,
}

impl std::fmt::Debug for IsolatedShardManager {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("IsolatedShardManager")
            .field("paths", &self.paths)
            .field("privacy_mode", &self.privacy_mode)
            .field("has_byoc", &self.byoc.is_some())
            .field("audit_meta", &self.audit_meta)
            .finish()
    }
}

impl IsolatedShardManager {
    /// Open all 6 physically isolated shards read-only from `pack_dir`.
    pub fn open_dir(
        pack_dir: &Path,
        privacy_mode: LookupPrivacyMode,
    ) -> Result<Self, LookupError> {
        let paths = ShardPaths::from_dir(pack_dir);
        Self::open_paths(paths, privacy_mode)
    }

    /// Open all 6 physically isolated shards read-only from explicit [`ShardPaths`].
    pub fn open_paths(
        paths: ShardPaths,
        privacy_mode: LookupPrivacyMode,
    ) -> Result<Self, LookupError> {
        paths.verify_separation(None)?;

        let uspto_cc0 = open_readonly_shard(SHARD_USPTO_CC0, &paths.uspto_cc0)?;
        let ord_cc_by_sa_4 = open_readonly_shard(SHARD_ORD_CC_BY_SA_4, &paths.ord_cc_by_sa_4)?;
        let chembl_cc_by_sa_3 =
            open_readonly_shard(SHARD_CHEMBL_CC_BY_SA_3, &paths.chembl_cc_by_sa_3)?;
        let surechembl_cc_by_4 =
            open_readonly_shard(SHARD_SURECHEMBL_CC_BY_4, &paths.surechembl_cc_by_4)?;
        let open_nmr_cc0_ccby =
            open_readonly_shard(SHARD_OPEN_NMR_CC0_CCBY, &paths.open_nmr_cc0_ccby)?;
        let openalex_cc0_meta =
            open_readonly_shard(SHARD_OPENALEX_CC0_META, &paths.openalex_cc0_meta)?;

        let audit_meta = vec![
            audit_opened_shard(&uspto_cc0, SHARD_USPTO_CC0, ShardIsolationTier::GreenClean, true)?,
            audit_opened_shard(
                &ord_cc_by_sa_4,
                SHARD_ORD_CC_BY_SA_4,
                ShardIsolationTier::GreenIsolatedShareAlike,
                true,
            )?,
            audit_opened_shard(
                &chembl_cc_by_sa_3,
                SHARD_CHEMBL_CC_BY_SA_3,
                ShardIsolationTier::GreenIsolatedShareAlike,
                true,
            )?,
            audit_opened_shard(
                &surechembl_cc_by_4,
                SHARD_SURECHEMBL_CC_BY_4,
                ShardIsolationTier::GreenClean,
                true,
            )?,
            audit_opened_shard(
                &open_nmr_cc0_ccby,
                SHARD_OPEN_NMR_CC0_CCBY,
                ShardIsolationTier::GreenClean,
                true,
            )?,
            audit_opened_shard(
                &openalex_cc0_meta,
                SHARD_OPENALEX_CC0_META,
                ShardIsolationTier::GreenClean,
                true,
            )?,
        ];

        Ok(Self {
            uspto_cc0,
            ord_cc_by_sa_4,
            chembl_cc_by_sa_3,
            surechembl_cc_by_4,
            open_nmr_cc0_ccby,
            openalex_cc0_meta,
            byoc: None,
            paths: Some(paths),
            privacy_mode,
            audit_meta,
        })
    }

    /// Construct from 6 physically distinct in-memory SQLite connections (used by the seed pack).
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn from_in_memory_connections(
        uspto_cc0: Connection,
        ord_cc_by_sa_4: Connection,
        chembl_cc_by_sa_3: Connection,
        surechembl_cc_by_4: Connection,
        open_nmr_cc0_ccby: Connection,
        openalex_cc0_meta: Connection,
        privacy_mode: LookupPrivacyMode,
    ) -> Result<Self, LookupError> {
        // Lock each in-memory shard connection with PRAGMA query_only = ON after seeding.
        for conn in [
            &uspto_cc0,
            &ord_cc_by_sa_4,
            &chembl_cc_by_sa_3,
            &surechembl_cc_by_4,
            &open_nmr_cc0_ccby,
            &openalex_cc0_meta,
        ] {
            conn.pragma_update(None, "query_only", "ON")?;
        }

        let audit_meta = vec![
            audit_opened_shard(&uspto_cc0, SHARD_USPTO_CC0, ShardIsolationTier::GreenClean, true)?,
            audit_opened_shard(
                &ord_cc_by_sa_4,
                SHARD_ORD_CC_BY_SA_4,
                ShardIsolationTier::GreenIsolatedShareAlike,
                true,
            )?,
            audit_opened_shard(
                &chembl_cc_by_sa_3,
                SHARD_CHEMBL_CC_BY_SA_3,
                ShardIsolationTier::GreenIsolatedShareAlike,
                true,
            )?,
            audit_opened_shard(
                &surechembl_cc_by_4,
                SHARD_SURECHEMBL_CC_BY_4,
                ShardIsolationTier::GreenClean,
                true,
            )?,
            audit_opened_shard(
                &open_nmr_cc0_ccby,
                SHARD_OPEN_NMR_CC0_CCBY,
                ShardIsolationTier::GreenClean,
                true,
            )?,
            audit_opened_shard(
                &openalex_cc0_meta,
                SHARD_OPENALEX_CC0_META,
                ShardIsolationTier::GreenClean,
                true,
            )?,
        ];

        Ok(Self {
            uspto_cc0,
            ord_cc_by_sa_4,
            chembl_cc_by_sa_3,
            surechembl_cc_by_4,
            open_nmr_cc0_ccby,
            openalex_cc0_meta,
            byoc: None,
            paths: None,
            privacy_mode,
            audit_meta,
        })
    }

    /// Attach a strictly isolated user BYOC catalog handle after verifying its file path does
    /// not collide with any open data shard (especially `CC BY-SA` shards).
    pub fn attach_byoc(&mut self, byoc: ByocCatalog) -> Result<(), LookupError> {
        if let (Some(paths), Some(byoc_path)) = (&self.paths, byoc.path()) {
            paths.verify_separation(Some(byoc_path))?;
        }
        self.byoc = Some(byoc);
        Ok(())
    }

    pub fn byoc(&self) -> Option<&ByocCatalog> {
        self.byoc.as_ref()
    }

    pub fn privacy_mode(&self) -> LookupPrivacyMode {
        self.privacy_mode
    }

    pub fn audit_meta(&self) -> &[ShardAuditMeta] {
        &self.audit_meta
    }

    pub fn shard_paths(&self) -> Option<&ShardPaths> {
        self.paths.as_ref()
    }

    /// Returns `(reaction_count, compound_count, nmr_ref_count, byoc_loaded_count)` queried
    /// read-only across the isolated shard handles.
    pub fn row_counts(&self) -> Result<(usize, usize, usize, usize), LookupError> {
        let uspto_rxn: i64 =
            self.uspto_cc0
                .query_row("SELECT COUNT(*) FROM reactions", [], |r| r.get(0))?;
        let ord_rxn: i64 =
            self.ord_cc_by_sa_4
                .query_row("SELECT COUNT(*) FROM reactions", [], |r| r.get(0))?;
        let sc_cmp: i64 = self.surechembl_cc_by_4.query_row(
            "SELECT COUNT(*) FROM patent_compounds",
            [],
            |r| r.get(0),
        )?;
        let ch_cmp: i64 = self.chembl_cc_by_sa_3.query_row(
            "SELECT COUNT(*) FROM chembl_compounds",
            [],
            |r| r.get(0),
        )?;
        let nmr_cnt: i64 = self.open_nmr_cc0_ccby.query_row(
            "SELECT COUNT(*) FROM reference_nmr_spectra",
            [],
            |r| r.get(0),
        )?;
        let byoc_cnt = match &self.byoc {
            Some(byoc) => byoc.count()?,
            None => 0,
        };
        Ok((
            usize::try_from(uspto_rxn.saturating_add(ord_rxn)).unwrap_or(0),
            usize::try_from(sc_cmp.saturating_add(ch_cmp)).unwrap_or(0),
            usize::try_from(nmr_cnt).unwrap_or(0),
            byoc_cnt,
        ))
    }

    /// Verifies that no shard connection has any `ATTACH`ed secondary database (always 1 DB: `main`).
    pub fn verify_zero_attached_databases(&self) -> Result<(), LookupError> {
        let handles = [
            (SHARD_USPTO_CC0, &self.uspto_cc0),
            (SHARD_ORD_CC_BY_SA_4, &self.ord_cc_by_sa_4),
            (SHARD_CHEMBL_CC_BY_SA_3, &self.chembl_cc_by_sa_3),
            (SHARD_SURECHEMBL_CC_BY_4, &self.surechembl_cc_by_4),
            (SHARD_OPEN_NMR_CC0_CCBY, &self.open_nmr_cc0_ccby),
            (SHARD_OPENALEX_CC0_META, &self.openalex_cc0_meta),
        ];
        for (name, conn) in handles {
            let mut stmt = conn.prepare("PRAGMA database_list")?;
            let count = stmt
                .query_map([], |row| row.get::<_, String>(1))?
                .count();
            if count != 1 {
                return Err(LookupError::ShardIsolationViolation {
                    message: format!(
                        "Shard '{name}' has {count} attached SQLite databases; Collective Database Isolation requires exactly 1 isolated handle."
                    ),
                });
            }
        }
        Ok(())
    }
}

fn open_readonly_shard(shard_name: &str, path: &Path) -> Result<Connection, LookupError> {
    if !path.exists() {
        return Err(LookupError::ShardMissing {
            shard: shard_name.to_string(),
            path: path.display().to_string(),
        });
    }
    let flags = OpenFlags::SQLITE_OPEN_READ_ONLY | OpenFlags::SQLITE_OPEN_NO_MUTEX;
    let conn = Connection::open_with_flags(path, flags)?;
    conn.pragma_update(None, "query_only", "ON")?;
    Ok(conn)
}

fn audit_opened_shard(
    conn: &Connection,
    expected_shard_name: &str,
    expected_tier: ShardIsolationTier,
    read_only_handle: bool,
) -> Result<ShardAuditMeta, LookupError> {
    let mut stmt = conn.prepare("SELECT key, value FROM _shard_meta")?;
    let mut map: BTreeMap<String, String> = BTreeMap::new();
    let rows = stmt.query_map([], |row| Ok((row.get::<_, String>(0)?, row.get::<_, String>(1)?)))?;
    for r in rows {
        let (k, v) = r?;
        map.insert(k, v);
    }

    let shard_name = map
        .get("shard_name")
        .cloned()
        .unwrap_or_else(|| expected_shard_name.to_string());
    let source = map.get("source").cloned().unwrap_or_default();
    let license_raw = map.get("license").cloned().unwrap_or_default();
    let license = DataLicense::parse_tag(&license_raw);
    let attribution_tasl = map.get("attribution_tasl").cloned().unwrap_or_default();
    let schema_version = map
        .get("schema_version")
        .cloned()
        .unwrap_or_else(|| "1.3.0".to_string());

    let decision = enforce_ingestion_policy(&source, license, false, false)?;
    if decision.tier != expected_tier {
        return Err(LookupError::ShardIsolationViolation {
            message: format!(
                "Shard '{}' (source '{}', license '{}') resolved to tier {:?}, expected {:?}",
                shard_name,
                source,
                license.as_str(),
                decision.tier,
                expected_tier
            ),
        });
    }

    Ok(ShardAuditMeta {
        shard_name,
        source,
        license,
        isolation_tier: decision.tier,
        attribution_tasl,
        schema_version,
        read_only_handle,
    })
}

/// Initialize the canonical table DDL on a reaction shard (`uspto_cc0.sqlite` or `ord_cc_by_sa_4.sqlite`).
pub(crate) fn init_reaction_shard_schema(
    conn: &Connection,
    shard_name: &str,
    source: &str,
    license: DataLicense,
    tier: ShardIsolationTier,
    attribution_tasl: &str,
) -> Result<(), LookupError> {
    let tier_str = match tier {
        ShardIsolationTier::GreenClean => "green_clean",
        ShardIsolationTier::GreenIsolatedShareAlike => "green_isolated_share_alike",
        ShardIsolationTier::YellowMetadataLinkOnly => "yellow_metadata_link_only",
        ShardIsolationTier::HardRedBanned => "hard_red_banned",
    };
    conn.execute_batch(
        "CREATE TABLE IF NOT EXISTS _shard_meta (
            key TEXT PRIMARY KEY,
            value TEXT NOT NULL
        );
        CREATE TABLE IF NOT EXISTS reactions (
            record_id TEXT PRIMARY KEY,
            source TEXT NOT NULL,
            license TEXT NOT NULL,
            attribution_tasl TEXT NOT NULL,
            transformation_class TEXT NOT NULL,
            condition_cluster TEXT NOT NULL,
            reaction_smiles TEXT NOT NULL,
            reactant_fg_tags TEXT NOT NULL,
            product_fg_tags TEXT NOT NULL,
            reactant_inchikeys TEXT NOT NULL,
            product_inchikey TEXT NOT NULL,
            catalyst TEXT NOT NULL,
            catalyst_equiv REAL,
            ligand TEXT NOT NULL,
            ligand_equiv REAL,
            base TEXT NOT NULL,
            base_equiv REAL,
            reagents_json TEXT NOT NULL,
            solvent TEXT NOT NULL,
            temp_c REAL,
            time_hours REAL,
            atmosphere TEXT NOT NULL,
            yield_pct REAL,
            scale_class TEXT NOT NULL,
            scale_mmol REAL,
            prophetic INTEGER NOT NULL,
            docdb_family_id TEXT NOT NULL,
            publication_id TEXT NOT NULL,
            doi_or_patent TEXT NOT NULL,
            year INTEGER NOT NULL,
            metal TEXT NOT NULL,
            workup_tags TEXT NOT NULL
        );
        CREATE INDEX IF NOT EXISTS idx_rxn_class ON reactions(transformation_class);
        CREATE INDEX IF NOT EXISTS idx_rxn_docdb ON reactions(docdb_family_id);
        CREATE INDEX IF NOT EXISTS idx_rxn_product_ik ON reactions(product_inchikey);",
    )?;
    write_shard_meta(conn, shard_name, source, license, tier_str, attribution_tasl)
}

pub(crate) fn init_surechembl_schema(
    conn: &Connection,
    attribution_tasl: &str,
) -> Result<(), LookupError> {
    conn.execute_batch(
        "CREATE TABLE IF NOT EXISTS _shard_meta (
            key TEXT PRIMARY KEY,
            value TEXT NOT NULL
        );
        CREATE TABLE IF NOT EXISTS patent_compounds (
            record_id TEXT PRIMARY KEY,
            inchikey TEXT NOT NULL,
            connectivity_layer TEXT NOT NULL,
            smiles TEXT NOT NULL,
            preferred_name TEXT NOT NULL,
            surechembl_id TEXT NOT NULL,
            pubchem_cid INTEGER,
            docdb_family_id TEXT NOT NULL,
            patent_id TEXT NOT NULL,
            priority_year INTEGER NOT NULL,
            patent_family_count INTEGER NOT NULL,
            license TEXT NOT NULL,
            attribution_tasl TEXT NOT NULL
        );
        CREATE INDEX IF NOT EXISTS idx_sc_ik ON patent_compounds(inchikey);
        CREATE INDEX IF NOT EXISTS idx_sc_conn ON patent_compounds(connectivity_layer);",
    )?;
    write_shard_meta(
        conn,
        SHARD_SURECHEMBL_CC_BY_4,
        "SureChEMBL",
        DataLicense::CcBy4,
        "green_clean",
        attribution_tasl,
    )
}

pub(crate) fn init_chembl_schema(
    conn: &Connection,
    attribution_tasl: &str,
) -> Result<(), LookupError> {
    conn.execute_batch(
        "CREATE TABLE IF NOT EXISTS _shard_meta (
            key TEXT PRIMARY KEY,
            value TEXT NOT NULL
        );
        CREATE TABLE IF NOT EXISTS chembl_compounds (
            chembl_id TEXT PRIMARY KEY,
            inchikey TEXT NOT NULL,
            connectivity_layer TEXT NOT NULL,
            smiles TEXT NOT NULL,
            preferred_name TEXT NOT NULL,
            max_phase REAL NOT NULL,
            target_count INTEGER NOT NULL,
            bioactivity_count INTEGER NOT NULL,
            top_target_summary TEXT NOT NULL,
            pubchem_cid INTEGER,
            license TEXT NOT NULL,
            attribution_tasl TEXT NOT NULL
        );
        CREATE INDEX IF NOT EXISTS idx_chembl_ik ON chembl_compounds(inchikey);
        CREATE INDEX IF NOT EXISTS idx_chembl_conn ON chembl_compounds(connectivity_layer);",
    )?;
    write_shard_meta(
        conn,
        SHARD_CHEMBL_CC_BY_SA_3,
        "ChEMBL",
        DataLicense::CcBySa3,
        "green_isolated_share_alike",
        attribution_tasl,
    )
}

pub(crate) fn init_open_nmr_schema(
    conn: &Connection,
    attribution_tasl: &str,
) -> Result<(), LookupError> {
    conn.execute_batch(
        "CREATE TABLE IF NOT EXISTS _shard_meta (
            key TEXT PRIMARY KEY,
            value TEXT NOT NULL
        );
        CREATE TABLE IF NOT EXISTS reference_nmr_spectra (
            spectrum_id TEXT PRIMARY KEY,
            compound_name TEXT NOT NULL,
            inchikey TEXT NOT NULL,
            connectivity_layer TEXT NOT NULL,
            smiles TEXT NOT NULL,
            nucleus TEXT NOT NULL,
            solvent TEXT NOT NULL,
            frequency_mhz REAL NOT NULL,
            peaks_json TEXT NOT NULL,
            source_id TEXT NOT NULL,
            source_doi TEXT NOT NULL,
            license TEXT NOT NULL,
            attribution_tasl TEXT NOT NULL
        );
        CREATE INDEX IF NOT EXISTS idx_nmr_ik ON reference_nmr_spectra(inchikey);
        CREATE INDEX IF NOT EXISTS idx_nmr_nuc ON reference_nmr_spectra(nucleus);",
    )?;
    write_shard_meta(
        conn,
        SHARD_OPEN_NMR_CC0_CCBY,
        "BMRB",
        DataLicense::CcBy4,
        "green_clean",
        attribution_tasl,
    )
}

pub(crate) fn init_openalex_meta_schema(
    conn: &Connection,
    attribution_tasl: &str,
) -> Result<(), LookupError> {
    conn.execute_batch(
        "CREATE TABLE IF NOT EXISTS _shard_meta (
            key TEXT PRIMARY KEY,
            value TEXT NOT NULL
        );
        CREATE TABLE IF NOT EXISTS metadata_pointers (
            doi TEXT PRIMARY KEY,
            title TEXT NOT NULL,
            journal TEXT NOT NULL,
            year INTEGER NOT NULL,
            transformation_class TEXT NOT NULL,
            source_kind TEXT NOT NULL,
            badge TEXT NOT NULL,
            external_url TEXT NOT NULL,
            license TEXT NOT NULL
        );
        CREATE INDEX IF NOT EXISTS idx_meta_class ON metadata_pointers(transformation_class);",
    )?;
    write_shard_meta(
        conn,
        SHARD_OPENALEX_CC0_META,
        "OpenAlex",
        DataLicense::Cc0,
        "green_clean",
        attribution_tasl,
    )
}

fn write_shard_meta(
    conn: &Connection,
    shard_name: &str,
    source: &str,
    license: DataLicense,
    tier_str: &str,
    attribution_tasl: &str,
) -> Result<(), LookupError> {
    let entries = [
        ("shard_name", shard_name),
        ("source", source),
        ("license", license.as_str()),
        ("isolation_tier", tier_str),
        ("attribution_tasl", attribution_tasl),
        ("schema_version", "1.3.0"),
    ];
    for (k, v) in entries {
        conn.execute(
            "INSERT OR REPLACE INTO _shard_meta (key, value) VALUES (?1, ?2)",
            rusqlite::params![k, v],
        )?;
    }
    Ok(())
}
