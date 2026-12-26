use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

use rusqlite::{Connection, params};
use serde::{Deserialize, Serialize};

use crate::error::LookupError;
use crate::license_firewall::looks_like_cas_rn;
use crate::privacy::validate_inchikey;

/// Single parsed compound from a local Bring-Your-Own-Catalog (`.sdf` or `.smi`) file.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ByocCatalogEntry {
    pub catalog_id: String,
    pub source_file: String,
    pub supplier: String,
    pub compound_name: String,
    pub smiles: String,
    pub inchikey: Option<String>,
    pub connectivity_layer: Option<String>,
    pub stock_status: String,
    pub price_usd: Option<f64>,
    pub notes: String,
}

/// Summary returned after loading a `.smi` or `.sdf` file into a local BYOC SQLite handle.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct ByocImportSummary {
    pub source_file: String,
    pub records_imported: usize,
    pub records_skipped: usize,
    pub cas_fields_stripped: usize,
}

/// User-owned, physically isolated local SQLite catalog for Bring-Your-Own-Catalog (`.sdf`/`.smi`).
///
/// Strictly separated from `ord_cc_by_sa_4.sqlite` and `chembl_cc_by_sa_3.sqlite` so user
/// internal inventories / ZINC22 local downloads never mix with ShareAlike shards.
pub struct ByocCatalog {
    conn: Connection,
    path: Option<PathBuf>,
}

impl std::fmt::Debug for ByocCatalog {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("ByocCatalog")
            .field("path", &self.path)
            .finish()
    }
}

impl ByocCatalog {
    /// Open or create a dedicated user BYOC SQLite file on disk.
    pub fn open_file(path: &Path) -> Result<Self, LookupError> {
        if let Some(parent) = path.parent() {
            std::fs::create_dir_all(parent)?;
        }
        let conn = Connection::open(path)?;
        let catalog = Self {
            conn,
            path: Some(path.to_path_buf()),
        };
        catalog.init_schema()?;
        Ok(catalog)
    }

    /// Open an isolated in-memory BYOC SQLite handle.
    pub fn open_in_memory() -> Result<Self, LookupError> {
        let conn = Connection::open_in_memory()?;
        let catalog = Self { conn, path: None };
        catalog.init_schema()?;
        Ok(catalog)
    }

    pub fn path(&self) -> Option<&Path> {
        self.path.as_deref()
    }

    fn init_schema(&self) -> Result<(), LookupError> {
        self.conn.execute_batch(
            "CREATE TABLE IF NOT EXISTS _shard_meta (
                key TEXT PRIMARY KEY,
                value TEXT NOT NULL
            );
            INSERT OR REPLACE INTO _shard_meta(key, value) VALUES
                ('shard_name', 'byoc_user_catalog.sqlite'),
                ('source', 'BYOC-User-Local'),
                ('license', 'User-Private-Local'),
                ('isolation_tier', 'green_clean'),
                ('schema_version', '1.3.0');
            CREATE TABLE IF NOT EXISTS byoc_compounds (
                catalog_id TEXT PRIMARY KEY,
                source_file TEXT NOT NULL,
                supplier TEXT NOT NULL,
                compound_name TEXT NOT NULL,
                smiles TEXT NOT NULL,
                inchikey TEXT,
                connectivity_layer TEXT,
                stock_status TEXT NOT NULL,
                price_usd REAL,
                notes TEXT NOT NULL
            );
            CREATE INDEX IF NOT EXISTS idx_byoc_ik ON byoc_compounds(inchikey);
            CREATE INDEX IF NOT EXISTS idx_byoc_conn ON byoc_compounds(connectivity_layer);
            CREATE INDEX IF NOT EXISTS idx_byoc_smiles ON byoc_compounds(smiles);",
        )?;
        Ok(())
    }

    /// Ingest a `.smi` (whitespace/tab-delimited SMILES catalog) from text.
    ///
    /// Supported columns per non-comment line:
    /// `SMILES  CATALOG_ID  [INCHIKEY|-]  [SUPPLIER]  [NAME]  [STOCK_STATUS]  [PRICE_USD]`
    pub fn import_smi_str(
        &self,
        source_file: &str,
        default_supplier: &str,
        content: &str,
    ) -> Result<ByocImportSummary, LookupError> {
        let mut imported = 0usize;
        let mut skipped = 0usize;
        let mut cas_stripped = 0usize;

        for (line_idx, raw_line) in content.lines().enumerate() {
            let line = raw_line.trim();
            if line.is_empty() || line.starts_with('#') {
                continue;
            }
            let cols: Vec<&str> = if line.contains('\t') {
                line.split('\t').map(str::trim).collect()
            } else {
                line.split_whitespace().collect()
            };
            if cols.is_empty() {
                skipped += 1;
                continue;
            }
            let smiles = cols[0];
            if line_idx == 0 && smiles.eq_ignore_ascii_case("smiles") {
                continue;
            }
            if smiles.is_empty() {
                skipped += 1;
                continue;
            }

            let catalog_id = cols
                .get(1)
                .filter(|s| !s.is_empty())
                .map(|s| (*s).to_string())
                .unwrap_or_else(|| format!("BYOC-SMI-{}", line_idx + 1));

            let mut inchikey = None;
            let mut connectivity_layer = None;
            if let Some(raw_ik) = cols.get(2)
                && *raw_ik != "-"
                && !raw_ik.is_empty()
            {
                if looks_like_cas_rn(raw_ik) {
                    cas_stripped += 1;
                } else if let Ok(valid) = validate_inchikey(raw_ik) {
                    connectivity_layer = Some(valid[0..14].to_string());
                    inchikey = Some(valid);
                }
            }

            let supplier = cols
                .get(3)
                .filter(|s| !s.is_empty() && **s != "-")
                .copied()
                .unwrap_or(default_supplier);
            let name = cols
                .get(4)
                .filter(|s| !s.is_empty() && **s != "-")
                .map(|s| (*s).to_string())
                .unwrap_or_else(|| catalog_id.clone());
            let stock_status = cols
                .get(5)
                .filter(|s| !s.is_empty() && **s != "-")
                .copied()
                .unwrap_or("in_stock");
            let price_usd = cols.get(6).and_then(|s| s.parse::<f64>().ok());

            self.insert_entry(&ByocCatalogEntry {
                catalog_id,
                source_file: source_file.to_string(),
                supplier: supplier.to_string(),
                compound_name: name,
                smiles: smiles.to_string(),
                inchikey,
                connectivity_layer,
                stock_status: stock_status.to_string(),
                price_usd,
                notes: "BYOC .smi local import".to_string(),
            })?;
            imported += 1;
        }

        Ok(ByocImportSummary {
            source_file: source_file.to_string(),
            records_imported: imported,
            records_skipped: skipped,
            cas_fields_stripped: cas_stripped,
        })
    }

    /// Ingest a `.smi` file from disk.
    pub fn import_smi_file(
        &self,
        path: &Path,
        default_supplier: &str,
    ) -> Result<ByocImportSummary, LookupError> {
        let content = std::fs::read_to_string(path)?;
        let label = path
            .file_name()
            .and_then(|n| n.to_str())
            .unwrap_or("catalog.smi");
        self.import_smi_str(label, default_supplier, &content)
    }

    /// Ingest a `.sdf` (V2000/V3000 structure-data file) from text, automatically stripping any
    /// CAS RN / P231 property tags while extracting `SMILES`, `INCHIKEY`, `CATALOG_ID`,
    /// `SUPPLIER`, `STOCK_STATUS`, and `PRICE_USD`.
    pub fn import_sdf_str(
        &self,
        source_file: &str,
        default_supplier: &str,
        content: &str,
    ) -> Result<ByocImportSummary, LookupError> {
        let mut imported = 0usize;
        let mut skipped = 0usize;
        let mut cas_stripped = 0usize;

        for (rec_idx, block) in content.split("$$$$").enumerate() {
            let trimmed = block.trim();
            if trimmed.is_empty() {
                continue;
            }
            let lines: Vec<&str> = trimmed.lines().collect();
            let title = lines.first().copied().unwrap_or("").trim();

            let mut props: BTreeMap<String, String> = BTreeMap::new();
            let mut idx = 0usize;
            while idx < lines.len() {
                let line = lines[idx].trim();
                if line.starts_with('>')
                    && let Some(start) = line.find('<')
                    && let Some(end) = line[start + 1..].find('>')
                {
                    let key = line[start + 1..start + 1 + end].trim().to_ascii_uppercase();
                    let mut val_lines = Vec::new();
                    idx += 1;
                    while idx < lines.len() {
                        let vline = lines[idx].trim();
                        if vline.is_empty() || vline.starts_with('>') {
                            break;
                        }
                        val_lines.push(vline);
                        idx += 1;
                    }
                    let val = val_lines.join(" ");
                    if key.contains("CAS") || key.contains("P231") || looks_like_cas_rn(&val) {
                        cas_stripped += 1;
                    } else {
                        props.insert(key, val);
                    }
                    continue;
                }
                idx += 1;
            }

            let smiles = props
                .get("SMILES")
                .or_else(|| props.get("CANONICAL_SMILES"))
                .cloned()
                .unwrap_or_default();

            let raw_ik = props
                .get("INCHIKEY")
                .or_else(|| props.get("STANDARD_INCHIKEY"))
                .cloned();
            let (inchikey, connectivity_layer) = match raw_ik.as_deref().map(validate_inchikey) {
                Some(Ok(valid)) => {
                    let conn = valid[0..14].to_string();
                    (Some(valid), Some(conn))
                }
                _ => (None, None),
            };

            if smiles.is_empty() && inchikey.is_none() {
                skipped += 1;
                continue;
            }

            let catalog_id = props
                .get("CATALOG_ID")
                .or_else(|| props.get("ZINC_ID"))
                .or_else(|| props.get("ID"))
                .cloned()
                .or_else(|| (!title.is_empty()).then(|| title.to_string()))
                .unwrap_or_else(|| format!("BYOC-SDF-{}", rec_idx + 1));

            let supplier = props
                .get("SUPPLIER")
                .cloned()
                .unwrap_or_else(|| default_supplier.to_string());
            let name = props
                .get("NAME")
                .or_else(|| props.get("COMPOUND_NAME"))
                .cloned()
                .unwrap_or_else(|| {
                    if !title.is_empty() {
                        title.to_string()
                    } else {
                        catalog_id.clone()
                    }
                });
            let stock_status = props
                .get("STOCK_STATUS")
                .cloned()
                .unwrap_or_else(|| "in_stock".to_string());
            let price_usd = props
                .get("PRICE_USD")
                .and_then(|s| s.parse::<f64>().ok());

            self.insert_entry(&ByocCatalogEntry {
                catalog_id,
                source_file: source_file.to_string(),
                supplier,
                compound_name: name,
                smiles,
                inchikey,
                connectivity_layer,
                stock_status,
                price_usd,
                notes: "BYOC .sdf local import".to_string(),
            })?;
            imported += 1;
        }

        Ok(ByocImportSummary {
            source_file: source_file.to_string(),
            records_imported: imported,
            records_skipped: skipped,
            cas_fields_stripped: cas_stripped,
        })
    }

    /// Ingest a `.sdf` file from disk.
    pub fn import_sdf_file(
        &self,
        path: &Path,
        default_supplier: &str,
    ) -> Result<ByocImportSummary, LookupError> {
        let content = std::fs::read_to_string(path)?;
        let label = path
            .file_name()
            .and_then(|n| n.to_str())
            .unwrap_or("catalog.sdf");
        self.import_sdf_str(label, default_supplier, &content)
    }

    pub fn insert_entry(&self, entry: &ByocCatalogEntry) -> Result<(), LookupError> {
        self.conn.execute(
            "INSERT OR REPLACE INTO byoc_compounds
                (catalog_id, source_file, supplier, compound_name, smiles, inchikey, connectivity_layer, stock_status, price_usd, notes)
             VALUES (?1, ?2, ?3, ?4, ?5, ?6, ?7, ?8, ?9, ?10)",
            params![
                entry.catalog_id,
                entry.source_file,
                entry.supplier,
                entry.compound_name,
                entry.smiles,
                entry.inchikey,
                entry.connectivity_layer,
                entry.stock_status,
                entry.price_usd,
                entry.notes
            ],
        )?;
        Ok(())
    }

    /// Query local BYOC catalog by exact InChIKey, 14-char connectivity layer, or exact SMILES.
    pub fn lookup(
        &self,
        inchikey: Option<&str>,
        connectivity_layer: Option<&str>,
        smiles: Option<&str>,
    ) -> Result<Vec<ByocCatalogEntry>, LookupError> {
        let mut results = Vec::new();
        let mut seen = std::collections::BTreeSet::new();

        if let Some(ik) = inchikey {
            let mut stmt = self.conn.prepare(
                "SELECT catalog_id, source_file, supplier, compound_name, smiles, inchikey, connectivity_layer, stock_status, price_usd, notes
                 FROM byoc_compounds WHERE inchikey = ?1",
            )?;
            let rows = stmt.query_map(params![ik], map_byoc_row)?;
            for row in rows {
                let item = row?;
                if seen.insert(item.catalog_id.clone()) {
                    results.push(item);
                }
            }
        }

        if let Some(conn_layer) = connectivity_layer {
            let mut stmt = self.conn.prepare(
                "SELECT catalog_id, source_file, supplier, compound_name, smiles, inchikey, connectivity_layer, stock_status, price_usd, notes
                 FROM byoc_compounds WHERE connectivity_layer = ?1",
            )?;
            let rows = stmt.query_map(params![conn_layer], map_byoc_row)?;
            for row in rows {
                let item = row?;
                if seen.insert(item.catalog_id.clone()) {
                    results.push(item);
                }
            }
        }

        if let Some(smi) = smiles {
            let mut stmt = self.conn.prepare(
                "SELECT catalog_id, source_file, supplier, compound_name, smiles, inchikey, connectivity_layer, stock_status, price_usd, notes
                 FROM byoc_compounds WHERE smiles = ?1",
            )?;
            let rows = stmt.query_map(params![smi.trim()], map_byoc_row)?;
            for row in rows {
                let item = row?;
                if seen.insert(item.catalog_id.clone()) {
                    results.push(item);
                }
            }
        }

        Ok(results)
    }

    pub fn count(&self) -> Result<usize, LookupError> {
        let n: i64 = self
            .conn
            .query_row("SELECT COUNT(*) FROM byoc_compounds", [], |r| r.get(0))?;
        Ok(n as usize)
    }
}

fn map_byoc_row(row: &rusqlite::Row<'_>) -> rusqlite::Result<ByocCatalogEntry> {
    Ok(ByocCatalogEntry {
        catalog_id: row.get(0)?,
        source_file: row.get(1)?,
        supplier: row.get(2)?,
        compound_name: row.get(3)?,
        smiles: row.get(4)?,
        inchikey: row.get(5)?,
        connectivity_layer: row.get(6)?,
        stock_status: row.get(7)?,
        price_usd: row.get(8)?,
        notes: row.get(9)?,
    })
}
