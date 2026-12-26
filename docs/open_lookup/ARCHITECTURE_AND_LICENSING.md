# BondSmith v1.3 Open Precedent, Novelty, Reference NMR & SI-to-ORD Architecture

`crates/bondsmith-lookup` and `scripts/open_lookup_etl/` provide an offline-first, license-firewalled, privacy-preserving scientific lookup engine and verified SI-to-ORD exporter for BondSmith v1.3.

## 1. Strict Legal Data Firewall & Collective Database Isolation

Every upstream data source and record passes through deterministic classification (`license_firewall.rs` in Rust and `audit_license_firewall.py` in Python ETL):

| Tier | Sources & Licenses | Physical Storage & Runtime Policy |
| :--- | :--- | :--- |
| **GREEN — Clean Direct Shards** | `USPTO / Lowe` (`US-Gov-PD` / `CC0-1.0`), `OpenAlex` (`CC0-1.0`), `SureChEMBL` (`CC-BY-4.0`), `BMRB` (`US-Gov-PD` / `CC-BY-4.0`), scrubbed `Wikidata` (`CC0-1.0`, **P231 CAS RN stripped**) | Stored in separate read-only SQLite shards (`uspto_cc0.sqlite`, `surechembl_cc_by_4.sqlite`, `open_nmr_cc0_ccby.sqlite`, `openalex_cc0_meta.sqlite`). |
| **GREEN — Isolated ShareAlike Shards** | `Open Reaction Database (ord-data)` (`CC-BY-SA-4.0`), `ChEMBL` (`CC-BY-SA-3.0`) | Opened exclusively as **physically separate read-only SQLite files/handles** (`ord_cc_by_sa_4.sqlite`, `chembl_cc_by_sa_3.sqlite`). Never merged row-by-row with `CC0` shards or user private data; zero `ATTACH DATABASE` across handles (**Collective Database Isolation**). |
| **YELLOW — Metadata Link-Only / Filtered** | `Organic Syntheses` (`All-Rights-Reserved`), `Europe PMC OA` & `ChemRxiv` (`CC-BY-NC`/`CC-BY-ND`), `ZINC22` | `Organic Syntheses` procedure text is **never ingested**; only `CC0` DOI pointers with badge `[OrgSynth Checked — External DOI]` are stored. `Europe PMC OA` / `ChemRxiv` records are filtered on `<license>` (`CC0`/`CC-BY`/`CC-BY-SA` only; `NC`/`ND` demoted to `CC0` DOI links). `ZINC22` is not bulk re-hosted; users load local catalogs via **BYOC `.sdf`/`.smi`**. |
| **HARD RED — Banned** | Bulk `CAS Registry Numbers` (`Wikidata P231`, `CAS Common Chemistry CC-BY-NC`), `ODbL` (`NMRShiftDB2`), `NP-MRD` (`CC-BY-NC-4.0`), paywalled publisher full-text/SI PDFs (`ACS`, `Wiley`, `Elsevier`, `RSC`, `Thieme`) | Rejected at compile, ETL ingestion, and shard-open time. All primary open IDs standardize on **`InChIKey` + `PubChem CID` + `ChEMBL ID` + `DOCDB Family ID` + `DOI`**. |

## 2. Privacy Modes & Zero-Egress Enforcement (`privacy.rs`)

- **`LookupPrivacyMode::StrictOffline` (Default):**
  Active by default and hard-forced whenever `BONDSMITH_ZERO_EGRESS=1` or user air-gap is enabled. Zero HTTP client/transport is instantiated; any attempted federated call immediately logs `"blocked_offline"` to `egress_audit.jsonl` and returns `LookupError::EgressBlockedOffline`.
- **`LookupPrivacyMode::KAnonymityAndBlurred` (Opt-In Hybrid):**
  - **`k_anonymity_inchikey_prefix(inchikey)`**: Validates a 27-character standard InChIKey and emits **only** the 4-character prefix bucket (`InChIKey[0..4]`) in `outbound_payload_json`; full InChIKey and 14-character connectivity matching happen strictly locally.
  - **`blur_reaction_center(reactant_smiles, product_smiles, radius_bonds)`**: Parses SMILES graphs in pure Rust, locates reactive atoms via local environment graph diff, retains only the `radius_bonds` (default `2`) neighborhood, replaces severed peripheral scaffold bonds with dummy attachment points `[*]`, and returns a `BlurredReactionPreview` so the user visually inspects `outbound_payload_json` before transmission.
  - **`FederatedAllowlist` & `FederatedGateway`**: Hardcoded HTTPS allowlist (`pubchem.ncbi.nlm.nih.gov`, `www.ebi.ac.uk`, `api.openalex.org`, `chemrxiv.org`), blocking `http://`, IP literals, loopback/private hosts, embedded credentials, and non-443 ports; backed by a per-host rate limiter, dedicated SQLite LRU cache, and append-only `egress_audit.jsonl`.

## 3. Core Capabilities

1. **Transformation Cluster Cards & `[Send to Stoichiometry]` (`reactions.rs`):**
   - DOCDB patent-family deduplication collapsing duplicate regional filings (`collapsed_family_count`).
   - Clean separation of `ScaleClass::FlaskPrep` vs `ScaleClass::NanomoleHte` and quarantine of yield-less `prophetic` claims.
   - ACS GCI green-solvent classification, TASL provenance badges, `StoichiometryTransferPayload`, and `CC0` `secondary_literature_strip`.
2. **Compound Novelty, Patents & BYOC Isolation (`compounds.rs`, `byoc.rs`):**
   - Exact InChIKey + 14-character connectivity-layer novelty search across `SureChEMBL`, `USPTO`, `ChEMBL`, and an optional physically isolated user BYOC `.sdf`/`.smi` catalog.
3. **Reference `¹H`/`¹³C` NMR Overlays (`nmr_ref.rs`):**
   - Returns `LitNmrOverlaySpec` from `open_nmr_cc0_ccby.sqlite` (`BMRB` PD / `CC-BY-4.0`) ready for 1-click `[Overlay on Active FID]` in `SpectraCanvas`.
4. **Verified SI-to-ORD Flywheel Exporter (`ord_export.rs`):**
   - Exports schema-structured ORD Reaction v0.3 JSON + `NMReData` manifest with deterministic SHA-256 checksums, `embargo_until_doi` gating, depositor license validation (`CC-BY-SA-4.0` or `CC0-1.0`), and automated scrubbing of local file paths, unapproved emails, and stray CAS RNs.

## 4. Reproducible ETL CLI (`scripts/open_lookup_etl/`)

```bash
python3 scripts/open_lookup_etl/build_bench_pack.py \
  --input-dir /path/to/open_bulk_dumps \
  --output-dir /path/to/isolated_shards

python3 -m unittest discover -s scripts/open_lookup_etl -v
```
