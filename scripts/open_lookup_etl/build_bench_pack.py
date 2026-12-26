#!/usr/bin/env python3
"""Reproducible Open-Data ETL CLI for BondSmith v1.3 Physically Isolated Shards.

Ingests official open bulk dumps (`USPTO/Lowe`, `ORD`, `ChEMBL`, `SureChEMBL`, `BMRB`,
`OpenAlex`, plus record-level license-filtered `Europe PMC OA` / `ChemRxiv` / `Organic Syntheses`
DOI pointers) into 6 physically isolated SQLite shard files + `manifest.sha256.json`.

Strict Collective Database Isolation:
- `uspto_cc0.sqlite`            (CC0-1.0 / US Gov PD)
- `ord_cc_by_sa_4.sqlite`       (CC BY-SA 4.0 — physically separate file!)
- `chembl_cc_by_sa_3.sqlite`    (CC BY-SA 3.0 — physically separate file!)
- `surechembl_cc_by_4.sqlite`   (CC BY 4.0)
- `open_nmr_cc0_ccby.sqlite`    (BMRB PD / CC BY 4.0 — ZERO ODbL/NMRShiftDB2/NP-MRD)
- `openalex_cc0_meta.sqlite`    (CC0 bibliographic DOI metadata ONLY — ZERO procedure text)
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import sqlite3
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Tuple

from audit_license_firewall import (
    DataLicense,
    LicenseFirewallError,
    ShardIsolationTier,
    classify_prophetic_and_scale,
    deduplicate_docdb_families,
    enforce_ingestion_policy,
    parse_license_tag,
    strip_banned_identifiers,
    verify_shard_isolation,
)

SHARD_FILENAMES = {
    "uspto": "uspto_cc0.sqlite",
    "ord": "ord_cc_by_sa_4.sqlite",
    "chembl": "chembl_cc_by_sa_3.sqlite",
    "surechembl": "surechembl_cc_by_4.sqlite",
    "open_nmr": "open_nmr_cc0_ccby.sqlite",
    "openalex": "openalex_cc0_meta.sqlite",
}

TASL_MAP = {
    "uspto": "USPTO Patent Reaction Corpus (Lowe, CC0-1.0 / US Gov Public Domain); https://doi.org/10.6084/m9.figshare.5104873",
    "ord": "Open Reaction Database (ord-data, CC BY-SA 4.0); https://open-reaction-database.org",
    "chembl": "ChEMBL Database (EMBL-EBI, CC BY-SA 3.0); https://www.ebi.ac.uk/chembl/",
    "surechembl": "SureChEMBL Patent Chemistry Index (EMBL-EBI, CC BY 4.0); https://www.surechembl.org",
    "open_nmr": "Biological Magnetic Resonance Data Bank (BMRB, Public Domain / CC BY 4.0); https://bmrb.io",
    "openalex": "OpenAlex Bibliographic Metadata Strip (CC0-1.0); https://openalex.org",
}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def load_records_file(path: Path) -> List[Dict[str, Any]]:
    """Load records from `.jsonl`, `.jsonl.gz`, `.json`, `.tsv`, or `.csv`."""
    name = path.name.lower()
    if name.endswith(".jsonl.gz"):
        with gzip.open(path, "rt", encoding="utf-8") as fh:
            return [json.loads(line) for line in fh if line.strip()]
    if name.endswith(".jsonl"):
        with path.open("r", encoding="utf-8") as fh:
            return [json.loads(line) for line in fh if line.strip()]
    if name.endswith(".json"):
        with path.open("r", encoding="utf-8") as fh:
            data = json.load(fh)
            return data if isinstance(data, list) else [data]
    if name.endswith(".tsv") or name.endswith(".csv"):
        delim = "\t" if name.endswith(".tsv") else ","
        with path.open("r", encoding="utf-8", newline="") as fh:
            return list(csv.DictReader(fh, delimiter=delim))
    return []


def _init_meta(
    conn: sqlite3.Connection,
    shard_name: str,
    source: str,
    license_val: DataLicense,
    tier: ShardIsolationTier,
    tasl: str,
) -> None:
    conn.execute(
        "CREATE TABLE IF NOT EXISTS _shard_meta (key TEXT PRIMARY KEY, value TEXT NOT NULL)"
    )
    rows = [
        ("shard_name", shard_name),
        ("source", source),
        ("license", license_val.value),
        ("isolation_tier", tier.value),
        ("attribution_tasl", tasl),
        ("schema_version", "1.3.0"),
        ("built_at_utc", datetime.now(timezone.utc).isoformat()),
    ]
    conn.executemany("INSERT OR REPLACE INTO _shard_meta(key, value) VALUES (?, ?)", rows)


def _init_reaction_db(
    path: Path,
    shard_name: str,
    source: str,
    license_val: DataLicense,
    tier: ShardIsolationTier,
    tasl: str,
) -> sqlite3.Connection:
    if path.exists():
        path.unlink()
    conn = sqlite3.connect(path)
    conn.executescript(
        """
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
        CREATE INDEX IF NOT EXISTS idx_rxn_product_ik ON reactions(product_inchikey);
        """
    )
    _init_meta(conn, shard_name, source, license_val, tier, tasl)
    return conn


def _init_surechembl_db(path: Path) -> sqlite3.Connection:
    if path.exists():
        path.unlink()
    conn = sqlite3.connect(path)
    conn.executescript(
        """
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
        CREATE INDEX IF NOT EXISTS idx_sc_conn ON patent_compounds(connectivity_layer);
        """
    )
    _init_meta(
        conn,
        SHARD_FILENAMES["surechembl"],
        "SureChEMBL",
        DataLicense.CC_BY_4,
        ShardIsolationTier.GREEN_CLEAN,
        TASL_MAP["surechembl"],
    )
    return conn


def _init_chembl_db(path: Path) -> sqlite3.Connection:
    if path.exists():
        path.unlink()
    conn = sqlite3.connect(path)
    conn.executescript(
        """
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
        CREATE INDEX IF NOT EXISTS idx_chembl_conn ON chembl_compounds(connectivity_layer);
        """
    )
    _init_meta(
        conn,
        SHARD_FILENAMES["chembl"],
        "ChEMBL",
        DataLicense.CC_BY_SA_3,
        ShardIsolationTier.GREEN_ISOLATED_SHARE_ALIKE,
        TASL_MAP["chembl"],
    )
    return conn


def _init_open_nmr_db(path: Path) -> sqlite3.Connection:
    if path.exists():
        path.unlink()
    conn = sqlite3.connect(path)
    conn.executescript(
        """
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
        CREATE INDEX IF NOT EXISTS idx_nmr_nuc ON reference_nmr_spectra(nucleus);
        """
    )
    _init_meta(
        conn,
        SHARD_FILENAMES["open_nmr"],
        "BMRB",
        DataLicense.CC_BY_4,
        ShardIsolationTier.GREEN_CLEAN,
        TASL_MAP["open_nmr"],
    )
    return conn


def _init_openalex_db(path: Path) -> sqlite3.Connection:
    if path.exists():
        path.unlink()
    conn = sqlite3.connect(path)
    conn.executescript(
        """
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
        CREATE INDEX IF NOT EXISTS idx_meta_class ON metadata_pointers(transformation_class);
        """
    )
    _init_meta(
        conn,
        SHARD_FILENAMES["openalex"],
        "OpenAlex",
        DataLicense.CC0,
        ShardIsolationTier.GREEN_CLEAN,
        TASL_MAP["openalex"],
    )
    return conn


def _insert_reaction_row(conn: sqlite3.Connection, rec: Dict[str, Any], tasl: str) -> None:
    prophetic, scale_class = classify_prophetic_and_scale(rec)
    conn.execute(
        """
        INSERT OR REPLACE INTO reactions (
            record_id, source, license, attribution_tasl, transformation_class, condition_cluster,
            reaction_smiles, reactant_fg_tags, product_fg_tags, reactant_inchikeys, product_inchikey,
            catalyst, catalyst_equiv, ligand, ligand_equiv, base, base_equiv, reagents_json,
            solvent, temp_c, time_hours, atmosphere, yield_pct, scale_class, scale_mmol,
            prophetic, docdb_family_id, publication_id, doi_or_patent, year, metal, workup_tags
        ) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
        """,
        (
            str(rec["record_id"]),
            str(rec.get("source", "USPTO/Lowe")),
            parse_license_tag(str(rec.get("license", "CC0-1.0"))).value,
            str(rec.get("attribution_tasl") or tasl),
            str(rec.get("transformation_class", "general")),
            str(rec.get("condition_cluster", "Standard Conditions")),
            str(rec.get("reaction_smiles", "")),
            str(rec.get("reactant_fg_tags", "")),
            str(rec.get("product_fg_tags", "")),
            str(rec.get("reactant_inchikeys", "")),
            str(rec.get("product_inchikey", "")),
            str(rec.get("catalyst", "None")),
            rec.get("catalyst_equiv"),
            str(rec.get("ligand", "None")),
            rec.get("ligand_equiv"),
            str(rec.get("base", "None")),
            rec.get("base_equiv"),
            json.dumps(rec.get("reagents", []))
            if not isinstance(rec.get("reagents_json"), str)
            else rec["reagents_json"],
            str(rec.get("solvent", "")),
            rec.get("temp_c"),
            rec.get("time_hours"),
            str(rec.get("atmosphere", "N2")),
            None if prophetic else rec.get("yield_pct"),
            scale_class,
            rec.get("scale_mmol"),
            1 if prophetic else 0,
            str(rec.get("docdb_family_id") or rec["record_id"]),
            str(rec.get("publication_id") or rec["record_id"]),
            str(rec.get("doi_or_patent") or rec.get("publication_id") or rec["record_id"]),
            int(rec.get("year") or 2020),
            str(rec.get("metal", "None")),
            str(rec.get("workup_tags", "")),
        ),
    )


def build_bench_pack(input_dir: Path, output_dir: Path) -> Dict[str, Any]:
    """Ingest open bulk files in `input_dir` through the License Firewall into 6 isolated shards."""
    output_dir.mkdir(parents=True, exist_ok=True)
    shard_paths = {k: output_dir / fname for k, fname in SHARD_FILENAMES.items()}

    conns = {
        "uspto": _init_reaction_db(
            shard_paths["uspto"],
            SHARD_FILENAMES["uspto"],
            "USPTO/Lowe",
            DataLicense.CC0,
            ShardIsolationTier.GREEN_CLEAN,
            TASL_MAP["uspto"],
        ),
        "ord": _init_reaction_db(
            shard_paths["ord"],
            SHARD_FILENAMES["ord"],
            "ORD",
            DataLicense.CC_BY_SA_4,
            ShardIsolationTier.GREEN_ISOLATED_SHARE_ALIKE,
            TASL_MAP["ord"],
        ),
        "chembl": _init_chembl_db(shard_paths["chembl"]),
        "surechembl": _init_surechembl_db(shard_paths["surechembl"]),
        "open_nmr": _init_open_nmr_db(shard_paths["open_nmr"]),
        "openalex": _init_openalex_db(shard_paths["openalex"]),
    }

    audit = {
        "accepted_green_clean": 0,
        "accepted_isolated_share_alike": 0,
        "demoted_yellow_link_only": 0,
        "rejected_hard_red": 0,
        "stripped_cas_p231_fields": 0,
        "docdb_duplicates_collapsed": 0,
        "rejected_reasons": [],
    }

    uspto_buffer: List[Dict[str, Any]] = []
    ord_buffer: List[Dict[str, Any]] = []

    try:
        if input_dir.exists():
            for file_path in sorted(input_dir.iterdir()):
                if not file_path.is_file():
                    continue
                if not any(
                    file_path.name.lower().endswith(ext)
                    for ext in (".jsonl", ".jsonl.gz", ".json", ".tsv", ".csv")
                ):
                    continue
                records = load_records_file(file_path)
                for raw_rec in records:
                    source = str(raw_rec.get("source") or file_path.stem)
                    lic = parse_license_tag(str(raw_rec.get("license", "Unknown")))
                    has_proc = bool(
                        raw_rec.get("procedure_text")
                        or raw_rec.get("full_text")
                        or raw_rec.get("has_procedure_text")
                    )

                    # Strip P231 / CAS RN first for Wikidata/clean sources; reject explicit bulk CAS sources!
                    is_bulk_cas_source = any(
                        tok in source.lower()
                        for tok in ("cas_common_chemistry", "cas common chemistry", "cas-common", "wikidata_p231")
                    )
                    cleaned, stripped_keys = strip_banned_identifiers(raw_rec)
                    audit["stripped_cas_p231_fields"] += len(stripped_keys)

                    try:
                        decision = enforce_ingestion_policy(
                            source=source,
                            license_tag=lic,
                            has_procedure_text=has_proc,
                            contains_bulk_cas_rn=is_bulk_cas_source,
                        )
                    except LicenseFirewallError as exc:
                        audit["rejected_hard_red"] += 1
                        audit["rejected_reasons"].append(str(exc))
                        continue

                    # YELLOW: strip any procedure/full text and store strictly CC0 DOI pointer
                    if decision.tier == ShardIsolationTier.YELLOW_METADATA_LINK_ONLY:
                        audit["demoted_yellow_link_only"] += 1
                        cleaned.pop("procedure_text", None)
                        cleaned.pop("full_text", None)
                        doi = str(cleaned.get("doi") or cleaned.get("doi_or_patent") or "").strip()
                        if doi and decision.target_shard_name == SHARD_FILENAMES["openalex"]:
                            conns["openalex"].execute(
                                """
                                INSERT OR REPLACE INTO metadata_pointers (
                                    doi, title, journal, year, transformation_class,
                                    source_kind, badge, external_url, license
                                ) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?)
                                """,
                                (
                                    doi,
                                    str(cleaned.get("title", "External Literature Reference")),
                                    str(cleaned.get("journal", source)),
                                    int(cleaned.get("year") or 2020),
                                    str(cleaned.get("transformation_class", "general")),
                                    "orgsynth_external_doi"
                                    if "OrgSynth" in decision.badge_label
                                    else "cc0_demoted_link",
                                    decision.badge_label,
                                    str(cleaned.get("external_url") or f"https://doi.org/{doi}"),
                                    DataLicense.CC0.value,
                                ),
                            )
                        continue

                    # GREEN / GREEN_ISOLATED_SHARE_ALIKE routing by canonical shard target
                    if decision.tier == ShardIsolationTier.GREEN_ISOLATED_SHARE_ALIKE:
                        audit["accepted_isolated_share_alike"] += 1
                    else:
                        audit["accepted_green_clean"] += 1

                    target = decision.target_shard_name
                    if target == SHARD_FILENAMES["uspto"]:
                        uspto_buffer.append(cleaned)
                    elif target == SHARD_FILENAMES["ord"]:
                        ord_buffer.append(cleaned)
                    elif target == SHARD_FILENAMES["chembl"]:
                        ik = str(cleaned["inchikey"]).upper()
                        conns["chembl"].execute(
                            """
                            INSERT OR REPLACE INTO chembl_compounds (
                                chembl_id, inchikey, connectivity_layer, smiles, preferred_name,
                                max_phase, target_count, bioactivity_count, top_target_summary,
                                pubchem_cid, license, attribution_tasl
                            ) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
                            """,
                            (
                                str(cleaned["chembl_id"]),
                                ik,
                                ik[:14],
                                str(cleaned.get("smiles", "")),
                                str(cleaned.get("preferred_name", cleaned["chembl_id"])),
                                float(cleaned.get("max_phase", 0.0)),
                                int(cleaned.get("target_count", 0)),
                                int(cleaned.get("bioactivity_count", 0)),
                                str(cleaned.get("top_target_summary", "")),
                                cleaned.get("pubchem_cid"),
                                DataLicense.CC_BY_SA_3.value,
                                TASL_MAP["chembl"],
                            ),
                        )
                    elif target == SHARD_FILENAMES["surechembl"]:
                        ik = str(cleaned["inchikey"]).upper()
                        conns["surechembl"].execute(
                            """
                            INSERT OR REPLACE INTO patent_compounds (
                                record_id, inchikey, connectivity_layer, smiles, preferred_name,
                                surechembl_id, pubchem_cid, docdb_family_id, patent_id,
                                priority_year, patent_family_count, license, attribution_tasl
                            ) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
                            """,
                            (
                                str(cleaned.get("record_id") or cleaned["surechembl_id"]),
                                ik,
                                ik[:14],
                                str(cleaned.get("smiles", "")),
                                str(cleaned.get("preferred_name", cleaned["surechembl_id"])),
                                str(cleaned["surechembl_id"]),
                                cleaned.get("pubchem_cid"),
                                str(cleaned.get("docdb_family_id", "DOCDB-UNKNOWN")),
                                str(cleaned.get("patent_id", "")),
                                int(cleaned.get("priority_year") or 2020),
                                int(cleaned.get("patent_family_count") or 1),
                                DataLicense.CC_BY_4.value,
                                TASL_MAP["surechembl"],
                            ),
                        )
                    elif target == SHARD_FILENAMES["open_nmr"]:
                        ik = str(cleaned["inchikey"]).upper()
                        conns["open_nmr"].execute(
                            """
                            INSERT OR REPLACE INTO reference_nmr_spectra (
                                spectrum_id, compound_name, inchikey, connectivity_layer, smiles,
                                nucleus, solvent, frequency_mhz, peaks_json, source_id, source_doi,
                                license, attribution_tasl
                            ) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
                            """,
                            (
                                str(cleaned["spectrum_id"]),
                                str(cleaned["compound_name"]),
                                ik,
                                ik[:14],
                                str(cleaned.get("smiles", "")),
                                str(cleaned.get("nucleus", "1H")),
                                str(cleaned.get("solvent", "CDCl3")),
                                float(cleaned.get("frequency_mhz", 500.0)),
                                json.dumps(cleaned.get("peaks", []))
                                if not isinstance(cleaned.get("peaks_json"), str)
                                else cleaned["peaks_json"],
                                str(cleaned.get("source_id", cleaned["spectrum_id"])),
                                str(cleaned.get("source_doi", "")),
                                lic.value,
                                TASL_MAP["open_nmr"],
                            ),
                        )
                    elif target == SHARD_FILENAMES["openalex"]:
                        doi = str(cleaned.get("doi") or cleaned.get("doi_or_patent") or "").strip()
                        if doi:
                            conns["openalex"].execute(
                                """
                                INSERT OR REPLACE INTO metadata_pointers (
                                    doi, title, journal, year, transformation_class,
                                    source_kind, badge, external_url, license
                                ) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?)
                                """,
                                (
                                    doi,
                                    str(cleaned.get("title", "")),
                                    str(cleaned.get("journal", source)),
                                    int(cleaned.get("year") or 2020),
                                    str(cleaned.get("transformation_class", "general")),
                                    "openalex_cc0",
                                    decision.badge_label,
                                    str(cleaned.get("external_url") or f"https://doi.org/{doi}"),
                                    DataLicense.CC0.value,
                                ),
                            )

        # Deduplicate DOCDB patent families inside USPTO & ORD buffers separately (never merged!)
        uspto_dedup, uspto_collapsed = deduplicate_docdb_families(uspto_buffer)
        ord_dedup, ord_collapsed = deduplicate_docdb_families(ord_buffer)
        audit["docdb_duplicates_collapsed"] = uspto_collapsed + ord_collapsed

        for rec in uspto_dedup:
            _insert_reaction_row(conns["uspto"], rec, TASL_MAP["uspto"])
        for rec in ord_dedup:
            _insert_reaction_row(conns["ord"], rec, TASL_MAP["ord"])

        for conn in conns.values():
            conn.commit()
    finally:
        for conn in conns.values():
            conn.close()

    # Post-build verification of Collective Database Isolation across all 6 physical shards.
    verify_shard_isolation(shard_paths)

    manifest = {
        "manifest_version": "1.3.0",
        "built_at_utc": datetime.now(timezone.utc).isoformat(),
        "collective_database_isolation_verified": True,
        "shards": {
            key: {
                "filename": fname,
                "sha256": sha256_file(shard_paths[key]),
                "bytes": shard_paths[key].stat().st_size,
                "attribution_tasl": TASL_MAP[key],
            }
            for key, fname in SHARD_FILENAMES.items()
        },
        "firewall_audit": audit,
    }
    manifest_path = output_dir / "manifest.sha256.json"
    manifest_path.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return manifest


def main(argv: Optional[List[str]] = None) -> int:
    parser = argparse.ArgumentParser(
        description="Build BondSmith v1.3 physically isolated open-data SQLite shards + SHA-256 manifest."
    )
    parser.add_argument(
        "--input-dir",
        type=Path,
        required=True,
        help="Directory containing open bulk dump files (.jsonl, .jsonl.gz, .json, .tsv, .csv).",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        required=True,
        help="Target directory for the 6 physically isolated SQLite shards and manifest.sha256.json.",
    )
    args = parser.parse_args(argv)
    manifest = build_bench_pack(args.input_dir, args.output_dir)
    print(json.dumps(manifest["firewall_audit"], indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
