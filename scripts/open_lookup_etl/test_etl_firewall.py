#!/usr/bin/env python3
"""Adversarial unit & integration tests for the BondSmith v1.3 Open-Data ETL License Firewall."""

from __future__ import annotations

import json
import sqlite3
import tempfile
import unittest
from pathlib import Path

from audit_license_firewall import (
    DataLicense,
    LicenseFirewallError,
    ShardIsolationTier,
    classify_prophetic_and_scale,
    deduplicate_docdb_families,
    enforce_ingestion_policy,
    strip_banned_identifiers,
    verify_shard_isolation,
)
from build_bench_pack import SHARD_FILENAMES, build_bench_pack, sha256_file


class TestLicenseFirewallAndEtl(unittest.TestCase):
    def test_hard_red_rejections(self) -> None:
        # 1. Hostile bulk CAS RN / Wikidata P231
        with self.assertRaises(LicenseFirewallError):
            enforce_ingestion_policy("Wikidata", DataLicense.CC0, contains_bulk_cas_rn=True)
        with self.assertRaises(LicenseFirewallError):
            enforce_ingestion_policy("CAS Common Chemistry", DataLicense.CC_BY_NC)

        # 2. ODbL / NMRShiftDB2 banned from MIT core
        with self.assertRaises(LicenseFirewallError):
            enforce_ingestion_policy("NMRShiftDB2", DataLicense.ODBL)

        # 3. NP-MRD (CC BY-NC 4.0) banned from core
        with self.assertRaises(LicenseFirewallError):
            enforce_ingestion_policy("NP-MRD", DataLicense.CC_BY_NC)

        # 4. Paywalled publisher full-text / SI PDFs banned
        for pub in ("ACS_SI", "Wiley FullText", "Elsevier", "RSC_SI", "Thieme"):
            with self.assertRaises(LicenseFirewallError, msg=f"Must reject {pub}"):
                enforce_ingestion_policy(pub, DataLicense.ALL_RIGHTS_RESERVED, has_procedure_text=True)

    def test_yellow_demotions_orgsynth_epmc_chemrxiv_zinc(self) -> None:
        # Organic Syntheses prose MUST be stripped -> external DOI metadata pointer only
        orgsynth = enforce_ingestion_policy(
            "Organic Syntheses", DataLicense.ALL_RIGHTS_RESERVED, has_procedure_text=True
        )
        self.assertEqual(orgsynth.tier, ShardIsolationTier.YELLOW_METADATA_LINK_ONLY)
        self.assertFalse(orgsynth.allowed_to_store_body)
        self.assertTrue(orgsynth.strip_procedure_text)
        self.assertEqual(orgsynth.badge_label, "[OrgSynth Checked — External DOI]")

        # Europe PMC OA & ChemRxiv: NC/ND demoted; CC BY accepted; CC BY-SA isolated
        epmc_nc = enforce_ingestion_policy("Europe PMC OA", DataLicense.CC_BY_NC, has_procedure_text=True)
        self.assertEqual(epmc_nc.tier, ShardIsolationTier.YELLOW_METADATA_LINK_ONLY)
        self.assertTrue(epmc_nc.strip_procedure_text)

        chemrxiv_nd = enforce_ingestion_policy("ChemRxiv", DataLicense.CC_BY_ND, has_procedure_text=True)
        self.assertEqual(chemrxiv_nd.tier, ShardIsolationTier.YELLOW_METADATA_LINK_ONLY)

        chemrxiv_by = enforce_ingestion_policy("ChemRxiv", DataLicense.CC_BY_4, has_procedure_text=True)
        self.assertEqual(chemrxiv_by.tier, ShardIsolationTier.GREEN_CLEAN)

        epmc_sa = enforce_ingestion_policy("Europe PMC OA", DataLicense.CC_BY_SA_4, has_procedure_text=True)
        self.assertEqual(epmc_sa.tier, ShardIsolationTier.GREEN_ISOLATED_SHARE_ALIKE)

        # ZINC22 bulk re-hosting disabled
        zinc = enforce_ingestion_policy("ZINC22", DataLicense.CC0)
        self.assertEqual(zinc.tier, ShardIsolationTier.YELLOW_METADATA_LINK_ONLY)
        self.assertFalse(zinc.allowed_to_store_body)

    def test_strip_banned_identifiers_removes_p231_and_cas(self) -> None:
        raw = {
            "source": "Wikidata",
            "license": "CC0-1.0",
            "inchikey": "BSYNRYMUTXBXSQ-UHFFFAOYSA-N",
            "pubchem_cid": 2244,
            "P231": "50-78-2",
            "wikidata_p231": "50-78-2",
            "nested": {"cas_registry_number": "50-78-2", "hidden": "64-17-5", "keep": "Q18216"},
        }
        cleaned, stripped = strip_banned_identifiers(raw)
        self.assertEqual(len(stripped), 4)
        self.assertNotIn("P231", cleaned)
        self.assertNotIn("wikidata_p231", cleaned)
        self.assertEqual(cleaned["nested"], {"keep": "Q18216"})
        self.assertEqual(cleaned["inchikey"], "BSYNRYMUTXBXSQ-UHFFFAOYSA-N")

    def test_docdb_11x_dedup_prophetic_and_hte_classification(self) -> None:
        dup_batch = [
            {
                "record_id": f"USPTO-DUP-{i:02d}",
                "source": "USPTO/Lowe",
                "transformation_class": "suzuki_miyaura",
                "condition_cluster": "Pd(dppf)Cl2 / K2CO3",
                "docdb_family_id": "DOCDB-FAM-52849102",
                "publication_id": "US9012345B2" if i == 0 else f"EP281234{i}A1",
                "yield_pct": 88.0,
                "scale_mmol": 5.0,
                "year": 2015,
            }
            for i in range(11)
        ]
        canonical, collapsed = deduplicate_docdb_families(dup_batch)
        self.assertEqual(len(canonical), 1)
        self.assertEqual(collapsed, 10)
        self.assertEqual(canonical[0]["collapsed_family_count"], 11)
        self.assertEqual(canonical[0]["publication_id"], "US9012345B2")

        prophetic, scale_p = classify_prophetic_and_scale(
            {"source": "USPTO/Lowe", "yield_pct": None, "notes": "prophetic claim"}
        )
        self.assertTrue(prophetic)
        self.assertEqual(scale_p, "flask_prep")

        prophetic_hte, scale_hte = classify_prophetic_and_scale(
            {"source": "ORD", "yield_pct": 82.0, "scale_mmol": 0.002}
        )
        self.assertFalse(prophetic_hte)
        self.assertEqual(scale_hte, "nanomole_hte")

    def test_end_to_end_build_bench_pack_isolation_and_manifest(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            in_dir = Path(tmp) / "raw_dumps"
            out_dir = Path(tmp) / "isolated_pack"
            in_dir.mkdir()

            # Mixed friendly + hostile records across all tiers
            mixed_records = [
                # 3 duplicate USPTO CC0 filings -> should collapse 3 -> 1
                {
                    "record_id": "USPTO-1",
                    "source": "USPTO/Lowe",
                    "license": "CC0-1.0",
                    "transformation_class": "suzuki_miyaura",
                    "condition_cluster": "Pd(dppf)Cl2 / K2CO3",
                    "reaction_smiles": "Brc1ccccc1.OB(O)c1ccccc1>>c1ccc(-c2ccccc2)cc1",
                    "yield_pct": 89.0,
                    "docdb_family_id": "DOCDB-FAM-1",
                    "publication_id": "US9000001B2",
                    "year": 2016,
                    "P231": "50-78-2",
                },
                {
                    "record_id": "USPTO-2",
                    "source": "USPTO/Lowe",
                    "license": "CC0-1.0",
                    "transformation_class": "suzuki_miyaura",
                    "condition_cluster": "Pd(dppf)Cl2 / K2CO3",
                    "reaction_smiles": "Brc1ccccc1.OB(O)c1ccccc1>>c1ccc(-c2ccccc2)cc1",
                    "yield_pct": 89.0,
                    "docdb_family_id": "DOCDB-FAM-1",
                    "publication_id": "EP3000001A1",
                    "year": 2016,
                },
                {
                    "record_id": "USPTO-3",
                    "source": "USPTO/Lowe",
                    "license": "CC0-1.0",
                    "transformation_class": "suzuki_miyaura",
                    "condition_cluster": "Pd(dppf)Cl2 / K2CO3",
                    "reaction_smiles": "Brc1ccccc1.OB(O)c1ccccc1>>c1ccc(-c2ccccc2)cc1",
                    "yield_pct": 88.0,
                    "docdb_family_id": "DOCDB-FAM-1",
                    "publication_id": "WO2016000001A1",
                    "year": 2016,
                },
                # ORD CC BY-SA 4.0 nanomole HTE -> isolated ord_cc_by_sa_4.sqlite
                {
                    "record_id": "ORD-HTE-1",
                    "source": "ORD",
                    "license": "CC-BY-SA-4.0",
                    "transformation_class": "suzuki_miyaura",
                    "condition_cluster": "XPhos Pd G3 HTE",
                    "reaction_smiles": "Clc1ccccn1.OB(O)c1ccccc1>>c1ccc(-c2ccccn2)cc1",
                    "yield_pct": 83.0,
                    "scale_mmol": 0.002,
                    "docdb_family_id": "ord-hte-1",
                    "publication_id": "ord-hte-1",
                    "year": 2022,
                },
                # ChEMBL CC BY-SA 3.0 -> isolated chembl_cc_by_sa_3.sqlite
                {
                    "source": "ChEMBL",
                    "license": "CC-BY-SA-3.0",
                    "chembl_id": "CHEMBL25",
                    "inchikey": "BSYNRYMUTXBXSQ-UHFFFAOYSA-N",
                    "smiles": "CC(=O)Oc1ccccc1C(=O)O",
                    "preferred_name": "Aspirin",
                    "max_phase": 4.0,
                    "target_count": 214,
                    "bioactivity_count": 1850,
                    "pubchem_cid": 2244,
                },
                # SureChEMBL CC BY 4.0 -> surechembl_cc_by_4.sqlite
                {
                    "source": "SureChEMBL",
                    "license": "CC-BY-4.0",
                    "surechembl_id": "SCHEMBL1242",
                    "inchikey": "BSYNRYMUTXBXSQ-UHFFFAOYSA-N",
                    "smiles": "CC(=O)Oc1ccccc1C(=O)O",
                    "preferred_name": "Aspirin",
                    "docdb_family_id": "DOCDB-FAM-ASP",
                    "patent_id": "US644077A",
                    "priority_year": 1900,
                    "patent_family_count": 142,
                },
                # BMRB CC BY 4.0 NMR -> open_nmr_cc0_ccby.sqlite
                {
                    "source": "BMRB",
                    "license": "CC-BY-4.0",
                    "spectrum_id": "BMRB-1",
                    "compound_name": "Benzene",
                    "inchikey": "UHOVQNZJYSORNB-UHFFFAOYSA-N",
                    "smiles": "c1ccccc1",
                    "nucleus": "1H",
                    "solvent": "CDCl3",
                    "frequency_mhz": 500.0,
                    "peaks": [{"ppm": 7.36, "multiplicity": "s", "j_hz": [], "integration": 6.0}],
                    "source_id": "bmse000801",
                    "source_doi": "10.13018/BMSE000801",
                },
                # YELLOW: Organic Syntheses with procedure prose -> prose MUST be stripped, DOI kept
                {
                    "source": "Organic Syntheses",
                    "license": "All-Rights-Reserved",
                    "doi": "10.15227/orgsyn.090.0251",
                    "title": "Checked Suzuki Coupling",
                    "journal": "Organic Syntheses",
                    "year": 2013,
                    "transformation_class": "suzuki_miyaura",
                    "procedure_text": "SECRET COPYRIGHTED PROSE THAT MUST NEVER ENTER SQLITE",
                },
                # YELLOW: Europe PMC CC BY-NC -> full text stripped, DOI link kept
                {
                    "source": "Europe PMC OA",
                    "license": "CC-BY-NC",
                    "doi": "10.1000/epmc.nc.001",
                    "title": "Non-Commercial Open Access Article",
                    "journal": "Open J Chem",
                    "year": 2023,
                    "transformation_class": "suzuki_miyaura",
                    "full_text": "NC FULL TEXT MUST NOT ENTER SQLITE",
                },
                # HARD RED: NMRShiftDB2 (ODbL) -> rejected!
                {
                    "source": "NMRShiftDB2",
                    "license": "ODbL-1.0",
                    "spectrum_id": "BAD-ODBL",
                },
                # HARD RED: NP-MRD (CC BY-NC) -> rejected!
                {
                    "source": "NP-MRD",
                    "license": "CC-BY-NC",
                    "spectrum_id": "BAD-NPMRD",
                },
                # HARD RED: Paywalled ACS SI -> rejected!
                {
                    "source": "ACS_SI",
                    "license": "All-Rights-Reserved",
                    "procedure_text": "Paywalled SI text",
                },
                # HARD RED: CAS Common Chemistry -> rejected!
                {
                    "source": "CAS Common Chemistry",
                    "license": "CC-BY-NC",
                    "cas_rn": "50-78-2",
                },
            ]
            (in_dir / "mixed_bulk.jsonl").write_text(
                "\n".join(json.dumps(r) for r in mixed_records) + "\n", encoding="utf-8"
            )

            manifest = build_bench_pack(in_dir, out_dir)
            audit = manifest["firewall_audit"]

            self.assertEqual(audit["rejected_hard_red"], 4)
            self.assertEqual(audit["demoted_yellow_link_only"], 2)
            self.assertEqual(audit["docdb_duplicates_collapsed"], 2)
            self.assertGreaterEqual(audit["stripped_cas_p231_fields"], 2)

            # Verify SHA-256 manifest matches every physical SQLite shard on disk
            for key, fname in SHARD_FILENAMES.items():
                shard_file = out_dir / fname
                self.assertTrue(shard_file.exists())
                self.assertEqual(manifest["shards"][key]["sha256"], sha256_file(shard_file))

            # Verify USPTO has 1 deduped reaction & ORD has 1 HTE reaction (physically separated!)
            with sqlite3.connect(out_dir / SHARD_FILENAMES["uspto"]) as c:
                uspto_rows = c.execute("SELECT record_id, scale_class FROM reactions").fetchall()
                self.assertEqual(uspto_rows, [("USPTO-1", "flask_prep")])
            with sqlite3.connect(out_dir / SHARD_FILENAMES["ord"]) as c:
                ord_rows = c.execute("SELECT record_id, scale_class FROM reactions").fetchall()
                self.assertEqual(ord_rows, [("ORD-HTE-1", "nanomole_hte")])

            # Verify Organic Syntheses & EPMC NC prose NEVER entered openalex_cc0_meta.sqlite
            with sqlite3.connect(out_dir / SHARD_FILENAMES["openalex"]) as c:
                ptrs = c.execute("SELECT doi, badge FROM metadata_pointers ORDER BY doi").fetchall()
                self.assertEqual(
                    ptrs,
                    [
                        ("10.1000/epmc.nc.001", "[OpenAlex CC0 — External DOI]"),
                        ("10.15227/orgsyn.090.0251", "[OrgSynth Checked — External DOI]"),
                    ],
                )
            raw_bytes = (out_dir / SHARD_FILENAMES["openalex"]).read_bytes()
            self.assertNotIn(b"SECRET COPYRIGHTED PROSE", raw_bytes)
            self.assertNotIn(b"NC FULL TEXT MUST NOT ENTER", raw_bytes)

            # Verify Collective Database Isolation fails if two shards share one file path
            colliding = {k: out_dir / fname for k, fname in SHARD_FILENAMES.items()}
            colliding["ord"] = colliding["uspto"]
            with self.assertRaises(LicenseFirewallError):
                verify_shard_isolation(colliding)


if __name__ == "__main__":
    unittest.main()
