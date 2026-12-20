#!/usr/bin/env python3
"""Deterministically build `tests/oracle/manifest.json` with SHA-256 checksums and provenance.

Enforces the BondSmith Clean-Room License Firewall:
ONLY CC0-1.0, Public Domain, MIT, Apache-2.0, and BSD-3-Clause provenance allowed.
Zero ODbL, nmrshiftdb2, GPL, LGPL, or proprietary data permitted.
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Any

ORACLE_ROOT = Path(__file__).resolve().parent.parent
MANIFEST_PATH = ORACLE_ROOT / "manifest.json"
BMRB_SOURCES_PATH = ORACLE_ROOT / "fixtures" / "bmrb" / "bmrb_sources.json"
GOLDEN_DIR = ORACLE_ROOT / "golden"
SCRIPTS_DIR = ORACLE_ROOT / "scripts"

ALLOWED_LICENSES = {
    "CC0-1.0",
    "MIT",
    "Apache-2.0",
    "BSD-3-Clause",
    "Public-Domain",
}
FORBIDDEN_TOKENS = ("odbl", "nmrshiftdb", "gpl", "lgpl", "proprietary", "revvity", "mestrelab")


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def assert_license_clean(license_id: str, provenance: str) -> None:
    if license_id not in ALLOWED_LICENSES:
        raise ValueError(f"Disallowed license '{license_id}' (allowed: {sorted(ALLOWED_LICENSES)})")
    lower = f"{license_id} {provenance}".lower()
    for tok in FORBIDDEN_TOKENS:
        if tok in lower:
            raise ValueError(f"Forbidden license/provenance token '{tok}' found in: {provenance}")


def build_manifest() -> dict[str, Any]:
    if not BMRB_SOURCES_PATH.exists():
        raise FileNotFoundError(f"Missing {BMRB_SOURCES_PATH}; run fetch_bmrb_fixtures.py first")

    bmrb_sources: list[dict[str, Any]] = json.loads(BMRB_SOURCES_PATH.read_text(encoding="utf-8"))
    fixtures_entries = []
    all_hashed_files: list[dict[str, Any]] = []

    for rec in sorted(bmrb_sources, key=lambda r: r["id"]):
        assert_license_clean(rec["license"], rec.get("source_repository", ""))
        files_checked = []
        for f in sorted(rec["files"], key=lambda x: x["path"]):
            fp = ORACLE_ROOT / f["path"]
            if not fp.exists():
                raise FileNotFoundError(f"Fixture file missing on disk: {fp}")
            actual_sha = sha256_file(fp)
            actual_bytes = fp.stat().st_size
            entry = {
                "path": f["path"],
                "source_url": f["source_url"],
                "bytes": actual_bytes,
                "sha256": actual_sha,
                "license": rec["license"],
            }
            files_checked.append(entry)
            all_hashed_files.append(entry)

        fixtures_entries.append(
            {
                "id": rec["id"],
                "bmrb_id": rec["bmrb_id"],
                "compound_name": rec["compound_name"],
                "formula": rec["formula"],
                "experiment": rec["experiment"],
                "license": rec["license"],
                "license_url": rec["license_url"],
                "source_repository": rec["source_repository"],
                "entry_url": rec["entry_url"],
                "notes": rec["notes"],
                "total_bytes": sum(x["bytes"] for x in files_checked),
                "files": files_checked,
            }
        )

    # Hash bmrb_sources.json itself
    bmrb_sources_rel = str(BMRB_SOURCES_PATH.relative_to(ORACLE_ROOT))
    all_hashed_files.append(
        {
            "path": bmrb_sources_rel,
            "bytes": BMRB_SOURCES_PATH.stat().st_size,
            "sha256": sha256_file(BMRB_SOURCES_PATH),
            "license": "CC0-1.0",
        }
    )

    # Golden files
    golden_entries = []
    for gp in sorted(GOLDEN_DIR.glob("*.json")):
        data = json.loads(gp.read_text(encoding="utf-8"))
        lic = data.get("license", "")
        prov = data.get("provenance", "")
        assert_license_clean(lic, prov)
        rel = str(gp.relative_to(ORACLE_ROOT))
        actual_sha = sha256_file(gp)
        actual_bytes = gp.stat().st_size
        entry = {
            "path": rel,
            "suite": data.get("suite"),
            "schema_version": data.get("schema_version"),
            "generator": data.get("generator"),
            "license": lic,
            "provenance": prov,
            "summary": data.get("summary", {}),
            "bytes": actual_bytes,
            "sha256": actual_sha,
        }
        golden_entries.append(entry)
        all_hashed_files.append(
            {
                "path": rel,
                "bytes": actual_bytes,
                "sha256": actual_sha,
                "license": lic,
            }
        )

    # Scripts
    script_entries = []
    for sp in sorted(SCRIPTS_DIR.glob("*.py")):
        rel = str(sp.relative_to(ORACLE_ROOT))
        entry = {
            "path": rel,
            "bytes": sp.stat().st_size,
            "sha256": sha256_file(sp),
            "license": "MIT",
        }
        script_entries.append(entry)

    total_assertions = sum(
        int(g["summary"].get("assertion_count", 0)) for g in golden_entries
    )
    fixture_bytes = sum(f["total_bytes"] for f in fixtures_entries)
    golden_bytes = sum(g["bytes"] for g in golden_entries)

    manifest = {
        "schema_version": "1.0.0",
        "project": "BondSmith",
        "purpose": "BondSmith Oracle Infrastructure Pinned Provenance & SHA-256 Manifest",
        "license_firewall": {
            "allowed_licenses": sorted(ALLOWED_LICENSES),
            "forbidden_sources": ["ODbL", "nmrshiftdb2", "GPL", "LGPL", "proprietary vendor files"],
            "verified_clean": True,
        },
        "summary": {
            "bmrb_fixture_count": len(fixtures_entries),
            "bmrb_fixture_bytes": fixture_bytes,
            "golden_file_count": len(golden_entries),
            "golden_bytes": golden_bytes,
            "total_pinned_files": len(all_hashed_files),
            "total_pinned_bytes": sum(x["bytes"] for x in all_hashed_files),
            "total_oracle_assertions": total_assertions,
        },
        "fixtures": {
            "bmrb": fixtures_entries,
        },
        "golden": golden_entries,
        "scripts": script_entries,
        "checksums": sorted(all_hashed_files, key=lambda x: x["path"]),
    }
    return manifest


def main() -> int:
    manifest = build_manifest()
    MANIFEST_PATH.write_text(json.dumps(manifest, indent=2, sort_keys=False) + "\n", encoding="utf-8")
    s = manifest["summary"]
    print(
        f"[ok] Manifest written to {MANIFEST_PATH.name}: "
        f"{s['bmrb_fixture_count']} BMRB fixtures ({s['bmrb_fixture_bytes'] / (1024*1024):.2f} MiB), "
        f"{s['golden_file_count']} golden files ({s['golden_bytes'] / 1024:.1f} KiB), "
        f"{s['total_pinned_files']} SHA-256 pinned files, "
        f"{s['total_oracle_assertions']} total assertions"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
