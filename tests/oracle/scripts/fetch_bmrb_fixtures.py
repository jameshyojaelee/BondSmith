#!/usr/bin/env python3
"""Deterministically fetch curated public CC0 BMRB Bruker 1D NMR fixtures.

All downloaded datasets originate from the Biological Magnetic Resonance Data Bank
(BMRB, https://bmrb.io/), a wwPDB Core Archive whose data files are released under
the CC0 1.0 Universal Public Domain Dedication (https://creativecommons.org/publicdomain/zero/1.0/).
"""

from __future__ import annotations

import hashlib
import json
import sys
import urllib.request
from pathlib import Path

ORACLE_ROOT = Path(__file__).resolve().parent.parent
FIXTURES_DIR = ORACLE_ROOT / "fixtures" / "bmrb"

BMRB_BASE = "https://bmrb.io/ftp/pub/bmrb/metabolomics/entry_directories"

# Curated compact Bruker 1D fixtures spanning key real-lab edge cases:
# - DTYPA=0 (i32) and DTYPA=2 (f64 Avance NEO)
# - BYTORDA=0 (LE) and BYTORDA=1 (BE) with mixed BYTORDP=0
# - GRPDLY present vs absent (DSPFVS=10/DECIM=6 and DSPFVS=12/DECIM=24 fallback)
# - DIGMOD=1 (standard digital) and DIGMOD=3 (baseopt with GRPDLY=76 double-shift trap)
# - Non-power-of-two TD=19478, positive/negative NC & NC_proc
# - 1H, 13C, and DEPT-135 (inverted CH2 polarity)
# - D2O, CDCl3, Acetone, and H2O+DMSO solvents
FIXTURES = [
    {
        "id": "bmse000001_1H",
        "bmrb_id": "bmse000001",
        "compound_name": "1,3-Diaminopropane",
        "formula": "C3H10N2",
        "experiment": "1H",
        "remote_rel": "bmse000001/nmr/set01/1H",
        "files": [
            "acqus",
            "fid",
            "pdata/1/procs",
            "pdata/1/1r",
            "pdata/1/1i",
            "pdata/1/title",
        ],
        "notes": "1H in D2O, DTYPA=0 (i32), BYTORDA=0 (LE), DSPFVS=20, GRPDLY=67.9856, non-pow2 TD=19478, SI=32768, NC=-6, NC_proc=-7, zgcppr",
    },
    {
        "id": "bmse000001_13C",
        "bmrb_id": "bmse000001",
        "compound_name": "1,3-Diaminopropane",
        "formula": "C3H10N2",
        "experiment": "13C",
        "remote_rel": "bmse000001/nmr/set01/13C",
        "files": [
            "acqus",
            "fid",
            "pdata/1/procs",
            "pdata/1/1r",
            "pdata/1/1i",
            "pdata/1/title",
        ],
        "notes": "13C in D2O, DTYPA=0 (i32), BYTORDA=0 (LE), DSPFVS=20, GRPDLY=67.9838, TD=65536, SI=32768, BC_mod=0, WDW=0 (r=0.99999999999996 vs TopSpin 1r)",
    },
    {
        "id": "bmse000427_1H",
        "bmrb_id": "bmse000427",
        "compound_name": "Phenylacetaldehyde",
        "formula": "C8H8O",
        "experiment": "1H",
        "remote_rel": "bmse000427/nmr/set01/1H",
        "files": [
            "acqus",
            "fid",
            "pdata/1/procs",
            "pdata/1/1r",
            "pdata/1/1i",
            "pdata/1/title",
        ],
        "notes": "1H in D2O, DTYPA=0 (i32), BYTORDA=1 (Big-Endian) vs BYTORDP=0 (LE), DSPFVS=12, DECIM=24 (no GRPDLY -> legacy lookup table), TD=32768, SI=65536",
    },
    {
        "id": "bmse000427_13C",
        "bmrb_id": "bmse000427",
        "compound_name": "Phenylacetaldehyde",
        "formula": "C8H8O",
        "experiment": "13C",
        "remote_rel": "bmse000427/nmr/set01/13C",
        "files": [
            "acqus",
            "fid",
            "pdata/1/procs",
            "pdata/1/1r",
            "pdata/1/1i",
            "pdata/1/title",
        ],
        "notes": "13C in Acetone, DTYPA=0 (i32), BYTORDA=1 (Big-Endian), DSPFVS=10, DECIM=6 (no GRPDLY -> DSPFVS=10 lookup table), TD=65536, SI=131072, positive NC_proc=+1",
    },
    {
        "id": "bmse001201_1D_1H",
        "bmrb_id": "bmse001201",
        "compound_name": "1-Hydroxyanthracene-9,10-dione",
        "formula": "C14H8O3",
        "experiment": "1H",
        "remote_rel": "bmse001201/nmr/set01/1D_1H",
        "files": [
            "acqus",
            "fid",
            "pdata/1/procs",
            "pdata/1/1r",
            "pdata/1/1i",
            "pdata/1/title",
        ],
        "notes": "1H in CDCl3, DTYPA=0 (i32), BYTORDA=0 (LE), DSPFVS=20, GRPDLY=67.9842, TD=32768, SI=32768",
    },
    {
        "id": "bmse000427_DEPT135",
        "bmrb_id": "bmse000427",
        "compound_name": "Phenylacetaldehyde",
        "formula": "C8H8O",
        "experiment": "DEPT-135",
        "remote_rel": "bmse000427/nmr/set01/DEPT_135",
        "files": [
            "acqus",
            "fid",
            "pdata/1/procs",
            "pdata/1/1r",
            "pdata/1/1i",
            "pdata/1/title",
        ],
        "notes": "DEPT-135 (13C) in D2O, DTYPA=0 (i32), BYTORDA=1 (Big-Endian), DIGMOD=0 (analog, no digital filter), DSPFVS=0, DECIM=1, genuine positive CH and negative CH2 peaks",
    },
    {
        "id": "bmse012583_1H_baseopt",
        "bmrb_id": "bmse012583",
        "compound_name": "5-(aminomethyl)-N,N-dimethylpyridin-2-amine",
        "formula": "C8H13N3",
        "experiment": "1H",
        "remote_rel": "bmse012583/nmr/set01/1",
        "files": [
            "acqus",
            "fid",
            "pdata/1/procs",
            "pdata/1/1r",
            "pdata/1/1i",
            "pdata/1/title",
        ],
        "notes": "Modern TopSpin 4 / Avance NEO 1H in H2O+DMSO, DTYPA=2 (f64!), BYTORDA=0, DIGMOD=3 (baseopt) with GRPDLY=76 trap, TD=32768, SI=65536, NC=0, NC_proc=+9",
    },
]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def fetch_all(force: bool = False) -> list[dict]:
    records = []
    for spec in FIXTURES:
        dest_root = FIXTURES_DIR / spec["id"]
        file_records = []
        for rel_file in spec["files"]:
            url = f"{BMRB_BASE}/{spec['remote_rel']}/{rel_file}"
            dest = dest_root / rel_file
            dest.parent.mkdir(parents=True, exist_ok=True)
            if force or not dest.exists() or dest.stat().st_size == 0:
                try:
                    req = urllib.request.Request(
                        url, headers={"User-Agent": "BondSmith-Oracle/1.0"}
                    )
                    with urllib.request.urlopen(req, timeout=30) as resp:
                        data = resp.read()
                    dest.write_bytes(data)
                except Exception as exc:
                    if rel_file.endswith(("title", "1i")):
                        # Optional auxiliary file if absent on an entry
                        print(f"[warn] optional {url} skipped: {exc}", file=sys.stderr)
                        continue
                    raise RuntimeError(f"Failed to download required file {url}: {exc}") from exc
            file_records.append(
                {
                    "path": str(dest.relative_to(ORACLE_ROOT)),
                    "source_url": url,
                    "bytes": dest.stat().st_size,
                    "sha256": sha256_file(dest),
                }
            )
        rec = {
            "id": spec["id"],
            "bmrb_id": spec["bmrb_id"],
            "compound_name": spec["compound_name"],
            "formula": spec["formula"],
            "experiment": spec["experiment"],
            "license": "CC0-1.0",
            "license_url": "https://creativecommons.org/publicdomain/zero/1.0/",
            "source_repository": "BMRB (Biological Magnetic Resonance Data Bank / wwPDB)",
            "entry_url": f"{BMRB_BASE}/{spec['bmrb_id']}/",
            "notes": spec["notes"],
            "files": file_records,
        }
        records.append(rec)
        total_kb = sum(f["bytes"] for f in file_records) / 1024.0
        print(f"[ok] {spec['id']}: {len(file_records)} files ({total_kb:.1f} KiB)")
    return records


def main() -> int:
    force = "--force" in sys.argv
    records = fetch_all(force=force)
    total_bytes = sum(f["bytes"] for r in records for f in r["files"])
    print(f"Total BMRB fixtures: {len(records)}, total size: {total_bytes / (1024 * 1024):.2f} MiB")
    out_meta = FIXTURES_DIR / "bmrb_sources.json"
    out_meta.write_text(json.dumps(records, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
