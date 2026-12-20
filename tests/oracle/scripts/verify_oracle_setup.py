#!/usr/bin/env python3
"""End-to-end verification suite for BondSmith Oracle Infrastructure.

Validates:
  1. All SHA-256 checksums and byte counts in `tests/oracle/manifest.json`
  2. Clean-room license firewall (zero ODbL / nmrshiftdb2 / GPL / LGPL / proprietary sources)
  3. V1 Chemistry Oracle thresholds (>= 400 molecules, >= 1,200 assertions) & live RDKit/molmass sanity
  4. V5 BMRB Fixtures (>= 3 real Bruker 1D datasets with fid+acqus+procs+1r)
  5. V4 nmrglue Golden Vectors live L2 < 1e-12 parity against nmrglue on every BMRB fixture
  6. V6 Synthetic Ground-Truth Spec (>= 100 cases covering all required trap/solvent categories)
  7. Optional `--check-determinism` flag: re-runs all 3 generators and verifies byte-exact SHA-256 identity

Can be executed directly (`python verify_oracle_setup.py [--check-determinism]`) or via `pytest`.
"""

from __future__ import annotations

import hashlib
import json
import subprocess
import sys
import warnings
from pathlib import Path

import molmass
import nmrglue as ng
import numpy as np
from rdkit import Chem
from rdkit.Chem import Descriptors, inchi

ORACLE_ROOT = Path(__file__).resolve().parent.parent
MANIFEST_PATH = ORACLE_ROOT / "manifest.json"
GOLDEN_DIR = ORACLE_ROOT / "golden"
SCRIPTS_DIR = ORACLE_ROOT / "scripts"

ALLOWED_LICENSES = {"CC0-1.0", "MIT", "Apache-2.0", "BSD-3-Clause", "Public-Domain"}
FORBIDDEN_TOKENS = ("odbl", "nmrshiftdb", "gpl", "lgpl")


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def test_manifest_checksums_and_licenses() -> None:
    assert MANIFEST_PATH.exists(), f"Missing {MANIFEST_PATH}"
    manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    assert manifest["license_firewall"]["verified_clean"] is True

    checksums = manifest["checksums"]
    assert len(checksums) >= 20, f"Unexpectedly few pinned files: {len(checksums)}"

    for entry in checksums:
        rel = entry["path"]
        fp = ORACLE_ROOT / rel
        assert fp.exists(), f"Pinned file missing: {rel}"
        assert fp.stat().st_size == entry["bytes"], f"Size mismatch for {rel}"
        assert sha256_file(fp) == entry["sha256"], f"SHA-256 mismatch for {rel}"
        assert entry["license"] in ALLOWED_LICENSES, f"Disallowed license for {rel}: {entry['license']}"

    for g in manifest["golden"]:
        assert g["license"] in ALLOWED_LICENSES
        prov_lower = g["provenance"].lower()
        for tok in FORBIDDEN_TOKENS:
            assert tok not in prov_lower, f"Forbidden token '{tok}' in golden provenance: {g['path']}"

    for f in manifest["fixtures"]["bmrb"]:
        assert f["license"] == "CC0-1.0"
        req = {Path(x["path"]).name for x in f["files"]}
        for needed in ("fid", "acqus", "procs", "1r"):
            assert needed in req, f"BMRB fixture {f['id']} missing required file {needed}"


def test_v1_chemistry_oracle() -> None:
    data = json.loads((GOLDEN_DIR / "v1_chemistry_oracle.json").read_text(encoding="utf-8"))
    s = data["summary"]
    assert s["molecule_count"] >= 400, f"V1 molecules={s['molecule_count']} < 400"
    assert s["assertion_count"] >= 1200, f"V1 assertions={s['assertion_count']} < 1200"
    assert s["molecules_with_cip_atoms"] >= 100
    assert s["molecules_with_cip_bonds"] >= 30

    # Spot-verify 20 diverse molecules live against RDKit & CODATA 2022 electron mass
    mols = data["molecules"]
    step = max(1, len(mols) // 20)
    me = data["constants"]["codata_2022_electron_mass_da"]
    assert abs(me - molmass.ELECTRON.mass) < 1e-14

    for rec in mols[::step]:
        m = Chem.MolFromSmiles(rec["canonical_smiles"])
        assert m is not None
        assert Chem.MolToSmiles(m, isomericSmiles=True, canonical=True) == rec["canonical_smiles"]
        assert inchi.MolToInchiKey(m) == rec["inchikey"]
        assert abs(Descriptors.ExactMolWt(m) - rec["exact_mass_rdkit"]) < 1e-9
        if rec["esi_adducts"] is not None:
            mh = rec["exact_mass_codata2022"] + data["constants"]["mass_1H_da"] - me
            assert abs(mh - rec["esi_adducts"]["[M+H]+"]) < 1e-8


def test_v4_nmrglue_and_v5_bmrb_live_parity() -> None:
    data = json.loads((GOLDEN_DIR / "v4_nmrglue_golden.json").read_text(encoding="utf-8"))
    fixtures = data["fixtures"]
    assert len(fixtures) >= 3, f"Expected >= 3 BMRB fixtures, got {len(fixtures)}"
    assert len(data["bruker_dspfvs_table"]) == 4  # DSPFVS 10, 11, 12, 13

    for f in fixtures:
        fdir = ORACLE_ROOT / f["fixture_rel_path"]
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            dic, fid = ng.bruker.read(str(fdir), read_pulseprogram=False)
            _, p1r = ng.bruker.read_pdata(str(fdir / "pdata" / "1"), scale_data=True)
        fid = np.asarray(fid, dtype=np.complex128)
        p1r = np.asarray(p1r, dtype=np.float64)

        # Raw FID bit-exact parity
        assert len(fid) == f["raw_fid"]["complex_len"]
        for cp in f["raw_fid"]["checkpoints"]:
            i = cp["idx"]
            assert fid[i].real == cp["re"] and fid[i].imag == cp["im"]

        # Digital filter removal L2 < 1e-12 parity
        if f["remove_digital_filter"]["applied"]:
            rdf = np.asarray(
                ng.bruker.remove_digital_filter(dic, fid, truncate=True), dtype=np.complex128
            )
            rel_norm_err = abs(float(np.linalg.norm(rdf)) - f["remove_digital_filter"]["truncate_true"]["l2_norm"]) / float(np.linalg.norm(rdf))
            assert rel_norm_err < 1e-12
            for cp in f["remove_digital_filter"]["truncate_true"]["checkpoints"]:
                i = cp["idx"]
                assert abs(rdf[i].real - cp["re"]) < 1e-12 * max(1.0, abs(cp["re"]))
                assert abs(rdf[i].imag - cp["im"]) < 1e-12 * max(1.0, abs(cp["im"]))

        # 1r TopSpin parity
        assert len(p1r) == f["pdata_1r"]["len"]
        for cp in f["pdata_1r"]["checkpoints"]:
            assert p1r[cp["idx"]] == cp["val"]


def test_v6_synthetic_spec() -> None:
    data = json.loads((GOLDEN_DIR / "v6_synthetic_spec.json").read_text(encoding="utf-8"))
    cases = data["cases"]
    assert len(cases) >= 100, f"Expected >= 100 V6 cases, got {len(cases)}"
    cats = data["summary"]["categories"]
    for req_cat in (
        "phase_recovery",
        "grpdly_baseopt_trap",
        "baseline_hump_and_presat",
        "solvent_referencing",
        "dept135_polarity",
        "low_snr",
        "deconv_and_multiplet",
    ):
        assert cats.get(req_cat, 0) >= 10, f"Category {req_cat} has too few cases: {cats.get(req_cat)}"

    # Verify required Fulmer solvents are present
    solvents_tested = {c["solvent"] for c in cases if c["category"] == "solvent_referencing"}
    for req_s in ("CDCl3", "DMSO-d6", "CD3OD", "D2O", "Acetone-d6", "C6D6"):
        assert req_s in solvents_tested, f"Missing required Fulmer solvent: {req_s}"

    # Verify both baseopt DIGMOD=3 branches (already shifted vs still delayed) exist
    baseopt_cases = [c for c in cases if c["digmod"] == 3]
    assert any(c["baseopt_already_shifted"] for c in baseopt_cases)
    assert any(not c["baseopt_already_shifted"] for c in baseopt_cases)


def check_determinism() -> None:
    """Re-run all 3 generators and verify byte-exact SHA-256 identity against manifest.json."""
    manifest_before = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    golden_before = {g["path"]: g["sha256"] for g in manifest_before["golden"]}

    for script_name in (
        "generate_v1_chemistry.py",
        "generate_v4_nmrglue.py",
        "generate_v6_synthetic.py",
    ):
        res = subprocess.run(
            [sys.executable, str(SCRIPTS_DIR / script_name)],
            capture_output=True,
            text=True,
            check=True,
        )
        print(f"  [rerun] {script_name}: {res.stdout.strip()}")

    for rel_path, expected_sha in golden_before.items():
        actual_sha = sha256_file(ORACLE_ROOT / rel_path)
        assert actual_sha == expected_sha, (
            f"Non-deterministic output detected for {rel_path}: "
            f"before={expected_sha} after={actual_sha}"
        )
    print("[ok] Byte-exact determinism verified across all 3 golden oracle generators!")


def main() -> int:
    test_manifest_checksums_and_licenses()
    print("[ok] Manifest SHA-256 & clean-room license firewall verified")
    test_v1_chemistry_oracle()
    print("[ok] V1 Chemistry Oracle verified")
    test_v4_nmrglue_and_v5_bmrb_live_parity()
    print("[ok] V4 nmrglue & V5 BMRB live parity verified")
    test_v6_synthetic_spec()
    print("[ok] V6 Synthetic Ground-Truth Spec verified")
    if "--check-determinism" in sys.argv:
        check_determinism()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
