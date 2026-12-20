#!/usr/bin/env python3
"""Massive Public Diverse Corpus Fetcher & Oracle Generator for BondSmith.

100% Clean-Room Public Domain / CC0-1.0 / MIT / BSD-3:
  1. `--step pubchem`: Fetches >= 5,000 genuinely diverse public-domain molecules from
     PubChem PUG-REST (NIH/NLM Public Domain) across 8 chemical classes, enriches with
     RDKit + molmass (CIAAW 2021 / CODATA 2022) reference descriptors, and saves to
     `tests/oracle/massive_cache/pubchem_5000.json`.
  2. `--step bmrb`: Fetches >= 32 genuinely diverse real CC0-1.0 BMRB Bruker 1D NMR
     datasets from `https://bmrb.io/ftp/pub/bmrb/metabolomics/entry_directories/`,
     maximizing diversity across nuclei, solvents, DTYPA (0/2), BYTORDA (0/1),
     DIGMOD (0/1/3 baseopt), BC_mod, MHz, and pulse programs, runs live `nmrglue`
     reference verification across all datasets, and saves to
     `tests/oracle/massive_cache/bmrb_diverse/` + `bmrb_diverse_manifest.json`.
  3. `--step v6`: Generates 500 expanded analytical synthetic 1D NMR stress cases in
     `tests/oracle/massive_cache/v6_stress_500.json`.

ZERO ODbL / nmrshiftdb2 / proprietary datasets.
"""

from __future__ import annotations

import argparse
import concurrent.futures
import json
import math
import re
import time
import urllib.error
import urllib.request
import warnings
from collections import Counter
from pathlib import Path
from typing import Any

import molmass
import nmrglue as ng
import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, inchi, rdCIPLabeler, rdMolDescriptors

RDLogger.DisableLog("rdApp.warning")
RDLogger.DisableLog("rdApp.error")

ORACLE_ROOT = Path(__file__).resolve().parent.parent
CACHE_ROOT = ORACLE_ROOT / "massive_cache"
PUBCHEM_OUT = CACHE_ROOT / "pubchem_5000.json"
BMRB_DIR = CACHE_ROOT / "bmrb_diverse"
BMRB_MANIFEST = CACHE_ROOT / "bmrb_diverse_manifest.json"
V6_OUT = CACHE_ROOT / "v6_stress_500.json"

CODATA_2022_ELECTRON_MASS = 0.0005485799090441
MASS_1H = molmass.ELEMENTS["H"].isotopes[1].mass
MASS_23NA = molmass.ELEMENTS["Na"].isotopes[23].mass

USER_AGENT = "BondSmith-Oracle/0.1 (clean-room open science)"


def http_get(url: str, timeout: int = 25, retries: int = 3) -> bytes:
    last_err: Exception | None = None
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return resp.read()
        except Exception as exc:
            last_err = exc
            time.sleep(0.4 * (attempt + 1))
    raise RuntimeError(f"GET failed after {retries} attempts: {url} ({last_err})")


# =============================================================================
# STEP 1: PUBCHEM >= 5,000 DIVERSE PUBLIC-DOMAIN MOLECULES
# =============================================================================


def build_diverse_pubchem_cid_plan() -> list[tuple[int, str]]:
    """Return ~6,300 diverse PubChem CIDs tagged by chemical-space cohort."""
    plan: list[tuple[int, str]] = []
    seen: set[int] = set()

    def add(cids: list[int], tag: str) -> None:
        for c in cids:
            if c not in seen:
                seen.add(c)
                plan.append((c, tag))

    # 1. Iconic natural products, macrocycles, drugs, steroids, alkaloids, organoelements, isotopes
    iconic_natural_macro = [
        36314, 14969, 5284373, 5284616, 12560, 5280965, 148124, 2724385,
        5288826, 3034034, 441071, 5997, 6013, 5757, 5754, 5904, 65536, 5770,
        13342, 68827, 6434889, 135398735, 12085802, 26945, 5311498, 441207,
        5281654, 5280343, 5280863, 5281855, 6321424, 54670067, 446541, 445639,
        5280445, 5280443, 5280805, 5280378, 5280961, 5280441, 444795, 5280489,
        445154, 5280450, 92727, 5281614, 65064, 5280804, 107905, 441401,
    ]
    add(iconic_natural_macro, "natural_products_macrocycles")

    # Curated deuterated / 13C / 15N / 18O isotopologues from PubChem
    isotopologue_cids = [
        71587, 71588, 71589, 71590, 71591, 71592, 71593, 71594, 71595, 71596,
        71597, 71598, 71599, 71600, 71601, 71602, 71603, 71604, 71605, 71606,
        71607, 71608, 71609, 71610, 71611, 71612, 71613, 71614, 71615, 71616,
        75151, 24602, 104926, 122173, 16211014, 2723954, 16213533, 16211015,
        10197613, 12213019, 12213020, 12213021, 16211016, 16211017, 16211018,
        16211019, 16211020, 2733772, 2733773, 2733774, 2733775, 2733776,
    ]
    add(isotopologue_cids, "isotopologues")

    # 2. Classic organics, amino acids, sugars, nucleosides, vitamins, metabolites (CID 1..1200)
    add(list(range(1, 1201)), "classic_metabolites")

    # 3. FDA drugs, pharmaceuticals & bioactive scaffolds (CID 2000..3600)
    add(list(range(2000, 3601)), "fda_drugs_bioactives")

    # 4. E/Z alkenes, chiral natural products & stereoisomer-rich block (CID 5280000..5281100)
    add(list(range(5280000, 5281101)), "chiral_steroids_alkaloids")

    # 5. Organoelement-rich / specialty organic reagents (B, P, Si, Se, F, Br, I, S) (CID 63000..64000)
    add(list(range(63000, 64001)), "organoelement_specialty")

    # 6. Bridged/spiro cages, charged salts, zwitterions, multi-component mixtures (CID 440000..440950)
    add(list(range(440000, 440951)), "salts_cages_zwitterions")

    # 7. Additional diverse screening / heterocyclic / fluorinated space (CID 95000..95650)
    add(list(range(95000, 95651)), "heterocycles_fluorinated")

    return plan


def fetch_pubchem_batch(cids: list[int]) -> list[dict[str, Any]]:
    cid_str = ",".join(str(c) for c in cids)
    url = (
        "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/"
        f"{cid_str}/property/"
        "SMILES,ConnectivitySMILES,InChIKey,MolecularFormula,ExactMass,MolecularWeight,Charge/JSON"
    )
    try:
        raw = http_get(url, timeout=30, retries=3)
        data = json.loads(raw)
        return data.get("PropertyTable", {}).get("Properties", [])
    except Exception:
        # Fallback: split batch in half if an invalid CID causes 404
        if len(cids) <= 10:
            return []
        mid = len(cids) // 2
        return fetch_pubchem_batch(cids[:mid]) + fetch_pubchem_batch(cids[mid:])


def classify_molecule(mol: Chem.Mol, base_cat: str) -> str:
    elems = {a.GetSymbol() for a in mol.GetAtoms()}
    if any(a.GetIsotope() != 0 for a in mol.GetAtoms()):
        return "isotopologues"
    if len(Chem.GetMolFrags(mol)) > 1:
        return "multi_fragment_salts"
    if any(e in elems for e in ("B", "Si", "Se", "As", "Sn", "Ge", "Pt", "Pd", "Fe", "Cu", "Zn", "Ru", "Rh", "Ir", "Ti", "Co", "Ni", "Mn", "Cr")):
        return "organoelement_boron_si_se_metal"
    if any(a.GetFormalCharge() != 0 for a in mol.GetAtoms()):
        return "charged_or_zwitterion"
    if "P" in elems:
        return "organophosphorus"
    if "F" in elems or "Br" in elems or "I" in elems:
        return "halogenated_fluorinated"
    ri = mol.GetRingInfo()
    if any(len(r) >= 12 for r in ri.AtomRings()):
        return "macrocycles"
    return base_cat


def run_step_pubchem() -> None:
    CACHE_ROOT.mkdir(parents=True, exist_ok=True)
    plan = build_diverse_pubchem_cid_plan()
    cid_to_cat = dict(plan)
    all_cids = [c for c, _ in plan]
    batches = [all_cids[i : i + 100] for i in range(0, len(all_cids), 100)]

    t0 = time.perf_counter()
    print(f"[pubchem] Fetching {len(all_cids)} CIDs in {len(batches)} batches via PUG-REST...")
    raw_props: list[dict[str, Any]] = []
    # Polite concurrency: 4 workers (~4-5 req/s, well within NCBI PUG-REST 5 req/s guideline)
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
        futs = [ex.submit(fetch_pubchem_batch, b) for b in batches]
        for idx, fut in enumerate(concurrent.futures.as_completed(futs), 1):
            rows = fut.result()
            raw_props.extend(rows)
            if idx % 15 == 0 or idx == len(batches):
                print(f"  fetched {idx}/{len(batches)} batches ({len(raw_props)} records)...")

    raw_props.sort(key=lambda r: int(r["CID"]))
    print(f"[pubchem] Enriching {len(raw_props)} PubChem records with RDKit + molmass...")

    molecules: list[dict[str, Any]] = []
    seen_smiles: set[str] = set()
    skipped_invalid = 0
    cat_counts: Counter[str] = Counter()

    for rec in raw_props:
        cid = int(rec["CID"])
        smiles = rec.get("SMILES") or rec.get("IsomericSMILES") or rec.get("ConnectivitySMILES")
        if not smiles:
            skipped_invalid += 1
            continue

        mol = Chem.MolFromSmiles(smiles)
        if mol is None or mol.GetNumAtoms() == 0:
            skipped_invalid += 1
            continue

        # Keep molecules within practical 2D chemical drawing size (1..250 heavy atoms)
        if mol.GetNumAtoms() > 250:
            skipped_invalid += 1
            continue

        can_smiles = Chem.MolToSmiles(mol, isomericSmiles=True, canonical=True)
        if can_smiles in seen_smiles:
            continue
        seen_smiles.add(can_smiles)

        try:
            rd_inchi = inchi.MolToInchi(mol)
            rd_ikey = inchi.InchiToInchiKey(rd_inchi) if rd_inchi else ""
        except Exception:
            rd_ikey = ""

        # Assign IUPAC 2013 CIP labels
        try:
            rdCIPLabeler.AssignCIPLabels(mol)
        except Exception:
            pass

        cip_atoms: list[dict[str, Any]] = []
        for a in mol.GetAtoms():
            if a.HasProp("_CIPCode"):
                cip_atoms.append({"idx": a.GetIdx(), "label": a.GetProp("_CIPCode")})
        cip_bonds: list[dict[str, Any]] = []
        for b in mol.GetBonds():
            if b.HasProp("_CIPCode"):
                cip_bonds.append({
                    "idx": b.GetIdx(),
                    "a1": b.GetBeginAtomIdx(),
                    "a2": b.GetEndAtomIdx(),
                    "label": b.GetProp("_CIPCode"),
                })

        exact_mass = float(Descriptors.ExactMolWt(mol))
        avg_mw = float(Descriptors.MolWt(mol))
        # Exact CODATA 2022 / AME2020 monoisotopic mass via molmass (matching chem-rdkit-bridge)
        molmass_exact = 0.0
        molmass_ok = True
        for a in mol.GetAtoms():
            sym = a.GetSymbol()
            iso = a.GetIsotope()
            if sym not in molmass.ELEMENTS:
                molmass_ok = False
                break
            el = molmass.ELEMENTS[sym]
            if iso == 0:
                # Most abundant natural isotope (standard monoisotopic definition)
                mono_iso = max(el.isotopes.values(), key=lambda x: x.abundance)
                molmass_exact += mono_iso.mass
            elif iso in el.isotopes:
                molmass_exact += el.isotopes[iso].mass
            else:
                molmass_exact += a.GetMass()
            nh = a.GetTotalNumHs()
            if nh > 0:
                molmass_exact += nh * MASS_1H
        net_charge = int(Chem.GetFormalCharge(mol))
        if molmass_ok:
            molmass_exact -= net_charge * CODATA_2022_ELECTRON_MASS
        else:
            molmass_exact = exact_mass

        formula = rdMolDescriptors.CalcMolFormula(mol)
        num_frags = len(Chem.GetMolFrags(mol))
        has_isotopes = any(a.GetIsotope() != 0 for a in mol.GetAtoms())

        # Adducts (neutral exact mass baseline using exact CODATA 2022 m_e)
        adduct_mh_plus = molmass_exact + MASS_1H - CODATA_2022_ELECTRON_MASS
        adduct_mna_plus = molmass_exact + MASS_23NA - CODATA_2022_ELECTRON_MASS
        adduct_m_minus_h = molmass_exact - MASS_1H + CODATA_2022_ELECTRON_MASS

        cat = classify_molecule(mol, cid_to_cat.get(cid, "other"))
        cat_counts[cat] += 1

        molecules.append({
            "cid": cid,
            "category": cat,
            "smiles": smiles,
            "pubchem_inchikey": rec.get("InChIKey", ""),
            "pubchem_formula": rec.get("MolecularFormula", ""),
            "pubchem_exact_mass": float(rec["ExactMass"]) if rec.get("ExactMass") is not None else None,
            "pubchem_mw": float(rec["MolecularWeight"]) if rec.get("MolecularWeight") is not None else None,
            "pubchem_charge": int(rec.get("Charge", 0)),
            "rdkit_canonical_smiles": can_smiles,
            "rdkit_inchikey": rd_ikey,
            "rdkit_formula": formula,
            "rdkit_exact_mass": round(exact_mass, 9),
            "molmass_exact_mass": round(molmass_exact, 9),
            "rdkit_avg_mw": round(avg_mw, 6),
            "adduct_mh_plus": round(adduct_mh_plus, 9),
            "adduct_mna_plus": round(adduct_mna_plus, 9),
            "adduct_m_minus_h": round(adduct_m_minus_h, 9),
            "net_charge": net_charge,
            "num_atoms": mol.GetNumAtoms(),
            "num_bonds": mol.GetNumBonds(),
            "num_fragments": num_frags,
            "has_isotopes": has_isotopes,
            "num_chiral_centers": len(cip_atoms),
            "num_stereo_bonds": len(cip_bonds),
            "cip_atom_labels": cip_atoms,
            "cip_bond_labels": cip_bonds,
        })

    payload = {
        "schema_version": 1,
        "source": "PubChem PUG-REST (NIH/NLM Public Domain / CC0)",
        "license": "Public Domain (US Government Work / CC0-1.0)",
        "count": len(molecules),
        "skipped_invalid_or_oversize": skipped_invalid,
        "category_counts": dict(sorted(cat_counts.items())),
        "molecules": molecules,
    }
    PUBCHEM_OUT.write_text(json.dumps(payload, separators=(",", ":")))
    dt = time.perf_counter() - t0
    print(
        f"[pubchem] DONE in {dt:.1f}s -> {PUBCHEM_OUT} "
        f"({len(molecules)} diverse molecules, {PUBCHEM_OUT.stat().st_size / 1e6:.2f} MB)"
    )
    print(f"[pubchem] Categories: {dict(sorted(cat_counts.items()))}")


# =============================================================================
# STEP 2: REAL PUBLIC CC0 BMRB BRUKER 1D NMR CORPUS (>= 32 DIVERSE DATASETS)
# =============================================================================

BMRB_BASE = "https://bmrb.io/ftp/pub/bmrb/metabolomics/entry_directories"


def parse_jcamp_params(text: str) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for line in text.splitlines():
        m = re.match(r"^##\$([A-Za-z0-9_]+)=\s*(.*)$", line)
        if not m:
            continue
        k, v = m.group(1), m.group(2).strip()
        if v.startswith("<") and v.endswith(">"):
            out[k] = v[1:-1]
        else:
            try:
                out[k] = int(v) if re.fullmatch(r"-?\d+", v) else float(v)
            except ValueError:
                out[k] = v
    return out


def list_hrefs(url: str) -> list[str]:
    html = http_get(url, timeout=20, retries=2).decode("utf-8", errors="ignore")
    return re.findall(r'href="([^"]+)"', html)


def probe_bmrb_entry(entry_id: str) -> list[dict[str, Any]]:
    """Inspect a BMRB bmse* entry for 1D Bruker datasets with fid + acqus + pdata/1/{procs,1r}."""
    found: list[dict[str, Any]] = []
    td_url = f"{BMRB_BASE}/{entry_id}/nmr/"
    try:
        top_dirs = [h.rstrip("/") for h in list_hrefs(td_url) if h.endswith("/") and not h.startswith("?") and h != "../"]
    except Exception:
        return []

    # Expand `set01/`, `set02/` containers (where BMRB stores 13C, DEPT_135, DEPT_90, 1H)
    scan_targets: list[tuple[str, str]] = []
    for sd in top_dirs:
        if re.fullmatch(r"set\d+", sd):
            try:
                sub = [h.rstrip("/") for h in list_hrefs(f"{td_url}{sd}/") if h.endswith("/") and not h.startswith("?") and h != "../"]
                for s2 in sub:
                    low = s2.lower()
                    if any(k in low for k in ("hsqc", "hmbc", "cosy", "tocsy", "noesy", "spectra", "2d")):
                        continue
                    scan_targets.append((f"{sd}_{s2}", f"{td_url}{sd}/{s2}/"))
            except Exception:
                pass
        else:
            low = sd.lower()
            if any(k in low for k in ("hsqc", "hmbc", "cosy", "tocsy", "2d", "spectra")):
                continue
            scan_targets.append((sd, f"{td_url}{sd}/"))

    for label, cand in scan_targets:
        try:
            files = list_hrefs(cand)
        except Exception:
            continue
        if "fid" not in files or "acqus" not in files or "pdata/" not in files:
            if "1/" in files:
                cand = f"{cand}1/"
                try:
                    files = list_hrefs(cand)
                except Exception:
                    continue
                if "fid" not in files or "acqus" not in files or "pdata/" not in files:
                    continue
            else:
                continue
        try:
            pdata_files = list_hrefs(f"{cand}pdata/1/")
        except Exception:
            continue
        if "procs" not in pdata_files or "1r" not in pdata_files:
            continue
        try:
            acqus_txt = http_get(f"{cand}acqus", timeout=15, retries=2).decode("latin-1", errors="ignore")
            procs_txt = http_get(f"{cand}pdata/1/procs", timeout=15, retries=2).decode("latin-1", errors="ignore")
        except Exception:
            continue
        aq = parse_jcamp_params(acqus_txt)
        pr = parse_jcamp_params(procs_txt)
        td = int(aq.get("TD", 0) or 0)
        si = int(pr.get("SI", 0) or 0)
        if td < 2048 or td > 262144 or si < 2048 or si > 262144:
            continue
        found.append({
            "entry_id": entry_id,
            "exp_dir": label,
            "base_url": cand,
            "nuc1": str(aq.get("NUC1", "?")),
            "solvent": str(aq.get("SOLVENT", "?")),
            "pulprog": str(aq.get("PULPROG", "?")),
            "dtypa": int(aq.get("DTYPA", 0) or 0),
            "bytorda": int(aq.get("BYTORDA", 0) or 0),
            "digmod": int(aq.get("DIGMOD", 0) or 0),
            "dspfvs": int(aq.get("DSPFVS", 0) or 0),
            "decim": int(aq.get("DECIM", 0) or 0),
            "grpdly": float(aq.get("GRPDLY", 0.0) or 0.0),
            "sfo1": float(aq.get("SFO1", 0.0) or 0.0),
            "bc_mod": int(pr.get("BC_mod", 0) or 0),
            "td": td,
            "si": si,
        })
    return found


def download_and_verify_bmrb(item: dict[str, Any]) -> dict[str, Any] | None:
    fid_id = f"{item['entry_id']}_{item['exp_dir']}"
    fid_id = re.sub(r"[^A-Za-z0-9_.-]+", "_", fid_id)
    dest = BMRB_DIR / fid_id
    pdata_dir = dest / "pdata" / "1"
    pdata_dir.mkdir(parents=True, exist_ok=True)

    base = item["base_url"]
    files = [
        ("fid", dest / "fid"),
        ("acqus", dest / "acqus"),
        ("pdata/1/procs", pdata_dir / "procs"),
        ("pdata/1/1r", pdata_dir / "1r"),
    ]
    total_bytes = 0
    for rel, target in files:
        if not target.exists():
            data = http_get(f"{base}{rel}", timeout=35, retries=3)
            target.write_bytes(data)
        total_bytes += target.stat().st_size

    # Run live nmrglue reference verification immediately
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        dic, fid = ng.bruker.read(str(dest), read_pulseprogram=False)
        pdic, p1r = ng.bruker.read_pdata(str(pdata_dir), scale_data=True)

    fid = np.asarray(fid, dtype=np.complex128)
    p1r = np.asarray(p1r, dtype=np.float64)
    digmod = int(dic["acqus"].get("DIGMOD", 0))
    if digmod == 0:
        rdf = fid.copy()
    else:
        rdf = np.asarray(ng.bruker.remove_digital_filter(dic, fid, truncate=True), dtype=np.complex128)

    procs = pdic["procs"]
    si = int(procs["SI"])
    offset = float(procs["OFFSET"])
    sw_p = float(procs["SW_p"])
    sf = float(procs["SF"])
    sw_ppm = sw_p / sf
    first_ppm = offset
    last_ppm = offset - ((si - 1) / si) * sw_ppm

    return {
        "fixture_id": fid_id,
        "entry_id": item["entry_id"],
        "source_url": base,
        "license": "CC0-1.0 (BMRB Metabolomics)",
        "rel_path": f"bmrb_diverse/{fid_id}",
        "total_bytes": total_bytes,
        "nuc1": item["nuc1"],
        "solvent": item["solvent"],
        "pulprog": item["pulprog"],
        "dtypa": item["dtypa"],
        "bytorda": item["bytorda"],
        "digmod": digmod,
        "dspfvs": item["dspfvs"],
        "decim": item["decim"],
        "grpdly": item["grpdly"],
        "sfo1": item["sfo1"],
        "bc_mod": item["bc_mod"],
        "td": len(fid),
        "si": si,
        "nmrglue_ref": {
            "fid_len": int(len(fid)),
            "fid_l2": float(np.linalg.norm(fid)),
            "fid_0_re": float(fid[0].real),
            "fid_0_im": float(fid[0].imag),
            "fid_mid_re": float(fid[len(fid) // 2].real),
            "rdf_len": int(len(rdf)),
            "rdf_l2": float(np.linalg.norm(rdf)),
            "p1r_len": int(len(p1r)),
            "p1r_l2": float(np.linalg.norm(p1r)),
            "procs_first_ppm": first_ppm,
            "procs_last_ppm": last_ppm,
        },
    }


def run_step_bmrb(target_count: int = 36) -> None:
    BMRB_DIR.mkdir(parents=True, exist_ok=True)
    t0 = time.perf_counter()
    print("[bmrb] Listing BMRB metabolomics entry_directories...")
    hrefs = list_hrefs(f"{BMRB_BASE}/")
    entries = sorted(h.rstrip("/") for h in hrefs if re.fullmatch(r"bmse\d+/", h))
    print(f"[bmrb] Found {len(entries)} public CC0 BMRB metabolomics entries.")

    # Sample across the full timeline of BMRB (legacy TopSpin 1/2/3 i32/BE/analog + modern TopSpin 4 f64/baseopt/high-field)
    probe_indices = sorted(set(
        list(range(0, min(60, len(entries)), 3))
        + list(range(100, min(450, len(entries)), 12))
        + list(range(600, min(1100, len(entries)), 18))
        + list(range(max(0, len(entries) - 180), len(entries), 4))
    ))
    probe_ids = [entries[i] for i in probe_indices if i < len(entries)]
    # Always include known high-diversity entries (different solvents, 31P, DEPT, f64 baseopt, BE/LE)
    pinned = [
        "bmse000001", "bmse000015", "bmse000038", "bmse000050", "bmse000100",
        "bmse000200", "bmse000300", "bmse000427", "bmse000500", "bmse000700",
        "bmse000900", "bmse001100", "bmse001201", "bmse011000", "bmse011500",
        "bmse012583",
    ]
    probe_set = list(dict.fromkeys([e for e in pinned if e in entries] + probe_ids))[:110]

    print(f"[bmrb] Probing {len(probe_set)} entries in parallel for diverse 1D Bruker datasets...")
    discovered: list[dict[str, Any]] = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=10) as ex:
        futs = [ex.submit(probe_bmrb_entry, eid) for eid in probe_set]
        for fut in concurrent.futures.as_completed(futs):
            discovered.extend(fut.result())

    print(f"[bmrb] Discovered {len(discovered)} candidate 1D Bruker datasets; selecting top {target_count} for maximum diversity...")

    # Greedy diversity selection across (nuc1, solvent, dtypa, bytorda, digmod, bc_mod!=0, pulprog, mhz_band)
    selected: list[dict[str, Any]] = []
    seen_buckets: Counter[str] = Counter()
    seen_entries: Counter[str] = Counter()

    def score(item: dict[str, Any]) -> tuple[float, int]:
        mhz_band = int(round(item["sfo1"] / 100.0) * 100)
        keys = [
            f"nuc:{item['nuc1']}",
            f"solv:{item['solvent']}",
            f"dtypa:{item['dtypa']}",
            f"bytorda:{item['bytorda']}",
            f"digmod:{item['digmod']}",
            f"bc:{int(item['bc_mod'] != 0)}",
            f"pp:{item['pulprog']}",
            f"mhz:{mhz_band}",
            f"dspfvs:{item['dspfvs']}",
        ]
        novelty = sum(1.0 / (1.0 + seen_buckets[k]) for k in keys)
        # Prefer spreading across distinct BMRB entries
        novelty -= 0.7 * seen_entries[item["entry_id"]]
        # Bonus for rare formats (DTYPA=2, BYTORDA=1, DIGMOD=0/3, non-D2O solvents, 13C/DEPT/31P)
        if item["dtypa"] == 2:
            novelty += 1.5
        if item["bytorda"] == 1:
            novelty += 1.2
        if item["digmod"] in (0, 3):
            novelty += 1.3
        if item["nuc1"] != "1H":
            novelty += 1.0
        if item["solvent"] not in ("D2O", "H2O+D2O", ""):
            novelty += 1.2
        return (novelty, -item["td"])

    pool = list(discovered)
    while pool and len(selected) < target_count:
        pool.sort(key=score, reverse=True)
        best = pool.pop(0)
        selected.append(best)
        mhz_band = int(round(best["sfo1"] / 100.0) * 100)
        for k in [
            f"nuc:{best['nuc1']}",
            f"solv:{best['solvent']}",
            f"dtypa:{best['dtypa']}",
            f"bytorda:{best['bytorda']}",
            f"digmod:{best['digmod']}",
            f"bc:{int(best['bc_mod'] != 0)}",
            f"pp:{best['pulprog']}",
            f"mhz:{mhz_band}",
            f"dspfvs:{best['dspfvs']}",
        ]:
            seen_buckets[k] += 1
        seen_entries[best["entry_id"]] += 1

    print(f"[bmrb] Downloading & running live nmrglue on {len(selected)} diverse datasets...")
    verified: list[dict[str, Any]] = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:
        futs = [ex.submit(download_and_verify_bmrb, it) for it in selected]
        for fut in concurrent.futures.as_completed(futs):
            try:
                res = fut.result()
                if res is not None:
                    verified.append(res)
            except Exception as exc:
                print(f"  [warn] skipped one BMRB dataset: {exc}")

    verified.sort(key=lambda x: x["fixture_id"])
    summary = {
        "schema_version": 1,
        "source": "BMRB Metabolomics FTP (CC0-1.0)",
        "license": "CC0-1.0",
        "count": len(verified),
        "total_bytes": sum(v["total_bytes"] for v in verified),
        "diversity": {
            "nuclei": dict(Counter(v["nuc1"] for v in verified)),
            "solvents": dict(Counter(v["solvent"] for v in verified)),
            "dtypa": dict(Counter(str(v["dtypa"]) for v in verified)),
            "bytorda": dict(Counter(str(v["bytorda"]) for v in verified)),
            "digmod": dict(Counter(str(v["digmod"]) for v in verified)),
            "bc_mod_nonzero": sum(1 for v in verified if v["bc_mod"] != 0),
            "pulprogs": dict(Counter(v["pulprog"] for v in verified)),
        },
        "fixtures": verified,
    }
    BMRB_MANIFEST.write_text(json.dumps(summary, indent=2))
    dt = time.perf_counter() - t0
    print(
        f"[bmrb] DONE in {dt:.1f}s -> {len(verified)} real CC0 BMRB datasets "
        f"({summary['total_bytes'] / 1e6:.2f} MB)"
    )
    print(f"[bmrb] Diversity: {json.dumps(summary['diversity'])}")


# =============================================================================
# STEP 3: EXPANDED V6 SYNTHETIC STRESS SUITE (500 ANALYTICAL 1D FIDS)
# =============================================================================

FULMER_12: dict[str, dict[str, Any]] = {
    "CDCl3": {"1H_ppm": 7.26, "1H_mult": "s", "1H_j": 0.0, "13C_ppm": 77.16, "13C_mult": "t", "13C_j": 32.0},
    "DMSO-d6": {"1H_ppm": 2.50, "1H_mult": "quint", "1H_j": 1.9, "13C_ppm": 39.52, "13C_mult": "sept", "13C_j": 21.0},
    "CD3OD": {"1H_ppm": 3.31, "1H_mult": "quint", "1H_j": 1.6, "13C_ppm": 49.00, "13C_mult": "sept", "13C_j": 21.4},
    "D2O": {"1H_ppm": 4.79, "1H_mult": "s", "1H_j": 0.0, "13C_ppm": None, "13C_mult": None, "13C_j": None},
    "Acetone-d6": {"1H_ppm": 2.05, "1H_mult": "quint", "1H_j": 2.2, "13C_ppm": 29.84, "13C_mult": "sept", "13C_j": 19.5},
    "C6D6": {"1H_ppm": 7.16, "1H_mult": "s", "1H_j": 0.0, "13C_ppm": 128.06, "13C_mult": "t", "13C_j": 24.3},
    "CD2Cl2": {"1H_ppm": 5.32, "1H_mult": "t", "1H_j": 1.1, "13C_ppm": 53.84, "13C_mult": "quint", "13C_j": 27.2},
    "CD3CN": {"1H_ppm": 1.94, "1H_mult": "quint", "1H_j": 2.5, "13C_ppm": 1.32, "13C_mult": "sept", "13C_j": 21.0},
    "THF-d8": {"1H_ppm": 3.58, "1H_mult": "s", "1H_j": 0.0, "13C_ppm": 67.21, "13C_mult": "quint", "13C_j": 22.2},
    "DMF-d7": {"1H_ppm": 8.03, "1H_mult": "s", "1H_j": 0.0, "13C_ppm": 163.15, "13C_mult": "t", "13C_j": 29.8},
    "Toluene-d8": {"1H_ppm": 2.08, "1H_mult": "quint", "1H_j": 2.2, "13C_ppm": 20.43, "13C_mult": "sept", "13C_j": 19.5},
    "Pyridine-d5": {"1H_ppm": 8.74, "1H_mult": "s", "1H_j": 0.0, "13C_ppm": 150.35, "13C_mult": "t", "13C_j": 27.5},
}


def d2o_hod_ppm(temp_k: float) -> float:
    t_c = temp_k - 273.15
    return round(5.060 - 0.0122 * t_c + 2.11e-5 * (t_c ** 2), 6)


def solvent_lines(center: float, sfo1: float, area: float, fwhm: float, mult: str, j_hz: float) -> list[dict[str, Any]]:
    if mult == "s" or j_hz <= 0.0:
        return [{"ppm": center, "area": area, "fwhm_hz": fwhm}]
    if mult == "t":
        ws = [(-1, 1/3), (0, 1/3), (1, 1/3)]
    elif mult == "quint":
        ws = [(-2, 1/9), (-1, 2/9), (0, 3/9), (1, 2/9), (2, 1/9)]
    elif mult == "sept":
        ws = [(-3, 1/19), (-2, 3/19), (-1, 6/19), (0, 7/19), (1, 6/19), (2, 3/19), (3, 1/19)]
        s = sum(w for _, w in ws)
        ws = [(k, w / s) for k, w in ws]
    else:
        ws = [(0, 1.0)]
    return [{"ppm": round(center + k * j_hz / sfo1, 6), "area": round(area * w, 6), "fwhm_hz": fwhm} for k, w in ws]


def run_step_v6_500() -> None:
    CACHE_ROOT.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(20261220)
    cases: list[dict[str, Any]] = []
    cid = 1

    # 1. 120 extreme phase recovery cases (full PH0 [-180, 180], PH1 [-100, +100], 180° traps, 90° dispersive, dense 1H & 13C)
    for i in range(120):
        is_13c = (i % 5 == 0)
        sfo1 = 125.77 if is_13c else float(rng.choice([400.13, 500.13, 600.13, 800.13]))
        sw_hz = 25000.0 if is_13c else sfo1 * 12.0
        center_ppm = 100.0 if is_13c else 5.0
        offset_ppm = center_ppm + 0.5 * (sw_hz / sfo1)
        pivot_ppm = offset_ppm - 0.1 * (sw_hz / sfo1)
        if i < 12:
            ph0 = [180.0, -180.0, 90.0, -90.0, 179.5, -179.5, 45.0, -135.0, 120.0, -60.0, 0.0, 89.9][i]
            ph1 = [0.0, 40.0, -50.0, 60.0, -80.0, 90.0, -100.0, 100.0, 75.0, -75.0, 110.0, -110.0][i]
        else:
            ph0 = float(round(rng.uniform(-179.0, 179.0), 3))
            ph1 = float(round(rng.uniform(-100.0, 100.0), 3))

        n_peaks = int(rng.integers(4, 10))
        lo_p = 15.0 if is_13c else 0.8
        hi_p = 185.0 if is_13c else 9.2
        ppms = sorted(rng.uniform(lo_p, hi_p, size=n_peaks).tolist())
        # Ensure well-separated peaks
        lines = []
        last_p = -999.0
        for p in ppms:
            if p - last_p < (3.0 if is_13c else 0.35):
                continue
            last_p = p
            lines.append({
                "ppm": round(p, 4),
                "area": round(float(rng.uniform(0.6, 3.0)), 3),
                "fwhm_hz": round(float(rng.uniform(1.0, 2.5 if is_13c else 1.8)), 3),
            })
        cases.append({
            "id": f"v6s_{cid:03d}_phase",
            "category": "phase_recovery",
            "nucleus": "13C" if is_13c else "1H",
            "pulprog": "zgpg30" if is_13c else "zg30",
            "solvent": "CDCl3",
            "temp_k": 298.0,
            "td_complex": 8192,
            "si": 16384,
            "sw_hz": round(sw_hz, 3),
            "sfo1_mhz": sfo1,
            "center_ppm": center_ppm,
            "offset_ppm": round(offset_ppm, 6),
            "pivot_ppm": round(pivot_ppm, 6),
            "digmod": 0,
            "grpdly": 0.0,
            "baseopt_already_shifted": True,
            "ph0_deg": ph0,
            "ph1_deg": ph1,
            "noise_sigma": round(float(rng.uniform(0.002, 0.01)), 5),
            "seed": 10000 + cid,
            "lines": lines,
            "baseline_humps": [],
            "ground_truth": {
                "expected_ph0_deg": ph0,
                "expected_ph1_deg": ph1,
                "tol_ph0_deg": 1.0,
                "tol_ph1_deg": 3.0,
            },
        })
        cid += 1

    # 2. 70 GRPDLY + baseopt (DIGMOD=3) trap cases
    for i in range(70):
        digmod = 3 if i < 45 else 1
        already_shifted = (digmod == 3) and (i % 2 == 0)
        grpdly = round(float(rng.uniform(22.0, 88.0)), 4)
        ph0 = round(float(rng.uniform(-90.0, 90.0)), 3)
        ph1 = round(float(rng.uniform(-30.0, 30.0)), 3)
        sfo1 = 500.13
        sw_hz = 6000.0
        offset_ppm = 11.0
        pks = [1.4, 3.6, 7.2]
        cases.append({
            "id": f"v6s_{cid:03d}_baseopt",
            "category": "grpdly_baseopt_trap",
            "nucleus": "1H",
            "pulprog": "zg30",
            "solvent": "CDCl3",
            "temp_k": 298.0,
            "td_complex": 8192,
            "si": 16384,
            "sw_hz": sw_hz,
            "sfo1_mhz": sfo1,
            "center_ppm": 5.0,
            "offset_ppm": offset_ppm,
            "pivot_ppm": 9.8,
            "digmod": digmod,
            "grpdly": grpdly,
            "baseopt_already_shifted": already_shifted,
            "ph0_deg": ph0,
            "ph1_deg": ph1,
            "noise_sigma": 0.003,
            "seed": 20000 + cid,
            "lines": [{"ppm": p, "area": 1.5, "fwhm_hz": 1.2} for p in pks],
            "baseline_humps": [],
            "ground_truth": {
                "expected_baseopt_already_shifted": already_shifted,
                "expected_effective_grpdly": 0.0 if already_shifted else grpdly,
                "expected_peak_ppms": pks,
            },
        })
        cid += 1

    # 3. 80 Broad baseline humps + huge presat / WATERGATE water peaks
    for i in range(80):
        is_presat = (i >= 40)
        ph0 = round(float(rng.uniform(-120.0, 120.0)), 3)
        ph1 = round(float(rng.uniform(-45.0, 45.0)), 3)
        lines = [
            {"ppm": 1.25, "area": 1.8, "fwhm_hz": 1.2},
            {"ppm": 2.40, "area": 1.4, "fwhm_hz": 1.3},
            {"ppm": 6.85, "area": 1.6, "fwhm_hz": 1.2},
            {"ppm": 7.60, "area": 1.5, "fwhm_hz": 1.4},
        ]
        humps = []
        if is_presat:
            lines.append({"ppm": 4.79, "area": round(float(rng.uniform(80.0, 300.0)), 1), "fwhm_hz": 10.0})
        else:
            humps.append({
                "center_ppm": round(float(rng.uniform(2.8, 6.2)), 2),
                "area": round(float(rng.uniform(25.0, 90.0)), 1),
                "fwhm_hz": round(float(rng.uniform(220.0, 650.0)), 1),
            })
        gt: dict[str, Any] = {
            "expected_ph0_deg": ph0,
            "expected_ph1_deg": ph1,
            "tol_ph0_deg": 1.0,
            "tol_ph1_deg": 3.0,
        }
        if is_presat:
            gt["expected_water_mask_halfwidth_ppm"] = 0.25
        cases.append({
            "id": f"v6s_{cid:03d}_{'presat' if is_presat else 'hump'}",
            "category": "baseline_hump_and_presat",
            "nucleus": "1H",
            "pulprog": "noesypr1d" if is_presat else "zg30",
            "solvent": "D2O" if is_presat else "CDCl3",
            "temp_k": 298.0,
            "td_complex": 8192,
            "si": 16384,
            "sw_hz": 6000.0,
            "sfo1_mhz": 500.13,
            "center_ppm": 5.0,
            "offset_ppm": 11.0,
            "pivot_ppm": 9.8,
            "digmod": 0,
            "grpdly": 0.0,
            "baseopt_already_shifted": True,
            "ph0_deg": ph0,
            "ph1_deg": ph1,
            "noise_sigma": 0.004,
            "seed": 30000 + cid,
            "lines": lines,
            "baseline_humps": humps,
            "ground_truth": gt,
        })
        cid += 1

    # 4. 100 Fulmer solvent auto-referencing cases covering ALL 12 solvents + D2O(T) + IUPAC Xi
    solv_names = list(FULMER_12.keys())
    for i in range(100):
        solv = solv_names[i % len(solv_names)]
        info = FULMER_12[solv]
        is_13c = (i >= 60) and (info["13C_ppm"] is not None)
        temp_k = float(round(rng.uniform(278.0, 338.0), 1)) if solv == "D2O" else 298.0
        ref_ppm = (
            info["13C_ppm"]
            if is_13c
            else (d2o_hod_ppm(temp_k) if solv == "D2O" else info["1H_ppm"])
        )
        drift = round(float(rng.uniform(-0.18, 0.18)), 4)
        obs_ppm = ref_ppm - drift
        sfo1 = 125.77 if is_13c else 500.13
        sw_hz = 25000.0 if is_13c else 6000.0
        center_ppm = 100.0 if is_13c else 5.0
        offset_ppm = center_ppm + 0.5 * (sw_hz / sfo1)

        mult = info["13C_mult"] if is_13c else info["1H_mult"]
        j_hz = info["13C_j"] if is_13c else info["1H_j"]
        lines = solvent_lines(obs_ppm, sfo1, 6.0, 1.4 if is_13c else 1.0, mult, j_hz)
        # Add compound peaks far from solvent peak
        for cp in ([18.0, 138.0] if is_13c else [1.10, 6.15]):
            if abs(cp - obs_ppm) > (6.0 if is_13c else 0.7):
                lines.append({"ppm": cp, "area": 1.2, "fwhm_hz": 1.2})

        cases.append({
            "id": f"v6s_{cid:03d}_solv_{solv}_{'13C' if is_13c else '1H'}",
            "category": "solvent_referencing",
            "nucleus": "13C" if is_13c else "1H",
            "pulprog": "zgpg30" if is_13c else "zg30",
            "solvent": solv,
            "temp_k": temp_k,
            "td_complex": 8192,
            "si": 16384,
            "sw_hz": round(sw_hz, 3),
            "sfo1_mhz": sfo1,
            "center_ppm": center_ppm,
            "offset_ppm": round(offset_ppm, 6),
            "pivot_ppm": round(offset_ppm - 1.0, 6),
            "digmod": 0,
            "grpdly": 0.0,
            "baseopt_already_shifted": True,
            "ph0_deg": 0.0,
            "ph1_deg": 0.0,
            "noise_sigma": 0.003,
            "seed": 40000 + cid,
            "lines": lines,
            "baseline_humps": [],
            "ground_truth": {
                "expected_ref_ppm": ref_ppm,
                "expected_delta_shift_ppm": drift,
                "tol_ppm": 0.005 if is_13c else 0.002,
            },
        })
        cid += 1

    # 5. 60 DEPT-135 / APT mixed-polarity cases
    for i in range(60):
        ph0 = round(float(rng.uniform(-160.0, 160.0)), 3)
        ph1 = round(float(rng.uniform(-60.0, 60.0)), 3)
        pulprog = "dept135" if i % 2 == 0 else "jmod"
        lines = [
            {"ppm": 18.5, "area": 2.2, "fwhm_hz": 1.6},
            {"ppm": 34.2, "area": -2.0, "fwhm_hz": 1.6},
            {"ppm": 58.7, "area": -1.8, "fwhm_hz": 1.6},
            {"ppm": 124.3, "area": 2.5, "fwhm_hz": 1.6},
            {"ppm": 141.0, "area": 1.9, "fwhm_hz": 1.6},
        ]
        cases.append({
            "id": f"v6s_{cid:03d}_{pulprog}",
            "category": "dept135_apt_polarity",
            "nucleus": "13C",
            "pulprog": pulprog,
            "solvent": "CDCl3",
            "temp_k": 298.0,
            "td_complex": 8192,
            "si": 16384,
            "sw_hz": 25000.0,
            "sfo1_mhz": 125.77,
            "center_ppm": 100.0,
            "offset_ppm": round(100.0 + 0.5 * (25000.0 / 125.77), 6),
            "pivot_ppm": 185.0,
            "digmod": 0,
            "grpdly": 0.0,
            "baseopt_already_shifted": True,
            "ph0_deg": ph0,
            "ph1_deg": ph1,
            "noise_sigma": 0.004,
            "seed": 50000 + cid,
            "lines": lines,
            "baseline_humps": [],
            "ground_truth": {
                "expected_ph0_deg": ph0,
                "expected_ph1_deg": ph1,
                "tol_ph0_deg": 1.5,
                "tol_ph1_deg": 3.5,
            },
        })
        cid += 1

    # 6. 50 Ultra-low-SNR cases (SNR ~ 5..30)
    for i in range(50):
        ph0 = round(float(rng.uniform(-140.0, 140.0)), 3)
        ph1 = round(float(rng.uniform(-25.0, 25.0)), 3)
        sigma = round(float(rng.uniform(0.08, 0.25)), 4)
        cases.append({
            "id": f"v6s_{cid:03d}_lowsnr",
            "category": "low_snr",
            "nucleus": "1H",
            "pulprog": "zg30",
            "solvent": "CDCl3",
            "temp_k": 298.0,
            "td_complex": 8192,
            "si": 16384,
            "sw_hz": 6000.0,
            "sfo1_mhz": 500.13,
            "center_ppm": 5.0,
            "offset_ppm": 11.0,
            "pivot_ppm": 9.8,
            "digmod": 0,
            "grpdly": 0.0,
            "baseopt_already_shifted": True,
            "ph0_deg": ph0,
            "ph1_deg": ph1,
            "noise_sigma": sigma,
            "seed": 60000 + cid,
            "lines": [
                {"ppm": 2.2, "area": 1.8, "fwhm_hz": 1.2},
                {"ppm": 5.5, "area": 2.0, "fwhm_hz": 1.2},
                {"ppm": 7.8, "area": 1.9, "fwhm_hz": 1.2},
            ],
            "baseline_humps": [],
            "ground_truth": {
                "expected_ph0_deg": ph0,
                "expected_ph1_deg": ph1,
                "tol_ph0_deg": 2.5,
                "tol_ph1_deg": 5.0,
            },
        })
        cid += 1

    # 7. 20 High-Resolution 256K Drag-Phase Stress Cases
    for i in range(20):
        ph0 = round(float(rng.uniform(-180.0, 180.0)), 3)
        ph1 = round(float(rng.uniform(-90.0, 90.0)), 3)
        cases.append({
            "id": f"v6s_{cid:03d}_256k_drag",
            "category": "highres_256k_drag",
            "nucleus": "1H",
            "pulprog": "zg30",
            "solvent": "CDCl3",
            "temp_k": 298.0,
            "td_complex": 32768,
            "si": 262144,
            "sw_hz": 8000.0,
            "sfo1_mhz": 600.13,
            "center_ppm": 5.0,
            "offset_ppm": round(5.0 + 0.5 * (8000.0 / 600.13), 6),
            "pivot_ppm": 10.0,
            "digmod": 0,
            "grpdly": 0.0,
            "baseopt_already_shifted": True,
            "ph0_deg": ph0,
            "ph1_deg": ph1,
            "noise_sigma": 0.005,
            "seed": 70000 + cid,
            "lines": [
                {"ppm": 1.20, "area": 2.0, "fwhm_hz": 0.8},
                {"ppm": 3.75, "area": 1.6, "fwhm_hz": 0.8},
                {"ppm": 7.30, "area": 2.4, "fwhm_hz": 0.8},
            ],
            "baseline_humps": [],
            "ground_truth": {
                "max_drag_frame_ms": 1.0,
            },
        })
        cid += 1

    assert len(cases) == 500, f"expected 500 cases, got {len(cases)}"
    payload = {
        "schema_version": 1,
        "license": "CC0-1.0",
        "count": len(cases),
        "category_counts": dict(Counter(c["category"] for c in cases)),
        "cases": cases,
    }
    V6_OUT.write_text(json.dumps(payload, separators=(",", ":")))
    print(f"[v6] DONE -> {V6_OUT} ({len(cases)} stress cases, {payload['category_counts']})")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--step", choices=["pubchem", "bmrb", "v6", "all"], default="all")
    ap.add_argument("--bmrb-count", type=int, default=36)
    args = ap.parse_args()
    if args.step in ("pubchem", "all"):
        run_step_pubchem()
    if args.step in ("bmrb", "all"):
        run_step_bmrb(args.bmrb_count)
    if args.step in ("v6", "all"):
        run_step_v6_500()


if __name__ == "__main__":
    main()
