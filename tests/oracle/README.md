# BondSmith Oracle Verification Infrastructure (`tests/oracle/`)

Deterministic, license-clean (strictly **CC0-1.0 / MIT / BSD-3**) golden oracle datasets and raw Bruker 1D NMR fixtures for `crates/verify-oracle`.

## Python Oracle Environment

Created locally (gitignored) via `uv`:

```bash
uv venv .venv-oracle --python 3.12
uv pip install --python .venv-oracle/bin/python rdkit molmass nmrglue numpy scipy pytest
```

## Datasets & Fixtures

| Suite | File / Directory | License | Purpose |
| :--- | :--- | :---: | :--- |
| **V1 Chemistry** | `golden/v1_chemistry_oracle.json` | `CC0-1.0` | 601 diverse molecules (9,483 assertions): Hill formula, CIAAW 2021 avg MW, CODATA 2022 exact mass (cross-checked vs RDKit), ESI adducts (`[M+H]+`, `[M+Na]+`, `[M+NH4]+`, `[M-H]-`, `[M+2H]2+`), top-5 isotope envelope, IUPAC 2013 CIP (`R/S`, `r/s`, `E/Z`), canonical SMILES, InChI & InChIKey. |
| **V5 Real BMRB** | `fixtures/bmrb/` (7 Bruker 1D datasets, 4.39 MiB) | `CC0-1.0` | Real public BMRB Bruker 1D FIDs + TopSpin `pdata/1/{procs,1r,1i}` covering `DTYPA=0/2` (`i32`/`f64`), `BYTORDA=0/1` (LE/BE), `DIGMOD=0/1/3` (analog, digital, `baseopt` + `GRPDLY=76` trap), `DSPFVS=10/12/20/21`, non-pow2 `TD=19478`, `1H`/`13C`/`DEPT-135`, and `D2O`/`CDCl3`/`Acetone`/`H2O+DMSO`. |
| **V4 `nmrglue`** | `golden/v4_nmrglue_golden.json` | `CC0-1.0` | Live `nmrglue` golden vectors (`bruker.read`, `remove_digital_filter`, `read_pdata`, ppm axes, f64 DSP stages, TopSpin Mode-B `efp` correlation vs `1r`, and all 75 `DSPFVS 10–13` table entries; 2,914 assertions). |
| **V6 Synthetic** | `golden/v6_synthetic_spec.json` | `CC0-1.0` | 120 analytical synthetic 1D NMR ground-truth specs (2,301 assertions) covering `PH0`/`PH1` sweeps, `GRPDLY` & `baseopt` (`DIGMOD=3`) traps, broad baseline humps + presat water peaks, 8 Fulmer (2010) solvents + `D2O(T)` + IUPAC $\Xi$, DEPT-135 polarity, low-SNR (5–30), overlapping shoulders, Hoye multiplets, exact 2-spin `ABq`, 3-spin `ABX` strong coupling, and $^{13}\text{C}$ satellites. |
| **Manifest** | `manifest.json` | `CC0-1.0` | Pinned SHA-256 checksums, exact source URLs, byte sizes, and clean-room license firewall audit for every fixture and golden file. |

## Regenerate & Verify

```bash
# Re-verify SHA-256 manifest, live nmrglue/RDKit parity, and byte-exact determinism:
.venv-oracle/bin/python tests/oracle/scripts/verify_oracle_setup.py --check-determinism

# Or run with pytest:
.venv-oracle/bin/pytest tests/oracle/scripts/verify_oracle_setup.py -v
```
