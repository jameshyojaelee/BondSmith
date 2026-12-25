<div align="center">
  <img src="assets/bondsmith-icon.svg" alt="BondSmith" width="88" height="88" />
  <h1>BondSmith</h1>
  <p><strong>Open software for modern chemistry.</strong><br/>
  A free, local-first, MIT-licensed native desktop studio uniting publication chemical drawing, reaction schemes, 120fps 1D &amp; 2D NMR spectroscopy, and LC-MS/HRMS analysis in one compact app.</p>

  <p>
    <a href="https://jameshyojaelee.github.io/BondSmith/app/"><img src="assets/btn-web.svg" alt="Launch Web App (Browser WASM)" height="46" /></a>&nbsp;
    <a href="https://jameshyojaelee.github.io/BondSmith/download/#macos"><img src="assets/btn-macos.svg" alt="Download for macOS" height="46" /></a>&nbsp;
    <a href="https://jameshyojaelee.github.io/BondSmith/download/#windows"><img src="assets/btn-windows.svg" alt="Download for Windows" height="46" /></a>&nbsp;
    <a href="https://jameshyojaelee.github.io/BondSmith/download/#linux"><img src="assets/btn-linux.svg" alt="Download for Linux" height="46" /></a>&nbsp;
    <a href="#build-from-source"><img src="assets/btn-source.svg" alt="Build from Source" height="46" /></a>
  </p>

  <picture>
    <source media="(prefers-reduced-motion: reduce)" srcset="assets/bondsmith-commercial-poster.png" />
    <img src="assets/bondsmith-commercial.webp" alt="BondSmith (main / next release) 51 s showcase film: publication-grade chemical drawing (ACS, RSC, Nature styles), bidirectional .cdx/.mol/.sdf interop, offline Name/CAS-to-Structure, multi-vendor 120fps 1D &amp; 2D NMR + .mzML LC-MS/HRMS with shift prediction, Voigt deconvolution, Fulmer impurities, qNMR, and CASE regioisomer ranking, plus 28 local MCP tools." width="100%" />
  </picture>

  <p>
    <sub><strong>51 s Film</strong> · Publication-grade chemical CAD (ACS 14.4 pt / RSC / Nature) + bidirectional <code>.cdx</code>/<code>.mol</code>/<code>.sdf</code>, LaTeX <code>chemfig</code>/TikZ, NMReData v2.0, SI PDF &amp; <code>.docx</code> → multi-vendor 120fps 1D &amp; 2D NMR (Bruker 1D/2D / Varian 1D/2D / JEOL <code>.jdf</code> / Magritek / NMRPipe 2D / JCAMP-DX / CSV) + <code>.mzML</code> LC-MS/HRMS → In-app AI, CASE referee &amp; <strong>28 local MCP tools</strong> · <a href="https://jameshyojaelee.github.io/BondSmith/guide/"><strong>Guide Book</strong></a> · Part of <a href="https://openscienceinfra.com"><strong>Open Science Infra</strong></a> (alongside <code>FigSmith</code>, <code>pStash</code>, <code>Pixelogy</code>, <code>FlowCyto</code>, and <code>SigCurve</code>)</sub><br/>
    <sub>Latest prebuilt installer (<code>v0.4.0</code> · core 1D NMR &amp; CAD, 16 MCP tools): <a href="https://github.com/jameshyojaelee/BondSmith/releases/latest/download/BondSmith-macOS-arm64.dmg"><strong>macOS Apple Silicon (.dmg)</strong></a> · <a href="https://github.com/jameshyojaelee/BondSmith/releases/latest/download/BondSmith-macOS-x64.dmg"><strong>macOS Intel (.dmg)</strong></a> · <a href="https://github.com/jameshyojaelee/BondSmith/releases/latest/download/BondSmith-Windows-x64-Setup.exe"><strong>Windows (.exe)</strong></a> · <a href="https://github.com/jameshyojaelee/BondSmith/releases/latest/download/BondSmith-Linux-x64.deb"><strong>Linux (.deb)</strong></a> / <a href="https://github.com/jameshyojaelee/BondSmith/releases/latest/download/BondSmith-Linux-x64.AppImage"><strong>.AppImage</strong></a> · <a href="https://github.com/jameshyojaelee/BondSmith/releases">All releases</a> · <a href="#build-from-source"><strong>Build <code>main</code> for all 28 MCP tools &amp; 2D NMR</strong></a></sub>
  </p>

  <p>
    <img src="https://img.shields.io/badge/license-MIT-c81e32?style=flat-square&labelColor=111318" alt="License: MIT" />
    <img src="https://img.shields.io/badge/copyleft-0%25%20GPL%2FLGPL%2FODbL-272c36?style=flat-square&labelColor=111318" alt="Copyleft: 0% GPL/LGPL/ODbL" />
    <img src="https://img.shields.io/badge/PubChem-6%2C589%2F6%2C589%20Exact-c81e32?style=flat-square&labelColor=111318" alt="PubChem: 6,589/6,589 Exact" />
    <img src="https://img.shields.io/badge/Bruker%201D-45%2F45%20Verified-272c36?style=flat-square&labelColor=111318" alt="Bruker 1D: 45/45 Verified" />
    <img src="https://img.shields.io/badge/256K%20Drag--Phase-0.55%20ms-272c36?style=flat-square&labelColor=111318" alt="256K Drag-Phase: 0.55 ms" />
    <img src="https://img.shields.io/badge/main-1D%2F2D%20NMR%20%2B%20Interop%20%2B%2028%20MCP-c81e32?style=flat-square&labelColor=111318" alt="main: 1D/2D NMR + Interop + 28 MCP" />
  </p>
</div>

---

## Why BondSmith

- **Two Paid Suites → One Compact Native Studio:** Replaces multi-thousand-dollar, multi-gigabyte chemical drawing and NMR suites with a single offline macOS / Windows / Linux installer (`224 ms` launch, `0 Hz` idle redraw, unsaved-changes close protection, SHA-256-verified in-app updates, zero license servers, zero telemetry).
- **Bidirectional Interop, Extended Chemistry & Bench Analytics:** Native read & write for binary `.cdx`, `.cdxml`, V2000/V3000 `.mol`, and multi-record `.sdf`, offline 1,087-compound Name/CAS & systematic IUPAC parser + 64 templates (`⇧⌘N`), organometallics (coordination bonds, hapticity `η²`-`η⁸`, sandwich complexes), polymers/S-groups & Markush enumeration, TLC plate builder (`UV254`, `KMnO4`, `Ninhydrin`, `PMA`, `I2`, `CAM`, `Anisaldehyde`), HELM 1.0 peptide/DNA/RNA/modified-oligo builder, deterministic curved-arrow electron-pushing mechanism checker, ETKDGv3/MMFF94s 3D conformer ensembles (with geometry measurements, Boltzmann `r^-6` NOE distances, and `.xyz` export), live stoichiometry table, Med-Chem scorecard + ESI isotope simulator, and native OS lazy clipboards (**Universal Mac `⌘C`** and **MS Office Safe `⇧⌥⌘C`**).
- **Single Publication Geometry Engine (`0` Ink Overlaps) & Full Manuscript Exports:** One Rust layout & render stack (`parley` + `swash` + `krilla`, bundled `OFL-1.1` fonts) drives screen, strict PDF 1.4, editable semantic SVG (FigSmith & Adobe Illustrator), and 600-DPI PNG (with lossless embedded `SceneIR` round-trip) across 5 journal styles (`ACS 14.4 pt`, `RSC`, `Wiley`, `Nature`, `Slide HD`): **`6,589 / 6,589` PubChem molecules** with `0` overlaps (`0.12 ms` median). Also exports **LaTeX `chemfig` & standalone TikZ** (`.tex`), **FAIR NMReData v2.0** (`.sdf`), **multi-page Supporting Information PDF 1.4**, and **OOXML Experimental `.docx`**.
- **120fps Multi-Vendor 1D & 2D NMR + `.mzML` LC-MS/HRMS:** Zero vendor DLLs for **Bruker 1D & 2D** (`fid`/`ser`/`1r`/`2rr`, `DTYPA 0/1/2`, `DSPFVS 10-13`, `baseopt`), **Varian / Agilent 1D & 2D** (`fid` + `procpar`), **JEOL `.jdf`**, **Magritek Spinsolve**, **NMRPipe 2D** (`.ft2`/`.ft1`), **JCAMP-DX** (`.jdx`/`.dx`), **`.csv`/`.tsv`**, and **HUPO-PSI `.mzML` LC-MS/HRMS**. Features 120fps 2D contour viewports (`HSQC`/`HMBC`/`COSY`/`NOESY`/`ROESY`/`TOCSY`/`DOSY`), 1D Overlay & Vertical Stacking, `0.55 ms` 256K drag-phasing, `O(N)` `arPLS` & interactive spline baselines, Voigt/Lorentzian/Gaussian line-shape deconvolution, Fulmer (2010) trace impurities (22 lab contaminants across 10 solvents), internal/external-standard qNMR purity, heteronuclear NMR (`19F`/`31P`/`11B`/`15N`/`29Si`), pseudo-2D (`T1`/`T2`/`DOSY`/kinetics), offline ¹H/¹³C shift prediction + `O(N³)` Hungarian auto-assignment, and an offline multimodal **CASE regioisomer/diastereomer referee** (verified on **`45 / 45` real CC0 BMRB Bruker datasets**, `r = 1.0000000` TopSpin `1r` parity, `L₂ < 10⁻¹²` vs `nmrglue`).
- **BYO AI & Bundled `bondsmith-mcp` (28 Local Tools):** Bring your existing Claude, Codex, Gemini, OpenRouter, Ollama, or LM Studio workflows via an optional in-app AI drawer and a bundled stdio `bondsmith-mcp` server (28 deterministic chemistry, 1D/2D NMR, CASE, SI, HELM, DFT-GIAO, adductomics, and 25-gate verification tools + loopback Live Canvas Bridge).
- **Open Git-Friendly `.chem/` Format & Strict MIT Core:** Atomic double-clickable `.chem/` packages & `.chemz` archives (`structure.scene.json` + `< 30 KB` preview + SHA-256 FID provenance), self-contained RDKit + CoordGen + InChI 1.07 bridge, and CI-enforced zero copyleft / zero ODbL across the checked core Rust dependency graph (`cargo-deny`, with narrow Tauri v2 transitive MPL-2.0 exceptions documented in [`apps/desktop/src-tauri/deny.toml`](apps/desktop/src-tauri/deny.toml)).

## Supported Formats & Publication Exports

| Domain | Supported Native Formats (Zero Vendor DLLs) |
|---|---|
| **1D & 2D NMR** | Bruker 1D & 2D (`fid`/`ser`/`acqus`/`acqu2s`/`1r`/`2rr`/`.zip`), Varian / Agilent 1D & 2D (`fid` + `procpar`), JEOL Delta (`.jdf`), Magritek Spinsolve (`acqu.par`/`data.1d`/`spectrum.1d`), NMRPipe 2D (`.ft2`/`.ft1`/`.fid`), JCAMP-DX (`.jdx`/`.dx`), CSV / TSV |
| **LC-MS / HRMS** | HUPO-PSI `.mzML` (including `<indexedmzML>`), high-res ESI adduct isotope envelopes |
| **Chemical Interop** | Bidirectional `.cdx`, `.cdxml`, CTfile `.mol` (V2000 & V3000 with S-groups & enhanced stereo), multi-record `.sdf`, `.chemz` / `.chem/`, 3D ETKDGv3 Conformer `.xyz` |
| **Publication & FAIR Exports** | Editable semantic SVG, strict PDF 1.4, 600-DPI PNG (all with lossless embedded `SceneIR`), LaTeX `chemfig` & standalone TikZ (`.tex`), FAIR NMReData v2.0 (`.sdf`), multi-page Supporting Information PDF 1.4, OOXML Experimental `.docx` |

## Verified Benchmarks

<p align="center">
  <img src="assets/verification-benchmarks.png" alt="BondSmith empirical verification: 6,589/6,589 PubChem exact chemistry and zero-overlap layouts, 45/45 real CC0 BMRB Bruker 1D NMR datasets below 1e-12 L2 parity, and sub-millisecond real-time DSP and layout latencies." width="100%" />
</p>

| Verification Suite | Scope | Verified Result |
|---|---|---|
| **Chemistry Oracle & PubChem Stress** | `6,589` diverse PubChem molecules (`67,265` assertions) | **`6,589 / 6,589` PASS** · InChIKey `100%` · exact mass `≤ 8.04e-10 Da` |
| **Publication Layout & Vector/Raster Render** | `6,589` ACS layouts + `550` 5-style PDF/SVG/PNG/`.chemz` | **`0` ink overlaps** · bond error `4.6e-14 pt` · `550 / 550` metadata round-trip |
| **Real Bruker 1D NMR Parity** | `45` CC0 BMRB datasets (`1H`/`13C`/`DEPT`, `i32`/`f64`, `baseopt`) | **`45 / 45` bit-exact FID** · `L₂ ≤ 2.66e-13` vs `nmrglue` · `r = 1.0000000` vs `1r` |
| **Synthetic Stress & Solvent Referencing** | `500` extreme FIDs (`12` Fulmer solvents, `baseopt`, presat, low-SNR) | **`499 / 500` PASS** · `|ΔPH0|` p50 `0.076°` · `1H` solvent `≤ 0.00006 ppm` |
| **Real-Time DSP & App Startup (macOS arm64)** | `64K` FFT / `256K` drag-phase / `64K` `arPLS` / Tauri v2 GUI | **`0.32 ms` FFT · `0.55 ms` drag-phase · `10.7 ms` arPLS · `224 ms` launch** |

## MCP Quickstart (28 Local Tools on `main`)

BondSmith bundles the stdio `bondsmith-mcp` server (also invokable via the desktop binary with `--mcp`, e.g. on Linux `.AppImage`): **28 local tools** when built from `main` (and the upcoming next release), and **16 core tools** in the prebuilt `v0.4.0` installers. All MCP file reads and exports are strictly confined to `--workspace-root <DIR>` (or `BONDSMITH_WORKSPACE_ROOT`), defaulting to `~/OSI-Vault`.

```json
{
  "mcpServers": {
    "bondsmith": {
      "command": "/Applications/BondSmith.app/Contents/MacOS/bondsmith-mcp",
      "args": ["--workspace-root", "/path/to/your/lab-data"]
    }
  }
}
```

- **Windows:** `%LOCALAPPDATA%\BondSmith\bondsmith-mcp.exe` (next to `BondSmith.exe`)
- **Linux:** `/usr/bin/bondsmith-mcp` (`.deb`) or `/path/to/BondSmith-Linux-x64.AppImage` with `["--mcp", "--workspace-root", "/path/to/your/lab-data"]`
- **Environment override:** set `BONDSMITH_WORKSPACE_ROOT=/path/to/your/lab-data` instead of passing `--workspace-root`.

**28 deterministic offline tools on `main` / next release (`16` core tools in prebuilt `v0.4.0`):**
- **Core Structure, Scheme, 1D NMR & Bench (16 · in `v0.4.0` & `main`):** `analyze_molecule`, `add_molecule_to_canvas`, `build_reaction_scheme`, `style_and_annotate_scene`, `export_publication_figure` (SVG/PDF/PNG/CDX/CDXML/MOL/SDF/XYZ; plus `chemfig`/TikZ/NMReData v2.0 on `main`), `process_bruker_1d_nmr`, `check_nmr_structure_consistency`, `draft_experimental_section`, `inspect_study`, `lookup_reagent`, `validate_structure`, `resolve_name_or_cas`, `predict_nmr_shifts`, `auto_assign_nmr`, `compute_medchem_descriptors`, `calculate_stoichiometry`.
- **2D NMR, Quantitative DSP, CASE, SI & Biopolymers (7 · new on `main` / next release):**
  - `process_2d_nmr`: Loads Bruker 2D (`ser`/`2rr`), Varian 2D (`fid`+`procpar`), or NMRPipe 2D (`.ft2`/`.ft1`), runs `Pipeline2D`, and picks cross-peaks with SNR and diagonal guards.
  - `rank_regioisomers_case`: Deterministically ranks up to 64 candidate regioisomers or diastereomers against HRMS, 1D ¹H/¹³C, multiplicity-edited HSQC, HMBC, and 3D NOESY/ROESY evidence with structured citations.
  - `deconvolve_nmr_region`: Fits overlapping 1D peaks into analytical pseudo-Voigt, Lorentzian, or Gaussian components via bounded Levenberg-Marquardt nonlinear least squares.
  - `detect_nmr_impurities`: Detects 22 ubiquitous Fulmer (2010) trace contaminants across 10 deuterated solvents for `1H` and `13C` with multi-signal confidence scores and exclusion windows.
  - `compute_qnmr_purity`: Computes quantitative `1H` NMR purity (`% w/w`), mmol amount, external-calibration concentration (`mmol/L`), and signal-to-signal RSD.
  - `compile_supporting_info`: Compiles multi-compound Supporting Information PDF 1.4 (`.pdf`), OOXML Experimental Section (`.docx`), or FAIR NMReData v2.0 archive (`.sdf`).
  - `build_biopolymer_helm`: Builds peptides, DNA, RNA, modified oligonucleotides (`2'-OMe`, `2'-F`, `LNA`, phosphorothioate), and HELM 1.0 biopolymers with formulas, exact/average MW, multi-charge ESI envelopes, SMILES, and 2D scenes.
- **DFT-GIAO, 3D Forward NMR, Adductomics & 25-Gate Verification (5 · new on `main` / next release):**
  - `generate_dft_giao_deck`: Writes ORCA or Gaussian GIAO NMR input decks for conformer ensembles, plus xTB/CREST conformer-search decks (the quantum-chemistry program itself runs separately).
  - `analyze_dft_giao_nmr`: Parses finished ORCA/Gaussian outputs, Boltzmann-averages shieldings into scaled shifts, and scores candidate structures with DP4+.
  - `predict_nmr_3d_forward`: Predicts conformer-averaged shifts and vicinal `3J(H,H)` couplings from 3D geometry (ring current, bond anisotropy, γ-gauche, and Haasnoot-Altona Karplus terms).
  - `build_or_screen_adductome`: Builds covalent DNA/RNA, protein-residue, and glutathione adducts with exact masses, isotope envelopes, and diagnostic fragments, or screens `.mzML` MS1/MS2 runs for them with tiered confidence.
  - `verify_structure_25_gates`: Checks candidate structures against 25 deterministic valence, formula, ring-strain, stereochemistry, and spectral-consistency gates.

<a id="build-from-source"></a>
<details>
<summary><strong>Build from Source &amp; Architecture</strong></summary>

**Prerequisites:**
- **Rust >= 1.96** (Edition 2024), **Node 22+**, and **pnpm 10+**
- **Tauri v2 platform prerequisites:**
  - **macOS:** Xcode Command Line Tools (`xcode-select --install`)
  - **Linux (Debian/Ubuntu):** WebKitGTK 4.1 + OpenSSL dev packages (`sudo apt install build-essential pkg-config libssl-dev libwebkit2gtk-4.1-dev libgtk-3-dev libayatana-appindicator3-dev librsvg2-dev`)
  - **Windows:** Visual Studio C++ Build Tools (MSVC) and Microsoft Edge WebView2

```bash
# 1. Install JS/TS workspace dependencies
pnpm install

# 2. Fetch prebuilt SHA-256-verified libchem_rdkit (or build native/rdkit-bridge and set BONDSMITH_RDKIT_LIB)
BONDSMITH_REPO=jameshyojaelee/BondSmith native/rdkit-bridge/scripts/fetch-prebuilt.sh
# Optional explicit library path override:
# export BONDSMITH_RDKIT_LIB="$PWD/native/rdkit-bridge/build/dist/lib/libchem_rdkit.dylib"

# 3. Run the Rust workspace test suite
cargo test --workspace --locked -- --test-threads=1

# 4. Verify strict permissive license & advisory gate
cargo deny check licenses advisories bans
cargo deny --config apps/desktop/src-tauri/deny.toml --manifest-path apps/desktop/src-tauri/Cargo.toml check licenses advisories bans

# 5. Typecheck & build the Tauri v2 desktop frontend
pnpm --filter @bondsmith/desktop typecheck
pnpm --filter @bondsmith/desktop build

# 6. Launch the native desktop app in dev mode
(cd apps/desktop && pnpm dlx @tauri-apps/cli@2 dev)
```

- `apps/desktop/`: Tauri v2 host + React 19 / TypeScript HiDPI Canvas2D UI (`0 Hz` idle scheduler, 2D contour canvas, TLC/HELM/SI/Batch NMR/3D conformer modals, SHA-256 updater)
- `crates/chem-{model,rdkit-bridge,layout,render,clipboard}/`: Canonical `SceneGraph`, `.chem`/`.chemz`/NMReData v2.0/OOXML `.docx` I/O, organometallics/polymers/TLC/HELM/mechanism checker, CoordGen/ETKDGv3/InChI bridge, `parley`+`swash` CAD compiler, `krilla` PDF 1.4 / multi-page SI PDF / SVG / 600-DPI PNG / `chemfig` & TikZ, native lazy OS clipboards
- `crates/bondsmith-ai/`: Optional BYO AI provider router, offline CASE regioisomer referee, stdio `bondsmith-mcp` server (28 local chemistry/NMR tools), and loopback Live Canvas Bridge
- `crates/bondsmith-memfs/`: Virtual in-memory `.chem` / `.chemz` filesystem layer for portable/sandboxed targets
- `crates/{spectra-io,nmr-dsp,verify-oracle}/`: Zero-DLL Bruker 1D/2D, Varian 1D/2D, JEOL `.jdf`, Magritek Spinsolve, NMRPipe 2D, JCAMP-DX, CSV & `.mzML` readers; `f64` BLAKE3-cached 1D/2D DSP (`NMR1`/`NMR2` 120fps streaming), Voigt deconvolution, Fulmer impurities, qNMR, heteronuclei, pseudo-2D, offline shift prediction + Hungarian/2D auto-assign, and unified V1-V8 multi-oracle verifier
- `crates/{tauri-plugin-bondsmith,bondsmith-wasm}/`: Companion Tauri v2 command plugin and WebAssembly bindings (built outside the default workspace graph)
- `native/rdkit-bridge/`: CMake superbuild producing self-contained `libchem_rdkit.{dylib,so}` / `chem_rdkit.dll`
- `styles/`, `keymaps/`, `assets/fonts/`, `tests/oracle/`: 5 publisher styles, collision-free keymaps, `OFL-1.1` fonts, and SHA-256 pinned CC0 oracle fixtures

</details>

## License & Clean-Room Notice

Licensed under the [MIT License](LICENSE). See [CONTRIBUTING.md](CONTRIBUTING.md) for the Clean-Room DCO policy.

<sub>TopSpin® is a trademark of Bruker BioSpin. BondSmith is an independent, 100% clean-room MIT open-source project and is not affiliated with, endorsed by, or sponsored by any commercial chemistry drawing, analytical instrument, or spectroscopy software vendor.</sub>
