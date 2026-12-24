<div align="center">
  <img src="assets/bondsmith-icon.svg" alt="BondSmith" width="88" height="88" />
  <h1>BondSmith</h1>
  <p><strong>Open software for modern chemistry.</strong><br/>
  A free, local-first, MIT-licensed alternative to ChemDraw and MestReNova (Mnova) — uniting publication chemical drawing, reaction schemes, and 120fps NMR spectroscopy in one compact native studio.</p>

  <p>
    <a href="https://jameshyojaelee.github.io/BondSmith/download/#macos"><img src="assets/btn-macos.svg" alt="Download for macOS" height="46" /></a>&nbsp;
    <a href="https://jameshyojaelee.github.io/BondSmith/download/#windows"><img src="assets/btn-windows.svg" alt="Download for Windows" height="46" /></a>&nbsp;
    <a href="https://jameshyojaelee.github.io/BondSmith/download/#linux"><img src="assets/btn-linux.svg" alt="Download for Linux" height="46" /></a>&nbsp;
    <a href="#build-from-source"><img src="assets/btn-source.svg" alt="Build from Source" height="46" /></a>
  </p>

  <picture>
    <source media="(prefers-reduced-motion: reduce)" srcset="assets/bondsmith-commercial-poster.png" />
    <img src="assets/bondsmith-commercial.webp" alt="BondSmith v0.4.0 51 s showcase film: publication-grade chemical drawing (ACS, RSC, Nature styles), bidirectional .cdx/.mol/.sdf interop, offline Name/CAS-to-Structure, multi-vendor 120fps 1D NMR with shift prediction and Hungarian auto-assign, and live in-app AI structure review and NMR verification with 16 local MCP tools." width="100%" />
  </picture>

  <p>
    <sub><strong>51 s Film</strong> · Publication-grade chemical CAD (ACS 14.4 pt / RSC / Nature) + bidirectional <code>.cdx</code>/<code>.mol</code>/<code>.sdf</code> &amp; offline Name/CAS → multi-vendor 120fps 1D NMR (Bruker / JCAMP-DX / Varian / CSV) + shift prediction &amp; Hungarian auto-assign → In-app AI structure review &amp; NMR check (16 MCP tools) · <a href="https://jameshyojaelee.github.io/BondSmith/guide/"><strong>Guide Book</strong></a> · Part of <a href="https://openscienceinfra.com"><strong>Open Science Infra</strong></a> (alongside <code>FigSmith</code>, <code>pStash</code>, <code>Pixelogy</code>, <code>FlowCyto</code>, and <code>SigCurve</code>)</sub><br/>
    <sub>Direct download: <a href="https://github.com/jameshyojaelee/BondSmith/releases/latest/download/BondSmith-macOS-arm64.dmg"><strong>macOS Apple Silicon (.dmg)</strong></a> · <a href="https://github.com/jameshyojaelee/BondSmith/releases/latest/download/BondSmith-macOS-x64.dmg"><strong>macOS Intel (.dmg)</strong></a> · <a href="https://github.com/jameshyojaelee/BondSmith/releases/latest/download/BondSmith-Windows-x64-Setup.exe"><strong>Windows (.exe)</strong></a> · <a href="https://github.com/jameshyojaelee/BondSmith/releases/latest/download/BondSmith-Linux-x64.deb"><strong>Linux (.deb)</strong></a> / <a href="https://github.com/jameshyojaelee/BondSmith/releases/latest/download/BondSmith-Linux-x64.AppImage"><strong>.AppImage</strong></a> · <a href="https://github.com/jameshyojaelee/BondSmith/releases">All releases</a></sub>
  </p>

  <p>
    <img src="https://img.shields.io/badge/license-MIT-c81e32?style=flat-square&labelColor=111318" alt="License: MIT" />
    <img src="https://img.shields.io/badge/copyleft-0%25%20GPL%2FLGPL%2FODbL-272c36?style=flat-square&labelColor=111318" alt="Copyleft: 0% GPL/LGPL/ODbL" />
    <img src="https://img.shields.io/badge/PubChem-6%2C589%2F6%2C589%20Exact-c81e32?style=flat-square&labelColor=111318" alt="PubChem: 6,589/6,589 Exact" />
    <img src="https://img.shields.io/badge/Bruker%201D-45%2F45%20Verified-272c36?style=flat-square&labelColor=111318" alt="Bruker 1D: 45/45 Verified" />
    <img src="https://img.shields.io/badge/256K%20Drag--Phase-0.55%20ms-272c36?style=flat-square&labelColor=111318" alt="256K Drag-Phase: 0.55 ms" />
    <img src="https://img.shields.io/badge/v0.4.0-Interop%20%2B%20Multi--NMR%20%2B%2016%20MCP-c81e32?style=flat-square&labelColor=111318" alt="v0.4.0: Interop + Multi-NMR + 16 MCP" />
  </p>
</div>

---

## Why BondSmith

- **Two Paid Suites → One Compact Native Studio:** Replaces multi-thousand-dollar, multi-gigabyte chemical drawing and NMR suites with a single offline macOS / Windows / Linux installer (`224 ms` launch, `0 Hz` idle redraw, unsaved-changes close protection, SHA-256-verified in-app updates, zero license servers, zero telemetry).
- **Bidirectional Interop, Offline Name/CAS & Publication Schemes:** Native read & write for binary `.cdx`, `.cdxml`, V2000/V3000 `.mol`, and multi-record `.sdf` (plus 3D Conformer `.xyz` export and lossless `SceneIR` round-trip in SVG/PDF/PNG), offline 1,085-compound Name/CAS & systematic IUPAC parser + 64 templates (`⇧⌘N`), multi-molecule reaction artboards, live stoichiometry table, Med-Chem scorecard + ESI isotope simulator + instant 3D conformer viewer, live chemical & geometric structure linting, editable SVG/PDF 1.4 export (FigSmith & Adobe Illustrator), and native OS lazy clipboards (**Universal Mac `⌘C`** and **MS Office Safe `⇧⌥⌘C`**).
- **Single Publication Geometry Engine (`0` Ink Overlaps):** One Rust layout & render stack (`parley` + `swash` + `krilla`, bundled `OFL-1.1` fonts) drives screen, PDF 1.4, SVG, and 600-DPI PNG across 5 journal styles (`ACS 14.4 pt`, `RSC`, `Wiley`, `Nature`, `Slide HD`)—**`6,589 / 6,589` PubChem molecules** with `0` overlaps (`0.12 ms` median).
- **120fps Multi-Vendor 1D NMR, Shift Prediction & Hungarian Auto-Assign:** Zero vendor DLLs for **Bruker** (`DTYPA 0/1/2`, `DSPFVS 10–13`, `baseopt`), **JCAMP-DX** (`.jdx`/`.dx`), **Varian / Agilent** (`.fid` + `procpar`), and **`.csv`/`.tsv`**; 120fps Overlay & Vertical Stacking, `0.55 ms` 256K drag-phasing, high-pass ACME & DEPT-135 polarity auto-phasing, `O(N)` `arPLS` baseline (`10.7 ms`), Fulmer / IUPAC Ξ referencing, and offline ¹H/¹³C shift prediction + `O(N³)` Hungarian optimal auto-assignment—**`45 / 45` real CC0 BMRB Bruker datasets** (`r = 1.0000000` TopSpin `1r` parity, `L₂ < 10⁻¹²` vs `nmrglue`).
- **BYO AI & Bundled `bondsmith-mcp` (16 Local Tools):** Bring your existing Claude, Codex, Gemini, OpenRouter, Ollama, or LM Studio workflows via an optional in-app AI drawer and a bundled stdio `bondsmith-mcp` server (16 deterministic chemistry/NMR tools + loopback Live Canvas Bridge).
- **Open Git-Friendly `.chem/` Format & Strict MIT Core:** Atomic double-clickable `.chem/` packages & `.chemz` archives (`structure.scene.json` + `< 30 KB` preview + SHA-256 FID provenance), self-contained RDKit + CoordGen + InChI 1.07 bridge, and CI-enforced zero copyleft / zero ODbL across the checked core Rust dependency graph (`cargo-deny`, with narrow Tauri v2 transitive MPL-2.0 exceptions documented in [`apps/desktop/src-tauri/deny.toml`](apps/desktop/src-tauri/deny.toml)).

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

## MCP Quickstart (16 Local Tools)

Every BondSmith release bundles the stdio `bondsmith-mcp` server (also invokable via the desktop binary with `--mcp`, e.g. on Linux `.AppImage`). All MCP file reads and exports are strictly confined to `--workspace-root <DIR>` (or `BONDSMITH_WORKSPACE_ROOT`), defaulting to `~/OSI-Vault`.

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

- `apps/desktop/`: Tauri v2 host + React 19 / TypeScript HiDPI Canvas2D UI (`0 Hz` idle scheduler, SHA-256 updater)
- `crates/chem-{model,rdkit-bridge,layout,render,clipboard}/`: Canonical `SceneGraph`, `.chem`/`.chemz` I/O, CoordGen/InChI bridge, `parley`+`swash` CAD compiler, `krilla` PDF 1.4 / SVG / 600-DPI PNG, native lazy OS clipboards
- `crates/bondsmith-ai/`: Optional BYO AI provider router, stdio `bondsmith-mcp` server (16 local chemistry/NMR tools), and loopback Live Canvas Bridge
- `crates/bondsmith-memfs/`: Virtual in-memory `.chem` / `.chemz` filesystem layer for portable/sandboxed targets
- `crates/{spectra-io,nmr-dsp,verify-oracle}/`: Zero-DLL Bruker / JCAMP-DX / Varian / CSV 1D readers, `f64` BLAKE3-cached DSP, offline ¹H/¹³C shift prediction + Hungarian auto-assign, `NMR1` 120fps binning, and unified V1-V8 multi-oracle verifier
- `crates/{tauri-plugin-bondsmith,bondsmith-wasm}/`: Companion Tauri v2 command plugin and WebAssembly bindings (built outside the default workspace graph)
- `native/rdkit-bridge/`: CMake superbuild producing self-contained `libchem_rdkit.{dylib,so}` / `chem_rdkit.dll`
- `styles/`, `keymaps/`, `assets/fonts/`, `tests/oracle/`: 5 publisher styles, collision-free keymaps, `OFL-1.1` fonts, and SHA-256 pinned CC0 oracle fixtures

</details>

## License & Trademark Notice

Licensed under the [MIT License](LICENSE). See [CONTRIBUTING.md](CONTRIBUTING.md) for the Clean-Room DCO policy.

<sub>ChemDraw® is a registered trademark of Revvity Signals Software, Inc.; MestReNova® and Mnova® are registered trademarks of Mestrelab Research, S.L.; TopSpin® is a trademark of Bruker BioSpin. BondSmith is an independent, 100% clean-room MIT open-source project and is not affiliated with, endorsed by, or sponsored by any of these companies.</sub>
