<div align="center">
  <img src="assets/bondsmith-icon.svg" alt="BondSmith" width="88" height="88" />
  <h1>BondSmith</h1>
  <p><strong>Open software for modern chemistry.</strong><br/>
  Unified, 100% MIT-licensed, clean-room, local-first chemical structure drawing and 1D NMR spectroscopy studio.</p>

  <p>
    <a href="https://github.com/jameshyojaelee/BondSmith/releases/latest"><img src="assets/btn-macos.svg" alt="Download for macOS" height="46" /></a>&nbsp;
    <a href="https://github.com/jameshyojaelee/BondSmith/releases/latest"><img src="assets/btn-windows.svg" alt="Download for Windows" height="46" /></a>&nbsp;
    <a href="https://github.com/jameshyojaelee/BondSmith/releases/latest"><img src="assets/btn-linux.svg" alt="Download for Linux" height="46" /></a>&nbsp;
    <a href="#building--testing"><img src="assets/btn-source.svg" alt="Build from Source" height="46" /></a>
  </p>

  <picture>
    <source media="(prefers-reduced-motion: reduce)" srcset="assets/bondsmith-commercial-poster.png" />
    <img src="assets/bondsmith-commercial.webp" alt="BondSmith commercial: publication-grade chemical structure drawing (ACS, RSC, Nature styles) and 120fps pure-Rust Bruker 1D NMR spectroscopy in one local-first MIT studio." width="100%" />
  </picture>

  <p>
    <sub><strong>36 s Film</strong> — Publication-grade chemical CAD (ACS 14.4 pt / RSC / Nature) → 120fps Bruker 1D NMR (FID → FFT → phase lock → arPLS → DEPT-135) → Open <code>.chem</code> / <code>.chemz</code> · Part of <a href="https://openscienceinfra.com"><strong>Open Science Infra</strong></a> (alongside <code>pStash</code>, <code>Pixelogy</code>, <code>FlowCyto</code>, and <code>SigCurve</code>)</sub><br/>
    <sub>Direct download: <a href="https://github.com/jameshyojaelee/BondSmith/releases/latest/download/BondSmith-macOS-arm64.dmg"><strong>macOS Apple Silicon (.dmg)</strong></a> · <a href="https://github.com/jameshyojaelee/BondSmith/releases/latest/download/BondSmith-macOS-x64.dmg"><strong>macOS Intel (.dmg)</strong></a> · <a href="https://github.com/jameshyojaelee/BondSmith/releases/latest/download/BondSmith-Windows-x64-Setup.exe"><strong>Windows (.exe)</strong></a> · <a href="https://github.com/jameshyojaelee/BondSmith/releases/latest/download/BondSmith-Linux-x64.deb"><strong>Linux (.deb)</strong></a> / <a href="https://github.com/jameshyojaelee/BondSmith/releases/latest/download/BondSmith-Linux-x64.AppImage"><strong>.AppImage</strong></a> · <a href="https://github.com/jameshyojaelee/BondSmith/releases">All releases</a></sub>
  </p>

  <p>
    <img src="https://img.shields.io/badge/license-MIT-c81e32?style=flat-square&labelColor=111318" alt="License: MIT" />
    <img src="https://img.shields.io/badge/copyleft-0%25%20GPL%2FLGPL%2FODbL-272c36?style=flat-square&labelColor=111318" alt="Copyleft: 0% GPL/LGPL/ODbL" />
    <img src="https://img.shields.io/badge/PubChem-6%2C589%2F6%2C589%20Exact-c81e32?style=flat-square&labelColor=111318" alt="PubChem: 6,589/6,589 Exact" />
    <img src="https://img.shields.io/badge/Bruker%201D-45%2F45%20Verified-272c36?style=flat-square&labelColor=111318" alt="Bruker 1D: 45/45 Verified" />
    <img src="https://img.shields.io/badge/256K%20Drag--Phase-0.55%20ms-272c36?style=flat-square&labelColor=111318" alt="256K Drag-Phase: 0.55 ms" />
    <img src="https://img.shields.io/badge/macOS%20Binary-21%20MB-c81e32?style=flat-square&labelColor=111318" alt="macOS Binary: 21 MB" />
  </p>
</div>

---

## Highlights

- **Local-First & 100% Offline:** Native Rust workspace powering the Tauri v2 desktop application across macOS (Apple Silicon & Intel), Windows (MSVC `/MD`), and Linux (Ubuntu 22.04 `glibc 2.35` baseline).
- **100% Clean-Room & Permissively Licensed:** Strictly MIT core gated in CI via `cargo-deny` (`MIT`, `Apache-2.0`, `BSD-2-Clause`, `BSD-3-Clause`, `ISC`, `Zlib`, `BSL-1.0`, `Unicode-3.0`, `OFL-1.1`). Zero copyleft, ODbL, or proprietary contamination.
- **Single Authoritative Layout & Vector Pipeline (`chem-layout` + `chem-render`):** Exact tight-ink chemical typography (`parley` + `fontique` + `swash` + `rstar`) with bundled metric-exact permissive fonts (`Arimo`, `Liberation Sans`, `STIX Two`, `Inter`, `JetBrains Mono`), lowering identically to HiDPI Canvas2D, strict **PDF 1.4** (`krilla`), standalone SVG with embedded `SceneIR`, and 600-DPI PNG (`resvg` + `tiny-skia`, `pHYs = 23,622 px/m` + zstd `iTXt`).
- **Native Multi-Representation Clipboard (`chem-clipboard`):** macOS lazy `NSPasteboardItemDataProvider` with both Universal Mac (PDF 1.4-first) and MS Office Cross-Platform (SVG-first) profiles, Windows delayed-rendering `EmfPlusDual` + `GDICOMMENT`, and Linux Wayland/X11 MIME offers.
- **Pure-Rust 1D NMR Engine (`spectra-io` + `nmr-dsp`):** Zero-DLL Bruker 1D ingestion (`DTYPA 0/1/2`, `BYTORDA 0/1`, `DSPFVS 10–13`, `DIGMOD=3` `baseopt` impulse guard), `f64` `rustfft` + BLAKE3 stage cache, sub-millisecond fused 120fps drag-phasing + min-max viewport binning, high-pass pre-flattened ACME & DEPT-135 wing-symmetry auto-phasing, `O(N)` pentadiagonal `arPLS` baseline, and Fulmer (2010) / IUPAC $\Xi$ referencing.
- **Self-Contained Chemistry Bridge (`native/rdkit-bridge` + `crates/chem-rdkit-bridge`):** Lazy-loaded C ABI wrapper over pinned static RDKit, Schrödinger CoordGen (BSD-3), and IUPAC InChI 1.07+ (MIT) compiled into a single dynamic library (`libchem_rdkit`) with zero leaked runtime dependencies.
- **Canonical Publication Styles & Collision-Free Keymaps:** Five publisher-guideline style sheets (`styles/*.toml`) and collision-tested clean-room keymaps (`keymaps/*.toml`).

## Repository Layout

- `apps/desktop/` — Tauri v2 desktop host + React 19 / TypeScript HiDPI Canvas2D UI
- `crates/chem-model/` — Canonical data model (`AtomId`, `ChemTargetId`, `SceneGraph`, `Study`), style/keymap loaders, and atomic `.chem/` + `.chemz` package I/O
- `crates/chem-rdkit-bridge/` — Dynamic `libloading` bridge to `libchem_rdkit` + CIAAW/CODATA mass calculations
- `crates/chem-layout/` — Single authoritative chemical typography and CAD geometry layout compiler (`BSDS` wire output)
- `crates/chem-render/` — Unified PDF 1.4 (`krilla`), SVG, `< 30 KB` preview SVG, and 600-DPI PNG (`resvg`/`tiny-skia`) renderer
- `crates/chem-clipboard/` — Native macOS, Windows, and Linux multi-representation clipboard engines
- `crates/spectra-io/` — Pure-Rust zero-DLL Bruker 1D and JCAMP-DX spectroscopy parsers
- `crates/nmr-dsp/` — `f64` NMR signal processing pipeline, BLAKE3 DAG cache, and 120fps `NMR1` viewport binning
- `crates/verify-oracle/` — Multi-oracle verification harness (V1 chemistry, V4 `nmrglue`, V5 CC0 BMRB Bruker 1D `1r`, V6 synthetic ground truth, V7 layout/render/clipboard, V8 latency gates)
- `native/rdkit-bridge/` — CMake superbuild producing self-contained `libchem_rdkit.{dylib,so}` / `chem_rdkit.dll`
- `styles/` — Canonical ACS, RSC, Wiley/*Angewandte*, Nature Research, and 16:9 HD slide style TOMLs
- `keymaps/` — Canonical collision-free clean-room keymap TOMLs (`organic_hover.toml`, `spectroscopy.toml`)
- `assets/fonts/` — Vendored permissive metric-exact font families (`OFL-1.1`) with licenses and `PROVENANCE.md`
- `tests/oracle/` — Pinned SHA-256 CC0/permissive golden datasets and raw CC0 BMRB Bruker 1D fixtures

## Building & Testing

```bash
# Typecheck and run Rust workspace tests
cargo check --workspace
cargo test --workspace

# Run full verification suite with bundled libchem_rdkit
BONDSMITH_REQUIRE_RDKIT=1 cargo test --workspace --release

# Verify strict permissive license & advisory gate
cargo deny check licenses advisories bans

# Typecheck and build the desktop frontend
pnpm --filter @bondsmith/desktop typecheck
pnpm --filter @bondsmith/desktop build
```

## License

Licensed under the [MIT License](LICENSE). See [CONTRIBUTING.md](CONTRIBUTING.md) for the Clean-Room DCO policy.
