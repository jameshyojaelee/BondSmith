<div align="center">
  <img src="assets/bondsmith-icon.svg" alt="BondSmith" width="88" height="88" />
  <h1>BondSmith</h1>
  <p><strong>Chemical drawing and NMR processing in one open-source desktop app.</strong><br/>
  Draw a scheme, process the spectra, check that they agree, and export the Supporting Information. It works offline on macOS, Windows, and Linux.</p>

  <p>
    <a href="https://jameshyojaelee.github.io/BondSmith/app/"><img src="assets/btn-web.svg" alt="Launch Web App" height="46" /></a>&nbsp;
    <a href="https://jameshyojaelee.github.io/BondSmith/download/#macos"><img src="assets/btn-macos.svg" alt="Download for macOS" height="46" /></a>&nbsp;
    <a href="https://jameshyojaelee.github.io/BondSmith/download/#windows"><img src="assets/btn-windows.svg" alt="Download for Windows" height="46" /></a>&nbsp;
    <a href="https://jameshyojaelee.github.io/BondSmith/download/#linux"><img src="assets/btn-linux.svg" alt="Download for Linux" height="46" /></a>&nbsp;
    <a href="#build-from-source"><img src="assets/btn-source.svg" alt="Build from Source" height="46" /></a>
  </p>

  <picture>
    <source media="(prefers-reduced-motion: reduce)" srcset="assets/bondsmith-commercial-poster.png" />
    <img src="assets/bondsmith-commercial.webp" alt="BondSmith v1.2.0 demo: drawing a reaction scheme, processing 1D and 2D NMR, ranking candidate structures, and exporting Supporting Information" width="100%" />
  </picture>

  <p>
    <img src="https://img.shields.io/badge/license-MIT-c81e32?style=flat-square&labelColor=111318" alt="License: MIT" />
    <img src="https://img.shields.io/badge/copyleft-0%25%20GPL%2FLGPL%2FODbL-272c36?style=flat-square&labelColor=111318" alt="No GPL, LGPL, or ODbL code" />
    <img src="https://img.shields.io/badge/v1.2.0-1D%2F2D%20NMR%20%2B%20Interop%20%2B%20SI-c81e32?style=flat-square&labelColor=111318" alt="Version 1.2.0" />
  </p>
  <p>
    <sub><a href="https://jameshyojaelee.github.io/BondSmith/guide/">Guide book</a> · <a href="https://github.com/jameshyojaelee/BondSmith/releases">All releases</a> · <a href="https://openscienceinfra.com">Open Science Infra</a></sub>
  </p>
</div>

## Install

| Platform | Download |
| :--- | :--- |
| macOS (Apple Silicon) | [BondSmith-macOS-arm64.dmg](https://github.com/jameshyojaelee/BondSmith/releases/latest/download/BondSmith-macOS-arm64.dmg) |
| macOS (Intel) | [BondSmith-macOS-x64.dmg](https://github.com/jameshyojaelee/BondSmith/releases/latest/download/BondSmith-macOS-x64.dmg) |
| Windows (x64) | [BondSmith-Windows-x64-Setup.exe](https://github.com/jameshyojaelee/BondSmith/releases/latest/download/BondSmith-Windows-x64-Setup.exe) |
| Linux (x64) | [.deb](https://github.com/jameshyojaelee/BondSmith/releases/latest/download/BondSmith-Linux-x64.deb) or [.AppImage](https://github.com/jameshyojaelee/BondSmith/releases/latest/download/BondSmith-Linux-x64.AppImage) |

The [download page](https://jameshyojaelee.github.io/BondSmith/download/) has first-launch steps for each system. To try it without installing, open the [web app](https://jameshyojaelee.github.io/BondSmith/app/).

## Drawing

- Use familiar hover shortcuts to draw structures, reaction schemes, organometallics, polymers, and Markush groups.
- Type a compound name or CAS number to get a structure. The offline library has 1,087 compounds and also parses systematic names.
- Apply ACS, RSC, Wiley, Nature, or slide styles.
- Build peptides and oligonucleotides from HELM, draw TLC plates, fill in stoichiometry tables, and generate 3D conformers.

## NMR and mass spectrometry

- Open raw spectra without vendor software, and process them with TopSpin-style commands if you already know them.
- Phase, baseline-correct, integrate, stack, and deconvolve 1D spectra. HSQC, HMBC, COSY, NOESY, ROESY, TOCSY, and DOSY open as 2D contour plots.
- Predict ¹H and ¹³C shifts, assign peaks automatically, and rank candidate regioisomers or diastereomers against your data.
- Flag common solvent impurities and calculate qNMR purity.
- Read `.mzML` LC-MS/HRMS files and simulate isotope patterns.

## File formats

| Type | Supported |
| :--- | :--- |
| Structures (read and write) | `.cdx`, `.cdxml`, `.mol` (V2000 and V3000), `.sdf`, `.chem`, `.chemz` |
| NMR | Bruker 1D/2D, Varian/Agilent 1D/2D, JEOL `.jdf`, Magritek Spinsolve, NMRPipe 2D, JCAMP-DX, CSV/TSV |
| Mass spectrometry | `.mzML` |
| Figures | SVG, PDF, 600-DPI PNG, LaTeX `chemfig`, TikZ |
| Manuscript | Supporting Information PDF, experimental section `.docx`, NMReData v2.0 `.sdf` |

SVG, PDF, and PNG figures carry an embedded copy of the drawing, so BondSmith can reopen them for editing. The native `.chem` format is a folder of plain files that works well with Git.

## Testing

All 6,589 PubChem test molecules pass the structure checks and lay out with no overlapping ink. For NMR, 45 public Bruker 1D datasets from BMRB match `nmrglue` and the TopSpin-processed spectra. A separate set of 500 difficult synthetic FIDs has one failure.

<p align="center">
  <img src="assets/verification-benchmarks.png" alt="BondSmith validation benchmarks: 6,589 PubChem structure checks, 45 BMRB Bruker 1D NMR datasets, and layout/DSP latency" width="100%" />
</p>

## AI and automation

AI is optional. The app has a chat drawer for Claude, Codex, Gemini, OpenRouter, Ollama, or LM Studio, and it includes an MCP server with 28 tools. The tools run locally and can only read and write inside the folder you set. If you connect a cloud model, it receives the results of the tools it calls.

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

On Windows the server is `%LOCALAPPDATA%\BondSmith\bondsmith-mcp.exe`. With the Linux `.deb` it is `/usr/bin/bondsmith-mcp`. For the AppImage, run the app itself with `--mcp`. The [developer page](https://jameshyojaelee.github.io/BondSmith/developers/) covers the CLI, macros, and WebAssembly build.

## Build from source

You need Rust 1.96 or later, Node 22+, and pnpm 10+, plus these system packages:

- macOS: `xcode-select --install`
- Debian/Ubuntu: `sudo apt install build-essential pkg-config libssl-dev libwebkit2gtk-4.1-dev libgtk-3-dev libayatana-appindicator3-dev librsvg2-dev`
- Windows: Visual Studio C++ Build Tools and Microsoft Edge WebView2

```bash
pnpm install
BONDSMITH_REPO=jameshyojaelee/BondSmith native/rdkit-bridge/scripts/fetch-prebuilt.sh
cargo test --workspace --locked -- --test-threads=1
(cd apps/desktop && pnpm dlx @tauri-apps/cli@2 dev)
```

## License

[MIT](LICENSE). See [CONTRIBUTING.md](CONTRIBUTING.md) before sending a patch.

<sub>TopSpin® is a trademark of Bruker BioSpin. BondSmith is an independent project and is not affiliated with, endorsed by, or sponsored by any commercial chemistry drawing, analytical instrument, or spectroscopy software vendor.</sub>
