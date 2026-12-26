# CI Runner Platform Evaluation: Stock GitHub Actions vs. Blacksmith vs. Depot

## Executive Verdict
**Winner for BondSmith & the Open Science Infra (Rust + Tauri) Suite: [Blacksmith.sh](https://www.blacksmith.sh/)** (the exact platform powering `pingdotgg/t3code`'s sub-10-minute 6-platform releases).

## Measured 30-Day Baseline Across the Suite (Stock GitHub Actions)

| Repository | 30-Day Runs | Current Critical-Path Wall Time | Monthly Wall Hours | Stock GH Equivalent Compute |
| :--- | ---: | :--- | ---: | ---: |
| **BondSmith** (`Core CI`) | 53 | `20m 05s` med (`27m 18s` peak) | `14.8 h` | `204.5` Linux-eq hrs (`~$73.60`) |
| **BondSmith** (`Release`) | 11 | `15m 40s` med (`27m 06s` v1.2.0) | `2.3 h` | `72.2` Linux-eq hrs (`~$26.00`) |
| **BondSmith** (`build-rdkit-bridge`) | 18 | `6m 22s` med (`29m 12s` cold C++) | `3.4 h` | `~65` Linux-eq hrs (`~$23.40`) |
| **SigCurve** (`CI` + `Release`) | 67 | `10m 47s` CI / `26m 02s` Release | `26.0 h` | `50.7` Linux-eq hrs (`~$18.25`) |
| **Pixelogy** (`CI` + `Release`) | 22 | `13m 13s` CI / `22m 50s` Release | `9.6 h` | `16.4` Linux-eq hrs (`~$5.90`) |
| **FigSmith** (`CI` + `Release`) | 38 | `4m 54s` CI / `26m 16s` Release | `6.1 h` | `~28.0` Linux-eq hrs (`~$10.10`) |
| **FlowCyto** + **pStash** | 222 | `3m 30s–11m 42s` | `38.2 h` | `~95.0` Linux-eq hrs (`~$34.20`) |

*(Note: Public repositories receive free GitHub Actions minutes on stock runners, whereas private repos such as `ChromSmith` consume paid minutes/caps. Equivalent cost uses GitHub's standard rate of `$0.006/min` Linux `1x`, `$0.012/min` Windows `2x`, `$0.062/min` macOS `10x`.)*

## Side-by-Side Platform Comparison

| Dimension | Stock GitHub Actions | **Blacksmith.sh (Recommended)** | Depot.dev |
| :--- | :--- | :--- | :--- |
| **Monthly Base Fee** | `$0` (free for public; paid cap on private) | **`$0/mo`** (pay-as-you-go) | `$20/mo` (Dev) – `$200/mo` (Startup) |
| **Free / OSS Allowance** | Free public (4-vCPU Linux, 3-vCPU macOS) | **3,000 free min/mo** + dedicated **Blacksmith Open Source Program** | 7-day trial; no standalone OSS program |
| **Linux x64 Rate** | `$0.006/min` (2 vCPU) | **`$0.004/min` (2 vCPU)**, `$0.016/min` (8 vCPU bare-metal) | `$0.006/min` (after plan allowance) |
| **CPU Hardware** | Shared cloud VMs (older Xeon) | **Bare-metal gaming-class high-IPC CPUs** (ideal for `rustc` & C++ RDKit builds) | Single-tenant AWS EC2 + RAM-disks |
| **macOS Runners** | `macos-15` (3-4 vCPU) / slow `macos-15-intel` | **`blacksmith-12vcpu-macos-26`** (Apple Silicon M4, 3-4x faster) | Apple Silicon EC2 with RAM-disk |
| **Cargo / Artifact Cache** | Remote Azure Blob (`96s–113s` save/restore on BondSmith) | **Co-located NVMe datacenter cache** (`4–8x` faster `Swatinem/rust-cache`) | Persistent EBS/NVMe + best-in-class Docker BuildKit layer cache |
| **Migration Effort** | — | **1-line `runs-on:` swap** (opt-in via `vars.USE_BLACKSMITH`) | 1-line `runs-on:` swap + `depot/build-push-action` for Docker |

## Why Blacksmith Fits OSI Best (and Where Depot Fits Later)
1. **Rust & C++ compile latency is single-core IPC + linker/cache I/O bound:** Blacksmith's bare-metal high-clock CPUs + co-located NVMe cache cut Rust test & release builds **2.5×–3.5× on top of workflow parallelization**, and **12-vCPU M4 macOS runners** cut macOS release installers to **~3 minutes**.
2. **Zero fixed burn:** No `$20–$200/mo` subscription; **3,000 free min/mo** covers `ChromSmith` (private) immediately, and **Blacksmith's Open Source Program** covers public MIT repos (`BondSmith`, `SigCurve`, `FigSmith`, `Pixelogy`, `FlowCyto`, `pStash`).
3. **Where Depot makes sense later:** Only when we ship Docker-heavy server images for Tier 2 **SynthLoom** (BuildKit layer caching).

## Enabling Blacksmith in 60 Seconds
1. Install the [Blacksmith GitHub App](https://www.blacksmith.sh/) on `jameshyojaelee/BondSmith` (and apply for the Open Source Program for public MIT repos).
2. In GitHub repo **Settings → Secrets and variables → Actions → Variables**, set:
   ```text
   USE_BLACKSMITH = true
   ```
3. Every workflow with the `vars.USE_BLACKSMITH == 'true'` runner selector automatically switches to Blacksmith bare-metal runners (`blacksmith-8vcpu-ubuntu-2404`, `blacksmith-16vcpu-ubuntu-2404`, `blacksmith-12vcpu-macos-26`); unsetting the variable falls back to stock GitHub Actions with zero workflow edits.
