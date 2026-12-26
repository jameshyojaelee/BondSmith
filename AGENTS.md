# BondSmith Agent & Developer Fast-Tooling Guide

## Fast Code Search (CRITICAL)
- **NEVER run `grep -rn` across the repo root or `apps/`.** Unfiltered `grep -rn` crawls multi-gigabyte `target/` and `node_modules/` directories and can hang for 10+ minutes.
- **ALWAYS use `git grep`** (tracked files only, `<50 ms`) or `rg` when installed:
  ```bash
  git grep -n "pattern" -- crates/ apps/desktop/src/ tests/
  ```

## Fast Rust Builds & Tests
- Dev builds use `[profile.dev] debug = "line-tables-only"` and `[profile.dev.package."*"] opt-level = 2, debug = 0` across all 4 standalone Cargo manifests for fast linking, compact `target/`, and optimized numerical/DSP/ZIP dependencies during tests.
- Target the specific crate you edited before running the full workspace:
  ```bash
  cargo test -p chem-model
  cargo test -p nmr-dsp
  cargo test --workspace --locked
  ```
- Do **not** pass `-- --test-threads=1` globally; `crates/chem-rdkit-bridge/tests/retry_discovery.rs` is already isolated in its own integration test binary.

## Fast Desktop E2E (`tests/e2e/desktop_e2e.mjs`)
- During iteration, pass `--quick` to skip the 208-button reload sweep.
- Full runs parallelize the Phase 7 dead-button sweep across isolated Chrome contexts (`--workers=8` by default, configurable via `--workers=N` or `BONDSMITH_E2E_WORKERS`):
  ```bash
  node tests/e2e/desktop_e2e.mjs --quick
  node tests/e2e/desktop_e2e.mjs --workers=8
  ```
