#!/usr/bin/env bash
set -euo pipefail

# Rust build-artifact hygiene helper for BondSmith (root workspace + desktop + wasm + mobile plugin).
# Keeps combined Rust target/ disk usage lean (< 5 GB budget) to prevent local SSD ENOSPC.
#
# Usage:
#   scripts/clean-target.sh            # Prune incremental caches across all target/ dirs
#   scripts/clean-target.sh --check    # Report sizes and fail if total > --max-mb (default 5120)
#   scripts/clean-target.sh --all      # Full `cargo clean` across all 4 manifests
#   scripts/clean-target.sh --max-mb N # Override budget threshold in MiB (default: 5120)

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
TARGETS=(
  "${REPO_ROOT}/target"
  "${REPO_ROOT}/apps/desktop/src-tauri/target"
  "${REPO_ROOT}/crates/bondsmith-wasm/target"
  "${REPO_ROOT}/crates/tauri-plugin-bondsmith/target"
)
MANIFESTS=(
  "${REPO_ROOT}/Cargo.toml"
  "${REPO_ROOT}/apps/desktop/src-tauri/Cargo.toml"
  "${REPO_ROOT}/crates/bondsmith-wasm/Cargo.toml"
  "${REPO_ROOT}/crates/tauri-plugin-bondsmith/Cargo.toml"
)

MODE="prune"
MAX_MB=5120

while [[ $# -gt 0 ]]; do
  case "$1" in
    --check) MODE="check"; shift ;;
    --all) MODE="all"; shift ;;
    --prune|--stale) MODE="prune"; shift ;;
    --max-mb)
      if [[ $# -lt 2 ]]; then
        echo "Error: --max-mb requires an integer argument" >&2
        exit 2
      fi
      MAX_MB="$2"
      shift 2
      ;;
    -h|--help) sed -n '3,12p' "$0"; exit 0 ;;
    *) echo "Unknown option: $1" >&2; exit 2 ;;
  esac
done

dir_kb() {
  if [[ -d "$1" ]]; then du -sk "$1" | awk '{print $1}'; else echo 0; fi
}

report_sizes() {
  local label="$1" total_kb=0 kb mb
  for t in "${TARGETS[@]}"; do
    kb="$(dir_kb "$t")"
    total_kb=$((total_kb + kb))
  done
  mb=$((total_kb / 1024))
  printf '[%s] combined Rust target/=%d MiB (budget=%d MiB)\n' "$label" "$mb" "$MAX_MB"
  LAST_TOTAL_MB="$mb"
}

LAST_TOTAL_MB=0
case "$MODE" in
  check)
    report_sizes "check"
    if (( LAST_TOTAL_MB > MAX_MB )); then
      echo "Combined Rust target/ usage (${LAST_TOTAL_MB} MiB) exceeds budget (${MAX_MB} MiB). Run 'bash scripts/clean-target.sh' or '--all'." >&2
      exit 1
    fi
    ;;
  prune)
    report_sizes "before"
    for t in "${TARGETS[@]}"; do
      if [[ -d "$t" ]]; then
        find "$t" -maxdepth 3 -type d -name incremental -exec rm -rf {} + 2>/dev/null || true
      fi
    done
    report_sizes "after"
    ;;
  all)
    report_sizes "before"
    for m in "${MANIFESTS[@]}"; do
      if [[ -f "$m" ]]; then
        cargo clean --manifest-path "$m"
      fi
    done
    report_sizes "after"
    ;;
esac
