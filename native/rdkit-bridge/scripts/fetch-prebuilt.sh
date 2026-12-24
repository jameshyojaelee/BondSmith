#!/usr/bin/env bash
# Fetches a prebuilt, SHA-256-verified libchem_rdkit for this host from the GitHub release
# produced by .github/workflows/build-rdkit-bridge.yml, into build/dist (the location the
# Rust crate's debug-build fallback searches). Takes a few seconds instead of a ~3-30 min
# RDKit compile.
#   scripts/fetch-prebuilt.sh                 # auto-detect target
#   BONDSMITH_REPO=owner/repo scripts/fetch-prebuilt.sh darwin-arm64
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
repo="${BONDSMITH_REPO:-jameshyojaelee/BondSmith}"

target="${1:-}"
if [[ -z "$target" ]]; then
  case "$(uname -s)-$(uname -m)" in
    Darwin-arm64) target=darwin-arm64 ;;
    Darwin-x86_64) target=darwin-x64 ;;
    Linux-x86_64) target=linux-x64 ;;
    MINGW*-x86_64|MSYS*-x86_64) target=windows-x64 ;;
    *)
      echo "error: no prebuilt libchem_rdkit archive is published for $(uname -s)-$(uname -m)." >&2
      echo "Supported prebuilt targets: darwin-arm64, darwin-x64, linux-x64, windows-x64." >&2
      echo "Build locally from source instead with: native/rdkit-bridge/scripts/build.sh" >&2
      exit 2
      ;;
  esac
fi
case "$target" in
  darwin-arm64|darwin-x64|linux-x64|windows-x64) ;;
  *)
    echo "error: no prebuilt libchem_rdkit archive is published for target '${target}'." >&2
    echo "Supported prebuilt targets: darwin-arm64, darwin-x64, linux-x64, windows-x64." >&2
    echo "Build locally from source instead with: native/rdkit-bridge/scripts/build.sh" >&2
    exit 2
    ;;
esac
version=$(sed -n 's/^set(BONDSMITH_RDKIT_VERSION *"\(.*\)")/\1/p' "$here/cmake/versions.cmake")
abi=$(sed -n 's/^set(BONDSMITH_CHEM_BRIDGE_ABI *\([0-9]*\))/\1/p' "$here/cmake/versions.cmake")
tag="${BONDSMITH_RDKIT_BRIDGE_TAG:-rdkit-bridge-v0.2.0}"
name="libchem_rdkit-${version}-abi${abi}-${target}.tar.gz"
base="https://github.com/${repo}/releases/download/${tag}"

tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT
curl -fsSL -o "$tmp/$name" "$base/$name"
curl -fsSL -o "$tmp/$name.sha256" "$base/$name.sha256"
expected=$(awk '{print $1}' "$tmp/$name.sha256")
if command -v sha256sum >/dev/null; then actual=$(sha256sum "$tmp/$name" | awk '{print $1}');
else actual=$(shasum -a 256 "$tmp/$name" | awk '{print $1}'); fi
[[ "$expected" == "$actual" ]] || { echo "SHA-256 mismatch for $name: $actual != $expected" >&2; exit 1; }
if command -v gh >/dev/null && gh attestation --help >/dev/null 2>&1; then
  gh attestation verify "$tmp/$name" --repo "$repo" || { echo "provenance attestation check failed" >&2; exit 1; }
fi
rm -rf "$here/build/dist"
mkdir -p "$here/build/dist"
tar -C "$here/build/dist" -xzf "$tmp/$name"
echo "installed $name -> $here/build/dist"
