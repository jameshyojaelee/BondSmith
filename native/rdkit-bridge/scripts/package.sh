#!/usr/bin/env bash
# Packages build/dist into a checksummed tarball:
#   libchem_rdkit-<rdkit version>-abi<N>-<target>.tar.gz  (+ .sha256)
# Usage: scripts/package.sh <target: darwin-arm64|darwin-x64|windows-x64|linux-x64|linux-arm64> [dist dir] [out dir]
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
target="${1:?usage: package.sh <target> [dist dir] [out dir]}"
dist="${2:-$here/build/dist}"
out="${3:-$here/build/packages}"

version=$(sed -n 's/^set(BONDSMITH_RDKIT_VERSION *"\(.*\)")/\1/p' "$here/cmake/versions.cmake")
abi=$(sed -n 's/^set(BONDSMITH_CHEM_BRIDGE_ABI *\([0-9]*\))/\1/p' "$here/cmake/versions.cmake")
[[ -n "$version" && -n "$abi" ]] || { echo "cannot read versions.cmake" >&2; exit 2; }
[[ -f "$dist/BUILDINFO.json" ]] || { echo "no $dist/BUILDINFO.json (build first)" >&2; exit 2; }

name="libchem_rdkit-${version}-abi${abi}-${target}"
mkdir -p "$out"
dist_abs="$(cd "$dist" && pwd)"
out_abs="$(cd "$out" && pwd)"
# Run tar from $out_abs with a relative archive filename so GNU tar under MSYS2/Git Bash
# never misinterprets Windows drive letters (`D:\...`) as remote `host:path` specs.
(cd "$out_abs" && tar -C "$dist_abs" -czf "$name.tar.gz" .)
if command -v sha256sum >/dev/null; then
  (cd "$out_abs" && sha256sum "$name.tar.gz" > "$name.tar.gz.sha256")
else
  (cd "$out_abs" && shasum -a 256 "$name.tar.gz" > "$name.tar.gz.sha256")
fi
cat "$out_abs/$name.tar.gz.sha256"
echo "$out_abs/$name.tar.gz"
