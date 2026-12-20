#!/usr/bin/env bash
# Local build of libchem_rdkit (macOS / Linux; Windows uses the same cmake commands from
# an MSVC developer shell, see README.md).
#   scripts/build.sh                    # Release build into native/rdkit-bridge/build
#   BUILD_DIR=/tmp/x scripts/build.sh   # out-of-tree
#   scripts/build.sh -DCMAKE_OSX_ARCHITECTURES=x86_64   # extra cmake args
set -euo pipefail

here="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
build_dir="${BUILD_DIR:-$here/build}"

for tool in cmake ninja; do
  if ! command -v "$tool" >/dev/null; then
    if [[ "$(uname -s)" == Darwin ]] && command -v brew >/dev/null; then
      echo "installing $tool via Homebrew"; brew install "$tool"
    else
      echo "error: $tool not found" >&2; exit 2
    fi
  fi
done

start=$(date +%s)
cmake -S "$here" -B "$build_dir" -G Ninja -DCMAKE_BUILD_TYPE=Release "$@"
cmake --build "$build_dir"
ctest --test-dir "$build_dir/bridge" --output-on-failure

case "$(uname -s)" in
  Darwin) lib="$build_dir/dist/lib/libchem_rdkit.dylib" ;;
  Linux)  lib="$build_dir/dist/lib/libchem_rdkit.so" ;;
  *)      lib="$build_dir/dist/lib/chem_rdkit.dll" ;;
esac
"$here/scripts/check-leaks.sh" "$lib"
echo "built $lib in $(( $(date +%s) - start )) s"
echo "use it from Rust with:  BONDSMITH_RDKIT_LIB=$lib cargo test -p chem-rdkit-bridge"
