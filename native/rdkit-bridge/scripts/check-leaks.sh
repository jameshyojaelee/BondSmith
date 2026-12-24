#!/usr/bin/env bash
# Verifies that libchem_rdkit is self-contained with zero leaked runtime dependencies:
#   * links only OS / C++-runtime libraries (no Boost, zlib, Homebrew, RDKit .so/.dylib/.dll)
#   * exports only chem_bridge_* symbols
#   * contains no boost::iostreams / zlib code
#   * macOS: minos <= BONDSMITH_MAX_MINOS (default 11.0); Linux: GLIBC symbol versions <= 2.35
# Usage: scripts/check-leaks.sh <path to libchem_rdkit.{dylib,so} | chem_rdkit.dll>
set -euo pipefail

lib="${1:?usage: check-leaks.sh <library>}"
[[ -f "$lib" ]] || { echo "error: $lib not found" >&2; exit 2; }
fail=0
bad() { echo "LEAK: $*" >&2; fail=1; }
expected_exports=10

case "$(uname -s)" in
  Darwin)
    echo "== otool -L $lib"
    otool -L "$lib"
    while read -r dep _; do
      case "$dep" in
        @rpath/libchem_rdkit.dylib|/usr/lib/libc++.1.dylib|/usr/lib/libSystem.B.dylib) ;;
        *) bad "unexpected dylib dependency: $dep" ;;
      esac
    done < <(otool -L "$lib" | tail -n +2)
    exports=$(nm -gU "$lib" | awk '{print $3}')
    minos=$(otool -l "$lib" | awk '/LC_BUILD_VERSION/{f=1} f&&/minos/{print $2; exit}')
    echo "== minos $minos  arch $(lipo -archs "$lib")"
    max="${BONDSMITH_MAX_MINOS:-11.0}"
    if [[ "$(printf '%s\n%s\n' "$minos" "$max" | sort -V | tail -1)" != "$max" ]]; then
      bad "minos $minos is newer than $max"
    fi
    syms=$(nm -a "$lib" 2>/dev/null || true)
    ;;
  Linux)
    echo "== readelf NEEDED"
    readelf -d "$lib" | grep NEEDED || true
    while read -r dep; do
      case "$dep" in
        libstdc++.so.6|libm.so.6|libgcc_s.so.1|libc.so.6|ld-linux-x86-64.so.2|ld-linux-aarch64.so.1|libpthread.so.0|libdl.so.2) ;;
        *) bad "unexpected shared-library dependency: $dep" ;;
      esac
    done < <(readelf -d "$lib" | sed -n 's/.*Shared library: \[\(.*\)\]/\1/p')
    echo "== ldd"; ldd "$lib" || true
    exports=$(nm -D --defined-only "$lib" | awk '{print $3}' | sed 's/@.*//' | grep -v '^CHEM_BRIDGE_1$' || true)
    maxglibc=$(objdump -T "$lib" | grep -o 'GLIBC_[0-9.]*' | sed 's/GLIBC_//' | sort -V | tail -1)
    echo "== highest GLIBC symbol version: ${maxglibc:-none}"
    if [[ -n "$maxglibc" && "$(printf '%s\n%s\n' "$maxglibc" 2.35 | sort -V | tail -1)" != "2.35" ]]; then
      bad "requires GLIBC_$maxglibc (> 2.35)"
    fi
    syms=$(nm -a "$lib" 2>/dev/null; nm -D "$lib" 2>/dev/null) || true
    ;;
  MINGW*|MSYS*|CYGWIN*)
    command -v dumpbin >/dev/null || { echo "error: dumpbin not on PATH (run inside the MSVC dev env)" >&2; exit 2; }
    echo "== dumpbin /dependents"
    dumpbin -nologo -dependents "$lib"
    while read -r dep; do
      d=$(echo "$dep" | tr '[:upper:]' '[:lower:]')
      case "$d" in
        kernel32.dll|vcruntime140.dll|vcruntime140_1.dll|msvcp140.dll|msvcp140_1.dll|msvcp140_2.dll|api-ms-win-crt-*.dll|advapi32.dll|user32.dll|ws2_32.dll|bcrypt.dll|ole32.dll|shell32.dll) ;;
        *) bad "unexpected DLL dependency: $dep" ;;
      esac
    done < <(dumpbin -nologo -dependents "$lib" | grep -i '\.dll' | grep -vi "dump of file" | awk '{print $1}')
    exports=$(dumpbin -nologo -exports "$lib" | awk '/ordinal +hint/{f=1;next} f&&NF>=4{print $4} f&&/Summary/{exit}')
    syms=$(dumpbin -nologo -exports "$lib")
    ;;
  *) echo "unsupported host $(uname -s)" >&2; exit 2 ;;
esac

echo "== exported symbols"
echo "$exports"
n=$(echo "$exports" | grep -c . || true)
nonbridge=$(echo "$exports" | grep -v '^_\{0,1\}chem_bridge_' | grep . || true)
[[ -z "$nonbridge" ]] || bad "non-chem_bridge exports: $(echo "$nonbridge" | head -5 | tr '\n' ' ')"
[[ "$n" -eq "$expected_exports" ]] || bad "expected $expected_exports exports, found $n"

if echo "$syms" | grep -qiE 'iostreams|gzip_decompressor|inflateInit|deflateInit'; then
  bad "boost::iostreams / zlib code present in the binary"
fi

size=$(wc -c < "$lib" | tr -d ' ')
echo "== size $size bytes ($(awk -v s="$size" 'BEGIN{printf "%.2f", s/1048576}') MiB)"
if [[ $fail -ne 0 ]]; then
  echo "check-leaks: FAILED" >&2
  exit 1
fi
echo "check-leaks: OK (self-contained, ${n} chem_bridge_* exports)"
