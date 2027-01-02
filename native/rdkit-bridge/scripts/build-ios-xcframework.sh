#!/usr/bin/env bash
# Build BondSmith's static iOS / iOS Simulator ChemRdkit.xcframework.
#
# Produces two self-contained arm64 static archives (libchem_rdkit.a) and wraps them
# with include/chem_bridge.h into:
#   native/rdkit-bridge/build-ios/ChemRdkit.xcframework
# along with third-party license notices and BUILDINFO.json.
#
# Usage:
#   scripts/build-ios-xcframework.sh              # full build (OS64 + SIMULATORARM64)
#   scripts/build-ios-xcframework.sh --dry-run    # validate tools, SDKs, commands, and CMake
#   scripts/build-ios-xcframework.sh --check      # strict preflight (requires Xcode iOS SDKs)
#
# Environment overrides:
#   BUILD_ROOT             Output root (default: native/rdkit-bridge/build-ios)
#   IOS_DEPLOYMENT_TARGET  Minimum iOS version (default: 16.0)
#   CMAKE_BUILD_TYPE       CMake build type (default: Release)
#   BONDSMITH_DEPS_CACHE   Shared tarball cache (default: native/rdkit-bridge/.deps-cache)
set -euo pipefail

here="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
build_root="${BUILD_ROOT:-$here/build-ios}"
ios_deployment_target="${IOS_DEPLOYMENT_TARGET:-16.0}"
build_type="${CMAKE_BUILD_TYPE:-Release}"
deps_cache="${BONDSMITH_DEPS_CACHE:-$here/.deps-cache}"

mode="build"
extra_cmake_args=()

usage() {
  cat <<EOF
Usage: $(basename "$0") [--dry-run | --check] [-- <extra cmake args>]

Options:
  --dry-run   Validate host tools, inspect Xcode iOS SDK availability, print the exact
              CMake/libtool/xcodebuild plan, and run a non-destructive CMake configure check.
  --check     Strict preflight: require full Xcode iOS SDKs and run CMake configure for both
              iOS slices in a temporary directory without compiling RDKit.
  -h, --help  Show this help message.
EOF
}

while [[ $# -gt 0 ]]; do
  case "$1" in
    --dry-run)
      mode="dry-run"
      shift
      ;;
    --check)
      mode="check"
      shift
      ;;
    -h|--help)
      usage
      exit 0
      ;;
    --)
      shift
      extra_cmake_args+=("$@")
      break
      ;;
    *)
      extra_cmake_args+=("$1")
      shift
      ;;
  esac
done

if [[ "$(uname -s)" != "Darwin" ]]; then
  echo "error: iOS XCFramework builds require macOS with Xcode" >&2
  exit 2
fi

for tool in cmake ninja xcrun lipo nm; do
  if ! command -v "$tool" >/dev/null 2>&1; then
    echo "error: required tool '$tool' not found on PATH" >&2
    exit 2
  fi
done

libtool_bin="$(xcrun -f libtool 2>/dev/null || true)"
if [[ -z "$libtool_bin" ]]; then
  echo "error: Apple libtool not found via 'xcrun -f libtool'" >&2
  exit 2
fi

expected_symbols=(
  _chem_bridge_abi_version
  _chem_bridge_rdkit_version
  _chem_bridge_build_info_json
  _chem_bridge_free_string
  _chem_bridge_free_buffer
  _chem_bridge_from_smiles_json
  _chem_bridge_clean_2d_molblock
  _chem_bridge_mol_properties_from_molblock
  _chem_bridge_smiles_coords_f32
  _chem_bridge_embed_conformers_json
)

required_archive_names=(
  libchem_rdkit_facade.a
  libRDKitRDInchiLib.a
  libRDKitInchi.a
  libRDKitCIPLabeler.a
  libRDKitDescriptors.a
  libRDKitDistGeomHelpers.a
  libRDKitDistGeometry.a
  libRDKitForceFieldHelpers.a
  libRDKitForceField.a
  libRDKitOptimizer.a
  libRDKitMolAlign.a
  libRDKitAlignment.a
  libRDKitMolTransforms.a
  libRDKitEigenSolvers.a
  libRDKitSubstructMatch.a
  libRDKitFileParsers.a
  libRDKitDepictor.a
  libRDKitcoordgen.a
  libRDKitmaeparser.a
  libRDKitSmilesParse.a
  libRDKitGraphMol.a
  libRDKitRDGeneral.a
)

os64_build="$build_root/os64"
sim_build="$build_root/sim-arm64"
xcframework_out="$build_root/ChemRdkit.xcframework"

os64_sdk="$(xcrun --sdk iphoneos --show-sdk-path 2>/dev/null || true)"
sim_sdk="$(xcrun --sdk iphonesimulator --show-sdk-path 2>/dev/null || true)"
xcode_dev_dir="$(xcode-select -p 2>/dev/null || echo "<unknown>")"
xcodebuild_ok=0
if command -v xcodebuild >/dev/null 2>&1 && xcodebuild -version >/dev/null 2>&1; then
  xcodebuild_ok=1
fi

sdks_ready=1
if [[ -z "$os64_sdk" || -z "$sim_sdk" || "$xcodebuild_ok" -ne 1 ]]; then
  sdks_ready=0
fi

cmake_slice_args() {
  local build_dir="$1"
  local sdk_path="$2"
  local args=(
    -S "$here"
    -B "$build_dir"
    -G Ninja
    "-DCMAKE_BUILD_TYPE=$build_type"
    -DBONDSMITH_BUILD_STATIC_IOS=ON
    -DCMAKE_SYSTEM_NAME=iOS
    "-DCMAKE_OSX_SYSROOT=$sdk_path"
    -DCMAKE_OSX_ARCHITECTURES=arm64
    "-DCMAKE_OSX_DEPLOYMENT_TARGET=$ios_deployment_target"
    -DCMAKE_TRY_COMPILE_TARGET_TYPE=STATIC_LIBRARY
    -DCMAKE_FIND_ROOT_PATH_MODE_PROGRAM=NEVER
    "-DBONDSMITH_DEPS_CACHE=$deps_cache"
  )
  if [[ ${#extra_cmake_args[@]} -gt 0 ]]; then
    args+=("${extra_cmake_args[@]}")
  fi
  printf '%s\0' "${args[@]}"
}

print_cmd() {
  printf '  '
  printf '%q ' "$@"
  printf '\n'
}

verify_slice() {
  local slice_label="$1"
  local slice_build="$2"
  local dist_dir="$slice_build/dist"
  local manifest="$dist_dir/lib/static_archives.txt"
  local combined_lib="$dist_dir/lib/libchem_rdkit.a"

  echo "== [$slice_label] verifying static archive manifest & combined libchem_rdkit.a"
  if [[ ! -f "$manifest" ]]; then
    echo "error: [$slice_label] missing manifest $manifest" >&2
    exit 1
  fi

  local archives=()
  while IFS= read -r line; do
    [[ -n "$line" ]] || continue
    if [[ ! -f "$line" ]]; then
      echo "error: [$slice_label] archive listed in manifest does not exist: $line" >&2
      exit 1
    fi
    archives+=("$line")
  done < "$manifest"

  if [[ ${#archives[@]} -eq 0 ]]; then
    echo "error: [$slice_label] static_archives.txt is empty" >&2
    exit 1
  fi

  local req found a
  for req in "${required_archive_names[@]}"; do
    found=0
    for a in "${archives[@]}"; do
      if [[ "$(basename "$a")" == "$req" ]]; then
        found=1
        break
      fi
    done
    if [[ "$found" -ne 1 ]]; then
      echo "error: [$slice_label] required archive '$req' missing from $manifest" >&2
      exit 1
    fi
  done

  # Ensure the installed combined archive is freshly built via Apple libtool -static.
  local needs_combine=0
  if [[ ! -f "$combined_lib" ]]; then
    needs_combine=1
  else
    for a in "${archives[@]}"; do
      if [[ "$a" -nt "$combined_lib" ]]; then
        needs_combine=1
        break
      fi
    done
  fi
  if [[ "$needs_combine" -eq 1 ]]; then
    echo "== [$slice_label] combining ${#archives[@]} archives via xcrun libtool -static"
    xcrun libtool -static -no_warning_for_no_symbols -o "$combined_lib" "${archives[@]}"
  fi

  local lipo_out
  lipo_out="$(lipo -info "$combined_lib")"
  echo "== [$slice_label] $lipo_out"
  if [[ "$(lipo -archs "$combined_lib")" != "arm64" ]]; then
    echo "error: [$slice_label] expected single architecture 'arm64', got '$(lipo -archs "$combined_lib")'" >&2
    exit 1
  fi

  local defined_syms
  defined_syms="$(nm -gU "$combined_lib" | awk 'NF == 3 && $2 == "T" { print $3 }')"
  local sym missing=0
  for sym in "${expected_symbols[@]}"; do
    if ! grep -Fqx -- "$sym" <<< "$defined_syms"; then
      echo "error: [$slice_label] missing exported C ABI symbol: $sym" >&2
      missing=1
    fi
  done
  if [[ "$missing" -ne 0 ]]; then
    exit 1
  fi

  local all_syms
  all_syms="$(nm -a "$combined_lib" 2>/dev/null || true)"
  if grep -qiE 'iostreams|gzip_decompressor|inflateInit|deflateInit' <<< "$all_syms"; then
    echo "error: [$slice_label] forbidden boost::iostreams or zlib symbol detected in $combined_lib" >&2
    exit 1
  fi

  local size_bytes
  size_bytes="$(wc -c < "$combined_lib" | tr -d ' ')"
  echo "== [$slice_label] OK: ${#archives[@]} archives merged, ${#expected_symbols[@]}/${#expected_symbols[@]} chem_bridge_* symbols exported, ${size_bytes} bytes"
}

if [[ "$mode" == "dry-run" || "$mode" == "check" ]]; then
  echo "== BondSmith iOS XCFramework preflight ($mode)"
  echo "  source_dir:            $here"
  echo "  build_root:            $build_root"
  echo "  deps_cache:            $deps_cache"
  echo "  ios_deployment_target: $ios_deployment_target"
  echo "  cmake_build_type:      $build_type"
  echo "  cmake:                 $(cmake --version | head -n 1)"
  echo "  ninja:                 $(ninja --version)"
  echo "  libtool:               $libtool_bin"
  echo "  xcode-select:          $xcode_dev_dir"
  echo "  iphoneos SDK:          ${os64_sdk:-<not found>}"
  echo "  iphonesimulator SDK:   ${sim_sdk:-<not found>}"
  if [[ "$xcodebuild_ok" -eq 1 ]]; then
    echo "  xcodebuild:            $(xcodebuild -version | tr '\n' ' ')"
  else
    echo "  xcodebuild:            <unavailable (requires full Xcode.app)>"
  fi

  os64_display_sdk="${os64_sdk:-<iphoneos-sdk>}"
  sim_display_sdk="${sim_sdk:-<iphonesimulator-sdk>}"

  os64_args=()
  while IFS= read -r -d '' arg; do os64_args+=("$arg"); done < <(cmake_slice_args "$os64_build" "$os64_display_sdk")
  sim_args=()
  while IFS= read -r -d '' arg; do sim_args+=("$arg"); done < <(cmake_slice_args "$sim_build" "$sim_display_sdk")

  echo ""
  echo "== Planned Slice 1 (OS64 / ios-arm64):"
  print_cmd cmake "${os64_args[@]}"
  print_cmd cmake --build "$os64_build"
  echo ""
  echo "== Planned Slice 2 (SIMULATORARM64 / ios-arm64-simulator):"
  print_cmd cmake "${sim_args[@]}"
  print_cmd cmake --build "$sim_build"
  echo ""
  echo "== Planned XCFramework assembly:"
  print_cmd xcodebuild -create-xcframework \
    -library "$os64_build/dist/lib/libchem_rdkit.a" \
    -headers "$os64_build/dist/include" \
    -library "$sim_build/dist/lib/libchem_rdkit.a" \
    -headers "$sim_build/dist/include" \
    -output "$xcframework_out"

  tmp_dir="$(mktemp -d "${TMPDIR:-/tmp}/bondsmith-ios-check.XXXXXX")"
  trap 'rm -rf "$tmp_dir"' EXIT

  if [[ "$sdks_ready" -eq 1 ]]; then
    echo ""
    echo "== Validating CMake configure for both iOS slices (temp dir, no compile)..."
    tmp_os64_args=()
    while IFS= read -r -d '' arg; do tmp_os64_args+=("$arg"); done < <(cmake_slice_args "$tmp_dir/os64" "$os64_sdk")
    tmp_sim_args=()
    while IFS= read -r -d '' arg; do tmp_sim_args+=("$arg"); done < <(cmake_slice_args "$tmp_dir/sim-arm64" "$sim_sdk")
    cmake "${tmp_os64_args[@]}"
    cmake "${tmp_sim_args[@]}"
    echo "== iOS CMake configure check: OK (OS64 + SIMULATORARM64)"
    exit 0
  fi

  echo ""
  echo "warning: full Xcode with iOS SDKs is not active (xcode-select -p = $xcode_dev_dir)." >&2
  echo "         Install Xcode and run: sudo xcode-select -s /Applications/Xcode.app/Contents/Developer" >&2

  if [[ "$mode" == "check" ]]; then
    echo "error: --check requires active Xcode iphoneos + iphonesimulator SDKs and xcodebuild" >&2
    exit 1
  fi

  echo "== Validating CMakeLists.txt superbuild syntax via host dry-configure (desktop mode, temp dir)..."
  cmake -S "$here" -B "$tmp_dir/host-syntax-check" -G Ninja \
    "-DCMAKE_BUILD_TYPE=$build_type" \
    -DBONDSMITH_BUILD_STATIC_IOS=OFF \
    "-DBONDSMITH_DEPS_CACHE=$deps_cache"
  echo "== Dry-run complete (CMakeLists.txt valid; iOS slice configure skipped until Xcode SDKs are installed)."
  exit 0
fi

if [[ "$sdks_ready" -ne 1 ]]; then
  echo "error: full Xcode with iphoneos + iphonesimulator SDKs and xcodebuild is required." >&2
  echo "       Active developer dir: $xcode_dev_dir" >&2
  echo "       Run: sudo xcode-select -s /Applications/Xcode.app/Contents/Developer" >&2
  exit 2
fi

start_ts="$(date +%s)"

echo "== Building Slice 1 (OS64 / ios-arm64) using $os64_sdk"
os64_args=()
while IFS= read -r -d '' arg; do os64_args+=("$arg"); done < <(cmake_slice_args "$os64_build" "$os64_sdk")
cmake "${os64_args[@]}"
cmake --build "$os64_build"
verify_slice "OS64" "$os64_build"

echo ""
echo "== Building Slice 2 (SIMULATORARM64 / ios-arm64-simulator) using $sim_sdk"
sim_args=()
while IFS= read -r -d '' arg; do sim_args+=("$arg"); done < <(cmake_slice_args "$sim_build" "$sim_sdk")
cmake "${sim_args[@]}"
cmake --build "$sim_build"
verify_slice "SIMULATORARM64" "$sim_build"

echo ""
echo "== Creating $xcframework_out"
rm -rf "$xcframework_out"
xcodebuild -create-xcframework \
  -library "$os64_build/dist/lib/libchem_rdkit.a" \
  -headers "$os64_build/dist/include" \
  -library "$sim_build/dist/lib/libchem_rdkit.a" \
  -headers "$sim_build/dist/include" \
  -output "$xcframework_out"

if [[ ! -f "$xcframework_out/Info.plist" ]]; then
  echo "error: expected $xcframework_out/Info.plist after xcodebuild -create-xcframework" >&2
  exit 1
fi

echo "== Copying third-party license notices and BUILDINFO.json alongside XCFramework"
rm -rf "$build_root/licenses"
cp -R "$os64_build/dist/share/licenses" "$build_root/licenses"
cp "$os64_build/dist/BUILDINFO.json" "$build_root/BUILDINFO.json"
cp "$os64_build/dist/BUILDINFO.json" "$build_root/BUILDINFO.os64.json"
cp "$sim_build/dist/BUILDINFO.json" "$build_root/BUILDINFO.sim-arm64.json"

elapsed="$(( $(date +%s) - start_ts ))"
echo "== Built $xcframework_out in ${elapsed}s"
echo "   Licenses:  $build_root/licenses"
echo "   BuildInfo: $build_root/BUILDINFO.json"
