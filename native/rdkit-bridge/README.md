# `native/rdkit-bridge` — single self-contained `libchem_rdkit`

One shared library per target, exporting only a pure C ABI (`include/chem_bridge.h`):

| Target | File | Built on |
| --- | --- | --- |
| `darwin-arm64` | `libchem_rdkit.dylib` (minos 11.0) | `macos-15` |
| `darwin-x64` | `libchem_rdkit.dylib` (minos 11.0) | `macos-15-intel` |
| `windows-x64` | `chem_rdkit.dll` (MSVC `/MD`) | `windows-2022` |
| `linux-x64` | `libchem_rdkit.so` (glibc ≤ 2.35) | `ubuntu-22.04` |

It contains static RDKit + Schrödinger CoordGen/maeparser + IUPAC InChI + our façade
(`src/chem_bridge.cpp`). The Rust side (`crates/chem-rdkit-bridge`) loads it lazily with
`libloading`, so nothing here is linked into Rust at build time.

## Pinned components (`cmake/versions.cmake`, all SHA-256 verified)

| Component | Version | License | SHA-256 of source archive |
| --- | --- | --- | --- |
| RDKit | `Release_2026_03_6` (2026.03.6) | BSD-3-Clause | `d4d20b3b140237084694518aab34fdba6929d44bd7f720bce69329516abef663` |
| coordgenlibs | 3.0.2 | BSD-3-Clause | `f67697434f7fec03bca150a6d84ea0e8409f6ec49d5aab43badc5833098ff4e3` |
| maeparser | 1.3.3 | BSD-3-Clause | `78e7571a779ea4952e752ecef57c62fb26463947e29ef7f4b31b11988d88ca07` |
| InChI | 1.07.3 | MIT | `b42d828b5d645bd60bc43df7e0516215808d92e5a46c28e12b1f4f75dfaae333` |
| Boost (headers only) | 1.87.0 | BSL-1.0 | `d6c69e4459eb5d6ec208250291221e7ff4a2affde9af6e49c9303b89c687461f` |
| better-enums (header, fetched by RDKit) | 0.11.3 @ `c35576b` | BSD-2-Clause | git commit pin in RDKit |

coordgenlibs, maeparser and InChI are exactly the versions RDKit 2026.03.6 itself pins
(their MD5 pins were re-verified). Newer upstream releases exist (RDKit `Release_2026_09_3`,
InChI 1.07.5); the 2026.03 line was chosen per the Phase-0 brief, and InChI stays on the
version RDKit's wrapper lists source files for.

## Build

```bash
scripts/build.sh            # superbuild + C smoke test + leak check  (~2.5 min on M-series, 12 cores)
scripts/fetch-prebuilt.sh   # or: download a released, checksummed build into build/dist
BONDSMITH_REQUIRE_RDKIT=1 cargo test -p chem-rdkit-bridge
```

Raw commands (Windows: run from an x64 MSVC developer prompt, add `-DCMAKE_C_COMPILER=cl
-DCMAKE_CXX_COMPILER=cl`, and use a short build dir such as `C:/rb` to stay under MAX_PATH):

```bash
cmake -S native/rdkit-bridge -B native/rdkit-bridge/build -G Ninja -DCMAKE_BUILD_TYPE=Release
cmake --build native/rdkit-bridge/build
ctest --test-dir native/rdkit-bridge/build/bridge --output-on-failure
native/rdkit-bridge/scripts/check-leaks.sh native/rdkit-bridge/build/dist/lib/libchem_rdkit.dylib
```

Output: `build/dist/{lib,include,share/licenses,BUILDINFO.json}`. Source tarballs are cached in
`.deps-cache/` (git-ignored).

## Hermetic Build Architecture (RDKit + CoordGen + MSVC `/MD`)

1. **No compiled Boost exists.** `cmake/stage_boost_headers.cmake` installs Boost headers and
   synthesizes a header-only `BoostConfig.cmake`. Any request for a compiled component
   (iostreams, serialization, zlib, …) fails at configure time instead of linking a system copy.
2. **maeparser without iostreams/zlib.** RDKit compiles maeparser's sources itself and never
   defines `MAEPARSER_HAVE_BOOST_IOSTREAMS`; `RDK_USE_BOOST_IOSTREAMS=OFF` keeps it that way.
3. **The 2026.03 zlib fallback is patched out.** With iostreams OFF, RDKit's `FileParsers`
   switches to `find_package(ZLIB)` + `-DRDK_USE_STANDALONE_ZLIB` (used only for compressed
   PNG metadata in `PNGParser.cpp`). That would link the host `libz` on macOS/Linux and fail to
   compile on Windows. `cmake/patch_rdkit.cmake` gates it behind `BONDSMITH_NO_ZLIB`.
4. **Hermetic dependencies.** coordgen/maeparser/InChI are pre-staged where RDKit looks, with
   `*_FORCE_BUILD=ON`, `CMAKE_DISABLE_FIND_PACKAGE_{maeparser,coordgen,Eigen3,ZLIB}` and
   `CMAKE_IGNORE_PREFIX_PATH=/opt/homebrew;/usr/local`.
5. **One CRT.** `CMAKE_MSVC_RUNTIME_LIBRARY=MultiThreadedDLL` for every sub-build,
   `BOOST_ALL_NO_LIB` on every target, `STATIC_COORDGEN`/`STATIC_MAEPARSER` for the façade.
6. **Static-only RDKit everywhere.** `patch_rdkit.cmake` lets Unix hosts build only the static
   archives (RDKit otherwise compiles every library twice there).
7. **Only `chem_bridge_*` is exported** (`symbols/chem_bridge.exp`, `symbols/chem_bridge.map`
   with `--exclude-libs,ALL`, `__declspec(dllexport)` on the façade only).
8. **Gates that fail the build:** `cmake/check_rdkit_cache.cmake` (option values + no
   Boost/zlib library binding in RDKit's cache), the bridge-stage checks (CoordGen + InChI
   present, all RDKit targets `STATIC_LIBRARY`), and `scripts/check-leaks.sh`
   (dependency allowlist, export list, no iostreams/zlib symbols, macOS minos, Linux GLIBC).

### RDKit 2026.03 CMake Option Notes

Two legacy option names no longer exist in RDKit 2026.03 and are retained as harmless
explicit-OFF guards (CMake reports them as unused):

- `RDK_USE_CHEMDRAW_PARSER` → the real switch is **`RDK_BUILD_CHEMDRAW_SUPPORT`**, which
  defaults to **ON** (downloads the proprietary third-party parser). It is set OFF and
  asserted OFF by `check_rdkit_cache.cmake`; `build_info` reports `"chemdraw_support": false`.
- `RDK_USE_BOOST_REGEX` → removed upstream (RDKit uses `std::regex`).

Also disabled because nothing needs them: Python/SWIG/CFFI/MinimalLib/PgSQL, Cairo/FreeType,
SLN, 3D descriptors (Eigen is MPL-2.0), Avalon, FreeSASA, YAeHMOP, xyz2mol, PubChemShape,
MolInterchange, StructChecker, URF, MAE file I/O, C++ tests, `-mpopcnt`.

## C ABI (ABI 1)

| Function | Purpose |
| --- | --- |
| `chem_bridge_abi_version()` / `chem_bridge_rdkit_version()` | ABI revision / static RDKit version string |
| `chem_bridge_build_info_json(&json, &err)` | pinned component versions |
| `chem_bridge_from_smiles_json(smiles, &json, &err)` | SMILES → CoordGen 2D → CIP → wedges → canonical SMILES / InChI / InChIKey |
| `chem_bridge_clean_2d_molblock(mb, &json, &err)` | CoordGen re-layout of a V2000/V3000 molblock; atom order and stereo preserved |
| `chem_bridge_mol_properties_from_molblock(mb, &json, &err)` | identifiers + CIP for a molblock, geometry untouched |
| `chem_bridge_smiles_coords_f32(smiles, &buf, &len, &err)` | coordinates only, flat little-endian `f32` pairs |
| `chem_bridge_free_string` / `chem_bridge_free_buffer` | the only way to release returned memory |

Status codes: `0` OK, `1` invalid argument, `2` parse error, `3` chemistry (sanitization /
valence / kekulization), `4` internal. No C++ exception crosses the boundary. CoordGen and
InChI calls are serialized internally, so every function is safe to call from any thread.
Numbers are written without `printf`, so a host `setlocale()` cannot corrupt the JSON.

Molecule JSON (`from_smiles`, `clean_2d_molblock`, `mol_properties_from_molblock`):

```jsonc
{
  "abi": 1, "layout": "coordgen" | "input",
  "canonical_smiles": "...", "inchi": "InChI=1S/...", "inchikey": "XXXXXXXXXXXXXX-YYYYYYYYFV-P",
  "inchi_return_code": 0, "inchi_message": null,
  "rdkit_formula": "...", "rdkit_avg_mw": 0.0, "rdkit_exact_mw": 0.0,   // cross-checks only
  "net_charge": 0, "num_fragments": 1,
  "stereo": [{"kind": "atom"|"bond", "index": 10, "specified": "specified"|"unspecified"|"unknown", "cip": "S"}],
  "atoms": [{"idx": 0, "symbol": "C", "atomic_num": 6, "isotope": 0, "formal_charge": 0,
             "num_hs": 3, "num_radical_electrons": 0, "aromatic": false,
             "x": -2.773160, "y": -2.531200, "cip": null, "chiral_tag": "none"|"cw"|"ccw"|...}],
  "bonds": [{"idx": 0, "begin": 0, "end": 1, "type": "single"|"double"|"triple"|...,
             "aromatic": false, "wedge": "none"|"wedge"|"hash"|"wavy", "cip": null|"E"|"Z",
             "stereo": "none"|"e"|"z"|"cis"|"trans"|"any"|..., "crossed": false}],
  "molblock_v3000": "..."
}
```

- CIP labels come from RDKit's IUPAC 2013 `CIPLabeler` (`R/S/r/s` on atoms, `E/Z` on bonds).
- Bond `type` is the Kekulé order for drawing; `aromatic` is reported separately.
- A wedge's narrow end is `begin`. CoordGen's bond length unit is 1.0; Y points up.
- `num_hs` counts implicit + explicit-count H, not H atoms that are graph nodes (e.g. `[2H]`).
  Formula and masses are computed in Rust (`crates/chem-rdkit-bridge/src/mass.rs`) from this
  composition, using CIAAW standard atomic weights, AME2020 nuclide masses and the CODATA 2022
  electron mass.
