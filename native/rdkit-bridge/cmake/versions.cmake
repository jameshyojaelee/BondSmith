# Pinned third-party sources for libchem_rdkit.
#
# Every artifact is verified by SHA-256 before use. Bumping any pin here changes
# the CI cache key in .github/workflows/build-rdkit-bridge.yml (it hashes this file).
#
# Licenses (all permissive, compatible with the MIT BondSmith core):
#   RDKit          BSD-3-Clause
#   coordgenlibs   BSD-3-Clause (Schrodinger)
#   maeparser      BSD-3-Clause (Schrodinger; compiled WITHOUT boost::iostreams/zlib)
#   InChI 1.07.3   MIT (IUPAC/InChI Trust)
#   Boost headers  BSL-1.0 (header-only; no compiled Boost library is ever built or linked)

set(BONDSMITH_RDKIT_TAG     "Release_2026_03_6")
set(BONDSMITH_RDKIT_VERSION "2026.03.6")
set(BONDSMITH_RDKIT_URL     "https://github.com/rdkit/rdkit/archive/refs/tags/${BONDSMITH_RDKIT_TAG}.tar.gz")
set(BONDSMITH_RDKIT_SHA256  "d4d20b3b140237084694518aab34fdba6929d44bd7f720bce69329516abef663")

# coordgenlibs / maeparser / InChI: exactly the versions RDKit 2026.03.6 pins
# (External/CoordGen/CMakeLists.txt and Code/cmake/Modules/FindInchi.cmake);
# RDKit's own MD5 pins were re-verified against these SHA-256 values.
set(BONDSMITH_COORDGEN_VERSION "3.0.2")
set(BONDSMITH_COORDGEN_URL     "https://github.com/schrodinger/coordgenlibs/archive/v${BONDSMITH_COORDGEN_VERSION}.tar.gz")
set(BONDSMITH_COORDGEN_SHA256  "f67697434f7fec03bca150a6d84ea0e8409f6ec49d5aab43badc5833098ff4e3")

set(BONDSMITH_MAEPARSER_VERSION "1.3.3")
set(BONDSMITH_MAEPARSER_URL     "https://github.com/schrodinger/maeparser/archive/v${BONDSMITH_MAEPARSER_VERSION}.tar.gz")
set(BONDSMITH_MAEPARSER_SHA256  "78e7571a779ea4952e752ecef57c62fb26463947e29ef7f4b31b11988d88ca07")

set(BONDSMITH_INCHI_VERSION "1.07.3")
set(BONDSMITH_INCHI_URL     "https://github.com/IUPAC-InChI/InChI/releases/download/v${BONDSMITH_INCHI_VERSION}/INCHI-1-SRC.zip")
set(BONDSMITH_INCHI_SHA256  "b42d828b5d645bd60bc43df7e0516215808d92e5a46c28e12b1f4f75dfaae333")

# RDKit 2026.03 requires Boost >= 1.81 via find_package(Boost CONFIG). We stage the
# headers only and synthesize a header-only BoostConfig.cmake (cmake/stage_boost_headers.cmake).
set(BONDSMITH_BOOST_VERSION "1.87.0")
set(BONDSMITH_BOOST_URL     "https://github.com/boostorg/boost/releases/download/boost-${BONDSMITH_BOOST_VERSION}/boost-${BONDSMITH_BOOST_VERSION}-b2-nodocs.tar.gz")
set(BONDSMITH_BOOST_SHA256  "d6c69e4459eb5d6ec208250291221e7ff4a2affde9af6e49c9303b89c687461f")

# C ABI version exported by chem_bridge_abi_version(); must match
# crates/chem-rdkit-bridge/src/ffi.rs::EXPECTED_ABI_VERSION.
set(BONDSMITH_CHEM_BRIDGE_ABI 1)
