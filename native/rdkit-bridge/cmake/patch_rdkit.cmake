# Hermetic pre-staging + minimal patch of the pinned RDKit source tree.
#
# Usage (cmake -P, run as ExternalProject PATCH_COMMAND):
#   -DSRC=<rdkit source dir> -DCACHE=<download cache dir> -DVERSIONS=<cmake/versions.cmake>
#
# 1. Downloads coordgenlibs, maeparser and InChI with SHA-256 verification and
#    places them where RDKit looks for vendored copies. This bypasses RDKit's
#    MD5-only downloader AND its find_package(maeparser|coordgen) / find_library(inchi)
#    probes, so a Homebrew/apt copy can never be linked in by accident.
# 2. Appends the same export-macro patch RDKit applies to MaeParserConfig.hpp when it
#    downloads maeparser itself (needed for static MSVC builds).
# 3. Lets non-Windows hosts build ONLY static RDKit archives (RDKit otherwise builds
#    every library twice on Unix: SHARED + <name>_static).

foreach(v SRC CACHE VERSIONS)
  if(NOT DEFINED ${v})
    message(FATAL_ERROR "patch_rdkit.cmake: -D${v}= is required")
  endif()
endforeach()
include("${VERSIONS}")

set(_marker "${SRC}/.bondsmith_patched")
if(EXISTS "${_marker}")
  message(STATUS "RDKit source already patched (${_marker})")
  return()
endif()

file(MAKE_DIRECTORY "${CACHE}")

function(_bs_fetch url sha out)
  if(NOT EXISTS "${out}")
    message(STATUS "Downloading ${url}")
  endif()
  # file(DOWNLOAD) with EXPECTED_HASH skips the transfer when a cached file already matches.
  file(DOWNLOAD "${url}" "${out}" EXPECTED_HASH SHA256=${sha} TLS_VERIFY ON STATUS _st)
  list(GET _st 0 _code)
  if(NOT _code EQUAL 0)
    file(REMOVE "${out}")
    message(FATAL_ERROR "Download failed: ${url} (${_st})")
  endif()
endfunction()

set(_cg_tgz  "${CACHE}/coordgenlibs-${BONDSMITH_COORDGEN_VERSION}.tar.gz")
set(_mae_tgz "${CACHE}/maeparser-${BONDSMITH_MAEPARSER_VERSION}.tar.gz")
set(_inchi_zip "${CACHE}/INCHI-1-SRC-${BONDSMITH_INCHI_VERSION}.zip")
_bs_fetch("${BONDSMITH_COORDGEN_URL}"  "${BONDSMITH_COORDGEN_SHA256}"  "${_cg_tgz}")
_bs_fetch("${BONDSMITH_MAEPARSER_URL}" "${BONDSMITH_MAEPARSER_SHA256}" "${_mae_tgz}")
_bs_fetch("${BONDSMITH_INCHI_URL}"     "${BONDSMITH_INCHI_SHA256}"     "${_inchi_zip}")

set(_tmp "${SRC}/_bondsmith_extract")
file(REMOVE_RECURSE "${_tmp}")
file(MAKE_DIRECTORY "${_tmp}")
foreach(_a "${_cg_tgz}" "${_mae_tgz}" "${_inchi_zip}")
  execute_process(COMMAND "${CMAKE_COMMAND}" -E tar xf "${_a}"
                  WORKING_DIRECTORY "${_tmp}" RESULT_VARIABLE _rc)
  if(NOT _rc EQUAL 0)
    message(FATAL_ERROR "Failed to extract ${_a}")
  endif()
endforeach()

set(_cgdir "${SRC}/External/CoordGen")
file(REMOVE_RECURSE "${_cgdir}/coordgen" "${_cgdir}/maeparser" "${SRC}/External/INCHI-API/src")
file(RENAME "${_tmp}/coordgenlibs-${BONDSMITH_COORDGEN_VERSION}" "${_cgdir}/coordgen")
file(RENAME "${_tmp}/maeparser-${BONDSMITH_MAEPARSER_VERSION}"   "${_cgdir}/maeparser")
file(RENAME "${_tmp}/INCHI-1-SRC"                                 "${SRC}/External/INCHI-API/src")
file(REMOVE_RECURSE "${_tmp}")

foreach(_must
    "${_cgdir}/coordgen/sketcherMinimizer.h"
    "${_cgdir}/maeparser/MaeParser.hpp"
    "${SRC}/External/INCHI-API/src/INCHI_BASE/src/ichican2.c")
  if(NOT EXISTS "${_must}")
    message(FATAL_ERROR "patch_rdkit.cmake: expected file missing after staging: ${_must}")
  endif()
endforeach()

# Verbatim copy of RDKit's patchCoordGenMaeExportHeaders("MAEPARSER", ...)
# (Code/cmake/Modules/RDKitUtils.cmake), which RDKit only runs when it downloads maeparser.
file(APPEND "${_cgdir}/maeparser/MaeParserConfig.hpp"
  "// appended by CMake patchCoordGenMaeExportHeaders\n"
  "#if !defined(RDKIT_DYN_LINK) || defined(SWIG)\n"
  "#ifdef EXPORT_MAEPARSER\n"
  "#undef EXPORT_MAEPARSER\n"
  "#endif\n"
  "#define EXPORT_MAEPARSER\n"
  "#endif\n"
  "#ifndef SWIG\n"
  "#ifdef _MSC_VER\n"
  "#pragma warning(disable:4251)\n"
  "#pragma warning(disable:4275)\n"
  "#endif\n"
  "#endif\n")

# Static-only RDKit on every host (opt-in via -DBONDSMITH_RDK_STATIC_ONLY=ON).
file(READ "${SRC}/CMakeLists.txt" _top)
set(_needle "OR RDK_BUILD_MINIMAL_LIB)\n  set(RDK_BUILD_STATIC_LIBS_ONLY ON)")
string(FIND "${_top}" "${_needle}" _pos)
if(_pos EQUAL -1)
  message(FATAL_ERROR "patch_rdkit.cmake: static-only hook not found in RDKit CMakeLists.txt; "
                      "re-check the patch after bumping BONDSMITH_RDKIT_TAG")
endif()
string(REPLACE "${_needle}"
  "OR RDK_BUILD_MINIMAL_LIB OR BONDSMITH_RDK_STATIC_ONLY)\n  set(RDK_BUILD_STATIC_LIBS_ONLY ON)"
  _top "${_top}")
file(WRITE "${SRC}/CMakeLists.txt" "${_top}")

# RDKit 2026.03: with RDK_USE_BOOST_IOSTREAMS=OFF, FileParsers falls back to
# find_package(ZLIB) + -DRDK_USE_STANDALONE_ZLIB, used ONLY by PNGParser.cpp for
# compressed zTXt molecule metadata. That would link the host libz (and fail outright on
# Windows, which has no zlib). BondSmith writes PNG metadata in Rust, so compile it out.
set(_fp "${SRC}/Code/GraphMol/FileParsers/CMakeLists.txt")
file(READ "${_fp}" _fptxt)
set(_zneedle "if(NOT RDK_USE_BOOST_IOSTREAMS)\n    find_package(ZLIB)")
string(FIND "${_fptxt}" "${_zneedle}" _zpos)
if(_zpos EQUAL -1)
  message(FATAL_ERROR "patch_rdkit.cmake: standalone-zlib hook not found in ${_fp}; "
                      "re-check the patch after bumping BONDSMITH_RDKIT_TAG")
endif()
string(REPLACE "${_zneedle}"
  "if(NOT RDK_USE_BOOST_IOSTREAMS AND NOT BONDSMITH_NO_ZLIB)\n    find_package(ZLIB)"
  _fptxt "${_fptxt}")
string(REPLACE "endif(NOT RDK_USE_BOOST_IOSTREAMS)" "endif()" _fptxt "${_fptxt}")
file(WRITE "${_fp}" "${_fptxt}")

file(WRITE "${_marker}" "patched for BondSmith libchem_rdkit\n")
message(STATUS "RDKit ${BONDSMITH_RDKIT_TAG} staged: coordgen ${BONDSMITH_COORDGEN_VERSION}, "
               "maeparser ${BONDSMITH_MAEPARSER_VERSION}, InChI ${BONDSMITH_INCHI_VERSION}")
