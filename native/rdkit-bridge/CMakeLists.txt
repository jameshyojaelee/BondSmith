# BondSmith libchem_rdkit: ONE self-contained native library per target
#   macOS  libchem_rdkit.dylib   Windows  chem_rdkit.dll   Linux  libchem_rdkit.so
#   iOS / iOS Simulator (BONDSMITH_BUILD_STATIC_IOS=ON)  libchem_rdkit.a
# = pinned static RDKit + Schrodinger CoordGen/maeparser + IUPAC InChI + header-only Boost
#   + our pure extern "C" facade (src/chem_bridge.cpp, include/chem_bridge.h).
#
# This file is a two-stage superbuild:
#   * default (superbuild) stage: ExternalProjects for Boost headers, RDKit (static), and
#     the facade itself (this same directory, re-entered with -DCHEM_BRIDGE_STAGE=bridge).
#   * bridge stage (cmake/bridge.cmake): links the facade into the shared library (desktop)
#     or merges facade + static RDKit archives into libchem_rdkit.a (iOS).
#
# Typical use:  scripts/build.sh  (desktop)  |  scripts/build-ios-xcframework.sh  (iOS)

cmake_minimum_required(VERSION 3.24)
include("${CMAKE_CURRENT_LIST_DIR}/cmake/versions.cmake")

option(BONDSMITH_BUILD_STATIC_IOS
  "Build static libchem_rdkit.a archive for Apple iOS / iOS Simulator XCFramework" OFF)

# Must precede project(): project() creates an empty cache entry that a later
# set(CACHE) would not override, leaving minos = host OS version.
if(BONDSMITH_BUILD_STATIC_IOS)
  if(NOT CMAKE_TOOLCHAIN_FILE AND (NOT DEFINED CMAKE_SYSTEM_NAME OR CMAKE_SYSTEM_NAME STREQUAL ""))
    set(CMAKE_SYSTEM_NAME "iOS" CACHE STRING "Target system name for iOS builds")
  endif()
  set(CMAKE_OSX_DEPLOYMENT_TARGET "16.0" CACHE STRING "Minimum iOS version")
  set(CMAKE_OSX_ARCHITECTURES "arm64" CACHE STRING "Target iOS architecture(s)")
  if(NOT DEFINED CMAKE_TRY_COMPILE_TARGET_TYPE OR CMAKE_TRY_COMPILE_TARGET_TYPE STREQUAL "")
    set(CMAKE_TRY_COMPILE_TARGET_TYPE STATIC_LIBRARY)
  endif()
  if(NOT DEFINED CMAKE_FIND_ROOT_PATH_MODE_PROGRAM OR CMAKE_FIND_ROOT_PATH_MODE_PROGRAM STREQUAL "")
    set(CMAKE_FIND_ROOT_PATH_MODE_PROGRAM NEVER)
  endif()
elseif(APPLE OR CMAKE_HOST_APPLE)
  set(CMAKE_OSX_DEPLOYMENT_TARGET "11.0" CACHE STRING "Minimum macOS version")
endif()

if(CHEM_BRIDGE_STAGE STREQUAL "bridge")
  project(chem_rdkit VERSION 0.2.0 LANGUAGES C CXX)
  include("${CMAKE_CURRENT_LIST_DIR}/cmake/bridge.cmake")
  return()
endif()

project(chem_rdkit_superbuild LANGUAGES C CXX)
include(ExternalProject)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "" FORCE)
endif()

set(BONDSMITH_DEPS_CACHE "${CMAKE_CURRENT_SOURCE_DIR}/.deps-cache" CACHE PATH
    "Directory holding SHA-256-verified source tarballs (safe to cache in CI)")
set(_boost_prefix  "${CMAKE_BINARY_DIR}/boost-headers")
set(_rdkit_src     "${CMAKE_BINARY_DIR}/rdkit-src")
set(_rdkit_prefix  "${CMAKE_BINARY_DIR}/rdkit-install")
set(_dist          "${CMAKE_BINARY_DIR}/dist")
set(_boost_cfg_dir "${_boost_prefix}/lib/cmake/Boost-${BONDSMITH_BOOST_VERSION}")

# Settings shared by every sub-build. They are what keeps the three objects
# (RDKit archives, facade, final shared library) ABI-consistent.
set(_common_args
  -DCMAKE_BUILD_TYPE=${CMAKE_BUILD_TYPE}
  -DCMAKE_C_COMPILER=${CMAKE_C_COMPILER}
  -DCMAKE_CXX_COMPILER=${CMAKE_CXX_COMPILER}
  -DCMAKE_POSITION_INDEPENDENT_CODE=ON
  # Enforce /MD everywhere (Rust's x86_64-pc-windows-msvc links the dynamic CRT).
  -DCMAKE_MSVC_RUNTIME_LIBRARY=MultiThreadedDLL
  -DCMAKE_POLICY_DEFAULT_CMP0091=NEW
  # CMake 4.x refuses projects declaring cmake_minimum_required < 3.5 (FetchContent deps).
  -DCMAKE_POLICY_VERSION_MINIMUM=3.5
  # Hermeticity: never bind Homebrew / /usr/local copies of boost, zlib, inchi, coordgen...
  "-DCMAKE_IGNORE_PREFIX_PATH=/opt/homebrew;/usr/local"
  -DCMAKE_FIND_USE_PACKAGE_REGISTRY=OFF
  -DCMAKE_FIND_PACKAGE_PREFER_CONFIG=ON
  -DBoost_DIR=${_boost_cfg_dir}
  -DBoost_NO_SYSTEM_PATHS=ON
)
if(BONDSMITH_BUILD_STATIC_IOS)
  list(APPEND _common_args
    -DBONDSMITH_BUILD_STATIC_IOS=ON
    -DCMAKE_SYSTEM_NAME=iOS
    -DCMAKE_OSX_DEPLOYMENT_TARGET=${CMAKE_OSX_DEPLOYMENT_TARGET}
    -DCMAKE_OSX_ARCHITECTURES=${CMAKE_OSX_ARCHITECTURES}
    -DCMAKE_TRY_COMPILE_TARGET_TYPE=STATIC_LIBRARY
    -DCMAKE_FIND_ROOT_PATH_MODE_PROGRAM=NEVER)
  if(CMAKE_OSX_SYSROOT)
    list(APPEND _common_args "-DCMAKE_OSX_SYSROOT=${CMAKE_OSX_SYSROOT}")
  endif()
  if(CMAKE_TOOLCHAIN_FILE)
    list(APPEND _common_args "-DCMAKE_TOOLCHAIN_FILE=${CMAKE_TOOLCHAIN_FILE}")
  endif()
elseif(APPLE)
  list(APPEND _common_args
    -DCMAKE_OSX_DEPLOYMENT_TARGET=${CMAKE_OSX_DEPLOYMENT_TARGET}
    -DCMAKE_OSX_ARCHITECTURES=${CMAKE_OSX_ARCHITECTURES})
endif()

# ---------------------------------------------------------------------------
# 1. Header-only Boost (BSL-1.0)
ExternalProject_Add(boost_headers
  URL               ${BONDSMITH_BOOST_URL}
  URL_HASH          SHA256=${BONDSMITH_BOOST_SHA256}
  DOWNLOAD_DIR      ${BONDSMITH_DEPS_CACHE}
  DOWNLOAD_NAME     boost-${BONDSMITH_BOOST_VERSION}-b2-nodocs.tar.gz
  DOWNLOAD_EXTRACT_TIMESTAMP ON
  CONFIGURE_COMMAND ""
  BUILD_COMMAND     ""
  INSTALL_COMMAND   ${CMAKE_COMMAND} -DSRC=<SOURCE_DIR> -DDEST=${_boost_prefix}
                    -DVERSION=${BONDSMITH_BOOST_VERSION}
                    -P ${CMAKE_CURRENT_SOURCE_DIR}/cmake/stage_boost_headers.cmake
  LOG_DOWNLOAD ON
)

# ---------------------------------------------------------------------------
# 2. Static RDKit (BSD-3) + CoordGen/maeparser (BSD-3) + InChI 1.07.3 (MIT)
set(_rdkit_args
  ${_common_args}
  -DCMAKE_INSTALL_PREFIX=${_rdkit_prefix}
  -DCMAKE_PREFIX_PATH=${_boost_prefix}
  -DBUILD_TESTING=OFF
  # --- mandatory minimal RDKit + CoordGen + InChI flags ------------------
  -DRDK_BUILD_PYTHON_WRAPPERS=OFF
  -DRDK_BUILD_CAIRO_SUPPORT=OFF
  -DRDK_BUILD_FREETYPE_SUPPORT=OFF
  -DRDK_USE_BOOST_SERIALIZATION=OFF
  -DRDK_USE_BOOST_REGEX=OFF            # no-op in 2026.03 (option no longer exists); kept for traceability
  -DRDK_USE_BOOST_IOSTREAMS=OFF        # => maeparser compiled without MAEPARSER_HAVE_BOOST_IOSTREAMS (no zlib)
  -DRDK_BUILD_COORDGEN_SUPPORT=ON
  -DRDK_BUILD_INCHI_SUPPORT=ON
  -DRDK_BUILD_CHEMDRAW_SUPPORT=OFF     # HARD BAN (proprietary CDX/CDXML library); real option name in 2026.03
  -DRDK_USE_CHEMDRAW_PARSER=OFF        # legacy no-op alias; kept explicitly OFF alongside RDK_BUILD_CHEMDRAW_SUPPORT=OFF
  -DRDK_BUILD_CPP_TESTS=OFF
  -DRDK_BUILD_SLN_SUPPORT=OFF
  -DRDK_BUILD_DESCRIPTORS3D=OFF
  # --- static, minimal, hermetic ----------------------------------------
  -DBONDSMITH_RDK_STATIC_ONLY=ON       # enabled by cmake/patch_rdkit.cmake
  -DBONDSMITH_NO_ZLIB=ON               # cmake/patch_rdkit.cmake: no standalone zlib in FileParsers
  -DCMAKE_DISABLE_FIND_PACKAGE_ZLIB=ON
  -DRDK_INSTALL_STATIC_LIBS=ON
  -DRDK_INSTALL_DLLS_MSVC=OFF
  -DRDK_INSTALL_INTREE=OFF
  -DRDK_BUILD_RPATH_SUPPORT=OFF
  -DRDK_BUILD_MAEPARSER_SUPPORT=OFF    # MAE file I/O not needed; maeparser itself is still built for CoordGen
  -DMAEPARSER_FORCE_BUILD=ON
  -DCOORDGEN_FORCE_BUILD=ON
  -DCMAKE_DISABLE_FIND_PACKAGE_maeparser=ON
  -DCMAKE_DISABLE_FIND_PACKAGE_coordgen=ON
  -DCMAKE_DISABLE_FIND_PACKAGE_Eigen3=ON   # Eigen is MPL-2.0 and only needed for 3D descriptors
  -DRDK_USE_BOOST_STACKTRACE=OFF
  -DRDK_BUILD_SWIG_WRAPPERS=OFF
  -DRDK_BUILD_PGSQL=OFF
  -DRDK_BUILD_CFFI_LIB=OFF
  -DRDK_BUILD_MINIMAL_LIB=OFF
  -DRDK_BUILD_CONTRIB=OFF
  -DRDK_BUILD_AVALON_SUPPORT=OFF
  -DRDK_BUILD_FREESASA_SUPPORT=OFF
  -DRDK_BUILD_YAEHMOP_SUPPORT=OFF
  -DRDK_BUILD_XYZ2MOL_SUPPORT=OFF
  -DRDK_BUILD_PUBCHEMSHAPE_SUPPORT=OFF
  -DRDK_BUILD_MOLINTERCHANGE_SUPPORT=OFF
  -DRDK_BUILD_STRUCTCHECKER_SUPPORT=OFF
  -DRDK_BUILD_COMPRESSED_SUPPLIERS=OFF
  -DRDK_USE_URF=OFF
  -DRDK_OPTIMIZE_POPCNT=OFF            # portable x86-64 baseline
  -DRDK_TEST_MULTITHREADED=OFF
  -DRDK_BUILD_THREADSAFE_SSS=ON
  -DRDK_INSTALL_PYTHON_TESTS=OFF
)
if(BONDSMITH_BUILD_STATIC_IOS)
  # Platform/Darwin.cmake sets CMAKE_FIND_ROOT_PATH_MODE_{PACKAGE,INCLUDE,LIBRARY}=ONLY
  # on iOS. Expose our staged Boost headers prefix in CMAKE_FIND_ROOT_PATH while keeping
  # host prefixes blocked.
  list(APPEND _rdkit_args "-DCMAKE_FIND_ROOT_PATH=${_boost_prefix}")
endif()

ExternalProject_Add(rdkit
  DEPENDS           boost_headers
  URL               ${BONDSMITH_RDKIT_URL}
  URL_HASH          SHA256=${BONDSMITH_RDKIT_SHA256}
  DOWNLOAD_DIR      ${BONDSMITH_DEPS_CACHE}
  DOWNLOAD_NAME     rdkit-${BONDSMITH_RDKIT_TAG}.tar.gz
  DOWNLOAD_EXTRACT_TIMESTAMP ON
  SOURCE_DIR        ${_rdkit_src}
  PATCH_COMMAND     ${CMAKE_COMMAND} -DSRC=<SOURCE_DIR> -DCACHE=${BONDSMITH_DEPS_CACHE}
                    -DVERSIONS=${CMAKE_CURRENT_SOURCE_DIR}/cmake/versions.cmake
                    -P ${CMAKE_CURRENT_SOURCE_DIR}/cmake/patch_rdkit.cmake
  CMAKE_ARGS        ${_rdkit_args}
  LOG_DOWNLOAD ON
)
# Fail loudly if any banned/required option did not take effect in RDKit's cache.
ExternalProject_Add_Step(rdkit verify_flags
  COMMAND  ${CMAKE_COMMAND} -DCACHE_FILE=<BINARY_DIR>/CMakeCache.txt
           -P ${CMAKE_CURRENT_SOURCE_DIR}/cmake/check_rdkit_cache.cmake
  DEPENDEES configure
  DEPENDERS build
)

# ---------------------------------------------------------------------------
# 3. The facade -> libchem_rdkit (this directory, bridge stage)
set(_bridge_extra_args)
if(BONDSMITH_BUILD_STATIC_IOS)
  list(APPEND _bridge_extra_args
    "-DCMAKE_FIND_ROOT_PATH=${_rdkit_prefix}$<SEMICOLON>${_boost_prefix}")
endif()

ExternalProject_Add(chem_rdkit
  DEPENDS           rdkit
  SOURCE_DIR        ${CMAKE_CURRENT_SOURCE_DIR}
  BINARY_DIR        ${CMAKE_BINARY_DIR}/bridge
  CMAKE_ARGS        ${_common_args}
                    ${_bridge_extra_args}
                    -DCHEM_BRIDGE_STAGE=bridge
                    -DBONDSMITH_BUILD_STATIC_IOS=${BONDSMITH_BUILD_STATIC_IOS}
                    -DRDKit_DIR=${_rdkit_prefix}/lib/cmake/rdkit
                    -DCMAKE_PREFIX_PATH=${_rdkit_prefix}$<SEMICOLON>${_boost_prefix}
                    -DRDKIT_SOURCE_DIR=${_rdkit_src}
                    -DBOOST_LICENSE_DIR=${_boost_prefix}/share/licenses/boost
                    -DCMAKE_INSTALL_PREFIX=${_dist}
  BUILD_ALWAYS      ON
)

message(STATUS "libchem_rdkit will be installed to ${_dist}")
