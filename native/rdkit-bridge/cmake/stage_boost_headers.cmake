# Stage a header-only Boost "install" with a synthesized BoostConfig.cmake.
#
# Usage (cmake -P):  -DSRC=<extracted boost source> -DDEST=<prefix> -DVERSION=1.87.0
#
# Rationale: no compiled Boost library (iostreams, serialization, system, zlib,
# ...) exists anywhere in this build, so nothing from Boost can leak into
# libchem_rdkit as a shared-library dependency. Any attempt by RDKit to request a
# compiled component fails at configure time instead of silently linking a system copy.

foreach(v SRC DEST VERSION)
  if(NOT DEFINED ${v})
    message(FATAL_ERROR "stage_boost_headers.cmake: -D${v}= is required")
  endif()
endforeach()

if(NOT EXISTS "${SRC}/boost/version.hpp")
  message(FATAL_ERROR "stage_boost_headers.cmake: ${SRC}/boost/version.hpp not found")
endif()

file(STRINGS "${SRC}/boost/version.hpp" _bv REGEX "^#define BOOST_LIB_VERSION ")
message(STATUS "Staging Boost headers (${_bv}) -> ${DEST}/include")

file(REMOVE_RECURSE "${DEST}/include/boost")
file(MAKE_DIRECTORY "${DEST}/include")
file(COPY "${SRC}/boost" DESTINATION "${DEST}/include")
file(COPY "${SRC}/LICENSE_1_0.txt" DESTINATION "${DEST}/share/licenses/boost")

string(REPLACE "." ";" _parts "${VERSION}")
list(GET _parts 0 _maj)
list(GET _parts 1 _min)
list(GET _parts 2 _pat)

set(_cfgdir "${DEST}/lib/cmake/Boost-${VERSION}")
file(MAKE_DIRECTORY "${_cfgdir}")

file(WRITE "${_cfgdir}/BoostConfig.cmake" "\
# Synthesized by BondSmith native/rdkit-bridge/cmake/stage_boost_headers.cmake.
# Header-only Boost ${VERSION}: exposes Boost::headers / Boost::boost and nothing else.
get_filename_component(_bondsmith_boost_prefix \"\${CMAKE_CURRENT_LIST_DIR}/../../..\" ABSOLUTE)
set(Boost_VERSION \"${VERSION}\")
set(Boost_VERSION_STRING \"${VERSION}\")
set(Boost_VERSION_MAJOR ${_maj})
set(Boost_VERSION_MINOR ${_min})
set(Boost_VERSION_PATCH ${_pat})
set(Boost_INCLUDE_DIR \"\${_bondsmith_boost_prefix}/include\")
set(Boost_INCLUDE_DIRS \"\${_bondsmith_boost_prefix}/include\")
set(Boost_LIBRARIES \"\")
set(Boost_FOUND TRUE)
if(NOT TARGET Boost::headers)
  add_library(Boost::headers INTERFACE IMPORTED)
  set_target_properties(Boost::headers PROPERTIES
    INTERFACE_INCLUDE_DIRECTORIES \"\${_bondsmith_boost_prefix}/include\"
    INTERFACE_COMPILE_DEFINITIONS \"BOOST_ALL_NO_LIB\")
endif()
if(NOT TARGET Boost::boost)
  add_library(Boost::boost INTERFACE IMPORTED)
  set_target_properties(Boost::boost PROPERTIES INTERFACE_LINK_LIBRARIES Boost::headers)
endif()
set(Boost_headers_FOUND TRUE)
foreach(_c IN LISTS Boost_FIND_COMPONENTS)
  if(NOT _c STREQUAL \"headers\")
    set(Boost_\${_c}_FOUND FALSE)
    if(Boost_FIND_REQUIRED_\${_c})
      set(Boost_FOUND FALSE)
      set(Boost_NOT_FOUND_MESSAGE \"compiled Boost component '\${_c}' is deliberately unavailable: BondSmith builds RDKit against header-only Boost only\")
    endif()
  endif()
endforeach()
")

file(WRITE "${_cfgdir}/BoostConfigVersion.cmake" "\
set(PACKAGE_VERSION \"${VERSION}\")
if(PACKAGE_FIND_VERSION VERSION_GREATER PACKAGE_VERSION)
  set(PACKAGE_VERSION_COMPATIBLE FALSE)
else()
  set(PACKAGE_VERSION_COMPATIBLE TRUE)
  if(PACKAGE_FIND_VERSION STREQUAL PACKAGE_VERSION)
    set(PACKAGE_VERSION_EXACT TRUE)
  endif()
endif()
")
