# Asserts that RDKit's configured cache honours BondSmith's hermetic & license gates.
# Usage: cmake -DCACHE_FILE=<rdkit build>/CMakeCache.txt -P check_rdkit_cache.cmake

if(NOT EXISTS "${CACHE_FILE}")
  message(FATAL_ERROR "check_rdkit_cache: ${CACHE_FILE} not found")
endif()
file(READ "${CACHE_FILE}" _cache)

set(_expect
  "RDK_BUILD_CHEMDRAW_SUPPORT:BOOL=OFF"
  "RDK_USE_BOOST_IOSTREAMS:BOOL=OFF"
  "RDK_USE_BOOST_SERIALIZATION:BOOL=OFF"
  "RDK_BUILD_PYTHON_WRAPPERS:BOOL=OFF"
  "RDK_BUILD_CAIRO_SUPPORT:BOOL=OFF"
  "RDK_BUILD_FREETYPE_SUPPORT:BOOL=OFF"
  "RDK_BUILD_COORDGEN_SUPPORT:BOOL=ON"
  "RDK_BUILD_INCHI_SUPPORT:BOOL=ON"
  "RDK_BUILD_CPP_TESTS:BOOL=OFF"
  "RDK_BUILD_SLN_SUPPORT:BOOL=OFF"
  "RDK_BUILD_DESCRIPTORS3D:BOOL=OFF"
  "RDK_INSTALL_DLLS_MSVC:BOOL=OFF"
)
foreach(_e IN LISTS _expect)
  string(FIND "${_cache}" "\n${_e}\n" _pos)
  if(_pos EQUAL -1)
    message(FATAL_ERROR "check_rdkit_cache: expected '${_e}' in ${CACHE_FILE}")
  endif()
endforeach()

# No compiled Boost / zlib library may have been resolved anywhere.
string(REGEX MATCHALL "\n[A-Za-z0-9_]*(Boost|BOOST|ZLIB|zlib)[A-Za-z0-9_]*(LIBRARY|LIBRARIES)[A-Za-z0-9_]*:[A-Z]+=[^\n]+" _libs "${_cache}")
foreach(_l IN LISTS _libs)
  if(NOT _l MATCHES "=(|.*-NOTFOUND)$")
    message(FATAL_ERROR "check_rdkit_cache: unexpected compiled Boost/zlib library binding:${_l}")
  endif()
endforeach()
message(STATUS "check_rdkit_cache: RDKit configuration honours BondSmith hermetic & license gates")
