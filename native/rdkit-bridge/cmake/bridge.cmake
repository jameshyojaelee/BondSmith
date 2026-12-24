# Bridge stage (entered from CMakeLists.txt with -DCHEM_BRIDGE_STAGE=bridge):
# links src/chem_bridge.cpp + the static RDKit archives into ONE shared library (desktop)
# that exports nothing but the chem_bridge_* C symbols, or ONE combined static archive
# libchem_rdkit.a (iOS / iOS Simulator when BONDSMITH_BUILD_STATIC_IOS=ON).

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_CXX_VISIBILITY_PRESET hidden)
set(CMAKE_C_VISIBILITY_PRESET hidden)
set(CMAKE_VISIBILITY_INLINES_HIDDEN ON)
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/out")
set(CMAKE_LIBRARY_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/out")
set(CMAKE_ARCHIVE_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/out")

if(NOT DEFINED RDKIT_SOURCE_DIR OR NOT EXISTS "${RDKIT_SOURCE_DIR}/External/CoordGen/coordgen")
  message(FATAL_ERROR "bridge stage: RDKIT_SOURCE_DIR must point at the patched RDKit source tree")
endif()

find_package(RDKit REQUIRED CONFIG)
if(NOT RDKit_HAS_COORDGEN_SUPPORT OR NOT RDKit_HAS_INCHI_SUPPORT)
  message(FATAL_ERROR "bridge stage: RDKit was built without CoordGen or InChI support")
endif()
if(RDKit_USE_BOOST_IOSTREAMS OR RDKit_USE_BOOST_SERIALIZATION)
  message(FATAL_ERROR "bridge stage: RDKit was built with compiled Boost components")
endif()

# With BONDSMITH_RDK_STATIC_ONLY the static archives keep the plain target names.
set(_rdkit_libs
  RDKit::RDInchiLib RDKit::Inchi
  RDKit::CIPLabeler
  RDKit::Descriptors
  RDKit::DistGeomHelpers
  RDKit::DistGeometry
  RDKit::ForceFieldHelpers
  RDKit::ForceField
  RDKit::Optimizer
  RDKit::MolAlign
  RDKit::Alignment
  RDKit::MolTransforms
  RDKit::EigenSolvers
  RDKit::SubstructMatch
  RDKit::FileParsers
  RDKit::Depictor RDKit::coordgen RDKit::maeparser
  RDKit::SmilesParse
  RDKit::GraphMol
  RDKit::RDGeneral)
foreach(_t IN LISTS _rdkit_libs)
  if(NOT TARGET ${_t})
    message(FATAL_ERROR "bridge stage: expected imported target ${_t} from RDKit")
  endif()
  get_target_property(_type ${_t} TYPE)
  if(NOT _type STREQUAL "STATIC_LIBRARY")
    message(FATAL_ERROR "bridge stage: ${_t} is ${_type}; libchem_rdkit requires static RDKit archives")
  endif()
endforeach()

set(_components_json
  "{\"rdkit\":\"${BONDSMITH_RDKIT_VERSION}\",\"rdkit_tag\":\"${BONDSMITH_RDKIT_TAG}\",\"rdkit_sha256\":\"${BONDSMITH_RDKIT_SHA256}\",\"coordgen\":\"${BONDSMITH_COORDGEN_VERSION}\",\"maeparser\":\"${BONDSMITH_MAEPARSER_VERSION}\",\"inchi\":\"${BONDSMITH_INCHI_VERSION}\",\"boost_headers\":\"${BONDSMITH_BOOST_VERSION}\"}")

if(BONDSMITH_BUILD_STATIC_IOS)
  add_library(chem_rdkit STATIC src/chem_bridge.cpp)
  set_target_properties(chem_rdkit PROPERTIES
    OUTPUT_NAME chem_rdkit_facade)
else()
  add_library(chem_rdkit SHARED src/chem_bridge.cpp)
  set_target_properties(chem_rdkit PROPERTIES
    OUTPUT_NAME chem_rdkit
    MACOSX_RPATH ON
    INSTALL_NAME_DIR "@rpath"
    BUILD_WITH_INSTALL_NAME_DIR ON)
endif()
target_include_directories(chem_rdkit
  PUBLIC  "$<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>" "$<INSTALL_INTERFACE:include>"
  PRIVATE "${RDKIT_SOURCE_DIR}/External/CoordGen")
target_compile_definitions(chem_rdkit PRIVATE
  CHEM_BRIDGE_BUILDING
  BOOST_ALL_NO_LIB
  "CHEM_BRIDGE_RDKIT_VERSION=\"${BONDSMITH_RDKIT_VERSION}\""
  "CHEM_BRIDGE_COMPONENTS_JSON=R\"__(${_components_json})__\"")
if(MSVC)
  # RDKit/CoordGen/maeparser are static: their headers must not declare dllimport.
  target_compile_definitions(chem_rdkit PRIVATE STATIC_COORDGEN STATIC_MAEPARSER)
  target_compile_options(chem_rdkit PRIVATE /EHsc /bigobj /utf-8)
endif()
target_link_libraries(chem_rdkit PRIVATE ${_rdkit_libs})

include(GNUInstallDirs)

if(BONDSMITH_BUILD_STATIC_IOS)
  # Recursively collect the exact transitive set of imported static RDKit archives
  # needed by chem_rdkit, deduplicated so libtool -static receives each .a once.
  function(_bs_collect_static_deps _target _visited_var _out_targets_var)
    set(_visited "${${_visited_var}}")
    set(_out "${${_out_targets_var}}")
    if(_target IN_LIST _visited)
      return()
    endif()
    list(APPEND _visited "${_target}")

    if(TARGET "${_target}")
      get_target_property(_type "${_target}" TYPE)
      if(_type STREQUAL "STATIC_LIBRARY")
        list(APPEND _out "${_target}")
      endif()
      get_target_property(_deps "${_target}" INTERFACE_LINK_LIBRARIES)
      if(_deps)
        foreach(_dep IN LISTS _deps)
          if(TARGET "${_dep}")
            _bs_collect_static_deps("${_dep}" _visited _out)
          endif()
        endforeach()
      endif()
    endif()

    set(${_visited_var} "${_visited}" PARENT_SCOPE)
    set(${_out_targets_var} "${_out}" PARENT_SCOPE)
  endfunction()

  set(_bs_visited_targets "")
  set(_bs_static_dep_targets "")
  foreach(_t IN LISTS _rdkit_libs)
    _bs_collect_static_deps("${_t}" _bs_visited_targets _bs_static_dep_targets)
  endforeach()

  set(_bs_archive_exprs "$<TARGET_FILE:chem_rdkit>")
  foreach(_t IN LISTS _bs_static_dep_targets)
    list(APPEND _bs_archive_exprs "$<TARGET_FILE:${_t}>")
  endforeach()
  string(JOIN "\n" _bs_static_archives_content ${_bs_archive_exprs})
  set(_bs_static_archives_manifest "${CMAKE_BINARY_DIR}/static_archives.txt")
  file(GENERATE OUTPUT "${_bs_static_archives_manifest}"
    CONTENT "${_bs_static_archives_content}\n")

  find_program(BONDSMITH_XCRUN xcrun PATHS /usr/bin NO_DEFAULT_PATH)
  if(NOT BONDSMITH_XCRUN)
    find_program(BONDSMITH_XCRUN xcrun)
  endif()
  find_program(BONDSMITH_APPLE_LIBTOOL libtool PATHS /usr/bin NO_DEFAULT_PATH)
  if(BONDSMITH_XCRUN)
    set(_bs_libtool_cmd "\"${BONDSMITH_XCRUN}\" libtool")
  elseif(BONDSMITH_APPLE_LIBTOOL)
    set(_bs_libtool_cmd "\"${BONDSMITH_APPLE_LIBTOOL}\"")
  else()
    message(FATAL_ERROR "bridge stage (iOS): neither Apple xcrun nor /usr/bin/libtool was found")
  endif()

  install(FILES include/chem_bridge.h DESTINATION include)
  install(FILES "${_bs_static_archives_manifest}" DESTINATION lib)
  install(CODE "
    set(_manifest \"${_bs_static_archives_manifest}\")
    if(NOT EXISTS \"\${_manifest}\")
      message(FATAL_ERROR \"bridge stage (iOS): static archive manifest not found: \${_manifest}\")
    endif()
    file(STRINGS \"\${_manifest}\" _archives)
    if(NOT _archives)
      message(FATAL_ERROR \"bridge stage (iOS): static archive manifest is empty: \${_manifest}\")
    endif()
    foreach(_a IN LISTS _archives)
      if(NOT EXISTS \"\${_a}\")
        message(FATAL_ERROR \"bridge stage (iOS): missing static archive \${_a}\")
      endif()
    endforeach()
    file(MAKE_DIRECTORY \"\${CMAKE_INSTALL_PREFIX}/lib\")
    set(_out_lib \"\${CMAKE_INSTALL_PREFIX}/lib/libchem_rdkit.a\")
    list(LENGTH _archives _n_archives)
    message(STATUS \"Combining \${_n_archives} static archives into \${_out_lib}\")
    execute_process(
      COMMAND ${_bs_libtool_cmd} -static -no_warning_for_no_symbols -o \"\${_out_lib}\" \${_archives}
      RESULT_VARIABLE _rc)
    if(NOT _rc EQUAL 0 OR NOT EXISTS \"\${_out_lib}\")
      message(FATAL_ERROR \"libtool -static failed (rc=\${_rc}) while building \${_out_lib}\")
    endif()")

  set(_installed_library_name "libchem_rdkit.a")
else()
  # Export ONLY the C ABI.
  if(APPLE)
    target_link_options(chem_rdkit PRIVATE
      "LINKER:-exported_symbols_list,${CMAKE_CURRENT_SOURCE_DIR}/symbols/chem_bridge.exp"
      "LINKER:-dead_strip"
      "LINKER:-headerpad_max_install_names")
    set_target_properties(chem_rdkit PROPERTIES LINK_DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/symbols/chem_bridge.exp")
  elseif(UNIX)
    target_link_options(chem_rdkit PRIVATE
      "LINKER:--version-script=${CMAKE_CURRENT_SOURCE_DIR}/symbols/chem_bridge.map"
      "LINKER:--exclude-libs,ALL"
      "LINKER:--no-undefined"
      "LINKER:--gc-sections"
      "LINKER:-z,relro,-z,now")
    set_target_properties(chem_rdkit PROPERTIES LINK_DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/symbols/chem_bridge.map")
  endif()

  # Strip local symbols from the installed artifact (debug info stays in the build tree).
  if(APPLE)
    find_program(BONDSMITH_STRIP strip)
    set(_strip_args -x)
  elseif(UNIX)
    find_program(BONDSMITH_STRIP strip)
    set(_strip_args --strip-unneeded)
  endif()

  # Standalone C smoke test (pure C caller, exercises the ABI exactly like Rust does).
  enable_testing()
  add_executable(chem_bridge_smoke tests/smoke.c)
  set_target_properties(chem_bridge_smoke PROPERTIES C_STANDARD 99 BUILD_RPATH "${CMAKE_BINARY_DIR}/out")
  target_link_libraries(chem_bridge_smoke PRIVATE chem_rdkit)
  add_test(NAME chem_bridge_smoke COMMAND chem_bridge_smoke)

  install(TARGETS chem_rdkit
    RUNTIME DESTINATION lib
    LIBRARY DESTINATION lib
    ARCHIVE DESTINATION lib)
  install(FILES include/chem_bridge.h DESTINATION include)
  if(BONDSMITH_STRIP)
    install(CODE "
      set(_lib \"\${CMAKE_INSTALL_PREFIX}/lib/$<TARGET_FILE_NAME:chem_rdkit>\")
      message(STATUS \"Stripping \${_lib}\")
      execute_process(COMMAND \"${BONDSMITH_STRIP}\" ${_strip_args} \"\${_lib}\" RESULT_VARIABLE _rc)
      if(NOT _rc EQUAL 0)
        message(FATAL_ERROR \"strip failed on \${_lib}\")
      endif()")
  endif()

  set(_installed_library_name "$<TARGET_FILE_NAME:chem_rdkit>")
endif()

# Third-party notices shipped next to the binary.
set(_lic "${CMAKE_INSTALL_PREFIX}/share/licenses")
install(FILES "${RDKIT_SOURCE_DIR}/license.txt" DESTINATION share/licenses/rdkit)
install(FILES "${RDKIT_SOURCE_DIR}/External/CoordGen/coordgen/LICENSE" DESTINATION share/licenses/coordgenlibs)
install(FILES "${RDKIT_SOURCE_DIR}/External/CoordGen/maeparser/LICENSE.txt" DESTINATION share/licenses/maeparser)
install(FILES licenses/InChI-LICENSE.txt DESTINATION share/licenses/inchi)
install(FILES licenses/better-enums-LICENSE.md DESTINATION share/licenses/better-enums)
if(DEFINED BOOST_LICENSE_DIR AND EXISTS "${BOOST_LICENSE_DIR}/LICENSE_1_0.txt")
  install(FILES "${BOOST_LICENSE_DIR}/LICENSE_1_0.txt" DESTINATION share/licenses/boost)
endif()
file(GENERATE OUTPUT "${CMAKE_BINARY_DIR}/BUILDINFO.json" CONTENT
"{\"abi\":${BONDSMITH_CHEM_BRIDGE_ABI},\"library\":\"${_installed_library_name}\",\"system\":\"${CMAKE_SYSTEM_NAME}\",\"processor\":\"${CMAKE_SYSTEM_PROCESSOR}\",\"osx_architectures\":\"${CMAKE_OSX_ARCHITECTURES}\",\"osx_deployment_target\":\"${CMAKE_OSX_DEPLOYMENT_TARGET}\",\"compiler\":\"${CMAKE_CXX_COMPILER_ID} ${CMAKE_CXX_COMPILER_VERSION}\",\"msvc_runtime\":\"MultiThreadedDLL\",\"components\":${_components_json}}
")
install(FILES "${CMAKE_BINARY_DIR}/BUILDINFO.json" DESTINATION .)
