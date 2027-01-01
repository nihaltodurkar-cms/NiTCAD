cmake_minimum_required(VERSION 3.30)

# --- vcpkg tool pin (ARCHITECTURE.md, Q3) ---------------------------------------
# The vcpkg tool checkout named by VCPKG_ROOT must be at the same commit as the
# manifest's builtin-baseline, so the tool and the port versions cannot drift apart.
if(NOT CMAKE_HOST_WIN32)
  message(FATAL_ERROR "NiTCAD is Windows-only.")
endif()
if(NOT DEFINED ENV{VCPKG_ROOT})
  message(FATAL_ERROR "VCPKG_ROOT is not set. Point it at the pinned standalone vcpkg checkout.")
endif()
file(READ "${CMAKE_CURRENT_SOURCE_DIR}/vcpkg.json" NITCAD_MANIFEST)
string(JSON NITCAD_VCPKG_COMMIT GET "${NITCAD_MANIFEST}" "builtin-baseline")
execute_process(
  COMMAND git -C "$ENV{VCPKG_ROOT}" rev-parse HEAD
  OUTPUT_VARIABLE NITCAD_VCPKG_HEAD
  RESULT_VARIABLE NITCAD_VCPKG_RC
  OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
if(NOT NITCAD_VCPKG_RC EQUAL 0 OR NOT NITCAD_VCPKG_HEAD STREQUAL NITCAD_VCPKG_COMMIT)
  message(FATAL_ERROR
    "VCPKG_ROOT ($ENV{VCPKG_ROOT}) is not a git checkout at the pinned commit "
    "${NITCAD_VCPKG_COMMIT} (found: '${NITCAD_VCPKG_HEAD}').")
endif()

# Dynamic CRT, matching the x64-windows-static-md triplet (N1).
set(CMAKE_MSVC_RUNTIME_LIBRARY "MultiThreaded$<$<CONFIG:Debug>:Debug>DLL")

project(NiTCAD VERSION 0.1.0 LANGUAGES CXX)

# --- Toolchain gate (ARCHITECTURE.md, D1 and Q6) ----------------------------------
# MSVC only. 14.51 (compiler 19.51) is the verified reference toolset.
if(NOT MSVC)
  message(FATAL_ERROR "NiTCAD requires MSVC (found ${CMAKE_CXX_COMPILER_ID}).")
endif()
if(CMAKE_CXX_COMPILER_VERSION VERSION_LESS 19.51)
  message(FATAL_ERROR
    "MSVC ${CMAKE_CXX_COMPILER_VERSION} is older than the verified reference toolset 19.51 (14.51).")
endif()

# The language mode is passed explicitly. CMAKE_CXX_STANDARD is deliberately not used:
# CMake maps 23 to /std:c++latest, a rolling mode that is not C++23.
# /options:strict turns an unknown option (for example an ignored /std:c++23, which
# otherwise falls back to C++14 with only warning D9002) into an error.
set(NITCAD_LANG_FLAGS /std:c++23preview /options:strict /EHsc /utf-8 /permissive- /fp:precise)

# Configure-time probe: the compiler must really be in C++23 mode and provide the
# library features the code uses.
unset(NITCAD_CXX23_GATE CACHE)
file(WRITE "${CMAKE_BINARY_DIR}/nitcad_cxx23_gate.cpp" [=[
#include <version>
#include <expected>
#include <stop_token>
#if _MSVC_LANG != 202302L
#error "NiTCAD requires /std:c++23preview (_MSVC_LANG == 202302L)"
#endif
#ifndef __cpp_lib_expected
#error "__cpp_lib_expected is not defined"
#endif
#ifndef __cpp_lib_jthread
#error "__cpp_lib_jthread is not defined"
#endif
int main() { return 0; }
]=])
try_compile(NITCAD_CXX23_GATE
  SOURCES "${CMAKE_BINARY_DIR}/nitcad_cxx23_gate.cpp"
  COMPILE_DEFINITIONS ${NITCAD_LANG_FLAGS}
  OUTPUT_VARIABLE NITCAD_CXX23_GATE_OUTPUT)
if(NOT NITCAD_CXX23_GATE)
  message(FATAL_ERROR "C++23 gate failed:\n${NITCAD_CXX23_GATE_OUTPUT}")
endif()
message(STATUS "C++23 gate passed: /std:c++23preview, MSVC ${CMAKE_CXX_COMPILER_VERSION}")

# Warning policy: first-party code at /W4 with warnings as errors; imported headers
# are system headers and their warnings are silenced. CMake's default /W3 is removed so
# it does not conflict with /W4.
string(REGEX REPLACE "/W[0-4]" "" CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS}")

# Debug speed: a target with NITCAD_FAST_DEBUG (the numeric kernels, nitcad_linalg: Eigen's
# sparse LU and ILUT, AMG) is optimised even in Debug, where unoptimised Eigen runs ~100x
# slower than Release; every other target keeps /Od /Ob0 /RTC1. The Debug CRT, its checked
# iterators and the asserts stay on everywhere, so the ABI is one.
string(REGEX REPLACE "/O[bd][0-9]?|/RTC1" "" CMAKE_CXX_FLAGS_DEBUG "${CMAKE_CXX_FLAGS_DEBUG}")
set(_nitcad_slow_debug "$<AND:$<CONFIG:Debug>,$<NOT:$<BOOL:$<TARGET_PROPERTY:NITCAD_FAST_DEBUG>>>>")
set(_nitcad_fast_debug "$<AND:$<CONFIG:Debug>,$<BOOL:$<TARGET_PROPERTY:NITCAD_FAST_DEBUG>>>")
add_compile_options($<${_nitcad_slow_debug}:/Od> $<${_nitcad_slow_debug}:/Ob0> $<${_nitcad_slow_debug}:/RTC1>
                    $<${_nitcad_fast_debug}:/O2> $<${_nitcad_fast_debug}:/Ob2>)
add_compile_options(${NITCAD_LANG_FLAGS} /W4 /WX /external:W0)

# AddressSanitizer (the release-asan preset): first-party code is instrumented; vcpkg
# libraries are not, which ASan on MSVC supports with the dynamic CRT. /Zi and /DEBUG give
# reports file:line; ASan rejects incremental linking. The runtime DLL
# (clang_rt.asan_dynamic-x86_64.dll) comes from the MSVC bin directory on a developer
# shell's PATH.
option(NITCAD_ASAN "Build with AddressSanitizer (/fsanitize=address)" OFF)
if(NITCAD_ASAN)
  add_compile_options(/fsanitize=address /Zi)
  add_link_options(/DEBUG /INCREMENTAL:NO)
  # The STL container annotations must match across every object; the vcpkg libraries
  # (Catch2.lib) are built without them, so they are off (LNK2038 otherwise). Only the
  # container-overflow check is lost; heap/stack/global out-of-bounds and use-after-free stay.
  add_compile_definitions(_DISABLE_STRING_ANNOTATION _DISABLE_VECTOR_ANNOTATION
                          _DISABLE_OPTIONAL_ANNOTATION)
  message(STATUS "AddressSanitizer: ON")
endif()
add_compile_definitions(UNICODE _UNICODE NOMINMAX WIN32_LEAN_AND_MEAN)

# --- Dependencies (from vcpkg.json) ------------------------------------------------
find_package(Catch2 3 CONFIG REQUIRED)
include(Catch)  # catch_discover_tests: the slow Release gates, one ctest entry per case
find_package(Eigen3 CONFIG REQUIRED)
# Optional: the build stamps its git revision into a run's provenance (Unit 42); "unknown" without.
find_package(Git QUIET)

# --- Scaffold test -----------------------------------------------------------------
enable_testing()
# One ctest entry per test source file of a Catch2 executable, `<name>.<file>` without "_test", each
# selecting its file's tests by Catch2's file tag (-#), so ctest -j runs a long executable's files side
# by side and each keeps Catch2's random order within it. Hidden tests stay out, as in a plain run; a
# file whose tests are all hidden runs nothing. A test source added to the executable gets its entry.
function(nitcad_add_file_tests name target)
  get_target_property(sources ${target} SOURCES)
  foreach(source IN LISTS sources)
    if(source MATCHES "_test\\.cpp$")
      get_filename_component(file "${source}" NAME_WE)
      string(REGEX REPLACE "_test$" "" short "${file}")
      add_test(NAME ${name}.${short} COMMAND ${target} "-#" "[#${file}]~[.]" --allow-running-no-tests)
    endif()
  endforeach()
endfunction()
add_executable(nitcad_scaffold_test tests/scaffold_test.cpp)
target_link_libraries(nitcad_scaffold_test PRIVATE Catch2::Catch2WithMain)
add_test(NAME scaffold COMMAND nitcad_scaffold_test)

# --- base layer (constants, Error, NITCAD_EXPECTS) ---------------------------------
add_library(nitcad_base STATIC src/base/contract.cpp src/base/thread_pool.cpp)
add_library(NiTCAD::base ALIAS nitcad_base)
target_include_directories(nitcad_base PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/include")

add_executable(nitcad_base_test
  tests/base/constants_test.cpp
  tests/base/error_test.cpp
  tests/base/contract_test.cpp
  tests/base/thread_pool_test.cpp)
target_link_libraries(nitcad_base_test PRIVATE NiTCAD::base Catch2::Catch2WithMain)
add_test(NAME base COMMAND nitcad_base_test)

# A violated NITCAD_EXPECTS terminates the process, so contract_test.cpp runs this probe
# executable as a child process and inspects its exit code and stderr.
add_executable(nitcad_contract_probe tests/base/contract_probe.cpp)
target_link_libraries(nitcad_contract_probe PRIVATE NiTCAD::base)
add_dependencies(nitcad_base_test nitcad_contract_probe)
target_compile_definitions(nitcad_base_test PRIVATE
  NITCAD_CONTRACT_PROBE_PATH="$<TARGET_FILE:nitcad_contract_probe>")

# --- verify/reference: the independent reference numerics (Unit 55, TVR-1; DECISIONS 11.2, TVD-19) ---
# Depends on the standard library only (and may use base's constants). tests/verify/boundary.cmake checks
# its include graph before it compiles, so a forbidden include fails the build (VR2), and again under ctest.
set(NITCAD_VERIFY_REFERENCE_ALLOWED "verify/reference,base")
add_custom_command(
  OUTPUT "${CMAKE_BINARY_DIR}/verify_reference_boundary.stamp"
  COMMAND ${CMAKE_COMMAND} -DROOT=${CMAKE_CURRENT_SOURCE_DIR} -DLAYER=reference
          -DALLOWED=${NITCAD_VERIFY_REFERENCE_ALLOWED}
          -DSTAMP=${CMAKE_BINARY_DIR}/verify_reference_boundary.stamp
          -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/verify/boundary.cmake
  DEPENDS tests/verify/boundary.cmake
          include/NiTCAD/verify/reference/double_double.hpp
          src/verify/reference/double_double.cpp
          include/NiTCAD/verify/reference/gauss_kronrod.hpp
          src/verify/reference/gauss_kronrod.cpp
          include/NiTCAD/verify/reference/tanh_sinh.hpp
          src/verify/reference/tanh_sinh.cpp
          include/NiTCAD/verify/reference/brent.hpp
          include/NiTCAD/verify/reference/dopri5.hpp
          include/NiTCAD/verify/reference/chebyshev.hpp
          include/NiTCAD/verify/reference/complex_step.hpp
          include/NiTCAD/verify/reference/jacobi_eigen.hpp
          src/verify/reference/chebyshev.cpp
          include/NiTCAD/verify/reference/metrics.hpp
          src/verify/reference/metrics.cpp
          include/NiTCAD/verify/reference/contract.hpp
          include/NiTCAD/verify/reference/codata2018.hpp
          include/NiTCAD/verify/reference/bernoulli.hpp
          include/NiTCAD/verify/reference/fermi_dirac.hpp
          src/verify/reference/fermi_dirac.cpp
          src/verify/reference/contract.cpp
          include/NiTCAD/verify/reference/pn_junction.hpp
          src/verify/reference/pn_junction.cpp
          include/NiTCAD/verify/reference/first_integral.hpp
          src/verify/reference/first_integral.cpp
          include/NiTCAD/verify/reference/special_functions.hpp
          src/verify/reference/special_functions.cpp
          include/NiTCAD/verify/reference/model_parameters.hpp
          include/NiTCAD/verify/reference/decimal.hpp
          include/NiTCAD/verify/reference/condition.hpp
          include/NiTCAD/verify/reference/model_band.hpp
          include/NiTCAD/verify/reference/model_mobility.hpp
          include/NiTCAD/verify/reference/model_recombination.hpp
          include/NiTCAD/verify/reference/model_statistics.hpp
          include/NiTCAD/verify/reference/model_generation.hpp
          include/NiTCAD/verify/reference/model_tunnelling.hpp
          include/NiTCAD/verify/reference/model_thermal.hpp
          include/NiTCAD/verify/reference/mos_capacitor.hpp
          src/verify/reference/mos_capacitor.cpp
          include/NiTCAD/verify/reference/capacitor.hpp
          src/verify/reference/capacitor.cpp
          include/NiTCAD/verify/reference/minority_diffusion.hpp
          src/verify/reference/minority_diffusion.cpp
          include/NiTCAD/verify/reference/qe_junction.hpp
          src/verify/reference/qe_junction.cpp
          include/NiTCAD/verify/reference/diode.hpp
          include/NiTCAD/verify/reference/admittance.hpp
          include/NiTCAD/verify/reference/mos_hf.hpp
          include/NiTCAD/verify/reference/linear_transient.hpp
          include/NiTCAD/verify/reference/energy_layer.hpp
          src/verify/reference/energy_layer.cpp
          include/NiTCAD/verify/reference/thermal_slab.hpp
          include/NiTCAD/verify/reference/pao_sah.hpp
          src/verify/reference/thermal_slab.cpp
          src/verify/reference/pao_sah.cpp
          src/verify/reference/linear_transient.cpp
          src/verify/reference/mos_hf.cpp
          src/verify/reference/diode.cpp
          include/NiTCAD/verify/reference/schrodinger_poisson.hpp
          src/verify/reference/schrodinger_poisson.cpp
  COMMENT "verify/reference include boundary (VR2)")
add_custom_target(nitcad_verify_reference_boundary
  DEPENDS "${CMAKE_BINARY_DIR}/verify_reference_boundary.stamp")
add_library(nitcad_verify_reference STATIC src/verify/reference/double_double.cpp
  src/verify/reference/gauss_kronrod.cpp src/verify/reference/tanh_sinh.cpp
  src/verify/reference/chebyshev.cpp src/verify/reference/metrics.cpp
  src/verify/reference/contract.cpp src/verify/reference/fermi_dirac.cpp
  src/verify/reference/pn_junction.cpp src/verify/reference/first_integral.cpp
  src/verify/reference/mos_capacitor.cpp src/verify/reference/special_functions.cpp
  src/verify/reference/capacitor.cpp src/verify/reference/minority_diffusion.cpp
  src/verify/reference/qe_junction.cpp src/verify/reference/diode.cpp
  src/verify/reference/admittance.cpp src/verify/reference/mos_hf.cpp
  src/verify/reference/linear_transient.cpp src/verify/reference/energy_layer.cpp
  src/verify/reference/thermal_slab.cpp
  src/verify/reference/pao_sah.cpp src/verify/reference/schrodinger_poisson.cpp)
add_library(NiTCAD::verify_reference ALIAS nitcad_verify_reference)
target_include_directories(nitcad_verify_reference PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/include")
add_dependencies(nitcad_verify_reference nitcad_verify_reference_boundary)

add_executable(nitcad_verify_test
  tests/verify/reference/double_double_test.cpp
  tests/verify/reference/header_boundary_test.cpp
  tests/verify/reference/cross_check_test.cpp
  tests/verify/reference/gauss_kronrod_test.cpp
  tests/verify/reference/tanh_sinh_test.cpp
  tests/verify/reference/brent_test.cpp
  tests/verify/reference/dopri5_test.cpp
  tests/verify/reference/chebyshev_test.cpp
  tests/verify/reference/complex_step_test.cpp
  tests/verify/reference/jacobi_eigen_test.cpp
  tests/verify/reference/metrics_test.cpp
  tests/verify/reference/contract_test.cpp
  tests/verify/reference/pn_junction_test.cpp
  tests/verify/reference/mos_capacitor_test.cpp
  tests/verify/reference/special_functions_test.cpp
  tests/verify/reference/model_band_test.cpp
  tests/verify/reference/model_mobility_test.cpp
  tests/verify/reference/model_recombination_test.cpp
  tests/verify/reference/model_statistics_test.cpp
  tests/verify/reference/model_generation_test.cpp
  tests/verify/reference/model_tunnelling_test.cpp
  tests/verify/reference/model_thermal_test.cpp
  tests/verify/reference/capacitor_test.cpp
  tests/verify/reference/minority_diffusion_test.cpp
  tests/verify/reference/qe_junction_test.cpp
  tests/verify/reference/diode_test.cpp
  tests/verify/reference/admittance_test.cpp
  tests/verify/reference/mos_hf_test.cpp
  tests/verify/reference/linear_transient_test.cpp
  tests/verify/reference/energy_layer_test.cpp
  tests/verify/reference/thermal_slab_test.cpp
  tests/verify/reference/pao_sah_test.cpp
  tests/verify/reference/schrodinger_poisson_test.cpp)
target_link_libraries(nitcad_verify_test PRIVATE NiTCAD::verify_reference Catch2::Catch2WithMain)
nitcad_add_file_tests(verify nitcad_verify_test)
add_test(NAME verify_reference_boundary
  COMMAND ${CMAKE_COMMAND} -DROOT=${CMAKE_CURRENT_SOURCE_DIR} -DLAYER=reference
          -DALLOWED=${NITCAD_VERIFY_REFERENCE_ALLOWED} -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/verify/boundary.cmake)

# --- MKL runtime for the PARDISO tests (Unit 18) ------------------------------------
# MKL is optional and never linked: the mkl_pardiso backend loads mkl_rt at run time from a path
# the program gives (linalg/mkl_runtime.hpp). The tests take that path from this cache variable;
# when it is empty they skip the PARDISO cases, unless NITCAD_REQUIRE_MKL is on (CI), which makes
# a missing runtime a configuration error.
set(NITCAD_MKL_RUNTIME "" CACHE FILEPATH "mkl_rt DLL for the PARDISO tests (optional)")
option(NITCAD_REQUIRE_MKL "Fail the configuration when NITCAD_MKL_RUNTIME is not a file" OFF)
if(NITCAD_REQUIRE_MKL AND NOT EXISTS "${NITCAD_MKL_RUNTIME}")
  message(FATAL_ERROR "NITCAD_REQUIRE_MKL is on but NITCAD_MKL_RUNTIME ('${NITCAD_MKL_RUNTIME}') is not a file.")
endif()
file(TO_CMAKE_PATH "${NITCAD_MKL_RUNTIME}" NITCAD_MKL_RUNTIME_PATH)

# --- linalg layer (sparse matrix, backend-neutral solver, Eigen SparseLU, PARDISO and GMRES-ILUT backends) ---
add_library(nitcad_linalg STATIC
  src/linalg/sparse_matrix.cpp
  src/linalg/linear_solver.cpp
  src/linalg/eigen_sparse_lu.cpp
  src/linalg/eigen_ilut.cpp
  src/linalg/amg.cpp
  src/linalg/cpr.cpp
  src/linalg/mkl_runtime.cpp
  src/linalg/mkl_pardiso.cpp)
add_library(NiTCAD::linalg ALIAS nitcad_linalg)
target_include_directories(nitcad_linalg PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/include")
# Eigen is PRIVATE so its include path never reaches linalg consumers (6.10, Q5);
# tests/linalg/header_boundary_test.cpp fails to compile if it does.
target_link_libraries(nitcad_linalg PUBLIC NiTCAD::base PRIVATE Eigen3::Eigen)
set_target_properties(nitcad_linalg PROPERTIES NITCAD_FAST_DEBUG ON)

add_executable(nitcad_linalg_test
  tests/linalg/sparse_matrix_test.cpp
  tests/linalg/linear_solver_test.cpp
  tests/linalg/pardiso_test.cpp
  tests/linalg/gmres_kernel_test.cpp
  tests/linalg/gmres_ilut_test.cpp
  tests/linalg/amg_test.cpp
  tests/linalg/cpr_test.cpp
  tests/linalg/header_boundary_test.cpp
  tests/linalg/compensated_dot_test.cpp)
target_link_libraries(nitcad_linalg_test PRIVATE NiTCAD::linalg Catch2::Catch2WithMain)
target_compile_definitions(nitcad_linalg_test PRIVATE
  NITCAD_MKL_RUNTIME_PATH="${NITCAD_MKL_RUNTIME_PATH}")
# A process that never loads MKL: mkl_pardiso must refuse to start (its own process, because the
# PARDISO tests load the runtime and Catch2 runs tests in random order).
add_executable(nitcad_mkl_absent_probe tests/linalg/mkl_absent_probe.cpp)
target_link_libraries(nitcad_mkl_absent_probe PRIVATE NiTCAD::linalg)
add_test(NAME linalg_mkl_absent COMMAND nitcad_mkl_absent_probe)
# One process per logical CPU, each pinned: the Eigen backend gives the same bits on every core
# (Unit 41; its own executable, because Eigen detects the cache sizes once per process).
add_executable(nitcad_eigen_blocking_probe tests/linalg/eigen_blocking_probe.cpp)
target_link_libraries(nitcad_eigen_blocking_probe PRIVATE NiTCAD::linalg)
add_test(NAME linalg_eigen_blocking COMMAND nitcad_eigen_blocking_probe)
add_test(NAME linalg COMMAND nitcad_linalg_test)

# --- mesh layer (node/edge/control-volume graph, tensor-grid producer) -------------
add_library(nitcad_mesh STATIC
  src/mesh/mesh.cpp
  src/mesh/tensor_grid.cpp
  src/mesh/tensor_cells.cpp
  src/mesh/exact_integer.cpp
  src/mesh/predicates.cpp
  src/mesh/dual_geometry.cpp
  src/mesh/simplex_mesh.cpp
  src/mesh/interfaces.cpp
  src/mesh/triangulation2d.cpp
  src/mesh/triangulation3d.cpp
  src/mesh/generate2d.cpp
  src/mesh/layered2d.cpp
  src/mesh/layered3d.cpp
  src/mesh/generate3d.cpp
  src/mesh/polygon2d.cpp
  src/mesh/complex.cpp
  src/mesh/complex_interfaces.cpp
  src/mesh/generate_complex.cpp
  src/mesh/generate_swept.cpp
  src/mesh/size_field.cpp
  src/mesh/locate.cpp)
add_library(NiTCAD::mesh ALIAS nitcad_mesh)
target_include_directories(nitcad_mesh PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/include")
target_link_libraries(nitcad_mesh PUBLIC NiTCAD::base)

add_executable(nitcad_mesh_test
  tests/mesh/mesh_test.cpp
  tests/mesh/tensor_grid_test.cpp
  tests/mesh/tensor_cells_test.cpp
  tests/mesh/predicates_test.cpp
  tests/mesh/filter_test.cpp
  tests/mesh/simplex_mesh_test.cpp
  tests/mesh/interfaces_test.cpp
  tests/mesh/origin_test.cpp
  tests/mesh/generate2d_test.cpp
  tests/mesh/generate2d_layers_test.cpp
  tests/mesh/layered2d_test.cpp
  tests/mesh/layered3d_test.cpp
  tests/mesh/layered3d_slanted_test.cpp
  tests/mesh/interface_pieces_test.cpp
  tests/mesh/triangulation3d_test.cpp
  tests/mesh/generate3d_test.cpp
  tests/mesh/complex_test.cpp
  tests/mesh/generate_complex_test.cpp
  tests/mesh/generate_complex_interfaces_test.cpp
  tests/mesh/generate_complex_patches_test.cpp
  tests/mesh/generate_swept_test.cpp
  tests/mesh/size_field_test.cpp)
# The predicate and dual-geometry tests read the internal headers directly (Unit 16).
target_include_directories(nitcad_mesh_test PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/src/mesh")
target_link_libraries(nitcad_mesh_test PRIVATE NiTCAD::mesh Catch2::Catch2WithMain)
nitcad_add_file_tests(mesh nitcad_mesh_test)
# PR #120's Debug CI (run 45591610401, 4609029) passed every test but ran past its 150-minute limit:
# mesh.layered3d_slanted took 4280 s and mesh.interface_pieces 3170 s there (2755 s and 1954 s on the
# push run of the same commit). Release only, as app.solid; Debug reports them disabled.
if(NOT CMAKE_BUILD_TYPE STREQUAL "Release")
  set_tests_properties(mesh.layered3d_slanted mesh.interface_pieces PROPERTIES DISABLED TRUE)
endif()

# --- physics layer (silicon parameters, Caughey-Thomas, SRH, Boltzmann statistics) --
add_library(nitcad_physics STATIC
  src/physics/semiconductor.cpp
  src/physics/mobility.cpp
  src/physics/recombination.cpp
  src/physics/statistics.cpp
  src/physics/bandgap_narrowing.cpp
  src/physics/field_mobility.cpp
  src/physics/fermi_dirac.cpp
  src/physics/thermionic_emission.cpp
  src/physics/ionization.cpp
  src/physics/insulator.cpp
  src/physics/materials.cpp
  src/physics/sige.cpp
  src/physics/nitrides.cpp
  src/physics/gallium_oxide.cpp
  src/physics/drift_velocity.cpp
  src/physics/iii_v.cpp
  src/physics/polarization.cpp
  src/physics/interface_traps.cpp
  src/physics/impact_ionization.cpp
  src/physics/band_to_band.cpp
  src/physics/thermal.cpp
  src/physics/surface_mobility.cpp
  src/physics/quantum_confinement.cpp
  src/physics/gate_tunnelling.cpp
  src/physics/energy_balance.cpp
  src/physics/heavy_ion.cpp
  src/physics/klaassen_mobility.cpp
  src/physics/trap_tunnelling.cpp
  src/physics/total_dose.cpp)
add_library(NiTCAD::physics ALIAS nitcad_physics)
target_include_directories(nitcad_physics PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/include")
target_link_libraries(nitcad_physics PUBLIC NiTCAD::base)

add_executable(nitcad_physics_test
  tests/physics/semiconductor_test.cpp
  tests/physics/mobility_test.cpp
  tests/physics/recombination_test.cpp
  tests/physics/statistics_test.cpp
  tests/physics/heavy_doping_test.cpp
  tests/physics/field_mobility_test.cpp
  tests/physics/surface_mobility_test.cpp
  tests/physics/quantum_confinement_test.cpp
  tests/physics/fermi_dirac_test.cpp
  tests/physics/materials_test.cpp
  tests/physics/sige_test.cpp
  tests/physics/nitrides_test.cpp
  tests/physics/ga2o3_test.cpp
  tests/physics/drift_velocity_test.cpp
  tests/physics/iii_v_test.cpp
  tests/physics/sic_2004_test.cpp
  tests/physics/interface_traps_test.cpp
  tests/physics/impact_ionization_test.cpp
  tests/physics/band_to_band_test.cpp
  tests/physics/thermal_test.cpp
  tests/physics/masetti_test.cpp
  tests/physics/band_set_test.cpp
  tests/physics/ionization_density_test.cpp
  tests/physics/gate_tunnelling_test.cpp
  tests/physics/energy_balance_test.cpp
  tests/physics/heavy_ion_test.cpp
  tests/physics/klaassen_test.cpp
  tests/physics/trap_tunnelling_test.cpp
  tests/physics/total_dose_test.cpp)
target_link_libraries(nitcad_physics_test PRIVATE NiTCAD::physics Catch2::Catch2WithMain)
add_test(NAME physics COMMAND nitcad_physics_test)

# --- device layer (regions, doping, contacts; validated problem description) -------
add_library(nitcad_device STATIC
  src/device/device.cpp
  src/device/doping_profiles.cpp)
add_library(NiTCAD::device ALIAS nitcad_device)
target_include_directories(nitcad_device PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/include")
target_link_libraries(nitcad_device PUBLIC NiTCAD::base NiTCAD::mesh NiTCAD::physics)

add_executable(nitcad_device_test
  tests/device/device_test.cpp
  tests/device/topology_test.cpp
  tests/device/insulator_test.cpp
  tests/device/certificate_test.cpp
  tests/device/doping_profiles_test.cpp)
target_link_libraries(nitcad_device_test PRIVATE NiTCAD::device Catch2::Catch2WithMain)
add_test(NAME device COMMAND nitcad_device_test)

# --- assemble layer (scaling, Bernoulli/SG flux, ohmic and gate terms, Poisson, DD) ---
add_library(nitcad_assemble STATIC
  src/assemble/scaling.cpp
  src/assemble/scaled_device.cpp
  src/assemble/quantum_confinement.cpp
  src/assemble/density_gradient.cpp
  src/assemble/gate.cpp
  src/assemble/interface_edges.cpp
  src/assemble/contact_bias.cpp
  src/assemble/equilibrium.cpp
  src/assemble/drift_diffusion.cpp
  src/assemble/electrothermal.cpp
  src/assemble/energy_balance.cpp
  src/assemble/tunnel_paths.cpp
  src/assemble/gate_tunnels.cpp
  src/assemble/observer.cpp
  src/assemble/fields.cpp
  src/assemble/terms.cpp
  src/assemble/thermal_terms.cpp
  src/assemble/composition.cpp
  src/assemble/topics.cpp
  src/assemble/derived.cpp)
add_library(NiTCAD::assemble ALIAS nitcad_assemble)
target_include_directories(nitcad_assemble PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/include")
target_link_libraries(nitcad_assemble PUBLIC
  NiTCAD::base NiTCAD::linalg NiTCAD::mesh NiTCAD::physics NiTCAD::device)

add_executable(nitcad_assemble_test
  tests/assemble/flux_test.cpp
  tests/assemble/poisson_test.cpp
  tests/assemble/drift_diffusion_test.cpp
  tests/assemble/gate_test.cpp
  tests/assemble/heterojunction_test.cpp
  tests/assemble/insulator_test.cpp
  tests/assemble/transient_test.cpp
  tests/assemble/small_signal_test.cpp
  tests/assemble/impact_ionization_test.cpp
  tests/assemble/band_to_band_test.cpp
  tests/assemble/electrothermal_test.cpp
  tests/assemble/energy_balance_test.cpp
  tests/assemble/fields_test.cpp
  tests/assemble/terms_test.cpp
  tests/assemble/surface_mobility_test.cpp
  tests/assemble/schottky_test.cpp
  tests/assemble/quantum_confinement_test.cpp
  tests/assemble/gate_tunnelling_test.cpp
  tests/assemble/manufactured_test.cpp
  tests/assemble/extensibility_test.cpp
  tests/assemble/trap_tunnelling_test.cpp
  tests/baseline/trace_listener.cpp)
target_link_libraries(nitcad_assemble_test PRIVATE NiTCAD::assemble Catch2::Catch2WithMain)
# The terms (Unit 40) are internal to the assemble layer; their own test reads them.
target_include_directories(nitcad_assemble_test PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/src/assemble")
# GG7 (Unit 57) reads the public header of the system.
target_compile_definitions(nitcad_assemble_test PRIVATE NITCAD_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}")
nitcad_add_file_tests(assemble nitcad_assemble_test)

# --- results layer (plain result data; header-only) --------------------------------
add_library(nitcad_results INTERFACE)
add_library(NiTCAD::results ALIAS nitcad_results)
target_include_directories(nitcad_results INTERFACE "${CMAKE_CURRENT_SOURCE_DIR}/include")
target_link_libraries(nitcad_results INTERFACE NiTCAD::base)

# --- analysis layer (extraction from results; never solves) ------------------------
add_library(nitcad_analysis STATIC
  src/analysis/curve.cpp
  src/analysis/dc.cpp
  src/analysis/cv.cpp
  src/analysis/two_port.cpp
  src/analysis/compare.cpp)
add_library(NiTCAD::analysis ALIAS nitcad_analysis)
target_include_directories(nitcad_analysis PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/include")
target_link_libraries(nitcad_analysis PUBLIC NiTCAD::base NiTCAD::results)

add_executable(nitcad_analysis_test
  tests/analysis/curve_test.cpp
  tests/analysis/dc_test.cpp
  tests/analysis/cv_test.cpp
  tests/analysis/two_port_test.cpp
  tests/analysis/compare_test.cpp)
# compare_test saves and loads a sweep (Unit 60, XG2); the library itself does not depend on io.
target_link_libraries(nitcad_analysis_test PRIVATE NiTCAD::analysis NiTCAD::io Catch2::Catch2WithMain)
add_test(NAME analysis COMMAND nitcad_analysis_test)

# --- io layer (files: meshes, sweeps, checkpoints; Unit 29, approved 2026-10-09) ----------
add_library(nitcad_io STATIC
  src/io/record.cpp
  src/io/files.cpp
  src/io/device_file.cpp
  src/io/verify_report.cpp
  src/io/adapt_report.cpp
  src/io/learn_files.cpp)
add_library(NiTCAD::io ALIAS nitcad_io)
target_include_directories(nitcad_io PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/include")
target_link_libraries(nitcad_io PUBLIC NiTCAD::base NiTCAD::mesh NiTCAD::device NiTCAD::results)

add_executable(nitcad_io_test
  tests/io/record_test.cpp
  tests/io/files_test.cpp
  tests/io/origin_test.cpp
  tests/io/generated_test.cpp
  tests/io/device_file_test.cpp
  tests/io/provenance_test.cpp
  tests/io/run_files_test.cpp
  tests/io/rates_files_test.cpp)
# The record test reads the private encoding directly.
target_include_directories(nitcad_io_test PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/src/io")
target_link_libraries(nitcad_io_test PRIVATE NiTCAD::io Catch2::Catch2WithMain)
# Files written by earlier builds, which must keep loading (Unit 42, PG3).
target_compile_definitions(nitcad_io_test PRIVATE
  NITCAD_IO_FIXTURES="${CMAKE_CURRENT_SOURCE_DIR}/tests/io/fixtures")
add_test(NAME io COMMAND nitcad_io_test)

# --- render layer (the views: CPU scene, then drawing; Unit 25a, DECISIONS.md VR1-VR9, VQ8) ------
# HLSL compiled at build time with the SDK's dxc into headers of bytecode (VQ2).
find_program(NITCAD_DXC dxc
  HINTS "$ENV{WindowsSdkVerBinPath}/x64" "C:/Program Files (x86)/Windows Kits/10/bin/10.0.26100.0/x64"
  REQUIRED)
set(NITCAD_SHADER_DIR "${CMAKE_CURRENT_BINARY_DIR}/shaders")
set(NITCAD_SHADER_HEADERS "")
foreach(entry
    "scene mesh_vs vs_6_0" "scene opaque_ps ps_6_0" "scene transparent_ps ps_6_0"
    "scene line_vs vs_6_0" "scene line_ps ps_6_0" "scene background_ps ps_6_0"
    "scene shadow_vs vs_6_0" "scene shadow_ps ps_6_0"
    "post fullscreen_vs vs_6_0" "post composite_ps ps_6_0" "post resolve_ps ps_6_0")
  separate_arguments(parts NATIVE_COMMAND "${entry}")
  list(GET parts 0 file)
  list(GET parts 1 name)
  list(GET parts 2 profile)
  set(header "${NITCAD_SHADER_DIR}/${name}.h")
  add_custom_command(OUTPUT "${header}"
    COMMAND ${CMAKE_COMMAND} -E make_directory "${NITCAD_SHADER_DIR}"
    COMMAND "${NITCAD_DXC}" -nologo -WX -O3 -T ${profile} -E ${name} -Vn ${name}_bytecode
            -Fh "${header}" "${CMAKE_CURRENT_SOURCE_DIR}/src/render/shaders/${file}.hlsl"
    DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/src/render/shaders/${file}.hlsl"
    COMMENT "dxc ${file}.hlsl ${name}")
  list(APPEND NITCAD_SHADER_HEADERS "${header}")
endforeach()
add_library(nitcad_render STATIC
  src/render/color.cpp
  src/render/geometry.cpp
  src/render/scene.cpp
  src/render/vectors.cpp
  src/render/streamlines.cpp
  src/render/cut_line.cpp
  src/render/band_surface.cpp
  src/render/quality.cpp
  src/render/edges.cpp
  src/render/compare.cpp
  src/render/renderer.cpp
  src/render/png.cpp
  ${NITCAD_SHADER_HEADERS})
add_library(NiTCAD::render ALIAS nitcad_render)
target_include_directories(nitcad_render PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/include")
target_link_libraries(nitcad_render PUBLIC NiTCAD::base NiTCAD::mesh NiTCAD::results
  NiTCAD::analysis NiTCAD::device PRIVATE d3d12 dxgi d3d11 d2d1 dwrite windowscodecs ole32)
target_include_directories(nitcad_render PRIVATE "${NITCAD_SHADER_DIR}")

add_executable(nitcad_render_test
  tests/render/color_test.cpp
  tests/render/geometry_test.cpp
  tests/render/scene_test.cpp
  tests/render/vectors_test.cpp
  tests/render/iso_test.cpp
  tests/render/streamlines_test.cpp
  tests/render/arrows_test.cpp
  tests/render/clip_test.cpp
  tests/render/exploded_test.cpp
  tests/render/hidden_test.cpp
  tests/render/film_test.cpp
  tests/render/cut_line_test.cpp
  tests/render/band_surface_test.cpp
  tests/render/edges_test.cpp
  tests/render/axes3d_test.cpp
  tests/render/quality_test.cpp
  tests/render/compare_test.cpp
  tests/render/image_test.cpp
  tests/render/window_test.cpp)
# The image test solves its MOSFETs (tests may use any layer; render itself may not).
target_link_libraries(nitcad_render_test PRIVATE NiTCAD::render NiTCAD::solve Catch2::Catch2WithMain dxgi)
target_compile_definitions(nitcad_render_test PRIVATE
  NITCAD_RENDER_REFERENCES="${CMAKE_CURRENT_SOURCE_DIR}/tests/render/references")
nitcad_add_file_tests(render nitcad_render_test)
# The image file solves its 2D and 3D MOSFETs first (about 530 s in Debug), the longest entry: started
# first, so a run without ctest's timing record (a clean tree, CI) does not wait on it at the end.
set_tests_properties(render.image PROPERTIES COST 600)
# VG1: render's includes stay within base, mesh, results, analysis and device.
add_test(NAME render_layering
  COMMAND ${CMAKE_COMMAND} -DROOT=${CMAKE_CURRENT_SOURCE_DIR} -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/render/layering.cmake)

# --- solve layer (Newton, equilibrium and bias solves, sweeps, cancellation, progress) ---
add_library(nitcad_solve STATIC
  src/solve/equilibrium.cpp
  src/solve/density_gradient.cpp
  src/solve/bias.cpp
  src/solve/run_record.cpp
  src/solve/weighted_current.cpp
  src/solve/waveform.cpp
  src/solve/transient.cpp
  src/solve/small_signal.cpp
  src/solve/trace.cpp
  src/solve/provenance.cpp
  src/solve/adapt_indicators.cpp
  src/solve/adapt_transfer.cpp
  src/solve/adapt_adjoint.cpp
  src/solve/adapt_policy.cpp
  src/solve/adapt_derived.cpp
  src/solve/adapt.cpp
  src/solve/adapt_report.cpp
  src/solve/adapt_learn.cpp
  src/solve/adapt_learn_model.cpp)
add_library(NiTCAD::solve ALIAS nitcad_solve)
target_include_directories(nitcad_solve PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/include")
target_link_libraries(nitcad_solve PUBLIC
  NiTCAD::base NiTCAD::linalg NiTCAD::assemble NiTCAD::device NiTCAD::results)
# The build facts of a run's provenance (Unit 42; DECISIONS.md PV3), rewritten at every build by
# cmake/build_info.cmake but only when they change, so only provenance.cpp ever recompiles.
set(NITCAD_BUILD_INFO "${CMAKE_CURRENT_BINARY_DIR}/generated/NiTCAD/build_info.hpp")
add_custom_target(nitcad_build_info
  COMMAND "${CMAKE_COMMAND}" "-DSOURCE=${CMAKE_CURRENT_SOURCE_DIR}" "-DOUTPUT=${NITCAD_BUILD_INFO}"
    "-DGIT=${GIT_EXECUTABLE}" "-DVERSION=${PROJECT_VERSION}" "-DBUILD_TYPE=${CMAKE_BUILD_TYPE}"
    "-DCOMPILER=MSVC ${CMAKE_CXX_COMPILER_VERSION}"
    -P "${CMAKE_CURRENT_SOURCE_DIR}/cmake/build_info.cmake"
  BYPRODUCTS "${NITCAD_BUILD_INFO}"
  VERBATIM)
add_dependencies(nitcad_solve nitcad_build_info)
target_include_directories(nitcad_solve PRIVATE "${CMAKE_CURRENT_BINARY_DIR}/generated")

add_executable(nitcad_solve_test
  tests/solve/newton_test.cpp
  tests/solve/equilibrium_test.cpp
  tests/solve/bias_test.cpp
  tests/solve/quantum_confinement_test.cpp
  tests/solve/step_control_test.cpp
  tests/solve/sweep_test.cpp
  tests/solve/heavy_doping_test.cpp
  tests/solve/mos_test.cpp
  tests/solve/mosfet_test.cpp
  tests/solve/unstructured_test.cpp
  tests/solve/unstructured3d_test.cpp
  tests/solve/complex_convergence_test.cpp
  tests/solve/interface_pieces_accuracy_test.cpp
  tests/solve/coaxial3d_test.cpp
  tests/solve/field_mobility_test.cpp
  tests/solve/fermi_dirac_test.cpp
  tests/solve/heterojunction_test.cpp
  tests/solve/insulator_test.cpp
  tests/solve/transient_test.cpp
  tests/solve/transient_resume_test.cpp
  tests/solve/heavy_ion_test.cpp
  tests/solve/trace_resume_test.cpp
  tests/solve/small_signal_test.cpp
  tests/solve/impact_ionization_test.cpp
  tests/solve/sic_breakdown_test.cpp
  tests/solve/btbt_test.cpp
  tests/solve/electrothermal_test.cpp
  tests/solve/energy_balance_test.cpp
  tests/solve/restart_test.cpp
  tests/solve/weighted_current_test.cpp
  tests/solve/hole_mobility_test.cpp
  tests/solve/default_physics_test.cpp
  tests/solve/klaassen_test.cpp
  tests/solve/provenance_test.cpp
  tests/solve/rates_test.cpp
  tests/solve/process_memory.cpp
  tests/baseline/trace_listener.cpp)
# The solve tests also read their results through the analysis extractors (Unit 24 gates).
target_link_libraries(nitcad_solve_test PRIVATE NiTCAD::solve NiTCAD::analysis NiTCAD::io
  Catch2::Catch2WithMain)
# The 3D sliver stress test meshes perturbed lattices with the generator's Delaunay (Unit 16).
target_include_directories(nitcad_solve_test PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/src/mesh")
# Unit 62: the density-gradient start (QP9) is private to the solve layer; its test reads it.
target_include_directories(nitcad_solve_test PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/src/solve")
target_compile_definitions(nitcad_solve_test PRIVATE
  NITCAD_MKL_RUNTIME_PATH="${NITCAD_MKL_RUNTIME_PATH}"
  NITCAD_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}" NITCAD_GIT="${GIT_EXECUTABLE}"
  NITCAD_PROJECT_VERSION="${PROJECT_VERSION}")
nitcad_add_file_tests(solve nitcad_solve_test)
# Debug CI (4 cores, 150 minutes) ran past its limit on 4db99cd: solve.quantum_confinement took 6228 s and
# solve.energy_balance 2411 s in Debug. Release only, as the other slow gates; Debug reports them disabled.
if(NOT CMAKE_BUILD_TYPE STREQUAL "Release")
  set_tests_properties(solve.quantum_confinement solve.energy_balance PROPERTIES DISABLED TRUE)
endif()
# The 2D MOSFET gates (tests/solve/mosfet_test.cpp, hidden tag [.mosfet]) take about a minute in
# Release and far longer in Debug, so they run in the Release configuration only.
if(CMAKE_BUILD_TYPE STREQUAL "Release")
  # One ctest entry per case (solve_mosfet.<case>), so ctest -j spreads the gates over the cores;
  # the longest first (COST).
  catch_discover_tests(nitcad_solve_test TEST_SPEC "[mosfet]" TEST_PREFIX "solve_mosfet." DISCOVERY_MODE PRE_TEST
                       PROPERTIES COST 1000)
  # Likewise the slowest transient gates (tests/solve/transient_test.cpp, hidden tag [.transient]).
  add_test(NAME solve_transient COMMAND nitcad_solve_test "[transient]")
  # And the breakdown gates (tests/solve/impact_ionization_test.cpp, hidden tag [.breakdown]).
  add_test(NAME solve_breakdown COMMAND nitcad_solve_test "[breakdown]")
  # And the slow band-to-band gates (tests/solve/btbt_test.cpp, hidden tag [.btbt]).
  add_test(NAME solve_btbt COMMAND nitcad_solve_test "[btbt]")
  # And the device gates on generated 2D meshes (tests/solve/unstructured_test.cpp, [.unstructured]).
  add_test(NAME solve_unstructured COMMAND nitcad_solve_test "[unstructured]")
  # And the MLDA MOS-C gates (tests/solve/quantum_confinement_test.cpp, [.mlda]; Unit 47).
  add_test(NAME solve_mlda COMMAND nitcad_solve_test "[mlda]")
  # And the heavy-ion collection gates (tests/solve/heavy_ion_test.cpp, [.heavy_ion]; Unit 65).
  add_test(NAME solve_heavy_ion COMMAND nitcad_solve_test "[heavy_ion]")
endif()

# --- deck layer (the text input deck, its meaning and the batch runner; Unit 31) ----------
add_library(nitcad_deck STATIC
  src/deck/parameters.cpp
  src/deck/syntax.cpp
  src/deck/build.cpp
  src/deck/run.cpp
  src/deck/dimension_sweep.cpp)
add_library(NiTCAD::deck ALIAS nitcad_deck)
target_include_directories(nitcad_deck PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/include")
target_link_libraries(nitcad_deck PUBLIC NiTCAD::base NiTCAD::io NiTCAD::solve NiTCAD::analysis)

add_executable(nitcad_deck_test
  tests/deck/syntax_test.cpp
  tests/deck/build_test.cpp
  tests/deck/parameters_test.cpp
  tests/deck/dimension_sweep_test.cpp
  tests/deck/run_test.cpp
  tests/deck/analyses_test.cpp
  tests/deck/analyses_run_test.cpp
  tests/deck/units_test.cpp
  tests/deck/initial_test.cpp
  tests/deck/transient_restart_test.cpp
  tests/deck/surface_mobility_test.cpp
  tests/deck/trap_tunnelling_test.cpp
  tests/deck/total_dose_test.cpp
  tests/deck/schottky_test.cpp
  tests/deck/ga2o3_test.cpp
  tests/deck/sige_hbt_test.cpp
  tests/deck/polarization_test.cpp
  tests/deck/iii_v_test.cpp
  tests/deck/hemt_test.cpp
  tests/deck/quantum_confinement_test.cpp
  tests/deck/gate_tunnelling_test.cpp
  tests/deck/complex_finfet_test.cpp
  tests/deck/adapt_test.cpp
  tests/deck/cross_run_learning_test.cpp
  tests/deck/deck_compare_test.cpp
  tests/deck/solver_profile_test.cpp
  tests/deck/heavy_ion_test.cpp
  tests/solve/process_memory.cpp
  tests/baseline/trace_listener.cpp)
target_include_directories(nitcad_deck_test PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/src/deck")
# The plot tests read the images back (Unit 25a).
target_link_libraries(nitcad_deck_test PRIVATE NiTCAD::deck NiTCAD::render Catch2::Catch2WithMain)
# The run tests start the nitcad executable for the exit status and Ctrl+C-free paths.
add_dependencies(nitcad_deck_test nitcad)
target_compile_definitions(nitcad_deck_test PRIVATE
  NITCAD_CLI_PATH="$<TARGET_FILE:nitcad>"
  NITCAD_IO_FIXTURES="${CMAKE_CURRENT_SOURCE_DIR}/tests/io/fixtures"
  NITCAD_EXAMPLES_DIR="${CMAKE_CURRENT_SOURCE_DIR}/examples"
  NITCAD_DECKS_DIR="${CMAKE_CURRENT_SOURCE_DIR}/decks"
  NITCAD_MKL_RUNTIME_PATH="${NITCAD_MKL_RUNTIME_PATH}")
nitcad_add_file_tests(deck nitcad_deck_test)
# Unit 17c's two deck cases with derived goals run their adaptive loops several times: about 5.5 minutes in
# Release and 100 minutes in Debug, past the Debug job's budget (DECISIONS Unit 17c). Release only, hidden tag
# [.deck_adapt_derived], as the other slow gates.
if(CMAKE_BUILD_TYPE STREQUAL "Release")
  add_test(NAME deck.adapt_derived_release COMMAND nitcad_deck_test "[.deck_adapt_derived]")
endif()

# Adaptive refinement (Unit 17): indicators, transfer and the loop, on devices built from decks.
add_executable(nitcad_adapt_test
  tests/solve/adapt_indicators_test.cpp
  tests/solve/adapt_transfer_test.cpp
  tests/solve/adapt_loop_test.cpp
  tests/solve/adapt_adjoint_test.cpp
  tests/solve/adapt_goal_test.cpp
  tests/solve/adapt_policy_test.cpp
  tests/solve/adapt_intelligent_test.cpp
  tests/solve/adapt_learn_test.cpp
  tests/solve/adapt_derived_test.cpp
  tests/baseline/trace_listener.cpp)
# analysis: the derived goals' formulas held equal to dc.hpp's (Unit 17c, DG12).
target_link_libraries(nitcad_adapt_test PRIVATE NiTCAD::deck NiTCAD::analysis Catch2::Catch2WithMain)
nitcad_add_file_tests(adapt nitcad_adapt_test)
# adapt.adapt_derived took 2927 s in Debug CI on 4db99cd: Release only, as solve.quantum_confinement above.
if(NOT CMAKE_BUILD_TYPE STREQUAL "Release")
  set_tests_properties(adapt.adapt_derived PROPERTIES DISABLED TRUE)
endif()
# The adaptive gates on 2D MOSFETs (AC7 [.adapt_goal]; AC14, AC17 [.adapt_intelligent]): tens of
# seconds in Release, tens of minutes in Debug (AC13), so in the Release configuration only.
if(CMAKE_BUILD_TYPE STREQUAL "Release")
  add_test(NAME adapt_goal COMMAND nitcad_adapt_test "[adapt_goal]")
  add_test(NAME adapt_intelligent COMMAND nitcad_adapt_test "[adapt_intelligent]")
  # Unit 17c: DC6's moved window (15 s Release) and the DC3-DC5 gates (hidden tag [.derived_goals]).
  add_test(NAME adapt_derived_slow COMMAND nitcad_adapt_test "[.adapt_derived_slow]")
  # DR8: g_m's DC3/DC5 gate (2 min); V_T's and the swing's (24 and 11 min Release) are run by hand,
  # nitcad_adapt_test "[.derived_goals]": CI's Release job has a 60-minute limit.
  add_test(NAME adapt_derived_gm_gate COMMAND nitcad_adapt_test "[.derived_goals_ci]")
endif()
# The Lombardi device gates (tests/deck/surface_mobility_test.cpp, hidden tag [.lombardi]: MOSFET
# sweeps) run in the Release configuration only.
if(CMAKE_BUILD_TYPE STREQUAL "Release")
  catch_discover_tests(nitcad_deck_test TEST_SPEC "[lombardi]" TEST_PREFIX "deck_lombardi." DISCOVERY_MODE PRE_TEST
                       PROPERTIES COST 1000)
  # And the MLDA example gates (tests/deck/quantum_confinement_test.cpp, [.mlda]; Unit 47).
  add_test(NAME deck_mlda COMMAND nitcad_deck_test "[mlda]")
endif()

# --- verify/consistency: physical-consistency checks on results (Unit 55, TVR-1; DECISIONS 11.2, 11.6) ---
# Reads results, mesh and a plain-data device view only; never physics, assemble, solve, linalg or device
# (device's header includes physics). Its include graph is checked before it compiles (VR2) and again under
# ctest; tests/verify/consistency/header_boundary_test.cpp checks the transitive graph.
set(NITCAD_VERIFY_CONSISTENCY_ALLOWED "verify/consistency,verify/reference,results,mesh,base")
add_custom_command(
  OUTPUT "${CMAKE_BINARY_DIR}/verify_consistency_boundary.stamp"
  COMMAND ${CMAKE_COMMAND} -DROOT=${CMAKE_CURRENT_SOURCE_DIR} -DLAYER=consistency
          -DALLOWED=${NITCAD_VERIFY_CONSISTENCY_ALLOWED}
          -DSTAMP=${CMAKE_BINARY_DIR}/verify_consistency_boundary.stamp
          -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/verify/boundary.cmake
  DEPENDS tests/verify/boundary.cmake
          include/NiTCAD/verify/consistency/device_data.hpp
          include/NiTCAD/verify/consistency/checks.hpp
          src/verify/consistency/checks.cpp
  COMMENT "verify/consistency include boundary (VR2)")
add_custom_target(nitcad_verify_consistency_boundary
  DEPENDS "${CMAKE_BINARY_DIR}/verify_consistency_boundary.stamp")
add_library(nitcad_verify_consistency STATIC src/verify/consistency/checks.cpp)
add_library(NiTCAD::verify_consistency ALIAS nitcad_verify_consistency)
target_include_directories(nitcad_verify_consistency PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/include")
target_link_libraries(nitcad_verify_consistency PUBLIC NiTCAD::results NiTCAD::mesh NiTCAD::verify_reference)
add_dependencies(nitcad_verify_consistency nitcad_verify_consistency_boundary)

# --- verify/study (Unit 55 TVR-2, DECISIONS Unit 55 14): order studies against exact solutions; numbers only ---
add_library(nitcad_verify_study STATIC src/verify/study/study.cpp)
add_library(NiTCAD::verify_study ALIAS nitcad_verify_study)
target_include_directories(nitcad_verify_study PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/include")
target_link_libraries(nitcad_verify_study PUBLIC NiTCAD::mesh NiTCAD::verify_reference)
add_executable(nitcad_verify_study_test tests/verify/study/study_test.cpp)
target_link_libraries(nitcad_verify_study_test PRIVATE NiTCAD::verify_study Catch2::Catch2WithMain)
nitcad_add_file_tests(verify_study nitcad_verify_study_test)

# --- verify/benchmark: runs NiTCAD (the subject of the checks) and feeds the consistency layer ---
# The three TVB-32 decks embedded at build time (DECISIONS 11.13 RC-Q5), read by deck::parse.
set(NITCAD_VERIFY_DECKS examples/pn_diode_1d.deck decks/schottky_diode_1d.deck examples/moscap_cv.deck)
set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS ${NITCAD_VERIFY_DECKS})
set(_decks_header "// Generated by CMakeLists.txt from the TVB-32 decks; do not edit.\n#pragma once\n")
string(APPEND _decks_header "namespace NiTCAD::verify::benchmark::decks {\n")
foreach(_deck IN LISTS NITCAD_VERIFY_DECKS)
  file(READ "${CMAKE_CURRENT_SOURCE_DIR}/${_deck}" _text)
  get_filename_component(_name "${_deck}" NAME_WE)
  string(APPEND _decks_header "inline constexpr const char* ${_name} = R\"NITCADDECK(${_text})NITCADDECK\";\n")
endforeach()
string(APPEND _decks_header "}  // namespace NiTCAD::verify::benchmark::decks\n")
file(CONFIGURE OUTPUT "${CMAKE_BINARY_DIR}/generated/verify_decks.hpp" CONTENT "${_decks_header}" @ONLY)
add_library(nitcad_verify_benchmark STATIC src/verify/benchmark/device_data.cpp
  src/verify/benchmark/registry.cpp src/verify/benchmark/tvb01.cpp src/verify/benchmark/tvb02.cpp
  src/verify/benchmark/tvb03.cpp src/verify/benchmark/tvb04.cpp src/verify/benchmark/tvb07.cpp
  src/verify/benchmark/tvb09.cpp src/verify/benchmark/tvb14.cpp
  src/verify/benchmark/tvb11.cpp
  src/verify/benchmark/tvb12.cpp src/verify/benchmark/tvb32.cpp src/verify/benchmark/tvb06.cpp src/verify/benchmark/tvb05.cpp
  src/verify/benchmark/tvb15.cpp src/verify/benchmark/tvb16.cpp src/verify/benchmark/tvb17.cpp
  src/verify/benchmark/tvb18.cpp
  src/verify/benchmark/tvb10.cpp
  src/verify/benchmark/tvb19.cpp src/verify/benchmark/tvb13.cpp src/verify/benchmark/tvb27.cpp src/verify/benchmark/tvb20.cpp
  src/verify/benchmark/tvb31_common.cpp src/verify/benchmark/tvb31_band.cpp
  src/verify/benchmark/tvb31_mobility.cpp
  src/verify/benchmark/tvb31_recombination.cpp
  src/verify/benchmark/tvb31_statistics.cpp
  src/verify/benchmark/tvb31_generation.cpp
  src/verify/benchmark/tvb31_tunnelling.cpp
  src/verify/benchmark/tvb31_thermal.cpp
  src/verify/benchmark/tvb31_materials.cpp)
add_library(NiTCAD::verify_benchmark ALIAS nitcad_verify_benchmark)
target_include_directories(nitcad_verify_benchmark PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/include")
target_link_libraries(nitcad_verify_benchmark PUBLIC NiTCAD::device NiTCAD::verify_consistency NiTCAD::deck
  NiTCAD::io NiTCAD::physics NiTCAD::verify_study)
target_include_directories(nitcad_verify_benchmark PRIVATE "${CMAKE_BINARY_DIR}/generated")

add_executable(nitcad_verify_consistency_test
  tests/verify/consistency/header_boundary_test.cpp
  tests/verify/consistency/dc_checks_test.cpp
  tests/verify/consistency/gauss_test.cpp
  tests/verify/consistency/energy_test.cpp
  tests/verify/consistency/transient_test.cpp
  tests/verify/consistency/reciprocity_test.cpp
  tests/verify/consistency/passivity_test.cpp
  tests/verify/consistency/low_frequency_test.cpp
  tests/verify/consistency/limits_test.cpp
  tests/verify/consistency/symmetry_test.cpp
  tests/verify/consistency/decks_test.cpp)
target_link_libraries(nitcad_verify_consistency_test PRIVATE NiTCAD::verify_benchmark NiTCAD::deck
  Catch2::Catch2WithMain)
target_compile_definitions(nitcad_verify_consistency_test PRIVATE
  NITCAD_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}")
nitcad_add_file_tests(verify_consistency nitcad_verify_consistency_test)
add_test(NAME verify_consistency_boundary
  COMMAND ${CMAKE_COMMAND} -DROOT=${CMAKE_CURRENT_SOURCE_DIR} -DLAYER=consistency
          -DALLOWED=${NITCAD_VERIFY_CONSISTENCY_ALLOWED} -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/verify/boundary.cmake)

# TVB-01-03, the L0 device benchmarks of TVR-1 (DECISIONS 11.8): the code under test (base, physics,
# assemble's header-only Bernoulli function) against the independent references of verify/reference.
add_executable(nitcad_verify_benchmark_test
  tests/verify/benchmark/constants_test.cpp
  tests/verify/benchmark/bernoulli_test.cpp
  tests/verify/benchmark/fermi_dirac_test.cpp
  tests/verify/benchmark/registry_test.cpp
  tests/verify/benchmark/code_verification_test.cpp
  tests/verify/benchmark/tvb31_band_test.cpp
  tests/verify/benchmark/tvb31_mobility_test.cpp
  tests/verify/benchmark/tvb31_recombination_test.cpp
  tests/verify/benchmark/tvb31_statistics_test.cpp
  tests/verify/benchmark/tvb31_generation_test.cpp
  tests/verify/benchmark/tvb31_tunnelling_test.cpp
  tests/verify/benchmark/tvb31_thermal_test.cpp
  tests/verify/benchmark/tvb31_materials_test.cpp
  tests/verify/benchmark/tvb31_fast_test.cpp
  tests/verify/benchmark/device_theory_test.cpp
  tests/verify/benchmark/density_gradient_test.cpp)
target_link_libraries(nitcad_verify_benchmark_test PRIVATE NiTCAD::verify_benchmark
  Catch2::Catch2WithMain)
nitcad_add_file_tests(verify_benchmark nitcad_verify_benchmark_test)
# TVB-31's dense grids (the frozen outcomes of DECISIONS Unit 55 15.13-15.19) in the full tier, Release only: in
# Debug they took 89 s against MI-Q9's 8 s (15.20). Debug and Release both run the fast tier (tvb31_fast_test).
if(CMAKE_BUILD_TYPE STREQUAL "Release")
  add_test(NAME verify_benchmark.tvb31_full COMMAND nitcad_verify_benchmark_test "[tvb31_full]")
  # TVR-4's full-tier frozen outcomes (DECISIONS Unit 55 16.7, DT-Q9): TVB-05.
  add_test(NAME verify_benchmark.tvr4_full COMMAND nitcad_verify_benchmark_test "[tvr4_full]")
  # The diode reference's x-space check of its change of variable (DECISIONS Unit 55 16.31): 15 s in Debug.
  add_test(NAME verify.diode_profile COMMAND nitcad_verify_test "[.diode_profile]")
  # The Pao-Sah reference's bulk-ambiguity and conductance-identity cases (DECISIONS Unit 55 16.46): 1.5 s Release.
  add_test(NAME verify.pao_sah_release COMMAND nitcad_verify_test "[.pao_sah_release]")
  # TVR-4's Debug-heavy reference L0 cases (DECISIONS Unit 55 16.49, DT-Q45 A; CV-Q19's Debug budget): about 3 s
  # in Debug.
  add_test(NAME verify.tvr4_reference_release COMMAND nitcad_verify_test "[.tvr4_reference_release]")
endif()

# The full tier of TVR-2 (DECISIONS Unit 55 14.9): TVB-04's 3D tensor ladder to 64^3 with PARDISO, about 12 minutes on 6
# threads and 20 GB. Local only (owner ruling, option 1): opt in with NITCAD_VERIFY_FULL_TIER=ON in a Release build,
# and run it with `ctest -L full`. CI does not set it.
option(NITCAD_VERIFY_FULL_TIER "Register the local-only full-tier verification test (ctest label full)" OFF)
if(NITCAD_VERIFY_FULL_TIER AND CMAKE_BUILD_TYPE STREQUAL "Release")
  add_executable(nitcad_verify_full_test tests/verify/benchmark/code_verification_full_test.cpp)
  target_link_libraries(nitcad_verify_full_test PRIVATE NiTCAD::verify_benchmark Catch2::Catch2WithMain)
  target_compile_definitions(nitcad_verify_full_test PRIVATE NITCAD_MKL_RUNTIME_PATH="${NITCAD_MKL_RUNTIME_PATH}")
  add_test(NAME verify_full.tvb04 COMMAND nitcad_verify_full_test "[tvb04_full]")
  set_tests_properties(verify_full.tvb04 PROPERTIES LABELS full TIMEOUT 3600 RUN_SERIAL TRUE)
  add_test(NAME verify_full.tvb07 COMMAND nitcad_verify_full_test "[tvb07_full]")
  set_tests_properties(verify_full.tvb07 PROPERTIES LABELS full TIMEOUT 600)
  add_test(NAME verify_full.tvb09 COMMAND nitcad_verify_full_test "[tvb09_full]")
  set_tests_properties(verify_full.tvb09 PROPERTIES LABELS full TIMEOUT 600)
  add_test(NAME verify_full.tvb14 COMMAND nitcad_verify_full_test "[tvb14_full]")
  set_tests_properties(verify_full.tvb14 PROPERTIES LABELS full TIMEOUT 3600 RUN_SERIAL TRUE)
  # TVB-05's (h, tol) factorial at M = 512 (DECISIONS Unit 55 16.30), about 10 minutes.
  add_test(NAME verify_full.tvb05 COMMAND nitcad_verify_full_test "[tvb05_full]")
  set_tests_properties(verify_full.tvb05 PROPERTIES LABELS full TIMEOUT 1800)
  # TVB-19, linear transients (DECISIONS Unit 55 16.42), about 9 minutes.
  add_test(NAME verify_full.tvb19 COMMAND nitcad_verify_full_test "[tvb19_full]")
  set_tests_properties(verify_full.tvb19 PROPERTIES LABELS full TIMEOUT 1800)
  # TVB-20 and TVB-21, the long-channel MOSFET against Pao-Sah (DECISIONS Unit 55 16.46): the L ladder and the
  # factorial's h/2 mesh at 8 L0.
  add_test(NAME verify_full.tvb20 COMMAND nitcad_verify_full_test "[tvb20_full]")
  set_tests_properties(verify_full.tvb20 PROPERTIES LABELS full TIMEOUT 3600)
endif()

# The batch runner (`nitcad check|run <deck>`).
add_executable(nitcad src/cli/main.cpp src/cli/plot.cpp src/cli/verify.cpp src/cli/learn.cpp src/cli/compare.cpp app/icon/nitcad.rc)
target_link_libraries(nitcad PRIVATE NiTCAD::deck NiTCAD::render NiTCAD::verify_benchmark NiTCAD::analysis)
# `nitcad --version` names the build (Unit 42, PV6): a 40-digit revision, or unknown without git.
add_test(NAME cli_version COMMAND nitcad --version)
# Cross-machine comparison (Unit 60, XC4-XC5, XG3-XG4): each deck run here against the sweep the development machine
# wrote (tests/cross_machine/, regenerated only as DECISIONS Unit 60 XC6 says), compared by tolerances (6.8).
set(_xm ${CMAKE_CURRENT_SOURCE_DIR}/tests/cross_machine)
foreach(_deck pn_diode_1d mosfet_2d)
  add_test(NAME cross_machine_${_deck}
    COMMAND ${CMAKE_COMMAND} -DNITCAD=$<TARGET_FILE:nitcad> -DDECK=${CMAKE_CURRENT_SOURCE_DIR}/examples/${_deck}.deck
            -DREFERENCE=${_xm}/${_deck}.nitsweep -DWORK=${CMAKE_BINARY_DIR}/cross_machine/${_deck} -DEXPECT=0
            -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/cli/cross_machine.cmake)
endforeach()
# `nitcad compare` exit statuses (XG3): 4 for a changed input (the body doping doubled), 1 not comparable or unreadable,
# 64 usage, 0 a file against itself.
add_test(NAME compare_cli.differ
  COMMAND ${CMAKE_COMMAND} -DNITCAD=$<TARGET_FILE:nitcad> -DDECK=${CMAKE_CURRENT_SOURCE_DIR}/examples/pn_diode_1d.deck
          -DREFERENCE=${_xm}/pn_diode_1d.nitsweep -DWORK=${CMAKE_BINARY_DIR}/cross_machine/differ -DEXPECT=4
          "-DREPLACE_FROM=acceptor constant 1e16" "-DREPLACE_TO=acceptor constant 2e16"
          -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/cli/cross_machine.cmake)
foreach(_case
    "self|compare|${_xm}/pn_diode_1d.nitsweep|${_xm}/pn_diode_1d.nitsweep|0"
    "not_comparable|compare|${_xm}/pn_diode_1d.nitsweep|${_xm}/mosfet_2d.nitsweep|1"
    "unreadable|compare|${_xm}/pn_diode_1d.nitsweep|${_xm}/missing.nitsweep|1"
    "one_file|compare|${_xm}/pn_diode_1d.nitsweep|64"
    "bad_rtol|compare|${_xm}/pn_diode_1d.nitsweep|${_xm}/pn_diode_1d.nitsweep|--rtol|-1|64"
    "unknown_option|compare|${_xm}/pn_diode_1d.nitsweep|${_xm}/pn_diode_1d.nitsweep|--bogus|64")
  string(REPLACE "|" ";" _parts "${_case}")
  list(POP_FRONT _parts _name)
  list(POP_BACK _parts _expect)
  string(REPLACE ";" "|" _args "${_parts}")
  add_test(NAME compare_cli.${_name}
    COMMAND ${CMAKE_COMMAND} -DEXE=$<TARGET_FILE:nitcad> "-DARGS=${_args}" -DEXPECT=${_expect}
            -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/cli/verify_exit.cmake)
endforeach()
# The release tag check (Unit 60, RV5, XG5): it passes only for "v" + the version on a clean tree.
set(_rt ${CMAKE_CURRENT_SOURCE_DIR}/cmake/check_release_tag.cmake)
add_test(NAME release_tag.match COMMAND ${CMAKE_COMMAND} -DTAG=v1.2.3 -DVERSION=1.2.3 -DDIRTY=false -P ${_rt})
add_test(NAME release_tag.this_version
  COMMAND ${CMAKE_COMMAND} -DTAG=v${PROJECT_VERSION} -DROOT=${CMAKE_CURRENT_SOURCE_DIR} -DDIRTY=false -P ${_rt})
add_test(NAME release_tag.mismatch COMMAND ${CMAKE_COMMAND} -DTAG=v1.2.4 -DVERSION=1.2.3 -DDIRTY=false -P ${_rt})
add_test(NAME release_tag.no_v COMMAND ${CMAKE_COMMAND} -DTAG=1.2.3 -DVERSION=1.2.3 -DDIRTY=false -P ${_rt})
add_test(NAME release_tag.dirty COMMAND ${CMAKE_COMMAND} -DTAG=v1.2.3 -DVERSION=1.2.3 -DDIRTY=true -P ${_rt})
set_tests_properties(release_tag.mismatch release_tag.no_v release_tag.dirty PROPERTIES WILL_FAIL TRUE)
# `nitcad verify` (Unit 55 TVR-1, DECISIONS 11.7 and RC-Q6/RC-Q7): exit statuses (VR8) and reproducible reports (VR7).
add_executable(nitcad_verify_probe tests/cli/verify_probe.cpp src/cli/verify.cpp)
target_include_directories(nitcad_verify_probe PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/src/cli")
target_link_libraries(nitcad_verify_probe PRIVATE NiTCAD::verify_benchmark)
set(_vx ${CMAKE_CURRENT_SOURCE_DIR}/tests/cli/verify_exit.cmake)
set(_vr ${CMAKE_BINARY_DIR}/verify_cli)
foreach(_case
    "finding_is_0|$<TARGET_FILE:nitcad>|verify|--id|TVB-01|--report|${_vr}_tvb01.nvr|0|${_vr}_tvb01.nvr"
    "unknown_id|$<TARGET_FILE:nitcad>|verify|--id|TVB-99|64|"
    "unknown_tier|$<TARGET_FILE:nitcad>|verify|--tier|weekly|64|"
    "unknown_option|$<TARGET_FILE:nitcad>|verify|--bogus|x|64|"
    "unwritable_report|$<TARGET_FILE:nitcad>|verify|--id|TVB-03|--report|${_vr}_missing_dir/r.nvr|1|"
    "injected_fail|$<TARGET_FILE:nitcad_verify_probe>|verify|--id|TVB-TEST-FAIL|1|"
    "below_tier|$<TARGET_FILE:nitcad_verify_probe>|verify|--id|TVB-TEST-FULL|64|"
    "at_tier|$<TARGET_FILE:nitcad_verify_probe>|verify|--tier|full|--id|TVB-TEST-FULL|1|")
  string(REPLACE "|" ";" _parts "${_case}")
  list(POP_FRONT _parts _name _exe)
  list(POP_BACK _parts _report _expect)
  string(REPLACE ";" "|" _args "${_parts}")
  set(_extra "")
  if(_report)
    set(_extra "-DREPORT=${_report}")
  endif()
  add_test(NAME verify_cli.${_name}
    COMMAND ${CMAKE_COMMAND} -DEXE=${_exe} "-DARGS=${_args}" -DEXPECT=${_expect} ${_extra} -P ${_vx})
endforeach()
# VR7 through the CLI on TVB-01 and TVB-03 (owner ruling 2026-11-05, option A: TVB-32's two deck runs put the Debug
# verify run over §11.9's 60 s).
foreach(_id TVB-01 TVB-03)
  string(REPLACE "-" "" _short "${_id}")
  add_test(NAME verify_cli.reproducible_${_short}
    COMMAND ${CMAKE_COMMAND} -DEXE=$<TARGET_FILE:nitcad> "-DARGS=verify|--id|${_id}|--report|${_vr}_${_short}_r.nvr"
            -DEXPECT=0 -DREPORT=${_vr}_${_short}_r.nvr -DREPEAT_COMPARE=$<TARGET_FILE:nitcad_verify_probe> -P ${_vx})
endforeach()
set_tests_properties(cli_version PROPERTIES PASS_REGULAR_EXPRESSION
  "^nitcad ${PROJECT_VERSION} \\(revision ([0-9a-f]+|unknown)(, modified)?, ${CMAKE_BUILD_TYPE}, MSVC [0-9.]+, Eigen [0-9]")
# Unit 68 (MAD12, MAC6): the material registry from the command line.
add_test(NAME cli_materials COMMAND nitcad materials)
set_tests_properties(cli_materials PROPERTIES PASS_REGULAR_EXPRESSION "algaas +semiconductor +Al\\(x\\)Ga")
add_test(NAME cli_materials_one COMMAND nitcad materials algaas 0.3)
set_tests_properties(cli_materials_one PROPERTIES PASS_REGULAR_EXPRESSION
  "algaas: semiconductor.*source \\[1\\]: legacy materials\\.algaas.*eps_r = 12\\.12\n")
add_test(NAME cli_materials_suggest COMMAND nitcad materials silicn)
set_tests_properties(cli_materials_suggest PROPERTIES WILL_FAIL TRUE)
add_test(NAME cli_materials_unknown COMMAND nitcad materials unobtainium)
set_tests_properties(cli_materials_unknown PROPERTIES WILL_FAIL TRUE)
add_test(NAME cli_materials_metal COMMAND nitcad materials tin)
set_tests_properties(cli_materials_metal PROPERTIES PASS_REGULAR_EXPRESSION "tin: metal preset, work function 4.7 eV")

# --- app layer (the Windows application; Unit 26, DECISIONS.md VA1-VA9, AQ1-AQ4, WG1-WG8) ---------
# The logic, plain C++ under test (26-1): documents, the run controller, the workspace, view settings,
# the menus' deck sections, the per-user state.
add_library(nitcad_app STATIC
  src/app/dimensions.cpp
  src/app/new_device.cpp
  src/app/sweep_results.cpp
  src/app/lesson.cpp
  src/app/document.cpp
  src/app/run_controller.cpp
  src/app/workspace.cpp
  src/app/view_settings.cpp
  src/app/deck_sections.cpp
  src/app/app_state.cpp
  src/app/commands.cpp
  src/app/layout.cpp
  src/app/probe.cpp
  src/app/examples.cpp
  src/app/run_monitor.cpp
  src/app/console_log.cpp
  src/app/deck_vocabulary.cpp
  src/app/live_check.cpp
  src/app/compare.cpp
  src/app/integration.cpp
  src/app/geometry.cpp
  src/app/solid.cpp
  src/app/unlock.cpp
  src/app/solid_view.cpp
  src/app/modeller.cpp)
add_library(NiTCAD::app ALIAS nitcad_app)
target_include_directories(nitcad_app PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/include")
target_link_libraries(nitcad_app PUBLIC NiTCAD::deck NiTCAD::render NiTCAD::analysis NiTCAD::io)

add_executable(nitcad_app_test
  tests/app/document_test.cpp
  tests/app/run_controller_test.cpp
  tests/app/workspace_test.cpp
  tests/app/view_settings_test.cpp
  tests/app/deck_sections_test.cpp
  tests/app/app_state_test.cpp
  tests/app/commands_test.cpp
  tests/app/layout_test.cpp
  tests/app/probe_test.cpp
  tests/app/examples_test.cpp
  tests/app/run_monitor_test.cpp
  tests/app/console_log_test.cpp
  tests/app/deck_vocabulary_test.cpp
  tests/app/live_check_test.cpp
  tests/app/compare_test.cpp
  tests/app/integration_test.cpp
  tests/app/geometry_test.cpp
  tests/app/solid_test.cpp tests/app/solid_view_test.cpp tests/app/modeller_test.cpp
  tests/app/dimensions_test.cpp
  tests/app/library_test.cpp
  tests/app/new_device_test.cpp
  tests/app/sweep_results_test.cpp
  tests/app/lesson_test.cpp
  tests/app/lessons_test.cpp
  tests/app/unlock_test.cpp
  tests/app/guardrails_test.cpp)
target_link_libraries(nitcad_app_test PRIVATE NiTCAD::app Catch2::Catch2WithMain user32)
# The view tests compare the app's images with nitcad plot's (WG4's choices).
add_dependencies(nitcad_app_test nitcad)
target_compile_definitions(nitcad_app_test PRIVATE NITCAD_CLI_PATH="$<TARGET_FILE:nitcad>"
  NITCAD_EXAMPLES_DIR="${CMAKE_CURRENT_SOURCE_DIR}/examples"
  NITCAD_DECKS_DIR="${CMAKE_CURRENT_SOURCE_DIR}/decks"
  NITCAD_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}")
nitcad_add_file_tests(app nitcad_app_test)
# Debug CI ran past its 150-minute limit on bb96de8: app.solid had run 96 minutes unfinished (2817 s on
# b8d4c0a). Release only, as solve.quantum_confinement; Debug reports it disabled.
if(NOT CMAKE_BUILD_TYPE STREQUAL "Release")
  set_tests_properties(app.solid PROPERTIES DISABLED TRUE)
endif()
# The window (26-2): the main window, the view and the deck pane on Win32, in a library the window
# tests share with the executable.
add_library(nitcad_app_window STATIC
  src/app/win32.cpp
  src/app/viewport.cpp
  src/app/deck_pane.cpp
  src/app/main_window.cpp
  src/app/pages.cpp
  src/app/self_test.cpp
  src/app/geometry_page.cpp
  src/app/solid_page.cpp
  src/app/modeller_bar.cpp
  src/app/dimensions_panel.cpp
  src/app/new_device_dialog.cpp
  src/app/sweep_dialog.cpp
  src/app/guide_pane.cpp)
target_link_libraries(nitcad_app_window PUBLIC NiTCAD::app comctl32 comdlg32 shell32 ole32 user32 gdi32 dxgi dxguid dwmapi uxtheme advapi32 d2d1 dwrite)
# The start page lists the examples beside the executable, else the source tree's (26-3, VQ11).
target_compile_definitions(nitcad_app_window PRIVATE NITCAD_EXAMPLES_DIR="${CMAKE_CURRENT_SOURCE_DIR}/examples")
target_include_directories(nitcad_app_window PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/src/app")
# nitcad-app (AQ4): a separate GUI executable; the nitcad batch runner keeps no window code.
add_executable(nitcad-app WIN32 app/main.cpp app/icon/nitcad.rc)
target_link_libraries(nitcad-app PRIVATE nitcad_app_window)
add_executable(nitcad_app_window_test tests/app/window_test.cpp tests/app/self_test_test.cpp
  tests/app/analysis_window_test.cpp tests/app/hover_window_test.cpp tests/app/geometry_window_test.cpp
  tests/app/solid_window_test.cpp tests/app/solid_check_window_test.cpp tests/app/modeller_window_test.cpp
  tests/app/dimensions_window_test.cpp
  tests/app/new_device_window_test.cpp
  tests/app/sweep_window_test.cpp
  tests/app/guide_window_test.cpp
  tests/app/unlock_window_test.cpp
  tests/app/guardrails_window_test.cpp)
target_link_libraries(nitcad_app_window_test PRIVATE nitcad_app_window Catch2::Catch2WithMain dxgi dxguid)
target_compile_definitions(nitcad_app_window_test PRIVATE NITCAD_CLI_PATH="$<TARGET_FILE:nitcad>"
  NITCAD_APP_PATH="$<TARGET_FILE:nitcad-app>" NITCAD_EXAMPLES_DIR="${CMAKE_CURRENT_SOURCE_DIR}/examples")
# The self-test (WG4) runs nitcad-app and nitcad plot.
add_dependencies(nitcad_app_window_test nitcad-app nitcad)
nitcad_add_file_tests(app_window nitcad_app_window_test)
# app_window.modeller_window had run 68 minutes unfinished in the same Debug run (2649 s on b8d4c0a):
# Release only, as app.solid above.
if(NOT CMAKE_BUILD_TYPE STREQUAL "Release")
  set_tests_properties(app_window.modeller_window PROPERTIES DISABLED TRUE)
endif()
# The 3D MOSFET example's run and self-tests (WG8, WG4) take minutes in Debug: Release only, as the other
# slow gates (hidden tags [.examples3d] and [.selftest3d]).
if(CMAKE_BUILD_TYPE STREQUAL "Release")
  add_test(NAME app_examples_3d COMMAND nitcad_app_test "[examples3d]")
  add_test(NAME app_window_3d COMMAND nitcad_app_window_test "[selftest3d]")
  # Unit 26p (GU5): a guide step's sweep of the planar MOSFET and its report.
  add_test(NAME app_window_guide_run COMMAND nitcad_app_window_test "[.guide_run]")
  add_test(NAME app_lessons COMMAND nitcad_app_test "[.lessons]")  # every lesson's claim, about 10 minutes
endif()
# WG1 measures the UI thread's message loop against 100 ms, so these files run with no other test beside
# them: under ctest -j the self-test's loop stalled 494 and 611 ms and its solve ran at half speed.
# The frame-time gates likewise (SE5 on WARP, JG8's slowest frame): under ctest -j 6 on 8cfee95 the solid
# modeller's WARP orbit median ran 27.1 ms (7.95 alone) and the GPU's slowest move frame 16.5 ms (8.1 alone).
set_tests_properties(app.run_controller app_window.self_test app_window.analysis_window
  app_window.solid_window app_window.hover_window PROPERTIES RUN_SERIAL TRUE)
if(CMAKE_BUILD_TYPE STREQUAL "Release")
  set_tests_properties(app_window_3d PROPERTIES RUN_SERIAL TRUE)
endif()
# WG6: app includes every layer but physics and assemble (ARCHITECTURE.md 3).
add_test(NAME app_layering
  COMMAND ${CMAKE_COMMAND} -DROOT=${CMAKE_CURRENT_SOURCE_DIR} -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/app/layering.cmake)

# --- validation against published data (Unit 33; benchmarks/ decks) ----------------------
add_executable(nitcad_validation_test tests/validation/published_test.cpp
  tests/baseline/trace_listener.cpp)
target_link_libraries(nitcad_validation_test PRIVATE NiTCAD::deck Catch2::Catch2WithMain)
target_compile_definitions(nitcad_validation_test PRIVATE
  NITCAD_BENCHMARKS_DIR="${CMAKE_CURRENT_SOURCE_DIR}/benchmarks")
# The benchmarks solve many devices and pin measured gaps; they run in the Release configuration.
if(CMAKE_BUILD_TYPE STREQUAL "Release")
  add_test(NAME validation COMMAND nitcad_validation_test)
endif()

# --- Fuzzing (the release-fuzz preset) ----------------------------------------------
# libFuzzer through MSVC's /fsanitize=fuzzer, with ASan. The deck library carries the coverage
# instrumentation the fuzzer steers by; only the fuzz targets link libFuzzer (it supplies main).
# Run: nitcad_deck_syntax_fuzz <corpus dir> <seed dir>, e.g. a scratch corpus and decks/.
option(NITCAD_FUZZ "Build the libFuzzer targets (needs NITCAD_ASAN)" OFF)
if(NITCAD_FUZZ)
  if(NOT NITCAD_ASAN)
    message(FATAL_ERROR "NITCAD_FUZZ needs NITCAD_ASAN.")
  endif()
  target_compile_options(nitcad_deck PRIVATE /fsanitize=fuzzer)
  add_executable(nitcad_deck_syntax_fuzz tests/fuzz/deck_syntax_fuzz.cpp)
  target_compile_options(nitcad_deck_syntax_fuzz PRIVATE /fsanitize=fuzzer)
  target_link_libraries(nitcad_deck_syntax_fuzz PRIVATE NiTCAD::deck)
endif()

# --- Install layout (packaging/nitcad.iss) ------------------------------------------
# Everything flat in one folder: the app finds its examples beside the executable (VQ11).
# The vcpkg libraries are static (x64-windows-static-md); the MSVC runtime is copied app-local.
install(TARGETS nitcad nitcad-app RUNTIME DESTINATION .)
install(DIRECTORY examples/ DESTINATION examples)
install(FILES LICENSE README.md DESTINATION .)
set(CMAKE_INSTALL_SYSTEM_RUNTIME_DESTINATION .)
set(CMAKE_INSTALL_UCRT_LIBRARIES OFF)  # the UCRT ships with Windows 10 and later
include(InstallRequiredSystemLibraries)
