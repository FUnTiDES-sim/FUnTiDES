configure_file(
  ${CMAKE_CURRENT_SOURCE_DIR}/include/bench_config.h.in
  ${CMAKE_CURRENT_BINARY_DIR}/include/bench_config.h
  @ONLY
)

add_benchmark(bench_solver_fe_cartesian_struct_acoustic
 SOURCES
   src/bench_solver_fe_cartesian_struct_acoustic.cc
 INCLUDES
   ${CMAKE_CURRENT_SOURCE_DIR}/include
 LIBS
   fun_solver
   fun_model
   fun_discretization
   fun_acquisition
 THREADS
   1 2 4 8 16 32 64
 LABELS
   struct
   solver
)

add_benchmark(bench_solver_fe_cartesian_struct_elastic
 SOURCES
   src/bench_solver_fe_cartesian_struct_elastic.cc
 INCLUDES
   ${CMAKE_CURRENT_SOURCE_DIR}/include
 LIBS
   fun_solver
   fun_model
   fun_discretization
   fun_acquisition
 THREADS
   1 2 4 8 16 32 64
 LABELS
   struct
   solver
)


add_benchmark(bench_solver_fe_cartesian_unstruct_acoustic
 SOURCES
   src/bench_solver_fe_cartesian_unstruct_acoustic.cc
 INCLUDES
   ${CMAKE_CURRENT_SOURCE_DIR}/include
 LIBS
   fun_solver
   fun_model
   fun_discretization
   fun_acquisition
 THREADS
   1 2 4 8 16 32 64
 LABELS
   unstruct
   solver
)

add_benchmark(bench_solver_fe_cartesian_unstruct_elastic
 SOURCES
   src/bench_solver_fe_cartesian_unstruct_elastic.cc
 INCLUDES
   ${CMAKE_CURRENT_SOURCE_DIR}/include
 LIBS
   fun_solver
   fun_model
   fun_discretization
   fun_acquisition
 THREADS
   1 2 4 8 16 32 64
 LABELS
   unstruct
   solver
)

add_benchmark(bench_solver_acoustic
 SOURCES
   src/bench_acoustic_kernel.cc
 INCLUDES
   ${CMAKE_CURRENT_SOURCE_DIR}/include
 LIBS
   fun_solver
   fun_model
   fun_discretization
   fun_acquisition
 THREADS
   1
 LABELS
   unstruct
   solver
)

# Standalone C-PML elastic SEM proxy harness (not a Google Benchmark binary:
# the proxy runner invokes it as <binary> <param_file>). Built unconditionally
# like the other struct benchmarks.
#
# The harness instantiates SEMsolverElastic<1, MAKUTU, ...> in its own TU, so
# it does NOT need the pre-instantiated fun_solver library (104 generated TU
# that rebuild on every solver-header touch). It links only fun_model (real
# symbols) plus the header-only INTERFACE targets for the include paths, and
# adds the solver-impl include dirs explicitly. This keeps each ratchet build
# to a single TU instead of the whole fun_solver library.
# Both harnesses instantiate the whole solver header chain: sem_solver_data.h
# pulls in the traits of every physics unconditionally, and no target publishes
# src/solver/impl/common/include, so the list below is the union of what the
# chain needs and is shared by the two targets.
set(FUNTIDES_PML_BENCH_INCLUDES
  ${CMAKE_CURRENT_SOURCE_DIR}/include
  ${CMAKE_SOURCE_DIR}/src/acquisition/include
  ${CMAKE_SOURCE_DIR}/src/parallel/include
  ${CMAKE_SOURCE_DIR}/src/solver/impl/common/include
  ${CMAKE_SOURCE_DIR}/src/solver/impl/common/acoustic/include
  ${CMAKE_SOURCE_DIR}/src/solver/impl/common/elastic/include
  ${CMAKE_SOURCE_DIR}/src/solver/impl/sem/common/include
  ${CMAKE_SOURCE_DIR}/src/solver/impl/sem/acoustic/include
  ${CMAKE_SOURCE_DIR}/src/solver/impl/sem/elastic/include
)

add_executable(bench_solver_fe_cartesian_struct_elastic_pml
  src/bench_solver_fe_cartesian_struct_elastic_pml.cc
)
target_link_libraries(bench_solver_fe_cartesian_struct_elastic_pml
  PRIVATE
    fun_model
    fun_discretization_impl
    fun_solver_api
)
target_include_directories(bench_solver_fe_cartesian_struct_elastic_pml
  PRIVATE
    ${FUNTIDES_PML_BENCH_INCLUDES}
)
target_link_kokkos_if_enabled(bench_solver_fe_cartesian_struct_elastic_pml)
set_target_properties(bench_solver_fe_cartesian_struct_elastic_pml
  PROPERTIES
    RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/bin/benchmarks
)

# Acoustic counterpart of the harness above: same proxy protocol, same fixed
# mesh, but on the tensorial back-end so the GEMM-versus-team dispatch that the
# C-PML layer takes is the code path being measured.
add_executable(bench_solver_fe_cartesian_struct_acoustic_pml
  src/bench_solver_fe_cartesian_struct_acoustic_pml.cc
)
target_link_libraries(bench_solver_fe_cartesian_struct_acoustic_pml
  PRIVATE
    fun_model
    fun_discretization_impl
    fun_solver_api
)
target_include_directories(bench_solver_fe_cartesian_struct_acoustic_pml
  PRIVATE
    ${FUNTIDES_PML_BENCH_INCLUDES}
)
target_link_kokkos_if_enabled(bench_solver_fe_cartesian_struct_acoustic_pml)
set_target_properties(bench_solver_fe_cartesian_struct_acoustic_pml
  PROPERTIES
    RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/bin/benchmarks
)

# Same harness, same fixed problem, but on the makutu element implementation,
# which under C-PML always takes the flat kernel. On a device build that makes
# it the baseline the team kernel is measured against.
add_executable(bench_solver_fe_cartesian_struct_acoustic_pml_flat
  src/bench_solver_fe_cartesian_struct_acoustic_pml.cc
)
target_compile_definitions(bench_solver_fe_cartesian_struct_acoustic_pml_flat PRIVATE BENCH_PML_FLAT)
target_link_libraries(bench_solver_fe_cartesian_struct_acoustic_pml_flat
  PRIVATE
    fun_model
    fun_discretization_impl
    fun_solver_api
)
target_include_directories(bench_solver_fe_cartesian_struct_acoustic_pml_flat
  PRIVATE
    ${FUNTIDES_PML_BENCH_INCLUDES}
)
target_link_kokkos_if_enabled(bench_solver_fe_cartesian_struct_acoustic_pml_flat)
set_target_properties(bench_solver_fe_cartesian_struct_acoustic_pml_flat
  PROPERTIES
    RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/bin/benchmarks
)

# ---------------------------------------------------------------------------
# Regression harnesses: standalone executables (no google-benchmark). Each
# prints a metrics block (time_s=, finite=, ...) and writes the final field as
# raw float64 to the file passed as argv[1], so two runs are comparable field
# by field. The build stays non-O3: the SEM solver has a latent use-after-free
# that -O3 turns into a crash.
# ---------------------------------------------------------------------------
add_executable(proxy_sem_acoustic src/proxy_sem_acoustic.cc)
target_include_directories(proxy_sem_acoustic
  PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/include
    ${CMAKE_CURRENT_BINARY_DIR}/include
)
target_link_libraries(proxy_sem_acoustic
  PRIVATE
    fun_solver
    fun_model
    fun_discretization
    fun_acquisition
)
target_link_kokkos_if_enabled(proxy_sem_acoustic)
set_target_properties(proxy_sem_acoustic
  PROPERTIES
    RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/bin/benchmarks
)

add_executable(proxy_sem_elastic src/proxy_sem_elastic.cc)
target_include_directories(proxy_sem_elastic
  PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/include
    ${CMAKE_CURRENT_BINARY_DIR}/include
)
target_link_libraries(proxy_sem_elastic
  PRIVATE
    fun_solver
    fun_model
    fun_discretization
    fun_acquisition
)
target_link_kokkos_if_enabled(proxy_sem_elastic)
set_target_properties(proxy_sem_elastic
  PROPERTIES
    RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/bin/benchmarks
)

# TTI oracle: same fixed problem as proxy_sem_elastic, anisotropic tensors
# (initElasticityTensors(kTTI) + setAnisotropyType(kTTI)). Guards the TTI
# kernels the isotropic reference cannot see.
add_executable(proxy_sem_elastic_tti src/proxy_sem_elastic_tti.cc)
target_include_directories(proxy_sem_elastic_tti
  PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/include
    ${CMAKE_CURRENT_BINARY_DIR}/include
)
target_link_libraries(proxy_sem_elastic_tti
  PRIVATE
    fun_solver
    fun_model
    fun_discretization
    fun_acquisition
)
target_link_kokkos_if_enabled(proxy_sem_elastic_tti)
set_target_properties(proxy_sem_elastic_tti
  PROPERTIES
    RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/bin/benchmarks
)
