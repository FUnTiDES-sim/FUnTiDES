# Body of BENCHMARK_FOR_ALL_ORDERS: one instantiation per compiled solver order.
set(BENCH_FOR_ALL_ORDERS_BODY "")
foreach(_order IN LISTS TARGET_SOLVER_ORDER_LIST)
  string(APPEND BENCH_FOR_ALL_ORDERS_BODY
    " BENCHMARK_TEMPLATE_INSTANTIATE_F(FIXTURE, NAME, TYPE<${_order}>) CONFIG;")
endforeach()

configure_file(
  ${CMAKE_CURRENT_SOURCE_DIR}/include/bench_config.h.in
  ${CMAKE_CURRENT_BINARY_DIR}/include/bench_config.h
  @ONLY
)

if(COMPILE_ACOUSTIC)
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
endif()

if(COMPILE_ELASTIC)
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
endif()


if(COMPILE_ACOUSTIC)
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
endif()

if(COMPILE_ELASTIC)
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
endif()

if(COMPILE_ACOUSTIC)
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
endif()

# ---------------------------------------------------------------------------
# Regression harnesses: standalone executables (no google-benchmark). Each
# prints a metrics block (time_s=, finite=, ...) and writes the final field as
# raw float64 to the file passed as argv[1], so two runs are comparable field
# by field. The build stays non-O3: the SEM solver has a latent use-after-free
# that -O3 turns into a crash.
# ---------------------------------------------------------------------------
if(COMPILE_ACOUSTIC)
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
endif()

if(COMPILE_ELASTIC)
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
endif()

# TTI oracle: same fixed problem as proxy_sem_elastic, anisotropic tensors
# (initElasticityTensors(kTTI) + setAnisotropyType(kTTI)). Guards the TTI
# kernels the isotropic reference cannot see.
if(COMPILE_ELASTIC)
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
endif()
