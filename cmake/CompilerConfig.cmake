#-------------------------------------------------------------------
# Compilation flags
#-------------------------------------------------------------------

# Default build type: without one, the host code is compiled without optimisation (the CUDA code is not
# concerned, which hides the problem). Not for coverage, which needs unoptimised code, nor for the
# generators that choose the type at build time.
get_property(_multi_config GLOBAL PROPERTY GENERATOR_IS_MULTI_CONFIG)
if(NOT CMAKE_BUILD_TYPE AND NOT _multi_config AND NOT ENABLE_COVERAGE)
  message(STATUS "CMAKE_BUILD_TYPE not set, using Release")
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type: Debug, Release, RelWithDebInfo or MinSizeRel" FORCE)
endif()
unset(_multi_config)

# use kokkos native architecture instead of -march=native to avoid issues on mac arm systems.
set( Kokkos_ARCH_NATIVE ON CACHE BOOL "Enable Kokkos native architecture" FORCE )

# CC
if(DEFINED CMAKE_C_COMPILER)
  message(STATUS "The CMAKE_C_COMPILER is ${CMAKE_C_COMPILER}")
else()
  message(STATUS "CMAKE_C_COMPILER not set, letting CMake autodetect.")
endif()

if(CMAKE_CXX_COMPILER_ID MATCHES "NVHPC|PGI")
  set(CMAKE_C_FLAGS_RELEASE "-O3 -DNDEBUG -Mlarge_arrays -tp=native" CACHE STRING "")
  set(CMAKE_C_FLAGS_RELWITHDEBINFO "-g ${CMAKE_C_FLAGS_RELEASE}" CACHE STRING "" FORCE)
  set(CMAKE_C_FLAGS_DEBUG "-O0 -g -Mlarge_arrays" CACHE STRING "" FORCE)
else()
  set(CMAKE_C_FLAGS_RELEASE "-O3 -DNDEBUG -mtune=native" CACHE STRING "")
  set(CMAKE_C_FLAGS_RELWITHDEBINFO "-g ${CMAKE_C_FLAGS_RELEASE}" CACHE STRING "" FORCE)
  set(CMAKE_C_FLAGS_DEBUG "-O0 -g" CACHE STRING "" FORCE)
endif()

# C++
if(DEFINED CMAKE_CXX_COMPILER)
  message(STATUS "The CMAKE_CXX_COMPILER is ${CMAKE_CXX_COMPILER}")
else()
  message(STATUS "CMAKE_CXX_COMPILER not set, letting CMake autodetect.")
endif()

if(CMAKE_CXX_COMPILER_ID MATCHES "NVHPC|PGI")
  set(CMAKE_CXX_FLAGS_RELEASE "-O3 -DNDEBUG -Mlarge_arrays -tp=native" CACHE STRING "")
  set(CMAKE_CXX_FLAGS_RELWITHDEBINFO "-g ${CMAKE_CXX_FLAGS_RELEASE}" CACHE STRING "" FORCE)
  set(CMAKE_CXX_FLAGS_DEBUG "-O0 -g -Mlarge_arrays" CACHE STRING "" FORCE)
else()
  set(CMAKE_CXX_FLAGS_RELEASE "-O3 -DNDEBUG -mtune=native" CACHE STRING "")
  set(CMAKE_CXX_FLAGS_RELWITHDEBINFO "-g ${CMAKE_CXX_FLAGS_RELEASE}" CACHE STRING "" FORCE)
  set(CMAKE_CXX_FLAGS_DEBUG "-O0 -g" CACHE STRING "" FORCE)
endif()
set(CMAKE_CXX_STANDARD 17 CACHE STRING "" FORCE)
set(CMAKE_CXX_EXTENSIONS OFF CACHE BOOL "Disable gnu++ extensions" FORCE)

# CUDA
set(CMAKE_CUDA_HOST_COMPILER ${CMAKE_CXX_COMPILER} CACHE STRING "" FORCE)
set(CMAKE_CUDA_ARCHITECTURES native CACHE STRING "Auto-detect CUDA arch" FORCE)
set(CMAKE_CUDA_STANDARD 17 CACHE STRING "" FORCE)

# Coverage
option(ENABLE_COVERAGE "Enable code coverage instrumentation" OFF)

if(ENABLE_COVERAGE)
    if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang|AppleClang")
        message(STATUS "Coverage: Enabling GCC/Clang instrumentation")

        # Add coverage flags to all languages and linkers
        add_compile_options(--coverage)
        set(CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS} --coverage")
        set(CMAKE_SHARED_LINKER_FLAGS "${CMAKE_SHARED_LINKER_FLAGS} --coverage")

        # Crucial: Force -O0 for accurate line mapping.
        # Optimized code (-O2/-O3) confuses coverage reports.
        add_compile_options(-O0 -g)

    elseif(CMAKE_CXX_COMPILER_ID MATCHES "NVHPC|PGI")
        message(WARNING "Coverage: NVHPC may require specific flags (e.g., -Mprof=line)")
    endif()
endif()
