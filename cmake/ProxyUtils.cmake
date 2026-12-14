#-------------------------------------------------------------------
# Proxy app related functions
#-------------------------------------------------------------------

function(print_configuration_summary)
  message(STATUS "")
  message(STATUS "====== PROXY CONFIGURATION SUMMARY ======")
  message(STATUS "")

  message(STATUS "Physics:")
  message(STATUS "  COMPILE_ACOUSTIC:       ${COMPILE_ACOUSTIC}")
  message(STATUS "  COMPILE_ELASTIC:        ${COMPILE_ELASTIC}")
  message(STATUS "  COMPILE_ACOUSTOELASTIC: ${COMPILE_ACOUSTOELASTIC}")
  message(STATUS "")

  message(STATUS "Discretization Methods:")
  message(STATUS "  COMPILE_SEM:          ${COMPILE_SEM}")
  message(STATUS "  COMPILE_DG:           ${COMPILE_DG}")
  message(STATUS "  COMPILE_DG_SEM:       ${COMPILE_DG_SEM}")
  message(STATUS "  COMPILE_DG_PADAPTIVE: ${COMPILE_DG_PADAPTIVE}")
  message(STATUS "")

  message(STATUS "Python Wrapping:")
  message(STATUS "  ENABLE_PYWRAP:        ${ENABLE_PYWRAP}")
  message(STATUS "")

  message(STATUS "Coverage")
  message(STATUS "  ENABLE_COVERAGE:      ${ENABLE_COVERAGE}")
  message(STATUS "")

  message(STATUS "MPI Options:")
  message(STATUS "  USE_MPI:              ${USE_MPI}")
  message(STATUS "")

  message(STATUS "Order generation:")
  message(STATUS "  Solver orders:        ${TARGET_SOLVER_ORDER_LIST}")
  message(STATUS "  Gradient:             ${MAX_DIFFERENTIATOR_ORDER}")
  message(STATUS "")

  message(STATUS "Build Options:")
  message(STATUS "  CMAKE_BUILD_TYPE:     ${CMAKE_BUILD_TYPE}")
  message(STATUS "  BUILD_SHARED_LIBS:    ${BUILD_SHARED_LIBS}")
  message(STATUS "  FUNTIDES_ENABLE_TESTS: ${FUNTIDES_ENABLE_TESTS}")
  message(STATUS "  CMAKE_INSTALL_PREFIX: ${CMAKE_INSTALL_PREFIX}")
  message(STATUS "")
  message(STATUS "==========================================")
  message(STATUS "")
endfunction()

# Installs the headers of a source directory into include/funtides/<component>.
# All the headers of a component land in the same flat directory, which is the
# include path exported by the component targets.
function(install_funtides_headers component directory)
  install(DIRECTORY ${directory}/
          DESTINATION include/funtides/${component}
          FILES_MATCHING PATTERN "*.h")
endfunction()
