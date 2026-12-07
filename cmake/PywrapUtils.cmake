#-------------------------------------------------------------------
# Python wrapping related functions
#-------------------------------------------------------------------

# fix warning yield when install path is ./python
if(POLICY CMP0177)
    cmake_policy(SET CMP0177 NEW)
endif()

function(configure_python_module target_name)
  set_target_properties(${target_name} PROPERTIES INTERPROCEDURAL_OPTIMIZATION FALSE)
  set_target_properties(${target_name} PROPERTIES POSITION_INDEPENDENT_CODE TRUE)

  # set rpath to find funtides shared libraries at runtime
  set_target_properties(${target_name} PROPERTIES
    INSTALL_RPATH "$ORIGIN/../../lib64;$ORIGIN/../../lib"
    BUILD_WITH_INSTALL_RPATH TRUE
  )
endfunction()

function(install_pyfuntides_package)
  # Set install directory for pyfuntides
  set(PYFUNTIDES_INSTALL_DIR "${CMAKE_INSTALL_PYTHONDIR}/pyfuntides")

  # Install libraries from input targets into the directory
  install(TARGETS ${ARGV}
    LIBRARY DESTINATION ${PYFUNTIDES_INSTALL_DIR}
    ARCHIVE DESTINATION ${PYFUNTIDES_INSTALL_DIR}
    RUNTIME DESTINATION ${PYFUNTIDES_INSTALL_DIR}
  )

  # Empty __init__.py to make it a Python package
  set(_init_py "${CMAKE_CURRENT_BINARY_DIR}/pyfuntides_init/__init__.py")
  file(WRITE "${_init_py}" "")
  install(FILES "${_init_py}" DESTINATION ${PYFUNTIDES_INSTALL_DIR})

  # Pure Python modules of the package (pyfuntides.views: explicit host <-> device copies)
  file(GLOB _pyfuntides_py "${PROJECT_SOURCE_DIR}/src/python/pyfuntides/*.py")
  install(FILES ${_pyfuntides_py} DESTINATION ${PYFUNTIDES_INSTALL_DIR})
endfunction()
