# SEM method tree: the physics-generic skeleton in common/ and one
# subdirectory per physics. Every physics directory is always added, because
# the SEM core includes all physics headers; only its explicit instantiations
# in <physics>/src/makutu depend on COMPILE_<PHYSICS>. The library target is
# declared in impl/CMakeLists.txt.
add_subdirectory(common)
add_subdirectory(acoustic)
add_subdirectory(elastic)
add_subdirectory(acoustoelastic)
if(COMPILE_ACOUSTIC)
  add_subdirectory(acoustic/src/makutu)
endif()
if(COMPILE_ELASTIC)
  add_subdirectory(elastic/src/makutu)
endif()
if(COMPILE_ACOUSTOELASTIC)
  add_subdirectory(acoustoelastic/src/makutu)
endif()
