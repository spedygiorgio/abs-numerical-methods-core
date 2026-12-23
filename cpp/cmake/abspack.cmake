# The compiled library "abspack": C interface in include/abspack.h, sources in src/.
include(GNUInstallDirs)
include(CMakePackageConfigHelpers)

option(BUILD_SHARED_LIBS "build abspack as a shared library" ON)

# ---- BLAS ----------------------------------------------------------------------------------------
# AUTO: use a BLAS if CMake finds one, otherwise the built-in matrix product.
# To choose one: -DBLA_VENDOR=OpenBLAS (see the CMake module FindBLAS), or -DBLAS_LIBRARIES=<files>.
set(ABSPACK_BLAS AUTO CACHE STRING "use an external BLAS: AUTO, ON (required) or OFF")
set_property(CACHE ABSPACK_BLAS PROPERTY STRINGS AUTO ON OFF)
set(ABSPACK_HAVE_BLAS FALSE)
if(NOT ABSPACK_BLAS STREQUAL "OFF")
  set(BLA_SIZEOF_INTEGER 4)      # src/blas.cpp calls the usual BLAS with 32-bit integers
  if(NOT BLAS_LIBRARIES)
    if(ABSPACK_BLAS STREQUAL "AUTO")
      find_package(BLAS QUIET)
    else()
      find_package(BLAS REQUIRED)
    endif()
  endif()
  if(BLAS_LIBRARIES)
    set(ABSPACK_HAVE_BLAS TRUE)
    set(ABSPACK_BLAS_LIBRARIES ${BLAS_LIBRARIES} ${BLAS_LINKER_FLAGS})
  endif()
endif()
if(ABSPACK_HAVE_BLAS)
  message(STATUS "abspack: BLAS = ${ABSPACK_BLAS_LIBRARIES}")
else()
  message(STATUS "abspack: BLAS = built-in matrix product")
endif()

# ---- library ---------------------------------------------------------------------------------------
add_library(abspack src/abspack.cpp src/abspack_iterative.cpp src/kernels.cpp src/blas.cpp)
add_library(abspack::abspack ALIAS abspack)
target_include_directories(abspack PUBLIC
  $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/include>
  $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>)
target_compile_definitions(abspack PRIVATE ABSP_BUILDING)
if(NOT BUILD_SHARED_LIBS)
  target_compile_definitions(abspack PUBLIC ABSP_STATIC)
endif()
if(ABSPACK_HAVE_BLAS)
  # ABSLA_LEVEL2_EXTERNAL: also the header-only code compiled in the library uses the BLAS (absla/level2.hpp)
  target_compile_definitions(abspack PRIVATE ABSPACK_HAVE_BLAS ABSLA_LEVEL2_EXTERNAL)
  target_link_libraries(abspack PRIVATE ${ABSPACK_BLAS_LIBRARIES})
endif()
# SOVERSION = major version: programs keep working with every later 2.x library (docs/C_API.md).
set_target_properties(abspack PROPERTIES
  VERSION ${PROJECT_VERSION}
  SOVERSION ${PROJECT_VERSION_MAJOR}
  POSITION_INDEPENDENT_CODE ON
  CXX_VISIBILITY_PRESET hidden
  VISIBILITY_INLINES_HIDDEN ON)
# On Linux also hide the C++ standard library templates instantiated inside the library.
if(BUILD_SHARED_LIBS AND CMAKE_SYSTEM_NAME STREQUAL "Linux")
  target_link_options(abspack PRIVATE "LINKER:--version-script=${PROJECT_SOURCE_DIR}/abi/abspack.map")
  set_target_properties(abspack PROPERTIES LINK_DEPENDS ${PROJECT_SOURCE_DIR}/abi/abspack.map)
endif()

# ---- installation ----------------------------------------------------------------------------------
# Afterwards:  find_package(abspack 2)  and  target_link_libraries(... abspack::abspack)  with CMake,
# or  pkg-config --cflags --libs abspack.  The header-only core is installed as <absla/absla.hpp>.
install(TARGETS abspack EXPORT abspack-targets
  RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
  LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
  ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR})
install(FILES include/abspack.h DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
install(DIRECTORY include/absla DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
set(config_dir ${CMAKE_INSTALL_LIBDIR}/cmake/abspack)
install(EXPORT abspack-targets NAMESPACE abspack:: DESTINATION ${config_dir})
file(WRITE ${PROJECT_BINARY_DIR}/abspack-config.cmake
  "include(\${CMAKE_CURRENT_LIST_DIR}/abspack-targets.cmake)\n")
write_basic_package_version_file(${PROJECT_BINARY_DIR}/abspack-config-version.cmake
  COMPATIBILITY SameMajorVersion)
install(FILES ${PROJECT_BINARY_DIR}/abspack-config.cmake ${PROJECT_BINARY_DIR}/abspack-config-version.cmake
  DESTINATION ${config_dir})
configure_file(cmake/abspack.pc.in ${PROJECT_BINARY_DIR}/abspack.pc @ONLY)
install(FILES ${PROJECT_BINARY_DIR}/abspack.pc DESTINATION ${CMAKE_INSTALL_LIBDIR}/pkgconfig)
