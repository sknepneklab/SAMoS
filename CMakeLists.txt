# * *************************************************************
# *
# *   Soft Active Mater on Surfaces (SAMoS)
# *
# *   Python extension module built with nanobind.
# *
# *   Build with pip (recommended):
# *       pip install .
# *   or directly with CMake:
# *       cmake -S . -B build && cmake --build build -j
# *
# * **************************************************************

cmake_minimum_required(VERSION 3.18...3.31)
project(SAMoS LANGUAGES C CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_POSITION_INDEPENDENT_CODE ON)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Choose the type of build." FORCE)
  set_property(CACHE CMAKE_BUILD_TYPE PROPERTY STRINGS Debug Release MinSizeRel RelWithDebInfo)
endif()

option(SAMOS_USE_VTK "Enable VTP output (requires VTK)" ON)
option(SAMOS_USE_CGAL "Enable Delaunay triangulation for cell/tissue models (requires CGAL)" ON)
option(SAMOS_NATIVE_ARCH "Compile with -march=native (not portable)" OFF)
option(ENABLE_DOXYGEN "Build the Doxygen documentation" OFF)

# Make an active conda environment visible to find_package
if(DEFINED ENV{CONDA_PREFIX})
  list(APPEND CMAKE_PREFIX_PATH $ENV{CONDA_PREFIX})
endif()

# ---------------------------------------------------------------------------
# Python and nanobind
# ---------------------------------------------------------------------------
find_package(Python 3.8 REQUIRED COMPONENTS Interpreter Development.Module)
if(NOT nanobind_DIR)
  execute_process(
    COMMAND "${Python_EXECUTABLE}" -m nanobind --cmake_dir
    OUTPUT_STRIP_TRAILING_WHITESPACE OUTPUT_VARIABLE nanobind_DIR)
endif()
find_package(nanobind CONFIG REQUIRED)

# ---------------------------------------------------------------------------
# Dependencies
# ---------------------------------------------------------------------------
find_package(GSL REQUIRED)
find_package(ZLIB REQUIRED)

if(SAMOS_USE_VTK)
  find_package(VTK QUIET COMPONENTS CommonCore CommonDataModel IOXML)
  if(VTK_FOUND)
    message(STATUS "VTK ${VTK_VERSION} found: VTP output enabled.")
  else()
    message(STATUS "VTK not found: VTP output disabled.")
  endif()
endif()

if(SAMOS_USE_CGAL)
  find_package(CGAL QUIET)
  if(CGAL_FOUND)
    message(STATUS "CGAL ${CGAL_VERSION} found: triangulation support enabled.")
  else()
    message(STATUS "CGAL not found: triangulation support disabled.")
  endif()
endif()

# ---------------------------------------------------------------------------
# Sources
# ---------------------------------------------------------------------------
set(SAMOS_SOURCE_DIRS
  aligner aligner/external aligner/pair
  constraints dump integrators log messenger population
  potentials potentials/angle potentials/bond potentials/external potentials/pair
  simulation system utils)

set(SAMOS_SOURCES "")
set(SAMOS_INCLUDE_DIRS ${CMAKE_CURRENT_SOURCE_DIR}/src)
foreach(dir ${SAMOS_SOURCE_DIRS})
  file(GLOB _srcs CONFIGURE_DEPENDS ${CMAKE_CURRENT_SOURCE_DIR}/src/${dir}/*.cpp)
  list(APPEND SAMOS_SOURCES ${_srcs})
  list(APPEND SAMOS_INCLUDE_DIRS ${CMAKE_CURRENT_SOURCE_DIR}/src/${dir})
endforeach()

# All of SAMoS as a static library, so C++ tests or other front ends can link to it
add_library(samos_core STATIC ${SAMOS_SOURCES})
target_include_directories(samos_core PUBLIC ${SAMOS_INCLUDE_DIRS})
target_link_libraries(samos_core PUBLIC GSL::gsl GSL::gslcblas ZLIB::ZLIB)
target_compile_options(samos_core PUBLIC
  $<$<CONFIG:Release>:-O3 -funroll-loops -ffast-math>
  $<$<CONFIG:Debug>:-O0 -g3 -Wall>)
if(SAMOS_NATIVE_ARCH)
  target_compile_options(samos_core PUBLIC -march=native)
endif()
if(VTK_FOUND)
  target_compile_definitions(samos_core PUBLIC HAS_VTK)
  target_link_libraries(samos_core PUBLIC ${VTK_LIBRARIES})
endif()
if(CGAL_FOUND)
  # CGAL pulls in Boost headers; old Boost versions still use std::unary_function (removed in C++17)
  target_compile_definitions(samos_core PUBLIC HAS_CGAL BOOST_NO_CXX98_FUNCTION_BASE _LIBCPP_ENABLE_CXX17_REMOVED_UNARY_BINARY_FUNCTION)
  target_link_libraries(samos_core PUBLIC CGAL::CGAL)
endif()

# Python extension samos._samos
file(GLOB SAMOS_BINDING_SOURCES CONFIGURE_DEPENDS ${CMAKE_CURRENT_SOURCE_DIR}/src/python/*.cpp)
nanobind_add_module(_samos NB_STATIC ${SAMOS_BINDING_SOURCES})
target_link_libraries(_samos PRIVATE samos_core)

if(VTK_FOUND)
  vtk_module_autoinit(TARGETS _samos MODULES ${VTK_LIBRARIES})
endif()

# ---------------------------------------------------------------------------
# Install (used by scikit-build-core when building the wheel)
# ---------------------------------------------------------------------------
if(DEFINED SKBUILD_PLATLIB_DIR)
  set(SAMOS_PY_INSTALL_DIR ${SKBUILD_PLATLIB_DIR}/samos)
else()
  set(SAMOS_PY_INSTALL_DIR samos)
endif()
# Keep the paths to external shared libraries (VTK, GSL, ...) in the installed module
set_target_properties(_samos PROPERTIES INSTALL_RPATH_USE_LINK_PATH ON)
install(TARGETS _samos LIBRARY DESTINATION ${SAMOS_PY_INSTALL_DIR})

# For in-tree development: copy the compiled module next to the Python sources
# so that `PYTHONPATH=<repo>/python python script.py` works after `cmake --build`.
option(SAMOS_COPY_TO_SOURCE "Copy the built extension into python/samos" OFF)
if(SAMOS_COPY_TO_SOURCE)
  add_custom_command(TARGET _samos POST_BUILD
    COMMAND ${CMAKE_COMMAND} -E copy $<TARGET_FILE:_samos> ${CMAKE_CURRENT_SOURCE_DIR}/python/samos/)
endif()

if(ENABLE_DOXYGEN)
  add_subdirectory(doc)
endif()

include(CTest)
if(BUILD_TESTING)
  add_test(NAME python_tests
    COMMAND ${Python_EXECUTABLE} -m pytest -q ${CMAKE_CURRENT_SOURCE_DIR}/tests)
  set_tests_properties(python_tests PROPERTIES
    ENVIRONMENT "PYTHONPATH=${CMAKE_CURRENT_SOURCE_DIR}/python")
endif()
