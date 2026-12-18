# Copyright (c) 2023-2026, The Neko-TOP Authors
# All rights reserved.
#
# Redistribution and use in source and binary forms, with or without
# modification, are permitted provided that the following conditions
# are met:
#
#   * Redistributions of source code must retain the above copyright
#     notice, this list of conditions and the following disclaimer.
#
#   * Redistributions in binary form must reproduce the above
#     copyright notice, this list of conditions and the following
#     disclaimer in the documentation and/or other materials provided
#     with the distribution.
#
#   * Neither the name of the authors nor the names of its
#     contributors may be used to endorse or promote products derived
#     from this software without specific prior written permission.
#
# THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
# "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
# LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS
# FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE
# COPYRIGHT OWNER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT,
# INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING,
# BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES;
# LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
# CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT
# LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN
# ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
# POSSIBILITY OF SUCH DAMAGE.
#
# ============================================================================ #
# Neko-TOP: Neko Topology Optimization Package
# ============================================================================ #
# CMakeLists.txt for Neko-TOP
cmake_minimum_required(VERSION 3.21)

# Define the list of available build types and default to Release
set(CMAKE_BUILD_TYPE "Release" CACHE STRING "Choose the type of build")
set_property(CACHE CMAKE_BUILD_TYPE PROPERTY STRINGS
    Debug
    Release
    Testing
)
# ============================================================================ #
# Setup the project
# ============================================================================ #

project(Neko-TOP VERSION 0.0.1 LANGUAGES Fortran)

# Set language standards
set(CMAKE_Fortran_STANDARD 2008)
set(CMAKE_Fortran_PREPROCESS ON)

# ............................................................................ #
# Include the utility functions
list(APPEND CMAKE_MODULE_PATH ${CMAKE_CURRENT_SOURCE_DIR}/cmake)
include(NekoTopUtilities)

# ............................................................................ #
# Options

# Assign default values to options
option(BUILD_EXAMPLES "Build the examples" OFF)
option(BUILD_DOCS "Build documentation" OFF)
option(BUILD_TESTING "Build the tests" OFF)
option(ONLY_DOCS "Only build the documentation" OFF)

# Register the validation tests, which reproduce published results and take
# hours (see tests/regression/borrvall_rugby_ball). Requires BUILD_TESTING.
option(NEKO_TOP_VALIDATION_TESTS "Register the long validation tests" OFF)

# Enable runtime checks: AUTO (default), ON, or OFF. AUTO enables runtime checks
# during Debug builds.
set(NEKO_TOP_RUNTIME_CHECKS "AUTO" CACHE STRING
    "Enable runtime checks: AUTO (default), ON, or OFF")
set_property(CACHE NEKO_TOP_RUNTIME_CHECKS PROPERTY STRINGS AUTO ON OFF)

# ============================================================================ #
# Documentation
# ============================================================================ #

# Add the documentation target to ALL if we have "BUILD_DOCS" enabled
add_subdirectory(${CMAKE_CURRENT_SOURCE_DIR}/documentation)
if (ONLY_DOCS)
    return()
endif()

# ============================================================================ #
# Setup External Libraries
# ============================================================================ #
# Check for the required libraries.
find_package(BLAS QUIET)
find_package(LAPACK QUIET)

# Check for the optional libraries.
find_package(MPI REQUIRED)

# We need PKG Config to find the JSON-Fortran and Neko libraries
find_package(PkgConfig REQUIRED)

# Check that the MPI Fortran 2008 module is available
if (NOT MPI_Fortran_HAVE_F08_MODULE)
    message(FATAL_ERROR "MPI Fortran 2008 module is required for Neko-TOP.")
endif()
include_directories(${MPI_Fortran_INCLUDE_DIRS})
include_directories(${MPI_Fortran_MODULE_DIR})

# Set the default external directory
if (DEFINED ENV{EXTERNAL_DIR})
    set(EXTERNAL_DIR $ENV{EXTERNAL_DIR})
else()
    set(EXTERNAL_DIR ${CMAKE_CURRENT_SOURCE_DIR}/external)
endif()

# ............................................................................ #
# Setup of JSON-Fortran

# Set the proper paths for the JSON_FORTRAN_DIR directory
reset_cache_if_env_changed(JSON_FORTRAN_DIR JSON_FORTRAN_DIR)
if (DEFINED ENV{JSON_FORTRAN_DIR} AND IS_ABSOLUTE $ENV{JSON_FORTRAN_DIR})
    set(JSON_FORTRAN_DIR $ENV{JSON_FORTRAN_DIR} CACHE STRING
        "Path to the JSON-Fortran installation")
elseif(DEFINED ENV{JSON_FORTRAN_DIR})
    set(JSON_FORTRAN_DIR ${EXTERNAL_DIR}/$ENV{JSON_FORTRAN_DIR}
        CACHE STRING "Path to the JSON-Fortran installation")
else()
    set(JSON_FORTRAN_DIR ${EXTERNAL_DIR}/json-fortran
        CACHE STRING "Path to the JSON-Fortran installation")
endif()

set(CMAKE_PREFIX_PATH ${JSON_FORTRAN_DIR} ${CMAKE_PREFIX_PATH})
prepend_pkg_config_path("${JSON_FORTRAN_DIR}")

# Find the JSON-Fortran library
force_pkg_config_recheck_on_prefix_change(json-fortran "${JSON_FORTRAN_DIR}")
pkg_check_modules(json-fortran REQUIRED IMPORTED_TARGET json-fortran)
# Recorded for the installed package configuration
pkg_get_variable(JSON_FORTRAN_PC_DIR json-fortran pcfiledir)
restore_pkg_config_path()

# ............................................................................ #
# Optional ADIOS2 support
#
# Enabled by ADIOS2_DIR (environment or cache): a prefix holding
# bin/adios2-config, taken under EXTERNAL_DIR when relative. The Neko found
# below must have been built with ADIOS2 too; that is checked after the Neko
# lookup.

set(HAVE_ADIOS2 FALSE CACHE INTERNAL "Neko-TOP ADIOS2 support disabled")

reset_cache_if_env_changed(ADIOS2_DIR ADIOS2_DIR)
if (NOT "$ENV{ADIOS2_DIR}" STREQUAL "")
    set(ADIOS2_DIR $ENV{ADIOS2_DIR} CACHE STRING
        "Path to the ADIOS2 installation")
endif()

if(ADIOS2_DIR)
    if (NOT IS_ABSOLUTE "${ADIOS2_DIR}")
        set(ADIOS2_DIR ${EXTERNAL_DIR}/${ADIOS2_DIR}
            CACHE STRING "Path to the ADIOS2 installation" FORCE)
    endif()

    # Search again on every configure, so a changed ADIOS2_DIR is honoured.
    unset(ADIOS2_CONFIG_EXECUTABLE CACHE)
    find_program(ADIOS2_CONFIG_EXECUTABLE
        NAMES adios2-config
        HINTS ${ADIOS2_DIR}/bin
        NO_DEFAULT_PATH
    )

    if(NOT ADIOS2_CONFIG_EXECUTABLE)
        message(FATAL_ERROR "ADIOS2 support was requested, but adios2-config "
            "was not found in ${ADIOS2_DIR}/bin.")
    endif()

    # Interface target to collect all C++/ADIOS2 deps needed by libneko.
    add_library(neko_cxx_support INTERFACE)
    set(HAVE_ADIOS2 TRUE CACHE INTERNAL "Neko-TOP ADIOS2 support enabled")
    add_compile_definitions(HAVE_ADIOS2=1)

    message(STATUS "Found adios2-config: ${ADIOS2_CONFIG_EXECUTABLE}")
    enable_language(C CXX)

    execute_process(
        COMMAND ${ADIOS2_CONFIG_EXECUTABLE} --cxx-libs
        OUTPUT_VARIABLE ADIOS2_CXX_LIBS
        OUTPUT_STRIP_TRAILING_WHITESPACE
    )
    if(ADIOS2_CXX_LIBS)
        message(STATUS "ADIOS2 C++ libs: ${ADIOS2_CXX_LIBS}")
        separate_arguments(ADIOS2_CXX_LIBS)
        target_link_libraries(neko_cxx_support INTERFACE ${ADIOS2_CXX_LIBS})
    endif()

    # MPI C++ and the standard C++ runtime are needed by Neko's ADIOS2 code.
    find_package(MPI REQUIRED COMPONENTS CXX)
    target_link_libraries(neko_cxx_support INTERFACE MPI::MPI_CXX stdc++)

    # Some MPI wrappers (e.g., mpifort) do not link libmpi_cxx automatically.
    # Add it explicitly when available so libneko's C++ MPI symbols resolve.
    find_library(MPI_CXX_LIB NAMES mpi_cxx)
    if(MPI_CXX_LIB)
        target_link_libraries(neko_cxx_support INTERFACE ${MPI_CXX_LIB})
    endif()
else()
    message(STATUS "ADIOS2_DIR not set; ADIOS2 support disabled.")
endif()

# ............................................................................ #
# Setup of the Neko library

# Set the proper paths for the NEKO_DIR
reset_cache_if_env_changed(NEKO_DIR NEKO_DIR)
if (DEFINED ENV{NEKO_DIR} AND IS_ABSOLUTE $ENV{NEKO_DIR})
    set(NEKO_DIR $ENV{NEKO_DIR} CACHE STRING
        "Path to the Neko installation")
elseif(DEFINED ENV{NEKO_DIR})
    set(NEKO_DIR ${EXTERNAL_DIR}/$ENV{NEKO_DIR}
        CACHE STRING "Path to the Neko installation")
else()
    set(NEKO_DIR ${EXTERNAL_DIR}/neko
        CACHE STRING "Path to the Neko installation")
endif()

set(CMAKE_PREFIX_PATH ${NEKO_DIR} ${CMAKE_PREFIX_PATH})
prepend_pkg_config_path("${NEKO_DIR}")

# Find the Neko library
force_pkg_config_recheck_on_prefix_change(neko "${NEKO_DIR}")
pkg_check_modules(neko REQUIRED IMPORTED_TARGET neko)
pkg_get_variable(DEVICE_TYPE neko backend)
# Recorded for the installed package configuration
pkg_get_variable(NEKO_PC_DIR neko pcfiledir)
restore_pkg_config_path()

# The POD state recovery streams through Neko's ADIOS2 data streamer, so with
# ADIOS2 enabled Neko must have been built with ADIOS2 as well; the mismatch
# otherwise builds and then hangs at run time. Neko compiles its ADIOS2 code
# (io/nek_adios2.cpp) into libneko.a only when its configure found ADIOS2, so
# look for that object in the archive, or, without an archive, for an ADIOS2
# library (-ladios2_* or .../libadios2_*) in neko.pc's Libs; a bare "adios2"
# would also match directory names.
if (HAVE_ADIOS2)
    set(_neko_has_adios2 FALSE)
    set(_neko_adios2_evidence "")
    foreach (_neko_lib_dir IN LISTS neko_LIBRARY_DIRS)
        if (EXISTS "${_neko_lib_dir}/libneko.a")
            set(_neko_adios2_evidence "${_neko_lib_dir}/libneko.a")
            execute_process(
                COMMAND ${CMAKE_AR} t "${_neko_lib_dir}/libneko.a"
                OUTPUT_VARIABLE _neko_objects
                RESULT_VARIABLE _neko_ar_result
                ERROR_QUIET
            )
            if (_neko_ar_result EQUAL 0 AND _neko_objects MATCHES "nek_adios2")
                set(_neko_has_adios2 TRUE)
            endif()
            break()
        endif()
    endforeach()
    if (NOT _neko_adios2_evidence)
        set(_neko_adios2_evidence "the Libs of neko.pc")
        if ("${neko_LDFLAGS}" MATCHES "(-l|/lib)adios2_")
            set(_neko_has_adios2 TRUE)
        endif()
    endif()

    if (NOT _neko_has_adios2)
        message(FATAL_ERROR "ADIOS2_DIR is set (${ADIOS2_DIR}), but the Neko "
            "in ${NEKO_DIR} was built without ADIOS2 (judged from "
            "${_neko_adios2_evidence}). Rebuild Neko with ADIOS2 (configure "
            "it --with-adios2, or run ./setup.sh --clean-neko with ADIOS2_DIR "
            "set), or unset ADIOS2_DIR to build without POD state recovery.")
    endif()
    message(STATUS "Neko has ADIOS2 support: ${_neko_adios2_evidence}")
endif()

# ............................................................................ #
# OpenMP Support
#
# OpenMP is picked up through Neko: Neko-TOP uses it if, and only if, Neko was
# configured with --enable-openmp. Neko then records the OpenMP flag its
# configure found for the compiler in the Cflags of neko.pc. The flags below
# are those Neko's configure tries (m4/ax_openmp.m4).

set(_neko_openmp_flags
    -fopenmp -qopenmp -openmp -homp -mp -Kopenmp -xopenmp -omp -qsmp=omp)
set(NEKO_OPENMP_FLAGS "")
foreach(_flag IN LISTS neko_CFLAGS_OTHER)
    if (_flag IN_LIST _neko_openmp_flags)
        list(APPEND NEKO_OPENMP_FLAGS ${_flag})
    endif()
endforeach()

if (NEKO_OPENMP_FLAGS)
    # Provides the flags to link with, which neko.pc does not carry.
    find_package(OpenMP REQUIRED COMPONENTS Fortran)
    set(HAVE_OPENMP TRUE CACHE INTERNAL "Neko-TOP OpenMP support enabled")

    # The OpenMP flag is that of the Fortran compiler, but PkgConfig::neko
    # passes the Cflags of neko.pc to the sources of every language, and the
    # compilers of the device sources reject it (clang++ rejects the Cray
    # -homp). It is restricted to Fortran sources here, and likewise in the
    # installed package configuration.
    get_target_property(_neko_options PkgConfig::neko
        INTERFACE_COMPILE_OPTIONS)
    # Unset (NOTFOUND) if PkgConfig::neko was created without Cflags.
    if (_neko_options)
        set(_neko_fortran_options "")
        foreach(_flag IN LISTS _neko_options)
            if (_flag IN_LIST NEKO_OPENMP_FLAGS)
                set(_flag "$<$<COMPILE_LANGUAGE:Fortran>:${_flag}>")
            endif()
            list(APPEND _neko_fortran_options "${_flag}")
        endforeach()
        set_property(TARGET PkgConfig::neko
            PROPERTY INTERFACE_COMPILE_OPTIONS "${_neko_fortran_options}")
    endif()
    unset(_neko_options)
    unset(_neko_fortran_options)
else()
    set(HAVE_OPENMP FALSE CACHE INTERNAL "Neko-TOP OpenMP support disabled")
endif()
message(STATUS "OpenMP (through Neko): ${HAVE_OPENMP}")
unset(_neko_openmp_flags)
unset(_flag)

# ............................................................................ #
# HDF5 Support
#
# Neko-TOP's own HDF5 I/O (sources/IO/hdf5/*.f90) requires an MPI-parallel
# HDF5. The install prefix is HDF5_ROOT, set by scripts/dependencies.sh or by
# the site's module system.

# Record if we explicitly requested HDF5 support.
if (DEFINED HDF5_ROOT OR DEFINED ENV{HDF5_ROOT})
    set(_hdf5_requested TRUE)
else()
    set(_hdf5_requested FALSE)
endif()

set(HDF5_NO_FIND_PACKAGE_CONFIG_FILE TRUE)
find_package(HDF5 COMPONENTS Fortran)
if (_hdf5_requested AND NOT HDF5_FOUND)
    message(FATAL_ERROR "HDF5 support was requested, but HDF5 was not found.")
elseif (HDF5_FOUND)
    set(HAVE_HDF5 TRUE CACHE INTERNAL "Neko-TOP HDF5 support enabled")
    add_compile_definitions(HAVE_HDF5=1)
else()
    set(HAVE_HDF5 FALSE CACHE INTERNAL "Neko-TOP HDF5 support disabled")
endif()

# ............................................................................ #
# Setup PFUnit

if (DEFINED ENV{PFUNIT_DIR} AND IS_ABSOLUTE $ENV{PFUNIT_DIR})
    set(PFUNIT_DIR $ENV{PFUNIT_DIR} CACHE STRING
        "Path to the pFUnit installation")
elseif(DEFINED ENV{PFUNIT_DIR})
    set(PFUNIT_DIR ${EXTERNAL_DIR}/$ENV{PFUNIT_DIR}
        CACHE STRING "Path to the pFUnit installation")
else()
    set(PFUNIT_DIR ${CMAKE_CURRENT_SOURCE_DIR}/external/pfunit
        CACHE STRING "Path to the pFUnit installation")
endif()

# ============================================================================ #
# Setup compiler specific options
# ============================================================================ #

# Set the compiler flags
include(NekoTopCompiler${CMAKE_Fortran_COMPILER_ID} OPTIONAL
    RESULT_VARIABLE compiler_flags_found)
if (NOT compiler_flags_found)
    message(WARNING "No specific compiler flags found for "
        "${CMAKE_Fortran_COMPILER_ID}.")
endif()

# ============================================================================ #
# Setup the Neko-TOP library
# ============================================================================ #

add_subdirectory(${CMAKE_CURRENT_SOURCE_DIR}/sources)

# Add a static library target for use in examples and tests
# This ensures the complete Neko-TOP library is built and linked before any
# examples or tests are built.
add_library(neko-top-a STATIC IMPORTED)
set_target_properties(neko-top-a PROPERTIES
    IMPORTED_LOCATION "${CMAKE_BINARY_DIR}/libneko-top.a"
)
add_custom_target(neko-top_ready
    DEPENDS neko-top
    COMMENT "Neko-TOP library is ready.")
add_dependencies(neko-top-a neko-top_ready)

# ============================================================================ #
# Build the examples
# ============================================================================ #

add_subdirectory(${CMAKE_CURRENT_SOURCE_DIR}/examples)

# ============================================================================ #
# Build the tests
# ============================================================================ #

# Setup testing
include(CTest)
add_subdirectory(${CMAKE_CURRENT_SOURCE_DIR}/tests)

# ============================================================================ #
# Write messages to the user about the options and paths if we are at the top
# level of the build.

if (CMAKE_CURRENT_SOURCE_DIR STREQUAL CMAKE_SOURCE_DIR)

    string(REPEAT "=" 80 BARRIER)

    message(STATUS ${BARRIER})
    message(STATUS "Neko-TOP: Neko Topology Optimization Package")
    message(STATUS "")
    message(STATUS "Current configuration:")
    message(STATUS "- CMAKE_BUILD_TYPE: ${CMAKE_BUILD_TYPE}")
    message(STATUS "- DEVICE_TYPE:      ${DEVICE_TYPE}")
    message(STATUS "- BUILD_DOCS:       ${BUILD_DOCS}")
    message(STATUS "- BUILD_TESTING:    ${BUILD_TESTING}")
    message(STATUS "- VALIDATION_TESTS: ${NEKO_TOP_VALIDATION_TESTS}")
    message(STATUS "- BUILD_EXAMPLES:   ${BUILD_EXAMPLES}")
    message(STATUS "")
    message(STATUS "External dependencies:")
    message(STATUS "- JSON_FORTRAN_DIR: ${JSON_FORTRAN_DIR}")
    message(STATUS "- NEKO_DIR:         ${NEKO_DIR}")
    message(STATUS "- PFUNIT_DIR:       ${PFUNIT_DIR}")
    if (HAVE_HDF5 AND HDF5_VERSION)
        message(STATUS "- HDF5:             ${HDF5_VERSION}")
    elseif (HAVE_HDF5)
        message(STATUS "- HDF5:             Enabled")
    else()
        message(STATUS "- HDF5:             Disabled (not found)")
    endif()
    if (HAVE_ADIOS2)
        message(STATUS "- ADIOS2:           ${ADIOS2_DIR}")
    else()
        message(STATUS "- ADIOS2:           Disabled (ADIOS2_DIR not set)")
    endif()
    message(STATUS ${BARRIER})
    message(STATUS "")

endif()

# ============================================================================ #
# End of file
