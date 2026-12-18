# ============================================================================ #
# CMakeLists.txt for the Neko-TOP library
# ============================================================================ #
# Set CMake Variables.

# Setup the global inclusion for fortran
set(CMAKE_Fortran_MODULE_DIRECTORY ${CMAKE_BINARY_DIR}/modules
    CACHE PATH "Fortran module directory")

# ............................................................................ #
# Enable devices

if (${DEVICE_TYPE} STREQUAL "CUDA")
    enable_language(CUDA)
    add_compile_definitions(HAVE_CUDA=1)
    find_package(CUDAToolkit REQUIRED)

    if(DEFINED ENV{CUDA_ARCH})
        set(CMAKE_CUDA_ARCHITECTURES "$ENV{CUDA_ARCH}")
    endif()

    message(STATUS "CUDA architecture(s) set to: ${CMAKE_CUDA_ARCHITECTURES}")

elseif(${DEVICE_TYPE} STREQUAL "HIP")
    enable_language(HIP)
    enable_language(C)
    add_compile_definitions(HAVE_HIP=1)
    add_compile_options($<$<COMPILE_LANGUAGE:HIP>:-fPIE>)

    # Keep HIP compiler flags consistent with external Neko when provided.
    set(NEKO_TOP_HIP_FLAGS "")
    if(DEFINED ENV{NEKO_HIPCC_FLAGS} AND
       NOT "$ENV{NEKO_HIPCC_FLAGS}" STREQUAL "")
        set(NEKO_TOP_HIP_FLAGS "$ENV{NEKO_HIPCC_FLAGS}")
    elseif(DEFINED ENV{HIP_HIPCC_FLAGS} AND
           NOT "$ENV{HIP_HIPCC_FLAGS}" STREQUAL "")
        set(NEKO_TOP_HIP_FLAGS "$ENV{HIP_HIPCC_FLAGS}")
    endif()

    if(NOT "${NEKO_TOP_HIP_FLAGS}" STREQUAL "")
        separate_arguments(NEKO_TOP_HIP_FLAGS_LIST NATIVE_COMMAND
                           "${NEKO_TOP_HIP_FLAGS}")
        foreach(flag IN LISTS NEKO_TOP_HIP_FLAGS_LIST)
            add_compile_options($<$<COMPILE_LANGUAGE:HIP>:${flag}>)
        endforeach()
    endif()

    find_package(hipblas REQUIRED)
    find_package(hipsolver REQUIRED)

elseif(NOT ${DEVICE_TYPE} STREQUAL "CPU")
    message(FATAL_ERROR "Unsupported device type: ${DEVICE_TYPE}")
endif()

# ============================================================================ #
# Define the library sources and targets

add_library(neko-top)

# Add our partial libraries to the build.
add_subdirectory(${CMAKE_CURRENT_SOURCE_DIR}/neko_ext)
add_subdirectory(${CMAKE_CURRENT_SOURCE_DIR}/mapping_functions)
add_subdirectory(${CMAKE_CURRENT_SOURCE_DIR}/adjoint)
add_subdirectory(${CMAKE_CURRENT_SOURCE_DIR}/source_terms)
add_subdirectory(${CMAKE_CURRENT_SOURCE_DIR}/simulation_components)
add_subdirectory(${CMAKE_CURRENT_SOURCE_DIR}/state_recovery)
add_subdirectory(${CMAKE_CURRENT_SOURCE_DIR}/problem)
add_subdirectory(${CMAKE_CURRENT_SOURCE_DIR}/mma)
add_subdirectory(${CMAKE_CURRENT_SOURCE_DIR}/design)
add_subdirectory(${CMAKE_CURRENT_SOURCE_DIR}/optimizer)
add_subdirectory(${CMAKE_CURRENT_SOURCE_DIR}/IO)

# ............................................................................ #
# Build information for the header of the Neko-TOP log. The module is
# generated in the binary directory, out of the source tree.

# The commit is read at configure time, with "-dirty" appended when tracked
# files have uncommitted changes. Configure runs again when HEAD or the
# branch it points to moves. A source tree outside git keeps "unknown".
set(NEKOTOP_GIT_SHA "unknown")
find_package(Git QUIET)
if (GIT_FOUND)
    execute_process(
        COMMAND ${GIT_EXECUTABLE} rev-parse --short=12 HEAD
        WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}
        OUTPUT_VARIABLE git_sha
        RESULT_VARIABLE git_result
        OUTPUT_STRIP_TRAILING_WHITESPACE
        ERROR_QUIET
    )
    if (git_result EQUAL 0 AND git_sha)
        set(NEKOTOP_GIT_SHA ${git_sha})

        execute_process(
            COMMAND ${GIT_EXECUTABLE} status --porcelain --untracked-files=no
            WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}
            OUTPUT_VARIABLE git_changes
            ERROR_QUIET
        )
        if (git_changes)
            string(APPEND NEKOTOP_GIT_SHA "-dirty")
        endif()

        # The files that move with a commit or a checkout: HEAD, the ref of
        # the branch and the packed refs.
        execute_process(
            COMMAND ${GIT_EXECUTABLE} symbolic-ref -q HEAD
            WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}
            OUTPUT_VARIABLE git_branch_ref
            OUTPUT_STRIP_TRAILING_WHITESPACE
            ERROR_QUIET
        )
        foreach(git_ref HEAD ${git_branch_ref} packed-refs)
            execute_process(
                COMMAND ${GIT_EXECUTABLE} rev-parse --git-path ${git_ref}
                WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}
                OUTPUT_VARIABLE git_ref_path
                OUTPUT_STRIP_TRAILING_WHITESPACE
                ERROR_QUIET
            )
            get_filename_component(git_ref_path "${git_ref_path}" ABSOLUTE
                BASE_DIR ${PROJECT_SOURCE_DIR})
            if (EXISTS "${git_ref_path}")
                set_property(DIRECTORY APPEND PROPERTY
                    CMAKE_CONFIGURE_DEPENDS "${git_ref_path}")
            endif()
        endforeach()
    endif()
endif()

# The flags of the build type, with the Fortran options added by the
# compiler file in cmake/ stripped of their language generator expressions.
string(TOUPPER "${CMAKE_BUILD_TYPE}" build_type)
get_directory_property(fc_options COMPILE_OPTIONS)
string(REGEX REPLACE "\\$<\\$<COMPILE_LANGUAGE:Fortran>:([^>]*)>" "\\1"
    fc_options "${fc_options}")
# Options for other languages, such as HIP, are dropped.
string(GENEX_STRIP "${fc_options}" fc_options)
list(REMOVE_ITEM fc_options "")
string(REPLACE ";" " " fc_options "${fc_options}")
string(STRIP "${CMAKE_Fortran_FLAGS} ${CMAKE_Fortran_FLAGS_${build_type}} \
${fc_options}" fc_flags)
# A double quote would end the literal, so it is written as a single one.
string(REPLACE "\"" "'" fc_flags "${fc_flags}")

# Split the flags into a concatenation of short literals, so that no line of
# the generated source exceeds the line length of free-form Fortran.
set(NEKOTOP_FC_FLAGS_LITERAL "")
string(LENGTH "${fc_flags}" fc_flags_length)
set(offset 0)
while (offset LESS fc_flags_length OR offset EQUAL 0)
    string(SUBSTRING "${fc_flags}" ${offset} 60 chunk)
    if (offset GREATER 0)
        string(APPEND NEKOTOP_FC_FLAGS_LITERAL " // &\n       ")
    endif()
    string(APPEND NEKOTOP_FC_FLAGS_LITERAL "\"${chunk}\"")
    math(EXPR offset "${offset} + 60")
endwhile()

configure_file(
    ${CMAKE_CURRENT_SOURCE_DIR}/common/nekotop_config.f90.in
    ${CMAKE_CURRENT_BINARY_DIR}/nekotop_config.f90
    @ONLY
)

target_sources(neko-top
    PRIVATE
        ${CMAKE_CURRENT_BINARY_DIR}/nekotop_config.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/neko_top.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/common/nekotop_logger.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/common/nekotop_header.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/user_modules/initial_conditions.f90

        ${CMAKE_CURRENT_SOURCE_DIR}/simulation/simulation.f90

        ${CMAKE_CURRENT_SOURCE_DIR}/continuation/continuation_scheduler.f90
)

# ============================================================================ #
# Specify compile options

target_include_directories(neko-top PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}>
    $<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}>
    $<BUILD_INTERFACE:${CMAKE_Fortran_MODULE_DIRECTORY}>
    $<INSTALL_INTERFACE:include/neko-top>
)

# ............................................................................ #
# Link to the required libraries.

target_link_libraries(neko-top PUBLIC
    PkgConfig::neko
    PkgConfig::json-fortran
    $<$<BOOL:${HAVE_HDF5}>:HDF5::HDF5>
    MPI::MPI_Fortran
    $<$<BOOL:${HAVE_OPENMP}>:OpenMP::OpenMP_Fortran>
    $<$<BOOL:${BLAS_FOUND}>:BLAS::BLAS>
    $<$<BOOL:${LAPACK_FOUND}>:LAPACK::LAPACK>
    $<$<BOOL:${CUDAToolkit_FOUND}>:CUDA::cusolver>
    $<$<BOOL:${CUDAToolkit_FOUND}>:CUDA::cudart>
    $<$<BOOL:${hipblas_FOUND}>:roc::hipblas>
    $<$<BOOL:${hipsolver_FOUND}>:roc::hipsolver>
)

# ============================================================================ #
# Specify installation instructions

add_library(${PROJECT_NAME}::neko-top ALIAS neko-top)

# The drivers, as INTERFACE libraries carrying the driver source and linking
# the library, so that linking one to an executable gives it its main
# program. They are exported as ${PROJECT_NAME}::driver_<driver>, with the
# hyphen of the file name replaced by an underscore.
include(GNUInstallDirs)
set(NEKO_TOP_DRIVER_INSTALL_DIR ${CMAKE_INSTALL_DATADIR}/neko-top/drivers)
set(NEKO_TOP_DRIVER_TARGETS "")
foreach(driver neko neko-user topopt topopt-user)
    string(REPLACE "-" "_" driver_name "driver_${driver}")
    add_library(neko-top-${driver_name} INTERFACE)
    target_sources(neko-top-${driver_name} INTERFACE
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/drivers/${driver}.f90>
        $<INSTALL_INTERFACE:${NEKO_TOP_DRIVER_INSTALL_DIR}/${driver}.f90>
    )
    target_link_libraries(neko-top-${driver_name} INTERFACE neko-top)
    set_target_properties(neko-top-${driver_name} PROPERTIES
        EXPORT_NAME ${driver_name}
    )
    add_library(${PROJECT_NAME}::${driver_name}
        ALIAS neko-top-${driver_name})
    list(APPEND NEKO_TOP_DRIVER_TARGETS neko-top-${driver_name})
    install(FILES ${CMAKE_CURRENT_SOURCE_DIR}/drivers/${driver}.f90
        DESTINATION ${NEKO_TOP_DRIVER_INSTALL_DIR}
    )
endforeach()

# Install the neko-top library and its modules.
# These should adhere to the CMake installation conventions.

install(TARGETS neko-top
    EXPORT neko-top-targets
    ARCHIVE DESTINATION lib/neko-top
    LIBRARY DESTINATION lib/neko-top
    RUNTIME DESTINATION bin/neko-top
    INCLUDES DESTINATION include/neko-top
)
install(TARGETS ${NEKO_TOP_DRIVER_TARGETS} EXPORT neko-top-targets)
install(EXPORT neko-top-targets
    NAMESPACE ${PROJECT_NAME}::
    DESTINATION lib/cmake/${PROJECT_NAME}
)
install(DIRECTORY ${CMAKE_Fortran_MODULE_DIRECTORY}/
    DESTINATION include/neko-top
    FILES_MATCHING PATTERN "*.mod"
)

# Install the case-file JSON Schemas and the validator that reads them next to
# each other, so that the validator finds the schemas in share/neko-top/schemas.
# The schemas build on Neko's, which the validator finds through NEKO_DIR or
# pkg-config at run time.
install(DIRECTORY ${PROJECT_SOURCE_DIR}/documentation/schemas/
    DESTINATION share/neko-top/schemas
    FILES_MATCHING PATTERN "*.schema.json"
)
install(PROGRAMS ${PROJECT_SOURCE_DIR}/scripts/python/validate_case_schema.py
    DESTINATION share/neko-top
)

# The package configuration, so that an installed Neko-TOP can be found with
# find_package(Neko-TOP). It records the device backend and the dependencies
# of this build.
include(CMakePackageConfigHelpers)

# Where the build found HDF5: the HDF5_ROOT it was given, if absolute, else
# the prefix above the directory of its Fortran library.
set(NEKO_TOP_HDF5_ROOT "")
if (HAVE_HDF5 AND IS_ABSOLUTE "${HDF5_ROOT}")
    set(NEKO_TOP_HDF5_ROOT "${HDF5_ROOT}")
elseif (HAVE_HDF5 AND IS_ABSOLUTE "$ENV{HDF5_ROOT}")
    set(NEKO_TOP_HDF5_ROOT "$ENV{HDF5_ROOT}")
elseif (HAVE_HDF5 AND HDF5_Fortran_LIBRARIES)
    list(GET HDF5_Fortran_LIBRARIES 0 hdf5_library)
    if (IS_ABSOLUTE "${hdf5_library}" AND EXISTS "${hdf5_library}")
        get_filename_component(hdf5_library_dir "${hdf5_library}" DIRECTORY)
        get_filename_component(NEKO_TOP_HDF5_ROOT "${hdf5_library_dir}"
            DIRECTORY)
    endif()
endif()

configure_package_config_file(
    ${PROJECT_SOURCE_DIR}/cmake/${PROJECT_NAME}Config.cmake.in
    ${CMAKE_CURRENT_BINARY_DIR}/${PROJECT_NAME}Config.cmake
    INSTALL_DESTINATION lib/cmake/${PROJECT_NAME}
    PATH_VARS NEKO_TOP_DRIVER_INSTALL_DIR
)
write_basic_package_version_file(
    ${CMAKE_CURRENT_BINARY_DIR}/${PROJECT_NAME}ConfigVersion.cmake
    VERSION ${PROJECT_VERSION}
    COMPATIBILITY SameMinorVersion
)
install(FILES
    ${CMAKE_CURRENT_BINARY_DIR}/${PROJECT_NAME}Config.cmake
    ${CMAKE_CURRENT_BINARY_DIR}/${PROJECT_NAME}ConfigVersion.cmake
    ${PROJECT_SOURCE_DIR}/cmake/NekoTopAddExecutable.cmake
    DESTINATION lib/cmake/${PROJECT_NAME}
)
