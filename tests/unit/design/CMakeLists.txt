# CMakeLists.txt for the design unit tests.
#
# design_3dto1d_write: the file written by design_3dto1d_t%write must hold
# the values of every rank, as held on the device on a device backend. It
# needs two ranks on every backend, so it is registered here rather than in
# the shared list in the parent CMakeLists.txt, which runs device builds with
# a single rank.
#
# brinkman_design_no_mapping: a Brinkman design without a "mapping" must map
# a continuous design to the Brinkman amplitude, and a continuous sensitivity
# back to the design, by the identity, whether it is initialised from JSON or
# from components. Freeing a design must also drop its mask, and on a
# discontinuous design the empty cascade must be a projection whose backward
# map is its transpose.
#
# design_norm: design%norm, the norm of a design change logged as
# norm_design_change. A Brinkman design must give the mass-weighted norm
# sqrt(sum_i B_i v_i^2), with B the lumped mass matrix, on two meshes at two
# orders and restricted to a point zone; the base design must give the
# Euclidean norm. It runs on two ranks on every backend.
#
# design_setup_errors: a design with no variables on any rank, and a
# Brinkman design restricted to a point zone with no points, must raise an
# error at initialisation; an empty rank and a non-empty zone must not. It
# shares the case file and mesh of design_norm, on two ranks.
#
# design_registry: a design type registered with register_design must be
# created by design_factory from its JSON entry; registering a name twice, or
# under the name of a built-in type, and an unknown type name are errors, the
# last allocating nothing. Nothing in it depends on the number of ranks.

set(CMAKE_FOLDER "Tests/Unit/Design")

# Ensure the Neko binaries can be added to the PATH and the library directories
set(neko_PATH "${neko_PREFIX}/bin:$ENV{PATH}")
string(REPLACE ";" ":"
    neko_LD_LIBRARY_PATH "${neko_LIBRARY_DIRS}:$ENV{LD_LIBRARY_PATH}")

# ============================================================================ #
# design_3dto1d_write

file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/run/design_3dto1d_write)

add_pfunit_ctest(design_3dto1d_write
    TEST_SOURCES design_3dto1d_write.pf
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/run/design_3dto1d_write
    LINK_LIBRARIES Neko-TOP::neko-top
    MAX_PES 2
)
add_dependencies(Unit design_3dto1d_write)
set_tests_properties(design_3dto1d_write PROPERTIES
    LABELS "unit;design"
    ENVIRONMENT
        "NEKO_LOG_FILE=design_3dto1d_write_neko.log;\
NEKO_TOP_LOG_FILE=design_3dto1d_write_neko-top.log"
    TIMEOUT 120
)

# ============================================================================ #
# brinkman_design_no_mapping: prepare the case file and the mesh

set(NO_MAPPING_DIR ${CMAKE_CURRENT_BINARY_DIR}/run/brinkman_design_no_mapping)
file(MAKE_DIRECTORY ${NO_MAPPING_DIR})

add_custom_command(
    OUTPUT ${NO_MAPPING_DIR}/brinkman_design_no_mapping.case
    COMMENT "Copying case file to the test directory"
    DEPENDS ${CMAKE_CURRENT_SOURCE_DIR}/brinkman_design_no_mapping.case
    COMMAND
        ${CMAKE_COMMAND} -E copy_if_different
        ${CMAKE_CURRENT_SOURCE_DIR}/brinkman_design_no_mapping.case
        ${NO_MAPPING_DIR}/brinkman_design_no_mapping.case
)

add_custom_command(
    OUTPUT ${NO_MAPPING_DIR}/box.nmsh
    COMMENT "Generating the mesh for brinkman_design_no_mapping"
    COMMAND ${CMAKE_COMMAND} -E env
        LD_LIBRARY_PATH="${neko_LD_LIBRARY_PATH}" PATH="${neko_PATH}"
        genmeshbox 0 1 0 1 0 0.125 8 8 1 .false. .true. .true.
        > ${NO_MAPPING_DIR}/genmeshbox.log
    WORKING_DIRECTORY ${NO_MAPPING_DIR}
)

add_custom_target(brinkman_design_no_mapping_prepare
    DEPENDS
        ${NO_MAPPING_DIR}/brinkman_design_no_mapping.case
        ${NO_MAPPING_DIR}/box.nmsh
)

# ============================================================================ #
# brinkman_design_no_mapping: define the test itself

add_pfunit_ctest(brinkman_design_no_mapping
    TEST_SOURCES brinkman_design_no_mapping.pf
    WORKING_DIRECTORY ${NO_MAPPING_DIR}
    LINK_LIBRARIES Neko-TOP::neko-top
    MAX_PES 1
)

add_dependencies(brinkman_design_no_mapping brinkman_design_no_mapping_prepare)
add_dependencies(Unit brinkman_design_no_mapping)

set_tests_properties(brinkman_design_no_mapping PROPERTIES
    LABELS "unit;design"
    ENVIRONMENT
        "NEKO_LOG_FILE=brinkman_design_no_mapping_neko.log;\
NEKO_TOP_LOG_FILE=brinkman_design_no_mapping_neko-top.log"
    TIMEOUT 120
)

# ============================================================================ #
# design_norm: prepare the case file and the two meshes

set(NORM_DIR ${CMAKE_CURRENT_BINARY_DIR}/run/design_norm)
file(MAKE_DIRECTORY ${NORM_DIR})

add_custom_command(
    OUTPUT ${NORM_DIR}/design_norm.case
    COMMENT "Copying case file to the test directory"
    DEPENDS ${CMAKE_CURRENT_SOURCE_DIR}/design_norm.case
    COMMAND
        ${CMAKE_COMMAND} -E copy_if_different
        ${CMAKE_CURRENT_SOURCE_DIR}/design_norm.case
        ${NORM_DIR}/design_norm.case
)

add_custom_command(
    OUTPUT ${NORM_DIR}/box.nmsh ${NORM_DIR}/box_coarse.nmsh
    COMMENT "Generating the meshes for design_norm"
    COMMAND ${CMAKE_COMMAND} -E env
        LD_LIBRARY_PATH="${neko_LD_LIBRARY_PATH}" PATH="${neko_PATH}"
        genmeshbox 0 1 0 1 0 0.125 3 3 1 .false. .true. .true.
        > ${NORM_DIR}/genmeshbox.log
    COMMAND ${CMAKE_COMMAND} -E rename
        ${NORM_DIR}/box.nmsh ${NORM_DIR}/box_coarse.nmsh
    COMMAND ${CMAKE_COMMAND} -E env
        LD_LIBRARY_PATH="${neko_LD_LIBRARY_PATH}" PATH="${neko_PATH}"
        genmeshbox 0 1 0 1 0 0.125 8 8 1 .false. .true. .true.
        >> ${NORM_DIR}/genmeshbox.log
    WORKING_DIRECTORY ${NORM_DIR}
)

add_custom_target(design_norm_prepare
    DEPENDS
        ${NORM_DIR}/design_norm.case
        ${NORM_DIR}/box.nmsh
        ${NORM_DIR}/box_coarse.nmsh
)

# ============================================================================ #
# design_norm: define the test itself

add_pfunit_ctest(design_norm
    TEST_SOURCES design_norm.pf
    WORKING_DIRECTORY ${NORM_DIR}
    LINK_LIBRARIES Neko-TOP::neko-top
    MAX_PES 2
)

add_dependencies(design_norm design_norm_prepare)
add_dependencies(Unit design_norm)

set_tests_properties(design_norm PROPERTIES
    LABELS "unit;design"
    ENVIRONMENT
        "NEKO_LOG_FILE=design_norm_neko.log;\
NEKO_TOP_LOG_FILE=design_norm_neko-top.log"
    TIMEOUT 120
)

# ============================================================================ #
# design_setup_errors

add_pfunit_ctest(design_setup_errors
    TEST_SOURCES design_setup_errors.pf
    WORKING_DIRECTORY ${NORM_DIR}
    LINK_LIBRARIES Neko-TOP::neko-top
    MAX_PES 2
)

add_dependencies(design_setup_errors design_norm_prepare)
add_dependencies(Unit design_setup_errors)

set_tests_properties(design_setup_errors PROPERTIES
    LABELS "unit;design"
    ENVIRONMENT
        "NEKO_LOG_FILE=design_setup_errors_neko.log;\
NEKO_TOP_LOG_FILE=design_setup_errors_neko-top.log"
    TIMEOUT 120
)

# ============================================================================ #
# design_registry

add_pfunit_ctest(design_registry
    TEST_SOURCES design_registry.pf
    LINK_LIBRARIES Neko-TOP::neko-top
    MAX_PES 1
)
add_dependencies(Unit design_registry)
set_tests_properties(design_registry PROPERTIES
    LABELS "unit;design"
    ENVIRONMENT
    "NEKO_LOG_FILE=${CMAKE_CURRENT_BINARY_DIR}/design_registry_neko.log;\
NEKO_TOP_LOG_FILE=${CMAKE_CURRENT_BINARY_DIR}/design_registry_neko-top.log"
    TIMEOUT 120
)

# Disable treating unused-variable as error for pfunit tests
if (CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
    foreach(test design_3dto1d_write brinkman_design_no_mapping
            design_norm design_setup_errors design_registry)
        target_compile_options(${test} PRIVATE
            $<$<COMPILE_LANGUAGE:Fortran>:-Wno-unused-variable>
        )
    endforeach()
endif()
