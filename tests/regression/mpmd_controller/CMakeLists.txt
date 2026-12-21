# Define the CTest for the Neko/Python MPMD controller regression.
set(CMAKE_FOLDER "Tests/Regression/MPMDController")

get_target_property(NEKO_TOP_MOD_DIR neko-top Fortran_MODULE_DIRECTORY)
set(LOCAL_MOD_DIR ${CMAKE_CURRENT_BINARY_DIR}/modules)
set(CMAKE_Fortran_MODULE_DIRECTORY ${LOCAL_MOD_DIR} CACHE PATH
    "Fortran module directory" FORCE)

set(neko_PATH "${neko_PREFIX}/bin:$ENV{PATH}")
string(REPLACE ";" ":"
    neko_LD_LIBRARY_PATH "${neko_LIBRARY_DIRS}:$ENV{LD_LIBRARY_PATH}")

add_executable(reg_mpmd_controller_bin
    ${CMAKE_CURRENT_SOURCE_DIR}/driver.f90
)
target_link_libraries(reg_mpmd_controller_bin PRIVATE Neko-TOP::neko-top)
target_include_directories(reg_mpmd_controller_bin PRIVATE ${LOCAL_MOD_DIR})
set_target_properties(reg_mpmd_controller_bin PROPERTIES
    FOLDER "Tests/Regression/MPMDController"
    RUNTIME_OUTPUT_NAME "reg_mpmd_controller_bin"
    RUNTIME_OUTPUT_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
)
add_dependencies(Regression reg_mpmd_controller_bin)

set(CMAKE_Fortran_MODULE_DIRECTORY ${NEKO_TOP_MOD_DIR} CACHE PATH
    "Fortran module directory" FORCE)

find_program(MPMD_PYTHON_EXECUTABLE NAMES python3 python)

# The regression launches Neko and a Python peer in one MPMD job. It needs
# mpi4py, the ADIOS2 Python bindings and pySEMTools in the active Python, and
# a Neko-TOP configured with ADIOS2_DIR (Neko's ADIOS2 build splits
# MPI_COMM_WORLD, which the peer matches). It is opt-in: run it with
#   NEKO_TOP_RUN_MPMD_REGRESSION=1 ctest -L mpmd_optin
# Otherwise it exits 77 and CTest reports it as skipped, with the reason.
# Opted in on a build without ADIOS2, it fails.
#
# Open MPI 5 can fail on multi-app (MPMD) mpirun launches in some
# environments; PMIX_MCA_pmdl=^ompi works around that. It is passed to the
# test only if it was set when CMake ran; ctest also inherits it from the
# calling shell.
set(mpmd_controller_env
    PATH=${neko_PATH}
    LD_LIBRARY_PATH=${neko_LD_LIBRARY_PATH}
    PYTHON_BIN=${MPMD_PYTHON_EXECUTABLE}
    NEKO_LAUNCHER=mpirun
    NEKO_STARTUP_DELAY=0
    NEKO_TOP_HAVE_ADIOS2=${HAVE_ADIOS2}
    NEKO_DIR=${NEKO_DIR}
)
if (HAVE_ADIOS2)
    list(APPEND mpmd_controller_env "ADIOS2_DIR=${ADIOS2_DIR}")
endif()
if (DEFINED ENV{PMIX_MCA_pmdl})
    list(APPEND mpmd_controller_env "PMIX_MCA_pmdl=$ENV{PMIX_MCA_pmdl}")
endif()

if(MPMD_PYTHON_EXECUTABLE)
    add_test(NAME mpmd_controller_build
        COMMAND ${CMAKE_COMMAND} --build ${CMAKE_BINARY_DIR}
            --target reg_mpmd_controller_bin
    )
    set_tests_properties(mpmd_controller_build PROPERTIES
        LABELS "regression;mpmd"
        TIMEOUT 900
    )

    add_test(NAME mpmd_controller_regression
        COMMAND ${CMAKE_COMMAND} -E env
            ${mpmd_controller_env}
            bash ${CMAKE_CURRENT_SOURCE_DIR}/run.sh
            ${CMAKE_CURRENT_SOURCE_DIR}/unused.case
            ${CMAKE_CURRENT_SOURCE_DIR}/controller_peer.py
            $<TARGET_FILE:reg_mpmd_controller_bin>
            ${CMAKE_CURRENT_BINARY_DIR}/mpmd_controller.log
    )
    set_tests_properties(mpmd_controller_regression PROPERTIES
        DEPENDS "mpmd_controller_build"
        LABELS "regression;mpmd;mpmd_optin"
        RESOURCE_LOCK "mpmd_controller_workspace"
        SKIP_RETURN_CODE 77
        TIMEOUT 120
    )
endif()
