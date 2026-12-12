# installed_example: Neko-TOP must be usable from a project of its own once
# installed, and the example doing so must reproduce the in-tree example it
# mirrors. The test installs this build to a prefix in the build tree,
# configures and builds examples/installed_rugby_ball against it with
# find_package(Neko-TOP), runs it and the in-tree examples/rugby_ball for
# two optimisation iterations on two ranks, and requires identical output.
# See check_installed_example.cmake.

# The reference executable is built with the tests, not by the test, which
# must not rebuild anything it has installed.
add_dependencies(Tests rugby_ball)

set(work_dir ${CMAKE_CURRENT_BINARY_DIR}/installed_example)
file(MAKE_DIRECTORY ${work_dir})

add_test(NAME installed_example
    COMMAND ${CMAKE_COMMAND}
        -DBUILD_DIR=${CMAKE_BINARY_DIR}
        -DSOURCE_DIR=${CMAKE_SOURCE_DIR}
        -DEXAMPLE_DIR=${CMAKE_SOURCE_DIR}/examples/installed_rugby_ball
        -DWORK_DIR=${work_dir}
        -DREFERENCE_EXE=$<TARGET_FILE:rugby_ball>
        -DNEKO_PREFIX=${neko_PREFIX}
        "-DGENERATOR=${CMAKE_GENERATOR}"
        -DFORTRAN_COMPILER=${CMAKE_Fortran_COMPILER}
        -DMPIEXEC=${MPIEXEC_EXECUTABLE}
        -DNUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}
        "-DPREFLAGS=${MPIEXEC_PREFLAGS}"
        -DRANKS=2
        -DITERATIONS=2
        -P ${CMAKE_CURRENT_SOURCE_DIR}/check_installed_example.cmake
    WORKING_DIRECTORY ${work_dir}
)
set_tests_properties(installed_example PROPERTIES
    LABELS "install;regression"
    ENVIRONMENT "OMP_NUM_THREADS=1"
    TIMEOUT 900
)
