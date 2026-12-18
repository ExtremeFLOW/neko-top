# installed_example: Neko-TOP must be usable from a project of its own once
# installed, and a constraint registered by that project must be usable in
# place of the built-in one it reproduces. The test installs this build to a
# prefix in the build tree, configures and builds
# examples/borrvall-petersson_validation against it with
# find_package(Neko-TOP), and runs a shortened copy of its case g0p8_N10
# three times on two ranks: with the installed build, once with the built-in
# volume constraint and once with the user_volume constraint of the example,
# and with the in-tree build of the example. All three must write the same
# output. See check_installed_example.cmake.

# The in-tree executable of the example is built with the tests, not by the
# test, which must not rebuild anything it has installed.
add_dependencies(Tests borrvall-petersson_validation)

set(example_dir ${CMAKE_SOURCE_DIR}/examples/borrvall-petersson_validation)
set(work_dir ${CMAKE_CURRENT_BINARY_DIR}/installed_example)
file(MAKE_DIRECTORY ${work_dir})

add_test(NAME installed_example
    COMMAND ${CMAKE_COMMAND}
        -DBUILD_DIR=${CMAKE_BINARY_DIR}
        -DEXAMPLE_DIR=${example_dir}
        -DCASE=g0p8_N10
        -DWORK_DIR=${work_dir}
        -DIN_TREE_EXE=$<TARGET_FILE:borrvall-petersson_validation>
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
