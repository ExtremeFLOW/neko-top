# Check that an installed Neko-TOP can be used from a project of its own, and
# that the installed_rugby_ball example reproduces the rugby_ball example.
#
#   cmake -DBUILD_DIR=<dir> -DSOURCE_DIR=<dir> -DEXAMPLE_DIR=<dir> \
#         -DWORK_DIR=<dir> -DREFERENCE_EXE=<file> -DNEKO_PREFIX=<dir> \
#         -DGENERATOR=<generator> -DFORTRAN_COMPILER=<compiler> \
#         -DMPIEXEC=<launcher> -DNUMPROC_FLAG=<flag> [-DPREFLAGS=<flags>] \
#         -DRANKS=<n> -DITERATIONS=<n> -P check_installed_example.cmake
#
# BUILD_DIR         The build directory of Neko-TOP, which is installed.
# SOURCE_DIR        The source directory of Neko-TOP.
# EXAMPLE_DIR       The source directory of the installed example.
# WORK_DIR          The directory holding the install prefix, the build of
#                   the example and the runs, all recreated on every run.
# REFERENCE_EXE     The executable of examples/rugby_ball, built in-tree
#                   with the tests.
# NEKO_PREFIX       The Neko install, whose genmeshbox makes the mesh.
# ITERATIONS        The number of optimisation iterations of both runs.
#
# The steps:
# 1. The case files of the two examples must be equal but for their
#    constraints, and their prepare.sh scripts identical.
# 2. Neko-TOP is installed, and the example configured against it with
#    PKG_CONFIG_PATH unset and only the install prefix in
#    CMAKE_PREFIX_PATH, so that the package configuration must find Neko and
#    JSON-Fortran, and built.
# 3. Both examples run on the mesh of prepare.sh, the example with its
#    user_volume constraint, the reference with the built-in volume one.
# 4. The output of the two runs must be identical, see compare_runs.cmake.

foreach(var BUILD_DIR SOURCE_DIR EXAMPLE_DIR WORK_DIR REFERENCE_EXE
        NEKO_PREFIX GENERATOR FORTRAN_COMPILER MPIEXEC
        NUMPROC_FLAG RANKS ITERATIONS)
    if (NOT DEFINED ${var})
        message(FATAL_ERROR "${var} is not set")
    endif()
endforeach()

set(reference_dir ${SOURCE_DIR}/examples/rugby_ball)
set(prefix ${WORK_DIR}/prefix)
set(example_build ${WORK_DIR}/build)
set(run_example ${WORK_DIR}/run_example)
set(run_reference ${WORK_DIR}/run_reference)

file(REMOVE_RECURSE ${prefix} ${example_build} ${run_example}
    ${run_reference})
file(MAKE_DIRECTORY ${run_example} ${run_reference})

# Run a step in `dir`, and stop with its output if it fails.
function(run_step name dir)
    message(STATUS "Step: ${name}")
    execute_process(
        COMMAND ${ARGN}
        RESULT_VARIABLE result
        OUTPUT_VARIABLE output
        ERROR_VARIABLE output
        WORKING_DIRECTORY ${dir}
    )
    file(WRITE ${WORK_DIR}/${name}.log "${output}")
    if (NOT result EQUAL 0)
        message(STATUS "${output}")
        message(FATAL_ERROR "FAIL: ${name} (exit: ${result}), see "
            "${WORK_DIR}/${name}.log")
    endif()
endfunction()

# Read a case file, with the given number of iterations.
function(read_case file iterations case_var)
    file(READ ${file} case_json)
    string(JSON case_json SET "${case_json}"
        optimization solver max_iterations ${iterations})
    set(${case_var} "${case_json}" PARENT_SCOPE)
endfunction()

# ............................................................................ #
# 1. The examples agree

read_case(${EXAMPLE_DIR}/rugby_ball.case ${ITERATIONS} example_case)
read_case(${reference_dir}/rugby_ball.case ${ITERATIONS} reference_case)
string(JSON example_rest REMOVE "${example_case}" optimization constraints)
string(JSON reference_rest REMOVE "${reference_case}"
    optimization constraints)
string(JSON equal EQUAL "${example_rest}" "${reference_rest}")
if (NOT equal)
    message(FATAL_ERROR "FAIL: the case files of ${EXAMPLE_DIR} and "
        "${reference_dir} differ in more than their constraints")
endif()
execute_process(COMMAND ${CMAKE_COMMAND} -E compare_files
    ${EXAMPLE_DIR}/prepare.sh ${reference_dir}/prepare.sh
    RESULT_VARIABLE differ)
if (differ)
    message(FATAL_ERROR "FAIL: the prepare.sh of ${EXAMPLE_DIR} and "
        "${reference_dir} differ")
endif()

# ............................................................................ #
# 2. Install, configure and build

run_step(install ${WORK_DIR}
    ${CMAKE_COMMAND} --install ${BUILD_DIR} --prefix ${prefix})

run_step(configure ${WORK_DIR}
    ${CMAKE_COMMAND} -E env --unset=PKG_CONFIG_PATH
    ${CMAKE_COMMAND} -S ${EXAMPLE_DIR} -B ${example_build} -G ${GENERATOR}
    -DCMAKE_Fortran_COMPILER=${FORTRAN_COMPILER}
    -DCMAKE_PREFIX_PATH=${prefix})

run_step(build ${WORK_DIR} ${CMAKE_COMMAND} --build ${example_build})

if (NOT EXISTS ${REFERENCE_EXE})
    message(FATAL_ERROR "FAIL: ${REFERENCE_EXE} does not exist, build the "
        "tests first")
endif()

# ............................................................................ #
# 3. Run both

foreach(run example reference)
    file(WRITE ${run_${run}}/rugby_ball.case "${${run}_case}")
    run_step(prepare_${run} ${run_${run}}
        ${CMAKE_COMMAND} -E env NEKO_DIR=${NEKO_PREFIX}
        bash ${EXAMPLE_DIR}/prepare.sh)
endforeach()

run_step(run_example ${run_example}
    ${MPIEXEC} ${PREFLAGS} ${NUMPROC_FLAG} ${RANKS}
    ${example_build}/neko rugby_ball.case)
run_step(run_reference ${run_reference}
    ${MPIEXEC} ${PREFLAGS} ${NUMPROC_FLAG} ${RANKS}
    ${REFERENCE_EXE} rugby_ball.case)

# ............................................................................ #
# 4. Compare

include(${CMAKE_CURRENT_LIST_DIR}/compare_runs.cmake)
