# Check that an installed Neko-TOP can be used from a project of its own, and
# that the user_volume constraint of examples/borrvall-petersson_validation,
# injected by that project, reproduces the built-in volume constraint.
#
#   cmake -DBUILD_DIR=<dir> -DEXAMPLE_DIR=<dir> -DCASE=<name> \
#         -DWORK_DIR=<dir> -DIN_TREE_EXE=<file> -DNEKO_PREFIX=<dir> \
#         -DGENERATOR=<generator> -DFORTRAN_COMPILER=<compiler> \
#         -DMPIEXEC=<launcher> -DNUMPROC_FLAG=<flag> [-DPREFLAGS=<flags>] \
#         -DRANKS=<n> -DITERATIONS=<n> -P check_installed_example.cmake
#
# BUILD_DIR         The build directory of Neko-TOP, which is installed.
# EXAMPLE_DIR       The source directory of the example.
# CASE              The case of the example to run, without `.case`.
# WORK_DIR          The directory holding the install prefix, the build of
#                   the example and the runs, all recreated on every run.
# IN_TREE_EXE       The executable of the example built in-tree, with the
#                   tests.
# NEKO_PREFIX       The Neko install, whose genmeshbox makes the mesh.
# ITERATIONS        The number of optimisation iterations of the runs.
#
# The steps:
# 1. Two copies of the case are made, shortened alike (see read_case). The
#    case must have one constraint, of the built-in type `volume`; the
#    second copy has the type `user_volume` in its place and must not
#    differ from the first in anything else.
# 2. Neko-TOP is installed, and the example configured against it with
#    PKG_CONFIG_PATH unset and only the install prefix in
#    CMAKE_PREFIX_PATH, so that the package configuration must find Neko and
#    JSON-Fortran, and built.
# 3. Three runs on the mesh of prepare.sh: the installed build with each
#    copy, and the in-tree build with the first.
# 4. The run with user_volume must reproduce the one with volume, see
#    compare_runs.cmake, and the in-tree run must write the same files as
#    the installed one, byte for byte.

foreach(var BUILD_DIR EXAMPLE_DIR CASE WORK_DIR IN_TREE_EXE NEKO_PREFIX
        GENERATOR FORTRAN_COMPILER MPIEXEC NUMPROC_FLAG RANKS ITERATIONS)
    if (NOT DEFINED ${var})
        message(FATAL_ERROR "${var} is not set")
    endif()
endforeach()

set(prefix ${WORK_DIR}/prefix)
set(example_build ${WORK_DIR}/build)
set(run_builtin ${WORK_DIR}/run_builtin)
set(run_user ${WORK_DIR}/run_user)
set(run_in_tree ${WORK_DIR}/run_in_tree)

file(REMOVE_RECURSE ${prefix} ${example_build} ${run_builtin} ${run_user}
    ${run_in_tree})
file(MAKE_DIRECTORY ${run_builtin} ${run_user} ${run_in_tree})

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

# Read a case file, shortened to the given number of iterations. The
# forward and adjoint solves stop at t = 0.01 rather than 0.105, which makes
# a run about five times cheaper. The volume limit is lowered from
# (1 - 0.8) / 0.81 to 0.246, so that the design is still feasible after a
# few iterations, as the optimiser requires at the end of a run; the
# constraint stays close to active. That new limit is chosen for the
# gamma = 0.8 cases, so the case must have their limit.
function(read_case file iterations case_var)
    file(READ ${file} case_json)
    string(JSON limit GET "${case_json}" optimization constraints 0 limit)
    if (NOT limit STREQUAL "0.24691358024691357")
        message(FATAL_ERROR "FAIL: ${file} has the volume limit ${limit}, "
            "but the shortened copy of the test is set up for the "
            "gamma = 0.8 cases, with 0.24691358024691357")
    endif()
    string(JSON case_json SET "${case_json}"
        optimization solver max_iterations ${iterations})
    string(JSON case_json SET "${case_json}" case time end_time 0.01)
    string(JSON case_json SET "${case_json}"
        optimization constraints 0 limit 0.246)
    set(${case_var} "${case_json}" PARENT_SCOPE)
endfunction()

# ............................................................................ #
# 1. The two copies of the case

read_case(${EXAMPLE_DIR}/${CASE}.case ${ITERATIONS} builtin_case)
string(JSON n_constraints LENGTH "${builtin_case}" optimization constraints)
string(JSON builtin_type GET "${builtin_case}"
    optimization constraints 0 type)
if (NOT n_constraints EQUAL 1 OR NOT builtin_type STREQUAL "volume")
    message(FATAL_ERROR "FAIL: ${CASE}.case must have one constraint, of "
        "type volume")
endif()
string(JSON user_case SET "${builtin_case}"
    optimization constraints 0 type "\"user_volume\"")

string(JSON user_type GET "${user_case}" optimization constraints 0 type)
string(JSON builtin_rest REMOVE "${builtin_case}"
    optimization constraints 0 type)
string(JSON user_rest REMOVE "${user_case}" optimization constraints 0 type)
string(JSON equal EQUAL "${builtin_rest}" "${user_rest}")
if (NOT user_type STREQUAL "user_volume" OR NOT equal)
    message(FATAL_ERROR "FAIL: the copy of ${CASE}.case with the "
        "user_volume constraint differs from the case in more than the "
        "type of that constraint")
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

if (NOT EXISTS ${IN_TREE_EXE})
    message(FATAL_ERROR "FAIL: ${IN_TREE_EXE} does not exist, build the "
        "tests first")
endif()

# ............................................................................ #
# 3. Run

foreach(run builtin user in_tree)
    if (run STREQUAL "user")
        file(WRITE ${run_${run}}/${CASE}.case "${user_case}")
    else()
        file(WRITE ${run_${run}}/${CASE}.case "${builtin_case}")
    endif()
    run_step(prepare_${run} ${run_${run}}
        ${CMAKE_COMMAND} -E env NEKO_DIR=${NEKO_PREFIX}
        bash ${EXAMPLE_DIR}/prepare.sh)
endforeach()

run_step(run_builtin ${run_builtin}
    ${MPIEXEC} ${PREFLAGS} ${NUMPROC_FLAG} ${RANKS}
    ${example_build}/neko ${CASE}.case)
run_step(run_user ${run_user}
    ${MPIEXEC} ${PREFLAGS} ${NUMPROC_FLAG} ${RANKS}
    ${example_build}/neko ${CASE}.case)
run_step(run_in_tree ${run_in_tree}
    ${MPIEXEC} ${PREFLAGS} ${NUMPROC_FLAG} ${RANKS}
    ${IN_TREE_EXE} ${CASE}.case)

# ............................................................................ #
# 4. Compare

# The in-tree build against the installed one
file(GLOB in_tree_files RELATIVE ${run_in_tree}
    ${run_in_tree}/*.f[0-9][0-9][0-9][0-9][0-9]
    ${run_in_tree}/*.csv)
file(GLOB installed_files RELATIVE ${run_builtin}
    ${run_builtin}/*.f[0-9][0-9][0-9][0-9][0-9]
    ${run_builtin}/*.csv)
list(LENGTH in_tree_files n_in_tree)
if (n_in_tree EQUAL 0)
    message(FATAL_ERROR "FAIL: the in-tree run wrote no files")
endif()
if (NOT in_tree_files STREQUAL installed_files)
    message(FATAL_ERROR "FAIL: the in-tree build wrote the files "
        "${in_tree_files}, the installed build ${installed_files}")
endif()
foreach(file IN LISTS in_tree_files)
    execute_process(COMMAND ${CMAKE_COMMAND} -E compare_files
        ${run_in_tree}/${file} ${run_builtin}/${file}
        RESULT_VARIABLE differ)
    if (differ)
        message(FATAL_ERROR "FAIL: ${file} of the in-tree build differs "
            "from that of the installed build")
    endif()
endforeach()
message(STATUS "PASS: ${n_in_tree} files of the in-tree and the installed "
    "build identical")

# The user constraint against the built-in one
include(${CMAKE_CURRENT_LIST_DIR}/compare_runs.cmake)
