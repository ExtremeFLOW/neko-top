#!/bin/bash

# Generic helpers for coupled Neko/Python ADIOS2 MPMD launches.
#
# This layer locates and validates the active MPMD runtime, then runs a mixed
# Python/Neko job through mpirun or srun --multi-prog. Cluster-specific
# placement remains separate so that it can build on this portable path.
#
# Environment variables read by the launch path, all optional:
#   NEKO_LAUNCHER        auto (default), mpirun or srun. auto picks srun inside
#                        a Slurm job, else mpirun, else srun.
#   NEKO_LAUNCHER_FLAGS  extra flags placed right after mpirun or srun, e.g.
#                        "--oversubscribe" for Open MPI on a workstation with
#                        fewer cores than ranks.
#   NEKO_STARTUP_DELAY   seconds the Neko ranks wait before they start
#                        (default 0).
#   PY_THREADS           OpenMP and BLAS threads per Python rank (default 1).
#   PYTHON_BIN           Python interpreter (default python3, else python).
#   NEKO_POD_OPEN_TIMEOUT
#                        seconds the POD driver waits to open the snapshot
#                        stream (unset: pySEMTools default); passed on to
#                        the Python ranks explicitly.
#   ADIOS2_DIR           ADIOS2 prefix; relative paths are taken under
#                        EXTERNAL_DIR (default <repository>/external).

# Find which python should be used
function mpmd_python_exe() {
    if [ -n "${PYTHON_BIN:-}" ]; then
        if [ -x "${PYTHON_BIN}" ]; then
            printf '%s\n' "${PYTHON_BIN}"
            return 0
        fi

        if command -v "${PYTHON_BIN}" >/dev/null 2>&1; then
            command -v "${PYTHON_BIN}"
            return 0
        fi

        echo "Error: PYTHON_BIN is set but not executable: ${PYTHON_BIN}" >&2
        return 1
    fi

    command -v python3 2>/dev/null || command -v python 2>/dev/null
}

function mpmd_find_repo_root() {
    local start_dir=$1
    local root_dir

    root_dir=$(realpath "${start_dir}")
    while [ ! -d "${root_dir}/sources" ] && [ "${root_dir}" != "/" ]; do
        root_dir="$(dirname "${root_dir}")"
    done

    if [ ! -d "${root_dir}/sources" ]; then
        echo "Error: could not locate repo root from ${start_dir}" >&2
        return 1
    fi

    printf '%s\n' "${root_dir}"
}

function mpmd_prepend_path_var() {
    local var_name=$1
    local path_value=$2
    local current_value

    if [ ! -d "${path_value}" ]; then
        return 0
    fi

    current_value=${!var_name:-}
    case ":${current_value}:" in
        *:"${path_value}":*) ;;
        *)
            if [ -n "${current_value}" ]; then
                export "${var_name}=${path_value}:${current_value}"
            else
                export "${var_name}=${path_value}"
            fi
            ;;
    esac
}

function mpmd_configure_local_runtime() {
    local root_dir=$1
    local repo_root
    local pyexe
    local pyver
    local legacy_dir

    repo_root=$(mpmd_find_repo_root "${root_dir}") || return 1

    if [ -z "${NEKO_DIR:-}" ] && [ -d "${repo_root}/external/neko" ]; then
        export NEKO_DIR="${repo_root}/external/neko"
    fi
    if [ -n "${NEKO_DIR:-}" ]; then
        mpmd_prepend_path_var PATH "${NEKO_DIR}/bin"
        mpmd_prepend_path_var LD_LIBRARY_PATH "${NEKO_DIR}/lib"
    fi

    if [ -z "${ADIOS2_DIR:-}" ] && [ -d "${repo_root}/external/adios2" ]; then
        export ADIOS2_DIR="${repo_root}/external/adios2"
    fi
    if [ -n "${ADIOS2_DIR:-}" ]; then
        # Resolve a relative prefix as scripts/dependencies.sh does.
        if [[ "${ADIOS2_DIR:0:1}" != "/" ]]; then
            ADIOS2_DIR="${EXTERNAL_DIR:-${repo_root}/external}/${ADIOS2_DIR}"
        fi
        ADIOS2_DIR=$(realpath "${ADIOS2_DIR}")
        export ADIOS2_DIR
        export ADIOS2_PATH="${ADIOS2_DIR}"
        mpmd_prepend_path_var PATH "${ADIOS2_DIR}/bin"
        mpmd_prepend_path_var LD_LIBRARY_PATH "${ADIOS2_DIR}/lib"
        mpmd_prepend_path_var LD_LIBRARY_PATH "${ADIOS2_DIR}/lib64"
        mpmd_prepend_path_var PKG_CONFIG_PATH "${ADIOS2_DIR}/lib/pkgconfig"
        mpmd_prepend_path_var PKG_CONFIG_PATH "${ADIOS2_DIR}/lib64/pkgconfig"

        # find_adios2 installs the Python bindings under the prefix.
        pyexe=$(mpmd_python_exe 2>/dev/null || true)
        if [ -n "${pyexe}" ]; then
            pyver=$("${pyexe}" -c 'import sys; print(f"{sys.version_info.major}.{sys.version_info.minor}")')
            mpmd_prepend_path_var PYTHONPATH \
                "${ADIOS2_DIR}/lib/python${pyver}/site-packages"
            mpmd_prepend_path_var PYTHONPATH \
                "${ADIOS2_DIR}/lib64/python${pyver}/site-packages"

            # Older versions of find_adios2 installed the bindings outside the
            # prefix, in <repository>/lib/pythonX.Y/site-packages. Keep using
            # such an install, with a notice on stdout (scripts/functions.sh
            # treats stderr output as a failure).
            legacy_dir="${repo_root}/lib/python${pyver}/site-packages"
            if [ ! -d "${ADIOS2_DIR}/lib/python${pyver}/site-packages" ] &&
                [ ! -d "${ADIOS2_DIR}/lib64/python${pyver}/site-packages" ] &&
                [ -d "${legacy_dir}/adios2" ]
            then
                echo "Notice: using the ADIOS2 Python bindings in" \
                    "${legacy_dir}, outside ADIOS2_DIR. Rebuild ADIOS2 with" \
                    "scripts/dependencies.sh to install them under the prefix."
                mpmd_prepend_path_var PYTHONPATH "${legacy_dir}"
            fi
        fi
    fi
}

function mpmd_validate_python_runtime() {
    local root_dir=$1
    local repo_root
    local validator
    local pyexe

    repo_root=$(mpmd_find_repo_root "${root_dir}") || return 1
    validator="${repo_root}/scripts/python/validate_mpmd_runtime.py"
    if [ ! -f "${validator}" ]; then
        echo "Error: Python runtime validator not found: ${validator}" >&2
        return 1
    fi

    pyexe=$(mpmd_python_exe) || {
        echo "Error: could not find python3 or python in PATH." >&2
        return 1
    }

    if ! "${pyexe}" -B "${validator}"; then
        echo "Error: the active Python runtime is not valid." >&2
        echo "Python: ${pyexe}" >&2
        echo "ADIOS2_DIR: ${ADIOS2_DIR:-<unset>}" >&2
        return 1
    fi

    export PYTHON_BIN="${pyexe}"
}

# Neko compiles its ADIOS2 code (io/nek_adios2.cpp) into libneko.a only when
# its configure found ADIOS2; the top-level CMakeLists.txt checks the same.
function mpmd_validate_neko_adios2() {
    local neko_lib=""
    local neko_objects
    local candidate

    if [ -z "${NEKO_DIR:-}" ]; then
        echo "Error: NEKO_DIR is not set; cannot check Neko for ADIOS2." >&2
        return 1
    fi
    for candidate in "${NEKO_DIR}"/lib/libneko.a "${NEKO_DIR}"/lib64/libneko.a
    do
        if [ -f "${candidate}" ]; then
            neko_lib=${candidate}
            break
        fi
    done
    if [ -z "${neko_lib}" ]; then
        echo "Error: no libneko.a under ${NEKO_DIR}/lib or lib64;" \
            "cannot check Neko for ADIOS2." >&2
        return 1
    fi

    # Capture the listing first: with pipefail, grep -q closing the pipe early
    # would make ar fail with SIGPIPE.
    if ! neko_objects=$(ar t "${neko_lib}"); then
        echo "Error: could not list ${neko_lib} with ar." >&2
        return 1
    fi
    if ! grep -q 'nek_adios2' <<< "${neko_objects}"; then
        echo "Error: Neko was not built with ADIOS2 support" \
            "(no nek_adios2 object in ${neko_lib})." >&2
        echo "Rebuild Neko after setting ADIOS2_DIR." >&2
        return 1
    fi
}

function mpmd_prepare_runtime() {
    local root_dir=$1

    mpmd_configure_local_runtime "${root_dir}" || return 1
    mpmd_validate_python_runtime "${root_dir}" || return 1
    mpmd_validate_neko_adios2
}

function mpmd_ensure_runtime() {
    local root_dir=${1:-${MAIN_DIR:-.}}

    mpmd_prepare_runtime "${root_dir}"
}

function mpmd_selected_launcher() {
    local requested=${NEKO_LAUNCHER:-auto}

    case "${requested}" in
        auto)
            if [ -n "${SLURM_JOB_ID:-}" ] && command -v srun >/dev/null 2>&1
            then
                printf 'srun\n'
                return 0
            fi

            if command -v mpirun >/dev/null 2>&1; then
                printf 'mpirun\n'
                return 0
            fi

            if command -v srun >/dev/null 2>&1; then
                printf 'srun\n'
                return 0
            fi

            echo "Error: neither mpirun nor srun was found in PATH." >&2
            return 1
            ;;
        srun|mpirun)
            if ! command -v "${requested}" >/dev/null 2>&1; then
                echo "Error: ${requested} was requested via" >&2
                echo "NEKO_LAUNCHER but is not available in PATH." >&2
                return 1
            fi

            printf '%s\n' "${requested}"
            return 0
            ;;
        *)
            echo "Error: NEKO_LAUNCHER must be one of:" >&2
            echo "auto, srun, mpirun." >&2
            return 1
            ;;
    esac
}

function mpmd_print_runtime_env() {
    echo "Using Python:       $(mpmd_python_exe 2>/dev/null || echo \
'<not found>')"
    echo "Using mpicc:        $(command -v mpicc 2>/dev/null || echo \
'<not found>')"
    echo "Using mpirun:       $(command -v mpirun 2>/dev/null || echo \
'<not found>')"
    echo "Using srun:         $(command -v srun 2>/dev/null || echo \
'<not found>')"
    echo "NEKO_LAUNCHER:      ${NEKO_LAUNCHER:-auto}"
    echo "Selected launcher:  $(mpmd_selected_launcher 2>/dev/null || echo \
'<unavailable>')"
    echo "CONDA_PREFIX:       ${CONDA_PREFIX:-<unset>}"
    echo "VIRTUAL_ENV:        ${VIRTUAL_ENV:-<unset>}"
    echo "ADIOS2_DIR:         ${ADIOS2_DIR:-<unset>}"
    echo "ADIOS2_PATH:        ${ADIOS2_PATH:-<unset>}"
    echo "PYTHONPATH:         ${PYTHONPATH:-<unset>}"
    echo "LD_LIBRARY_PATH:    ${LD_LIBRARY_PATH:-<unset>}"
    echo "---------------------------------------------------------"
}

# Print the srun --multi-prog rank field for count ranks starting at first:
# "first" for one rank, else "first-last". One line per program (rather than
# per rank) keeps the file below the 60000 bytes srun accepts.
function mpmd_rank_range() {
    local first=$1
    local count=$2

    if [ "${count}" -eq 1 ]; then
        printf '%s\n' "${first}"
    else
        printf '%s-%s\n' "${first}" "$((first + count - 1))"
    fi
}

# Remove the SST contact files (*.sst) an earlier, interrupted run left in the
# run directory, so that the new run cannot pick them up.
function mpmd_remove_stale_sst() {
    local run_dir=$1
    local sst_file

    for sst_file in "${run_dir}"/*.sst; do
        [ -e "${sst_file}" ] || continue
        echo "Removing stale SST contact file: ${sst_file}"
        rm -f "${sst_file}"
    done
}

# Report the outcome of an MPMD launch whose output went to a log file. Neko's
# error lines are copied to stderr, where scripts/functions.sh looks for them
# (the optimiser's runtime-limit message among them), and a failed launch is
# reported there with its exit status, which is returned.
function mpmd_report_launch() {
    local rc=$1
    local log_file=$2
    local launcher=$3

    grep -iE '\*\*\* error' "${log_file}" >&2 || true
    if [ "${rc}" -ne 0 ]; then
        echo "Error: the MPMD launch through ${launcher} failed with exit" \
            "status ${rc}. See ${log_file}." >&2
    fi
    return "${rc}"
}

function mpmd_launch_shared() {
    local case_path=$1
    local py_script=$2
    local neko_exe=$3
    local py_ranks=$4
    local neko_ranks=$5
    local log_file=$6
    local abs_case_path
    local abs_case_dir
    local abs_py_script
    local abs_neko_exe
    local pyexe
    local launcher
    local startup_delay
    local py_threads
    local py_cmd
    local neko_cmd
    local conf_file
    local rc
    local -a launcher_flags
    local -a launch_cmd

    if [ "${py_ranks}" -lt 1 ] || [ "${neko_ranks}" -lt 1 ]; then
        echo "Error: both Python and Neko need at least one MPI rank." >&2
        return 1
    fi

    abs_case_path=$(realpath "${case_path}") || return 1
    abs_case_dir=$(dirname "${abs_case_path}")
    abs_py_script=$(realpath "${py_script}") || return 1
    abs_neko_exe=$(realpath "${neko_exe}") || return 1
    pyexe=$(mpmd_python_exe) || return 1
    launcher=$(mpmd_selected_launcher) || return 1
    startup_delay=${NEKO_STARTUP_DELAY:-0}
    py_threads=${PY_THREADS:-1}
    read -r -a launcher_flags <<< "${NEKO_LAUNCHER_FLAGS:-}"

    mpmd_remove_stale_sst "${abs_case_dir}"

    # The launcher assigns MPMD roles; it does not split communicators. Neko
    # and the Python peer must perform matching MPI collectives after startup.
    # Python ranks are placed first, so the first Neko world rank is py_ranks.
    printf -v py_cmd \
        'cd %q && exec /usr/bin/env NEKO_COMM_ID=1 NEKO_CTRL_PEER_ROOT=%q ' \
        "${abs_case_dir}" "${py_ranks}"
    printf -v py_cmd '%sOMP_NUM_THREADS=%q OPENBLAS_NUM_THREADS=%q ' \
        "${py_cmd}" "${py_threads}" "${py_threads}"
    # Passed on explicitly: mpirun does not forward the environment to the
    # ranks on other nodes.
    if [ -n "${NEKO_POD_OPEN_TIMEOUT:-}" ]; then
        printf -v py_cmd '%sNEKO_POD_OPEN_TIMEOUT=%q ' \
            "${py_cmd}" "${NEKO_POD_OPEN_TIMEOUT}"
    fi
    printf -v py_cmd '%s%q %q %q' \
        "${py_cmd}" "${pyexe}" "${abs_py_script}" "${abs_case_path}"

    printf -v neko_cmd \
        'cd %q && sleep %q && exec /usr/bin/env NEKO_COMM_ID=0 ' \
        "${abs_case_dir}" "${startup_delay}"
    printf -v neko_cmd '%sNEKO_CTRL_PEER_ROOT=0 %q %q' \
        "${neko_cmd}" "${abs_neko_exe}" "${abs_case_path}"

    if [ "${launcher}" = "mpirun" ]; then
        launch_cmd=(
            mpirun
            "${launcher_flags[@]}"
            --tag-output
            -n "${py_ranks}"
            /bin/bash
            -c
            "${py_cmd}"
            :
            -n "${neko_ranks}"
            /bin/bash
            -c
            "${neko_cmd}"
        )
    else
        conf_file=$(mktemp "${TMPDIR:-/tmp}/mpmd.XXXXXX.conf") || return 1
        {
            printf '%s /bin/bash -c %q\n' \
                "$(mpmd_rank_range 0 "${py_ranks}")" "${py_cmd}"
            printf '%s /bin/bash -c %q\n' \
                "$(mpmd_rank_range "${py_ranks}" "${neko_ranks}")" \
                "${neko_cmd}"
        } > "${conf_file}"

        launch_cmd=(
            srun
            "${launcher_flags[@]}"
            --unbuffered
            --multi-prog
            "${conf_file}"
        )
    fi

    printf 'Launching shared MPI job:'
    printf ' %q' "${launch_cmd[@]}"
    printf '\n'

    rc=0
    "${launch_cmd[@]}" > "${log_file}" 2>&1 || rc=$?
    if [ -n "${conf_file:-}" ]; then
        rm -f "${conf_file}"
    fi

    mpmd_report_launch "${rc}" "${log_file}" "${launcher}"
}
