#!/bin/bash
# ============================================================================ #
# Summary of a POD pilot run.
#
#   ./summarise.sh [folder]
#
# Reads the files of one pilot run in the folder (default: the current one):
# the launch log mpmd.log (output of the Python driver, standard error of both
# programs), Neko's log neko.log (job header, gather-scatter, time steps),
# Neko-TOP's log neko-top.log (optimiser iterations, restarts) and error.log,
# all also in the run_NN/ folders that hold the logs of the job before each
# requeue, the optimiser checkpoints, and pilot_metrics/. Neko's and Neko-TOP's
# logs are looked for under the names in NEKO_LOG_FILE and NEKO_TOP_LOG_FILE
# when these are set, as scripts/functions.sh does. Prints what the pilot is
# there to check, each line starting with OK, CHECK or INFO. See readme.md for
# what the numbers are compared with.
#
# The job script calls this when the job ends; it can be run by hand on a
# results or log folder at any time.
# ============================================================================ #

dir=${1:-.}
if [ ! -d "$dir" ]; then
    echo "Usage: $0 [folder]" >&2
    exit 1
fi
cd "$dir" || exit 1

case_file=$(find . -maxdepth 1 -name '*.case' | head -n 1)
if [ -z "$case_file" ]; then
    echo "CHECK  no case file in $(pwd)"
    exit 1
fi
case_name=$(basename "${case_file%.case}")

# Logs of a given name in the order they were written: the requeued parts
# first.
function logs_named {
    find . -maxdepth 2 -type f -name "$1" | sort |
        awk '{ print (/run_/ ? "0" : "1") "\t" $0 }' | sort | cut -f2
}
neko_log_name=$(basename -- "${NEKO_LOG_FILE:-neko.log}")
top_log_name=$(basename -- "${NEKO_TOP_LOG_FILE:-neko-top.log}")
mapfile -t mpmd_logs < <(logs_named mpmd.log)
mapfile -t neko_logs < <(logs_named "$neko_log_name")
mapfile -t top_logs < <(logs_named "$top_log_name")
mapfile -t error_logs < <(logs_named error.log)

# First value of a key in the case file, from the line given as the second
# argument on (a pattern; default: the whole file).
function value_of {
    awk -v key="\"$1\":" -v from="${2:-.}" '
        $0 ~ from { on = 1 }
        on && index($0, key) {
            sub(/^[^:]*: */, ""); sub(/,[ \t]*$/, ""); gsub(/"/, "")
            print; exit
        }' "$case_file"
}
function count_in {
    local pattern=$1 && shift
    [ $# -eq 0 ] && echo 0 && return
    cat "$@" 2>/dev/null | grep -a -c -- "$pattern"
}
function report {
    printf '%-6s %s\n' "$1" "$2"
}

max_iterations=$(value_of max_iterations '"optimization"')
steps=$(awk -v T="$(value_of end_time)" -v dt="$(value_of timestep)" \
    'BEGIN { printf "%d", T / dt + 0.5 }')
n_modes=$(value_of n_modes)

echo "POD pilot summary: $(pwd)"
echo "Case $case_name: $steps steps per solve, $max_iterations iterations," \
    "$n_modes modes, max_runtime $(value_of max_runtime '"optimization"')"
echo

# ---------------------------------------------------------------------------- #
echo "Launch"

if [ ${#mpmd_logs[@]} -eq 0 ]; then
    report CHECK "no mpmd.log: the coupled launch did not start"
else
    report INFO "${#mpmd_logs[@]} launch log(s), ${#neko_logs[@]} Neko log(s) ($neko_log_name), ${#top_logs[@]} Neko-TOP log(s) ($top_log_name)"
fi

# A failed launch is reported in the standard error of the run script,
# error.log; the launch log says why.
launch_failures=$(cat /dev/null "${error_logs[@]}" 2>/dev/null |
    awk '/MPMD launch through .* failed/' | sort | uniq -c)
if [ -n "$launch_failures" ]; then
    report CHECK "the coupled launch failed:"
    awk '{ print "         " $0 }' <<< "$launch_failures"
fi

ranks=$(grep -a -h -m 1 'Running on:' /dev/null "${neko_logs[@]}" 2>/dev/null | head -n 1)
[ -n "$ranks" ] && report INFO "$(echo "$ranks" | sed 's/^ *//')"
if echo "$ranks" | grep -q 'thrds'; then
    report CHECK "Neko ran with more than one thread per rank (OMP_NUM_THREADS)"
fi

comm=$(grep -a -h 'Comm  *:' /dev/null "${neko_logs[@]}" 2>/dev/null |
    sed 's/.*: *//' | sort | uniq -c | awk '{ printf "%s%s (%d)", s, $2 (NF > 2 ? " " $3 : ""), $1; s = ", " }')
if [ -z "$comm" ]; then
    report CHECK "no gather-scatter line in the Neko log"
elif echo "$comm" | grep -qv 'Device MPI' || echo "$comm" | grep -q ','; then
    report CHECK "gather-scatter communication: $comm, expected Device MPI only"
else
    report OK "gather-scatter communication: $comm"
fi

errors=$(cat /dev/null "${mpmd_logs[@]}" "${error_logs[@]}" 2>/dev/null |
    grep -a -i '\*\*\* error' |
    grep -v 'Optimizer stopped due to runtime limit' | sort | uniq -c)
if [ -n "$errors" ]; then
    report CHECK "errors in the logs:"
    echo "$errors" | sed 's/^/         /'
elif [ ${#mpmd_logs[@]} -gt 0 ] && [ -z "$launch_failures" ]; then
    report OK "no error message other than the runtime limit"
fi
echo

# ---------------------------------------------------------------------------- #
echo "Optimisation, checkpoints and restart"

forward=$(count_in 'POD energy capture' "${mpmd_logs[@]}")
# The optimiser's iteration: the section header "Iteration N of M", or
# "Iteration : N" after a restart from a checkpoint.
last_iteration=$(cat /dev/null "${top_logs[@]}" 2>/dev/null | awk '
    /Iteration [0-9]+ of [0-9]+/ {
        i = $0; sub(/.*Iteration /, "", i); sub(/ .*/, "", i)
    }
    /Iteration +:[ \t]+[0-9]+[ \t]*$/ { i = $(NF) }
    END { print i }')
stops=$(count_in 'Optimizer stopped due to runtime limit' "${mpmd_logs[@]}")
restarts=$(count_in 'Restarted simulation from checkpoint' "${top_logs[@]}")
checkpoints=$(find checkpoints -maxdepth 1 -type f -name '*.h5' \
    -not -name '*.partial.*' 2>/dev/null | wc -l)
hdf5_close=$(count_in 'Failed to close HDF5' "${mpmd_logs[@]}" \
    "${error_logs[@]}")

report INFO "$forward forward solves finished (POD energy capture blocks)"
if [ "${last_iteration:-0}" -eq "$max_iterations" ] 2>/dev/null; then
    report OK "reached iteration $last_iteration of $max_iterations"
else
    report CHECK "last iteration started: ${last_iteration:-none} of $max_iterations"
fi
if [ "$checkpoints" -gt 0 ]; then
    report OK "$checkpoints optimiser checkpoint file(s) in checkpoints/"
else
    report CHECK "no optimiser checkpoint (*.h5) in checkpoints/: HDF5 output"
fi
if [ "$stops" -gt 0 ] && [ "$restarts" -ge "$stops" ]; then
    report OK "stopped at the runtime limit $stops time(s), restarted from a checkpoint $restarts time(s)"
elif [ "$stops" -gt 0 ]; then
    report CHECK "stopped at the runtime limit $stops time(s), restarted $restarts time(s)"
else
    report CHECK "never stopped at the runtime limit: the requeue was not exercised"
fi
if [ "$hdf5_close" -gt 0 ]; then
    report CHECK "'Failed to close HDF5' printed $hdf5_close time(s)"
fi
echo

# ---------------------------------------------------------------------------- #
echo "Neko log"

# One line per solve: the mean step time leaves out the first 10 steps, which
# hold the autotuning. $(NF) rather than $NF: with the latter, mawk 1.3.4 sets
# NF to 0 in the other rules, which breaks the pressure and CFL columns.
solves=$(cat /dev/null "${neko_logs[@]}" 2>/dev/null | awk '
    function flush_solve(state) {
        if (n == 0) return
        printf "%s\t%s\t%d\t%.4f\t%.2f\t%.3f\n", kind, state, n,
            (nt > 0 ? t / nt : 0), (np > 0 ? p / np : 0), cfl
    }
    /Starting simulation/ {
        flush_solve("cut")
        kind = (/Adjoint/ ? "adjoint" : "forward")
        n = 0; t = 0; nt = 0; p = 0; np = 0; cfl = 0
    }
    /Total time for step/ {
        n++
        if (n > 10) { t += $(NF); nt++ }
    }
    /\| *(Adjoint )?Pressure / { p += $(NF - 2); np++ }
    /CFL:/ && kind == "forward" {
        for (i = 1; i < NF; i++) if ($i == "CFL:" && $(i + 1) + 0 > cfl) cfl = $(i + 1) + 0
    }
    /Normal end/ { flush_solve("ended"); n = 0 }
    END { flush_solve("cut") }')

if [ -z "$solves" ]; then
    report CHECK "no time steps found in the Neko log"
else
    logged=$(echo "$solves" | wc -l)
    whole=$(echo "$solves" | awk -F'\t' -v s="$steps" '$2 == "ended" && $3 >= s' | wc -l)
    # A job stopped at the runtime limit has finished its solves; every
    # forward solve the driver saw should be in the log with its adjoint.
    if [ "$whole" -ge $((2 * forward - 1)) ] && [ "$forward" -gt 0 ]; then
        report OK "$whole whole solves in the log for $forward forward solves of the driver"
    else
        report CHECK "$whole whole solves in the log ($logged started) for $forward forward solves of the driver: the log stops early"
    fi
    echo "$solves" | awk -F'\t' '
        { k = $1; n[k]++; t[k] += $4; p[k] += $5; if ($6 > c[k]) c[k] = $6
          if (min[k] == "" || $4 < min[k]) min[k] = $4
          if ($4 > max[k]) max[k] = $4 }
        END {
            for (k in n) {
                printf "INFO   %s: %d solves, %.4f s per step (%.4f to %.4f), %.2f pressure iterations per step",
                    k, n[k], t[k] / n[k], min[k], max[k], p[k] / n[k]
                if (k == "forward") printf ", largest CFL %.3f", c[k]
                printf "\n"
            }
        }' | sort
fi
echo

# ---------------------------------------------------------------------------- #
echo "POD driver"

if [ ${#mpmd_logs[@]} -gt 0 ]; then
    cat "${mpmd_logs[@]}" | grep -a "sum first" | sed 's/.*: *//; s/%//' |
        awk -v m="$n_modes" '
            { n++; if (min == "" || $1 < min) min = $1; if ($1 > max) max = $1 }
            END { if (n) printf "INFO   energy captured by %d modes: %.2f to %.2f %% over %d forward solves\n", m, min, max, n
                  else print "CHECK  no POD energy capture line in mpmd.log" }'
    # Seconds between snapshots, from the time stamps of the driver
    cat "${mpmd_logs[@]}" | grep -a 'Loaded snapshot in buffer' |
        awk '{ split($2, c, /[:,]/); s = c[1] * 3600 + c[2] * 60 + c[3] + c[4] / 1000
               if (NR > 1 && s > last && s - last < 600) { sum += s - last; n++ }
               last = s }
             END { if (n) printf "INFO   %.2f s between snapshots (mean of %d intervals)\n", sum / n, n }'
    cat "${mpmd_logs[@]}" | grep -a -m 1 'shape of the modes' |
        sed 's/.*update is /INFO   modes per Python rank: /'
fi
if [ -f pod_time_coeffs.csv ]; then
    report INFO "pod_time_coeffs.csv: $(($(wc -l <pod_time_coeffs.csv) - 1)) snapshots"
fi
echo

# ---------------------------------------------------------------------------- #
echo "Memory on the first node (MiB) and wall time"

for f in pilot_metrics/node_*.tsv; do
    [ -f "$f" ] || continue
    awk -F'\t' 'NR == 1 { for (i = 1; i <= NF; i++) name[i] = $i; next }
        { for (i = 2; i <= NF; i++) if ($i != "NA" && $i + 0 > max[i] + 0) max[i] = $i }
        END {
            printf "INFO   peak"
            for (i = 2; i <= NF; i++) if (name[i] !~ /_n$|checkpoints/) printf "  %s %d", name[i], max[i]
            printf "\n"
        }' "$f"
done
for f in pilot_metrics/sacct_*.txt; do
    [ -f "$f" ] || continue
    report INFO "$f:"
    column -t -s '|' "$f" 2>/dev/null | cut -c1-150 | sed 's/^/         /'
done
exit 0
