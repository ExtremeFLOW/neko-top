#!/bin/bash
# ============================================================================ #
# Memory sampler for the POD pilot.
#
# Started in the background by the job script, on the node the batch script
# runs on (the first node of the job), with the PID of the job script as its
# argument, from the folder of the run. It samples until that process ends,
# the job script stops it, or $MONITOR_DIR is removed, and appends one
# tab-separated line every MONITOR_INTERVAL seconds to
# $MONITOR_DIR/node_<hostname>.tsv, after a header line if that file is new or
# empty. The job script points MONITOR_DIR at a live folder outside the folder
# of the run and appends the file to pilot_metrics/ once it has stopped this
# script. All sizes are MiB.
#
# Columns:
#   epoch                  Unix time of the sample
#   mem_used               node: MemTotal - MemAvailable (/proc/meminfo)
#   neko_rss, neko_n       summed RSS and count of the Neko processes
#   python_rss, python_n   summed RSS and count of the POD driver processes
#   checkpoints            optimiser checkpoint files written so far
#   gpu_<card>             VRAM in use on each GCD (amdgpu sysfs)
#
# A column that cannot be read on this system is written as NA.
# ============================================================================ #

watch_pid=$1
interval=${MONITOR_INTERVAL:-5}
out=${MONITOR_DIR:-.}/node_$(hostname).tsv

# GPU memory files, one per GCD
gpu_files=()
gpu_names=()
for f in /sys/class/drm/card[0-9]*/device/mem_info_vram_used; do
    [ -r "$f" ] || continue
    gpu_files+=("$f")
    card=${f#/sys/class/drm/}
    gpu_names+=("gpu_${card%%/*}")
done

function header {
    local h="epoch	mem_used	neko_rss	neko_n	python_rss	python_n	checkpoints"
    for g in "${gpu_names[@]}"; do h+="	$g"; done
    echo "$h"
}

# Summed RSS (MiB) and count of the processes whose PIDs are given.
function rss_of {
    if [ $# -eq 0 ]; then
        printf "\t0\t0"
        return
    fi
    ps -o rss= -p "$(echo "$@" | tr ' ' ',')" 2>/dev/null |
        awk '{s += $1; n++} END {printf "\t%d\t%d", s / 1024, n}'
}

function sample {
    local line
    line=$(date +%s)
    line+=$(awk '/^MemTotal:/ {t = $2} /^MemAvailable:/ {a = $2}
                 END {printf "\t%d", (t - a) / 1024}' /proc/meminfo)
    # shellcheck disable=SC2046
    line+=$(rss_of $(pgrep -x neko))
    # shellcheck disable=SC2046
    line+=$(rss_of $(pgrep -f pod_state_recover.py))
    line+="	$(find checkpoints -maxdepth 1 -type f -name '*.h5' \
        -not -name '*.partial.*' 2>/dev/null | wc -l)"
    for f in "${gpu_files[@]}"; do
        if [ -r "$f" ]; then
            line+="	$(($(cat "$f") / 1048576))"
        else
            line+="	NA"
        fi
    done
    echo "$line"
}

# ---------------------------------------------------------------------------- #
# Sample until the watched process ends or the output folder is removed.

[ -s "$out" ] || header >"$out"
while kill -0 "$watch_pid" 2>/dev/null && [ -d "$(dirname "$out")" ]; do
    sample >>"$out"
    sleep "$interval"
done
