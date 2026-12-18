#!/bin/bash
# ============================================================================ #
# Memory sampler for the LHC3 pilot runs.
#
# Started by `select_gpu` (written by the job script) on the first rank of
# every node, with the PID of that rank as its argument. It samples until that
# process ends and writes one tab-separated line every MONITOR_INTERVAL
# seconds to $MONITOR_DIR/node_<hostname>.tsv. All sizes are MiB.
#
# Columns:
#   epoch              Unix time of the sample
#   mem_used           node: MemTotal - MemAvailable (/proc/meminfo)
#   anon               node: AnonPages, i.e. heap memory of all processes
#   numaN_anon         AnonPages of NUMA domain N (two ranks per domain)
#   neko_rss, neko_n   summed RSS and count of the Neko processes on the node
#   cgroup, cgroup_max the job's memory cgroup: current use and its peak
#                      (the peak needs cgroup v1 or a kernel with memory.peak)
#   gpu_<card>         VRAM in use on each GCD (amdgpu sysfs)
# First node only:
#   ckpt_files, ckpt   number and size of the forward checkpoint files
#   iterations         "Starting iteration" lines in output.log so far
#   neko_log           size of the Neko log
#
# A column that cannot be read on this system is written as NA.
# ============================================================================ #

watch_pid=$1
interval=${MONITOR_INTERVAL:-30}
out=${MONITOR_DIR:-.}/node_$(hostname).tsv
first_node=false
[[ "${SLURM_NODEID:-0}" == "0" ]] && first_node=true

# ---------------------------------------------------------------------------- #
# Find the job's memory cgroup: Slurm enforces the node limit there.

cg_cur=""
cg_max=""
v1=$(grep -m1 ':memory:' /proc/self/cgroup | cut -d: -f3)
if [ -n "$v1" ]; then
    dir=/sys/fs/cgroup/memory$v1
    cur_file=memory.usage_in_bytes
    max_file=memory.max_usage_in_bytes
else
    dir=/sys/fs/cgroup$(grep -m1 '^0::' /proc/self/cgroup | cut -d: -f3)
    cur_file=memory.current
    max_file=memory.peak
fi
while [[ "$dir" == /sys/fs/cgroup/* && "$(basename "$dir")" != job_* ]]; do
    dir=$(dirname "$dir")
done
if [[ "$(basename "$dir")" == job_* ]]; then
    [ -r "$dir/$cur_file" ] && cg_cur=$dir/$cur_file
    [ -r "$dir/$max_file" ] && cg_max=$dir/$max_file
fi

# GPU memory files, one per GCD
gpu_files=()
gpu_names=()
for f in /sys/class/drm/card[0-9]*/device/mem_info_vram_used; do
    [ -r "$f" ] || continue
    gpu_files+=("$f")
    card=${f#/sys/class/drm/}
    gpu_names+=("gpu_${card%%/*}")
done

numa_files=(/sys/devices/system/node/node[0-9]*/meminfo)

# ---------------------------------------------------------------------------- #
# Helpers

function mib_of_file {
    if [[ -n "$1" && -r "$1" ]]; then
        echo $(($(cat "$1") / 1048576))
    else
        echo NA
    fi
}

function header {
    local h="epoch	mem_used	anon"
    for f in "${numa_files[@]}"; do
        n=${f%/meminfo}
        h+="	numa${n##*/node}_anon"
    done
    h+="	neko_rss	neko_n	cgroup	cgroup_max"
    for g in "${gpu_names[@]}"; do h+="	$g"; done
    $first_node && h+="	ckpt_files	ckpt	iterations	neko_log"
    echo "$h"
}

function sample {
    local line
    line=$(date +%s)
    line+=$(awk '/^MemTotal:/ {t = $2} /^MemAvailable:/ {a = $2}
                 /^AnonPages:/ {p = $2}
                 END {printf "\t%d\t%d", (t - a) / 1024, p / 1024}' /proc/meminfo)
    for f in "${numa_files[@]}"; do
        line+=$(awk '/AnonPages:/ {printf "\t%d", $4 / 1024}' "$f")
    done
    line+=$(ps -C neko -o rss= |
        awk '{s += $1; n++} END {printf "\t%d\t%d", s / 1024, n}')
    line+="	$(mib_of_file "$cg_cur")	$(mib_of_file "$cg_max")"
    for f in "${gpu_files[@]}"; do line+="	$(mib_of_file "$f")"; done

    if $first_node; then
        line+=$(find checkpoints -maxdepth 1 -type f \
            -name 'forward_checkpoint*' -printf '%s\n' 2>/dev/null |
            awk '{s += $1; n++} END {printf "\t%d\t%d", n, s / 1048576}')
        local iterations
        iterations=$(grep -c 'Starting iteration' output.log 2>/dev/null)
        line+="	${iterations:-NA}"
        if [[ -n "$NEKO_LOG_FILE" && -f "$NEKO_LOG_FILE" ]]; then
            line+="	$(($(stat -c %s "$NEKO_LOG_FILE") / 1048576))"
        else
            line+="	NA"
        fi
    fi
    echo "$line"
}

# ---------------------------------------------------------------------------- #
# Sample until the watched process ends

[ -s "$out" ] || header >"$out"
while kill -0 "$watch_pid" 2>/dev/null; do
    sample >>"$out"
    sleep "$interval"
done
