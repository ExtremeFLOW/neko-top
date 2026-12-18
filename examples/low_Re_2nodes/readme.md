# Low-Re POD, Two Nodes {#low-re-pod-2nodes}

This example is the two-node variant of [Low-Re POD](@ref low-re-pod), the POD
state-recovery low-Re mixer case used on LUMI-G. Read that page for the case
itself; this page lists what differs and how to run the variant.

## How it differs from `low_Re`

The two case files (`low_Re.case` and `low_Re_2nodes.case`) are byte for byte
identical, and so is `user.f90`. What differs is the size of the run:

| | `low_Re` | `low_Re_2nodes` |
| - | -------- | --------------- |
| Mesh (`prepare.sh` default) | 48 x 16 x 16 = 12 288 elements | 60 x 20 x 20 = 24 000 elements |
| Nodes | 1 | 2, or the number the job has (`SLURM_NNODES`) |
| Ranks | 8 Neko + 48 Python | 8 Neko + 48 Python per node, so 16 + 96 on two nodes |
| Layout variables | `NEKO_RANKS`, `PY_RANKS` | `RUN_NODES`, `NEKO_RANKS_PER_NODE`, `PY_RANKS_PER_NODE` |
| LUMI-G job script | `standard-g`, 15 h 10 min | `dev-g`, 20 min |
| Estimated Python memory | about 12 GB | about 23 GB |

The mesh keeps the aspect ratio of 3:1:1 of `low_Re`. The memory is the estimate
described under [Sizing](@ref pod_sizing), summed over all Python ranks. The
time limit of the job script of this variant is that of a short test on the
development partition.

## Building

As for `low_Re`: the POD software stack of the
[installation page](@ref installation-pod), then `./setup.sh -e`.
With the Cray compiler, Neko has to be built with `-hnocaf` in `NEKO_FCFLAGS`,
or the coupled launch aborts at start-up; see
[Troubleshooting](@ref pod_troubleshooting).

## Running on LUMI-G

For a LUMI submission, run `./run.sh --submit LUMI-G low_Re_2nodes`. The
example-specific job script `scripts/jobscripts/LUMI-G/low_Re_2nodes/default.sh`
sets up two full nodes, each with

- 8 Neko ranks, one GPU-backed rank per MI250x GCD
- 48 Python ranks, using the remaining CPU-only tasks

That job path generates `select_gpu` and `mpmd.conf` automatically before
calling `srun --multi-prog`, so the cluster-specific placement stays with the
example rather than in the generic MPMD helpers. The example's script refuses a
layout in which the two per-node counts do not add to 56. How the route from a
login to this command goes, and what has not been verified, is in
[POD on LUMI-G](@ref lumi-pod). No run on more than one node is known to have
completed.

## Running locally

As for `low_Re`, the example's `run.sh` takes the LUMI layout whenever `srun` is
on the `PATH`. To use `mpirun`, which has no notion of nodes in this script, ask
for it and give the total counts through the same variables, which are
multiplied by `RUN_NODES`:

```sh
NEKO_LAUNCHER=mpirun RUN_NODES=1 NEKO_RANKS_PER_NODE=4 PY_RANKS_PER_NODE=2 \
    ./run.sh low_Re_2nodes
```

The variable `NEKO_LAUNCHER_FLAGS` passes extra flags to `mpirun`, for instance
`--oversubscribe` for Open MPI when there are fewer cores than ranks. Some Open
MPI 5 installations fail on a launch of two different programs unless
`PMIX_MCA_pmdl=^ompi` is set in the environment: a troubleshooting hint, not a
requirement. The per-node check of 56 tasks applies to the `srun` path only. The
Python environment has to be active, or `PYTHON_BIN` set; see
[Environment variables](@ref pod_env) for the rest.

## Expected output

The same files as for [Low-Re POD](@ref low-re-pod), in `results/low_Re_2nodes`:
`neko.log` (Neko's log of rank 0), `neko-top.log` (Neko-TOP's log of rank 0),
`mpmd.log` (the output of the Python driver and the standard error of both
programs), `pod_time_coeffs.csv` with 21 rows (by arithmetic), and
`pod_singular_values.csv`.

The agreement with the checkpoint recovery was measured only on a coarse
version of `low_Re` (see [Measured agreement](@ref pod_measured)); this case,
with a larger mesh, was not run. The Python memory estimate for it is under
[sizing](@ref pod_sizing).

Not measured: the run time, local or on LUMI-G. POD state recovery has been
exercised on one LUMI-G node with the pilot example
[Low-Re POD, pilot](@ref low-re-pod-pilot) (HIP backend, Cray MPICH,
`srun --multi-prog`, including a requeued job); it has not been exercised on
more than one node, on another GPU backend (CUDA) or in runs larger than the
pilot. See the note in [POD state recovery](@ref unsteady_pod).
