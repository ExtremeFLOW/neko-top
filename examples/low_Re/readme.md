# Low-Re POD {#low-re-pod}

This example is the POD state-recovery low-Re mixer case used on LUMI-G. It is
the cluster-oriented POD example: the case is sized for GPUs, with Neko-TOP on
the GPUs and the Python POD driver on the CPU cores of the same nodes (see
[POD state recovery](@ref unsteady_pod)). The variant on two nodes is
[Low-Re POD, two nodes](@ref low-re-pod-2nodes).

## The case

A fluid with a passive scalar flows through a box of 6 x 2 x 2 units, at
Re = 300 and Pe = 300. The inflow velocity is a paraboloid and the inflow scalar
a smooth step across the height, which separates two species; both are set by
`user.f90`, which is also the initial condition. The objectives are a
scalar-mixing term in a region downstream of the design region and viscous and
Brinkman dissipation terms, all counted from time 10 on. The design is a
Brinkman-penalised one with a PDE filter and a RAMP, optimised with MMA for at
most 100 iterations, and it starts from three cylinders, two thin and one thick.

The numbers that matter for POD recovery:

| Quantity | Value |
| -------- | ----- |
| Mesh | 48 x 16 x 16 = 12 288 elements (`prepare.sh`), polynomial order 5 |
| Time | `end_time` 13.0, time step 2.6e-3, that is 5000 time steps |
| Fields per snapshot | 4 (u, v, w and the scalar) |
| `i_stream` | 250, so 20 snapshots plus the initial condition: 21 |
| `n_modes` | 21, the number of snapshots |
| `batch_size` | 10 |
| `write_modes` | off: mode output in `vtkhdf` format on several Python ranks needs an `h5py` built with MPI |

The snapshot count is arithmetic from the table, and has not been confirmed by
a run. The estimated memory of the Python side is about 12 GB over all Python
ranks (see [Sizing](@ref pod_sizing)).

## Building

The POD software stack of the [installation page](@ref installation-pod) is
needed, and for LUMI-G the build of [POD on LUMI-G](@ref lumi-pod). The example
is built with the others:

```sh
./setup.sh -e
```

With the Cray compiler, Neko has to be built with `-hnocaf` in `NEKO_FCFLAGS`,
or the coupled launch aborts at start-up; see
[Troubleshooting](@ref pod_troubleshooting).

## Running on LUMI-G

For a LUMI submission, run `./run.sh --submit LUMI-G low_Re`. The step by step
route from a login to this command, and what is and is not verified, is in
[POD on LUMI-G](@ref lumi-pod). The example-specific job script
`scripts/jobscripts/LUMI-G/low_Re/default.sh` sets up one full node:

- 8 Neko ranks, one GPU-backed rank per MI250x GCD
- 48 Python ranks, using the remaining CPU-only tasks

That job path generates `select_gpu` and `mpmd.conf` automatically before
calling `srun --multi-prog`, so the cluster-specific placement stays with the
example rather than in the generic MPMD helpers.

## Running locally

The example's `run.sh` uses the LUMI layout (`srun --multi-prog`, one GPU per
Neko rank) whenever `srun` is on the `PATH`. To launch it with `mpirun` instead,
for example on a workstation, ask for it:

```sh
NEKO_LAUNCHER=mpirun NEKO_RANKS=4 PY_RANKS=2 ./run.sh low_Re
```

`NEKO_RANKS` (default 8) and `PY_RANKS` (default 48) set the number of ranks of
the two programs; they are independent of each other, and the Python ranks may
not outnumber the elements. Extra flags for `mpirun` go in `NEKO_LAUNCHER_FLAGS`,
for instance `--oversubscribe` for Open MPI when there are fewer cores than
ranks. Some Open MPI 5 installations fail on a launch of two different programs
unless `PMIX_MCA_pmdl=^ompi` is set in the environment: a troubleshooting hint,
not a requirement. A build without a GPU backend runs the case on the CPU; the
case is sized for GPUs, and the run time has not been measured. The Python
environment has to be active, or `PYTHON_BIN` set. The other variables of the
launch are listed under [Environment variables](@ref pod_env).

The `mpirun` path of this script starts the Neko ranks after a delay of
`NEKO_STARTUP_DELAY` seconds, which defaults to 20 here; set it to 0 to start
at once.

## Expected output

In `results/low_Re`, once the run has ended without error:

- `neko.log`: Neko's log of rank 0, with one line `POD: streaming snapshot
  at step <n>, t = <time>` per streamed snapshot of every forward run.
  `neko-top.log` is Neko-TOP's own log of rank 0. Both are written when `run.sh`
  or the job runs the example, because `scripts/functions.sh` sets
  `NEKO_LOG_FILE` and `NEKO_TOP_LOG_FILE`.
- `mpmd.log`: the output of the Python driver, with its `POD energy capture`
  lines at the end of every forward run, and the standard error of both
  programs. Without `NEKO_LOG_FILE` and `NEKO_TOP_LOG_FILE`, in a direct start
  of the example's `run.sh`, it holds the logs of Neko and Neko-TOP as well.
- `pod_time_coeffs.csv`: the header `t,a1,...,a21` and one row per snapshot (21
  by the count above), overwritten at every iteration because `write_modes` is
  off.
- `pod_singular_values.csv`: one row per iteration.
- `adjoint_norm.csv`, the norm of the adjoint every 100 time steps, and the
  output of the optimiser.

No mode files and no reconstruction output are written. See
[Files in the run directory](@ref pod_files) for the details.

Measured: the agreement with the checkpoint recovery, on a 12 x 4 x 4 element
version of this case with 400 time steps (see
[Measured agreement](@ref pod_measured)), and the Python memory of that case
(see [the sizing](@ref pod_sizing)). The `POD energy capture` lines do not show
the truncation error of a run (see [Judging a run](@ref pod_judging)).

Not run: the shipped mesh, to completion. In a container limited to 8 GiB and shared
with other jobs it was killed during the set-up of the adjoint, with four Neko
ranks at 3.9 GB between them; the estimated peak of the Python side alone is 12 GB.

Not measured: the run time per iteration and of the whole case, on CPU or on
LUMI-G. POD state recovery has been exercised on one LUMI-G node with the pilot
example [Low-Re POD, pilot](@ref low-re-pod-pilot) (HIP backend, Cray MPICH,
`srun --multi-prog`, including a requeued job), not with this case; it has not
been exercised on more than one node, on another GPU backend (CUDA) or in runs
larger than the pilot. See the note in [POD state recovery](@ref unsteady_pod).
