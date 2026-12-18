# Low-Re POD, pilot {#low-re-pod-pilot}

This example is the folder `examples/unsteady_mixer/POD/pilot`, next to the
POD cases of the [unsteady mixer](@ref unsteady-mixer). It was
`examples/low_Re_pilot` until the mixer cases were reorganised; the case file
keeps the name `low_Re_pilot.case`.

A short run of [Low-Re POD](@ref low-re-pod) on LUMI-G: four design
iterations of 1000 time steps each, about ten minutes of run time on one node,
in two parts. It is there to be run before a longer POD job, on a new build or
on a new number of nodes, and answers in one submission:

- does the coupled launch of Neko-TOP and the Python driver start;
- does the gather-scatter use GPU-aware MPI;
- are the optimiser checkpoints written, and does a requeued job resume from
  them;
- what do a forward and an adjoint time step cost, and how much memory do the
  Neko ranks, the Python ranks and the GPUs use;
- are the logs of Neko and of Neko-TOP whole at the end of the run.

The timings and memory figures on this page are from a complete run on one
LUMI-G node (see [POD on LUMI-G](@ref lumi-pod)).

## The case

`low_Re_pilot.case` is `low_Re.case` with these changes; `user.f90` is the same
file.

| Quantity | `low_Re` | `low_Re_pilot` | Why |
| -------- | -------- | -------------- | --- |
| `end_time` | 13.0 (5000 steps) | 2.6 (1000 steps) | a forward and an adjoint run in about 45 s |
| Objectives `start_time` | 10.0 | 1.3 | the objectives act in the second half of the run |
| `i_stream` | 250 | 50 | 21 snapshots, as in `low_Re` |
| `n_modes` | 21 | 4 | fewer modes than snapshots, so the truncation at every batch is exercised |
| `max_iterations` | 100 | 4 | |
| `max_runtime` | not set | 2 minutes 50 seconds | the optimiser stops and the job is requeued, see below |

The mesh follows the number of nodes of the job, so that every GPU has the load
it has in `low_Re`: `prepare.sh` makes 48 x 16 x 16 elements on one node,
60 x 20 x 20 on two and 96 x 32 x 32 on eight (12 000 to 12 288 elements per
node, order 5). The rank layout is that of
[Low-Re POD, two nodes](@ref low-re-pod-2nodes), whose `run.sh` this example
calls: 8 Neko and 48 Python ranks on every node.

The run is too short for the flow to develop, so the designs and the objective
values mean nothing. The pilot tests the machinery.

## What the job does

The job script `scripts/jobscripts/LUMI-G/unsteady_mixer/POD/pilot/default.sh` asks for one
node on `dev-g` for 30 minutes and sets what belongs to this kind of run:

| Setting | Value | Remark |
| ------- | ----- | ------ |
| `NEKO_GS_COMM` | `MPIGPU` | GPU-aware MPI for the gather-scatter. The other POD job scripts leave the default of the example scripts, host MPI. |
| `OMP_NUM_THREADS` | 1 | One thread per Neko rank, also with a Neko built with OpenMP: the Python ranks use the other cores. |
| `NEKO_GS_STRTGY` | 3 | As in the other LUMI-G job scripts. |
| `MPICH_GPU_SUPPORT_ENABLED`, `MPICH_DMAPP_APP_IS_WORLD`, `SLURM_KILL_BAD_EXIT` | 1 | As in the other POD job scripts. |

The optimiser evaluates the starting design and then one design per iteration;
every evaluation is a forward and an adjoint run, 2000 time steps. With
`max_runtime` at 2 minutes 50 seconds (170 s) the optimiser stops after an
iteration when the time since its initialisation plus the average iteration
time exceeds 99 % of that, 168.3 s. It then writes a checkpoint and prints
`Optimizer stopped due to runtime limit`.
`scripts/functions.sh` then requeues the job, and the next part of the job
resumes from the checkpoint of the highest iteration (see
[Time limits and requeueing](@ref clusters-requeue)).

A run on LUMI-G (one node, 8 Neko GPU ranks and 48 Python ranks), made with a
limit of 4 minutes, finished all four iterations without stopping. It took about
47 s from the optimiser's initialisation to the start of iteration 1, and the
iterations took 51, 42, 43 and 43 s (about 18.6 s for the forward solve and
23.2 s for the adjoint solve). With these times the first part is expected to
stop after iteration 2 (47 + 51 + 51 = 149 s after iteration 1, no stop; 47 + 93
+ 46.5 = 186.5 s after iteration 2, stop) and the second part to run iterations
3 and 4.

A complete run with the limit at 2 minutes 50 seconds on one node ended as
expected, in two parts:

- Part 1 evaluated the starting design, ran iterations 1 and 2, stopped at the
  runtime limit and was requeued.
- Part 2 printed `Restarted simulation from checkpoint.`, evaluated the restored
  design again, ran iterations 3 and 4 and ended at `max_iterations`.
- `summarise.sh` reported one stop at the runtime limit, one restart from a
  checkpoint, 4 optimiser checkpoint files and 6 forward solves.
- The launch step of each part took about 2 min 47 s (2:46 and 2:48). In both
  parts the three forward solves finished about 21 s, 66 s and 111 s after the
  streams opened, about 45 s per iteration, and the start-up of the restarted
  part was as long as that of the first part.
- Before each launch the job spent about 2 minutes on preparation (mesh
  generation, the check of the Python runtime, the start-up delay). The requeued
  job waited about 2.5 minutes in the queue.
- The objective went from 12.9407 to 12.9334 over the four iterations, the same
  values as an uninterrupted run with a limit of 4 minutes.

A run more than about 13 % slower stops after iteration 1 already (the check
there is 149 s against the threshold of 168.3 s), and one more than about a
quarter faster does not stop at all. A restarted part first evaluates the
restored design again (a forward and an adjoint solve) before its first
iteration, so its start-up is at least as long as that of a fresh run. If the
start-up plus two iterations exceeds the threshold, the second part stops once
more after iteration 3, and the pilot ends in three parts. A slower run stops
earlier and is requeued more often; every part advances by at least one
iteration, so there are at most three requeues. The job script refuses to start
a part after the fourth requeue (`PILOT_MAX_RESTARTS`), so that a restart that
does not advance cannot loop.

## Before submitting

1. Build Neko-TOP with the POD software and the `prepare.env` you intend to use
   for the longer runs ([POD on LUMI-G](@ref lumi-pod)):
   `./setup.sh -d HIP -e`. The pilot is only as good a test as the build is
   the real one.
   `NEKO_FCFLAGS` in `prepare.env` has to contain `-hnocaf`, and Neko's
   configure summary has to read `Coarray Fortran: no`: with the Cray compiler a
   Neko built without it aborts at start-up in the coupled launch (see
   [Troubleshooting](@ref pod_troubleshooting) and the check in
   [POD on LUMI-G](@ref lumi-pod-steps)). The Neko also needs an
   `adios2_initialize_` that takes the stream-open time-out as a pointer (see
   [Troubleshooting](@ref pod_troubleshooting)).
2. Start from an empty log folder. The optimiser resumes from any checkpoint it
   finds in `logs/unsteady_mixer/POD/pilot/checkpoints`, so files of an earlier pilot would
   turn a fresh run into a restart.

## Submit

```sh
./run.sh --submit LUMI-G --clean --re-run unsteady_mixer/POD/pilot
```

`--clean` empties `logs/unsteady_mixer/POD/pilot`, and `--re-run` submits although
`results/unsteady_mixer/POD/pilot` exists; the results of an earlier pilot are replaced when
the new one ends, so move them first if you want to keep them. Add `--dry-run`
to stage the job without submitting it.

## What is recorded

After a clean end everything is in `results/unsteady_mixer/POD/pilot`; after a requeue or a
failure it stays in `logs/unsteady_mixer/POD/pilot`, and the last part of a requeued job
moves it to the results folder when it ends cleanly.

| File | Content |
| ---- | ------- |
| `pilot_metrics/summary.txt` | The checks and numbers below, written by `summarise.sh` when the job ends. |
| `pilot_metrics/node_<host>.tsv` | Every 5 s on the first node: memory in use, resident memory of the Neko ranks and of the Python ranks, number of optimiser checkpoints, VRAM per GCD. MiB. The columns are listed at the top of `monitor.sh`. One header, the samples of all parts of a requeued job in order. The job script appends them when it exits, see below. |
| `pilot_metrics/job_<id>_<part>.tsv` | Job, nodes, commits of Neko-TOP and Neko, md5 sum of the executable, for every part of the job. |
| `pilot_metrics/sacct_<id>.txt` | Slurm accounting of all parts of the job (elapsed time, MaxRSS). |
| `mpmd.log`, `neko.log`, `neko-top.log` | The launch log (output of the Python driver and standard error of both programs), Neko's log of rank 0 (job header, time steps, `POD: streaming snapshot`) and Neko-TOP's log of rank 0 (the optimiser), of the last part of the job; those of the earlier parts are in `run_01`, `run_02`, ... The two logs are written under these names when `run.sh` or the job runs the example, and under the names in `NEKO_LOG_FILE` and `NEKO_TOP_LOG_FILE` if you set them (see [Which log to read](@ref pod_logs)). |
| `checkpoints/` | The optimiser checkpoints, one per iteration. |

While the job runs, the sampler writes to `logs/unsteady_mixer/POD/.pilot_monitor_<jobid>/`,
beside the run folder, and the job script appends the samples to
`pilot_metrics/node_<host>.tsv` when it exits. A job that is killed for good
before it does so leaves the samples in `node_<host>.tsv` in that folder.

`./summarise.sh <folder>` prints the summary again, for a results folder or for
a log folder while the job is running or after it failed.

## Reading the summary

Every line starts with `OK`, `CHECK` or `INFO`. A `CHECK` line is something to
look at before a longer run is submitted.

| Line | Expected | If not |
| ---- | -------- | ------ |
| Gather-scatter communication | `Device MPI` only | `MPI` is host MPI: the setting did not reach Neko. `auto` means Neko chose by a benchmark of its own. |
| `Running on:` | 8 MPI ranks per node, no threads | Threads mean `OMP_NUM_THREADS` did not reach the Neko ranks, which then compete with the Python ranks for cores. |
| Errors in the logs | none but the runtime limit | The message says which program stopped; see [Failure behaviour](@ref pod_failure). |
| Iterations | iteration 4 of 4 reached | The job did not finish; the launch log of the last part says why. |
| Optimiser checkpoints | one `.h5` file per iteration | None means they were not written, which a build without HDF5 cannot do; the launch log has the message. |
| Runtime limit and restart | stopped at least once, and restarted as often | A stop without a restart means the requeued part started from scratch or did not start. Never stopped means the run was faster than expected: lower `max_runtime` in the case file to exercise the requeue. |
| Whole solves in the logs | two per forward run of the driver, less one for the last | Fewer means the log stops before the run does. This happened in earlier POD runs on LUMI-G, where the log stopped at a step in which Neko wrote another file while the run went on. |
| Seconds per step | see below | |
| Energy captured | printed for information | It depends on the flow, which is not developed here. |
| Memory | Python peak of about 6 GB on one node by the [estimate](@ref pod_sizing); the run on LUMI-G peaked at 13 845 MiB for the Python ranks, 17 942 MiB for the Neko ranks and 39 795 MiB in use on the node, and 4090 MiB per GPU | Much more than the measured values means the layout differs; size the Python memory of the longer run from the measured value, not from the estimate. |

**Step times.** The run on one LUMI-G node took 0.0181 s per forward step (1.06
pressure iterations per step) and 0.0227 s per adjoint step (1.00 pressure
iterations per step), over the 48 x 16 x 16 elements of order 5. Earlier POD
runs of the `low_Re` case on two and on eight nodes, at the same load per GPU
but with host-MPI gather-scatter, took 2 to 4 times as long per step as on one
node. On more than one node the pilot shows whether GPU-aware MPI brings the
step time back to the one-node value.

## More nodes

Change `#SBATCH --nodes` in the job script, or in a copy of it; the mesh and the
ranks follow. The results folder has the same name for every node count, so
move `results/unsteady_mixer/POD/pilot` aside between runs, for instance to
`results/unsteady_mixer/POD/pilot_1node`. `dev-g` takes the small node counts; for eight
nodes check the limits of the partition first.

## Limits of the pilot

- Memory is sampled on the first node only, every 5 s, and can miss a short
  peak. `MaxRSS` in the Slurm accounting is the largest single task. If the job
  is killed before its exit handler runs, the samples are in
  `logs/unsteady_mixer/POD/.pilot_monitor_<jobid>/`, not in `pilot_metrics/`.
- The run starts from the initial design and lasts 2.6 time units. Step times
  of a developed flow are higher where the pressure solver needs more
  iterations.
- `write_modes` is off, as in `low_Re`, so the mode output of the Python driver
  is not exercised.
- The local `mpirun` path of `run.sh` works as for
  [Low-Re POD, two nodes](@ref low-re-pod-2nodes) (`RUN_NODES` defaults to 1
  here), but the tracking and the requeue are in the LUMI-G job script only.
