# POD Rugby Ball {#pod-rugby-ball}

This example is the POD state-recovery variant of
[Unsteady rugby ball](@ref unsteady-rugby-ball). It uses the same setup and
optimisation problem, but replaces checkpoint-based state recovery with POD (see
[POD state recovery](@ref unsteady_pod)). It is the smallest POD example, and
the one to start with: it runs with `mpirun` on a workstation, with no GPU.

The objective is to minimise the time integral of the dissipation

\f[
\mathcal{F} = \int_0^T \frac{1}{|\Omega_\text{obj}|}\int \frac{1}{2}
\left[
\nabla \mathbf{u} \cdot \left(\nabla \mathbf{u} + (\nabla \mathbf{u})^T \right)
+ \chi \mathbf{u} \cdot \mathbf{u}
\right] d\Omega, dt
\f]
downstream while subject to a volume constraint

\f[
\mathcal{C} =
\frac{1}{|\Omega_\text{opt}|}\int_{\Omega_\text{opt}} \rho d\Omega.
\f]

More information regarding objectives and constraints can be found in
[Objectives and constraints](@ref objectives_and_constraints).

## The case

The mesh is a box of 20 x 10 x 1 = 200 elements, made by `prepare.sh`
(`genmeshbox` from Neko, which has to be on the `PATH`; set `NEKO_DIR`), at
polynomial order 5. The case runs to `end_time` 3.0 at a time step of 2.5e-3,
which is 1200 time steps, and has no scalar, so a snapshot holds three fields.
The `state_recovery` block asks for 5 modes, a snapshot every 10 steps and a
batch of 10:

```json
"state_recovery": {
  "type": "pod",
  "batch_size": 10,
  "n_modes": 5,
  "i_stream": 10,
  "dtype": "double",
  "output_reconstruction": false,
  "write_modes": false
}
```

By arithmetic that is 120 streamed snapshots plus the initial condition, which
is 121 rows in `pod_time_coeffs.csv`. The optimiser is MMA, with at most 50
iterations. Every iteration is a forward run, a POD update and an adjoint run.

## Building and running

The example needs the POD software stack of the
[installation page](@ref installation-pod): ADIOS2, a Neko built with ADIOS2,
and a Python environment with `mpi4py` and `pySEMTools`. With that in place and
`ADIOS2_DIR` set in `prepare.env`, build everything and run:

```sh
./setup.sh -e
./run.sh POD_rugby_ball
```

`run.sh` stages the example in `logs/POD_rugby_ball`, generates the mesh and
calls the example's own `run.sh`, which checks the Python side
(`scripts/python/validate_mpmd_runtime.py`, which stops the run with one
`Error:` line per problem) and then starts Neko-TOP and the Python driver in
one MPI launch (`mpirun` outside a Slurm job). When the run has ended without
error the files move to `results/POD_rugby_ball`. Activate the Python
environment first, or set `PYTHON_BIN`.

### Ranks

The default is 6 Neko-TOP ranks and 6 Python ranks. Change them with the
environment variables `NEKO_RANKS` and `PY_RANKS`; both counts are independent,
and the Python ranks may not outnumber the 200 elements:

```sh
NEKO_RANKS=4 PY_RANKS=2 ./run.sh POD_rugby_ball
```

Open MPI refuses to start more ranks than there are cores. On a workstation with
fewer than 12 cores either lower the counts or pass `--oversubscribe` through
`NEKO_LAUNCHER_FLAGS`, which places extra flags right after `mpirun` (or
`srun`):

```sh
NEKO_LAUNCHER_FLAGS="--oversubscribe" ./run.sh POD_rugby_ball
```

If a launch of two different programs fails at start-up with some Open MPI 5
installations, setting `PMIX_MCA_pmdl=^ompi` in the environment of `run.sh` is a
workaround that has worked in the tests of this repository. It is a
troubleshooting hint, not a requirement. The other variables of the launch are
listed under [Environment variables](@ref pod_env).

## Expected output

In `results/POD_rugby_ball`:

- `neko.log`: Neko's log of rank 0, with one line `POD: streaming
  snapshot at step <n>, t = <time>` per streamed snapshot of every forward run.
  `neko-top.log` is Neko-TOP's own log of rank 0. `scripts/functions.sh` sets
  `NEKO_LOG_FILE` and `NEKO_TOP_LOG_FILE` to these names when `run.sh` runs the
  example.
- `mpmd_POD_rugby_ball.log`: the output of the Python driver, with its `POD
  energy capture` lines at the end of every forward run, and the standard error
  of both programs. If the example's own `run.sh` is started directly, without
  `NEKO_LOG_FILE` and `NEKO_TOP_LOG_FILE`, this file holds the logs of Neko and
  Neko-TOP as well.
- `pod_time_coeffs.csv`: the header `t,a1,...,a5` and one row per snapshot (121
  by the count above), overwritten at every iteration because `write_modes` is
  off.
- `pod_singular_values.csv`: one row of singular values per iteration.

No mode files and no reconstruction output are written: `write_modes` and
`output_reconstruction` are off, and the case has `output_control` `never`.
Writing the modes needs `h5py` in the Python environment (set `write_modes` to
true); the files are then `POD_modes0.f00000`, `POD_modes0.f00001`, ... and
`POD_modes0.nek5000` (which the clean-up of `run.sh` collects in the
subfolder `POD_modes`), one per iteration, and `pod_time_coeffs.csv` of earlier
iterations is kept as `pod_time_coeffs_001.csv`, and so on. All the files are
described under [Files in the run directory](@ref pod_files), and the logs under
[Which log to read](@ref pod_logs).

Measured: with every snapshot kept as a mode, a shortened version of this case
(200 time steps, 201 modes, 4 Neko and 2 Python ranks) gave the checkpoint
sensitivity to 1.3e-14 relative; see
[Measured agreement](@ref pod_measured). The `POD energy capture` lines do not
show the truncation error of a run (see [Judging a run](@ref pod_judging)).

Not measured: the run time of the full case. POD state recovery has been
exercised on one LUMI-G node with the pilot example
[Low-Re POD, pilot](@ref low-re-pod-pilot) (HIP backend, Cray MPICH,
`srun --multi-prog`, including a requeued job), not with this case; it has not
been exercised on more than one node, on another GPU backend (CUDA) or in runs
larger than the pilot. See the note in [POD state recovery](@ref unsteady_pod).
