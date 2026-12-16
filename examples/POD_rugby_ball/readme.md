# POD Rugby Ball {#pod-rugby-ball}

This example is the POD state-recovery variant of
[Unsteady rugby ball](@ref unsteady-rugby-ball). It uses the same setup and
optimization problem, but replaces checkpoint-based state recovery with POD (see
[POD state recovery](@ref unsteady_pod)). It is the smallest POD example, and
the one to start with: it runs with `mpirun` on a workstation, with no GPU.

The objective is to minimize the time integral of the dissipation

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
  "write_modes": true
}
```

By arithmetic that is 120 streamed snapshots plus the initial condition, which
is 121 rows in `pod_time_coeffs.csv`. The optimiser is MMA, with at most 50
iterations. Every iteration is a forward run, a POD update and an adjoint run.

## Building and running

The example needs the POD software stack of the
[installation page](@ref installation-pod): ADIOS2, a Neko built with ADIOS2,
and a Python environment with `mpi4py` and `pySEMTools`. With that in place and
`ADIOS2_DIR` set, build everything, check the Python side, and run:

```sh
./setup.sh -e
python scripts/python/validate_mpmd_runtime.py
./run.sh POD_rugby_ball
```

`run.sh` stages the example in `logs/POD_rugby_ball`, generates the mesh and
calls the example's own `run.sh`, which starts Neko-TOP and the Python driver
in one MPI launch (`mpirun` outside a Slurm job). When the run has ended without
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

- `mpmd_POD_rugby_ball.log`: the output of both programs. It holds Neko-TOP's
  log, and at the end of every forward run the Python driver's `POD energy
  capture` lines.
- `pod_time_coeffs.csv`: the header `t,a1,...,a5` and one row per snapshot (121
  by the count above). With `write_modes` on, the file of an earlier iteration is
  kept as `pod_time_coeffs_001.csv`, and so on.
- `pod_singular_values.csv`: one row of singular values per iteration.
- `POD_modes0.f00000`, `POD_modes0.f00001`, ... and `POD_modes0.nek5000`: the
  five modes of every iteration, in fld format, since `write_modes` is on. The
  clean-up of `run.sh` collects them in the subfolder `POD_modes`.

No reconstruction output is written: `output_reconstruction` is off, and the
case has `output_control` `never`. All the files are described under
[Files in the run directory](@ref pod_files).

Not yet measured: the run time of the full case. Not yet verified: that the
example completes since the POD code was last revised; see the status note in
[POD state recovery](@ref unsteady_pod).
