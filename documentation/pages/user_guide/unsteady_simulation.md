# Unsteady simulations {#unsteady_simulation}

Unsteady simulations are simulations which cannot be simply progressed to a
steady state solution which will be used to estimate the entire adjoint
solution. In the case of an unsteady problem, the adjoint simulation requires
the forward state to be restored at each timestep in reverse order. Neko-TOP
handles this through the `state_recovery_t` abstraction. A state recovery
implementation is responsible for storing enough forward information and then
restoring or reconstructing the forward state when the adjoint run asks for it.

At the user level, unsteady problems declare a `state_recovery` block at the
top level of the case file:

```json
"unsteady": true,
"state_recovery": {
  "type": "checkpoint"
}
```

The `state_recovery` block is required for unsteady problems. Its `type`
selects the implementation. There are two, and any other `type` stops with an
error:

- `checkpoint` (the default when `type` is absent; `"simulation_checkpoint"` is
  accepted as an alias) restarts the forward problem from stored checkpoints and
  recomputes the states the adjoint asks for. See
  [Checkpoint-based state recovery](@ref unsteady_checkpoint).
- `pod` streams snapshots of the forward run to a Python program, which builds a
  proper orthogonal decomposition (POD), and rebuilds the states the adjoint
  asks for from the POD modes. It needs ADIOS2 and a coupled Neko-TOP and Python
  launch. See [POD state recovery](@ref unsteady_pod).

## Variable time step

An unsteady problem may vary its time step, `case.time.variable_timestep`.
The state recovery records the time grid of the forward run, the time and the
time step of every state and the coefficients of the time scheme of the step
that produced it, and the adjoint replays it in reverse: it steps back over
each forward step with that step's time step, and every sample of the
sensitivity takes its time and its weight from the record. A state that is
recomputed from a checkpoint on disc is stepped with the recorded time steps
too.
The adjoint forcing of an objective with a time window is switched on at the
recorded time of every forward state it consumes, the same test the value
used, and scaled by the length of the run over the length of the window, both
summed from the recorded steps.

With `"unsteady": true`, a variable time step needs

- `case.time.exact_output_time` set to `true`, so that every run ends exactly
  at the end time, and
- `case.time.timestep` or `case.time.max_timestep`, which caps the first step
  of every run.

A case without them stops with an error. Krylov projection spaces,
`projection_space_size`, are not supported with a variable time step in an
unsteady problem, neither for the fluid and the scalars nor for their
adjoints, which take the primal setting unless `case.adjoint_fluid` or the
adjoint scalar sets its own: they are cleared when the time-step controller
changes the step, which a replayed step, and every adjoint step, does not do.
Nor is an MPMD run, in which the controller agrees every step with the
coupled simulations.

The adjoint is the exact discrete transpose of the time scheme of the forward
run, at a fixed and at a variable time step alike, and for an objective with a
time window too: it combines the coefficients the forward steps used, as the
state recovery recorded them, and forces each adjoint level at the sample the
objective took there; see [the adjoint under a variable time
step](@ref adjoint-variable-time-step). The time transpose is selected in
`case.adjoint_fluid`:

| Parameter        | Type     | Default   | Description                                                                                                                                                                                                                                                                                                                                                                                                                                                                                 |
| ---------------- | -------- | --------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `time_transpose` | `string` | `"exact"` | How the unsteady adjoint transposes the time scheme of the forward run. `"exact"` is its exact discrete transpose. `"reverse"` replays the forward steps in reverse with the coefficients of the adjoint's own history of steps, which is exact at a fixed time step. It is for a fixed time step only, and a case that sets it with `case.time.variable_timestep` stops with an error: under a variable time step its error in the gradient does not converge as the time step is refined. |

The exact transpose needs a zero `case.adjoint_fluid.initial_condition` and an
adjoint fluid that is not frozen, and stops with an error otherwise. It covers
the adjoint scalar too, which needs a zero
`case.adjoint_scalar.initial_condition` in the same way. At a fixed time
step, `"reverse"` and `"exact"` are both the discrete adjoint of the
forward run, for the fluid and the scalar alike, and their sensitivities
differ only through the tolerances of the adjoint solves. The adjoint
shares those with the forward run: the adjoint pressure solve stops at
`case.fluid.pressure_solver.absolute_tolerance`. As the two modes carry the
adjoint at different scales, an absolute tolerance truncates them
differently: on an adjoint scalar case of 80 steps at time order 3 they
differ by `3.5e-9` relative with a pressure tolerance of `1e-12`, and by
`6.5e-12` with `1e-15`; for the fluid at time order 3 the difference
measured was `6.6e-13`, with a pressure tolerance of `1e-12`. A case that
compares the two, or whose gradient is small, may need a tighter pressure
tolerance than its forward run alone would. With a variable time step only
`"exact"` is allowed.

The source terms of the adjoint fluid in the case file,
`case.adjoint_fluid.source_term`, including those that call the user file, are
always extrapolated in time. The exact transpose therefore treats them as
explicit operators on the adjoint velocity, combined over the next levels with
the EXT column like the Brinkman term. That is right for a term that acts
linearly on the adjoint velocity through an operator that depends on neither
the forward state nor the time, such as a Brinkman term. A term that uses the
restored primal needs `"reverse"`, so with a variable time step, where
`"reverse"` is rejected, no supported option remains for it. It is wrong
for a forcing, a term that does
not depend on the adjoint velocity, such as the derivative of an objective: the
exact transpose adds the forcing of each sample at its own level, while an
extrapolated forcing is combined from the next levels instead. Over the last
levels of the run, where the column is truncated, that combination is not even
consistent, and the last level gets no forcing at all.
An objective whose adjoint forcing is such a source term needs `"reverse"`,
and so has no supported option with a variable time step either.

The sensitivity is the gradient on the time grid of the forward run: how the
grid itself depends on the design is not part of it. With `exact_output_time`
the time steps depend on the design only through the number of steps fitted
to the time left, so wherever that number does not change, the gradient on the
recorded grid is the gradient of the objective. A finite-difference check of
the sensitivity therefore freezes the time grid of its baseline run with
`freeze_time_grid` of the state recovery, and every perturbed run replays it.
The sensitivity test drivers do so for every unsteady case.

Unsteady problems cannot use the `steady` simulation component. It drives a
steady problem to convergence and then freezes the fluid, which is the
opposite of an unsteady problem, so a case that lists a component of type
`steady` under `case.simulation_components` together with `"unsteady": true`
stops with an error at setup.

## Checkpoint-based state recovery {#unsteady_checkpoint}

A straight forward approach is to simply store the entire forward state at each
timestep, and then restore it when needed by the adjoint simulation. However,
storing all states in memory is impossible for large simulations, while it is
prohibitively slow to read and write the state to disk for every timestep.
Therefore we support a checkpoint based system.

During the forward simulation, we determine if the state should be placed in
memory or written to disk. The disk files are restart capable checkpoints
directly from Neko and are used to restart the forward simulation. What they
hold, in each file format, is described under
[Checkpoint files](https://neko.cfd/docs/develop/d7/d7f/io.html#checkpoint-files)
in the Neko documentation. The memory checkpoints are a RAM based copy of the
required state variables, and not a complete memory of the forward state.

The current checkpoint implementation supports the following algorithms:

- Linear: Store a regular interval of restart capable checkpoints to disk.

By default, Neko-TOP stores pressure, velocity, every scalar field, and every
scalar field's first time lag in the checkpoint, and users can specify extra
fields to be included as well. The lag is stored whenever the case has any
scalar, whether or not an adjoint scalar runs, because the unsteady adjoint's
scalar-velocity coupling term reads the scalar from the step before the one
state recovery has just restored, which the lag holds (see \ref
adjoint-scalar-time-levels "Time levels in the unsteady adjoint"). For the
memory checkpoints, each scalar field therefore costs two stored fields rather
than one: on top of the four fixed fields for pressure and velocity, a case
with n scalars stores 2n extra fields per memory checkpoint.

### Parameters

| Parameter          | Type           | Default          | Description                                                               |
| ------------------ | -------------- | ---------------- | ------------------------------------------------------------------------- |
| `algorithm`        | `string`       | `"linear"`       | The checkpointing algorithm to use. Currently only "linear" is supported. |
| `n_memory`         | `int`          | `10`             | The number of checkpoints to store in memory.                             |
| `path`             | `string`       | `"checkpoints/"` | The directory of the checkpoint files, created if it does not exist.      |
| `filename`         | `string`       | `"checkpoint"`   | The base name for checkpoint files.                                       |
| `format`           | `string`       | `"chkp"`         | The file format of the disk checkpoints, "chkp" or "hdf5".                |
| `keep_checkpoints` | `bool`         | `false`          | Whether to keep checkpoint files after the simulation.                    |
| `extra_fields`     | `string array` | `[]`             | A list of extra fields to include in the checkpoint.                      |

### Linear algorithm

The forward simulation will be restarted from the disk checkpoint when the
adjoint simulation requires the state. The forward simulation will be
progressed to the next checkpoint, and the intermediate states will be stored
in memory.

### Limitations of the recompute

The recompute restarts the forward simulation from a disk checkpoint and
takes its time steps again in the same way as the forward simulation. It
therefore restores only what a restart in Neko restores, and the recomputed
states match those of the forward simulation as far as such a restart allows.
What a checkpoint holds and what a restart guarantees are described under
[Checkpoint files](https://neko.cfd/docs/develop/d7/d7f/io.html#checkpoint-files)
and under "Restarts and joblimit" in the
[case file](https://neko.cfd/docs/develop/dd/d33/case-file.html)
documentation of Neko.

Each recomputed time step runs everything a forward time step runs: the
`preprocess` of the user and of the simulation components, the fluid and the
scalars, the `compute` of the simulation components and of the user, and the
output. The adjoint asks for the states from the last time step to the first,
so the recompute restarts from the disk checkpoints from the last to the
first, each time stepping forward to the next checkpoint, and the simulation
time moves back at every restart.

All of this already ran on these time steps in the forward simulation, so the
case must meet the following:

- No output on the recomputed time steps. Set `case.fluid.output_control` to
  `"never"`, as well as `case.checkpoint_control` if it is set, and leave out
  simulation components that write output or gather statistics, such as
  `probes` and `fluid_stats`. Otherwise the output of the forward simulation
  is written a second time and statistics count the recomputed time steps
  twice. The recomputed states and the output of the adjoint simulation are
  not affected.
- No dependence on how often a computation ran. The `preprocess` and the
  `compute` of the user and of the simulation components run again on the
  recomputed time steps, so they must depend on the time state and the
  fields only, not on how often or in which order they were called, unless
  what they depend on is restored at the restart.
- No time step depending on a result of a `compute`, such as a forcing that
  the user's `compute` adjusts. A restart does not run the `compute`, so the
  first time step after it reads the result of the last `compute` before the
  restart, which belongs to another time step.

Neko-TOP adds the following restrictions of its own:

- Schedules in time steps. The recompute restarts the case at the time step
  of the disk checkpoint. A schedule in time steps continues from there as
  Neko continues it after a restart, which need not match the forward
  simulation.
- The `extra_fields` of the checkpoint, which are kept in memory only. At the
  time steps restored from a disk checkpoint, they hold what the restart
  leaves in them.

The recomputed simulation and the adjoint do not choose time steps of their
own: they replay the time steps the forward run recorded, with the default
time-step controller, which keeps the time step it is given.

## POD state recovery {#unsteady_pod}

This section describes what POD state recovery does, how to configure it, how
to size it and how a coupled run behaves. How to install the software it needs
is described in [Installation](@ref installation-pod), how to run the examples
in the example pages ([POD rugby ball](@ref pod-rugby-ball),
[Low-Re POD](@ref low-re-pod), [Low-Re POD, two nodes](@ref low-re-pod-2nodes)
and [Low-Re POD, pilot](@ref low-re-pod-pilot)) and how to run on LUMI-G in
[POD on LUMI-G](@ref lumi-pod).

### What it is and when to use it {#pod_overview}

During the forward run Neko-TOP streams snapshots of the state to a Python
program, the POD driver (`scripts/python/pod_state_recover.py`). The driver uses
[`pySEMTools`](https://github.com/ExtremeFLOW/pySEMTools) to build a POD of the
snapshots incrementally, truncated to `n_modes` modes, and keeps the time
coefficients of every snapshot. When the adjoint run asks for the first state,
the driver sends the modes back to Neko-TOP and writes the coefficients to a
file. From then on every state the adjoint asks for is assembled from the modes
and the interpolated coefficients; no forward time step is recomputed and no
checkpoint is read.

Compared with `checkpoint`, POD recovery therefore:

- replaces the recomputation of forward time steps by a linear combination of
  `n_modes` stored fields per rebuilt field;
- needs `n_modes` extra fields per rebuilt field on every Neko rank, and, on the
  Python side, memory of the order of several snapshots per kept mode (see
  [Sizing](@ref pod_sizing));
- adds a second program, the Python ranks, to the MPI launch (see
  [The coupled run](@ref pod_runtime));
- returns an approximation of the forward states and not the states themselves
  (see [What is rebuilt](@ref pod_accuracy)).

Use it when the approximation is acceptable for your objective and the
recomputation of the checkpoint recovery is what you want to avoid. How close
the POD adjoint came to the checkpoint adjoint on one coarse case is given
under [Measured agreement](@ref pod_measured); it does not transfer
quantitatively to a large case, so compare the two on a shortened case of your
problem before relying on POD.

\note POD state recovery has been exercised on the CPU backend with Open MPI on
one node, with the POD_rugby_ball case (no scalar) and with a case that has a
scalar. It has also been exercised on one LUMI-G node: the pilot example
[Low-Re POD, pilot](@ref low-re-pod-pilot) ran completely there, with the HIP
backend (AMD MI250X), Cray MPICH, 8 Neko GPU ranks and 48 Python ranks launched
together with `srun --multi-prog`, GPU-aware MPI gather-scatter, a case with a
scalar and 4 modes. That run included a stop at the runtime limit, a requeue
and a restart from the optimiser checkpoint. It has not been exercised on more
than one node (the `low_Re_2nodes` layout), on another GPU backend (CUDA) or in
runs larger than the pilot. What this page and
[POD on LUMI-G](@ref lumi-pod) say about those cases describes what the code
does as read, and the pages say "not verified" or "not measured" where that is
all there is. The test of the control
channel between the two programs is described under
[Testing](@ref testing-mpmd).

### What is rebuilt and what it means for accuracy {#pod_accuracy}

At every state `k` the adjoint asks for, Neko-TOP rebuilds, as a sum over the
modes of mode times coefficient:

- the velocity components `u`, `v` and `w` of state `k`;
- if the case has a scalar, the scalar of state `k`, and the first time lag of
  the scalar, which holds the scalar of state `k - 1`. The unsteady adjoint reads
  the lag in its scalar-velocity coupling term (see \ref adjoint-scalar-time-levels
  "Time levels in the unsteady adjoint"), and the checkpoint recovery restores
  it too.

Nothing else is rebuilt. In particular the pressure is not, and neither are
the velocity lags. The adjoint fluid keeps a pointer to the forward pressure
(`p_b`), but a search of `sources/adjoint`, `sources/problem` and
`sources/source_terms` found nothing that reads it, so the adjoint itself is not
affected; a user-defined component or objective that reads the
forward pressure during the adjoint run would see whatever the pressure holds
and not the state being restored.

State `k` is the state after `k` time steps of the forward run. The accuracy of
the rebuilt state is limited by three things:

1. **Truncation.** The basis has at most `n_modes` modes. The driver prints the
   share of the snapshot energy of each mode at the end of every forward run
   (`POD energy capture`) and writes the singular values to
   `pod_singular_values.csv`. No mean is subtracted from the snapshots, and the
   velocity and the scalar share one basis, weighted by the mass matrix alone,
   so a field of small amplitude carries little weight in the ranking of the
   modes.
2. **Interpolation in time.** Only every `i_stream`-th state is streamed (and
   the initial condition). The time coefficients of the states in between are
   interpolated linearly from the two neighbouring snapshots. A linear
   combination of two snapshots is not a solution of the flow equations, and
   the error grows with `i_stream`.
3. **Clamping after the last snapshot.** If the number of time steps is not a
   multiple of `i_stream`, the states after the last snapshot all use the
   coefficients of the last snapshot.

The initial condition is always the first snapshot, at time zero. It is the
state the case starts from, which is why a case that restarts from
`case.restart_file` is rejected (see [Limits](@ref pod_limits)).

#### Measured agreement with the checkpoint recovery {#pod_measured}

POD recovery and checkpoint recovery were compared on the sensitivity of the
first design iteration. The case was a 12 x 4 x 4 element, order 5 version of
`low_Re` (400 time steps, Re = Pe = 300, one scalar), on 4 Neko and 2 Python
ranks, CPU backend, double precision. The error is the relative L2 norm over the
nodes of the difference of the sensitivity fields, the largest of the four
fields. Two runs of the checkpoint recovery agree bitwise.

- **Every snapshot kept as a mode** (`i_stream` 1, 401 modes): the POD
  sensitivity equals the checkpoint one to round-off, at most 4.4e-14, with the
  objective identical. The same held for a fluid-only case (the rugby ball,
  200 elements, order 5, 200 steps, 201 modes: 1.3e-14) and for a second
  placement of the scalar mask (4.6e-14). A deliberately broken restore of the
  scalar lag moved the error to 3e-2 or more, so the comparison does resolve
  errors of that size.
- **Fewer modes**, `i_stream` 1:

  | `n_modes` | 5      | 10     | 21     | 50      | 401     |
  | --------- | ------ | ------ | ------ | ------- | ------- |
  | error     | 5.3e-3 | 3.1e-4 | 3.2e-7 | 6.0e-11 | 4.4e-14 |

- **Fewer snapshots**, with every snapshot kept as a mode, so that only the
  interpolation in time contributes:

  | `i_stream` | snapshot spacing | `n_modes` | error  |
  | ---------- | ---------------- | --------- | ------ |
  | 10         | 0.026            | 41        | 7.9e-4 |
  | 20         | 0.052            | 21        | 1.8e-3 |

  Doubling the spacing multiplied the error by about 2.6. The interpolation in
  time dominated the truncation here: 21 modes at `i_stream` 1 gave 3e-7, while
  21 modes at `i_stream` 20 (all the snapshots there are) gave 1.8e-3.

This is one coarse case, at the first design iteration: it does not transfer
quantitatively to large, advection-dominated runs, and nothing was measured
over several iterations, on a GPU backend, or with more ranks.

#### Judging a run {#pod_judging}

The `POD energy capture` lines of the driver have six decimals. In the measured
case they read 100.000000 % at 21 modes and at 50 modes, whose errors differ by
more than three orders of magnitude, so they cannot tell a good truncation
from a very good one. Compute the energy left out instead,
`E = 1 - sum_{k<=m} sigma_k^2 / sum_k sigma_k^2`, from the singular values in
`pod_singular_values.csv`: the header is `iteration,total_energy,sigma1,...`,
one row per forward run, and `total_energy` is the sum of the squares of the
`sigma` values in the row. In `pod_singular_values.csv` of the working
directory, for the last forward run:

```sh
python3 -c "import numpy as np; s = np.genfromtxt('pod_singular_values.csv', delimiter=',', skip_header=1, ndmin=2)[-1, 2:]; print(1 - np.cumsum(s**2) / np.sum(s**2))"
```

The file holds only the `n_modes` values that were kept, so the sum in the
denominator is over those and the last entry is zero by construction. The
recipe tells you the energy beyond mode `m` for `m` below `n_modes`; to judge
a `n_modes` you are considering, take the singular values from a short run with
a larger one (at most the number of snapshots).

In the measured case the error of the sensitivity was of the order of
`sqrt(E)`:

| `n_modes` | E       | sqrt(E) | error of the sensitivity |
| --------- | ------- | ------- | ------------------------ |
| 5         | 2.1e-5  | 4.6e-3  | 5.3e-3                   |
| 10        | 2.6e-7  | 5.1e-4  | 3.1e-4                   |
| 21        | 1.1e-12 | 1.0e-6  | 3.2e-7                   |

This is an observation on one case and not a bound. Nothing in a run reports
the error of the interpolation in time. The way to measure it is a checkpoint
run of a shortened case, compared with the POD run of the same case.

### Case file parameters {#pod_parameters}

```json
"unsteady": true,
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

Both programs read the same case file: Neko-TOP reads the whole of it, and the
Python driver reads the `state_recovery` block, and from the rest only the
number of scalars and the time step. The table lists every key, which side reads
it, and what is checked. The Python driver checks its keys before it opens any
stream, so a bad value stops the launch at once; it also refuses a case in which
`unsteady` is not `true`, because Neko-TOP creates state recovery, and so opens
the POD streams, only for unsteady problems. The values of `dtype`,
`output_precision` and `output_format` are compared in lower case; `type` must
be written exactly `"pod"`.

| Parameter                         | Type    | Required / default     | Read by                                             | Description                                                                                                                                                                                |
| --------------------------------- | ------- | ---------------------- | --------------------------------------------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------ |
| `type`                            | string  | `"checkpoint"`         | Neko-TOP, Python                                    | `"pod"` selects POD recovery. The driver refuses a case whose type is not `"pod"`.                                                                                                         |
| `n_modes`                         | integer | required, at least 1   | both                                                | Number of POD modes kept and sent back to Neko-TOP.                                                                                                                                        |
| `i_stream`                        | integer | required, at least 1   | both                                                | A snapshot is streamed every `i_stream` time steps.                                                                                                                                        |
| `batch_size`                      | integer | required, at least 1   | both; Neko-TOP only checks it                       | Snapshots collected before the Python side updates the POD.                                                                                                                                |
| `dtype`                           | string  | `"double"`             | both                                                | Must be `"double"`, and Neko-TOP must be a double-precision build. `"single"` is rejected on both sides: the driver always streams the modes back in double precision.                     |
| `write_modes`                     | boolean | `false`                | Python; Neko-TOP stops on a value of the wrong type | Write the modes to disk after every forward run, and keep older `pod_time_coeffs.csv` files (see [Files](@ref pod_files)).                                                                 |
| `output_precision`                | string  | `"sp"`                 | both                                                | Precision of the mode files (Python), and the default precision of the reconstruction output (Neko-TOP). `"sp"`, `"dp"`, `"single"` or `"double"`. Checked even when `write_modes` is off. |
| `output_format`                   | string  | `"fld"`                | both                                                | Format of the mode files (Python): `"fld"`, `"nek5000"` or `"vtkhdf"`; checked only when `write_modes` is on. Also the default format of the reconstruction output (Neko-TOP).             |
| `output_file_name`                | string  | `"POD_modes"`          | Python; Neko-TOP stops on a value of the wrong type | Base name of the mode files.                                                                                                                                                               |
| `output_reconstruction`           | boolean | `false`                | Neko-TOP                                            | Write the rebuilt state during the adjoint run, at the times given by the fluid output control (below).                                                                                    |
| `reconstruction_output_precision` | string  | see text               | Neko-TOP                                            | Precision of the reconstruction output. If absent, `output_precision` when it is given, else `case.output_precision`, else single.                                                         |
| `reconstruction_output_format`    | string  | `output_format`        | Neko-TOP                                            | Format of the reconstruction output.                                                                                                                                                       |
| `reconstruction_output_file_name` | string  | `"pod_reconstruction"` | Neko-TOP                                            | Base name of the reconstruction output.                                                                                                                                                    |
| `debug`                           | boolean | `false`                | both                                                | Print debug lines: Neko-TOP its control messages (`[neko_ctrl ...]`), the driver its steps, with the rank.                                                                                 |

The three reconstruction keys are read only when `output_reconstruction` is
true. Its output cadence is taken from `case.fluid.output_control` and
`case.fluid.output_value` (or `case.nsamples` for `org`), read as Neko reads
them: the controls `org`, `nsamples`, `tsteps` and `simulationtime` are
supported; with `never`, which the POD examples use, nothing is written, whatever
`output_reconstruction` says; any other control is an error. The cadence counts
the restored states, so the reconstruction is written at the states the adjoint
passes, in reverse order.

### Limits {#pod_limits}

- **No restart.** A case with a non-empty `case.restart_file` stops with an error
  at setup: the start state is streamed before a restart file is read, so the
  snapshot at time zero would not be the state the run starts from.
- **One scalar at most**, and three-dimensional meshes only. A case with more
  scalars stops with an error on both sides.
- **Double precision only.** Neko-TOP has to be built in double precision, and
  `dtype` has to be `"double"`.
- **Fixed time step**, as for every unsteady problem.
- **`n_modes` and the number of snapshots.** The run produces
  `1 + floor(n / i_stream)` snapshots, with `n` the number of time steps of one
  forward run. The POD cannot have more modes than snapshots; if `n_modes` is
  larger, the surplus modes and their coefficients are zero. They are still
  sent, stored and written, so keep `n_modes` at or below the number of
  snapshots. If `i_stream` is larger than `n` no snapshot is streamed after the
  initial one, and every state is rebuilt from the initial condition.
- **Python ranks.** Every Python rank needs at least one element, so the number
  of Python ranks must not exceed the number of elements. Python and Neko ranks
  are otherwise independent in number; the LUMI-G layout uses 48 Python ranks to
  8 Neko ranks per node, which is a choice of the examples and not a rule found
  by measurement.
- **Mode output** (`write_modes`). `"fld"` and `"nek5000"` hold at most 99
  fields per file, one per mode and field: `n_modes` is at most 33 for a case
  without a scalar and 24 with one, and the name must not contain a dot, except
  for one trailing extension, which is dropped.
  `"vtkhdf"` on more than one Python rank needs an `h5py` built with MPI; the
  default install of `h5py` is serial. A `"vtkhdf"` file name must not contain a
  directory, because every file after the first links to the mesh in the first
  by its bare name. These are checked at start-up. `h5py` is needed only when
  `write_modes` is on.
- **Time coefficient table.** Neko-TOP stops with an error if
  `pod_time_coeffs.csv` does not have exactly `1 + floor(n / i_stream)` rows and
  `1 + n_modes` columns.

### Choosing n_modes, i_stream and batch_size {#pod_sizing}

The one comparison with the checkpoint recovery is described under
[Measured agreement](@ref pod_measured); the points below follow from what the
code does, and from that case.

- **`i_stream`** sets the time between snapshots, `i_stream * dt`. It must resolve
  the time scale the adjoint needs, since the states in between are linear
  interpolations. A smaller value gives more snapshots (more rows in the
  coefficient table, more data through the stream, more updates on the Python
  side). If the Python side cannot keep up, snapshots are expected to wait in
  Neko's stream queue in host memory; this has not been observed.
- **`n_modes`** sets the truncation and the memory. It has no use above the
  number of snapshots. Read `POD energy capture` and `pod_singular_values.csv`
  from a first run to see how much of the snapshot energy the modes hold.
- **`batch_size`** sets how many snapshots the Python side collects before each
  update of the POD. The basis is truncated to `n_modes` at every update, so the
  result can depend on it; it also sets the size of the snapshot buffer. The
  buffer is updated each time it is full and once more at the end of the forward
  run.

**Memory of the Python side.** Let `n` be the number of points of one field on
the whole mesh (elements times points per element), `F` the number of fields
per snapshot (3, or 4 with a scalar), `k` the number of modes and `b` the batch
size. One snapshot is `N = F * n` values of 8 bytes. Reading the driver and
pySEMTools gives, for all Python ranks together:

- about `(k + b + 4) * N` values held for the whole run, and
- a peak of about `(4 k + 5 b + 4) * N` values while the POD is updated.

This is an estimate from reading the code, in which the temporary arrays of the
linear algebra are assumed. Measured on the 12 x 4 x 4, order 5 case of
[Measured agreement](@ref pod_measured) (`F = 4`, `b = 25`, 2 Python ranks,
the sum of the resident memory of the Python ranks sampled every 5 s), the peaks
were:

| Modes | Estimate | Measured      |
| ----- | -------- | ------------- |
| 5     | 0.20 GB  | 0.33 GB       |
| 21    | 0.28 GB  | 0.61 GB       |
| 50    | 0.44 GB  | 0.76 GB       |
| 401   | 2.3 GB   | 2.7 to 3.1 GB |

The estimate was below the measurement every time, by 0.1 to 0.8 GB: the
interpreter and the libraries of each Python rank come on top, so add a margin.
No Python peak has been measured on a mesh of the size of the table below.
Writing the modes to disk needs a second copy of all modes on top. Divide by
the number of Python ranks for the memory per rank, and add what the Neko ranks
hold on the same nodes.

Worked numbers, all with `F = 4` (a scalar) and `b = 10`:

| Mesh                                       | Points per field | One snapshot | Modes | Estimated peak |
| ------------------------------------------ | ---------------- | ------------ | ----- | -------------- |
| 12 288 elements, order 5 (`low_Re`)        | 2.65e6           | 0.085 GB     | 21    | about 12 GB    |
| 24 000 elements, order 5 (`low_Re_2nodes`) | 5.18e6           | 0.17 GB      | 21    | about 23 GB    |
| 256 x 64 x 64 elements, order 3            | 6.7e7            | 2.1 GB       | 32    | about 390 GB   |

The shipped `low_Re` mesh has not been run to completion. In a container
limited to 8 GiB and shared with other jobs the run was killed during the
set-up of the adjoint, when its four Neko ranks held 3.9 GB together and were
still growing. The Neko side therefore needs at least that on top of the Python
estimate in the table. Size such a run from the memory your scheduler reports
for a shortened copy of the case, not from the table alone.

The last row is the size of the mixer production case. It does not fit on one
node together with Neko; it is spread over the Python ranks of several nodes, in
the layout of the cluster pages. On the Neko side each rank holds `n_modes * F`
extra fields of its share of the mesh (on a device backend also on the device),
which at 128 GPUs for the production mesh and 128 fields is about 0.5 GB per
GPU.

### The coupled run {#pod_runtime}

A POD run is one MPI launch of two programs: Neko-TOP (the example executable,
for instance `topopt`) on `N` ranks, and the POD driver on `M` ranks. `N` and
`M` are independent. A Neko-TOP built with ADIOS2 splits its own communicator
off `MPI_COMM_WORLD` at start-up; the driver splits its ranks off with the
colour in `NEKO_COMM_ID`. The two programs talk over three channels and a
file:

| Channel   | Carrier                                                                                            | Direction          | Content                                                                      |
| --------- | -------------------------------------------------------------------------------------------------- | ------------------ | ---------------------------------------------------------------------------- |
| control   | `MPI_Send` and `MPI_Recv` on `MPI_COMM_WORLD`, between rank 0 of Neko-TOP and rank 0 of the driver | both               | the stage of the run, the time step and the time                             |
| snapshots | ADIOS2 SST stream `globalArray_f2py`                                                               | Neko-TOP to driver | the mesh coordinates, the initial state, then a state every `i_stream` steps |
| modes     | ADIOS2 SST stream `globalArray_py2f`                                                               | driver to Neko-TOP | `n_modes` times u, v, w (and the scalar), always in double precision         |
| file      | `pod_time_coeffs.csv` in the working directory                                                     | driver to Neko-TOP | one row per snapshot                                                         |

The streams are Neko's own data streamer. Both programs must run in the same
working directory, and the driver needs write access to it.

The sequence of one optimisation iteration is:

1. **Start-up** (once). Both programs open both streams. Neko-TOP streams the
   mesh and the initial state, which becomes the snapshot at time zero.
2. **Forward run.** After every time step Neko-TOP counts a state; every
   `i_stream`-th it sends a control message and streams the fields. The driver
   adds each snapshot to a buffer and updates the POD whenever the buffer is
   full.
3. **Forward to adjoint.** At the first state the adjoint asks for, Neko-TOP
   tells the driver the forward run is done and blocks. The driver flushes the
   buffer, writes `pod_time_coeffs.csv` and `pod_singular_values.csv`, prints
   the energy capture, answers, streams the modes and, if `write_modes` is on,
   writes them to disk. Neko-TOP receives the modes, reads the coefficient
   table on rank 0 and shares it.
4. **Adjoint run.** For each state, Neko-TOP interpolates the coefficients in
   time and sums the modes.
5. **Next iteration.** When Neko-TOP resets its state recovery, which it does
   after an adjoint run and also after a forward run that saved any step without
   an adjoint run following, it tells the driver, which discards its POD and
   starts again from the initial state. A second reset with nothing in between
   sends no message.
6. **End.** Neko-TOP sends a stop message; the driver closes the streams and
   exits.

In the rank order, the launch helper `scripts/mpmd_run_helpers.sh` places the
Python ranks first, and the LUMI-G scripts the Neko ranks first. This does not
matter to the programs, because each is told the world rank of the other's
rank 0 in `NEKO_CTRL_PEER_ROOT`.

With `srun`, the launch scripts write the `--multi-prog` file with one line per
program, or per program and node, each with a range of ranks such as `0-7` for
Neko-TOP and `8-55` for the driver, and not one line per rank. The scripts
state the reason in a comment: `srun` refuses a file larger than 60000 bytes,
which one line per rank reaches at a few nodes. A launcher of your own for
more nodes needs to keep its file below that size.

#### Files in the run directory {#pod_files}

| File                                                | Written by                                                 | Content                                                                                                                                                                                                                                                                                                                                                                                                                  |
| --------------------------------------------------- | ---------------------------------------------------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------ |
| `neko.log`                                          | Neko's logger, rank 0, when `NEKO_LOG_FILE` is set         | Neko's log, which holds the lines of the simulation and of POD state recovery, such as `POD: streaming snapshot at step <n>`. The top-level `run.sh` and the LUMI-G job scripts set `NEKO_LOG_FILE` through `scripts/functions.sh`, to `neko.log` unless it is already set; Neko's logger then writes rank 0's log there and not to standard output.                                                                     |
| `neko-top.log`                                      | Neko-TOP's logger, rank 0, when `NEKO_TOP_LOG_FILE` is set | Neko-TOP's own log, separate from Neko's: its banner and build information, and what the other Neko-TOP components write (optimiser, problem, design, mappings, MMA, objectives and constraints, checkpointing; the full list is in [Logs](@ref examples-logs)). `scripts/functions.sh` sets `NEKO_TOP_LOG_FILE` to `neko-top.log` unless it is already set. See [Logs](@ref examples-logs).                             |
| `mpmd.log`, or `mpmd_<case>.log` for the rugby ball | the launch script                                          | the standard output and standard error of the launch; `LOG_FILE` renames it. It holds the output of the Python driver and the standard error of both programs, and, for each of `NEKO_LOG_FILE` and `NEKO_TOP_LOG_FILE` that is not set, the log of Neko or of Neko-TOP rank 0.                                                                                                                                          |
| `output.log`, `error.log`                           | `run.sh`, the job                                          | `output.log` is what the example's run script prints (the Python, launcher and search paths in use, the launch line); `error.log` is its standard error, which includes the error lines of Neko-TOP and a failed launch.                                                                                                                                                                                                 |
| `pod_time_coeffs.csv`                               | driver, every forward run                                  | header `t,a1,...,a<n_modes>`; one row per snapshot, the first at `t = 0` (the initial condition), then the time of each streamed state, measured as time steps times `dt` from the start of the forward run. With `write_modes`, the previous file is kept as `pod_time_coeffs_001.csv`, `_002`, and so on; otherwise it is overwritten.                                                                                 |
| `pod_singular_values.csv`                           | driver, every forward run                                  | header `iteration,total_energy,sigma1,...`; one row per forward run, `total_energy` being the sum of the squares of the kept singular values. The first forward run of a process keeps an existing file under a numbered name; later runs append.                                                                                                                                                                        |
| mode files                                          | driver, if `write_modes`                                   | `fld` and `nek5000`: `<name>0.f00000`, `<name>0.f00001`, ... one per forward run, and the index `<name>0.nek5000`; `vtkhdf`: `<name>_00000.vtkhdf`, ... . The modes are stored in stream order, mode 1 (u, v, w, scalar), mode 2, ..., and in an fld file under the standard field names (`p`, `u`, ...), whatever they hold. The numbering starts at 0 in every job, so a second job overwrites the files of the first. |
| reconstruction files                                | Neko-TOP, if `output_reconstruction`                       | named by `reconstruction_output_file_name`, in the case's output directory.                                                                                                                                                                                                                                                                                                                                              |
| `globalArray_f2py.sst`, `globalArray_py2f.sst`      | the SST streams                                            | contact files that exist while the streams are open; an abnormal end can leave them behind. The launch scripts remove stale ones before they start.                                                                                                                                                                                                                                                                      |

#### Which log to read {#pod_logs}

Which file holds what depends on how the run was started, because the logger
of Neko writes rank 0's log to the file named by `NEKO_LOG_FILE` when that
variable is set, and that of Neko-TOP to the file named by `NEKO_TOP_LOG_FILE`;
a log whose variable is not set goes to standard output.

- **`./run.sh <example>`, and a LUMI-G job** (`./run.sh --submit LUMI-G
  <example>`). The example is staged in `logs/<example>`, and
  `scripts/functions.sh` sets `NEKO_LOG_FILE` to `neko.log` and
  `NEKO_TOP_LOG_FILE` to `neko-top.log` before it calls the example's
  `run.sh`, unless you have set them. Neko's log of rank 0 is then in
  `neko.log` and Neko-TOP's in `neko-top.log`. The file
  `mpmd.log`, or `mpmd_<case>.log` for the rugby ball, holds the output of the
  Python driver and the standard error of both programs. `output.log` and
  `error.log` are as in the table above. When the run ends without error,
  `run.sh` moves the files to `results/<example>`.
- **The example's own `run.sh` started directly**, with `NEKO_LOG_FILE` and
  `NEKO_TOP_LOG_FILE` unset: `mpmd.log`, or `mpmd_<case>.log`, holds the output
  of both programs, the logs of Neko and of Neko-TOP included, and the run
  script prints on its own standard output.

A failure of the Python side appears in `mpmd*.log` as a traceback with every
line prefixed by `[py world r=<rank>/<size>]`; one of Neko-TOP as `*** ERROR:`
followed by the message. With `mpirun` every line also carries the rank and the
stream (`--tag-output`). When a script of this repository launched the run, the
error lines of Neko-TOP are copied to the standard error of the run script, a
failed launch is reported there with its exit status, and the run ends with a
non-zero status; `run.sh` collects that in `error.log` and does not move the
results. The driver prints one line at start with its settings (ranks, modes,
batch size, `i_stream`, fields per snapshot and the stream-open timeout in
effect), which is the quickest check that it read the case file you meant. The run
script itself prints, before the launch, the Python, the MPI launcher and the
search paths it uses.

A healthy run shows one line per snapshot streamed in the forward run, of the
form `POD: streaming snapshot at step <n>, t = <time>`. It is written through
Neko's log, so it is in `neko.log` (in `mpmd*.log` for a direct start), not in
`neko-top.log`. The run also shows `POD energy capture` lines of the driver in
`mpmd*.log` at the end of each forward run, followed by the reconstruction of
the adjoint run. In `mpmd*.log` the pySEMTools log of the driver adds a
line `Loaded snapshot in buffer in pos: <n>` per snapshot (unless
`PYSEMTOOLS_HIDE_LOG=1` is set); Neko's own lines per time step and the lines
per snapshot are in `neko.log`. If neither those lines nor the file
size of the logs move for much longer than the time of a snapshot interval, the
run is waiting: see [Failure behaviour](@ref pod_failure).

### Failure behaviour {#pod_failure}

The Python driver checks the command line, the environment, the case file, the
working directory and, for `write_modes`, the packages and the output directory
before it opens a stream. Neko-TOP checks the keys it reads, the restart file,
the number of scalars and that a Python program is part of the launch (it
stops with an error if the world holds no ranks outside Neko's communicator).

Any exception on any Python rank prints its traceback with the rank and aborts
the whole MPI job, Neko-TOP included, so that a failure on one side does not
leave the other blocked until the wall-clock limit.

What can still leave a job waiting:

- A failure before the Python side has started MPI, such as an import error of
  `mpi4py` or `numpy` itself, and a Python rank killed from outside, for
  instance for lack of memory. Neither is an exception the driver can catch.
- An error of Neko-TOP. The Python ranks are waiting for the next message and
  have no time-out or heartbeat. Whether the other ranks are then taken down is
  up to the launcher: under `srun` set `--kill-on-bad-exit`, which the LUMI-G job
  scripts do through `SLURM_KILL_BAD_EXIT=1`; for another launcher, check what it
  does when one rank exits with an error.
- The first stream opens. Each side waits for the other, up to a time-out (see
  `NEKO_POD_OPEN_TIMEOUT`). On the Neko side the time-out is set inside Neko and
  cannot be changed from Neko-TOP. Neko's Fortran interface to its C++ layer
  declares the argument without `value`, so a Neko whose C++ function takes it
  by value (`src/io/data_streamer.F90`, `src/io/nek_adios2.cpp`) does not hand
  the number of seconds Neko means to ADIOS2, and its ranks may stop at once;
  see the troubleshooting entry on `SstReader did not find active Writer contact
  info` below.
- The two sides disagreeing on the number of fields per snapshot. The driver
  counts the scalars from the case file in the way Neko does, so this should not
  happen with an unmodified case file.

An interrupted or killed run can leave `globalArray_f2py.sst` and
`globalArray_py2f.sst` in the run directory, also after an error stop of
Neko-TOP. The launch through `scripts/mpmd_run_helpers.sh`
(`mpmd_remove_stale_sst`) removes them before the next start and prints `Removing
stale SST contact file: <path>`; if you start the programs yourself, remove them
first.

#### Troubleshooting {#pod_troubleshooting}

- Neko-TOP stops at start-up with an error that names `NEKO_CTRL_PEER_ROOT`.
  The variable does not hold the world rank of the Python driver's rank 0 (the
  message says whether it is a rank of Neko or outside the world). The launch
  helper sets it; it matters for a launch line of your own. Both programs end
  within seconds with a non-zero status.
- The log ends with ADIOS2's `Got an unexpected connection close event` or
  `Writer failed before returning data`, and the launch exits non-zero (137 if a
  rank was killed). The other side of the coupled job has died. Neko-TOP prints
  no error of its own when the Python driver is killed, and the Python driver
  prints a traceback only for an exception, not for a kill. Read the output of
  the Python driver in `mpmd.log` (`mpmd_<case>.log` for the rugby ball) and
  check memory first, with the out-of-memory report of the scheduler. The helper
  reports `the MPMD launch through <launcher> failed with exit status <n>`.
- `globalArray_*.sst` files are left in the run directory after an aborted job
  (see above): the next launch through the helper removes them, a launch line of
  your own does not.
- On LUMI-G with the Cray compiler, every Neko rank aborts at program start,
  before any Neko output, and `mpmd.log` holds the line

  ```
  neko: /workspace/src/ext/pmi/pmi_utils.c:477: smai_pmi_get_clique_ranks: Assertion `csize == _smai_pmi_cliquesize' failed.
  ```

  followed by `srun: error: ... Aborted`; the Python ranks are reported
  `Terminated`, and the launch script ends with `the MPMD launch through srun
  failed with exit status 143`. The runtime check of the Python side had passed.
  The cause, read from the core file of such a failure, is that Neko was built
  without `-hnocaf` in `NEKO_FCFLAGS`. With the Cray compiler Neko's configure
  then finds coarray support (the line `Coarray Fortran:` of its summary) and
  compiles its coarray gather-scatter code in. A program with coarrays starts
  the Cray coarray runtime (libpgas-shmem, libsma) before `main`, and that
  runtime aborted in the job step that mixes it with other programs, as the
  coupled launch does. Why exactly the runtime rejects a mixed step has not been
  established. The remedy: add `-hnocaf` to `NEKO_FCFLAGS`, rebuild Neko from a
  clean configure (`./setup.sh --clean-neko`; `NEKO_FCFLAGS` reaches Neko's
  configure only, and the coarray decision is made there), and confirm that its
  configure summary reads `Coarray Fortran: no`. On an existing executable,
  `nm -D --undefined-only <neko executable>` lists `__pgas_...` or `__caf_...`
  symbols when the coarray runtime is linked in; they were seen on the failing
  executable, and that a build with `-hnocaf` lists none is expected, not
  observed. The price is that Neko's coarray gather-scatter backend is not
  available in such a build; the POD job scripts select an MPI one
  (`NEKO_GS_COMM`). The remedy has not been rerun on LUMI-G since. See also
  [POD on LUMI-G](@ref lumi-pod-steps).
- All Neko ranks abort a few seconds after Neko starts, before the first solve,
  and `mpmd.log` holds

  ```
  terminate called after throwing an instance of 'std::runtime_error'
    what():  SstReader did not find active Writer contact info in file "globalArray_py2f.sst". Timeout or non-current SST contact file?
  ```

  after which `srun` or `mpirun` stops the Python ranks. The failure is
  intermittent: the same binaries can pass on the next launch. Both contact
  files, `globalArray_f2py.sst` and `globalArray_py2f.sst`, are left in the run
  directory. The cause is in Neko. In versions in which `adios2_initialize_` in
  `src/io/nek_adios2.cpp` takes the stream-open time-out by value (`const int
  timeout_seconds`), the ADIOS2 SST engine receives a meaningless
  `OpenTimeoutSecs`, because the Fortran side passes the argument by reference.
  In about half of the launches Neko's reader then does not wait for the Python
  driver to create `globalArray_py2f.sst` and gives up at once. The remedy is a
  Neko in which that argument is a pointer (`const int *timeout_seconds`,
  dereferenced in the `SetParameters` call), a two-line change in that one
  file. Rebuild and install Neko, then relink Neko-TOP, which links `libneko.a`
  statically. To tell which Neko you have, look at that line of
  `nek_adios2.cpp` in its sources. To tell from a run, set the environment
  variable `SstVerbose=4`: SST then prints `Looking for writer contact in file
  globalArray_py2f.sst, with timeout <N> secs`, and `N` must be 300, the default
  of Neko's streamer. Two similar failures have other causes. The same exception
  from the Python ranks, about `globalArray_f2py.sst`, after the open time-out
  (`NEKO_POD_OPEN_TIMEOUT`, 300 s by default) means that Neko never opened its
  stream: look for an error of Neko earlier in the logs. Stale contact files of
  an interrupted run are removed by the launch scripts (see
  [Failure behaviour](@ref pod_failure)).

### Environment variables {#pod_env}

All variables are optional unless stated. The first group is read by the launch
script `scripts/mpmd_run_helpers.sh`, which the rugby example, the test and the
`mpirun` path of the low-Re examples use.

| Variable                | Default                                           | Meaning                                                                                                                                                                                                                                                                                                                                                          |
| ----------------------- | ------------------------------------------------- | ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `NEKO_LAUNCHER`         | `auto`                                            | `mpirun`, `srun` or `auto`. `auto` takes `srun` inside a Slurm job, else `mpirun`, else `srun`.                                                                                                                                                                                                                                                                  |
| `NEKO_LAUNCHER_FLAGS`   | empty                                             | Extra flags placed directly after `mpirun` or `srun`, for example `--oversubscribe` for Open MPI on a workstation with fewer cores than ranks, or `--kill-on-bad-exit=1` for `srun`.                                                                                                                                                                             |
| `NEKO_STARTUP_DELAY`    | 0 in the helper, 20 in the low-Re scripts         | Seconds the Neko ranks wait before they start.                                                                                                                                                                                                                                                                                                                   |
| `NEKO_POD_OPEN_TIMEOUT` | unset                                             | Seconds the Python driver waits for Neko-TOP when it opens the snapshot stream: a positive integer. Unset means the default of pySEMTools, 300 s for the pinned version. Passed explicitly to the Python ranks in every launch path. Setting it needs a pySEMTools that supports it (the pinned one does; 1.3.0 does not, and the driver then refuses to start). |
| `PY_THREADS`            | 1                                                 | `OMP_NUM_THREADS` and `OPENBLAS_NUM_THREADS` of every Python rank.                                                                                                                                                                                                                                                                                               |
| `PYTHON_BIN`            | `python3`, else `python`                          | The interpreter that runs the driver; also the one the ADIOS2 build uses.                                                                                                                                                                                                                                                                                        |
| `ADIOS2_DIR`            | `external/adios2` of the repository, if it exists | ADIOS2 prefix. Its `bin`, `lib`, `lib64`, `pkgconfig` and the Python bindings under `lib/python<X.Y>/site-packages` are put on the paths of the run.                                                                                                                                                                                                             |
| `NEKO_DIR`              | `external/neko` of the repository, if it exists   | Neko prefix; the helper checks that its `libneko.a` was built with ADIOS2.                                                                                                                                                                                                                                                                                       |

The example run scripts read, in addition:

| Variable                                                | Default                                                 | Meaning                                                                                                                                                                                                                           |
| ------------------------------------------------------- | ------------------------------------------------------- | --------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `NEKO_RANKS`, `PY_RANKS`                                | rugby ball 6 and 6; `low_Re` 8 and 48                   | Ranks of Neko-TOP and of the driver.                                                                                                                                                                                              |
| `RUN_NODES`, `NEKO_RANKS_PER_NODE`, `PY_RANKS_PER_NODE` | `SLURM_NNODES` (else 2), 8, 48                          | Layout of `low_Re_2nodes`; with `srun` the two per-node counts must add to 56.                                                                                                                                                    |
| `NEKO_BIN`                                              | `./neko`, else `../neko` (rugby ball)                   | The Neko-TOP executable.                                                                                                                                                                                                          |
| `LOG_FILE`                                              | `mpmd.log` or `mpmd_<case>.log`                         | The log of the launch: output of the Python driver and standard error of both programs, and the logs of Neko and of Neko-TOP too if `NEKO_LOG_FILE` and `NEKO_TOP_LOG_FILE` are not set (see [Which log to read](@ref pod_logs)). |
| `CASE_FILE`, `PYTHON_SCRIPT`                            | the example case, `scripts/python/pod_state_recover.py` | `low_Re*` only.                                                                                                                                                                                                                   |
| `NEKO_GS_COMM`                                          | `MPI`                                                   | `low_Re*` under `srun` only: Neko's gather-scatter communication, which the script sets for the Neko ranks.                                                                                                                       |

The two programs read, set for them by the launch scripts:

| Variable              | Set to                                       | Meaning                                                                                                                               |
| --------------------- | -------------------------------------------- | ------------------------------------------------------------------------------------------------------------------------------------- |
| `NEKO_COMM_ID`        | 0 for Neko-TOP, 1 for the driver             | The driver splits its ranks off with this colour; it must be a positive integer, and the driver stops if it is unset or not positive. |
| `NEKO_CTRL_PEER_ROOT` | the world rank of the other program's rank 0 | Where the control messages go. Both programs stop if it is unset or invalid.                                                          |

If you start the two programs yourself, for instance with your own
`mpirun ... : ...` line, you have to set these two. The driver also honours
`PYSEMTOOLS_HIDE_LOG=1` (listed in its documentation) to silence the log of
pySEMTools.

\note Open MPI 5 installations differ in whether a launch of two different
programs (`mpirun -n A prog1 : -n B prog2`) works. If it fails at start-up,
`PMIX_MCA_pmdl=^ompi` in the environment of `mpirun` is a workaround used in the
tests of this repository; it is not needed everywhere.
