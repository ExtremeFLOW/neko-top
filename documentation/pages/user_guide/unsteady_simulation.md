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
defaults to `"checkpoint"`, the available implementation, which restarts the
forward problem from stored checkpoints (`"simulation_checkpoint"` is accepted
as an alias). Any other `type` stops with an error.

## Variable time step

An unsteady problem may vary its time step, `case.time.variable_timestep`.
The state recovery records the time grid of the forward run, the time and the
time step of every state, and the adjoint replays it in reverse: it steps back
over each forward step with that step's time step, and every sample of the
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

At a fixed time step, and for an objective without a time window, the adjoint
is the exact discrete adjoint of the forward run. Under a variable time step it
is consistent with the forward run, but not its exact transpose, and the
difference grows with how much the time step changes from one step to the
next; see [the adjoint under a variable time
step](@ref adjoint-variable-time-step).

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

## Checkpoint based state recovery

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

| Parameter          | Type           | Default        | Description                                                               |
| ------------------ | -------------- | -------------- | ------------------------------------------------------------------------- |
| `algorithm`        | `string`       | `"linear"`     | The checkpointing algorithm to use. Currently only "linear" is supported. |
| `n_memory`         | `int`          | `10`           | The number of checkpoints to store in memory.                             |
| `path`             | `string`       | `"checkpoints/"` | The directory of the checkpoint files, created if it does not exist.    |
| `filename`         | `string`       | `"checkpoint"` | The base name for checkpoint files.                                       |
| `format`           | `string`       | `"chkp"`       | The file format of the disk checkpoints, "chkp" or "hdf5".                |
| `keep_checkpoints` | `bool`         | `false`        | Whether to keep checkpoint files after the simulation.                    |
| `extra_fields`     | `string array` | `[]`           | A list of extra fields to include in the checkpoint.                      |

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
