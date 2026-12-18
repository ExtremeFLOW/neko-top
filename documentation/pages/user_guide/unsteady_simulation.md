# Unsteady simulations {#unsteady_simulation}

Unsteady simulations are simulations which cannot be simply progressed to a
steady state solution which will be used to estimate the entire adjoint
solution. In the case of an unsteady problem, the adjoint simulation requires
the forward state to be restored at each timestep in reverse order. Neko-TOP
handles this through the `state_recovery_t` abstraction. A state recovery
implementation is responsible for storing enough forward information and then
restoring or reconstructing the forward state when the adjoint run asks for it.

At the user level, unsteady problems declare a `state_recovery` block at the
top level of the case file (a sibling of `case` and `optimization`):

```json
"unsteady": true,
"state_recovery": {
  "type": "checkpoint"
}
```

`unsteady` is a boolean at the top level of the case file and defaults to
`false`. A case file without it, or with `false`, is a steady problem: its
`state_recovery` block, if present, is never read.

With `"unsteady": true` the `state_recovery` block is required: without it the
set-up stops because the parameter is missing. The block is read by the
state-recovery factory, whose `type` is `"checkpoint"`, or its alias
`"simulation_checkpoint"`; it defaults to `"checkpoint"` when `type` is absent,
and any other `type` stops with an error. The available implementation is
`checkpoint`, which restarts the forward problem from stored checkpoints.

Unsteady problems need a fixed timestep. The adjoint restores the forward
states one step at a time and assumes every step had the same `dt`, so a case
that sets `case.time.variable_timestep` to `true` together with
`"unsteady": true` stops with an error. The same holds for
`case.time.exact_output_time` set to `true`: Neko fits time steps to the output
times only with a variable timestep, so an unsteady problem rejects it as well.
Both keys are read at `case.time.*`; for steady problems the time-step
controller of Neko still applies and both keys are allowed.

\note The block is checked together with the rest of the case file by
`documentation/schemas/state-recovery.schema.json`, see
\ref validating_case_files.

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
| `type`             | `string`       | `"checkpoint"` | The state recovery implementation: `"checkpoint"` or its alias `"simulation_checkpoint"`. |
| `algorithm`        | `string`       | `"linear"`     | The checkpointing algorithm to use. Currently only "linear" is supported; `"LINEAR"` and `"Linear"` are accepted spellings. Anything else aborts. |
| `n_memory`         | `int`          | `10`           | The number of checkpoints to store in memory. Must be at least `1`: `0` is a modulo by zero at the first save.                             |
| `path`             | `string`       | `"checkpoints/"` | The directory the checkpoint files are written to; it is created if it does not exist. |
| `filename`         | `string`       | `"checkpoint"` | The base name for checkpoint files.                                       |
| `format`           | `string`       | `"chkp"`       | The file format for checkpoint files. `"hdf5"` writes an HDF5 `.h5` file; any other string, including `"chkp"`, writes a Neko `.chkp` file.      |
| `keep_checkpoints` | `bool`         | `false`        | Whether to keep checkpoint files after the simulation.                    |
| `extra_fields`     | `string array` | `[]`           | A list of extra fields to include in the checkpoint. Each name must already be registered as a field when the block is read; an unknown name aborts. |

There is no `enabled` key: nothing reads one, and the block is active whenever
`unsteady` is `true`.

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

The time-step controllers of the forward, the adjoint and the recomputed
simulations of an unsteady problem are initialised from `case.time`. An
unsteady problem needs a fixed time step: `case.time.variable_timestep` and
`case.time.exact_output_time` set to `true` abort at set-up.
