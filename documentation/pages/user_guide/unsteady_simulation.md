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

The available implementation is `checkpoint`, which restarts the forward
problem from stored checkpoints.

Unsteady problems need a fixed timestep. The adjoint restores the forward
states one step at a time and assumes every step had the same `dt`, so a case
that sets `case.time.variable_timestep` together with `"unsteady": true` stops
with an error.

Unsteady problems cannot use the `steady` simulation component. It drives a
steady problem to convergence and then freezes the fluid, which is the
opposite of an unsteady problem, so a case that lists a component of type
`steady` under `case.simulation_components` together with `"unsteady": true`
stops with an error at setup.

## Checkpoint-based state recovery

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
| `enabled`          | `bool`         | `false`        | Whether checkpointing is enabled.                                         |
| `algorithm`        | `string`       | `"linear"`     | The checkpointing algorithm to use. Currently only "linear" is supported. |
| `n_memory`         | `int`          | `10`           | The number of checkpoints to store in memory.                             |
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

The time-step controllers of the forward, the adjoint and the recomputed
simulations of an unsteady problem are initialised from the root of the case
file rather than from `case.time`, so they never vary the time step. This
makes no difference as long as unsteady problems need a fixed time step, but
has to change if a variable time step is to be supported.

## POD state recovery

The POD state recovery option replaces forward-state checkpointing with an
in-situ reduced-order workflow. During the forward simulation, Neko-TOP streams
snapshots to a Python driver. The Python side uses
[`pySEMTools`](https://github.com/ExtremeFLOW/pySEMTools) to build a POD basis
and store the time coefficients. During the adjoint run, the reduced model is
used to reconstruct the forward state when it is needed.

This reduces the amount of stored state substantially, but it introduces extra
software requirements compared with checkpoint recovery and it changes the
runtime model from a Neko-only MPI job to a coupled Neko + Python MPI launch.
POD recovery always includes the initial condition and does not skip an initial
transient phase.

At the case-file level, POD recovery looks like:

```json
"unsteady": true,
"state_recovery": {
  "type": "pod",
  "batch_size": 10,
  "n_modes": 5,
  "i_stream": 10,
  "dtype": "double",
  "output_reconstruction": true,
  "write_modes": true
}
```

### Parameters

| Parameter                         | Type      | Default                | Description |
| --------------------------------- | --------- | ---------------------- | ----------- |
| `type`                            | `string`  | `"checkpoint"`         | Selects the recovery implementation. Use `"pod"` for POD state recovery. |
| `batch_size`                      | `int`     | required               | Number of streamed snapshots accumulated by the Python POD driver before each POD update. |
| `n_modes`                         | `int`     | required               | Number of POD modes kept for the reduced basis. |
| `i_stream`                        | `int`     | required               | Snapshot stride in timesteps. Every `i_stream` steps is sent to the Python driver. |
| `dtype`                           | `string`  | `"double"`             | Floating-point precision used in the POD driver. Supported values are `"single"` and `"double"`. |
| `write_modes`                     | `bool`    | `false`                | Whether to write the final POD modes from the Neko side. |
| `output_reconstruction`           | `bool`    | `false`                | Whether to write reconstructed fields during replay. |
| `output_precision`                | `string`  | `"sp"`                 | Precision used when writing POD modes. |
| `output_format`                   | `string`  | `"fld"`                | Output format used when writing POD modes. |
| `output_file_name`                | `string`  | `"POD_modes"`          | Base name for POD mode output. |
| `reconstruction_output_precision` | `string`  | inherited from output  | Overrides reconstruction output precision when set. Otherwise reconstruction inherits the POD output precision, or falls back to `case.output_precision` when POD output precision was not set explicitly. |
| `reconstruction_output_format`    | `string`  | inherited from output  | Format used for reconstructed-field output. |
| `reconstruction_output_file_name` | `string`  | `"pod_reconstruction"` | Base name for reconstructed-field output. |
| `debug`                           | `bool`    | `false`                | Enables verbose control-stream logging for the coupled Neko/Python run. |

When `output_reconstruction = true`, the reconstruction output cadence is taken
from `case.fluid.output_control` and `case.fluid.output_value`.

## POD technical setup

### ADIOS2 requirement

POD state recovery depends on ADIOS2. The Fortran side uses the Neko-TOP
streaming layer, and the Python side imports ADIOS2-backed
[`pySEMTools`](https://github.com/ExtremeFLOW/pySEMTools) streaming support.
When ADIOS2 is unavailable, Neko-TOP builds with checkpoint state recovery
only. A case that requests `"type": "pod"` then reports that POD recovery
requires ADIOS2.

The build and runtime helpers try to locate ADIOS2 from:

- `ADIOS2_PATH`
- `ADIOS2_DIR`
- `${repo}/external/adios2`
- `adios2-config` on `PATH`

If ADIOS2 is not already installed, `scripts/dependencies.sh` can build it.
The relevant configuration is:

- `NEKO_WITH_ADIOS2=true`
- `ADIOS2_DIR=/path/to/adios2` if you want to point at an existing install
- optional ADIOS2 build options such as `ADIOS2_ENABLE_FORTRAN=ON`,
  `ADIOS2_ENABLE_PYTHON=ON`, and `ADIOS2_ENABLE_SST=ON`

The runtime helper in `scripts/mpmd_run_helpers.sh` also extends
`PYTHONPATH` and `LD_LIBRARY_PATH` so that `adios2.bindings` can be imported
on the Python side.

### Python requirements

The POD Python driver is `scripts/python/pod_state_recover.py`. The runtime
dependencies are:

- `numpy`
- `mpi4py`
- `adios2.bindings`
- [`pySEMTools`](https://github.com/ExtremeFLOW/pySEMTools)

More specifically, the driver imports:

- `pysemtools.datatypes.coef.Coef`
- `pysemtools.datatypes.msh.Mesh`
- `pysemtools.io.adios2.stream.DataStreamer`
- `pysemtools.io.utils.get_fld_from_ndarray`
- `pysemtools.rom.io_help.IoHelp`
- `pysemtools.rom.pod.POD`

These modules come from the `pySEMTools` project linked above.

If you are doing POD post-processing or plotting, some example scripts also use
packages such as `matplotlib` and `h5py`, but those are not required for the
runtime POD driver itself.

### MPI and Python environment

Because the POD workflow uses `mpi4py` and a shared MPI launch with both the
Python driver and the Neko executable, the Python environment must be
consistent with the MPI stack used to run Neko. This is the part most likely to
fail if packages are mixed from different environments.

The recommended workflow is:

1. Build Neko-TOP with ADIOS2 enabled.
2. Create or activate a conda environment that contains `mpi4py`, `numpy`,
   and the Python dependencies required by `pySEMTools`.
3. Use the example `prepare.sh` scripts to build the case in the same software
   environment you intend to run.
4. Launch the POD case through the repository-level `run.sh` script from the
   Neko-TOP root, for example `./run.sh POD_rugby_ball`, rather than manually
   piecing together the MPI command.

The POD helper scripts print the active `python3`, `mpirun`, `CONDA_PREFIX`,
`PYTHONPATH`, and `LD_LIBRARY_PATH` before launching. If `mpi4py` or ADIOS2
import errors occur, or if the Python side appears to hang at startup, the
first thing to check is whether the Python environment and the MPI launcher
come from the same stack.
