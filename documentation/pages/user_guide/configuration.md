# Case file configuration {#configuration}

In general case files are used as the main input in order to configure a
simulation and optimization problem. Most settings pertaining to the simulation
are defined by Neko, so please refer to the Neko documentation for more
information on these settings.

## Case file structure {#configuration-case-file}

The overall structure of the case file is the following
```json
{
    "version": "1.0",
    "case": { ... },
    "unsteady": false,
    "state_recovery": { ... },
    "optimization": {
        "design": { ... },
        "solver": { ... },
        "objectives": [ ... ],
        "constraints": [ ... ]
    }
}
```

The keys of the `optimization` object are:

- `design` is **required** and holds everything about the design, including
  its `domain` (`optimization.design.domain`); see \ref design_types. A
  `domain` written directly under `optimization` is never read.
- `solver` is required, with the optimizer's `type`; see
  \ref configuration-solver.
- `objectives` and `constraints` are optional lists, see
  \ref objectives_and_constraints.

`unsteady` (default `false`) and `state_recovery` (required when `unsteady` is
`true`) are keys at the root of the case file, see \ref unsteady_simulation.

The `case` object is Neko's, with the Neko-TOP additions described in
\ref adjoint_case_keys (an optimization run needs `case.adjoint_fluid`, and a
case with a scalar also needs `case.adjoint_scalar`). Neko's own schemas
describe the rest of `case`. All of the keys on these pages are checked by the
case-file schemas, which the user can run on a case file before starting a run,
see \ref validating_case_files.

## Optimization Solver settings {#configuration-solver}

Neko-TOP has two optimizers, selected with `optimization.solver.type`:

- `"mma"` — the Method of Moving Asymptotes, which handles both constrained
  and unconstrained problems.
- `"steepest_descent"` — the steepest descent method with move limits (SDM),
  which handles **unconstrained** problems only.

Both read a handful of settings directly from `optimization.solver`, and keep
their own options in a nested object named after the type. An optimizer of
your own can be selected the same way without changing `neko-top`, see
\ref configuration-solver-custom "Custom optimizers".

### Common solver settings {#configuration-solver-common}

| Json entry            | Description                                                             | Admissible Values                 | Default value      |
| ---------------------- | ------------------------------------------------------------------------ | ------------------------------------ | --------------------- |
| `type`                | Selects the optimizer.                                                  | `"mma"` or `"steepest_descent"`   | *(required)*        |
| `max_iterations`      | Maximum number of outer optimization iterations. Not validated; `0` evaluates only the initial design (several test cases use it). | Integer, `>= 0`                     | `100`               |
| `enable_output`       | Write the convergence log (`optimization_data.csv`) and the simulation output at every iteration. | `true` or `false` | `true`            |
| `stop_design_change`  | Stop once the maximum design change drops strictly below this value. Not validated; a value of `0` or below can never stop the run, since the change is never negative. | Real                        | machine epsilon     |
| `max_runtime`         | Maximum wall-clock runtime, as a duration string. Empty disables the limit; `"0"` does **not** (see below). | String                | `""` (disabled)     |
| `continuation_iterations` | Default number of optimization iterations for which each entry of an array-valued continuation parameter is held, see \ref continuation. A value of `0` or below disables every schedule that does not set its own `<name>_iterations`: those parameters stay at their first entry, silently. | Integer | `1` |
| `tolerance`           | **MMA only.** The run is converged when the maximum-norm KKT residual of the MMA update is strictly below this value. Not read by `steepest_descent` (see \ref configuration-solver-steepest-descent-convergence). | Real | `1.0e-3` |

`max_runtime` is parsed by Neko's duration reader. It accepts seconds as an
integer or real (`"5400"`, `"5400.5"`), `"mm:ss"`, `"hh:mm:ss"` and
`"dd-hh:mm:ss"` (for example `"1-12:00:00"` is one day and twelve hours), with
non-negative fields; it must be a JSON string, a JSON number is rejected. A
duration of zero seconds does not disable the limit: the optimizer then stops
after its first iteration and writes `optimizer_rt_checkpoint.h5`, which a
later run does not look for. Use the empty string, or omit the key, to have no
limit.

Restart and checkpoint keys (`restart_file`, `checkpoint.*`) are likewise read
the same way by every optimizer; see
\ref configuration-checkpointing "Checkpointing and restart" below.

### The Method of Moving Asymptotes (MMA) {#configuration-solver-mma}

In a case file, MMA is configured in `optimization.solver`, with MMA-specific
settings under `optimization.solver.mma`. The exception is `tolerance`, which
MMA reads from `optimization.solver` itself.

```json
{
  "optimization": {
    "solver": {
      "type": "mma",
      "tolerance": 1.0e-3,
      "mma": {
        // MMA options go here
      }
    }
  }
}
```

| Json entry   | Description                                             | Admissible Values     | Default value                                      |
| ------------ | ------------------------------------------------------- | --------------------- | -------------------------------------------------- |
| `tolerance`  | Set in `optimization.solver`, not in `optimization.solver.mma`. Tolerance on the KKT residual at which the run stops. | Real                  | `1.0e-3`                                           |
| `max_iter`   | Maximum number of iterations in the MMA subsolver. Only with constraints. Not validated: `0` or below means the subsolver loops run no iterations. | Integer        | `100`                                              |
| `epsimin`    | Minimum barrier parameter used by MMA. Only with constraints. A value of `0` or below stops the set-up with "MMA: epsimin must be positive". | Real, `> 0`           | `1.0e-9 * sqrt(m + n_global)`, with `m` the number of constraints and `n_global` the number of design variables |
| `asyinit`    | Initial asymptote distance factor. Not validated.       | Real, normally `> 0`  | `0.2`                                              |
| `asyincr`    | Asymptote increase factor. Not validated.               | Real, normally `> 0`  | `1.05`                                             |
| `asydecr`    | Asymptote decrease factor. Not validated.               | Real, normally `> 0`  | `0.65`                                             |
| `move_limit` | Per-iteration move cap around current design variables. | Real                  | `0.2`                                              |
| `backend`    | MMA execution backend.                                  | `"cpu"` or `"device"` | `"cpu"` (or `"device"` when `NEKO_BCKND_DEVICE=1`) |
| `subsolver`  | Interior-point variant used in MMA subproblems.         | `"dip"` or `"pdip"`   | `"dip"`                                            |
| `bisection`  | Bracket and bisection safeguard of the `dip` subsolver. Only with exactly one constraint.                             | `true` or `false`     | `false`                                            |
| `xmin`       | Global lower bound applied to all design variables.     | Real                  | `0.0`                                              |
| `xmax`       | Global upper bound applied to all design variables.     | Real                  | `1.0`                                              |
| `a0`         | MMA scalar coefficient \f$a_0\f$. Only with constraints. | Real                  | `1.0`                                              |
| `a`          | MMA vector coefficient \f$a_i\f$ (applied uniformly). Only with constraints. | Real                  | `0.0`                                              |
| `c`          | MMA vector coefficient \f$c_i\f$ (applied uniformly). Only with constraints. | Real                  | `1000.0`                                           |
| `d`          | MMA vector coefficient \f$d_i\f$ (applied uniformly). Only with constraints. | Real                  | `0.0`                                              |
| `scale`      | Constraint scaling target value. It scales the constraint values and their sensitivities only, not the objective. Only with constraints. Not validated. | Real, normally `> 0` | `1.0`                                              |
| `auto_scale` | Enable adaptive scaling of constraints each iteration. Only with constraints. | `true` or `false`     | `false`                                            |

\note `max_iter`, `epsimin`, `bisection`, `a0`, `a`, `c`, `d`, `scale` and
`auto_scale` apply only to a problem with constraints. Without constraints
MMA solves its subproblem in closed form, so the parameters of the subsolvers
(`max_iter`, `epsimin`, `bisection`) have nothing to act on; `a`, `c` and `d`
are the penalty parameters of the constraints, `a0` is the coefficient of the
artificial variable \f$z\f$, and `scale` and `auto_scale` scale the
constraints only. They are not read, logged or written to the checkpoint
without constraints, `optimization_data.csv` then has no `scaling factor`
column, and the schema rejects each of them, whatever its value (`false`
included), when `optimization.constraints` is absent or empty. A run
without constraints that was started with an earlier version has that column
in its log, so that restarting it with this version stops with an error:
move the old `optimization_data.csv` aside to continue, see
\ref configuration-checkpointing "Checkpointing and restart". The
parameters `subsolver`, `asyinit`, `asyincr`, `asydecr`, `move_limit`,
`xmin`, `xmax` and `backend` apply with and without constraints: without
constraints, `subsolver` selects the regularisation of the objective's
approximation.

\note There is no `mma.m` key: the number of constraints follows from
`optimization.constraints`. A problem without constraints is solved with
\f$ m = 0 \f$; MMA adds no constraint of its own. A `"mma": {"m": 0}` entry, as
found in older case files, is never read.

\note On a restart from a checkpoint the values of `a0`, `a`, `c`, `d`, `xmin`
and `xmax` stored in the checkpoint silently replace those of the case file,
whereas a change to `asyinit`, `asyincr`, `asydecr`, `move_limit`, `backend`
or `subsolver`, or, with constraints, to `max_iter` or `epsimin`, stops the
restart with an error.

#### MMA configuration options
- `tolerance` is the tolerance on the KKT residual: the run stops once the
  max-norm of the residual is below it; see \ref MMA. It does not loosen the
  constraint check on the final design, which runs whatever stops the run: a
  constraint value above zero, however small, or a NaN, stops the run with an
  error.
- `subsolver` selects the interior-point variant used inside MMA (`dip`/`pdip`).
- `bisection` enables the safeguard of the `dip` dual iteration described
  in @ref MMA_dip_safeguard. With constraints, it requires the subsolver
  `dip` and a single constraint, and is an error otherwise. It is not read
  for a problem without constraints. It is not stored in the checkpoint
  but read from the case file on restart, so it can be switched on at a
  restart after the log has shown an `MMA dip:` warning.
- `backend` selects whether MMA update/KKT operations run on CPU or device
  routines.

#### MMA subproblem and asymptote options
- `max_iter` and `epsimin` define limits for the MMA subsolver iterations and
  barrier parameter. They are not read for a problem without constraints.
- `asyinit`, `asyincr`, and `asydecr` control moving-asymptote updates.

#### Design bounds and MMA coefficients
- `a0`, `a`, `c`, and `d` are coefficients in the standard MMA subproblem
  formulation. They belong to the constraints, `a0` as the coefficient of
  the artificial variable \f$z\f$ that only exists with constraints, and
  are not read for a problem without constraints.
- `xmin` and `xmax` set global lower/upper bounds for all design variables.
- `move_limit` restricts each update to a local interval around the current
  iterate. The effective interval used by MMA is `max(xmin, x - move_limit)` to
  `min(xmax, x + move_limit)`. If `move_limit <= 0`, only global bounds are
  used.

#### Scaling options
- `scale` sets the constraint scaling magnitude. It is not read for a
  problem without constraints, whose `optimization_data.csv` has no
  `scaling factor` column.
- `auto_scale` enables adaptive scaling from the current constraint value at
  each iteration. It is taken from the first constraint, and is not used for
  a problem without constraints.

\note **`tolerance` is not mesh- or scale-invariant.** MMA's regularization
terms, its interior-point barrier floor, and `epsimin` are absolute
constants (see \ref MMA-kkt-convergence "KKT Convergence" for the exact
terms), so `residumax` for the same physical optimum changes with mesh
resolution and with how the sensitivities reaching MMA are scaled. For
example, `project_sensitivity` on a Brinkman design multiplies the
sensitivity by `avg_B` (`design_brinkman.f90`), the mean nodal volume, which
shrinks under mesh refinement. A `tolerance` tuned on one mesh or scaling is
not guaranteed to remain appropriate after either changes; this is accepted
behaviour, aligned with `topopt_in_petsc`'s own absolute constants, not a
bug to work around.

### Steepest descent with move limits {#configuration-solver-steepest-descent}

The steepest descent method with move limits (SDM) is Appendix D of da Silva,
Aage, Beck & Sigmund, "Three-dimensional manufacturing tolerant topology
optimization with hundreds of millions of local stress constraints", IJNME 122
(2021) 548-578, doi:10.1002/nme.6548 (Eqs. D22-D24). It is configured in
`optimization.solver`, with its own settings under
`optimization.solver.steepest_descent`.

```json
{
  "optimization": {
    "solver": {
      "type": "steepest_descent",
      "max_iterations": 200,
      "stop_design_change": 0.01,
      "steepest_descent": {
        "xmin": 0.0,
        "xmax": 1.0,
        "step_length": 1.0,
        "move_limit": {
          "initial": 0.1,
          "min": 0.001,
          "max": 0.1,
          "decrease": 0.7,
          "increase": 1.1
        }
      }
    }
  }
}
```

| Json entry            | Description                                                                 | Admissible Values | Default value |
| --------------------- | --------------------------------------------------------------------------- | ----------------- | ------------- |
| `xmin`                | Lower bound of the design variables.                                        | Real              | `0.0`         |
| `xmax`                | Upper bound of the design variables. Must be larger than `xmin`.            | Real              | `1.0`         |
| `step_length`         | Step length \f$\Psi\f$ applied to the normalised direction.                 | Real, `> 0`       | `1.0`         |
| `move_limit.initial`  | Initial per-variable move limit. Must not be smaller than `move_limit.min`. | Real              | `0.1`         |
| `move_limit.min`      | Smallest allowed move limit.                                                | Real, `> 0`       | `0.001`       |
| `move_limit.max`      | Largest allowed move limit. Must not be smaller than `move_limit.initial`.  | Real              | `0.1`         |
| `move_limit.decrease` | Factor applied to a variable's move limit when it oscillates.               | Real, `(0, 1]`    | `0.7`         |
| `move_limit.increase` | Factor applied to a variable's move limit when it moves monotonically.      | Real, `>= 1`      | `1.1`         |

Violating any of the relations in the "Admissible Values" column above stops
the run with an error naming the offending key.

#### The update {#configuration-solver-steepest-descent-update}

Let \f$\rho^{(b)}\f$ be the design at iteration \f$b\f$ and
\f$G = \nabla f(\rho^{(b)})\f$ its gradient (the directional derivative of the
objective for a Brinkman-masked design, the raw objective sensitivity
otherwise). Each iteration:

1. **Direction.** The steepest-descent direction \f$S = -G\f$ is projected
   onto the box: a component pointing out of an active bound is zeroed,
   \f[
   S_e = 0 \quad\text{if}\quad
   (\rho_e^{(b)} \ge x^{\max} \text{ and } S_e > 0)
   \quad\text{or}\quad
   (\rho_e^{(b)} \le x^{\min} \text{ and } S_e < 0).
   \f]
2. **Normalisation.** \f$S\f$ is normalised by its own global maximum absolute
   value,
   \f[
   S_{\max} = \max_e |S_e|,
   \f]
   taken over all MPI ranks.
3. **Move limits.** From the third iteration on, each per-variable move limit
   \f$\delta_e\f$ is adapted from the sign of the last two design changes,
   \f[
   \delta_e \leftarrow
   \begin{cases}
   \texttt{move\_limit.decrease} \cdot \delta_e
   & (\rho_e^{(b)} - \rho_e^{(b-1)})(\rho_e^{(b-1)} - \rho_e^{(b-2)}) < 0,\\[4pt]
   \texttt{move\_limit.increase} \cdot \delta_e
   & (\rho_e^{(b)} - \rho_e^{(b-1)})(\rho_e^{(b-1)} - \rho_e^{(b-2)}) > 0,\\[4pt]
   \delta_e & \text{otherwise},
   \end{cases}
   \f]
   clamped to \f$[\texttt{move\_limit.min}, \texttt{move\_limit.max}]\f$
   afterwards. A sign change (oscillation) shrinks the limit;
   monotonic progress grows it.
4. **Update.** The new design is the move-limit window clamped to the box,
   \f[
   \rho^{(b+1)} = \min\!\Bigl(x^{\max}, \max\!\Bigl(x^{\min},
   \min\bigl(\rho^{(b)} + \delta,\,
   \max\bigl(\rho^{(b)} - \delta,\,
   \rho^{(b)} + \Psi \tfrac{S}{S_{\max}}\bigr)\bigr)\Bigr)\Bigr),
   \f]
   with \f$\Psi = \f$ `step_length`. This is exactly Eq. D24 whenever
   \f$\rho^{(b)}\f$ lies in \f$[x^{\min}, x^{\max}]\f$ (see
   \ref configuration-solver-steepest-descent-bounds below for when it does
   not).

#### Only unconstrained problems {#configuration-solver-steepest-descent-unconstrained}

SDM handles box bounds only. If the case file defines any
`optimization.constraints`, initialisation stops with an error pointing to the
`"mma"` optimizer instead.

#### Convergence {#configuration-solver-steepest-descent-convergence}

There is no tolerance-based convergence criterion. A run ends when one of:

1. the step reports "converged" — only when the bound-projected gradient
   \f$S\f$ is exactly zero, i.e. \f$\rho^{(b)}\f$ is a KKT point of the
   box-constrained problem;
2. the maximum design change drops strictly below `stop_design_change`;
3. `max_iterations` or `max_runtime` is reached.

\note The paper's practical stopping rule,
\f$\lVert\Delta\rho\rVert_\infty \le 0.01\f$, corresponds to
`"stop_design_change": 0.01`. The base check is a strict `<`.

\warning Near a solution, SDM tends to settle into a period-2 cycle in which
each variable's move limit is repeatedly shrunk by `move_limit.decrease`,
until it is clamped to `move_limit.min`; the resulting step then sits at, or
just above, `move_limit.min`. If `stop_design_change` is not larger than
`move_limit.min`, criterion 2 above can never fire, and the run continues
until `max_iterations`/`max_runtime` instead.

#### Bounds and the Brinkman mask {#configuration-solver-steepest-descent-bounds}

For a Brinkman design with an optimization-domain mask, points outside that
domain are held at `0` by the design's forward mapping, regardless of `xmin`.
With `xmin > 0` those points therefore sit below `xmin` permanently, and —
because both the current and the updated design are masked to the same value
there — they do not contribute to the reported maximum design change.

An initial design that is infeasible (outside `[xmin, xmax]`) is projected
into the box on the very first step: the box clamp in the update above is
applied *after* the move-limit window, so that first move is not bounded by
`move_limit.initial` and can be larger than `move_limit.max`.

#### The CSV column {#configuration-solver-steepest-descent-csv}

The optimizer adds a `max_abs_gradient` column to `optimization_data.csv`:
the value logged for iteration \f$k\f$ is \f$S_{\max}\f$ of the
bound-projected direction computed at the *start* of iteration \f$k\f$, i.e.
evaluated at the design produced by iteration \f$k - 1\f$. Row 0, logged
before any step is taken, is `0`.

#### Checkpointing and restart {#configuration-solver-steepest-descent-checkpoint}

The design history \f$\rho^{(b-1)}\f$, \f$\rho^{(b-2)}\f$ and the per-variable
move limits \f$\delta\f$ are saved to, and restored from, the checkpoint under
`/SteepestDescent` (see \ref configuration-checkpointing below for the
general checkpoint settings). A restart must use the same number of MPI ranks
as the run that produced the checkpoint.

### Custom optimizers {#configuration-solver-custom}

An optimizer of your own is selected in the case file like a built-in one,
under an `optimization.solver.type` of your choosing, once its type has been
registered with `neko-top`. This follows the way Neko injects user-defined
source terms and simulation components.

#### Writing the type

A custom optimizer extends `optimizer_t` from the `optimizer` module and
implements its deferred procedures, `init_from_json`, `free`, `initialize`,
`step`, `validate`, `write`, `save_checkpoint_components` and
`load_checkpoint_components`;
\ref optimizer-interface "The optimizer_t interface" describes what each must
do. The constructor is

- `init_from_json(this, parameters, problem, design, simulation)`,

where `parameters` is the whole case file, so the optimizer reads its
settings from `optimization.solver`. The simulation is optional: the factory
passes it on when the driver gives one, as the `topopt` drivers do, and
leaves it absent otherwise, as in the [1D beam example](@ref beam).

Alongside the type, write an allocator, a subroutine with the interface
`optimizer_allocate` that allocates its argument to the custom type:

```fortran
subroutine my_optimizer_allocate(object)
  class(optimizer_t), allocatable, intent(inout) :: object
  allocate(my_optimizer_t::object)
end subroutine my_optimizer_allocate
```

#### Registering the type

The allocator is registered under the type name used in the case file with
`register_optimizer`:

```fortran
use optimizer, only: optimizer_allocate, register_optimizer

procedure(optimizer_allocate), pointer :: allocator

allocator => my_optimizer_allocate
call register_optimizer("my_optimizer", allocator)
```

The registration must come before `optimizer_factory` creates the optimizer.
Where to put it depends on the driver:

- In a driver of your own (`DRIVER_TYPE` `"custom"`, see
  [Advanced example setups](@ref examples-advanced)), call the registration
  before `optimizer_factory`.
- With the `"topopt-user"` driver, call it from `user_setup` in your `user`
  module. The driver calls `user_setup` before it creates the optimizer.

The `<module>_register_types` routines that Neko's `makeneko` calls are not
called by the `neko-top` drivers.

A type name must differ from `"mma"` and `"steepest_descent"` and from every
name registered before it, otherwise the registration stops with an error. An
unknown `optimization.solver.type` stops with an error listing the built-in
and the registered types, and an allocator that leaves its argument
unallocated stops with an error naming the type.

Once registered, the type is used like a built-in one:

```json
"optimization": {
    "solver": {
        "type": "my_optimizer",
        "max_iterations": 50
    }
}
```

### Checkpointing and restart {#configuration-checkpointing}

Neko-TOP supports checkpointing and restart of optimization runs. This is
particularly useful for long-running optimization problems, as it allows the
user to save the state of the optimization at regular intervals and restart from
the last checkpoint in case of a failure or if the optimization needs to be
paused. Additionally, a checkpoint can be emitted when a given maximum runtime
is reached, allowing the user to effectively set a maximum runtime for the
optimization.

When enabled, the checkpointing system will emit checkpoint files at regular
`interval`s during the optimization. Each checkpoint will be named according to
the following pattern: `path/base_iter.extension`, where `path` is the path
specified by the user for checkpoint files, `base` is the base name specified by
the user for checkpoint files, `iter` is the iteration number at which the
checkpoint was emitted, and `extension` is the file extension corresponding to
the chosen checkpoint format. A special case is the runtime-based checkpointing,
which will be named as `path/optimizer_rt_checkpoint.extension`.

In order to restart an optimization from a checkpoint, the user can specify the
checkpoint file to restart from in the case file under
`optimization.solver.restart_file`. When this parameter is set, the
optimization will be restarted from the specified checkpoint file. Please note
that the checkpoint file must be compatible with the current case file and
Neko-TOP version in order for the restart to work correctly. If the user has
not specified a checkpoint file to restart from, the optimizer looks for one
itself, in this order: when `max_runtime` is set, the runtime-based checkpoint
`optimizer_rt_checkpoint` of the checkpoint path; otherwise (or if that does not
exist) the checkpoint with the highest iteration number, searching downwards
from `max_iterations`, among those named after `checkpoint.path`,
`checkpoint.base` and `checkpoint.format`. The optimization then restarts
automatically from the file found, which lets a job that is requeued after a
crash or a runtime stop carry on.

Earlier versions gave an MMA problem without constraints one dummy
constraint, so that their checkpoints of such a problem hold one constraint.
A checkpoint written by an earlier version with one constraint is accepted
by a problem without constraints, with a warning in the log, and only the
state of the design variables is taken from it. Such a file cannot tell the
dummy constraint from a real one: if it came from a problem with a real
constraint, that constraint is dropped. Checkpoints written by the current
version carry a format marker, and for them, as for any other difference in
the number of constraints, a mismatch is an error.

On a restart, any \ref continuation "continuation" parameters are first
restored to the values they held at the checkpointed iteration, before the
problem is re-evaluated at the restored design — so the first post-restart
gradient matches the one from the original run. The optimization log and the
optimizer's design, sensitivity, forward and adjoint output of the
checkpointed iteration are not written again, since the run that produced the
checkpoint already wrote them: the output continues with the next iteration.

A restart appends its rows to `optimization_data.csv` when the first line of
that file is the header of the restarted run, compared without whitespace and
line endings. When there is no log, or it is empty, or its first line is empty
or blank (whitespace only), the restart writes its header to it, and appends
to it. A log with another header, such as one written by an earlier version
with other columns, stops the run with the error
`optimizer: the log "<name>" has another header than this run. Move or rename it before restarting.`
and nothing is written to it: move or rename the old log, and restart again.
In particular, a run without constraints that was started with an earlier
version stops with this error on a restart, because its log has the
`scaling factor` column that the log of a problem without constraints no
longer has. A log that exists but cannot be read stops the run with the error
`optimizer: the log "<name>" exists but cannot be read.`

Parameters related to checkpointing can be set under the `optimization.solver`
section of the case file.

| Parameter             | Type    | Default                | Description                                                                                                                                                                                               |
| --------------------- | ------- | ---------------------- | --------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `restart_file`        | string  | `""`                   | Filename of a checkpoint file to restart from. If this parameter is set, the optimization will be restarted from the specified checkpoint file. The file must exist, and its suffix must be `.h5`, `.hdf5` or `.hf5` (`.hdf` is not accepted here, although `checkpoint.format` accepts `"hdf"`); otherwise the restart stops with an error. |
| `checkpoint.interval` | integer | -1                     | Interval (in iterations) at which checkpoints are emitted. If set to a positive value, a checkpoint will be emitted every `checkpoint.interval` iterations. Any value of `0` or below, not only `-1`, emits no interval checkpoints. |
| `checkpoint.path`     | string  | `"./checkpoints/"`     | Path where checkpoint files will be saved.                                                                                                                                                                 |
| `checkpoint.base`     | string  | `"optimizer_checkpoint"` | Base name for checkpoint files.                                                                                                                                                                          |
| `checkpoint.format`   | string  | `"hdf5"`               | Format for checkpoint files. Accepted spellings are `"h5"`, `"hdf5"`, `"hf5"` and `"hdf"`, all of which write an HDF5 file.                                                                                |
| `checkpoint.overwrite` | boolean | `false`               | Whether an existing checkpoint file of the same name is overwritten when a checkpoint is written. |

## Adjoint over-integration (dealiasing) {#configuration-adjoint-dealias}

Several adjoint contributions are evaluated on a higher-order Gauss-Legendre
space in order to remove the aliasing error of their nonlinear products. Four
of them are switched independently by the keys below. The adjoint
scalar-velocity coupling term has no key of its own; see
\ref configuration-adjoint-dealias-coupling "Scalar coupling term" below.

| Key                                                     | Controls                                                                 |
| ------------------------------------------------------- | ------------------------------------------------------------------------ |
| `optimization.design.dealias`                           | The Brinkman source term, in **both** the forward and the adjoint solve. |
| `optimization.objectives[i].dealias_forcing`            | The adjoint forcing of a `brinkman_dissipation` objective.               |
| `optimization.objectives[i].dealias_sensitivity`        | The sensitivity contribution of a `brinkman_dissipation` objective.      |
| `optimization.augmented_lagrangian.dealias_sensitivity` | The sensitivity of the augmented Lagrangian objective.                   |

### Default behaviour {#configuration-adjoint-dealias-default}

**All four keys default to `case.numerics.dealias`**, i.e. the adjoint follows
whatever the forward problem does. Setting any of the keys explicitly overrides
that default for that contribution alone. `case.numerics.dealias` has to be
present in the case file: the design, the `brinkman_dissipation` objective and
the augmented Lagrangian read it without a fallback (`json_get`), so it is
required even where all four keys are written out, and a case file without it
stops the set-up with a missing-parameter error.

\note **This is a behavioural change, and it is not limited to the adjoint.**
These keys previously defaulted to `true` in isolation, regardless of
`case.numerics.dealias`. A case file which sets `"dealias": false` under
`case.numerics` and does **not** set any of the four keys above will now
evaluate the Brinkman source term, the scalar coupling term, the adjoint
forcing and the sensitivity **without** over-integration, where it previously
over-integrated all four. `optimization.design.dealias` is read once and
passed to both the forward and the adjoint Brinkman source terms
(`design_brinkman.f90`), so this also changes the **forward velocity and
pressure solution**, every field output, and any checkpoint or restart
byte-comparison for such a case -- not only its objective and sensitivity
values, which change too. The change is intentional: the previous defaults
made it impossible to disable over-integration from the case file alone, and
forced the adjoint solver to allocate its full Gauss over-integration stack on
every run. To recover the previous results exactly, set the relevant keys to
`true` explicitly; the scalar coupling term can no longer be over-integrated on
its own (see \ref configuration-adjoint-dealias-coupling "Scalar coupling term"
below). Case files which set `case.numerics.dealias` to `true`, or which
already set the four keys explicitly, are unaffected by this default change.
A case file that still sets the now-removed
`case.adjoint_scalar.dealias_coupling_term` key is not covered by that: the
code ignores the key, so the run follows `case.numerics.dealias` instead of
the old setting, and the case-file schema rejects it.

\note The key controlling the augmented Lagrangian sensitivity was previously
read from the root-level path `adjoint_fluid.dealias_sensitivity`, a sibling of
`case` and `optimization`. Nothing set that path, so it always fell back to its
default. It is now read from
`optimization.augmented_lagrangian.dealias_sensitivity`. The old path is no
longer consulted.

### Scalar coupling term {#configuration-adjoint-dealias-coupling}

The term the adjoint scalar adds to the adjoint momentum equation is the
transpose of the linearised advection of the primal scalar, so it is
over-integrated exactly when that advection is, that is when
`case.numerics.dealias` is `true`. Any other choice would make the computed
sensitivity something other than the gradient of the objective. The key
`case.adjoint_scalar.dealias_coupling_term`, which used to switch this term
separately, has therefore been removed. The code ignores it, and the case-file
schema rejects a case file that still sets it. Delete the key from such a case
file.

## Adjoint scalar solver settings {#configuration-adjoint-scalar-solver}

The adjoint scalar is configured under `case.adjoint_scalar`, as the adjoint of
the scalar in `case.scalar`. Adjoints of several scalars, under
`case.adjoint_scalars`, are not supported yet.

Each of the following keys is read from `case.adjoint_scalar` if it is set
there, and otherwise from `case.scalar`:

- `solver.type`
- `solver.preconditioner.type`
- `solver.preconditioner`, the object with the settings of the preconditioner
- `solver.absolute_tolerance`
- `solver.max_iterations`
- `solver.projection_space_size`
- `solver.projection_hold_steps`
- `solver.monitor`
- `strict_convergence`

For example, setting only `solver.max_iterations` under `case.adjoint_scalar`
changes that limit for the adjoint scalar alone. The adjoint scalar does not
read `solver.space_size`, so a `gmres` solver for it uses the default Krylov
space size.

By default, an adjoint scalar solve that does not reach its tolerance within
its iteration limit is reported in the log, and the run continues. With
`"strict_convergence": true` the run stops with an error instead. Set in
`case.scalar`, the key applies to the adjoint scalar too, unless
`case.adjoint_scalar` sets its own. The adjoint scalar does not follow
`case.fluid.strict_convergence`.

## Additional reading {#configuration-additional}

The individual components are described in greater detail in the linked
sections.

- \subpage adjoint_case_keys
- \subpage design_types
- \subpage mapping_cascade
- \subpage objectives_and_constraints
- \subpage simulation_components
- \subpage unsteady_simulation
- \ref validating_case_files
