# Objectives and constraints {#objectives_and_constraints}

\tableofcontents

`Neko-top` allows the user to solve constrained optimization problems,
often times but not limited to, topology optimization problems involving fluid 
mechanics.

Objectives and constraints enter the `.case` file in `neko-top` as lists

```
{
    "version": 1.0,
    "case": {},
    "optimization": {
        "objectives": [],
        "constraints": []
    }
}
```

Both lists are optional: a case file that omits either simply has no
objectives, or no constraints. Each entry is an object whose `type` selects
the objective or constraint; its keys are listed in the sections below. The
case-file schemas check these keys, see \ref validating_case_files.

In `neko-top` multiple objectives can be prescribed in a list, resulting in
a multi-objective optimization problem which is handled by a weighted sum of all
prescribed objectives
\f[
\mathcal{F} = \sum_i w_i \mathcal{F}_i,
\f]
where \f$\mathcal{F}i\f$ is an objective value \f$w_i\f$ is a prescribed weight.

Multiple constraints on the other hand are also entered in a list but are
handled through the MMA functionality discussed in 
[The Method of Moving Asymptotes (MMA)](@ref MMA).

The following objectives

1. [Viscous dissipation](@ref objective_dissipation)
2. [Brinkman dissipation](@ref objective_velocity_penalty)
3. [Scalar mixing](@ref objective_scalar_mixing)

and constraints

1. [Volume constraint](@ref constraint_volume)

have currently been implemented in `neko-top`·
Objectives and constraints of your own can be added to this list without
changing `neko-top`, see
[Custom objectives and constraints](@ref objectives_custom).

## Objectives {#objectives}

### Continuation of the weight {#objectives_weight_continuation}
The `weight` of every objective may be given as an array of reals instead of a
single real. The first entry is the initial weight, and the weight then steps
through the array as the optimization proceeds: each value is held for the
number of iterations given by the objective's `weight_iterations` key, which
defaults to `optimization.solver.continuation_iterations` (itself `1` when
absent), and the last value is held from then on. A number of iterations of
`0` or below disables the schedule: the weight stays at its first entry.
`weight_iterations` is only read when `weight` is an array. The mechanism is
described in \ref continuation. Every array-valued weight is logged under the
column name `weight`, so two objectives with array weights produce two columns
of the same name in `optimization_data.csv`.

### Time integration for unsteady objectives {#objectives_time_integration}
For unsteady simulations, the instantaneous objective is averaged over time,
\f[
\mathcal{F} = \frac{1}{|W|} \int_W f(t) \, dt,
\f]
where \f$W\f$ is the objective's own time window and \f$|W|\f$ its length.
Averaging rather than integrating keeps the objective on the same scale as the
instantaneous quantity it is built from.

The window can be restricted with the optional input parameters `start_time`
and `end_time`. Their defaults are `0.0` and `+\infty`, so the full simulated
horizon is used unless a smaller window is prescribed.

The objective is sampled once per completed timestep, and \f$|W|\f$ is the
total length of time actually sampled. A window is therefore truncated to the
part of it that was simulated, and the reported number is the mean over what
was simulated. In particular the average is normalised by the window, not by
the length of the run, so **a windowed objective does not change when the run
is made longer**: an objective windowed to \f$[2.5, 6.0]\f$ reports the same
value whether the simulation stops at \f$t = 6\f$ or continues to \f$t = 20\f$.

The sample after the \f$n\f$-th timestep is taken at \f$t_0 + n \Delta t\f$,
counted from the time \f$t_0\f$ the run starts from, rather than at a time
summed step by step, whose round-off grows with the length of the run.

A window that never overlaps the simulated interval accumulates nothing. The
objective then reports zero and a warning is written to the log.

The unsteady adjoint applies an objective's forcing at exactly the timesteps
its average samples, decided by the same test. A window boundary placed on a
timestep therefore needs no special care, and an `end_time` equal to the
simulation's own behaves as the `+\infty` default. The forcing is also scaled
by the length of the run over \f$|W|\f$. The term that couples the adjoint to
the design is averaged over the whole run, and the scaling keeps the
sensitivity that of the window average. The adjoint fields of a windowed
objective are larger by the same factor.

The window only applies to unsteady problems. A steady problem evaluates its
objectives once, on the converged field, so `start_time` and `end_time` have no
effect there, and a note in the log says so when either is set.

The two paths agree wherever they are asking the same question. Once a problem
has reached a steady state, an unsteady objective averaged over a window inside
the converged part of the run reports what the steady path reports for the same
problem: the field no longer changes, so its average over the window is its
converged value. The `steady` simulation component, which drives a steady
problem to convergence and freezes the fluid there, belongs to the steady path
alone: an unsteady problem that declares it stops with an error at setup.

They also agree trivially at the end of any run, converged or not: an unsteady
objective windowed to the final timestep alone reports exactly what the steady
path reports, because a one-sample average is the sample. Selecting that single
step is easier than it looks. The time loop stops at the *first* step reaching
the simulation's `end_time`, so unless `end_time` falls exactly on a step, the
run overshoots it by up to one `dt` -- with `end_time` \f$0.0475\f$ and `dt`
\f$0.005\f$ it takes ten steps and finishes at \f$t = 0.05\f$. A window whose
`start_time` is the simulation's own `end_time` therefore captures precisely
that last step and nothing before it.

An `end_time` falling exactly on a step needs no special care. The time is
accumulated by repeated addition of `dt`, so it lands a few ULP either side of
such an `end_time`, and the end-of-run check allows for that: `end_time`
\f$0.05\f$ with `dt` \f$0.005\f$ takes ten steps and finishes at
\f$t = 0.05\f$, on the steady and the unsteady path alike. Earlier versions
compared without that allowance on the unsteady path, took an eleventh step
and finished at \f$t = 0.055\f$, which is why some test cases place `end_time`
half a step off a boundary. That is no longer required.

For example,

```json
{
    "type": "scalar_mixing",
    "phi_ref": 0.5,
    "weight": 1.0,
    "start_time": 2.5,
    "end_time": 6.0
}
```

accumulates the scalar-mixing objective only over the interval
\f$2.5 \le t \le 6.0\f$, and reports its mean over that interval.

For the underlying adjoint formulation and how objective functions generate
adjoint forcing terms, please refer to
[Adjoint sensitivity analysis](@ref adjoint).

### Viscous dissipation {#objective_dissipation}

This objective is used to either minimize or maximize the viscous dissipation.
It takes the form
\f[
\mathcal{F} = \frac{1}{|\Omega_\text{obj}|}\int_{\Omega_\text{obj}}
\frac{\mu}{2} |\nabla \mathbf{u}|^2 d\Omega,
\f]
where \f$\mathbf{u}\f$ is the fluid velocity, \f$\Omega_\text{obj}\f$ is the
objective domain, \f$\mu\f$ is the dynamic viscosity, and
\f$|\nabla \mathbf{u}|^2\f$ denotes the Frobenius norm of the velocity
gradient. Here \f$|\Omega_\text{obj}|\f$ denotes the volume of the objective
domain.

The objective can be selected by prescribing `"type": "viscous_dissipation"`
and has the following input parameters:


| Name         | Description                                                                                                             | Admissible values      | Default value         |
| ------------ | ----------------------------------------------------------------------------------------------------------------------- | ---------------------- | --------------------- |
| `weight`     | The weight used in the objective. An array is stepped through by continuation, see \ref objectives_weight_continuation. | Real or array of reals | `1.0`                 |
| `mask_name`  | The name of the `point_zone` indicating \f$\Omega_\text{obj}\f$.                                                        | String                 | `""`                  |
| `name`       | The name that will appear in `optimization_data.csv`                                                                    | String                 | `Viscous dissipation` |
| `start_time` | Start of the active time window for unsteady accumulation.                                                              | Real                   | `0.0`                 |
| `end_time`   | End of the active time window for unsteady accumulation.                                                                | Real                   | `+\infty`             |

### Brinkman dissipation {#objective_velocity_penalty}
In the works of [A. Gersborg-Hansen et al. (2005)](https://link.springer.com/article/10.1007/s00158-004-0508-7)
an objective function of the form
\f[
\mathcal{F} = \frac{1}{|\Omega_\text{obj}|}\int \frac{1}{2} 
\left[
\underset{I}{\nabla \mathbf{u} \cdot \left(\nabla \mathbf{u} + (\nabla \mathbf{u})^T \right)}
+ \underset{II}{\chi \mathbf{u} \cdot \mathbf{u} }
\right] d\Omega,
\f]

where \f$\mathbf{u}\f$ is the fluid velocity and \f$\chi\f$ the Brinkman amplitude
was used, claiming:
> Term I is half of the part of the dissipation function that is
> associated with the in-plane components of the stretching
> tensor (cf. Currie (2003)), while term II is half the part associated 
> with the out-of-plane components. The latter part
> arises from the parabolic velocity profile in the lubrication
> theory (2). From an optimization perspective, term II links
> the cost function directly to the two-dimensional velocity
> field.

[Later works](https://doi.org/10.1016/j.compfluid.2022.105387) have argued that
this second term can also be used to penalize intermediate values of the
design indicator and promote binary designs. Hence, this second term is considered
a "velocity penalty" in `neko-top` and takes the form
\f[
\mathcal{F} = \frac{1}{|\Omega_\text{obj}|}\int_{\Omega_\text{obj}} 
\frac{1}{2} \chi \mathbf{u}^2 d\Omega.
\f]

The objective can be selected by prescribing `"type": "brinkman_dissipation"`
and has the following input parameters:

\note the naming convention of `"brinkman_dissipation"` comes from the original claim
based on lubrication theory written by Gersborg-Hansen et al.


| Name                  | Description                                                                                                                                                                                                     | Admissible values      | Default value           |
| --------------------- | --------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- | ---------------------- | ----------------------- |
| `weight`              | The weight used in the objective. An array is stepped through by continuation, see \ref objectives_weight_continuation.                                                                                         | Real or array of reals | `1.0`                   |
| `mask_name`           | The name of the `point_zone` indicating \f$\Omega_\text{obj}\f$.                                                                                                                                                | String                 | `""`                    |
| `name`                | The name that will appear in `optimization_data.csv`                                                                                                                                                            | String                 | `Brinkman dissipation`  |
| `dealias_forcing`     | If the objective is integrated on the over-integration (Gauss-Legendre) points rather than the GLL points. Must equal `dealias_sensitivity`. See [Adjoint over-integration](@ref configuration-adjoint-dealias) | logical                | `case.numerics.dealias` |
| `dealias_sensitivity` | Must equal `dealias_forcing`. See [Adjoint over-integration](@ref configuration-adjoint-dealias)                                                                                                                | logical                | `case.numerics.dealias` |
| `start_time`          | Start of the active time window for unsteady accumulation.                                                                                                                                                      | Real                   | `0.0`                   |
| `end_time`            | End of the active time window for unsteady accumulation.                                                                                                                                                        | Real                   | `+\infty`               |

`dealias_forcing` and `dealias_sensitivity` select a single quadrature for
the objective's value, its adjoint forcing and its sensitivity. The
sensitivity is the gradient of the reported value only when all three use the
same one, so a case that sets the two keys differently is rejected. The
adjoint solver builds its over-integration space on demand and this objective
requests it when the keys are `true`, so they act whether or not
`numerics.dealias` is set.

### Scalar mixing {#objective_scalar_mixing}

This objective is used to either minimize or maximize the mixing of a passive
scalar.
It takes the form

\f[
\mathcal{F} = \frac{1}{|\Omega_\text{obj}|}\int_{\Omega_\text{obj}} 
\frac{1}{2} (\phi - \phi_\text{ref})^2 d\Omega,
\f]

where \f$\phi\f$ is the scalar field, \f$\Omega_\text{obj}\f$ is the
objective domain, \f$|\Omega_\text{obj}|\f$
denotes the volume of the objective domain and \f$ \phi_\text{ref}\f$ is
a target concentration.

The objective can be selected by prescribing `"type": "scalar_mixing"` 
and has the following input parameters:


| Name          | Description                                                                                                             | Admissible values      | Default value   |
| ------------- | ----------------------------------------------------------------------------------------------------------------------- | ---------------------- | --------------- |
| `weight`      | The weight used in the objective. An array is stepped through by continuation, see \ref objectives_weight_continuation. | Real or array of reals | `1.0`           |
| `mask_name`   | The name of the `point_zone` indicating \f$\Omega_\text{obj}\f$.                                                        | String                 | `""`            |
| `phi_ref`     | \f$\phi_\text{ref}\f$ in the above equation.                                                                            | Real                   | -               |
| `scalar_name` | The name of the primal scalar the objective is evaluated on.                                                            | String                 | `"s"`           |
| `name`        | The name that will appear in `optimization_data.csv`                                                                    | String                 | `Scalar Mixing` |
| `start_time`  | Start of the active time window for unsteady accumulation.                                                              | Real                   | `0.0`           |
| `end_time`    | End of the active time window for unsteady accumulation.                                                                | Real                   | `+\infty`       |

\note The objective needs an adjoint scalar: without `case.adjoint_scalar`
the set-up stops with "adjoint passive scalar not initialized". See
\ref adjoint_case_keys.

## Constraints {#constraints}

### Volume constraint {#constraint_volume}

This constraint is used to constrain the volume of the design in the domain.
It takes the form

\f[
\mathcal{C} = \frac{1}{|\Omega_\text{opt}|}\int_{\Omega_\text{opt}} \rho d\Omega,
\f]

where \f$\rho\f$ is the material indicator, \f$\Omega_\text{opt}\f$ is the
optimization domain and \f$|\Omega_\text{opt}|\f$
denotes the volume of the optimization domain.

The constraint can be used to enforce either a minimum or maximum volume, i.e.
\f$ \mathcal{C} > \mathcal{C}_\text{min} \f$ or \f$ \mathcal{C} < \mathcal{C}_\text{max} \f$.

\note Without a `mapping` key the volume constraint is evaluated on the
unfiltered material indicator function. With one, the constraint builds its own
mapping cascade from that list and evaluates the volume on the mapped design.
It cannot be attached to an intermediate stage of the design's own cascade.

The volume constraint works with any design, built-in or
[custom](@ref design_types-custom), that holds one value per node of the fluid
mesh, ordered as the nodes of the fluid; the `brinkman` design is one. The
size is checked when the constraint is set up, and a design of any other size
stops the run with the error `Volume constraint needs a design with one value
per node of the fluid mesh, but design "<name>" has <n> values for <m> nodes`,
with the name of the design and the two sizes filled in. The
case-file schema cannot see mesh sizes and does not check this. This holds
once the generalisation of the volume constraint to any design is merged;
until then the constraint stops the run on any design other than `brinkman`.

The constraint can be selected by prescribing `"type": "volume"` 
and has the following input parameters:


| Name        | Description                                                                                                                                                                                                                           | Admissible values        | Default value        |
| ----------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- | ------------------------ | -------------------- |
| `limit`     | \f$ \mathcal{C}_\text{min} \f$ or \f$ \mathcal{C}_\text{max} \f$  in the above equation                                                                                                                                               | Real                     | -                    |
| `is_max`    | Indicate whether a minimum or maximum volume constraint should be applied.                                                                                                                                                            | `true` or `false`        | `false`              |
| `mask_name` | The name of the `point_zone` indicating \f$\Omega_\text{opt}\f$, the domain over which the volume is measured.                                                                                                                        | String                   | `""`                 |
| `name`      | The name that will appear in `optimization_data.csv`                                                                                                                                                                                  | String                   | `Volume constraint`  |
| `mapping`   | A mapping cascade applied to the design before the volume is evaluated, for instance a filter, so that the volume is computed from a filtered design. The entries are those of the design's `mapping` list, see \ref mapping_cascade. | Array of mapping objects | omitted (no mapping) |

## Custom objectives and constraints {#objectives_custom}

An objective or constraint of your own is listed in the case file like a
built-in one, under a `type` name of your choosing, once its type has been
registered with `neko-top`. This follows the way Neko injects user-defined
source terms and simulation components.

### Writing the type

A custom objective extends `objective_t` from the `objective` module, and a
custom constraint extends `constraint_t` from the `constraint` module. Both
types must implement `free`, `update_value` and `update_sensitivity`, and a
constructor taking the JSON entry of the case file:

- `init_json(this, json, design)` when the problem is set up without a
  simulation, as in the [1D beam example](@ref beam);
- `init_json_sim(this, json, design, simulation)` when it is set up with one,
  as by the `topopt` drivers.

The factory calls the first when the problem was given no simulation and the
second otherwise. The constructor reads its parameters from `json`, which
holds the entry of this objective or constraint alone, and calls `init_base`.

Alongside the type, write an allocator, a subroutine with the interface
`objective_allocate` or `constraint_allocate` that allocates its argument to
the custom type. For the stress constraint of the 1D beam example:

```fortran
subroutine stress_con_allocate(object)
  class(constraint_t), allocatable, intent(inout) :: object
  allocate(stress_con::object)
end subroutine stress_con_allocate
```

### Registering the type

The allocator is registered under the type name used in the case file with
`register_objective` or `register_constraint`:

```fortran
use constraint, only: constraint_allocate, register_constraint

procedure(constraint_allocate), pointer :: allocator

allocator => stress_con_allocate
call register_constraint("beam_stress", allocator)
```

The problem creates its objectives and constraints when it is initialised, so
the registration must come before `problem_t%init`. Where to put it depends
on the driver:

- In a driver of your own (`DRIVER_TYPE` `"custom"`, see
  [Advanced example setups](@ref examples-advanced)), call the registration
  before `problem_t%init`, as the [1D beam](@ref beam) and [MMA](@ref mma)
  examples do.
- With the `"topopt-user"` driver, call it from `user_setup` in your `user`
  module. The driver calls `user_setup` before it initialises the problem.

The `<module>_register_types` routines that Neko's `makeneko` calls are not
called by the `neko-top` drivers.

A type name must differ from the names of the built-in types and from every
name registered before it, otherwise the registration stops with an error.
An unknown `type` in the case file stops with an error listing the built-in
and the registered types, and an allocator that leaves its argument
unallocated stops with an error naming the type.

Once registered, the type is used like a built-in one:

```json
"constraints": [
    {
        "type": "beam_stress",
        "name": "stress_con_1",
        "global_index": 1,
        "sigma_max": 250e6
    }
]
```
