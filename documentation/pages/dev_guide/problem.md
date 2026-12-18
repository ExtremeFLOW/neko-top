# Problem {#problem}

\tableofcontents

\attention This page is under construction. It lists what the code provides.

## Overview {#problem-overview}

`problem_t` (`sources/problem/problem.f90`) is the optimization problem: a
list of objectives and a list of constraints, each evaluated on a
\ref design "design", and, when a simulation is present, on the forward and
adjoint fields of a `simulation_t` (see \ref simulation). It is a concrete
type, not an abstract one; the optimizer calls its procedures and reads the
results back.

## Objectives and constraints {#problem-functionals}

Objectives and constraints share the abstract base type `base_functional_t`
(`sources/problem/base_functional.f90`), which holds the value, the
sensitivity vector, an optional mask and a time window, and implements
`init` (`init_json`, or `init_json_sim` with a simulation), the getters, the
log helpers and the accumulation procedures. A concrete type implements the
deferred procedures `free`, `update_value` and `update_sensitivity`.

- `objective_t` (`sources/problem/objective.f90`) adds a `weight` and the
  adjoint forcing scale.
- `constraint_t` (`sources/problem/constraint.f90`) adds nothing beyond the
  base type.

The types selectable in the case file are in `sources/problem/objectives/` and
`sources/problem/constraints/`:

| Case-file `type` | Type | Directory |
|---|---|---|
| `viscous_dissipation` | `viscous_dissipation_objective_t` | `objectives/` |
| `scalar_mixing` | `scalar_mixing_objective_t` | `objectives/` |
| `brinkman_dissipation` | `brinkman_dissipation_objective_t` | `objectives/` |
| `volume` | `volume_constraint_t` | `constraints/` |

See \ref objectives_and_constraints "Objectives and constraints" for their
case-file keys. `augmented_lagrangian_objective_t`
(`objectives/augmented_lagrangian_objective.f90`) is not selectable by
`type`: `problem_t%read_objectives` appends it to the objective list whenever
a simulation is present. `dummy_constraint_t`
(`constraints/dummy_constraint.f90`) is not among the types the constraint
factory knows.

## Creating a problem {#problem-init}

`problem_t%init(parameters, design, simulation)` reads the objectives from
`optimization.objectives` and the constraints from `optimization.constraints`
of the case file and creates each one with `objective_factory` and
`constraint_factory`. The simulation is optional. Objectives and constraints
can also be added from code with `add_objective` and `add_constraint`.

## Evaluating a problem {#problem-evaluate}

- `compute(design, simulation)` evaluates the objectives and constraints at
  the current design. With a simulation, it resets the simulation; for a
  steady one it runs `run_forward` and then updates the objectives, and for an
  unsteady one it calls `run_forward_unsteady`, which accumulates the
  objectives during the run. Without a simulation, it updates the objectives
  directly. The constraints are updated in every case.
- `compute_sensitivity(design, simulation)` evaluates the sensitivities in the
  same way, with `run_backward` or `run_backward_unsteady`, then maps the
  objective sensitivity back through the design with `design%map_backward`.
- `get_objective_value`, `get_all_objective_values`, `get_constraint_values`,
  `get_objective_sensitivities` and `get_constraint_sensitivities` return the
  results; `get_log_header`, `get_log_size` and `get_log_values` feed the
  optimizer's convergence log.

## Adding an objective or a constraint {#problem-adding}

An objective or constraint kept in user code is registered at run time with
`register_objective` or `register_constraint`, before `problem_t%init`; see
\ref objectives_custom "Custom objectives and constraints".

To add one to `neko-top` itself:

1. Extend `objective_t` or `constraint_t` in its own module under
   `sources/problem/objectives/` or `sources/problem/constraints/` and
   implement the deferred procedures above.
2. In the factory submodule (`objective_factory.f90` or
   `constraint_factory.f90` in the same directory), add the case-file type
   string to the `KNOWN_TYPES` array and a matching `case` branch to
   `objective_allocator` or `constraint_allocator`.
3. List the source in the `CMakeLists.txt` of that directory.
