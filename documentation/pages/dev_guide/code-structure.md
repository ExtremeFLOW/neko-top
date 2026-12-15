# Code structure {#code-structure}
\tableofcontents

This page provides an overview of the code structure of the Neko-TOP library.
The structure is designed to be modular and extensible, with a clear separation
of concerns between the different components of the library, while supporting
the control of the optimization loop. The library is designed to be
flexible and allow for easy extension and modification.


## Components
`neko-top` distinguishes between five key objects:
- \subpage design. The design space over which one optimizes.
- \subpage problem. The definition of the optimization problem being solved.
- \subpage optimizer. The optimization algorithm used to solve the optimization
  problem.
- \subpage simulation. Specifically for problems involving fluid mechanics, a
  simulation can allow for interfaces with `neko` to perform forward simulation
  and additional `neko-top` libraries to perform adjoint sensitivity analysis.
- \subpage continuation. The continuation strategy for gradually changing
  different parameters in the run time using a continuation scheduler.

The drivers in `sources/drivers/` create these objects in the order
simulation, design, problem, optimizer (`design_factory`, `problem_t%init`,
`optimizer_factory`), and `optimizer_t%run` then iterates.

## Directory layout {#code-structure-layout}

The library sources are under `sources/` and are built into the static library
`neko-top` (`sources/CMakeLists.txt`).

| Directory | Contents |
|---|---|
| `sources/neko_top.f90` | `neko_top_register_types`, which adds Neko-TOP's simulation components and source terms to Neko's registries; called at the start of every driver |
| `sources/drivers/` | The main programs: `neko.f90`, `neko-user.f90`, `topopt.f90`, `topopt-user.f90` |
| `sources/design/` | `design_t`, `design_factory` and the design types in `design_types/` |
| `sources/problem/` | `problem_t`, the functional base types, and the objectives (`objectives/`) and constraints (`constraints/`) with their factories |
| `sources/optimizer/` | `optimizer_t`, `optimizer_factory`, the MMA and steepest descent optimizers, and their CPU and device kernels (`bcknd/`) |
| `sources/mma/` | The MMA algorithm used by `mma_optimizer_t` |
| `sources/mapping_functions/` | The mappings of the design chain (`mapping_t` and its extensions, `mapping_fctry.f90`, `mapping_handler.f90`) with CPU and device kernels in `bcknd/` |
| `sources/simulation/` | `simulation_t`, holding the forward and adjoint cases |
| `sources/adjoint/` | The adjoint case, fluid, scalar and advection types, and the adjoint time loop (`simulation_adjoint.f90`) |
| `sources/continuation/` | The continuation scheduler |
| `sources/state_recovery/` | Storage and recovery of the forward states for the adjoint run, and checkpointing of them (`checkpoint/`) |
| `sources/simulation_components/` | Simulation components registered with Neko (`steady`) |
| `sources/source_terms/` | Source terms registered with Neko |
| `sources/IO/hdf5/` | HDF5 checkpoint IO of the design and the optimizers |
| `sources/neko_ext/` | Extensions of Neko kept here, see `sources/neko_ext/readme.md` |
| `sources/user_modules/` | `user_initial_conditions` |

New sources are added to the `CMakeLists.txt` of their directory.

## Extension points {#code-structure-extension}

The design, objective, constraint and optimizer types are created by a factory
from the `type` entry of the case file. Each factory has a list of built-in
types and a run-time registry for types defined in user code
(`register_design`, `register_objective`, `register_constraint` and
`register_optimizer`); the registration comes before the object is created.
How to add a type to `neko-top` itself is described on the page of each
object: \ref design-adding "design", \ref problem-adding "objectives and
constraints" and \ref optimizer-adding "optimizer".
