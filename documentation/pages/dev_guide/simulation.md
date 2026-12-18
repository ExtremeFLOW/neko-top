# Simulation {#simulation}

\tableofcontents

\attention This page is under construction. It lists what the code provides;
the physics is described in the \ref theory "theory" section.

## The simulation type {#simulation-type}

`simulation_t` (`sources/simulation/simulation.f90`, module `simulation_m`)
holds the forward (primal) Neko case, `neko_case`, and the adjoint case,
`adjoint_case`, together with the fluid, scalar, adjoint fluid and adjoint
scalar they contain, the field output of both problems and the state recovery
system used to hand the forward states to the adjoint run. Its public
procedures are `init`, `free`, `run_forward`, `run_backward`, `reset`,
`set_output_counter`, `set_design_iteration`, `write`, `write_forward` and
`write_adjoint`.

The drivers (`sources/drivers/topopt.f90`, `topopt-user.f90`) initialise one
`simulation_t` from the case file and pass it to the design, problem and
optimizer.

## Source terms {#source_term}

`neko_top_register_types` (`sources/neko_top.f90`) is called at the start of
every driver. It calls `register_simcomps` and `register_source_terms`, which
add Neko-TOP's simulation components and source terms to Neko's registries
(`sources/simulation_components/neko_top_simcomps.f90`,
`sources/source_terms/neko_top_source_terms.f90`). The simulation component
registered is `steady`. The source terms registered, and the file defining each
type, are:

| `type` in the case file | File in `sources/source_terms/` |
|---|---|
| `simple_brinkman` | `simple_brinkman_source_term.f90` |
| `adjoint_viscous_dissipation` | `adjoint_viscous_dissipation_source_term.f90` |
| `adjoint_brinkman_dissipation` | `adjoint_brinkman_dissipation_source_term.f90` |
| `adjoint_mixing_scalar` | `adjoint_mixing_scalar_source_term.f90` |
| `adjoint_scalar_convection` | `adjoint_scalar_convection_source_term.f90` |

\attention The sections below are under construction.

\warning The five source terms that Neko-TOP registers in Neko's registry
(`simple_brinkman`, `adjoint_brinkman_dissipation`,
`adjoint_viscous_dissipation`, `adjoint_scalar_convection` and
`adjoint_mixing_scalar`) are built in code, by the design, the objectives and
the adjoint. They cannot be selected from a case file: their `init_from_json`
is empty, so an entry of one of these types in `source_terms` (or in
`case.adjoint_fluid.source_term`) would be allocated without being initialised.
The case-file schema rejects them.

### Brinkman source term {#source_brinkman}

### Viscous dissipation {#source_dissipation}

### Brinkman dissipation {#source_lube}

### Scalar mixing {#source_scalar_mixing}

### Scalar convection {#source_scalar_convection}
