# Simulation {#simulation}

\tableofcontents

\attention This is under construction, but should describe the notion of a
simulation. 

## Source terms {#source_term}
\attention This is under construction.

### Brinkman source term {#source_brinkman}

The Brinkman design (`design_brinkman.f90`) adds Neko's
`brinkman_source_term_t` to the forward and the adjoint momentum equations,
built with `init_from_components` from the mapped Brinkman amplitude and the
forward or adjoint velocity. Both terms read the amplitude on every call, so
the design's in-place updates are seen. They are over-integrated if
`optimization.design.dealias` is true; it defaults to `case.numerics.dealias`.

### Viscous dissipation {#source_dissipation}

### Brinkman dissipation {#source_lube}

### Scalar mixing {#source_scalar_mixing}

### Scalar convection {#source_scalar_convection}
