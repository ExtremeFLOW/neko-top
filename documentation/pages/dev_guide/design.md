# Design {#design}

\tableofcontents

\attention This page is under construction. It lists what the code provides.

## The `design_t` interface {#design-interface}

`design_t` (`sources/design/design.f90`) is the abstract base type of the
variables being optimized. A concrete design extends it and implements the
deferred procedures `free`, `get_values`, `update_design`, `map_forward`,
`map_backward` and `write`. The base type provides `init_from_json` and
`init_from_json_sim`, `save_checkpoint`, `load_checkpoint`,
`set_output_counter`, `get_name`, `size`, `size_global` and `norm`, and the
accessors `get_x`/`x`, `get_y`/`y` and `get_z`/`z`.

## Built-in designs {#design-builtin}

`design_factory` (`sources/design/design_factory.f90`) allocates the design
named by `type` in the case file. The built-in types are `brinkman`
(`brinkman_design_t`) and `simple` (`simple_design_t`); see
\ref design_types "Design Types" for their case-file keys. The types are in
`sources/design/design_types/`, where `design_simplefield.f90`
(`simplefield_design_t`) and `design_3dto1d.f90` (`design_3dto1d_t`) are also
found; neither is selectable through `design_factory`.

## Adding a design {#design-adding}

A design kept in user code is registered at run time, before the design is
created, with `register_design(type_name, allocator)` and an allocator that
follows the `design_allocate` interface (both in module `design`). The name
must differ from every built-in type and every type already registered.
See \ref design_types-custom "Custom designs" for a worked example.

To add a design to `neko-top` itself, extend `design_t` in
`sources/design/design_types/`, add its case-file name to the `KNOWN_TYPES`
array and a `case` branch to `design_allocator` in `design_factory.f90`, and
list the source in `sources/design/CMakeLists.txt`.
