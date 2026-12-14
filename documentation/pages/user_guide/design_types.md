# Design Types {#design_types}

\tableofcontents

This page documents the JSON options for `optimization.design`.

## Overview {#design_types-overview}

The design section is required and always lives under:

```json
"optimization": {
  "design": {
    "type": "..."
  }
}
```

All design keys, including `domain`, are read relative to this object, that is
from `optimization.design`. A `domain` written elsewhere, for example directly
under `optimization`, is never read: the design then optimises on the full
domain without any message.

The only design type that can be used from the shipped optimization drivers is:

- `"brinkman"`

\warning The factory also has a `"simple"` design, described in
\ref design_types-simple below, but it cannot be selected: both shipped drivers
build the design together with the simulation, and `simple` does not implement
that path, so the set-up stops with "Design type does not support
initialization with simulation".

The keys are checked by `documentation/schemas/design.schema.json`, see
\ref validating_case_files.

Designs of your own can be added to this list without changing `neko-top`,
see [Custom designs](@ref design_types-custom).

## Brinkman Design {#design_types-brinkman}

`"type": "brinkman"` is the main design used with the mapping cascade and
Brinkman source-term coupling.

### JSON keys {#design_types-brinkman-keys}

| Key | Type | Required | Default | Notes |
|---|---|---|---|---|
| `type` | string | Yes | - | Must be `"brinkman"` |
| `name` | string | No | `"Brinkman Design"` | Design name. It identifies the design in the HDF5 design checkpoint and is compared on every load, so a resumed run stops unless it equals the stored name. At most 64 bytes when a design checkpoint is written or read |
| `domain.type` | string | No | `"full"` | `"full"` or `"point_zone"` |
| `domain.zone_name` | string | Cond. | - | Required when `domain.type = "point_zone"` |
| `dealias` | bool | No | `case.numerics.dealias` | Controls dealiasing for Brinkman source terms, see [Adjoint over-integration](@ref configuration-adjoint-dealias). `case.numerics.dealias` must exist: it is read without a fallback, even when `dealias` is given |
| `verbose_design` | bool | No | `false` | Write all forward mapping stages |
| `verbose_sensitivity` | bool | No | `false` | Write all backward sensitivity stages |
| `output_precision` | string | No | `"sp"` | `"sp"` (or `"SP"`, `"single"`) or `"dp"` (or `"DP"`, `"double"`) for design/sensitivity field output |
| `output_format` | string | No | `"fld"` | Field-output format: `"fld"`, `"nek5000"`, `"vtkhdf"`, `"hdf5"`, `"h5"`, or `"adios2"`/`"bp"` (these two need an ADIOS2-enabled Neko). Other file formats abort on the first write |
| `mapping` | array | No | empty cascade | Mapping cascade definition, see [Mapping cascade](@ref mapping_cascade) |
| `initial_distribution` | object | No | omitted | Initial design field setup (details below) |

The `verbose_*`, `output_precision`, and `output_format` options control the
intermediate forward and backward fields written by the mapping cascade.

Without `mapping` the cascade is empty: the Brinkman amplitude is the design
made continuous, by averaging the values that neighbouring elements share,
and the sensitivity is averaged the same way on its way back. For a
continuous design, such as a uniform initial distribution, this is the
identity.

### `initial_distribution` options {#design_types-brinkman-initial}

If omitted, the design is initialized to zero. The `type` is `"uniform"` or
`"point_zone"`; any other string aborts with "Invalid initial condition". The
`"field"` type described below is listed for completeness but cannot be used.

#### Uniform

```json
"initial_distribution": {
  "type": "uniform",
  "value": 0.0
}
```

| Key | Type | Required | Default |
|---|---|---|---|
| `type` | string | Yes | - |
| `value` | real | Yes | - |

#### Point zone

```json
"initial_distribution": {
  "type": "point_zone",
  "base_value": 0.0,
  "zone_name": "my_zone",
  "zone_value": 1.0
}
```

| Key | Type | Required | Default |
|---|---|---|---|
| `type` | string | Yes | - |
| `base_value` | real | Yes | - |
| `zone_name` | string | Yes | - |
| `zone_value` | real | Yes | - |

#### Field file

\warning The `"field"` type always aborts in the current code. The file name is
changed to the `.fld` suffix in a temporary, not in the name that is then
opened, so the reader still sees the `.fNNNNN` suffix and stops with an unknown
file format error (`set_optimization_ic.f90`). A file name without a `.fNNNNN`
suffix stops earlier, with "Invalid file name for the initial condition". The
case-file schema does not accept this type.

```json
"initial_distribution": {
  "type": "field",
  "file_name": "design0.f00001",
  "interpolate": false,
  "tolerance": 1.0e-6,
  "mesh_file_name": "none"
}
```

| Key | Type | Required | Default | Notes |
|---|---|---|---|---|
| `type` | string | Yes | - | Must be `"field"` |
| `file_name` | string | Yes | - | Field sample file (e.g. `design0.f00001`) |
| `interpolate` | bool | No | `false` | Enable interpolation from another mesh |
| `tolerance` | real | No | `1.0e-6` | Interpolation tolerance |
| `mesh_file_name` | string | No | `"none"` | Optional mesh/source field file for interpolation |

## Simple Design {#design_types-simple}

`"type": "simple"` is a lightweight design representation.

\warning The `simple` design cannot be used from the shipped optimization
drivers, see the warning at the top of this page; this section describes what
its initialiser reads and is kept for reference only.

\note `simple` design currently supports only single-rank execution.
\warning In the current implementation, the `box` sizing keys are read with the
fully-qualified paths `optimization.design.domain.nx/ny/nz/limits` on the
design object itself, so the keys would have to be written at
`optimization.design.optimization.design.domain.nx` and so on, not at the
`domain.*` paths of the table below. A `domain.type` other than `"box"` leaves
the sizes uninitialised.

### JSON keys {#design_types-simple-keys}

| Key | Type | Required | Default | Notes |
|---|---|---|---|---|
| `type` | string | Yes | - | Must be `"simple"` |
| `name` | string | No | `"Simple Design"` | Design name |
| `domain.type` | string | Yes | - | Currently supports `"box"` |
| `domain.nx` | integer | Yes | - | Number of cells in x-direction |
| `domain.ny` | integer | Yes | - | Number of cells in y-direction |
| `domain.nz` | integer | Yes | - | Number of cells in z-direction |
| `domain.limits` | real[6] | Yes | - | `[xmin, xmax, ymin, ymax, zmin, zmax]` |

Example:

```json
"design": {
  "type": "simple",
  "name": "Simple Design",
  "domain": {
    "type": "box",
    "nx": 16,
    "ny": 16,
    "nz": 16,
    "limits": [0.0, 1.0, 0.0, 1.0, 0.0, 1.0]
  }
}
```

## Custom designs {#design_types-custom}

A design of your own is given in the case file like a built-in one, under a
`type` name of your choosing, once its type has been registered with
`neko-top`. This follows the way Neko injects user-defined source terms and
simulation components.

### Writing the type {#design_types-custom-type}

A custom design extends `design_t` from the `design` module. It must
implement `free`, `get_values`, `update_design`, `map_forward`,
`map_backward` and `write`, and a constructor taking the `design` entry of
the case file:

- `init_from_json(this, parameters)` when the design is created without a
  simulation;
- `init_from_json_sim(this, parameters, simulation)` when it is created with
  one, as by the `topopt` and `topopt-user` drivers.

`design_factory` calls the second when it is given a simulation and the first
otherwise; a design that does not override the one called stops with an
error. The constructor reads its parameters from `parameters`, which holds the
`optimization.design` entry alone, and calls `init_base` with the name of the
design and its number of design variables on this rank.

Alongside the type, write an allocator, a subroutine with the interface
`design_allocate` that allocates its argument to the custom type:

```fortran
subroutine my_design_allocate(object)
  class(design_t), allocatable, intent(inout) :: object
  allocate(my_design_t::object)
end subroutine my_design_allocate
```

### Registering the type {#design_types-custom-register}

The allocator is registered under the type name used in the case file with
`register_design`:

```fortran
use design, only: design_allocate, register_design

procedure(design_allocate), pointer :: allocator

allocator => my_design_allocate
call register_design("my_design", allocator)
```

The design is created by `design_factory`, so the registration must come
before it. Where to put it depends on the driver:

- In a driver of your own (`DRIVER_TYPE` `"custom"`, see
  [Advanced example setups](@ref examples-advanced)), call the registration
  before `design_factory`.
- With the `"topopt-user"` driver, call it from `user_setup` in your `user`
  module. The driver calls `user_setup` before it creates the design.

The `<module>_register_types` routines that Neko's `makeneko` calls are not
called by the `neko-top` drivers.

A type name must differ from the names of the built-in types and from every
name registered before it, otherwise the registration stops with an error.
An unknown `type` in the case file stops with an error listing the built-in
and the registered types, and an allocator that leaves its argument
unallocated stops with an error naming the type.

Once registered, the type is used like a built-in one:

```json
"optimization": {
  "design": {
    "type": "my_design"
  }
}
```

The `brinkman_dissipation` objective works only with the `brinkman` design:
with a design of any other type, a registered one included, it stops the run
with "Brinkman dissipation only works with brinkman_design". The case-file
schema rejects this combination, see \ref validating_case_files.

The `volume` constraint works with a design of any type that holds one value
per node of the fluid mesh, ordered as the nodes of the fluid; see
\ref constraint_volume for the check at set-up. This holds once the
generalisation of the volume constraint to any design is merged; until then
the constraint stops the run on any design other than `brinkman`.

A design of a named type, built-in or registered, can also be allocated
without being initialised, with `design_allocator(object, type_name)`.
