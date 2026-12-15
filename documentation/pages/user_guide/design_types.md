# Design Types {#design_types}

\tableofcontents

This page documents the JSON options for `optimization.design`.

## Overview {#design_types-overview}

The design section always lives under:

```json
"optimization": {
  "design": {
    "type": "..."
  }
}
```

Currently supported design types are:

- `"brinkman"`
- `"simple"`

Designs of your own can be added to this list without changing `neko-top`,
see [Custom designs](@ref design_types-custom).

## Brinkman Design {#design_types-brinkman}

`"type": "brinkman"` is the main design used with the mapping cascade and
Brinkman source-term coupling.

### JSON keys {#design_types-brinkman-keys}

| Key | Type | Required | Default | Notes |
|---|---|---|---|---|
| `type` | string | Yes | - | Must be `"brinkman"` |
| `name` | string | No | `"Brinkman Design"` | Design name |
| `domain.type` | string | No | `"full"` | `"full"` or `"point_zone"` |
| `domain.zone_name` | string | Cond. | - | Required when `domain.type = "point_zone"` |
| `dealias` | bool | No | `case.numerics.dealias` | Controls dealiasing for Brinkman source terms, see [Adjoint over-integration](@ref configuration-adjoint-dealias) |
| `verbose_design` | bool | No | `false` | Write all forward mapping stages |
| `verbose_sensitivity` | bool | No | `false` | Write all backward sensitivity stages |
| `output_precision` | string | No | `"sp"` | `"sp"` or `"dp"` for design/sensitivity field output |
| `output_format` | string | No | `"fld"` | Field-output format, e.g. `"fld"`, `"vtkhdf"`, or `"adios2"` |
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

If omitted, the design is initialized to zero.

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

\note `simple` design currently supports only single-rank execution.
\warning In the current implementation, the `box` sizing keys are read with the
fully-qualified paths `optimization.design.domain.nx/ny/nz/limits`.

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

### Declaring a mass matrix {#design_types-custom-mass}

By default a design has no mass matrix, and quantities summed over the design,
such as the [volume constraint](@ref constraint_volume), give every design
value weight 1. A design whose values are the nodal values of a field on a mesh
declares the lumped mass matrix of that mesh by overriding four procedures of
`design_t`:

- `has_mass_matrix(this)`, a logical function, to return `.true.`;
- `get_mass_matrix(this, mass)`, to fill the `vector_t` `mass`, of the size
  of the design, with one weight per design value on this rank, in the order
  of the values. Like `get_values`, it writes the device copy of `mass` on a
  device backend, and the host copy otherwise;
- `project_sensitivity_vector(this, sensitivity)` and
  `project_sensitivity_matrix(this, sensitivity)`, the two specifics of the
  generic `project_sensitivity`, to project in place a `vector_t`
  sensitivity, and a `matrix_t` with one sensitivity per row.

The sensitivities of the objectives and constraints are gradients in the inner
product weighted with the mass matrix of the design, so the partial derivative
with respect to design value \f$i\f$ is its weight \f$B_i\f$ times the
sensitivity. The optimizers pass every sensitivity through
`project_sensitivity`, whatever the type of the design, and use the result as
the partial derivatives. By default it does nothing, which is right for a
design without a mass matrix. A design with a mass matrix multiplies by it,
for the partial derivatives, or by another weight of its choice: `brinkman`
multiplies by the mean of its mass matrix, which avoids lumpy designs on
non-uniform meshes.

Override both specifics, under exactly these names and with the dummy
arguments `(this, sensitivity)`, and keep them public:

```fortran
procedure, public, pass(this) :: project_sensitivity_vector => &
     my_design_project_sensitivity_vector
procedure, public, pass(this) :: project_sensitivity_matrix => &
     my_design_project_sensitivity_matrix
```

Do not declare the generic `project_sensitivity` in the custom type: it is
inherited from `design_t` and picks up the overrides, while declaring it again
makes gfortran reject the two specifics as ambiguous. Overriding only one of
the two leaves the other doing nothing, so that, for instance, the objective
sensitivity is projected and the constraint sensitivities are not.

The volume of a design with a mass matrix is then weighted with it. A mask or
a mapping of the volume constraint acts on the nodes of the fluid mesh, so it
needs a design with a mass matrix and one value per node of the fluid mesh, in
the order of the nodes; with any other design the constraint stops with an
error when it is set up. Of the built-in designs only `brinkman` has a mass
matrix, the one of the fluid mesh.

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

A design of a named type, built-in or registered, can also be allocated
without being initialised, with `design_allocator(object, type_name)`.
