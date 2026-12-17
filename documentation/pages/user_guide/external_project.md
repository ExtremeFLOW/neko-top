# Using an installed Neko-TOP {#external_project}
\tableofcontents

A case that needs code of its own, such as a custom objective or
constraint, does not have to live in the Neko-TOP source tree. Neko-TOP can be
installed, and a CMake project of the user's own then finds it with
`find_package`, like any other library. The
[Borrvall-Petersson validation](@ref borrvall-petersson-validation) example
is such a project, with a constraint of its own.

## Installing Neko-TOP {#external_project-install}

Neko-TOP is installed from its build directory, here `build`, to a prefix of
your choice:

```sh
cmake --install build --prefix <prefix>
```

This installs:

| Path under `<prefix>` | Content |
|-----------------------|---------|
| `lib/neko-top/libneko-top.a` | The library |
| `include/neko-top/` | The Fortran module files |
| `share/neko-top/drivers/` | The sources of the drivers |
| `lib/cmake/Neko-TOP/` | The package configuration, read by `find_package` |

Neko and JSON-Fortran are not installed with Neko-TOP. The package
configuration records the directories in which pkg-config found them when
Neko-TOP was built, and finds them there again, so they must stay in place.
It also records the device backend, and stops with an error if the Neko it
finds was built for another one. The other dependencies, MPI, OpenMP if Neko
was built with it, BLAS/LAPACK, HDF5 and the CUDA or HIP libraries of a device
build, are found with `find_package` as in the build of Neko-TOP:

- HDF5 is looked for where the build of Neko-TOP found it, if that still
  exists, unless `HDF5_ROOT` is set, as a CMake or an environment variable.
  Otherwise it is looked for in the default locations.
- MPI and BLAS/LAPACK are not recorded. If the build of Neko-TOP needed
  settings to find them, such as `MPI_Fortran_COMPILER` or `BLA_VENDOR`,
  give your project the same ones.

## Finding Neko-TOP {#external_project-find}

A project using Neko-TOP is a Fortran project, which finds Neko-TOP with
`find_package`:

```cmake
cmake_minimum_required(VERSION 3.21)
project(my_case LANGUAGES Fortran)

find_package(Neko-TOP REQUIRED)
```

It is configured with the install prefix in `CMAKE_PREFIX_PATH`:

```sh
cmake -S . -B build -DCMAKE_PREFIX_PATH=<prefix>
```

Use the Fortran compiler Neko-TOP was built with. Fortran module files can
only be read by the compiler that wrote them, and the package configuration
warns when the compiler or its version differs.

## Targets and drivers {#external_project-targets}

`find_package(Neko-TOP)` provides these targets:

| Target | Content |
|--------|---------|
| `Neko-TOP::neko-top` | The library, its module files and its dependencies |
| `Neko-TOP::driver_neko` | The `neko` driver |
| `Neko-TOP::driver_neko_user` | The `neko-user` driver |
| `Neko-TOP::driver_topopt` | The `topopt` driver |
| `Neko-TOP::driver_topopt_user` | The `topopt-user` driver |

The drivers are the main programs described in
[Advanced example setups](@ref examples-advanced). Each driver target is an
interface library carrying the source of its driver and linking
`Neko-TOP::neko-top`, so an executable linking it is compiled with the driver
as its main program:

```cmake
add_executable(neko user.f90)
target_link_libraries(neko PRIVATE Neko-TOP::driver_topopt_user)
```

Link a driver target only to an executable, and `PRIVATE`. Linked to a
library, the driver would be compiled into it, and passed on to everything
linking that library, so an executable could end up with two main programs.

The `neko-user` and `topopt-user` drivers use a module `user` with a
subroutine `user_setup(user)`, taking Neko's `user_t`, which the sources of
the executable provide. Through it, a case sets Neko's user functions and
registers its own types, before the drivers use them: see
[Custom objectives and constraints](@ref objectives_custom). The `topopt` and
`topopt-user` drivers create the objectives and constraints with a
simulation, so their types need the constructor taking one,
`init_json_sim`.

An executable with a driver of its own links `Neko-TOP::neko-top` instead.

The package configuration also sets `Neko-TOP_DEVICE_TYPE`, the device
backend Neko-TOP was built for, and `Neko-TOP_DRIVER_DIR`, the directory of
the installed driver sources.

## The helper neko_top_add_executable {#external_project-helper}

`find_package(Neko-TOP)` also defines a helper which creates such an
executable:

```cmake
neko_top_add_executable(<name> DRIVER <driver> [SOURCES <source>...])
```

`<driver>` is one of `neko`, `neko-user`, `topopt` and `topopt-user`. The
`neko-user` and `topopt-user` drivers need `SOURCES`, one of which provides
the module `user`. The helper writes the Fortran modules of each executable
to a directory of its own, so that one project can build several executables,
each with its own module `user`. The example uses it as follows:

```cmake
neko_top_add_executable(neko DRIVER topopt-user SOURCES user.f90)
```
