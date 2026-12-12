# The rugby ball with an installed Neko-TOP {#installed-rugby-ball}

This example is the [rugby ball](@ref rugby-ball), set up as a project of its
own that uses an installed Neko-TOP, the way a user would set up a case
outside the Neko-TOP source tree. It adds a constraint written by the user.
See [Using an installed Neko-TOP](@ref external_project) for the general
description.

| File | Content |
|------|---------|
| `CMakeLists.txt` | The project, which finds Neko-TOP with `find_package` |
| `user.f90` | The module `user`, with the volume constraint `user_volume` |
| `rugby_ball.case` | The case file |
| `prepare.sh` | Generates the mesh, `box.nmsh`, with Neko's `genmeshbox` |

There is no driver: the executable uses the `topopt-user` driver installed
with Neko-TOP. That driver calls `user_setup` from the module `user` before it
creates the problem, and `user_setup` registers the constraint of `user.f90`
under the type name `user_volume`, see
[Custom objectives and constraints](@ref objectives_custom).

The constraint requires the design to fill at least the fraction `limit` of
the point zone `mask_name`, which it requires:

\f[
V_\text{min} - \frac{1}{|\Omega_O|}\int_{\Omega_O} \rho d\Omega \le 0,
\f]

the minimum volume constraint of the built-in `volume` type, without its
other options. The case file is that of `examples/rugby_ball`, with the
constraint of type `user_volume` in place of the built-in `volume` one; the
two must be kept in step, as must the two `prepare.sh`.

## Building and running

Install Neko-TOP to a prefix of your choice from its build directory, here
`build`, which `setup.sh` or a plain CMake configuration creates:

```sh
cmake --install build --prefix $HOME/neko-top-install
```

Configure the example with the prefix in `CMAKE_PREFIX_PATH` and build it:

```sh
cmake -S examples/installed_rugby_ball -B rugby-build \
      -DCMAKE_PREFIX_PATH=$HOME/neko-top-install
cmake --build rugby-build
```

Use the Fortran compiler Neko-TOP was built with: Fortran module files can
only be read by the compiler that wrote them.

Run it in a directory of its own, with the case file and the mesh, which
`prepare.sh` generates with `genmeshbox` from Neko's `bin` directory, found
on `PATH` or under `NEKO_DIR`:

```sh
mkdir rugby-run
cp examples/installed_rugby_ball/rugby_ball.case rugby-run
cd rugby-run
bash ../examples/installed_rugby_ball/prepare.sh
mpirun -n 2 ../rugby-build/neko rugby_ball.case
```

From the source tree, `./run.sh installed_rugby_ball` also runs it, with the
same executable built in-tree.

## The same result as the rugby ball

The run writes the same files as that of `examples/rugby_ball`, identical
byte for byte, and the same values in `optimization_data.csv`, where the
constraint is logged as `User volume` in place of `Volume constraint` and
without the extra `Volume constraint.volume` column. The test
`installed_example` checks this.
