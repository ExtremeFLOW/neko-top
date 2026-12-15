# Borrvall-Petersson validation {#borrvall-petersson-validation}

This example holds the case files of the validation study against Section 4.4
("A rugby ball") of
[Borrvall & Petersson 2003](https://doi.org/10.1002/fld.426): minimum
dissipated power for a body in Stokes flow on the unit square, with a unit
upward velocity on all four walls and the fluid fraction \f$\gamma\f$ as the
volume limit. In contrast to the [rugby ball](@ref rugby-ball) example, which
is a Navier-Stokes demonstration with a PDE filter, these cases follow the
paper's set-up: Stokes flow, no filter, a RAMP interpolation that reproduces
the paper's material interpolation, and Brinkman limits of \f$2.5 \cdot
10^{-4}\f$ and \f$2.5 \cdot 10^4\f$.

| Case file        | \f$\gamma\f$ | Mesh    | Paper \f$J\f$ (Table III) |
|------------------|--------------|---------|---------------------------|
| `g0p8_N10.case`  | 0.8          | 10x10   | 31.75                     |
| `g0p9_N10.case`  | 0.9          | 10x10   | 14.07                     |
| `g0p95_N10.case` | 0.95         | 10x10   | 8.35                      |
| `g0p8_N20.case`  | 0.8          | 20x20   | 31.75                     |
| `g0p9_bisection_N10.case`  | 0.9    | 10x10   | 14.07                     |
| `g0p95_bisection_N10.case` | 0.95   | 10x10   | 8.35                      |

The cases differ only in the initial design, the volume limit (both
\f$(1-\gamma)/0.81\f$, the solid fraction of the design domain) and the mesh.
All use polynomial order 5, a fixed 100 MMA iterations, and
\f$q = 100 \to 10\f$ from iteration 51. `prepare.sh` makes the mesh; the
number of elements per direction is the `_N<elements>` of the case file name.

## With and without bisection

The first four cases run the original `dip` dual iteration of the MMA
optimiser. The two `_bisection` cases are identical to the cases of the same
\f$\gamma\f$ except for `"bisection": true` in `optimization.solver.mma`,
which switches on the bracket and bisection safeguard of that iteration
(see \ref MMA_dip_safeguard and the `bisection` entry of the MMA options in
the configuration page). Without it, the dual Newton iteration can end in a
limit cycle and return a wrong multiplier, after which the whole design moves
by the move limit in one iteration; in earlier runs this happened at
\f$\gamma = 0.9\f$ and \f$0.95\f$ and not at \f$0.8\f$. The pairs are for
comparing the two runs; the name keeps `_N10` last because `prepare.sh` takes
the mesh size from it. The notebook has a section that compares each pair.

## Running

Each case is a separate run, so name the cases you want:

```
./run.sh -p 8 borrvall-petersson_validation/g0p8_N10
```

```
./run.sh -p 8 borrvall-petersson_validation/g0p9_bisection_N10
./run.sh -p 8 borrvall-petersson_validation/g0p95_bisection_N10
```

or all six, one after the other, with
`./run.sh -p 8 borrvall-petersson_validation`. The study used eight ranks.
The wall time on eight ranks was about 80 minutes (\f$\gamma = 0.8\f$), 60 to
70 minutes (\f$\gamma = 0.9, 0.95\f$) and 6.5 hours (\f$20 \times 20\f$ mesh).
The bisection cases are expected to take about as long as their counterparts,
62 minutes (\f$\gamma = 0.9\f$) and 70 minutes (\f$\gamma = 0.95\f$).

The results of each case end up in
`results/borrvall-petersson_validation/<case name>/`, with the optimisation
history in `optimization_data.csv` and the design field of every iteration
(`design*.f*`).

## The notebook

The notebook `borrvall_rugby_validation.ipynb` of this example reads the
results and compares them with the paper and with the recorded results of the
study. By default it reads them from
`../../results/borrvall-petersson_validation/`, relative to the directory it
is run from. Jupyter runs it from its own, so that is
`results/borrvall-petersson_validation/` of the Neko-TOP source tree. Set
the environment variable `RUGBY_RESULTS_DIR` to read them from elsewhere,
for instance the runs of an installed build described below. Cases that
have not been run are skipped.

## A project of its own, with an installed Neko-TOP

This example is also a CMake project of its own, which uses an installed
Neko-TOP the way a user would set up a case outside the Neko-TOP source tree.
See [Using an installed Neko-TOP](@ref external_project) for the general
description.

| File | Content |
|------|---------|
| `CMakeLists.txt` | The project, which finds Neko-TOP with `find_package` |
| `user.f90` | The module `user`, with the volume constraint `user_volume` |
| `*.case` | The case files |
| `prepare.sh` | Generates the mesh, `box.nmsh`, with Neko's `genmeshbox` |

There is no driver: the executable uses the `topopt-user` driver installed
with Neko-TOP. That driver calls `user_setup` from the module `user` before it
creates the problem, and `user_setup` registers the constraint of `user.f90`
under the type name `user_volume`, see
[Custom objectives and constraints](@ref objectives_custom). For the cases,
which use only built-in types, the driver behaves as `topopt` does.

Install Neko-TOP to a prefix of your choice from its build directory, here
`build`:

```sh
cmake --install build --prefix $HOME/neko-top-install
```

Configure the example with the prefix in `CMAKE_PREFIX_PATH` and build it,
with the Fortran compiler Neko-TOP was built with:

```sh
cmake -S examples/borrvall-petersson_validation -B validation-build \
      -DCMAKE_PREFIX_PATH=$HOME/neko-top-install \
      -DCMAKE_Fortran_COMPILER=<the Fortran compiler of Neko-TOP>
cmake --build validation-build
```

Run a case in a directory of its own, with the case file and the mesh, which
`prepare.sh` generates with `genmeshbox` from Neko's `bin` directory, found
on `PATH` or under `NEKO_DIR`:

```sh
mkdir g0p8_N10
cp examples/borrvall-petersson_validation/g0p8_N10.case g0p8_N10
cd g0p8_N10
bash ../examples/borrvall-petersson_validation/prepare.sh
mpirun -n 8 ../validation-build/neko g0p8_N10.case
```

In the source tree, the same executable is built with the examples, and
`./run.sh` uses it.

### The user volume constraint

`user_volume` requires the design to fill at least the fraction `limit` of
the point zone `mask_name`, which it requires:

\f[
V_\text{min} - \frac{1}{|\Omega_O|}\int_{\Omega_O} \rho d\Omega \le 0,
\f]

the minimum volume constraint of the built-in `volume` type, without its
`is_max` and `mapping` options. The cases use the built-in `volume`
constraint; to use the user one, change the `type` of the constraint of a
case from `volume` to `user_volume`, which does not read the `is_max: false`
of the cases. The test `installed_example` shows that the run with
`user_volume` writes the same files, byte for byte, as the one with `volume`,
and the same values in `optimization_data.csv`, where the constraint is
logged as `User volume` in place of `Volume constraint` and without the extra
`Volume constraint.volume` column. It does so on `g0p8_N10` shortened to two
iterations, with the solves stopped at \f$t = 0.01\f$ and a volume limit of
0.246, and with the example built against an installed Neko-TOP; the full
cases have not been compared.
