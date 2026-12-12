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
(`design*.f*`). The notebook `scripts/notebooks/borrvall_rugby_validation.ipynb`
reads them from there and compares them with the paper.
