# Finite difference Sensitivity Test {#fd_sensitivity_test}

This test verifies the sensitivity analysis of a design variable using finite
difference methods. It compares the computed (adjoint) sensitivity of one
functional with one-sided finite differences of that functional along four
directions of the design, and asserts that the errors are within a tolerance
the case sets.

The test is tagged as a `unit` test, which means it is mandatory for the
build to pass our CI/CD pipeline.

## The directions {#fd_sensitivity_test_directions}

The check perturbs the design `x` along a direction `d` and compares the
difference quotient `q(h) = (F(x + h d) - F0) / h` with the pairing
`D = sum_j s_j d_j` of the sensitivity `s` with that direction. Four
directions are built (`tests/shared/fd_directions.f90`), each of the form
`d = sigma * omega / max(omega)`: `omega` is non-negative, and `sigma` is `+1`
where the design, averaged over the copies of a node, is at most 0.5 and `-1`
elsewhere. A step of at most 0.5 along `d` therefore keeps the design in
`[0, 1]`.

| id | name       | `omega`                                                  |
| -- | ---------- | -------------------------------------------------------- |
| 1  | `void`     | a smooth weight, where `sigma = +1`, zero elsewhere      |
| 2  | `solid`    | the same weight, where `sigma = -1`, zero elsewhere      |
| 3  | `gradient` | the dominant half of `sigma G`, `G` the assembled `s`    |
| 4  | `local`    | one on every copy of one design node, zero elsewhere     |

- `void` and `solid` do not use the sensitivity. They move one side of the
  whole design by a smooth, positive weight, so an error that is orthogonal
  to the sensitivity, such as a wrong weighting of shared nodes, shows in
  them where it would not in `gradient` or `local`. Their weight is
  `w = (4 + cos 2 pi (xi - 0.15) + cos 2 pi (eta - 0.35)
  + cos 2 pi (zeta - 0.60)) / 7`, with `xi`, `eta`, `zeta` the coordinates
  normalised to the bounding box of the design. They are not masked: where
  a case masks the design, the `void` direction also moves nodes outside the
  mask, so a sensitivity that is wrongly non-zero there is seen by `void`
  alone (the `exterior` injection below is built to test that).
- `gradient` is the part of `sigma G` of one sign, the sign `c_g` chosen so
  that the sum of `a^2 / copies` over the terms of that sign is the larger of
  the two, so every term of its pairing has the same sign. It carries the
  largest coherent signal, and sees a wrong scale or sign of the whole
  sensitivity.
- `local` is the one node the historical single-point check probed: the copy
  with the largest `|s_j|` (first index on a rank; between ranks whose
  local maxima agree to within `abscmp` of the global one, the highest
  rank), and every copy of the node it belongs to, so that the direction is
  single-valued. The run prints the node's global index, rank, local index,
  coordinates, design value and sensitivity. Its rows carry the signed
  step, difference quotient and error that the historical check gave, so
  `local` is the former check.

A direction with an empty support (no void part, say) is an error that
names the direction; list the directions the case can run in
`optimization.fd_test_directions` (below). A direction that would leave
`[0, 1]` at a step of 0.5 is an error too.

### Pairing, normaliser, kappa and K_dir {#fd_sensitivity_test_pairing}

Before the first perturbed solve the run prints, for each direction:

```
 FD direction void     D = ...  S = ...
 FD direction void     N = ...  kappa = ...  K_dir = ...
 FD direction void     active nodes = ...  disagreeing design copies at ...
```

- `D = sum_j s_j d_j` over every local copy on every rank. `d` is
  single-valued and `s` holds one partial derivative per copy, so this is
  the assembled gradient paired with `d`.
- `S = sum_j |s_j| |d_j|`, and `kappa = |D| / S`: 1 when every term of the
  pairing has one sign, smaller the more the terms cancel.
- `N`, the normaliser of the error, which is the `scale` column of the CSV
  file: `S` for `gradient`; the larger of `S` and the largest `|s_j|` for
  `void` and `solid`, so that a pairing that cancels needs no guard; and for
  `local` the historical `max(|D|, NEKO_EPS)`. For `local` `S` and `|D|` agree
  when the copies of the node have sensitivities of one sign, and `S` would
  otherwise shrink the error, which is why `local` keeps `|D|`.
- `K_dir` is printed as `|F0| / N`.
- The number of nodes the direction moves, and the number of nodes whose
  design copies disagree.

The inner product is the plain Euclidean one on the nodal design
coefficients, for the pairing and the direction alike. See "Why B is not applied
twice" below.

The error of a step is `(q(h) - D) / N`. Every direction carries a reporting
sign, the sign of `sum_j d_j` (+1 when that is zero); a step `h > 0` along `d`
is reported as the signed step `t h` along `t d`, and `D` as `t D`. For `local`
this is the sign of the node's `sigma`, which is the sign the historical check
gave its step.

### Steps {#fd_sensitivity_test_steps}

There are two ladders of steps, positive magnitudes of at most 0.5 (the
direction carries the sign), sorted into descending order:

- `optimization.fd_test_perturbations`, the ladder of `local`. Default
  `[1e-1, 1e-2, 1e-3, 1e-4]`, the historical sweep. With the strict criterion
  on, the default is nine points, geometric with ratio `sqrt(10)`, from 1e-1 to
  1e-5.
- `optimization.fd_test_global_perturbations`, the ladder of `void`, `solid` and
  `gradient`. Default `[1e-2, 1e-3, 1e-4]`: a step along `void` or `solid`
  moves the whole of one side of the design, so the ladder starts a decade
  below that of `local`.

Both can be overridden from the environment, which takes precedence over the
case file, with a comma- or space-separated list:
`NEKO_TOP_FD_PERTURBATIONS="1e-1,5e-2,1e-2"` and
`NEKO_TOP_FD_GLOBAL_PERTURBATIONS`. A ladder that the check cannot use is
refused before the first solve: fewer than two steps, a step that is not
positive or is above 0.5, two neighbouring steps closer than a ratio of 1.3
(too close to extrapolate between), and, with the strict criterion, a ladder
shorter than four steps.

## What is asserted {#fd_sensitivity_test_assertions}

Every row and verdict is written before any assertion is raised. The check
stops with an error, rather than passing, when it cannot tell a correct
sensitivity from a missing one:

- when the computed sensitivity is identically zero
  (`fd_require_sensitivity`);
- when, along any direction, the functional does not change, beyond
  round-off, under the largest step, so that the perturbation never reached
  it (`fd_require_response`);
- when the functional is not finite after a step.

In each case every finite difference is zero, and compared with a sensitivity
that is zero too, or nearly so, that gives an error of zero or nearly so: the
test would pass without having tested anything. There is no opt-out. These
guards are made in `tests/shared/sensitivity.f90`, so the regression suite
makes them too.

For each direction, the error is written for every step together with its
two-point and three-point Richardson extrapolations to zero step (the
two-point value removes the term of the error that is linear in the step,
the three-point value the quadratic one as well). Then:

- **Without `fd_test_strict`.** The two-point extrapolated error and, when
  the ladder has at least three steps, the three-point one, both at the
  smallest step, must be within the tolerance, in absolute value. The
  extrapolation removes the truncation of the one-sided difference, so what
  is asserted is the bias of the gradient rather than the step it was
  measured at.
  - For `void`, `solid` and `gradient` the tolerance is
    `optimization.fd_test_tolerance`.
  - For `local` it is `optimization.fd_test_local_tolerance` when the case
    sets it, otherwise `fd_test_tolerance`. As well as the extrapolated
    errors, `local` asserts the **first-order** error at its smallest step
    against the same bound. That is the former single-point check, kept
    until the bounds are re-derived for the extrapolated errors.
- **With `fd_test_strict`.** The strict criterion (below) judges the
  first-order sweep of each direction, each against its own tolerance (the
  same two as above).

A failing direction prints `FD check FAILED on direction <name>` with the
reason, and the run ends with an error once every direction has been judged.

`fd_test_tolerance` is required in every unit case (the unit driver stops
with `optimization.fd_test_tolerance is missing` otherwise); the regression
driver defaults it to 1e-3. It must be positive, as must
`fd_test_local_tolerance` when it is given.

## Test Overview

The test is done through a few common files:

- `prepare.sh`: Script designed to construct a mesh for us to work on.
- `sensitivity.f90`: The shared finite-difference sensitivity checker module
  (the settings, the sweeps, the CSV files and the assertions), with
  `fd_directions.f90` (the directions and their pairings) and
  `fd_criterion.f90` (the strict criterion and the extrapolations). These
  files in `tests/shared/` are also used by `tests/regression/sensitivity/`;
  they are the single source of truth for both, see that directory's
  `CMakeLists.txt`.
- `problem_tester.f90`: The generic driver. It checks whichever functionals
  the case names under `fd_test_targets` — the weighted objective total,
  individual constraints, or any mixture — and falls back to the historical
  single target when the case names none. It does not need to change when a
  new case is added.
- `*.case`: One Neko case file per test, each exercising a single
  objective/constraint type. `volume.case` and `volume_filtered.case` run
  the strict criterion (`"fd_test_strict": true`), so their
  `fd_test_tolerance` means "the largest acceptable extrapolated eps->0
  bias", not "the error at the smallest perturbation" — the two
  are different quantities and a value derived for one must never be
  carried over to the other. Their tolerances are derived from the measured
  bias, see "Tolerances of the strict unit cases" below.
  `viscous_dissipation.case` and `brinkman_dissipation.case` use the
  assertion without the strict criterion. In a case without the strict
  criterion, `fd_test_tolerance` under `optimization` (required, JSON) bounds
  the errors above. Linear/state-independent functionals (e.g. the volume
  constraint) can use a tight round-off tolerance; PDE-coupled objectives
  need a looser one matched to the bias their discretisation and unconverged
  steady state leave, and to their noise floor. Determine it empirically per
  case, not by guessing, from the FD check's error column `e`,
  `(q - D) / N` at the `local` node (for `local`, `N = |D|`, so this is
  `(FD - adjoint) / |adjoint|`):

  1. The model is `e = C + A m^p` with `m = |eps|` (the perturbation
     magnitude; the harness may use negative perturbations). For two
     points `a` (larger `m`) and `b`, Richardson extrapolation gives
     `A = (e_a - e_b) / (m_a^p - m_b^p)` and `C = e_b - A m_b^p`.
  2. Order the sweep by decreasing `m` and set `d_k = e_k - e_(k+1)`; the
     order of the ratio `d_k / d_(k+1)` is the `p` solving
     `d_k / d_(k+1) = (m_k^p - m_(k+1)^p) / (m_(k+1)^p - m_(k+2)^p)`
     (the sweeps are not geometric; ratio `k` uses points `k`, `k+1`
     and `k+2`). Take the longest (the first, if tied) run of at
     least two consecutive ratios whose order lies within 0.1 of 1;
     `p` is the median order over the run (for an even count, the
     mean of the two middle values). A run's points are every point
     used by one of its ratios; `C` and `A` come from the two
     smallest of them, i.e. the last two points used by the run's
     last ratio. Omit the Richardson term if there is no run.
  3. Set `tol = max(2|e(m_min)|, 2(|C| + |A| m_min^p), tol_min)`,
     rounded up to one significant figure, where `m_min` is the
     smallest perturbation magnitude probed. `tol_min` is the
     reachable-tolerance floor: `tol_min = sqrt(40 N |A1|)`, where `A1`
     is the `m` coefficient of a least-squares fit
     `e = c0 + A1 m + B m^2` over the four smallest points, and `N` is
     the median of `|e - fit| m` over the six smallest points (every
     point, if the sweep has fewer), `fit` being the same model
     refitted to those points.
  4. Read these from the `local` rows (direction 4) of the last run in
     `FD_check_<case>.csv`, which is appended to, not truncated: delete it
     before a run whose output you intend to read. The regression suite
     (`tests/regression/sensitivity`) applies the same rule to its own
     `FD_check_<case>.csv` or its committed
     `reference_data/ref_FD_check_<case>.csv`. The rule was derived for
     the first-order error of `local`; the same tolerance also bounds the
     extrapolated errors of `local`.

  Re-derive the tolerance whenever the case's mesh resolution, rank
  count, Neko version, linear-solver tolerance, steady-state tolerance,
  polynomial order or perturbation sweep changes.
- `CMakeLists.txt`: Defines the build process and, via the `test_list`
  variable, registers one CTest per case file. Each runs on one rank.

## Configuring the check {#fd_sensitivity_test_configuring}

All keys are under `optimization` in the case file and optional unless said
otherwise.

- `fd_test_tolerance`: required in a unit case. The bound of the errors, see
  above.
- `fd_test_local_tolerance`: the bound of `local`, if it is to differ from
  `fd_test_tolerance`.
- `fd_test_perturbations`: the steps of `local`, an array of positive numbers.
- `fd_test_global_perturbations`: the steps of `void`, `solid` and
  `gradient`.
- `fd_test_directions`: which directions run, an array of names.
- `fd_test_targets`: what is checked, see "Choosing what to check".
- `fd_test_strict` and its three calibration keys: see "The strict
  criterion".
- `fd_test_continuation_iteration`: unit driver only, advances the
  continuation scheduler to this iteration before differentiating.

`fd_test_directions` takes any non-empty subset of `void`, `solid`,
`gradient` and `local`, each at most once, in any order (the directions
always run in the order of the table above). The default is all four. A
case lists a subset when a direction has no support in it, or when
the solves of all four are too expensive: the regression cases
`passive_scalar` and `scalar_mixing` list `["gradient", "local"]` for that
reason, see "Cost" below.

The environment overrides, which take precedence over the case file, are
`NEKO_TOP_FD_PERTURBATIONS` and `NEKO_TOP_FD_GLOBAL_PERTURBATIONS` (above),
and the test-only `NEKO_TOP_FD_INJECT` (below). The keys `fd_test_mode` and
`fd_test_central_difference`, and the variables `NEKO_TOP_FD_MODE`,
`NEKO_TOP_FD_PROBE_INDEX` and `NEKO_TOP_FD_CENTRAL`, belonged to the
single-point check this check replaced. They are refused with an error saying
so, rather than ignored, because ignoring one would run a different check
from the one asked for.

### Cost {#fd_sensitivity_test_cost}

Per target the run takes the forward and adjoint solves at the baseline
design, one forward solve per step of each direction, and one zero-step solve
that restores the baseline. With the default ladders and all four directions
that is 3 + 4 + 3 x 3 = 16 solves; with `gradient` and `local` only,
3 + 4 + 3 = 10.

The restore solve doubles as a reproducibility check: the run prints the
re-evaluated functional minus the stored baseline, and nothing is asserted on
it.

## Choosing what to check (`fd_test_targets`)

By default a case checks exactly one functional, chosen the way this harness
has always chosen it: the **weighted objective total** if the case declares
no constraints, and **constraint 1** otherwise. Every case file that does not
mention `fd_test_targets` behaves exactly as it did before the key existed.

A case that wants more lists its targets explicitly, under `optimization`:

```json
"fd_test_targets": [
    { "kind": "objective" },
    { "kind": "constraint", "index": 1 },
    { "kind": "constraint", "name": "volume_loose" }
]
```

A constraint is selected by `index` (1-based, in case-file order) or by
`name` (the constraint's own `name` key), exactly one of the two.

`kind: "objective"` is always the **weighted total of every objective**, and
takes neither `index` nor `name`; supplying one is an error rather than a
narrower check. The reason is structural rather than a missing feature.
`problem_read_objectives` injects an `augmented_lagrangian_objective_t` into
every case, and that single object carries all of the PDE-mediated
`d/dchi` — it computes `-(u.u_adj + v.v_adj + w.w_adj)` from **one** adjoint
solve, forced by the sum of **every** objective's forcing. The individual
objectives (`viscous_dissipation`, `scalar_mixing`) have empty
`update_sensitivity` bodies and contribute only that forcing. Objective
*values* therefore decompose per objective; objective *gradients* do not,
and there is no "objective i's share of `u_adj`" to assert against.

### CSV names with several targets

A run with a single target keeps writing `FD_check_<case>.csv` and
`FD_verdict_<case>.csv` under exactly those names — the `reference_data/`
comparison matches by name, so this must not change. Only a multi-target run
suffixes them, which it must, or several sweeps would interleave into one
file:

```
FD_check_<case>__objective.csv
FD_check_<case>__constraint_1.csv
```

Both files are **appended** to, not truncated, so delete them before a run
whose output you intend to compare.


## The strict criterion (`fd_test_strict`)

The assertion of the first-order error at the smallest perturbation, which
is what the single-point check made, is a **false green whenever the signed
error crosses zero inside the sweep**. The
`unsteady_brinkman_dissipation` sweep is the worked example: its four
measured rows read `2.3e-6` at the smallest perturbation, while the bias of
that gradient is `1.46e-5` — the sweep happened to sample near the
crossing. The error at one point of a sweep is not the bias.

`"fd_test_strict": true` under `optimization` replaces the assertions
of "What is asserted" (the extrapolated errors are still written to the CSV
file, but not asserted) by a verdict on the first-order sweep of each
direction, which separates the bias from truncation first. It is **off by
default**. A degenerate `local` pairing (`|D|` at most `1e-10` of the largest
`|s_j|`, or `NEKO_EPS`) is the exception: its first-order error is asserted
against the tolerance whatever the criterion says, because an absolute bound
would otherwise let an all-zero analytic sensitivity pass whenever the
functional's response is below the tolerance. Two certificates are computed,
and the sweep passes if either certifies that `|C| <= fd_test_tolerance`:

- **BOUNDED** — a window of at least three consecutive points whose signed
  errors span at most `fd_test_plateau_fraction * tolerance`. Truncation is
  negligible across such a window, so it *bounds* the bias by
  `|mean| + 2*spread`. This is what certifies `volume` and
  `volume_filtered`: both are exactly linear in the design variable, have no
  truncation branch, and find no order run at any order tolerance up to 2.0.
- **FIT** — the differences `d_k = e_k - e_{k+1}` cancel the bias exactly, so
  the truncation order can be measured without knowing it. Over the longest
  single-signed run of the expected order the bias is *estimated* by
  Richardson extrapolation and cross-checked against a three-term fit (a
  disagreement warns, it does not fail).

The criterion's refusals of a sweep it cannot read are tested by the
`fd_criterion_reject_*` group (`tests/unit/fd_criterion/`), which runs the
criterion on a bad sweep in each of four scenarios, `duplicate_magnitude`,
`nan`, `mixed_sign` and `order_tolerance`, and passes only if the run fails
(`WILL_FAIL`).

Anything else is `INCONCLUSIVE`, which is a **loud failure saying the sweep is
inadequate** — deliberately a different statement from the gradient being
wrong, because conflating the two is how a bad sweep gets read as a bad
adjoint. The same applies to `TOLERANCE_UNREACHABLE`: the harness measures
the smallest tolerance the functional's own reproducibility permits,
`sqrt(40*N*|A|)`, and a tolerance below it cannot be decided by any sweep of
any depth. Measured: `unsteady_brinkman_dissipation` 9.9e-6,
`brinkman_dissipation` 1.1e-4, `viscous_dissipation` 1.4e-4, `volume`
4.2e-9, `volume_filtered` 1.8e-7 (measured with the single-point check, that
is, on `local`) — a tolerance of 1e-5 is unreachable for any case with a real
truncation slope, which is why every case here sets its own and the unit
driver has no default. Measured on the two dissipation cases: 1e-5 gives
`status = TOLERANCE_UNREACHABLE` and exit 1, saying explicitly that this is
not evidence of a wrong gradient.

### Tolerances of the strict unit cases

Each tolerance below was derived from the case's own measured bias, on the
`local` direction, not carried over from the pre-strict assertion. The global
directions of the two cases are judged against the same `fd_test_tolerance`. The
margin is deliberately small: the bias is resolved to only ~10-20%, so a verdict
within +-20% of the tolerance is a coin flip, and a tolerance far looser than
the bias is the failure mode this whole criterion exists to remove.

| case | branch | `C_hat` | `tol_min` | tol. | margin |
| --- | --- | --- | --- | --- | --- |
| `volume` | BOUNDED | +1.627e-10 | 4.192e-9 | 1.0e-8 | 2.4x `tol_min` |
| `volume_filtered` | BOUNDED | +8.732e-9 | 1.848e-7 | 5.0e-7 | 2.7x `tol_min` |

`C_hat` is a *bound* on the BOUNDED branch and an *estimate* on the FIT one
— see `C_hat_kind` in the verdict CSV, which carries the full-precision
numbers these are rounded from.

Both cases are on the BOUNDED branch. They are exactly linear in the design
variable, so their bias bound sits two orders of magnitude *below*
`tol_min`. A 2x margin over the bound would therefore be an unreachable
tolerance, and the binding constraint is `tol_min` instead. The margin over
`tol_min` is not slack either: `tol_min` is itself a measured
`sqrt(40*N*|A|)` estimate, and the BOUNDED branch additionally needs the
plateau spread to fit inside `fd_test_plateau_fraction * tolerance`.

`viscous_dissipation` and `brinkman_dissipation` do not use the strict
criterion. Strict tolerances of 5.0e-3 and 4.5e-3 were once derived for
them, from `end_time = 0.1` runs on the adjoint from before its curl-curl
term was made the exact transpose. Those values accept gradient biases the
historical assertion rejects, so the two cases keep the historical
assertion, with the tolerances and derivations given in their case files.

Whether the sweep brackets the round-off upturn is **reported and never gated
on**. Requiring an upturn rejects the `unsteady_brinkman_dissipation` sweep
itself and lifts the false-red rate from 0.012 to 0.73, with no value of the
bracketing factor recovering it. Sign crossings are counted for the same
reason and never used to exclude points.

Three further optional keys, all under `optimization`:

- `fd_test_order`: the truncation order to expect. Defaults to `1.0`, the
  order of the one-sided difference.
- `fd_test_order_tolerance`: half-width of the accepted band around that
  order. Defaults to `0.10`. Tightening it from 0.25 to 0.10 trims the
  largest-perturbation points, where the functional is strongly nonlinear,
  out of the fit window — measured false-red 0.0023 against 0.0123. It must
  be smaller than `fd_test_order`: a band as wide as the order accepts a
  measured order of zero, which is no truncation branch at all.
- `fd_test_plateau_fraction`: how flat, as a fraction of the tolerance, a
  window must be to bound the bias. Defaults to `0.25`.

With the criterion on, the `local` sweep defaults to nine geometric points
from 1e-1 to 1e-5 (ratio `sqrt(10)`) instead of the historical four. An
explicit `fd_test_perturbations` still wins. The order estimate is a
statement about successive *ratios*, so a geometric sweep is what it is
calibrated on; a non-geometric one (the unit tier's `[5e-1, 1e-1, 5e-2, ...]`
alternates 5, 2, 5, 2) is still handled correctly, because the order is
recovered by bisection on `R(p) = (m0^p - m1^p)/(m1^p - m2^p)` rather than
read off a single ratio. The default of the *global* ladder stays at three
steps, which is shorter than the criterion needs: a strict case lists
`fd_test_global_perturbations` itself, at least four steps, or it is refused
before the first solve.

Both strict cases here therefore list the historical eight-point sweep
explicitly, in both ladders, rather than inheriting the nine-point default.
It certifies every one of them as it stands. Change a sweep only if its case
actually fails to certify.

Each strict run appends one row per direction to
**`FD_verdict_<case>.csv`**: `direction, p_hat, C_hat, branch, status,
bracketed, min_abs_error, min_perturbation, n_truncation_points,
n_sign_crossings, C_hat_kind, tol_min`, with the direction identifier of the
table above in the first column. `C_hat_kind`
distinguishes a FIT *estimate* from a BOUNDED *bound* — they are different
claims and must not be read as the same number. `FD_check_<case>.csv` is
written whether or not the criterion is on, with the same columns.

The criterion refuses a sweep it cannot read rather than analysing it
anyway: one carrying a NaN, one mixing step signs, or one **repeating a
perturbation magnitude**. A repeat is one measurement recorded twice, and
because a plateau is priced by the *spread* of its errors, duplicates would
lengthen a window at zero spread and certify a bound from a single point.

## Why B is not applied twice {#fd_sensitivity_test_ip}

**The design-space inner product used is the plain Euclidean one on the
assembled nodal design coefficients, for the pairing and the
direction.** This is the crux of the test: an inconsistency here silently
invalidates it.

The reasoning: both drivers call
`design%convert_to_directional_derivative(sensitivities)` before handing the
field to this harness, and that routine post-multiplies the adjoint's L2 Riesz
representative by the mass matrix (`col2(vec, coef%B)`, see
`sources/design/design_types/design_brinkman.f90`, added in commit `f870a46`
"Directional derivative vs gradient (#383)"). So what arrives here is already
`s = B g_L2`: the vector of partial derivatives with respect to the *nodal
coefficients*, not a function on the domain. Those coefficients are exactly
what the finite difference perturbs, so

    <s, d>_2 = d^T B g_L2 = ∫ g_L2 d dΩ

— the Euclidean pairing on coefficients **is** the B-weighted L2 pairing of
the underlying functions, expressed in the variables being perturbed. Applying
B a second time would count the mass matrix twice and is precisely the
inconsistency to avoid. (Note `project_sensitivity`, the *other* scaling added
in `f870a46`, multiplies by the scalar average mass `avg_B` and exists only to
stop MMA producing lumpy designs on non-uniform meshes; it is a deliberate
change of inner product for the optimiser and is not part of this test.)

Two further details make it exact rather than approximately right:

- every direction is built from assembled, single-valued fields
  (`fd_assemble`, a gather-scatter sum over the copies of each node). A
  multi-valued direction would not be a perturbation of any real design
  variable;
- the pairing sums the *unassembled* per-copy sensitivities against that
  single-valued direction. Since
  `Σ_j s_j d_j = Σ_I d_I Σ_{j ∈ copies(I)} s_j`,
  this is the assembled Euclidean inner product without ever dividing by a
  multiplicity. For `local` it reduces to the assembled derivative at the
  one node, which is what the single-point check compared against.

A direction is scaled to a largest entry of 1, which is free: any non-zero
multiple would do. What is load-bearing is that `D` uses exactly the `d` that
is added to the design, which it does by construction: `d` is built once and
used for both.

## The CSV files {#fd_sensitivity_test_csv}

A run writes `FD_check_<case>.csv` in its working directory (the names with
several targets are under "Choosing what to check"). The file has one header
line and then one block of rows per direction, in the order `void`, `solid`,
`gradient`, `local`, one row per step, the steps descending in magnitude. The
file is **appended** to by a second run, with no second header, so delete it
before a run whose output you intend to read or compare. The ten columns are:

| column | content |
| --- | --- |
| `direction` | identifier: 1 `void`, 2 `solid`, 3 `gradient`, 4 `local` |
| `perturbation` | the signed step `t h` (see the reporting sign above) |
| `F0` | the functional at the baseline design |
| `F` | the functional at the perturbed design |
| `pairing` | `t D`, the sensitivity paired with the direction |
| `scale` | the normaliser `N` of the direction |
| `dFdx` | the difference quotient `(F - F0) / (t h)` |
| `error` | `(dFdx - pairing) / scale`, the first-order error |
| `error_extrapolated` | the two-point extrapolation of `error` to zero step |
| `error_extrapolated3` | the three-point extrapolation |

The extrapolations of a row use that row's step and the one or two larger
steps before it in the block: the first row of a block repeats its `error`
in both columns, and the second row repeats its two-point value in the
three-point column. The values asserted are those of the last row of each
block.

Each row is also printed to the log as `FD row:`, and each direction's
verdict as `FD verdict:` (extrapolated, three-point and first-order errors
and the tolerance) without the strict criterion, or by the `FD strict:`
lines with it.

## Injecting an error {#fd_sensitivity_test_injection}

A check that has only ever passed has not been shown to detect anything. The
test-only variable `NEKO_TOP_FD_INJECT` adds a known error to the sensitivity
after the directions have been built, so that the directions are those of the
true sensitivity and the error is seen only through the pairings. Each value
sizes the error to three times the bound of the direction it is aimed at:

- `scale`: the sensitivity times 3 `tol`, seen by every direction whose
  pairing has one sign;
- `local`: the same on the copies of the `local` node alone, with the bound
  of `local`;
- `orthogonal`: an error along `void`, applied only where the assembled
  sensitivity is non-zero (inside the design domain), with its components
  along `gradient` and `local` removed, so that those two pairings do not
  change and `void` has to catch it. Outside the domain the error would be
  an `exterior` one;
- `exterior`: an error along `void` where the assembled sensitivity is
  exactly zero, as outside a design mask. No other direction moves those
  nodes.

Any other value is an error. A value needs the directions it is aimed at to
be among those the case runs. The run prints a banner that says the error
was injected and that the run must fail, and the change of each pairing
relative to its normaliser. The registered tests (in `CMakeLists.txt`, on
`unsteady_brinkman_dissipation_masked` and, for the strict criterion,
`volume`) pass only if the run fails on the direction the error is aimed at:

- `unsteady_brinkman_dissipation_masked_inject_scale_rejected`: must fail on
  `gradient` and on `local`;
- `unsteady_brinkman_dissipation_masked_inject_local_rejected`: must fail on
  `local`;
- `unsteady_brinkman_dissipation_masked_inject_orthogonal_rejected`: must
  fail on `void`, and also fails (`FAIL_REGULAR_EXPRESSION`) if `gradient` or
  `local` goes red, since that would mean the components were not removed;
- `unsteady_brinkman_dissipation_masked_inject_exterior_rejected`: must fail
  on `void`;
- `volume_inject_exterior_rejected`: the strict case; must fail on `void`,
  and also fails if `solid`, `gradient` or `local` does;
- `fd_unknown_injection_rejected`: an injection value the hook does not
  know is refused.

What each of these must and must not see is stated in the comment above it in
`CMakeLists.txt`, which is the place to look when a direction's role in them
changes.

The same file registers these tests for the settings the check refuses, each
before the first perturbed solve, each passing only if the run stops with the
named message:

- `fd_removed_key_rejected`: the key `fd_test_central_difference`;
- `fd_removed_environment_rejected`: `NEKO_TOP_FD_PROBE_INDEX`;
- `fd_missing_tolerance_rejected`: no `fd_test_tolerance`;
- `fd_step_above_half_rejected`: a step above 0.5;
- `fd_step_not_positive_rejected`: a step of zero;
- `fd_step_ratio_rejected`: two steps closer than a ratio of 1.3;
- `fd_unknown_direction_rejected`, `fd_repeated_direction_rejected` and
  `fd_no_direction_rejected`: a direction list with an unknown name, a name
  twice, or no name;
- `fd_strict_ladder_too_short_rejected`: a strict case (`volume`) with a
  three-step global ladder;
- `fd_empty_support_rejected`: a design with no part above 0.5, which gives
  `solid` nothing to move.

## Components covered {#fd_sensitivity_test_components}

Currently, we have added tests for the following components. The errors
quoted at "the smallest perturbation" below are first-order errors of the
single-point check, which the rows of `local` reproduce; the same numbers
are read from the `local` block of the CSV file.

- `volume_constraint_t` (`volume.case`, `volume_filtered.case`)
- `viscous_dissipation_objective_t` (`viscous_dissipation.case`) — isolates
  the always-on `augmented_lagrangian_objective_t` state-coupling term, since
  this objective's own `update_sensitivity` is empty.
- `brinkman_dissipation_objective_t` (`brinkman_dissipation.case`) — isolates
  the direct-partial-derivative sensitivity path.
- `viscous_dissipation_objective_t` and `brinkman_dissipation_objective_t`
  after a weight continuation step (`viscous_dissipation_continuation.case`,
  `brinkman_dissipation_continuation.case`) — the same cases with the weight
  given as `[10.0, 1.0]` (viscous) and `[1.0, 10.0]` (Brinkman). The
  optional key `optimization.fd_test_continuation_iteration` makes the driver
  advance the continuation scheduler to that iteration before
  differentiating. The adjoint forcing must follow the weight: with it frozen
  at the first value the error at the smallest perturbation was `-8.99e-1`
  (viscous) and `-2.47e-2` (Brinkman). Following it, the viscous case
  reproduces the plain case exactly, and the Brinkman case, at ten times the
  weight, has the plain case's error of `4.26e-3`. The Brinkman case ends at
  a weight other than 1, so it also fails if the forcing drops the weight
  altogether.
- `brinkman_dissipation_objective_t`, steady with a time window
  (`brinkman_dissipation_window.case`) — `brinkman_dissipation.case` with the
  objective's window starting at `t = 1`, after the run has ended at
  `t = 0.1`. A steady problem ignores the window, so the adjoint must apply
  the full forcing. Gated by the window, the forcing is never applied, since
  the steady adjoint's pseudo-time never reaches `t = 1`: the error was
  `-2.84e-2`, against `+4.26e-3` without the gate, which is the error of
  `brinkman_dissipation.case`. The tolerance is the same, `1e-2`.
- `viscous_dissipation_variable_dt.case` — the same objective with
  `case.time.variable_timestep`, a regression gate for variable time stepping
  (#558). It fails if the driver ignores the `case.time` settings (the run
  then marches at a placeholder `dt = 1.0`), or if one run's last `dt` leaks
  into the next run's time-step history. Its time steps do not depend on the
  design, by construction: the CFL stays far below `target_cfl`, so every run
  ramps from `timestep` by the controller's largest factor, 1.2 per step,
  until `max_timestep` caps it. The finite differences therefore compare runs
  with identical steps. The flow starts from the inflow velocity rather than
  from rest, because Neko's controller divides by the CFL of the first step,
  and a zero CFL stops a Debug build on a floating-point trap.
  The case runs the steady adjoint, which is exact only at a steady forward
  state, so it runs to `end_time = 0.8` (204 steps, the CFL at most 0.13).
  At the former `end_time = 0.1` the run was mid-transient, and the
  extrapolated errors along `void` and `solid` were `+1.68e-2` and
  `+1.09e-2`, above the tolerance of `1e-2`: a bias of the unconverged
  state, which falls as the run approaches steady state (`+1.14e-3` and
  `+4.2e-4` at 0.4). At 0.8 the start residuals of the last step are
  `4.3e-5` (pressure) and `3.3e-6` (x-velocity), against `0.18` and
  `8.6e-3` at 0.1, and no extrapolated error exceeds `2.3e-5`. Both guards
  were re-run at 0.8 and fail on every direction. With the driver ignoring
  `case.time`, the extrapolated errors along `void`, `solid`, `gradient` and
  `local` are `+0.199`, `+0.274`, `+0.285` and `+0.369`. With the last `dt`
  leaking into the next run, they are `-0.115`, `+1.05e-2`, `+1.42e-2` and
  `+0.996`.
- `viscous_dissipation_variable_dt_weighted.case` — the same case with the
  objective weighted by 1e4. The adjoint equations are linear, so its
  relative finite-difference error must equal that of the unweighted case,
  up to the tolerances of the linear solvers (at `end_time = 0.8` the
  extrapolated `void` errors are `+2.28e-5` and `+2.25e-5`).
  It fails if the adjoint sizes its time steps by the adjoint velocity, whose
  amplitude follows the weight, instead of by the primal velocity that
  convects it. Re-run at 0.8 with the adjoint velocity sizing the steps, it
  fails on every direction, the extrapolated errors along `void`, `solid`,
  `gradient` and `local` being `+9.30e-2`, `+0.173`, `+0.173` and `+0.178`.
- `adjoint_joblimit_variable_dt.case`, run by its own driver
  `adjoint_joblimit_tester.f90`. A steady adjoint takes as many steps as the
  forward run did, with time steps of its own, so its clock can stop short
  of `end_time`. It must still count as complete and write no job-limit
  checkpoint. The forward run starts almost at rest, so its first step is
  the full `timestep`; its later steps follow the CFL of the developing
  flow. Every adjoint step follows the CFL of the developed flow, which is
  higher, so the adjoint steps are shorter. `max_timestep` caps every step
  at 8e-3, which keeps the explicit Brinkman term stable: BDF3/EXT3 needs
  `chi * dt` below 20/21, and `chi` reaches 100 here. The driver also
  checks that the adjoint's clock did stop short, so that the check cannot
  pass vacuously.
- `adjoint_scalar_capped.case`, `adjoint_scalar_capped_strict.case` and
  `adjoint_scalar_capped_strict_primal.case` check the `strict_convergence`
  key of the adjoint scalar, and compare no sensitivity. Each caps the adjoint
  scalar solver at one iteration, so none of its solves converge. They are
  run by the topology optimisation driver with no optimiser iterations, which
  solves the forward and the adjoint problem once. Without the key the run
  must complete. With the key in `case.adjoint_scalar`, or only in
  `case.scalar`, which the adjoint scalar falls back to, the run must stop at
  the first adjoint scalar solve. These two pass only if the output contains
  the error printed when the run stops, which `PASS_REGULAR_EXPRESSION`
  checks.
- `variable_timestep_without_timestep.case` —
  `viscous_dissipation_variable_dt.case` with no `timestep` key, steady.
  Neko's time-step controller treats
  `timestep` as an optional cap on a variable-dt run's first step: give it
  and the first step is the smaller of that value and the CFL-based
  estimate; omit it and the cap defaults to unbounded, so the first step is
  the CFL-based estimate on its own, still clamped by `max_timestep`. With
  `max_timestep` given and a nonzero initial velocity (both true here),
  that is not a hazard, so the run completes rather than erroring — this
  case used to belong to the pair below, back when Neko itself raised an
  error for a variable timestep with no `timestep` at all; it no longer
  does; its finite-difference check passes in its own right, at an error of
  `4.1e-4` at the smallest perturbation against the case's `1e-2`
  tolerance. It does not need `viscous_dissipation_variable_dt.case`'s
  fixed first step to keep that error small. The forward run does not reach
  a steady state by `end_time = 0.1`: the `steady` component (`tol = 1e-8`)
  never freezes it, every run takes all 25 steps, and at the last step the
  start residual of the pressure is `0.22` and that of the x-velocity
  `1.4e-2`. The extrapolated errors are nonetheless at most `6.2e-4`, 0.06 of
  the tolerance, along every direction.
- The rejection of a variable timestep with neither `timestep` nor
  `max_timestep` in an unsteady problem
  (`unsteady_variable_timestep_without_timestep.case`). The runs need one of
  them for their first time step. The test is registered on its own and
  passes only if the run stops with `case.time.variable_timestep needs
  case.time.timestep or case.time.max_timestep`.
- The rejection of the reverse time transpose with a variable timestep,
  registered as `unsteady_variable_timestep_reverse_rejected`: a copy of
  `unsteady_variable_timestep.case` with `case.adjoint_fluid.time_transpose`
  set to `"reverse"`, which the configuration writes to a directory of its
  own in the build tree. The reverse replay is exact at a fixed step only;
  under a variable step its error in the gradient does not converge as the
  step is refined. On `unsteady_brinkman_dissipation_window_reverse.case`,
  then named `unsteady_variable_timestep_window_reverse.case`, with the
  variable grid it had before it was made fixed, the error along `solid`
  extrapolated to `5.50e-3` in magnitude; on the same case with the step
  sizes halved, `1.38e-1`, and with the step changed at most every third
  step, `7.43e-2` and, halved again, `5.10e-2`. The exact transpose stayed
  below `2e-8` on all of them. The test passes only if the run stops before
  the forward run with `case.adjoint_fluid.time_transpose "reverse"
  requires a fixed time step (case.time.variable_timestep false); use
  "exact" with a variable time step`.
  The errors of the reverse replay quoted for the variable-timestep
  cases below were measured before this rejection, with the variable time
  grid those cases still have; they are the history of why the reverse
  replay is rejected under a variable step, not something a test checks.
- The other three rejections of a variable timestep in an unsteady problem.
  None is in `test_list`, so a change that drops one still passes the suite;
  each passes only if the run stops with its error. They are checked by
  hand: copy the case into this directory of the build tree, where the mesh
  is, and run the driver there, `./problem_tester_sensitivity_bin <case>`,
  on:
  - A copy of `unsteady_variable_timestep.case` with `exact_output_time` set
    to `false`. It stops with `case.time.variable_timestep needs
    case.time.exact_output_time`.
  - A copy with a `projection_space_size` above 0 in
    `case.fluid.velocity_solver` or `pressure_solver`, in
    `case.adjoint_fluid.velocity_solver` or `pressure_solver`, or in the
    `solver` of a scalar or an adjoint scalar. It stops with
    `case.time.variable_timestep does not support projection_space_size`.
    With `case.adjoint_fluid.velocity_solver.projection_space_size` at 4, a
    run that does not stop gives an error of `-1.54e-2` at the smallest
    perturbation, against `+2.17e-3` without it, both with the adjoint that
    replays the steps in reverse.
  - `unsteady_variable_timestep.case` in an MPMD run, two copies of the
    driver launched together with `NEKO_COMM_ID` set to 0 and 1, e.g.
    `mpirun -np 1 -x NEKO_COMM_ID=0 <driver> <case> : -np 1 -x
    NEKO_COMM_ID=1 <driver> <case>`. It stops with `is not supported in an
    MPMD run`.
- The rejections of the time transpose. None is in `test_list` either; each
  passes only if the run stops with its error, and is checked by hand the same
  way, on a copy of `unsteady_brinkman_dissipation.case`:
  - With `case.adjoint_fluid.time_transpose` set to anything but `"exact"` or
    `"reverse"`, e.g. `"exactly"`, it stops before the forward run with
    `case.adjoint_fluid.time_transpose must be 'exact' or 'reverse', not
    'exactly'`.
  - With `case.adjoint_fluid.freeze_flow` set to `true`, it stops before the
    forward run with `The exact time transpose of the unsteady adjoint does
    not support a frozen adjoint fluid, case.adjoint_fluid.freeze_flow`.
  - With a nonzero `case.adjoint_fluid.initial_condition`, e.g. a uniform
    `[ 1.0, 0.0, 0.0 ]`, it stops after the forward run with `The exact time
    transpose of the unsteady adjoint needs a zero
    case.adjoint_fluid.initial_condition, or set
    case.adjoint_fluid.time_transpose to "reverse"`.
  - On a copy of `unsteady_scalar_mixing_levels.case`, with a nonzero
    `case.adjoint_scalar.initial_condition`, e.g. a uniform `1.0`, it stops
    after the forward run with `The exact time transpose of the unsteady
    adjoint needs a zero case.adjoint_scalar.initial_condition, or set
    case.adjoint_fluid.time_transpose to "reverse"`.
  - On a copy of `unsteady_variable_timestep.case`, with the nonzero
    `case.adjoint_fluid.initial_condition` above, the message ends at
    `initial_condition`: with a variable time step `"reverse"` is
    rejected, so it is not offered.

  With `"reverse"`, the two fixed-step cases with a nonzero initial
  condition run to the end and fail the finite-difference check instead.
- The guard against the `steady` simulation component in an unsteady problem
  (`unsteady_steady_component.case`). The component drives a steady problem
  to convergence and freezes the fluid there, so `simulation_t%init` rejects
  it when `"unsteady": true`. The test is registered on its own and passes
  only if the run stops with that error: against code without the check the
  run completes its finite-difference sweep and exits 0, which fails it.
- `brinkman_dissipation_objective_t`, unsteady
  (`unsteady_brinkman_dissipation.case`) — 20 time steps at polynomial order
  3, with a PDE filter and the objective's default over-integration. It checks
  that the reported value is integrated with the quadrature its adjoint
  forcing and sensitivity differentiate. With the value on the GLL points and
  its derivatives on the GL points, the error at the smallest perturbation was
  `+1.775e-2`; with one quadrature it is `+1.05e-5`, which is first-order
  truncation (`+5.25e-5` at `5e-4`). The tolerance of `1e-4` lies between the
  two.
- `brinkman_dissipation_objective_t`, unsteady and masked
  (`unsteady_brinkman_dissipation_masked.case`) — the same case with the
  objective masked to the design domain. The PDE filter's transpose carries
  any sensitivity reported outside the mask onto the design variables next to
  the domain boundary, and the `local` node lies `0.015` inside it. With
  the sensitivity unmasked the error was `-6.24e-2`; masked it is `+1.13e-5`.
  The `local` node is the one of the largest |sensitivity|; when this was
  measured it was number 1259 at `y = 0.2155`: `0.0155` inside the mask's
  `y = 0.2` boundary, so within the filter radius (`0.05`) of the region
  outside it. The test guards the mask only while its `local` node stays that
  close to the boundary. Whenever the case or the selection of the `local`
  node changes, confirm again that the test fails with the mask removed from
  `update_sensitivity`.
- `brinkman_dissipation_objective_t`, unsteady from a moving start
  (`unsteady_brinkman_dissipation_moving_start.case`) — the unsteady case with
  the flow starting at the inflow velocity instead of at rest, 10 time steps
  and 4 states in RAM, so that the adjoint also recomputes states from disk.
  The first forward step applies the Brinkman term to the initial velocity,
  which gives the sensitivity a sample at the initial state, paired with the
  adjoint state the adjoint run ends at. Without that sample the error at the
  smallest perturbation was `-4.34e-2`; with it, it is `-1.72e-5`, which is
  first-order truncation (`-1.71e-4` at `1e-3`). The tolerance of `1e-4` lies
  between the two. From rest the sample is zero, so no other case sees it.
- `brinkman_dissipation_objective_t`, unsteady from a moving start with the
  reverse time transpose
  (`unsteady_brinkman_dissipation_moving_start_reverse.case`) — the
  moving-start case with `case.adjoint_fluid.time_transpose` set to
  `"reverse"`: the adjoint replays the forward steps in reverse with the
  coefficients of its own history, which is exact at a fixed step. It is the
  only registered case on that path of the fluid. Its CSV is that of the
  moving-start case bit for bit: the finite differences come from the same
  forward runs, and at time order 1 and a fixed step the two transposes
  compute the same terms and differ only in the order they are summed, which
  the probed sensitivity does not see. The case therefore guards the reverse
  path, not the selection of it, which
  `unsteady_variable_timestep_reverse_rejected` shows. With the reverse
  replay sampling the sensitivity after the adjoint step instead of before,
  the error at the smallest perturbation was `+3.62e-2`, and without the
  adjoint convection in the reverse replay `-4.13e-3`; the moving-start case
  stayed at `-1.72e-5` with both.
- `brinkman_dissipation_objective_t`, unsteady with a variable timestep
  (`unsteady_variable_timestep.case`) — time order 3, starting at rest, with
  `exact_output_time`. The step ramps from `timestep` towards `max_timestep`
  and is fitted to the end time on the way, so the frozen grid holds 15 steps
  of 10 different sizes, from `1e-3` to `3.69e-3`. The driver checks only
  that the grid holds at least two different steps and that its first step
  is not Neko's placeholder of 1. The adjoint is the exact transpose of the
  time scheme of the forward run: the error at the smallest perturbation is
  `+3.02e-6`, which is first-order truncation (`+3.02e-5` at `1e-3`), and
  the tolerance is `1e-4`. The adjoint that replays the steps in reverse
  with the coefficients of its own history, `time_transpose` set to
  `"reverse"`, gives `+2.17e-3`, and the exact transpose with the implicit
  solve of that history, its `b_1` instead of the forward step's own,
  `-6.88e-2`. With the reverse replay, an adjoint that takes the mean step
  instead of replaying the grid gave `+7.39e-2`, and one that weights the
  coupling term by `dt_(i+1)` at this time order, as at time order 1,
  `-1.46e-2`. The same case at a fixed step of `2.5e-3` gave `+3.5e-6`
  with the reverse replay, which is exact at a fixed step.
- `brinkman_dissipation_objective_t`, unsteady with a variable timestep that
  the CFL number limits (`unsteady_variable_timestep_cfl_limited.case`) — the
  same case starting at the inflow velocity, with a `target_cfl` of `0.02` and
  an end time of `0.02`. The CFL number limits the first step below
  `timestep`, and the landing on the end time fits it to `6.90e-4`; the
  frozen grid holds 39 steps of 3 sizes, from `6.90e-4` down to `4.56e-4`.
  Every run starts its time-step history from equal steps of the step its
  first step takes, which the forward run checks. The error at the smallest
  perturbation is `+9.87e-6`, which is first-order truncation (`+9.87e-5` at
  `1e-3`), and the tolerance is `1e-4`. The reverse replay gives
  `-5.14e-4`, and the exact transpose with the `b_1` of the reverse history
  `+2.24e-2`. With the reverse replay, a history started from `timestep`
  instead gave `-2.55e-3`.
- `brinkman_dissipation_objective_t`, unsteady with a variable timestep and a
  time window (`unsteady_variable_timestep_window.case`) — the variable
  timestep case with the objective averaged over `0.012 <= t <= 0.03` only.
  The adjoint forcing is gated at the recorded time of every forward state it
  consumes and scaled by the run length over the window length. The exact
  transpose adds the forcing of each state to that state's adjoint level
  alone, so the gate reaches exactly the states the value sampled. The error
  at the smallest perturbation is `+3.56e-6`, which is first-order truncation
  (`+3.57e-5` at `1e-3`), and the tolerance is `1e-4`. With the gate taken one
  step late, at the time of the next forward state, the error was `+9.41e-3`.
- `brinkman_dissipation_objective_t`, unsteady with a time window and the
  reverse time transpose
  (`unsteady_brinkman_dissipation_window_reverse.case`)
  — the windowed case with `case.adjoint_fluid.time_transpose` set to
  `"reverse"`, at a fixed step of `1e-3`, 40 steps at time order 3: the
  reverse replay is rejected with a variable step (see
  `unsteady_variable_timestep_reverse_rejected`). It guards the gating and
  the scaling of the window's forcing on the reverse path. The extrapolated
  errors are at most `4.32e-9` (`solid`; `void` `3.82e-9`, `gradient`
  `3.48e-9`, `local` `1.29e-9`), and the errors at the smallest
  perturbation, first-order truncation, at most `+2.58e-4` (`solid`,
  `+2.58e-3` at `1e-3`). The tolerance is `1e-4`, as for the windowed
  exact case and `unsteady_brinkman_dissipation_moving_start_reverse.case`,
  over 2e4 times the largest extrapolated error. With the forcing scaled
  but not gated the extrapolated error along `solid` was `+8.79e-1`, and
  along `void` `-3.34e-2`; with the forcing neither gated nor scaled,
  `-1.03` and `+1.04e-2`.
- `brinkman_dissipation_objective_t`, unsteady with a variable timestep and a
  strong convection (`unsteady_variable_timestep_convection.case`) — the
  variable-timestep case with an inflow of `2.0`, `mu` of `5e-4` and `rho` of
  `1.7`, on the same grid of 15 steps of 10 sizes. It gates how the exact
  transpose applies the adjoint convection, which depends on the forward state
  of the level: once, to the combined adjoint velocity at the restored forward
  state, scaled by `rho`. The error at the smallest perturbation is
  `+3.05e-6`, which is first-order truncation (`+3.04e-5` at `1e-3`), and the
  tolerance is `1e-4`. With the convection left in the extrapolation of the
  other explicit terms, as the reverse replay has it, the error was
  `+1.12e-3`, against `-1.80e-4` for `unsteady_variable_timestep.case`; with
  the convection added without `rho`, which no case with a `rho` of 1 sees,
  `+5.17e-4`. The reverse replay gives `+1.89e-3`.
- `scalar_mixing_objective_t`, unsteady and unmasked, with `numerics.dealias`
  set to `false` (`unsteady_scalar_mixing_no_dealias.case`) — 80 time steps of
  `2.5e-4` at time order 1 and polynomial order 3, the flow starting at
  `[1, 0, 0]` and a block of scalar starting mostly inside the Brinkman design.
  The objective sees the design only through the scalar, and over the whole
  domain its gradient nearly cancels, so any mismatch in the adjoint dominates
  it. The term the adjoint scalar adds to the adjoint momentum equation is
  integrated as the primal scalar advection is, here on the GLL points. Forward
  step `n` advects the scalar of state `n - 1` with the new velocity of state
  `n`, so the coupling term of the adjoint step after restoring state `m` reads
  the scalar of state `m - 1`, which the state recovery keeps as the first lag
  of the scalar, and the adjoint scalar is advected with the velocity of state
  `m + 1`. The sensitivity also takes the sample of the initial velocity, which
  the Brinkman force of the first step acts on. The error at the smallest
  perturbation is `-3.56e-5`, which is first-order truncation (`-3.57e-4` at
  `1e-3`). The tolerance of `1e-3` lies between that and the errors with a
  level or the initial-velocity sample wrong: with the coupling term on the
  restored scalar of state `m` the error was `-6.52e-3`, and without the
  initial-velocity sample `+3.68e-2`. With the adjoint scalar advected with the
  restored velocity of state `m` it was `-1.37e-3`, only just above the
  tolerance; `unsteady_scalar_mixing_levels.case` is the guard for that level.
- `scalar_mixing_objective_t`, unsteady at time order 3
  (`unsteady_scalar_mixing_no_dealias_order3.case`) — the same case at time
  order 3. A scalar step advects the scalar from before the step at every
  order, and the adjoint's extrapolation of the coupling term is the transpose
  of the forward extrapolation, not a shift of its level, so the coupling term
  reads the first lag here too. The error at the smallest perturbation is
  `-3.51e-5`, first-order truncation (`-3.53e-4` at `1e-3`), and the tolerance
  is `1e-3`. With the coupling term on the restored scalar of state `m`, as
  when the lag is read at time order 1 only, the error was `-6.97e-3`. With the
  lag read but kept with the states at time order 1 only, so that restoring a
  state leaves it stale, it was `-1.85e-1`. Keep its checkpoint `path` short:
  one of over about 49 characters stops the run in the initialisation of the
  state recovery.
- `scalar_mixing_objective_t`, unsteady at a fixed step
  (`unsteady_scalar_mixing_levels.case`) — 20 steps of `1e-3` at time order 1
  and polynomial order 3, without over-integration, the flow starting at rest
  and a block of scalar starting mostly inside the Brinkman design, with 4
  states in RAM, so that the adjoint also recomputes states from disk. The
  objective sees the design only through the scalar, so its sensitivity is
  carried entirely by the term the adjoint scalar adds to the adjoint
  momentum equation. Forward step `n` advects the scalar of state `n - 1`
  with the new velocity of state `n`, and the exact transpose takes both at
  those levels: the adjoint scalar of state `m` is advected with the velocity
  of state `m + 1`, and its coupling term reads the scalar of state `m - 1`,
  which the state recovery keeps as the first lag of the scalar. The error at
  the smallest perturbation is `-3.85e-5`, which is first-order truncation
  (`-3.83e-4` at `1e-3`), and the tolerance is `1e-4`. The reverse replay
  takes both at the same levels. With the exact transpose otherwise, the
  coupling term on the scalar of state `m` gave `-1.71e-2`, the adjoint
  scalar advected with the velocity of state `m` `-4.06e-3`, and the
  coupling term combined with the EXT column of the adjoint fluid instead of
  its own `+5.62e-3`.
- `scalar_mixing_objective_t`, unsteady with a variable timestep
  (`unsteady_variable_timestep_scalar.case`) — the scalar case on the time
  grid of `unsteady_variable_timestep_convection.case`: time order 3, an
  inflow of `2.0`, `mu` of `5e-4`, `rho` of `1.7`, a Peclet number of `1000`,
  over-integration, and 15 steps of 10 sizes. The coupling term combines the
  adjoint scalar of its own level and the next two with a column of its own,
  `a_(j+1)^(m+j) dt_(m+j) / dt_m` for `j = 0, 1, 2`, one level below the EXT
  column, and is added without extrapolation. The error at the smallest
  perturbation is `-1.83e-5`, which is first-order truncation (`-1.83e-4` at
  `1e-3`), and the tolerance is `1e-4`. The reverse replay gave `-3.81e-1`
  before the adjoint scalar took the problem's velocity and coupling scalar,
  and `-6.52e-3` after it, still on the variable grid this case has and so
  far from the exact transpose, which is why it is rejected there (see
  above). With the exact transpose otherwise, the coupling term combined
  with the EXT column gave `-5.76e-2`, the adjoint scalar advected with the
  velocity of state `m` `-2.28e-1`, and the coupling term on the scalar of
  state `m` `-2.96e-1`.
- `scalar_mixing_objective_t`, unsteady with a variable timestep and a time
  window (`unsteady_variable_timestep_scalar_window.case`) — the variable
  timestep scalar case with the objective averaged over `0.012 <= t <= 0.03`
  only. The scalar forcing is gated at the recorded time of every forward
  state it consumes and added to that state's adjoint level alone, while the
  coupling term runs over every level. The error at the smallest
  perturbation is `-2.76e-5`, which is first-order truncation (`-2.80e-4` at
  `1e-3`), and the tolerance is `1e-4`. The reverse replay
  gave `-4.17e-1` before that change and `+2.62e-1` after it, again on a
  variable grid, where it is rejected.
- `scalar_mixing_objective_t`, a single step from a moving start
  (`unsteady_scalar_mixing_single_step.case`) — the variable timestep scalar
  case reduced to one step of `1e-3` at time order 3, the flow starting at
  the velocity `[1, 0, 0]`. Every column of the exact transpose is cut off
  past the last step: the coupling column is `(a_1, 0, 0)` and the EXT
  column 0, so the coupling term is all the adjoint fluid sees, and the
  adjoint scalar of the only level is advected by nothing. The moving start
  makes the sensitivity depend on the design through the advection of the
  first scalar step; from rest the case would not see the design at all. The
  sensitivity is about `2e-7`, so the smallest perturbation is near the
  floor of the finite differences. The errors at the smallest perturbation
  are first-order truncation, at most `+5.02e-5` (`gradient`, `+5.25e-4` at
  `1e-3`), and the extrapolated errors at most `-1.96e-5` (`local`); the
  tolerance is `1e-4`. The pressure solver's `absolute_tolerance` is
  `1e-15`, which the adjoint pressure solve reads too. At `1e-12` the
  adjoint pressure stopped at a relative accuracy of only `2.3e-6`, since
  the exact transpose carries the adjoint at a third of the scale of the
  reverse replay, and the extrapolated error along `void` stopped falling
  with the perturbation at `+1.15e-4`, above the tolerance; at `1e-15` it is
  `6.6e-7`. At `1e-16` the solve stagnates near `1.9e-16` and the run stops
  under `strict_convergence`. The reverse replay gave `-3.15e-1` before the
  adjoint scalar took the problem's velocity and coupling scalar. Since then,
  both transposes are the discrete adjoint of this step, and their
  sensitivities differ only through the solver tolerances: by `1.97e-5`
  relative with a pressure tolerance of `1e-12`, `6.8e-9` with `1e-15` and
  `2.1e-9` with `3e-16`, where what is left is presumably the velocity and
  scalar solver tolerances, which were not varied, so it is not attributed.
- `unsteady_brinkman_dissipation_window_after_run.case`, registered as
  `unsteady_brinkman_dissipation_window_after_run_rejected` — the window case
  with its objective window starting at `0.03`, after the run has ended at
  `0.02`. The adjoint is never forced, so the sensitivity is identically
  zero, and the functional stays zero under every perturbation. The test
  passes only if the run stops with the zero-sensitivity error; without that
  check, the finite-difference test of this case passed with an error of
  zero. The objective has a short name: the warning that its window missed
  the run is written through a 79-character buffer, which a name longer than
  16 characters overflows, stopping the run, until neko-top#573 removes the
  buffer.
- `viscous_dissipation_objective_t`, masked (`viscous_dissipation_masked.case`
  and `unsteady_viscous_dissipation_masked.case`) — `viscous_dissipation.case`
  and `unsteady_brinkman_dissipation_masked.case` with a viscous dissipation
  objective masked to the box `1.0 <= x <= 1.5`. The box includes the nodes
  on its boundary, so it takes one face of nodes from each element next to
  it: it cuts those elements, although it is aligned with their faces. The
  value integrates over the box only, so its gradient carries the flux
  through the box boundary on the cut elements, which an adjoint forcing that
  masks the full weak Laplacian drops. With that forcing the error was
  `+1.62` (steady) and `+74.7` (unsteady, where the sensitivity at the `local`
  node even had the wrong sign); with the gradient of the value it was
  `+4.5e-4` and is `-2.8e-5`, the latter first-order truncation. The
  tolerances, `1e-2` (the smallest-perturbation tolerance
  `viscous_dissipation.case` had before its `end_time` was raised to 5.0) and
  `1e-3`, lie between the two. The steady values were measured at an
  `end_time` of 0.1. The steady case runs the steady adjoint, which is exact
  only at a steady forward state, so it now runs to `end_time = 0.8`: at 0.1
  the run was mid-transient and the extrapolated errors along `void` and
  `solid` were `-1.57e-2` and `-1.02e-2`, above the tolerance. At 0.8 the
  start residuals of the last step are `1.6e-3` (pressure) and `1.2e-4`
  (x-velocity), against `1.0` and `6.1e-2` at 0.1, the `local` error is
  `-1.04e-4` at the smallest step (`-3.1e-6` extrapolated), and no
  extrapolated error exceeds `2.8e-5`. With the forcing that masks the full
  weak Laplacian, re-run at 0.8, the steady case fails on every direction,
  the extrapolated errors along `void`, `solid`, `gradient` and `local`
  being `+1.08`, `+1.67`, `+1.65` and `+1.62`. Whenever the cases or the
  selection of the `local` node change, confirm again that both fail with
  the masked full weak Laplacian as the forcing.
- `unsteady_restart_sensitivity`, a pFUnit test (`unsteady_restart.pf`) on
  `unsteady_brinkman_dissipation.case`, restarted through `case.restart_file`
  from a Neko checkpoint file. A restarted run starts from the time of the
  file but counts its time steps from zero, and the start time of the case
  stays where it is. The test writes a checkpoint file holding the initial
  state 10 time steps after the start time. The run restarted from it must
  give the objective value and the sensitivity of the same 10 time steps
  taken from the start time, to round-off. With `n_memory` set to 4, the
  adjoint restores states from RAM, by restarting from the checkpoint files
  of the run, and from a checkpoint file alone. When the state recovery sized
  the run from the start time of the case, it kept none of the states in RAM,
  the adjoint restored slots that were never written, and the sensitivity was
  22% off.

`scalar_mixing_objective_t` is covered here by the unsteady cases above. A
further case, `scalar_mixing.case`, was tried at unit-tier resolution but
could not certify its gradient there (`TOLERANCE_UNREACHABLE` — the cell
Peclet number at that resolution was ~12.5-25, well into the oscillatory
regime for its Pe=200 advection-dominated transport, and its end_time left
the scalar nowhere near equilibrated). It lives in the regression tier
instead, at a resolution that can actually certify it — see
`tests/regression/sensitivity/cases/scalar_mixing.case`.

The higher-order, higher-Reynolds-number (and more tightly converged) versions
of these and other cases (`dissipation`, `dissipation_weights`,
`passive_scalar`, `scalar_mixing`, unsteady variants) live in
`tests/regression/sensitivity/` instead. There the unsteady cases take seconds
and run in a local `ctest` without opt-in, though no CI workflow runs them; the
rest are opt-in (`NEKO_TOP_RUN_SENSITIVITY_REGRESSION=1`). Measured wall
times of the opted-in cases, one run each on a double-precision CPU build with
two ranks, are given in the "Regression testing" part of the developer guide
(`documentation/pages/dev_guide/testing.md`): between about 13 minutes (the
four steady dissipation cases) and about 60 minutes (`scalar_mixing`).

## Adding New Tests {#fd_sensitivity_test_adding}

Reuse the existing generic driver — you almost never need new Fortran code:

1. Add a new `.case` file exercising the objective/constraint you want to
   cover. For a linear, state-independent functional (e.g. the volume
   constraint), keep `time.end_time`/`time.timestep` short — a handful of
   steps, not a physically converged run (see `volume.case`) — so the test
   stays fast. For a PDE-coupled objective (e.g. `viscous_dissipation.case`,
   `brinkman_dissipation.case`), the finite-difference check needs the
   fluid to have reached the same steady state the objective is evaluated
   at, or the comparison is ill-posed; those two cases run to `end_time =
   5.0` because their `steady` simulation component only freezes around
   `t = 2.25` on the default mesh. Tune `end_time` by running the case and
   confirming the fluid has reached steady state; derive `fd_test_tolerance`
   from the `error` column of the `local` rows using the rule above, not by
   guessing. The key is required: a unit case without it stops with an
   error. Run the case once and read the printed `FD direction` lines: a
   direction with a small `kappa` (heavy cancellation in its pairing), or
   with an empty support, is a reason to list a subset in
   `fd_test_directions` rather than to loosen the tolerance. A strict case
   also lists both ladders, with at least four steps each.
2. Add the case file name to the `test_list` variable in `CMakeLists.txt`:
   ```cmake
   set(test_list
       "volume.case"
       "volume_filtered.case"
       "viscous_dissipation.case"
       "brinkman_dissipation.case"
       "new_case.case"  # Add your new case here
   )
   ```
  For a configuration that a constructor must reject, add a focused pFUnit
  test using Neko's `error_redirection.f90` fixture and
  `@assertExceptionRaised()`.
3. Only write new Fortran (in `problem_tester.f90`/`sensitivity.f90`) if the
   generic driver genuinely can't express what you need — it currently
   handles the weighted objective total and any set of constraints
   automatically, see `fd_test_targets` above.
