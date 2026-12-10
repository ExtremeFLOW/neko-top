# Finite difference Sensitivity Test

This test verifies the sensitivity analysis of a design variable using finite
difference methods. It checks that the computed sensitivities match the
expected values within a specified tolerance.

The check stops with an error, rather than passing, when it cannot tell a
correct sensitivity from a missing one:

- when the computed sensitivity is identically zero. The probed design
  variable is then simply the first one, which need not lie inside the
  design domain;
- when the functional does not change, beyond round-off, under the largest
  perturbation of the sweep, so that the perturbation never reached it.

In either case every finite difference is zero. Compared with a sensitivity
that is zero too, or nearly so, that gives an error of zero or nearly so, and
the test would pass without having tested anything. There is no opt-out: the
driver probes the design variable with the largest sensitivity, and a
functional that does not depend on it leaves a finite difference nothing to
check. Both checks are made in `tests/shared/sensitivity.f90`, so the
regression suite makes them too.

The test is tagged as a `unit` test, which means it is mandatory for the
build to pass our CI/CD pipeline.

## Test Overview

The test is done through a few common files:

- `prepare.sh`: Script designed to construct a mesh for us to work on.
- `sensitivity.f90`: The shared finite-difference sensitivity checker module
  (MPI-safe reduction handling + the tolerance assertion). This same file is
  also used by `tests/regression/sensitivity/` — it is the single source of
  truth for both, see that directory's `CMakeLists.txt`.
- `problem_tester.f90`: The generic driver. It checks whichever functionals
  the case names under `fd_test_targets` — the weighted objective total,
  individual constraints, or any mixture — and falls back to the historical
  single target when the case names none. It does not need to change when a
  new case is added.
- `*.case`: One Neko case file per test, each exercising a single
  objective/constraint type. `volume.case` and `volume_filtered.case` run
  the strict criterion (`"fd_test_strict": true`), so their
  `fd_test_tolerance` means "the largest acceptable extrapolated eps->0
  bias", not "the relative error at the smallest perturbation" — the two
  are different quantities and a value derived for one must never be
  carried over to the other. Their tolerances are derived from the measured
  bias, see "Tolerances of the strict unit cases" below.
  `viscous_dissipation.case` and `brinkman_dissipation.case` use the
  historical assertion. In a case without the strict criterion, the
  `fd_test_tolerance` key under
  `optimization` (optional, JSON) overrides the default tolerance on the
  error at the smallest perturbation — linear/state-independent functionals
  (e.g. the volume constraint) can use a tight round-off tolerance;
  PDE-coupled objectives need a looser one
  matched to the bias their discretisation and unconverged steady state
  leave, and to their noise floor. Determine it empirically per case, not
  by guessing, from the FD check's error column `e`,
  `(FD - adjoint) / |adjoint|` at the probed dof:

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
  4. Read these from the last `perturbation,F,dFdx,error` block of
     `FD_check_<case>.csv` (the file is appended per run); the
     regression suite (`tests/regression/sensitivity`) applies the
     same rule to its own `FD_check_<case>.csv` or its committed
     `reference_data/ref_FD_check_<case>.csv`.

  Re-derive the tolerance whenever the case's mesh resolution, rank
  count, Neko version, linear-solver tolerance, steady-state tolerance,
  polynomial order or perturbation sweep changes.
- `CMakeLists.txt`: Defines the build process and, via the `test_list`
  variable, registers one CTest per case file. Each runs on one rank;
  `viscous_dissipation_variable_dt` also runs on two ranks
  (`viscous_dissipation_variable_dt_np2_sensitivity`; one on a device
  backend), so that the probe selection is exercised under MPI.

## Configuring the sweep

The historical assertion is made on the error at the **smallest**
perturbation of the sweep: for a one-sided forward difference the error at
large perturbations is dominated by truncation and must not be asserted
against. It is still the default for a case that does not ask for the strict
criterion: `viscous_dissipation` and `brinkman_dissipation` use it, while
`volume` and `volume_filtered` set `fd_test_strict`, described below.

Separately, and for information only, the harness *reports* the minimum
`|error|` over the sweep and whether that minimum is interior to it
(`BRACKETED`). A minimum sitting at either end is reported as
`NOT BRACKETED`: at the smallest perturbation tried it means the round-off
upturn was never reached (extend the sweep to smaller perturbations), and at
the largest it means the error was still falling as the perturbation grew
(extend the sweep to larger perturbations). Either way the number is only a
bound on the floor, and the run says so explicitly rather than reporting an
end point as if it were the floor. **Nothing is asserted on it** — which
point of a sweep a gating assertion should use is an open question, not one
this change answers.

The regression driver (`tests/regression/sensitivity/problem_tester.f90`)
takes three optional keys under `optimization`, alongside
`fd_test_tolerance`:

- `fd_test_perturbations`: a JSON array of strictly positive perturbation
  magnitudes, any length and any order. Defaults to
  `[1e-1, 1e-2, 1e-3, 1e-4]`, exactly the sweep used before it was
  configurable. Bracketing a floor generally needs a much wider sweep than
  that, e.g. 1e-1 down to 1e-7 at two points per decade.
- `fd_test_central_difference`: `true` to use a central difference, whose
  truncation error is O(eps^2) rather than O(eps), so it reaches the floor at
  a far larger perturbation and separates floor from truncation much more
  cleanly. Costs two forward solves per perturbation instead of one, and
  needs the design variable to sit strictly inside its bounds. Defaults to
  `false`, the one-sided forward difference.
- `fd_test_mode`: `dof` (the default) to probe a single design degree of
  freedom, or `directional` for the Taylor test described below. See
  "Which direction the sweep differentiates along".

All three can also be set from the environment, which overrides the case file
and lets one sweep be driven across several cases without editing any of them:
`NEKO_TOP_FD_PERTURBATIONS="1e-1,5e-2,1e-2"`, `NEKO_TOP_FD_CENTRAL=1`
(strictly `1`/`true`/`yes`/`on` or `0`/`false`/`no`/`off` — anything else is
an error, never a silent false) and `NEKO_TOP_FD_MODE=directional`. The unit
driver is always in `dof` mode, and keeps its own fixed eight-point sweep
unless the strict criterion below is switched on, in which case it reads the
sweep the same way the regression driver does.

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

The assertion on the smallest perturbation is a **false green whenever the
signed error crosses zero inside the sweep**. The
`unsteady_brinkman_dissipation` sweep is the worked example: its four
measured rows read `2.3e-6` at the smallest perturbation, while the bias of
that gradient is `1.46e-5` — the sweep happened to sample near the
crossing. The error at one point of a sweep is not the bias.

`"fd_test_strict": true` under `optimization` swaps that assertion for one
that separates the bias from truncation first. It is **off by default**, so
no existing case changes verdict. Two certificates are computed, and the
sweep passes if either certifies that `|C| <= fd_test_tolerance`:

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

Anything else is `INCONCLUSIVE`, which is a **loud failure saying the sweep is
inadequate** — deliberately a different statement from the gradient being
wrong, because conflating the two is how a bad sweep gets read as a bad
adjoint. The same applies to `TOLERANCE_UNREACHABLE`: the harness measures
the smallest tolerance the functional's own reproducibility permits,
`sqrt(40*N*|A|)`, and a tolerance below it cannot be decided by any sweep of
any depth. Measured: `unsteady_brinkman_dissipation` 9.9e-6,
`brinkman_dissipation` 1.1e-4, `viscous_dissipation` 1.4e-4, `volume`
4.2e-9, `volume_filtered` 1.8e-7 — note that the unit driver's default
`fd_test_tolerance` of 1e-5 is unreachable for any case with a real
truncation slope, which is why every case here sets its own. Measured on
the two dissipation cases: 1e-5 gives `status = TOLERANCE_UNREACHABLE` and
exit 1, saying explicitly that this is not evidence of a wrong gradient.
**Never fall back on that default.**

### Tolerances of the strict unit cases

Each tolerance below was derived from the case's own measured bias, not
carried over from the pre-strict assertion. The margin is deliberately
small: the bias is resolved to only ~10-20%, so a verdict within +-20% of
the tolerance is a coin flip, and a tolerance far looser than the bias is
the failure mode this whole criterion exists to remove.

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

- `fd_test_order`: the truncation order to expect. Defaults to `1.0`, or
  `2.0` when `fd_test_central_difference` is on.
- `fd_test_order_tolerance`: half-width of the accepted band around that
  order. Defaults to `0.10`. Tightening it from 0.25 to 0.10 trims the
  largest-perturbation points, where the functional is strongly nonlinear,
  out of the fit window — measured false-red 0.0023 against 0.0123. It must
  be smaller than `fd_test_order`: a band as wide as the order accepts a
  measured order of zero, which is no truncation branch at all.
- `fd_test_plateau_fraction`: how flat, as a fraction of the tolerance, a
  window must be to bound the bias. Defaults to `0.25`.

With the criterion on, the sweep defaults to nine geometric points from 1e-1
to 1e-5 (ratio `sqrt(10)`) instead of the historical four. An explicit
`fd_test_perturbations` still wins. The order estimate is a statement about
successive *ratios*, so a geometric sweep is what it is calibrated on; a
non-geometric one (the unit tier's `[5e-1, 1e-1, 5e-2, ...]` alternates 5, 2,
5, 2) is still handled correctly, because the order is recovered by bisection
on `R(p) = (m0^p - m1^p)/(m1^p - m2^p)` rather than read off a single ratio.

Both strict cases here therefore **pin the historical eight-point sweep
explicitly** in `fd_test_perturbations` rather than inheriting the strict
nine-point default. It certifies every one of them as it stands, and keeping
it means the `FD_check_<case>.csv` rows stay byte-identical to the pre-strict
ones, so switching the criterion on changed no measurement — only the
verdict drawn from it. Change a sweep only if its case actually fails to
certify.

Each strict run appends one row to **`FD_verdict_<case>.csv`**:
`p_hat, C_hat, branch, status, bracketed, min_abs_error, min_perturbation,
n_truncation_points, n_sign_crossings, C_hat_kind, tol_min`. `C_hat_kind`
distinguishes a FIT *estimate* from a BOUNDED *bound* — they are different
claims and must not be read as the same number. `FD_check_<case>.csv` is
untouched by all of this, schema and contents both.

The criterion refuses a sweep it cannot read rather than analysing it
anyway: one carrying a NaN, one mixing step signs, or one **repeating a
perturbation magnitude**. The last is the likely one in practice, because
the step is clamped against the design bounds and several requested points
can collapse onto the same bound-limited value; the error message names the
repeated magnitude. A repeat is one measurement recorded twice, and because
a plateau is priced by the *spread* of its errors, duplicates would lengthen
a window at zero spread and certify a bound from a single point.

## A guard that applies whether or not the criterion is on

- **Degenerate sensitivities.** An analytic sensitivity below `1e-10` of the
  largest in the field is reported as degenerate, together with the
  **absolute** difference at the smallest perturbation.
  `max(|b|, NEKO_EPS)` only rules out an exact zero, so for such a
  sensitivity the logged quotient is not a relative error. The assertion is
  still the historical one on that quotient, with or without the strict
  criterion: an absolute bound would let an all-zero analytic sensitivity
  pass whenever the functional's response is below the tolerance.

## Which direction the sweep differentiates along

### `dof` mode, and why the probed index is now always printed

The default sweep perturbs one design degree of freedom — the one with the
largest |sensitivity|, `maxloc(abs(sensitivities%x))` on a single rank. Under
MPI, `fd_argmax_probe_index` nominates it on the one rank holding it (the
highest such rank on a tie) and every other rank passes `-1`: were each rank
to nominate its own maximum, `fd_report_probe` would reject the probe. That
argmax **moves** whenever the sensitivity field moves, so two runs of the same
case can silently differentiate with respect to two *different* design
variables, which makes every cross-run comparison unsound. Measured on this
suite: at one timestep on one problem the relative error spanned 0.42% to 23%
purely by which dof the lottery selected.

Every run therefore now prints the dof it actually probed, in every mode:

```
 FD probe: mode = dof -- global design index 1276 (rank 1, local index 340)
 FD probe: design value    1.000000, location [   0.410654   0.589346
   0.160654]
 FD probe: reproduce this exact dof in another run by setting
 NEKO_TOP_FD_PROBE_INDEX to the number above.
```

(the last two records are each printed as a single line; they are wrapped
above only to fit the page.)

`NEKO_TOP_FD_PROBE_INDEX=<n>` pins the probe to that exact dof instead of the
argmax, which is what makes two runs comparable. The index is a 1-based index
into the globally concatenated design vector (the owning rank's offset plus its
local index), and is reproducible for a given mesh **and rank count** — the
scope in which two runs compare anyway. Run the same number on a different
number of ranks and it names a different dof; check the coordinates printed
beside it rather than assuming. It is ignored (with a warning) in
`directional` mode, which probes no single dof.

### `directional` mode: the Taylor test

`NEKO_TOP_FD_MODE=directional` (or `"fd_test_mode": "directional"`) perturbs
the **whole** design along the normalised sensitivity direction `s = g/||g||`
and compares the finite difference against the projected analytic value
`<g, s>`. That validates the entire gradient field in one sweep instead of one
lottery-selected component of it, and it raises the finite-difference signal by
roughly `||g||/|g_i|`, which buys back round-off headroom the single-dof probe
does not have. The single-dof probe is the one-hot special case of the same
code path (`fd_run_sweep`/`evaluate_perturbed` take a direction vector), so the
two cannot drift apart.

The step is clamped so that `x ± eps*s` stays in `[0,1]` at every design
coordinate, and a clamp is reported (`FD sweep: requested step … clamped to
…`) rather than silently substituted; a clamp below 1/1000 of the requested
perturbation is an error, since that sweep point is no longer the one that was
asked for. A design sitting **on** a bound has no room at all, so
`directional` mode needs a case whose design is initialised strictly inside
its bounds; the 0/1 indicator designs every case here currently uses will
error out instead.

### The inner product, and why it is not weighted by B again

**The design-space inner product used is the plain Euclidean one on the
assembled nodal design coefficients, for both the normalisation and the
projection.** This is the crux of the test: an inconsistency here silently
invalidates it.

The reasoning: both drivers call
`design%convert_to_directional_derivative(sensitivities)` before handing the
field to this harness, and that routine post-multiplies the adjoint's L2 Riesz
representative by the mass matrix (`col2(vec, coef%B)`, see
`sources/design/design_types/design_brinkman.f90`, added in commit `f870a46`
"Directional derivative vs gradient (#383)"). So what arrives here is already
`g = B g_L2`: the vector of partial derivatives with respect to the *nodal
coefficients*, not a function on the domain. Those coefficients are exactly
what the finite difference perturbs, so

    <g, s>_2 = s^T B g_L2 = ∫ g_L2 s dΩ

— the Euclidean pairing on coefficients **is** the B-weighted L2 pairing of
the underlying functions, expressed in the variables being perturbed. Applying
B a second time would count the mass matrix twice and is precisely the
inconsistency to avoid. (Note `project_sensitivity`, the *other* scaling added
in `f870a46`, multiplies by the scalar average mass `avg_B` and exists only to
stop MMA producing lumpy designs on non-uniform meshes; it is a deliberate
change of inner product for the optimiser and is not part of this test.)

Two further details make it exact rather than approximately right:

- the direction is built from the **assembled** gradient
  (`gs_h%op(..., GS_OP_ADD)`), so it is single-valued on shared dofs. A
  multi-valued direction would not be a perturbation of any real design
  variable;
- the projection pairs the *unassembled* per-copy sensitivities with that
  single-valued direction. Since
  `Σ_j g_j s_j = Σ_I s_I Σ_{j ∈ copies(I)} g_j`,
  this is the assembled Euclidean inner product without ever dividing by a
  multiplicity — and for a one-hot direction it reduces exactly to the
  assembled derivative at the single dof, which is what `dof` mode has always
  compared against. The norm, by contrast, *does* weight by the inverse
  multiplicity, so each design variable is counted once rather than once per
  element touching it.

The normalisation is itself a free scaling — any non-zero multiple of `g`
would do. What is load-bearing is that `<g,s>` uses exactly the same `s` that
is added to the design, which it does by construction: `s` is built once and
used for both. The run reports `||g||_2` and `<g,s>` side by side, and with a
consistent inner product they are the same number, so an inconsistency shows
up in the log rather than staying silent.

Currently, we have added tests for the following components:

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
  The finite-difference estimate converges at first order to a limit about
  0.6% above the adjoint sensitivity. That limit is a bias, not a floor:
  the forward run has not reached a steady state at `end_time`, while the
  steady adjoint assumes it has. Starting from rest doubles it to 1.3%; the
  fixed-timestep `viscous_dissipation.case` has 0.6% too.
- `viscous_dissipation_variable_dt_weighted.case` — the same case with the
  objective weighted by 1e4. The adjoint equations are linear, so its
  relative finite-difference error must equal that of the unweighted case.
  It fails if the adjoint sizes its time steps by the adjoint velocity, whose
  amplitude follows the weight, instead of by the primal velocity that
  convects it.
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
  fixed first step to keep that error small: `Re = 0.1` drives the forward
  run to a genuine steady state (the `steady` component's `tol = 1e-8`)
  well inside `end_time = 0.1`, so there is no unconverged, design-dependent
  tail for the missing cap to leave exposed.
- The guard against a variable timestep in an unsteady problem
  (`unsteady_variable_timestep.case`), and the same guard with `timestep`
  also missing (`unsteady_variable_timestep_without_timestep.case`), to
  confirm it fires on `case.time.variable_timestep` alone and does not
  depend on anything else being wrong with the case first. Unlike the case
  above, this one is not about Neko's own validation: the unsteady adjoint's
  checkpoint-based state recovery replays the forward run's states one step
  at a time and assumes every step had the same `dt`, so `simulation.f90`
  rejects `case.time.variable_timestep` for any unsteady problem outright,
  regardless of what Neko itself would allow. Both cases run through `ctest`
  — a separate loop from `test_list`, since a passing run here is a failing
  test — with `PASS_REGULAR_EXPRESSION` set to the exact error message, so
  the test is specifically that error and not any crash that happens to
  return a non-zero exit code.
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
  the domain boundary, and the probed variable lies `0.015` inside it. With
  the sensitivity unmasked the error was `-6.24e-2`; masked it is `+1.13e-5`.
  The driver probes the variable with the largest |sensitivity|, today number
  1259 at `y = 0.2155`: `0.0155` inside the mask's `y = 0.2` boundary, so
  within the filter radius (`0.05`) of the region outside it. The test guards
  the mask only while its probe stays that close to the boundary. Whenever the
  case or the driver's probe selection changes, confirm again that the test
  fails with the mask removed from `update_sensitivity`.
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
- `scalar_mixing_objective_t`, unsteady from rest
  (`unsteady_scalar_mixing_levels.case`) — 20 steps of `1e-3` at time order 1
  and polynomial order 3, without over-integration, the flow starting at rest
  and the same block of scalar, with 4 states in RAM, so that the adjoint also
  recomputes states from disk. The initial velocity is zero, so its sample adds
  nothing, and the case isolates the time levels of the adjoint scalar: the
  coupling term reads the scalar of state `m - 1` and the adjoint scalar is
  advected with the velocity of state `m + 1`. The error at the smallest
  perturbation is `-3.85e-5`, first-order truncation (`-3.83e-4` at `1e-3`),
  and the tolerance is `1e-4`. With the coupling term on the restored scalar of
  state `m` the error was `-1.71e-2`, and with the adjoint scalar advected with
  the restored velocity of state `m` `-4.06e-3`.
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
  `+1.62` (steady) and `+74.7` (unsteady, where the probed sensitivity even
  had the wrong sign); with the gradient of the value it is `+4.5e-4` and
  `-2.8e-5`, the latter first-order truncation. The tolerances, `1e-2` (the
  smallest-perturbation tolerance `viscous_dissipation.case` had before its
  `end_time` was raised to 5.0) and
  `1e-3`, lie between the two. Whenever
  the cases or the driver's probe selection change, confirm again that both
  fail with the masked full weak Laplacian as the forcing.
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
rest are opt-in (`NEKO_TOP_RUN_SENSITIVITY_REGRESSION=1`), since each takes
minutes to half an hour.

## Adding New Tests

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
   from the per-perturbation `error` output using the rule above, not by
   guessing.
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
