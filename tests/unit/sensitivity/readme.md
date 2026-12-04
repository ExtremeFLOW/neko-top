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
- `problem_tester.f90`: The generic driver. It auto-detects whether the case
  under test defines an objective or a constraint and drives
  `compute_sensitivity` accordingly — it does not need to change when a new
  case is added.
- `*.case`: One Neko case file per test, each exercising a single
  objective/constraint type. The `fd_test_tolerance` key under
  `optimization` (optional, JSON) overrides the default assertion tolerance
  — linear/state-independent functionals (e.g. the volume constraint) can use
  a tight round-off tolerance; PDE-coupled objectives need a looser one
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
  variable, registers one CTest per case file.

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
- `brinkman_dissipation_rejection` — checks the invalid mixed-dealias
  configuration directly through Neko's pFUnit error-redirection fixture. A
  mixed setting has no value its sensitivity is the gradient of, so the
  objective must raise `neko_error`; pFUnit consumes that expected exception
  as a successful test.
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
  tolerance `viscous_dissipation.case` had before its `end_time` was raised
  to 5.0) and `1e-3`, lie between the two. Whenever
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

The higher-order, higher-Reynolds-number (and more tightly converged)
versions of these and other cases (`dissipation`, `dissipation_weights`,
`passive_scalar`, unsteady variants) live in `tests/regression/sensitivity/`
instead. There the unsteady cases take seconds and run in a local `ctest`
without opt-in, though no CI workflow runs them; the rest are opt-in
(`NEKO_TOP_RUN_SENSITIVITY_REGRESSION=1`), since each takes minutes to half
an hour.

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
   handles any single objective or single constraint automatically.
