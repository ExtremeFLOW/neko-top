# Objective time-window tests

These tests check that an objective's reported value depends only on the time
window it is accumulated over, and not on how long the simulation happens to
run. They replace the former `examples/time_test`, which covered the same
matrix but could only be inspected by hand. Two steady cases share the mesh
and the inflow, and check what the `steady` simulation component reports
about an unconverged scalar.

The tests are tagged as `unit`, so they are mandatory for CI to pass. Together
they take about 6 s.

## Common files

- `prepare.sh`: builds the box mesh (`genmeshbox`), a short channel with all
  six boundary faces exposed as separate zones.
- `objectives_user.f90`: the user-defined velocity and scalar inflow, used
  by every case here.
- `time_window_tester.f90`: the driver of the time-window tests. It runs the
  case once per entry in `optimization.time_window_test.end_times` and
  compares the objective values across those runs and, optionally, against
  each other within a run. It only takes unsteady problems.
- `steady_tester.f90`: the driver of the steady cases. It runs the case once
  as a steady problem and checks nothing itself; `check_steady_log.cmake`
  reads the log it leaves.
- `step_count.pf`: the pFUnit test for `end_time_step_count` alone, which
  checks where a run stops rather than what its objectives report.
- `adjoint_sample_steps.pf`: the pFUnit test for `adjoint_sample_steps`
  alone, which checks the steps at which the adjoint samples an objective.
- `adjoint_step_time.pf`: the pFUnit test for `adjoint_step_time` alone,
  which checks the time at which the adjoint takes each of its steps.

Only the objectives declared in the case file are checked. `problem_t` appends
an internal augmented-Lagrangian objective of its own, which the driver skips.

The drivers call `problem_t%compute` and never `compute_sensitivity`, so no
adjoint is solved. That is what keeps these affordable as unit tests. The two
exceptions are `adjoint_sample_steps` and `adjoint_step_time`, below, each of
which solves a single adjoint of a ten-step run with its own driver.

## The scalar setup, restored from the example

`examples/time_test` drove a paraboloid velocity profile into the duct
carrying two species split either side of a smooth interface, let them leave
through the outlet with every other face insulated and no-slip, and measured
mixing over a zone at the far end. The point was the first iteration of an
optimization: a clear split entering, still a clear split leaving, the design
having done nothing yet.

The conversion to unit tests had no user module to carry either profile, so it
substituted a uniform velocity plug, a zero-flux condition on **all six**
faces for the scalar, a `point_zone` initial blob, and an unmasked objective.
That is a different problem — a conserved blob being stirred, whose only route
to a steady state is slow diffusion, measured over the whole domain.

All four cases here now run the original setup, held in
`objectives_user.f90`. Each driver registers it on `sim%neko_case%user` before
`sim%init`, which works because `user_intf_init` only substitutes its own
defaults for pointers still null. No `makeneko` is involved.

- **Velocity:** `user_velocity` on the inlet, `36 y(y-1) z(z-1)`. The shape is
  matched to the duct: it vanishes on all four walls, so it agrees with the
  no-slip condition applied there, where a uniform plug is discontinuous at
  the inlet edges. The factor 36 makes the mean one, so the duct carries unit
  flow rate — the same as the plug it replaces. Its peak is 2.25, but the CFL
  only moves from 0.29 to 0.36, since the plug had the steeper near-wall
  gradients.
- **Scalar:** `user_dirichlet` on the inlet, zero-flux Neumann on the other
  five zones, and the same profile as the initial condition so no run opens
  with a transient it then has to sit through.
- **Objective:** `scalar_mixing` masked to `outlet_region`, the equivalent of
  the example's `objective_domain`.

The split uses a logistic profile in `z`, as the example did, but with a
steepness of 20 rather than 200. The example ran 32x8x8 at polynomial order 5;
these tests run 12x6x6 at order 3, nineteen points across the split, where 200
would still be close to a step function and would ring. (The mesh was raised
from 8x4x4/thirteen points when the time-window cases moved to the regime of
`examples/unsteady_mixer`, `Re = 200` and `Pe = 1000` with `dt = 0.005` and
`f_max = 100`, for the sharper advected front `Pe = 1000` produces — a
reasoned margin, not a swept minimum.)

For that profile a completely unmixed scalar gives a `scalar_mixing` objective
of `0.1000`, and a uniformly mixed one gives `0`. The time-window cases
report about `0.099` at the outlet — the split fully intact, since the flow
has barely developed.

## `time_window_run_length`

The regression guard. Every objective is given the closed window
`[0.02, 0.04]`, which lies inside both runs, so each objective measures the
same interval whether the run stops at `t = 0.05` or continues to `t = 0.1`.
The values must therefore be identical.

This is the property that was broken before: accumulation was normalised by
the *simulation's* window rather than the objective's own, so doubling the run
halved every windowed objective. Against that code all three objectives fail
here with a relative difference of exactly `0.5` — re-checked after the
scalar setup was restored, by putting the old normalisation back into
`functional_accumulate_value` and rerunning. The property is independent of
what the objectives are worth, so the restored physics neither strengthens
nor weakens this guard.

The tolerance is `1e-9`. Two independent runs of the same case agree to about
`1e-11` — the residual is the iterative solvers, not the windowing — so this
leaves ample headroom while staying far below the factor of two a
normalisation regression would produce.

## `time_window_equivalence`

The semantic check, covering the four ways a window can be written. The
objectives are read as consecutive pairs, each pair selecting the same samples
by different means:

| pair | objective            | first form        | second form                                     |
| ---- | -------------------- | ----------------- | ----------------------------------------------- |
| 1    | viscous dissipation  | `end_time` only   | the same window written out in full             |
| 2    | Brinkman dissipation | no window at all  | an explicit `start_time` of zero                |
| 3    | scalar mixing        | `start_time` only | a closed window running past the end of the run |

Pair 3 also exercises a window clipped by the end of the run: its `end_time`
of `0.06` is deliberately beyond the run's own `end_time` of `0.05`.

Note that this test cannot catch a normalisation error on its own — every
objective in a single run shares the same divisor, so a global rescaling
cancels out of a within-run comparison. It passes against the pre-fix code.
`time_window_run_length` is what guards that; this one pins down what each
window form means.

## `end_time_step_count`

The run-length guard. It runs `time_window_run_length.case`, whose
`end_time = 0.05` lies on a step boundary for its `dt = 0.005`, once through
each branch of `problem_t%compute`, and requires each run to take exactly ten
steps and stop at `t = 0.05`. Its pFUnit test, `step_count.pf`, checks nothing
but where the runs stop, and refuses a case whose
`end_time` is not on a step boundary, since only there does the check bite. It
costs under a second.

This is the property that was broken before. The time accumulated after ten
steps is `0.049999999999999996`, and the unsteady path's loop compared it
against `end_time` with no tolerance, so it took an eleventh step. The steady
path already stopped through `time_state_t%is_done`, which allows for that
round-off, so the two paths disagreed by a step. Against that code the test
fails with

```
The unsteady run took 11 steps to t =  0.550000000000000E-01 instead of 10 to t =  0.500000000000000E-01
```

while the steady run passes. Both paths are reported before the test fails,
so a regression in either is named.

## `adjoint_sample_steps`

The sample-step guard. The adjoint must accumulate an objective's
sensitivity, and gate its forcing, at exactly the steps the forward run
sampled the objective at. The test runs `time_window_run_length.case` moved
to `start_time = 0.0125`, off the grid of its `dt = 0.005`, for ten steps,
once forward and once backward. Its pFUnit test, `adjoint_sample_steps.pf`,
adds three objectives of its own that do nothing but record the steps they
are sampled at, and the time of every sample. Their windows hold the first
two steps, steps 5 to 7 and the last three steps, with every boundary half a
step from a sample. On the forward run each window must hold the steps whose
time `start_time + n * dt` lies in it, and the adjoint must sample exactly
those. It costs about a second.

An adjoint sample is labelled by the forward state it consumes, the step
`time%tstep` of the time state the problem passes with the sample, not by the
number of adjoint steps taken. The exact transpose of the time scheme, the
default, samples a state after the adjoint step over the forward step that
reached it, and the reverse replay before that step, so a count of adjoint
steps is one step off in the first. The test checks each label against the
adjoint steps taken, `n_timesteps` less the adjoint's own `tstep`: the label
of a sensitivity sample must be that number, plus one in the exact transpose,
which samples after its step, and the label of a forcing gate, which comes
before the step in both, must be that number. Each run also asserts, with
`check_time_transpose` of `time_transpose_check.f90`, which
`adjoint_step_time` shares, that the time transpose in effect, read from
`exact_adjoint`, is the one the environment variable `TIME_TRANSPOSE` names
(`exact` if unset), so a reverse twin that ran the exact transpose fails.
The test is registered for both:
`adjoint_sample_steps` runs the case as it is, and
`adjoint_sample_steps_reverse` runs the same binary on a copy with
`case.adjoint_fluid.time_transpose` set to `"reverse"`, written to
`time_transpose_reverse/` in this directory of the build tree at configure
time.

This is the property that was broken before. The adjoint took the time of a
sample to be the length of the run less its own time, which starts at
`start_time`, so it gated a sample at `t` as if it were at
`t - 2 * start_time`, four steps early here. Against that code the test fails
with

```
The adjoint sampled window 1 at steps 5 6 7, the forward run at 1 2
```

and it sampled the other two windows at step 10 and at no step. Counting the
adjoint's time in steps, but from zero rather than from `start_time`, still
fails, two and a half steps off: it samples the first window at steps 2 to 5.

A non-zero start time is what this test needs to tell the two apart. The
other way the old sample time went wrong, the round-off of a time summed over
a long run, is checked by `tests/unit/problem/sample_time.pf` instead, which
needs no simulation for its million steps.

The times are compared too, bit for bit: both runs must sample step `n`, held
by the window or not, at exactly `start_time + n * dt`. At the fixed time step
of this case the state recovery records the time of every sample counted in
steps, and the forward run takes the time of each sample from that record, and
the adjoint the time of each sample and of each step; with a variable time
step there is no time counted in steps, and all three take the time the
simulation sums. The objectives record the forward run's time where they
accumulate their value, and the adjoint's where it gates their forcing, which
it does at the time it accumulates their sensitivity at. Ten steps are far too
few for the round-off of a time summed step by step to move a sample across a
boundary half a step away, so the steps alone cannot tell such a time from one
counted in steps. With the forward run put back on the simulation's own summed
time the steps all pass, and the test fails at seven of the ten steps with

```
The forward run sampled step 2 at t =  2.25000000000000026E-02 instead of  2.24999999999999992E-02
```

## `adjoint_step_time`

The step-time guard. The adjoint must take each of its steps at the time of
the forward run, since that is the time everything in the step reads: the
window of a source term declared for the adjoint fluid, and a user-defined
source term or boundary condition that depends on time. The step over forward
step `n` is taken at the time that step started from. The test runs
`time_window_run_length.case` moved to `start_time = 0.0125` for ten steps,
once forward and once backward, as `adjoint_sample_steps` does. Its pFUnit
test, `adjoint_step_time.pf`, adds four source terms of its own to the
adjoint fluid, which add nothing and only record the steps they are computed
at. The window of the first holds every time, and it also records the time
of every step. The other three have the windows of `adjoint_sample_steps`.
Counted by the time a step starts from, these hold the first three steps,
steps 6 to 8 and the last two, again with every boundary half a step from
the start of a step. Each step must be taken at exactly
`start_time + (n - 1) * dt`, counted in steps as the forward run counts the
time of its samples, and each windowed source term must be computed over the
steps whose start time its window holds. It costs about a second.

`adjoint_step_time_reverse` runs it on the same copy of the case with the
reverse replay, as `adjoint_sample_steps_reverse` does.

This is the property that was broken before. The adjoint counted the time of
its steps in steps from zero rather than from `start_time`, so it took every
step at its time less `start_time`, two and a half steps early here. Against
that code the test fails at all ten steps, the first with

```
The adjoint stepped over forward step 1 at t =  0.00000000000000000E+00 instead of  1.25000000000000007E-02
```

and it computes the windowed source terms over steps 3 to 6, 8 to 10 and at
no step.

The objectives do not read this time. An objective gates its forcing by the
time of the sample the step consumes, which `adjoint_sample_steps` checks,
and gives the source term carrying the forcing a window holding every time
from zero on. Only a windowed or time-dependent term of the adjoint's own
reads it. A non-zero start time is what this test needs, as with a start at
zero the two ways of counting agree. It is also what a run restarted from a
checkpoint has, as it starts from the time of the checkpoint.

## `steady_scalar_unconverged` and `steady_scalar_unconverged_simtime`

The `steady` freeze trap, run on purpose.
`steady` freezes only the fluid, and with `scalar_coupled` off it freezes it on
the fluid's residuals alone, so a scalar objective can be evaluated on a scalar
that is still evolving. Nothing used to say so.

Both are steady problems (`"unsteady": false`), run once each by
`steady_tester`. The `steady` component belongs to steady problems only; an
unsteady problem that declares it stops at setup, which
`tests/unit/sensitivity/unsteady_steady_component.case` guards. The cases
declare no objectives, since the warnings are what is under test.

The settings are chosen for the fluid to converge quickly while the scalar
does not: `Re = 5`, so the fluid residual reaches the `tol` of `1e-6` by
`t = 1.29`; `Pe = 100`, so the scalar has no diffusion to settle it quickly;
`timestep = 0.01`, since `0.02` makes the scalar diverge at that `Pe`;
`f_max = 50`, keeping `chi * dt` at `0.5`; and the scalar solver at `1e-12`.

`steady_scalar_unconverged` runs to `end_time = 1.495`, under `tsteps` control
at every step. The fluid is frozen at `t = 1.29`, when the scalar residual is
still `1.5e-2`, and the run ends at `t = 1.5` with the scalar still far from
converged. `steady_scalar_unconverged_steady_log` then reads the log and
requires exactly one warning at the freeze and exactly one at the end of the
run, carrying the time of the component's last check, here the final step at
`t = 1.5`, and no report that the scalar converged. An exact count catches a
warning repeated every step, and the time catches an end-of-run warning
issued early.

`steady_scalar_unconverged_simtime` is the same trap under time-based compute
control: `compute_control` is `simulationtime` with a `compute_value` of
`0.1`, and `end_time` is moved off the step grid to `2.495`. The run ends at
`t = 2.5`, but the last check is at `t = 2.4`, since the scheduled `2.5` lies
past `end_time` and the controller skips it. The end-of-run report must
therefore come at `t = 2.4`. The fluid is frozen at `t = 1.6`, later than
under `tsteps`, because each increment then spans ten steps but is still
divided by one `dt`.

The expected counts are one of each warning and no converged report. Until
these cases were made steady problems, each was run twice, through the steady
and the unsteady path, and expected two of each. With those counts the checks
now fail (`FROZEN: found 1, expected 2`), as does the `simtime` check with the
end time moved to `2.5` (`AT_END: found 0, expected 1`).

All three checks were seen to fail when they were written. Against the code
before the warnings were added, the two `tsteps` checks report none of them.
With the end-of-run check moved to the first step after the freeze, the
end-of-run warning carries `t = 1.3` and the `steady_scalar_unconverged` check
fails, while the case itself still passes. The first version of the end-of-run
check predicted the next computation from the compute interval, which only
matches a `tsteps` schedule. Under `simulationtime` it saw a computation still
to come at `t = 2.4`, there was none, and no end-of-run report was issued at
all, so the `simtime` check failed. The check now asks the compute controller
itself.

The check is a separate test, `check_steady_log.cmake` run as a fixture of
the case's own test, because the warnings only exist in the log. The driver
has no handle on the simulation component that issues them.

## `steady_output_filename`

The `steady` component's output file. The case has three `steady`
components, run on the plain Neko-TOP driver (`sources/drivers/neko.f90`)
with a `tol` that none of them reaches in the six steps the run takes. Two
name their files in `output_filename`: `steady_first.csv`, with a row every
step, and `steady_second.csv`, with one every second step. The third names
none and writes every third step. `check_steady_output_filename.cmake` runs
the case and requires each file to hold exactly one header, so that it had a
single writer, and the rows of the component that named it, 6, 3 and 2. The
third file must be `steady_state_data.csv`, the default.

The run has a directory of its own, `steady_output_filename/` in the build
tree, since the other `steady` cases here write the default file too, and it
reads the mesh from the directory above. The files are removed before the
run, as the component appends to a file that already exists.

The check was seen to fail three ways. Against the code before
`output_filename` was added, the run itself aborts: the component had no
`name`, so a second one fails Neko's requirement that simulation components
have distinct names. With `name` read but `output_filename` still ignored,
both named files are missing and `steady_state_data.csv` holds three headers
and 11 rows. With the default changed, the default file is missing.

## Choosing window boundaries in new cases

Prefer a closed `end_time` strictly inside the run rather than exactly equal
to the run's own `end_time`. Objectives hand their window to the adjoint
forcing source terms, and `source_term_t`'s gate compares against the
accumulated simulation time with no tolerance, so a boundary landing exactly
on the final step can silently lose that step's forcing.

Keep every window boundary away from a step time, by roughly half a timestep.
The accumulation gate has a `1e-6 * dt` tolerance, so a boundary sitting on a
step is decided by round-off in the accumulated time rather than by the case
file. The simulation's own `end_time` no longer needs that care: a run stops
on a step-boundary `end_time` rather than one step past it, on both paths —
see `end_time_step_count` above.

To select the final step alone, set `start_time` to the simulation's
`end_time` and leave the objective's `end_time` unset. The run always overshoots
a non-boundary `end_time` by exactly one step, so that window holds one sample.

## Objective lifecycle

The pFUnit tests below share `objective_lifecycle.case`, the scalar setup
above with a `viscous_dissipation`, a `brinkman_dissipation` and two
`scalar_mixing` objectives, each with its weight given as an array. Nothing
is solved: the objectives are set up, initialised a second time, which frees
them first, and freed.

- `objective_weight_continuation`: each objective registers its weight with
  the continuation scheduler. A live objective must have it registered once,
  and a continuation step must reach it, also after the objective is set up
  anew through the factory. A freed one must have it registered no more.
  Before the fix a second initialisation registered the weight twice, and a
  freed objective left the scheduler pointing into it. Deregistering it in
  `free` without moving the registration after the construction, which frees
  the objective, leaves no weight registered at all.
- `objective_forcing_lifecycle`: each objective adds one adjoint forcing to
  the source terms of the adjoint fluid or scalar. A live objective must own
  exactly one, told apart by the forcing scale it points at, and a freed one
  none. The forcing must point at the weight of the objective too: one that
  copied it would miss the weight set once the objective is built, and every
  continuation step. Before the fix a second initialisation left two
  forcings, and a freed objective left one pointing at its deallocated
  forcing scale.
