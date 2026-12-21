"""Check the (rho, mu) -> (s rho, s mu) invariance of the adjoint sensitivity.

usage: check_scaling_invariance.py <work_dir> <ref> <scaled> <control>

Each run <name> is read from <work_dir>/<name>/: its case file <name>.case
and the finite-difference check's FD_check_<name>.csv.

What is invariant, and what scales by s
---------------------------------------
The incompressible momentum equation with constant rho and mu,
    rho (du/dt + u.grad u + chi u) = -grad p + mu lap u + f,
(the Brinkman term acts per unit mass) is mapped onto itself by
    (rho, mu) -> (s rho, s mu),  p -> s p,  u unchanged,
for any s > 0. The velocity, and so the viscous-dissipation integrand
mu |grad u|^2 / 2 apart from its factor mu, is the same in both runs. Hence,
for the objective F = viscous_dissipation (proportional to mu):
  * F, at the baseline design and at every perturbed design, scales by s;
  * the adjoint sensitivity dF/dx scales by s: the adjoint of the scaled
    problem is the adjoint of the original one with every explicit source
    multiplied by s, that is, the adjoint variable (rho * lambda in the
    code) is the unscaled one, and dF/dx = u_adj . (B u) * (design weight)
    carries no further factor.
This holds term by term only if every explicit adjoint term carries exactly
one rho per unit of rho used by the implicit operator: the objective forcing,
the Brinkman adjoint term, the adjoint advection and the curl-curl load
(mu/rho) K p_dag (Neko #2907 moved the multiplication by rho out of makeabf
into the adjoint step). A rho factor missing from, or extra in, any of them
makes the adjoint inhomogeneous in s and breaks the identity. The
finite-difference check cannot be relied on to see this on the curl-curl
load: at the single smallest step the historical check asserted on, the
bias it causes is cancelled by the truncation error of the one-sided
difference. The identity does not depend on the finite difference.

What is read
------------
The finite-difference check perturbs the design along the directions the
case lists in optimization.fd_test_directions (void, solid, gradient, local;
see tests/unit/sensitivity/readme.md), with the steps of
optimization.fd_test_perturbations (local) and
optimization.fd_test_global_perturbations (the others). Each case must list
all three keys, so that the rows expected in the CSV file are those the case
requests. Per row the file holds the signed step, the functional at the
baseline (F0) and at the perturbed design (F), the analytic directional
derivative D = sum_j s_j d_j (pairing, signed as the step) and its
normaliser N (scale). None of these depends on the finite difference itself.

Quantities compared (deviation of run b from s * run a)
-------------------------------------------------------
  F      F0 and F at every step of every direction, relative to |s F_a|
         (forward solves only);
  dF/dx  the pairing D of every direction, relative to s N_a, the normaliser
         the finite-difference check divides its own error by
         (fd_pair_direction in tests/shared/sensitivity.f90): |D| for local
         and gradient (whose terms have one sign), so that local is the
         relative deviation of the sensitivity of one design node that this
         test compared before the directions existed; and max(S, max_j |s_j|)
         for void and solid, whose pairings may cancel, with
         S = sum_j |s_j d_j|;
  N      the normaliser itself, relative to s N_a. For local and gradient
         it is |D| and repeats the pairing check; for void and solid it
         checks S, the sum of the magnitudes, which a cancelling pairing
         does not.
The scaled design directions are those of the reference: void and solid do
not depend on the sensitivity; local takes the node of the largest |s_j|,
which a positive scale leaves in place; and gradient takes its sign c_g and
its support from comparing the sums of a^2 / copies (a = sigma s) over the
two signs, sizes that a positive scale multiplies alike. Every direction is
normalised to a largest entry of one.

Bounds and measurements
-----------------------
Bounds, from the deviations measured on this branch before the directions
existed (1 rank, CPU, dp, this mesh and these parameters, s = 2.5; F along
the local steps, dF/dx at the local node), with the pressure solver then
stopping at an absolute residual of 1e-12, and from round-off:
  F      measured 5.9e-15, about 30 epsilon after 20 steps. The solvers stop at
         an absolute residual (1e-15 for the pressure, 1e-16 for the velocity)
         on fields of order one, which bounds what a different rescaling of
         the right-hand side can change: bound 1e-11.
  dF/dx  measured 3.5e-12. The adjoint solves stop at their own tolerances,
         which act on a differently scaled residual in the scaled run; the
         measured few 1e-12 is attributed to that stopping error. Bound
         1e-10, about 30 times the measurement.
  N      the same bound as dF/dx: it is made of the same sensitivities.
The three cases set the absolute tolerance of the pressure solver to 1e-15.
At 1e-12 the exact time transpose of the adjoint (the default of
case.adjoint_fluid.time_transpose) misses the dF/dx and N bounds through
the stopping error of the pressure solver, by up to 2.9e-10 (void). This is
shown by measurement only; the mechanism has not been established. The
reverse transpose stays under the bounds at 1e-12: dF/dx 3.9e-11 (void),
3.2e-12 (solid), 2.1e-12 (gradient), 3.5e-12 (local).
Measured at 1e-15 with the directions of #649 (same build and machine; the
exact values reproduced to the printed digits by two runs), F the largest
deviation over all rows:
  exact   F 8.4e-16;
          dF/dx 1.7e-13 (void), 6.6e-14 (solid), 6.8e-14 (gradient),
          4.9e-14 (local);
          N 2.9e-14 (void), and for the others the dF/dx values.
          Void, which also moves the fluid where the sensitivity is small,
          has the smallest margin under the bound, a factor of about 600.
  reverse F 8.4e-16;
          dF/dx 2.5e-14 (void), 3.2e-14 (solid), 2.7e-14 (gradient),
          2.8e-14 (local);
          N 1.7e-14 (void), and for the others the dF/dx values.
  control dF/dx 0.24 (void), 0.57 (solid, gradient and local); F 0.57.
  time    82 to 88 s for the whole test, against its ctest TIMEOUT of 300.
A wrong rho factor is not a round-off effect: it changes the adjoint by a
relative amount of the order of (s - 1) times the share of that term, and is
seen as O(1e-4) or more. The bounds are set from the branch, not from any
defect, and sit more than three orders below the deviation of such a defect
on this case. Measured on two mutants of the adjoint step, every direction
fails both its dF/dx and its N bound:
  rho removed from the explicit adjoint load (the field_opcolv before
  makeabf): dF/dx 0.26 to 0.55, N 0.51 to 0.56;
  an extra factor rho on the curl-curl load: dF/dx 1.7e-4 (local) to
  5.8e-4 (void), N 3.0e-5 (void) to 2.3e-4.
F then fails along gradient only (7.5e-5 and 5.6e-8), whose weights are
built from the sensitivity; local kept its node, and along the other
directions F keeps its round-off value.
Guards against a vacuous pass: every run logs every row its case requests,
with one baseline F0 and one pairing and normaliser per direction, and the
three cases request the same directions and steps. The normaliser of every
direction must be above MIN_SENS; for void and solid it is at least
max_j |s_j|, so there this only repeats the check on local and cannot see
an empty void or solid comparison. What does is the control run (only rho
scaled, so nu changes), which must differ from s * reference by more than
1e-2 in the pairing of every direction.
"""
import csv
import json
import sys

S = 2.5
BOUND_F = 1e-11
BOUND_SENS = 1e-10
MIN_SENS = 1e-6
MIN_CONTROL_DEVIATION = 1e-2
# Agreement of a logged step with the requested one: the CSV holds 17
# significant digits.
STEP_RTOL = 1e-12

HEADER = ["direction", "perturbation", "F0", "F", "pairing", "scale",
          "dFdx", "error", "error_extrapolated", "error_extrapolated3"]
# Identifiers of the directions, as FD_DIR_* in tests/shared/fd_directions.f90.
DIRECTION_IDS = {"void": 1, "solid": 2, "gradient": 3, "local": 4}
DIRECTION_NAMES = {v: k for k, v in DIRECTION_IDS.items()}
LOCAL = DIRECTION_IDS["local"]


def fail(message):
    sys.exit(f"FAIL: {message}")


def requested_rows(work, name):
    """The directions the case requests, each with its descending ladder."""
    path = f"{work}/{name}/{name}.case"
    with open(path) as f:
        opt = json.load(f)["optimization"]
    keys = ["fd_test_directions", "fd_test_perturbations",
            "fd_test_global_perturbations"]
    missing = [k for k in keys if k not in opt]
    if missing:
        fail(f"{path} must list optimization.{', optimization.'.join(missing)}"
             " so that the rows to expect are known")
    names = [n.strip().lower() for n in opt["fd_test_directions"]]
    unknown = [n for n in names if n not in DIRECTION_IDS]
    if unknown or not names:
        fail(f"{path}: fd_test_directions {names} is not a non-empty subset "
             f"of {list(DIRECTION_IDS)}")
    ladders = {}
    for n in names:
        key = "fd_test_perturbations" if n == "local" \
            else "fd_test_global_perturbations"
        ladders[DIRECTION_IDS[n]] = sorted(map(float, opt[key]), reverse=True)
    return dict(sorted(ladders.items()))


def read_run(work, name):
    """Return the ladders the case requests, and of each of its directions
    (F0s, Fs, pairing, scale)."""
    ladders = requested_rows(work, name)
    path = f"{work}/{name}/FD_check_{name}.csv"
    try:
        with open(path, newline="") as f:
            rows = list(csv.reader(f))
    except OSError as e:
        fail(f"cannot read {path}: {e}")
    if not rows or rows[0] != HEADER:
        fail(f"unexpected header {rows[0] if rows else None} in {path}")
    data = []
    for i, r in enumerate(rows[1:], start=2):
        if len(r) != len(HEADER):
            fail(f"{path}, line {i}: {len(r)} fields, expected "
                 f"{len(HEADER)}")
        try:
            data.append([float(x) for x in r])
        except ValueError as e:
            fail(f"{path}, line {i}: {e}")
    n_expected = sum(len(v) for v in ladders.values())
    if len(data) != n_expected:
        fail(f"{path} has {len(data)} rows, expected {n_expected} "
             f"(the directions and steps its case requests)")

    run = {}
    i = 0
    for k, ladder in ladders.items():
        block = data[i:i + len(ladder)]
        i += len(ladder)
        label = f"{path}, direction {DIRECTION_NAMES[k]}"
        if any(int(r[0]) != k for r in block):
            fail(f"{label}: rows are not those of direction {k}")
        for r, h in zip(block, ladder):
            if abs(abs(r[1]) - h) > STEP_RTOL * h:
                fail(f"{label}: step {r[1]!r} where the case requests "
                     f"magnitude {h!r}")
        pairings = {r[4] for r in block}
        scales = {r[5] for r in block}
        if len(pairings) != 1 or len(scales) != 1:
            fail(f"{label}: the pairing or the normaliser varies between "
                 "the rows of one direction")
        run[k] = ([r[2] for r in block], [r[3] for r in block],
                  block[0][4], block[0][5])
    if len({f0 for d in run.values() for f0 in d[0]}) != 1:
        fail(f"{path}: the baseline F0 varies between rows")
    return ladders, run


def rel_dev(b, a, norm):
    return abs(b - S * a) / (S * norm)


def compare(a, b):
    """Largest F deviation, and per direction the pairing and normaliser
    deviations, of b."""
    dev_f = 0.0
    dev_d = {}
    dev_n = {}
    for k in a:
        f0_a, f_a, d_a, n_a = a[k]
        f0_b, f_b, d_b, n_b = b[k]
        for x, y in zip(f0_a + f_a, f0_b + f_b):
            dev_f = max(dev_f, rel_dev(y, x, abs(x)))
        dev_d[k] = rel_dev(d_b, d_a, n_a)
        dev_n[k] = rel_dev(n_b, n_a, n_a)
    return dev_f, dev_d, dev_n


def main():
    work, ref, scaled, control = sys.argv[1:5]
    ladders_a, run_a = read_run(work, ref)
    ladders_b, run_b = read_run(work, scaled)
    ladders_c, run_c = read_run(work, control)
    if not ladders_a == ladders_b == ladders_c:
        fail("the three cases request different directions or steps: "
             f"{ref} {ladders_a}, {scaled} {ladders_b}, "
             f"{control} {ladders_c}")

    dev_f, dev_d, dev_n = compare(run_a, run_b)
    dev_f_c, dev_d_c, _ = compare(run_a, run_c)

    f0 = run_a[next(iter(run_a))][0][0]
    print(f"F0, reference                    = {f0:.15e}")
    for k in run_a:
        name = DIRECTION_NAMES[k]
        print(f"{name:8s} pairing: reference {run_a[k][2]:.15e}, scaled "
              f"{run_b[k][2]:.15e} (s * reference {S * run_a[k][2]:.15e}), "
              f"normaliser {run_a[k][3]:.6e}")
    print(f"scaled vs s*ref:  F deviation    = {dev_f:.3e} (bound {BOUND_F:g})")
    for k in run_a:
        print(f"scaled vs s*ref:  {DIRECTION_NAMES[k]:8s} pairing deviation"
              f" = {dev_d[k]:.3e} (bound {BOUND_SENS:g})")
    for k in run_a:
        print(f"scaled vs s*ref:  {DIRECTION_NAMES[k]:8s} normaliser "
              f"deviation = {dev_n[k]:.3e} (bound {BOUND_SENS:g})")
    for k in run_a:
        print(f"control (rho only): {DIRECTION_NAMES[k]:8s} pairing deviation"
              f" = {dev_d_c[k]:.3e} (must exceed {MIN_CONTROL_DEVIATION:g})")
    print(f"control (rho only): F deviation  = {dev_f_c:.3e}")

    failures = []
    for k in run_a:
        if not run_a[k][3] > MIN_SENS:
            failures.append(f"normaliser of {DIRECTION_NAMES[k]} "
                            f"{run_a[k][3]:.3e} is not above {MIN_SENS:g}: "
                            "nothing to compare")
    if not abs(f0) > 0.0:
        failures.append("the objective is zero")
    if not dev_f <= BOUND_F:
        failures.append(f"objective not scale-invariant: {dev_f:.3e}")
    for k in run_a:
        if not dev_d[k] <= BOUND_SENS:
            failures.append(f"adjoint sensitivity along "
                            f"{DIRECTION_NAMES[k]} not (rho, mu)-scale "
                            f"invariant: {dev_d[k]:.3e} > {BOUND_SENS:g}")
        if not dev_n[k] <= BOUND_SENS:
            failures.append(f"normaliser of {DIRECTION_NAMES[k]} not "
                            f"(rho, mu)-scale invariant: {dev_n[k]:.3e} > "
                            f"{BOUND_SENS:g}")
        if not dev_d_c[k] > MIN_CONTROL_DEVIATION:
            failures.append(f"control run did not change the sensitivity "
                            f"along {DIRECTION_NAMES[k]}: the test cannot "
                            "tell scaled from unscaled physics there")
    if failures:
        fail("; ".join(failures))
    print("PASS: sensitivity and objective are (rho, mu)-scale invariant")


if __name__ == "__main__":
    main()
