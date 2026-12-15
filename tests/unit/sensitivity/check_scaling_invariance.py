"""Check the (rho, mu) -> (s rho, s mu) invariance of the adjoint sensitivity.

usage: check_scaling_invariance.py <work_dir> <ref> <scaled> <control>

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
makes the adjoint inhomogeneous in s and breaks the identity. The usual
finite-difference check cannot see this on the curl-curl load: the bias it
causes is cancelled by the truncation error of a one-sided difference at a
single perturbation. The identity does not depend on the finite difference.

Quantities compared (relative deviation of run b from s * run a):
  F      at every perturbation of the sweep (forward solves only),
  dF/dx  the analytic sensitivity at the probe dof, recovered from the log as
         dFdx / (1 + error), since error = (dFdx - target) / |target|
         with target > 0.

Bounds, from the measured deviations of this branch (1 rank, CPU, dp, this
mesh and these parameters, s = 2.5) and from round-off:
  F      measured 5.9e-15, about 30 epsilon after 20 steps. The solvers stop at
         an absolute residual of 1e-12 (pressure) and 1e-16 (velocity) on
         fields of order one, which bounds what a different rescaling of the
         right-hand side can change: bound 1e-11.
  dF/dx  measured 3.5e-12. The adjoint solves stop at their own tolerances,
         which act on a differently scaled residual in the scaled run; the
         measured few 1e-12 is attributed to that stopping error. Bound
         1e-10, about 30 times the measurement.
A wrong rho factor is not a round-off effect: it changes the adjoint by a
relative amount of the order of (s - 1) times the share of that term, and is
seen as O(1e-4) or more. The bounds are set from the branch, not from any
defect, and sit more than three orders below the deviation of such a defect
on this
case (1.7e-4 for an extra factor rho on the curl-curl load).
Guards against a vacuous pass: the sensitivity is non-zero, the control run
(only rho scaled, so nu changes) must differ from s * reference by more than
1e-2 (it differs by 0.57), and every run must log the full sweep.
"""
import csv
import sys

S = 2.5
N_SWEEP = 8
BOUND_F = 1e-11
BOUND_SENS = 1e-10
MIN_SENS = 1e-6
MIN_CONTROL_DEVIATION = 1e-2


def read_run(work, name):
    path = f"{work}/{name}/FD_check_{name}.csv"
    with open(path, newline="") as f:
        rows = list(csv.reader(f))
    header, data = rows[0], [[float(x) for x in r] for r in rows[1:]]
    if header != ["perturbation", "F", "dFdx", "error"]:
        sys.exit(f"FAIL: unexpected header {header} in {path}")
    if len(data) != N_SWEEP:
        sys.exit(f"FAIL: {path} has {len(data)} rows, expected {N_SWEEP}")
    f_vals = [r[1] for r in data]
    # The sweep is ordered by decreasing perturbation; use the smallest one.
    last = data[-1]
    sens = last[2] / (1.0 + last[3])
    return f_vals, sens


def rel_dev(b, a):
    return abs(b - S * a) / abs(S * a)


def main():
    work, ref, scaled, control = sys.argv[1:5]
    f_a, s_a = read_run(work, ref)
    f_b, s_b = read_run(work, scaled)
    f_c, s_c = read_run(work, control)

    dev_f = max(rel_dev(y, x) for x, y in zip(f_a, f_b))
    dev_s = rel_dev(s_b, s_a)
    dev_f_c = max(rel_dev(y, x) for x, y in zip(f_a, f_c))
    dev_s_c = rel_dev(s_c, s_a)

    print(f"reference sensitivity            = {s_a:.15e}")
    print(f"scaled    sensitivity            = {s_b:.15e}"
          f"  (s * reference = {S * s_a:.15e})")
    print(f"max |F|, reference               = {max(map(abs, f_a)):.6e}")
    print(f"scaled vs s*ref:  F deviation    = {dev_f:.3e} (bound {BOUND_F:g})")
    print(f"scaled vs s*ref:  sens deviation = {dev_s:.3e} "
          f"(bound {BOUND_SENS:g})")
    print(f"control (rho only) F deviation   = {dev_f_c:.3e}, "
          f"sens deviation = {dev_s_c:.3e} (must exceed "
          f"{MIN_CONTROL_DEVIATION:g})")

    failures = []
    if not abs(s_a) > MIN_SENS:
        failures.append(f"reference sensitivity {s_a:.3e} is not above "
                        f"{MIN_SENS:g}: nothing to compare")
    if not max(map(abs, f_a)) > 0.0:
        failures.append("the objective is zero")
    if not dev_f <= BOUND_F:
        failures.append(f"objective not scale-invariant: {dev_f:.3e}")
    if not dev_s <= BOUND_SENS:
        failures.append("adjoint sensitivity not (rho, mu)-scale "
                        f"invariant: {dev_s:.3e} > {BOUND_SENS:g}")
    if not dev_s_c > MIN_CONTROL_DEVIATION:
        failures.append("control run did not change the sensitivity: the "
                        "test cannot tell scaled from unscaled physics")
    if failures:
        sys.exit("FAIL: " + "; ".join(failures))
    print("PASS: sensitivity and objective are (rho, mu)-scale invariant")


if __name__ == "__main__":
    main()
