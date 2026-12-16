#!/usr/bin/env bash
# Run the three wall-bounded viscous-dissipation cases of the (rho, mu)
# scaling invariance test and compare them with check_scaling_invariance.py.
# usage: run_adjoint_scaling_invariance.sh <driver> <source_dir>
# The working directory is the test's build directory. Needs genmeshbox on
# PATH (the CTest command sets PATH to Neko's).
set -euo pipefail

if [[ $# -ne 2 ]]; then
    echo "Usage: $0 <driver> <source_dir>" >&2
    exit 2
fi
driver="$1"
src="$2"
export NEKO_LOG_FILE=neko.log
# The rows the checker expects are those the case files request; the
# environment overrides of the steps and the test-only injection would
# change them.
unset NEKO_TOP_FD_PERTURBATIONS NEKO_TOP_FD_GLOBAL_PERTURBATIONS \
    NEKO_TOP_FD_INJECT

# The three cases, in the order the checker expects: the reference
# (rho, mu) = (1, 0.01), the same physics with both scaled by s = 2.5, and
# a control with only rho scaled.
cases=(unsteady_viscous_dissipation_walls_scale_ref
       unsteady_viscous_dissipation_walls_scale_s
       unsteady_viscous_dissipation_walls_scale_control)

# A box with walls in y (non-periodic), 16 x 8 x 1 elements, the same
# element shape as the shared periodic box.
work=scaling_invariance
rm -rf "$work"
mkdir -p "$work/mesh"
(cd "$work/mesh" && genmeshbox 0 2 0 1 0 0.125 16 8 1 .false. .false. .true. \
    > genmeshbox.log)

# A driver that fails its own finite-difference check has written its rows
# before stopping, so the comparison is still made, and reported, before the
# test fails.
status=0
for c in "${cases[@]}"; do
    mkdir -p "$work/$c"
    cp "$work/mesh/box.nmsh" "$work/$c/boxwall.nmsh"
    cp "$src/$c.case" "$work/$c/"
    (cd "$work/$c" && "$driver" "$c.case" > stdout.log 2>&1) || {
        echo "Driver failed for $c; tail of its output:" >&2
        tail -n 30 "$work/$c/stdout.log" >&2
        status=1
    }
done

python3 -I "$src/check_scaling_invariance.py" "$work" "${cases[@]}" \
    || status=1
exit "$status"
