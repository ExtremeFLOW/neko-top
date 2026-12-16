#!/usr/bin/env python3
"""Compare sensitivity `FD_check_*.csv` output against `reference_data/`.

Two modes, sharing one implementation of the comparison so the tolerances
cannot drift apart:

* **Sweep mode** (no ``--case``) -- glob every ``FD_check*.csv`` in the
  working directory, plot each against its reference and compare the ones
  that have a reference. This is what the manual ``run.sh`` drives. A case
  without a reference is plotted and skipped, because ``cases/`` holds more
  case files than are registered as ctest cases.

* **Gate mode** (``--case NAME``) -- examine exactly one CSV, the one the
  named case just wrote, and treat a **missing reference as a failure**.
  This is what ``run_sensitivity_regression_check.sh`` runs after its
  ``mpirun``, so that every registered ctest case is really gated on the
  recorded solution. The scoping matters: the registered cases share a
  single working directory (they hold ``RESOURCE_LOCK
  "sensitivity_regression_workspace"``), so CSVs from earlier cases are
  still lying around and an unscoped glob would make every case re-check
  every other case's output.

**File format.** The driver writes one header line and then one block of
rows per direction it checked (``tests/shared/sensitivity.f90``,
``fd_write_rows``): the direction identifier (1 ``void``, 2 ``solid``,
3 ``gradient``, 4 ``local``), the signed step, the functional at the
baseline and at the step, the pairing of the sensitivity with the
direction, the error normaliser, the difference quotient, the relative
error and its two- and three-point extrapolations. A file is refused, not
repaired, if any row is malformed, if a direction's rows are not one
contiguous block, or if the steps of a block do not descend: the last two
are what a second run appending to the file of the first looks like.

**Structure, compared exactly.** The two files must hold the same
directions, each with the same number of rows, at the same signed steps.
A direction block missing from or extra in either file, a missing or extra
row and a changed step are each a failure of their own.

Tolerances (both relative, per row, ``|cur - ref| / |ref + 1e-30|``, the
largest over the rows of one direction block):

* ``VALUE_TOL`` -- ``F0``, ``F``, ``pairing``, ``scale`` and ``dFdx``.
  Measured against the references at the time of writing of the
  four-column format, ``F`` agrees to <= 1.4e-14 and ``dFdx`` to
  <= 5.6e-7, the latter on ``viscous_dissipation`` whose reference was
  generated at a different rank count from the one the ctest lane uses.
  5e-6 sits near the geometric middle of that 5.6e-7 offset and the 7.9e-5
  shift a flipped ``case.numerics.dealias`` / ``optimization.design.dealias``
  produces: ~9x of headroom above the known offset, ~16x of margin below
  the smallest regression it must catch. ``F0`` is a value of ``F``;
  ``pairing`` and ``scale`` are sums of the analytic sensitivity, the
  counterpart of ``dFdx``, so all three take the same bound.

* ``ERROR_TOL`` -- the ``error`` column. It is a difference of differences
  (the relative gap between the finite-difference estimate and the
  analytic sensitivity) and so is far noisier than ``F``: the same sweep
  shows offsets up to 1.7e-3 against references generated under a
  different configuration, where ``F`` was bit-identical. Repeat runs of
  one case under one configuration are bit-identical in every column, so
  the residual risk is a configuration change, not jitter. 1e-2 clears the
  worst observed offset by ~6x while still catching a flipped
  ``dealias_forcing`` (-3.79e-5 -> -6.04e-5, 59%) or
  ``dealias_sensitivity`` (-> -4.23e-5, 12%) by 12x or better -- and those
  two flags move **only** this column, leaving ``F`` and ``dFdx``
  bit-identical, so without this check they are invisible to both this
  comparison and the driver's own assertion.

The two extrapolated columns are not compared. They are differences of
nearly equal errors, at the level of the solver's round-off, and the
driver asserts them itself against the case's tolerance.

The rows of the ``local`` direction are the rows of the single-point check
this format replaced (same node, same signed steps, same ``F``, ``dFdx``
and ``error``), and they are held to the same two tolerances in the same
form as before; what is new for them is the exact match of their steps and
the comparison of ``F0``, ``pairing`` and ``scale``.
"""

import argparse
import csv
import glob
import math
import os
import sys

#: Relative tolerance for the functional values and the analytic and
#: finite-difference slopes.
VALUE_TOL = 5e-6

#: Relative tolerance for the (much noisier) `error` column.
ERROR_TOL = 1e-2

#: Columns compared, and the tolerance each is held to.
TOLERANCES = (("F0", VALUE_TOL), ("F", VALUE_TOL), ("pairing", VALUE_TOL),
              ("scale", VALUE_TOL), ("dFdx", VALUE_TOL),
              ("error", ERROR_TOL))

#: Columns the driver writes, in order.
COLUMNS = [
    "direction", "perturbation", "F0", "F", "pairing", "scale", "dFdx",
    "error", "error_extrapolated", "error_extrapolated3"
]

#: Header line the driver writes once, at the top of the file.
HEADER = ",".join(COLUMNS)

#: Names of the direction identifiers, for the messages.
DIRECTION_NAMES = {1: "void", 2: "solid", 3: "gradient", 4: "local"}


def direction_name(direction):
    """Name of a direction identifier, or the identifier itself."""
    return DIRECTION_NAMES.get(direction, str(direction))


def parse_row(path, line, row):
    """Parse one data row of a driver-written CSV.

    A data row is exactly ``len(COLUMNS)`` finite numbers, the first of them
    a known direction identifier. Anything else, a repeated header
    included, stops the comparison with the reason.

    Returns the direction identifier and the values of the row.
    """
    if row == COLUMNS:
        raise SystemExit(f"{path}:{line}: a second header; the file "
                         "holds more than one run.")
    if len(row) != len(COLUMNS):
        raise SystemExit(f"{path}:{line}: {len(row)} columns, expected "
                         f"{len(COLUMNS)}.")
    try:
        values = [float(cell) for cell in row]
    except ValueError as error:
        raise SystemExit(f"{path}:{line}: malformed data row ({error}).")
    # float() accepts nan and inf. A NaN in any row but the first of a
    # block would be passed over by the max() of compare(), so neither
    # file may carry one.
    for name, value in zip(COLUMNS, values):
        if not math.isfinite(value):
            raise SystemExit(f"{path}:{line}: {name} is not finite "
                             f"({value}).")
    direction = int(values[0])
    if direction != values[0] or direction not in DIRECTION_NAMES:
        raise SystemExit(f"{path}:{line}: unknown direction {row[0]}.")
    return direction, values


def read_csv(path):
    """Read a driver-written CSV into {direction: {column: [values]}}.

    The header must be the first line and appear once; every other line is
    a data row, see parse_row(). The rows of a direction must form one
    contiguous block with strictly descending step magnitudes. Anything
    else stops the comparison with the reason.

    Deliberately stdlib-only: this runs inside a ctest gate, and the gate
    should not be able to fail (or, worse, be skipped) because a plotting
    or dataframe package is missing on the machine running it.
    """
    with open(path, newline="") as handle:
        rows = [[cell.strip() for cell in row]
                for row in csv.reader(handle) if row and any(row)]

    if not rows or rows[0] != COLUMNS:
        raise SystemExit(f"{path}: the first line is not the header "
                         f"'{HEADER}'.")

    blocks = {}
    previous = None
    for line, row in enumerate(rows[1:], start=2):
        direction, values = parse_row(path, line, row)

        if direction != previous:
            if direction in blocks:
                raise SystemExit(
                    f"{path}:{line}: a second block of direction "
                    f"{direction_name(direction)}; the file holds more "
                    "than one run.")
            blocks[direction] = {name: [] for name in COLUMNS[1:]}
        else:
            last = blocks[direction]["perturbation"][-1]
            if not abs(values[1]) < abs(last):
                raise SystemExit(
                    f"{path}:{line}: the steps of direction "
                    f"{direction_name(direction)} do not descend; the file "
                    "holds more than one run.")
        previous = direction

        for name, value in zip(COLUMNS[1:], values[1:]):
            blocks[direction][name].append(value)

    if not blocks:
        raise SystemExit(f"{path}: no data rows.")
    return blocks


def compare(csv_file, data, reference_data):
    """Compare one CSV against its reference; return a list of failures."""
    failures = []

    for direction in sorted(set(data) | set(reference_data)):
        name = direction_name(direction)
        if direction not in data:
            failures.append(f"{csv_file}: direction {name} is in the "
                            "reference but was not written.")
            continue
        if direction not in reference_data:
            failures.append(f"{csv_file}: direction {name} was written but "
                            "is not in the reference.")
            continue

        block = data[direction]
        reference = reference_data[direction]
        n_rows = len(block["perturbation"])
        n_rows_ref = len(reference["perturbation"])
        if n_rows != n_rows_ref:
            failures.append(
                f"{csv_file}: direction {name} has {n_rows} rows, the "
                f"reference {n_rows_ref} -- the case or its steps changed.")
            continue
        if block["perturbation"] != reference["perturbation"]:
            failures.append(
                f"{csv_file}: direction {name} was run at other steps than "
                "the reference -- the case or its steps changed.\n"
                f"  current:   {block['perturbation']}\n"
                f"  reference: {reference['perturbation']}")
            continue

        for column, tol in TOLERANCES:
            current = block[column]
            expected = reference[column]
            max_rel_error = max(
                abs((cur - ref) / (ref + 1e-30))
                for cur, ref in zip(current, expected))
            if not max_rel_error <= tol:
                failures.append(
                    f"{csv_file}: direction {name}: {column} does not "
                    f"match reference (max relative error: "
                    f"{max_rel_error:.6e}, tolerance: {tol:.1e})\n"
                    f"  current:   {current}\n"
                    f"  reference: {expected}")

    return failures


def _abs(values):
    """Element-wise absolute value of a plain list of floats."""
    return [abs(value) for value in values]


def reference_path(csv_file, reference_dir):
    """`FD_check_foo.csv` -> `<reference_dir>/ref_FD_check_foo.csv`."""
    ref_name = os.path.basename(csv_file).replace("FD_check", "ref_FD_check",
                                                  1)
    return os.path.join(reference_dir, ref_name)


def plot_file(axis, csv_file, blocks, reference_blocks):
    """Plot the error of one CSV against the step, on one panel.

    One line per direction, and a dashed line of the same colour for the
    direction's reference, if it has one.
    """
    for direction, block in sorted(blocks.items()):
        line = axis.loglog(_abs(block["perturbation"]),
                           _abs(block["error"]),
                           marker="o",
                           linestyle="-",
                           label=direction_name(direction))
        reference = reference_blocks.get(direction)
        if reference is not None:
            axis.loglog(_abs(reference["perturbation"]),
                        _abs(reference["error"]),
                        linestyle="--",
                        color=line[0].get_color(),
                        label=f"{direction_name(direction)} (ref)")

    name = csv_file.split("FD_check_")[-1].replace(".csv", "")
    axis.set_title(name)
    axis.set_xlabel("|Perturbation|")
    axis.set_ylabel("|Error|")
    axis.grid(True, which="both", linestyle="--", linewidth=0.5)
    axis.legend()


def plot(csv_files, frames, references):
    """Plot every CSV against its reference; only used in sweep mode.

    One panel per file, see plot_file(). matplotlib is imported here rather
    than at module scope so the ctest gate (which always passes --no-plot)
    never needs it installed.
    """
    import matplotlib.pyplot as plt

    n_files = len(csv_files)
    ncols = math.ceil(math.sqrt(n_files))
    nrows = math.ceil(n_files / ncols)

    fig, axes = plt.subplots(nrows,
                             ncols,
                             figsize=(5 * ncols, 4 * nrows),
                             squeeze=False)
    axes = axes.ravel()

    for i, csv_file in enumerate(csv_files):
        plot_file(axes[i], csv_file, frames[csv_file],
                  references.get(csv_file, {}))

    for ax in axes[n_files:]:
        ax.axis("off")

    plt.tight_layout()
    if not os.path.exists("plots"):
        os.makedirs("plots")
    plt.savefig("plots/FD_comparison.png", dpi=200)
    plt.show()


def compare_all(csv_files, reference_dir, gate):
    """Read every CSV and compare it against its reference, if it has one.

    In gate mode a CSV without a reference is a failure; otherwise it is
    only read, for the plot.

    Returns the CSVs read, the references read, both keyed by CSV file, and
    the list of failures.
    """
    frames = {}
    references = {}
    failures = []

    for csv_file in csv_files:
        frames[csv_file] = read_csv(csv_file)

        ref_file = reference_path(csv_file, reference_dir)
        if not os.path.exists(ref_file):
            if gate:
                # A silently-skipped comparison is how this lane ended up
                # with reference files that gated nothing at all; in gate
                # mode an absent reference is a failure, not a pass.
                failures.append(
                    f"{csv_file}: no reference data at {ref_file}. Every "
                    "registered case must be gated on a recorded solution; "
                    "generate one (see reference_data/) rather than "
                    "leaving the case unchecked.")
            continue

        references[csv_file] = read_csv(ref_file)
        failures.extend(
            compare(csv_file, frames[csv_file], references[csv_file]))

    return frames, references, failures


def parse_args(argv):
    """Parse the command line."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--case",
        metavar="NAME",
        help="Check only FD_check_<NAME>.csv, and fail if it has no "
        "reference. Registered ctest cases share one working directory, "
        "so the check must be scoped to the case that just ran.")
    parser.add_argument(
        "--reference-dir",
        default="reference_data",
        help="Directory holding the ref_FD_check_*.csv files "
        "(default: %(default)s, relative to the working directory).")
    parser.add_argument("--no-plot",
                        action="store_true",
                        help="Skip plotting entirely, so no matplotlib "
                        "import, no plots/ directory and no window. Used "
                        "by the ctest lane.")
    return parser.parse_args(argv)


def main(argv=None):
    """Compare, and exit non-zero on any discrepancy."""
    args = parse_args(argv)

    if args.case:
        csv_files = [f"FD_check_{args.case}.csv"]
        if not os.path.exists(csv_files[0]):
            raise SystemExit(
                f"{csv_files[0]} not found in {os.getcwd()} -- the driver "
                "did not write the expected output for this case.")
    else:
        csv_files = sorted(glob.glob("FD_check*.csv"))
        if not csv_files:
            raise SystemExit("No files matching 'FD_check*.csv' found.")

    frames, references, failures = compare_all(csv_files,
                                               args.reference_dir,
                                               gate=bool(args.case))

    if not args.no_plot:
        plot(csv_files, frames, references)

    if failures:
        for failure in failures:
            print(f"Error: {failure}")
        raise SystemExit("Discrepancies found compared to reference data.")

    for csv_file in csv_files:
        if csv_file in references:
            ref_file = reference_path(csv_file, args.reference_dir)
            blocks = ", ".join(
                f"{direction_name(direction)} "
                f"({len(block['perturbation'])} rows)"
                for direction, block in sorted(frames[csv_file].items()))
            print(f"{csv_file} matches {ref_file}: {blocks}.")


if __name__ == "__main__":
    main(sys.argv[1:])
