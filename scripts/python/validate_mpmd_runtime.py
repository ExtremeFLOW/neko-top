#!/usr/bin/env python3

"""Check the Python runtime of the coupled ADIOS2/POD (MPMD) launch.

Run it with the interpreter that will run ``pod_state_recover.py``, before
the MPI launch (the launch helpers do)::

    python validate_mpmd_runtime.py [-v]

It prints the version and location of Python, numpy, mpi4py and the MPI
library mpi4py is linked with, the ADIOS2 Python bindings, pySEMTools and
(optional) h5py, and imports the driver modules. The exit status is 0 when
the runtime can run the driver and 1 otherwise, with one ``Error:`` line per
problem on standard error. ``-v`` adds the traceback of every failed import.

The process is serial and never initialises MPI. What it cannot check: that
the MPI library reported here is the one the launcher and Neko use (compare
the printed library string with ``mpirun --version`` or the loaded MPI
module), and that the ADIOS2 build has the SST engine.
"""

import importlib
import importlib.metadata
import inspect
import json
import os
import platform
import sys
import traceback

# Validation is run before mpirun. Do not let importing mpi4py initialise or
# finalise a singleton MPI world in this preflight process.
os.environ.setdefault("MPI4PY_RC_INITIALIZE", "0")
os.environ.setdefault("MPI4PY_RC_FINALIZE", "0")

# Oldest Python the driver and pySEMTools run with. The versions pinned in
# requirements-pod.txt need Python 3.12 (numpy); an environment built for an
# older interpreter holds an older numpy 2, which this script reports.
MIN_PYTHON = (3, 10)

# Submodules of pySEMTools the driver imports.
PYSEMTOOLS_MODULES = (
    "pysemtools.datatypes.coef",
    "pysemtools.datatypes.msh",
    "pysemtools.io.adios2.stream",
    "pysemtools.io.utils",
    "pysemtools.rom.io_help",
    "pysemtools.rom.pod",
)

# Modules of the driver itself, next to this file.
DRIVER_MODULES = (
    "neko_communicator",
    "pod_state_recover_tools",
    "pod_state_recover",
)

HINTS = {
    "numpy": (
        "Install the packages of scripts/python/requirements-pod.txt. Its "
        "pinned numpy needs Python 3.12 or newer; the file says what to "
        "install on Python 3.10 and 3.11."
    ),
    "mpi4py": (
        "Build mpi4py from source against the MPI library used to launch "
        "Neko (see scripts/python/requirements-pod.txt)."
    ),
    "adios2": (
        "The ADIOS2 Python bindings come from the ADIOS2 build "
        "(-DADIOS2_USE_Python=ON), not from pip: put its site-packages "
        "directory on PYTHONPATH and its lib directory on LD_LIBRARY_PATH."
    ),
    "pysemtools": (
        "Install pySEMTools as given in "
        "scripts/python/requirements-pod.txt."
    ),
    "driver": (
        "The driver modules must lie next to this script and import with "
        "the packages above."
    ),
}


class Report:
    """Collects the lines to print and the problems found."""

    def __init__(self, verbose: bool = False):
        self.verbose = verbose
        self.errors: list[str] = []

    def info(self, label: str, text: str) -> None:
        """Print one ``label: text`` line on standard output.

        An empty label continues the previous line's entry.
        """
        head = f"{label}:" if label else ""
        print(f"{head:<13}{text}", flush=True)

    def error(self, text: str) -> None:
        """Record a problem and print it on standard error."""
        self.errors.append(text)
        print(f"Error: {text}", file=sys.stderr, flush=True)

    def try_import(self, name: str, hint_key: str):
        """Import a module; record a problem and return ``None`` on failure.

        Parameters
        ----------
        name : str
            Dotted module name.
        hint_key : str
            Key of ``HINTS`` naming the remedy.
        """
        try:
            return importlib.import_module(name)
        except Exception as exc:  # An import can fail in many ways.
            if self.verbose:
                traceback.print_exc()
            self.error(
                f"cannot import {name} ({type(exc).__name__}: {exc}). "
                f"{HINTS[hint_key]}"
            )
            return None


def module_path(module) -> str:
    """Return the file a module was loaded from."""
    return str(getattr(module, "__file__", "<built-in>"))


def distribution_info(name: str) -> tuple[str, str]:
    """Return version and source revision of an installed distribution.

    Parameters
    ----------
    name : str
        Distribution name as known to pip.

    Returns
    -------
    tuple of str
        The version, or ``unknown``; and the commit recorded by pip for an
        installation from a version-control URL, or an empty string.
    """
    try:
        dist = importlib.metadata.distribution(name)
    except importlib.metadata.PackageNotFoundError:
        return "unknown", ""

    commit = ""
    try:
        direct_url = json.loads(dist.read_text("direct_url.json") or "{}")
        commit = direct_url.get("vcs_info", {}).get("commit_id", "")
    except (ValueError, AttributeError):
        pass
    return dist.version, commit


def check_python(report: Report) -> None:
    """Report the interpreter and require the version pySEMTools needs."""
    report.info(
        "python", f"{platform.python_version()} ({sys.executable})"
    )
    if sys.version_info < MIN_PYTHON:
        report.error(
            f"Python {platform.python_version()} is too old: the driver "
            f"and pySEMTools need Python {MIN_PYTHON[0]}.{MIN_PYTHON[1]} "
            "or newer."
        )


def check_numpy(report: Report) -> None:
    """Report numpy."""
    numpy = report.try_import("numpy", "numpy")
    if numpy is not None:
        report.info("numpy", f"{numpy.__version__} ({module_path(numpy)})")


def check_mpi4py(report: Report) -> None:
    """Report mpi4py and the MPI library it is linked with."""
    mpi4py = report.try_import("mpi4py", "mpi4py")
    if mpi4py is None:
        return
    mpi4py.rc.initialize = False
    mpi4py.rc.finalize = False
    report.info("mpi4py", f"{mpi4py.__version__} ({module_path(mpi4py)})")

    mpi = report.try_import("mpi4py.MPI", "mpi4py")
    if mpi is None:
        return
    try:
        library = mpi.Get_library_version().splitlines()[0]
    except Exception as exc:  # Not every MPI allows this before MPI_Init.
        vendor, version = mpi.get_vendor()
        library = (
            f"{vendor} {'.'.join(str(part) for part in version)} "
            f"(library string not available: {exc})"
        )
    standard = ".".join(str(part) for part in mpi.Get_version())
    library = library.strip(" \t\x00")
    report.info("MPI library", f"{library} (MPI standard {standard})")


def check_adios2(report: Report) -> bool:
    """Report the ADIOS2 Python bindings and require MPI support.

    Returns
    -------
    bool
        Whether the bindings import.
    """
    bindings = report.try_import("adios2.bindings", "adios2")
    if bindings is None:
        return False
    adios2 = sys.modules["adios2"]
    with_mpi = bool(getattr(bindings, "is_built_with_mpi", False))
    report.info(
        "adios2",
        f"{getattr(adios2, '__version__', 'unknown')}, MPI "
        f"{'yes' if with_mpi else 'no'} ({module_path(adios2)})",
    )
    if not with_mpi:
        report.error(
            "the ADIOS2 Python bindings were built without MPI. The driver "
            "opens its streams on an MPI communicator: rebuild ADIOS2 with "
            "-DADIOS2_USE_MPI=ON -DADIOS2_USE_SST=ON -DADIOS2_USE_Python=ON "
            "against the MPI library used to launch Neko."
        )
    return True


def check_pysemtools(report: Report, have_adios2: bool) -> None:
    """Report pySEMTools and import the submodules the driver uses.

    Parameters
    ----------
    report : Report
        Where lines and problems go.
    have_adios2 : bool
        Whether the ADIOS2 bindings import. Without them the stream module
        of pySEMTools cannot import either and is not tried, so that the
        missing bindings are reported once, with the right remedy.
    """
    pysemtools = report.try_import("pysemtools", "pysemtools")
    if pysemtools is None:
        return
    version, commit = distribution_info("extremeflow-pysemtools")
    text = version
    if commit:
        text += f", commit {commit}"

    names = [
        name
        for name in PYSEMTOOLS_MODULES
        if have_adios2 or ".adios2." not in name
    ]
    modules = [report.try_import(name, "pysemtools") for name in names]
    stream = sys.modules.get("pysemtools.io.adios2.stream")
    if stream is not None and hasattr(stream, "DataStreamer"):
        parameters = inspect.signature(
            stream.DataStreamer.__init__
        ).parameters
        if "timeout_seconds" in parameters:
            default = parameters["timeout_seconds"].default
            text += f", stream-open timeout settable (default {default} s)"
        else:
            text += (
                ", stream-open timeout NOT settable (NEKO_POD_OPEN_TIMEOUT "
                "cannot be used; ADIOS2 default applies)"
            )
    report.info("pysemtools", f"{text} ({module_path(pysemtools)})")
    if all(module is not None for module in modules):
        report.info("", "imports: " + ", ".join(names))


def check_h5py(report: Report) -> None:
    """Report h5py, which only the output of POD modes needs."""
    note = 'optional: only "write_modes" needs it'
    try:
        h5py = importlib.import_module("h5py")
    except Exception as exc:  # Optional, so not a problem.
        report.info(
            "h5py", f"not available ({type(exc).__name__}: {exc}); {note}"
        )
        return
    with_mpi = bool(h5py.get_config().mpi)
    report.info(
        "h5py",
        f"{h5py.__version__}, MPI {'yes' if with_mpi else 'no'} ({note}; "
        '"vtkhdf" output on several Python ranks needs MPI)',
    )


def check_driver(report: Report) -> None:
    """Import the driver modules, which proves every import they make."""
    here = os.path.dirname(os.path.abspath(__file__))
    if here not in sys.path:
        sys.path.insert(0, here)
    modules = [report.try_import(name, "driver") for name in DRIVER_MODULES]
    if all(module is not None for module in modules):
        report.info("driver", "modules import: " + ", ".join(DRIVER_MODULES))


def main(argv: list[str]) -> int:
    """Run every check and return the exit status.

    Parameters
    ----------
    argv : list of str
        ``sys.argv``; ``-v`` or ``--verbose`` prints tracebacks.

    Returns
    -------
    int
        0 when the runtime can run the POD driver, 1 otherwise.
    """
    report = Report(verbose="-v" in argv[1:] or "--verbose" in argv[1:])

    check_python(report)
    report.info("prefix", sys.prefix)
    check_numpy(report)
    check_mpi4py(report)
    have_adios2 = check_adios2(report)
    check_pysemtools(report, have_adios2)
    check_h5py(report)
    if not report.errors:
        check_driver(report)

    if report.errors:
        print(
            f"Error: this Python runtime cannot run the POD driver: "
            f"{len(report.errors)} problem(s), listed above.",
            file=sys.stderr,
            flush=True,
        )
        return 1
    print("The Python runtime can run the POD driver.", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
