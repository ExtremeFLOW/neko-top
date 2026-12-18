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

The ADIOS2 Python bindings are taken from the prefix ``ADIOS2_DIR``: its
``lib`` and ``lib64`` directories go on ``LD_LIBRARY_PATH`` and their
``pythonX.Y/site-packages`` directories on ``PYTHONPATH`` (the script
restarts itself once with them). The launch helper
(``scripts/mpmd_run_helpers.sh``) sets the same directories for the run: it
gets them from this script, called as::

    python validate_mpmd_runtime.py --adios2-env

which prints one ``NAME<tab>VALUE`` line each: ``ADIOS2_DIR`` with the
resolved prefix, ``LD_LIBRARY_PATH`` and ``PYTHONPATH`` with a directory to
put in front of that variable, and ``NOTICE`` with a message for the user.

The process is serial and never initialises MPI. What it cannot check: that
the MPI library reported here is the one the launcher and Neko use (compare
the printed library string with ``mpirun --version`` or the loaded MPI
module), and that the ADIOS2 build has the SST engine.
"""

from __future__ import annotations

import importlib
import importlib.metadata
import inspect
import json
import os
import platform
import sys
import traceback
from typing import Optional

# Validation is run before mpirun. Do not let importing mpi4py initialise or
# finalise a singleton MPI world in this preflight process.
os.environ.setdefault("MPI4PY_RC_INITIALIZE", "0")
os.environ.setdefault("MPI4PY_RC_FINALIZE", "0")

# Oldest Python the driver and pySEMTools run with. The versions pinned in
# requirements-pod.txt need Python 3.12 (numpy); an environment built for an
# older interpreter holds an older numpy 2, which this script reports.
MIN_PYTHON = (3, 10)

# Set in the environment of the restarted process, see
# restart_with_adios2_env.
RESTART_MARKER = "NEKO_TOP_MPMD_VALIDATOR_RESTARTED"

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
        "(-DADIOS2_USE_Python=ON), not from pip. Set ADIOS2_DIR to the "
        "prefix ADIOS2 was installed to (scripts/dependencies.sh builds it "
        "there with the bindings for the active Python)."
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

    def try_import(self, name: str, hint_key: str, extra: str = ""):
        """Import a module; record a problem and return ``None`` on failure.

        Parameters
        ----------
        name : str
            Dotted module name.
        hint_key : str
            Key of ``HINTS`` naming the remedy.
        extra : str, optional
            Text added after the remedy.
        """
        try:
            return importlib.import_module(name)
        except Exception as exc:  # An import can fail in many ways.
            if self.verbose:
                traceback.print_exc()
            self.error(
                f"cannot import {name} ({type(exc).__name__}: {exc}). "
                f"{HINTS[hint_key]}{extra}"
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


def repository_root() -> str:
    """Return the repository this script belongs to (two levels up)."""
    here = os.path.dirname(os.path.abspath(__file__))
    return os.path.dirname(os.path.dirname(here))


def resolve_adios2_dir(environ) -> Optional[str]:
    """Return the ADIOS2 prefix a run uses, or ``None``. Pure.

    ``ADIOS2_DIR``; when unset or empty, ``<repository>/external/adios2`` if
    that exists. A relative prefix is taken under ``EXTERNAL_DIR`` (default
    ``<repository>/external``), as ``scripts/dependencies.sh`` does.

    Parameters
    ----------
    environ : mapping
        The environment to read.
    """
    root = repository_root()
    prefix = environ.get("ADIOS2_DIR") or ""
    if not prefix:
        prefix = os.path.join(root, "external", "adios2")
        if not os.path.isdir(prefix):
            return None
    if not os.path.isabs(prefix):
        external = environ.get("EXTERNAL_DIR") or os.path.join(
            root, "external"
        )
        prefix = os.path.join(external, prefix)
    return os.path.realpath(prefix)


def site_packages_name() -> str:
    """Return ``pythonX.Y/site-packages`` for the running interpreter."""
    major, minor = sys.version_info[:2]
    return os.path.join(f"python{major}.{minor}", "site-packages")


def adios2_env(prefix: str) -> tuple[list[tuple[str, str]], str]:
    """Return the directories a run takes ADIOS2 from. Pure.

    Parameters
    ----------
    prefix : str
        Resolved ADIOS2 prefix, see :func:`resolve_adios2_dir`.

    Returns
    -------
    list of (str, str)
        ``(variable, directory)`` pairs, each directory to be put in front
        of ``LD_LIBRARY_PATH`` or ``PYTHONPATH`` in this order. Only
        existing directories are listed.
    str
        A notice for the user, or an empty string.
    """
    pairs = []
    for lib in ("lib", "lib64"):
        lib_dir = os.path.join(prefix, lib)
        if os.path.isdir(lib_dir):
            pairs.append(("LD_LIBRARY_PATH", lib_dir))
        site_dir = os.path.join(lib_dir, site_packages_name())
        if os.path.isdir(site_dir):
            pairs.append(("PYTHONPATH", site_dir))

    # When the prefix holds no bindings, those in
    # <repository>/lib/pythonX.Y/site-packages, outside the prefix, are used.
    notice = ""
    legacy_dir = os.path.join(repository_root(), "lib", site_packages_name())
    if (
        not any(name == "PYTHONPATH" for name, _ in pairs)
        and os.path.isdir(os.path.join(legacy_dir, "adios2"))
    ):
        pairs.append(("PYTHONPATH", legacy_dir))
        notice = (
            f"using the ADIOS2 Python bindings in {legacy_dir}, outside "
            "ADIOS2_DIR. Rebuild ADIOS2 with scripts/dependencies.sh to "
            "install them under the prefix."
        )
    return pairs, notice


def prepend_path(value: str, directory: str) -> str:
    """Put a directory in front of a ``:``-separated list, once. Pure."""
    if directory in value.split(":"):
        return value
    return f"{directory}:{value}" if value else directory


def restart_with_adios2_env() -> None:
    """Restart this script once with the ADIOS2 directories of a run set.

    ``LD_LIBRARY_PATH`` is read only when a process starts, so the script
    runs itself again, in place, when a directory of :func:`adios2_env` is
    missing. Under the launch helper, which sets them first, nothing
    happens. The restarted process carries ``RESTART_MARKER`` and never
    restarts again, so the checks run and report a failed import even when
    the directories did not reach it (a ``:`` in the prefix, or a wrapper
    that resets ``LD_LIBRARY_PATH``).
    """
    if os.environ.get(RESTART_MARKER):
        return
    prefix = resolve_adios2_dir(os.environ)
    if prefix is None:
        return
    env = dict(os.environ)
    for name, directory in adios2_env(prefix)[0]:
        env[name] = prepend_path(env.get(name, ""), directory)
    if all(env.get(name) == os.environ.get(name)
           for name in ("LD_LIBRARY_PATH", "PYTHONPATH")):
        return
    env[RESTART_MARKER] = "1"
    argv = getattr(sys, "orig_argv", [sys.executable] + sys.argv)
    os.execve(sys.executable, argv, env)


def print_adios2_env() -> None:
    """Print the ``--adios2-env`` lines, see the module documentation."""
    prefix = resolve_adios2_dir(os.environ)
    if prefix is None:
        return
    print(f"ADIOS2_DIR\t{prefix}")
    pairs, notice = adios2_env(prefix)
    for name, directory in pairs:
        print(f"{name}\t{directory}")
    if notice:
        print(f"NOTICE\t{notice}")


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
    prefix = resolve_adios2_dir(os.environ)
    if prefix is None:
        report.info("ADIOS2_DIR", "<unset>")
        extra = " ADIOS2_DIR is not set."
    else:
        report.info("ADIOS2_DIR", prefix)
        pairs, notice = adios2_env(prefix)
        if notice:
            report.info("", f"Notice: {notice}")
        extra = (
            f" Under ADIOS2_DIR={prefix} the bindings of this Python are "
            f"looked for in lib/{site_packages_name()} and "
            f"lib64/{site_packages_name()}"
            + ("" if any(name == "PYTHONPATH" for name, _ in pairs)
               else "; neither exists")
            + "."
        )
    bindings = report.try_import("adios2.bindings", "adios2", extra)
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
        ``sys.argv``; ``-v`` or ``--verbose`` prints tracebacks,
        ``--adios2-env`` only prints the ADIOS2 directories of a run.

    Returns
    -------
    int
        0 when the runtime can run the POD driver, 1 otherwise.
    """
    if "--adios2-env" in argv[1:]:
        print_adios2_env()
        return 0
    restart_with_adios2_env()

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
