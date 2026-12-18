#!/usr/bin/env python3

"""Building blocks of the POD state-recovery driver.

``pod_state_recover.py`` runs next to Neko-TOP in one MPI launch. During the
forward run it receives snapshots of the state over ADIOS2/SST and keeps an
incremental, mass-weighted POD of them; before the adjoint run it sends the
POD modes back over ADIOS2/SST and writes the time coefficients to a CSV
file that Neko reads. This module holds the pieces of that driver: reading
and validating the ``state_recovery`` block of the case file, the stream and
POD helpers, and the output of coefficients, singular values and modes.

Conventions used in the docstrings:

- ``comm`` is the communicator of the Python ranks (not the world). "Rank
  0" means rank 0 of ``comm``.
- A field is the part of a scalar field owned by one Python rank, a real
  array of shape ``(nelv, lz, ly, lx)``: ``nelv`` local elements with
  ``lx = ly = lz`` points per direction. ``n_local = nelv * lx * ly * lz``.
- A snapshot is ``n_fields`` fields: u, v, w, and the scalar when the case
  has one. Stacked, it is a column of ``n_fields * n_local`` values.
- Times are simulation times counted from the start of the forward run, in
  the time unit of the case.
- Elements are distributed linearly over the Python ranks by pySEMTools,
  independently of Neko's partition; the number of Python ranks need not
  match the number of Neko ranks.

Files are written relative to the working directory, which must be the one
Neko runs in.

Environment variables:

``NEKO_POD_OPEN_TIMEOUT``
    Seconds the driver waits for Neko when it opens the snapshot stream (the
    ``OpenTimeoutSecs`` parameter of the ADIOS2 SST engine). Neko opens its
    side only after both the forward and the adjoint case are initialised,
    which can take long for a large mesh. A positive integer. Unset: the
    default of pySEMTools is used, which is 300 s for the pinned version
    (see ``requirements-pod.txt``).
"""

import inspect
import json
import os
import re
import sys
from dataclasses import dataclass
from typing import Optional

import numpy as np
from mpi4py import MPI

from pysemtools.datatypes.msh import Mesh
from pysemtools.io.adios2.stream import DataStreamer
from pysemtools.io.utils import get_fld_from_ndarray
from pysemtools.rom.io_help import IoHelp
from pysemtools.rom.pod import POD

# pysemtools.io.wrappers and pysemtools.io.hdf.vtkhdf are imported inside the
# functions that write the modes: they need h5py, which a run without
# "write_modes" does not need.

DEBUG = False

OPEN_TIMEOUT_ENV = "NEKO_POD_OPEN_TIMEOUT"

# Read by Neko under this name; do not change one side only.
TIME_COEFFS_FILE = "pod_time_coeffs.csv"
SINGULAR_VALUES_FILE = "pod_singular_values.csv"

FLD_OUTPUT_FORMATS = ("fld", "nek5000")
MODE_OUTPUT_FORMATS = FLD_OUTPUT_FORMATS + ("vtkhdf",)
# Field names available in one fld file: p, u, v, w, t, s0, ...
MAX_FLD_FIELDS = 99


class PODConfigError(ValueError):
    """The case file cannot be used for POD state recovery."""


def set_debug(enabled: bool) -> None:
    """Switch the debug messages of :func:`log` on or off (every rank)."""
    global DEBUG
    DEBUG = enabled


def log(comm: MPI.Comm, msg: str) -> None:
    """Print a debug message with the rank; silent unless debug is on.

    Any rank.
    """
    if not DEBUG:
        return
    print(
        f"[py r={comm.Get_rank()}/{comm.Get_size()}] {msg}",
        flush=True,
    )


def as_bool(value, default: bool = False) -> bool:
    """Interpret a JSON value as a boolean.

    Pure. ``None`` gives ``default``; the strings ``1``, ``true``, ``yes``,
    ``y`` and ``t`` (any case) are true, every other string is false; any
    other value is converted with ``bool``.
    """
    if value is None:
        return default
    if isinstance(value, str):
        return value.strip().lower() in ("1", "true", "yes", "y", "t")
    return bool(value)


def strip_json_comments(text: str) -> str:
    """Remove ``//`` and ``/* */`` comments from JSON text.

    Pure. Comment markers inside strings are kept. The result has the
    comments removed, not replaced, so column numbers change.
    """
    out = []
    idx = 0
    n_chars = len(text)
    in_string = False
    escaped = False

    while idx < n_chars:
        char = text[idx]

        if in_string:
            out.append(char)
            if escaped:
                escaped = False
            elif char == "\\":
                escaped = True
            elif char == '"':
                in_string = False
            idx += 1
            continue

        if char == '"':
            in_string = True
            out.append(char)
            idx += 1
            continue

        if char == "/" and idx + 1 < n_chars:
            nxt = text[idx + 1]
            if nxt == "/":
                idx += 2
                while idx < n_chars and text[idx] != "\n":
                    idx += 1
                continue
            if nxt == "*":
                idx += 2
                while idx + 1 < n_chars:
                    if text[idx] == "*" and text[idx + 1] == "/":
                        break
                    idx += 1
                idx += 2
                continue

        out.append(char)
        idx += 1

    return "".join(out)


def load_case_config(case_path: str) -> dict:
    """Read a Neko case file into a dictionary.

    Called on every rank. Comments and trailing commas are tolerated. The
    trailing-comma removal is a plain substitution, so it would also alter a
    string value that contains a comma followed by a closing bracket.

    Parameters
    ----------
    case_path : str
        Path of the case file.

    Raises
    ------
    PODConfigError
        If the file cannot be read, is not valid JSON, or does not hold a
        JSON object.
    """
    try:
        with open(case_path, "r", encoding="utf-8") as handle:
            text = handle.read()
    except OSError as exc:
        raise PODConfigError(
            f"Cannot read the case file '{case_path}': {exc.strerror}."
        ) from exc

    cleaned = strip_json_comments(text)
    cleaned = re.sub(r",\s*([}\]])", r"\1", cleaned)
    try:
        case = json.loads(cleaned)
    except json.JSONDecodeError as exc:
        raise PODConfigError(
            f"The case file '{case_path}' is not valid JSON: {exc}."
        ) from exc
    if not isinstance(case, dict):
        raise PODConfigError(
            f"The case file '{case_path}' does not hold a JSON object."
        )
    return case


def rotate_existing_file(path: str) -> Optional[str]:
    """Rename an existing file to the first free ``<stem>_NNN<ext>``.

    Rank 0 only.

    Returns
    -------
    str or None
        The new name, or ``None`` when ``path`` did not exist.
    """
    if not os.path.exists(path):
        return None

    stem, ext = os.path.splitext(path)
    idx = 1
    while True:
        candidate = f"{stem}_{idx:03d}{ext}"
        if not os.path.exists(candidate):
            os.rename(path, candidate)
            return candidate
        idx += 1


def count_scalars(case_cfg: dict) -> int:
    """Count the scalars Neko sets up for a case.

    Pure. Mirrors Neko's ``case.f90``, because Neko streams a scalar field
    whenever it allocated scalars and both sides must agree on the number
    of fields per snapshot: ``case.scalar`` counts as one scalar unless its
    ``enabled`` is false; otherwise every entry of ``case.scalars`` counts,
    whatever its own ``enabled`` says.
    """
    case_data = case_cfg.get("case", {})
    if not isinstance(case_data, dict):
        return 0

    if "scalar" in case_data:
        scalar_cfg = case_data["scalar"]
        if isinstance(scalar_cfg, dict):
            return int(as_bool(scalar_cfg.get("enabled"), True))
        return 1

    scalar_cfgs = case_data.get("scalars")
    if isinstance(scalar_cfgs, list):
        return len(scalar_cfgs)
    return 0


@dataclass(frozen=True)
class PODConfig:
    """Validated settings of the driver, from the case file.

    Attributes
    ----------
    batch_size : int
        Snapshots buffered before the POD is updated
        (``state_recovery.batch_size``).
    keep_modes : int
        Number of POD modes kept and sent to Neko
        (``state_recovery.n_modes``).
    i_stream : int
        Neko streams every ``i_stream``-th time step
        (``state_recovery.i_stream``).
    dtype : type
        Floating-point type of the snapshots and the POD; always
        ``numpy.float64``.
    write_modes : bool
        Write the modes to disk after every forward run
        (``state_recovery.write_modes``).
    mode_output_dtype : type
        ``numpy.float32`` or ``numpy.float64``
        (``state_recovery.output_precision``).
    mode_output_format : str
        ``fld``, ``nek5000`` or ``vtkhdf``
        (``state_recovery.output_format``).
    mode_output_file_name : str
        Base name of the mode files (``state_recovery.output_file_name``).
    include_scalar : bool
        The case has a scalar, so a snapshot has four fields.
    debug : bool
        Print debug messages (``state_recovery.debug``).
    snapshot_dt : float or None
        ``case.time.timestep * i_stream``, the nominal time between two
        snapshots. Only a fall-back for the time axis; ``None`` when the
        case has no fixed time step.
    """

    batch_size: int
    keep_modes: int
    i_stream: int
    dtype: type
    write_modes: bool
    mode_output_dtype: type
    mode_output_format: str
    mode_output_file_name: str
    include_scalar: bool
    debug: bool
    snapshot_dt: Optional[float]

    @property
    def n_fields(self) -> int:
        """Fields per snapshot: u, v, w, and the scalar if there is one."""
        return 4 if self.include_scalar else 3


@dataclass
class EnergyState:
    """Running sum of the mass-weighted energy of the snapshots.

    ``total`` is the sum over all snapshots and fields of the global
    integral of the squared field, in the squared unit of the field times
    volume; ``count`` is the number of snapshots added. Kept identically on
    every rank.
    """

    total: float = 0.0
    count: int = 0

    def add(
        self, comm: MPI.Comm, fields: list[np.ndarray], bm: np.ndarray
    ) -> None:
        """Add one snapshot. Collective: call on every rank.

        Parameters
        ----------
        comm : MPI.Comm
            Communicator of the Python ranks.
        fields : list of numpy.ndarray
            The fields of the snapshot, each ``(nelv, lz, ly, lx)``.
        bm : numpy.ndarray
            Mass matrix (quadrature weight times Jacobian), same shape.
        """
        local_energy = 0.0
        for field in fields:
            local_energy += np.sum(field * field * bm, dtype=np.float64)
        self.total += float(comm.allreduce(local_energy, op=MPI.SUM))
        self.count += 1


def _show(value) -> str:
    """Format a case-file value for an error message."""
    try:
        return json.dumps(value)
    except (TypeError, ValueError):
        return repr(value)


def _positive_int(block: dict, key: str) -> int:
    """Return ``state_recovery.<key>``, which must be a positive integer."""
    if key not in block:
        raise PODConfigError(
            f"state_recovery.{key} is missing: POD state recovery needs a "
            "positive integer."
        )
    value = block[key]
    if isinstance(value, bool) or not isinstance(value, int) or value < 1:
        raise PODConfigError(
            f"state_recovery.{key} = {_show(value)} must be a positive "
            "integer."
        )
    return value


def _string(block: dict, key: str, default: str) -> str:
    """Return ``state_recovery.<key>``, a string, without outer blanks."""
    value = block.get(key, default)
    if not isinstance(value, str):
        raise PODConfigError(
            f"state_recovery.{key} = {_show(value)} must be a string."
        )
    return value.strip()


def _keyword(block: dict, key: str, default: str) -> str:
    """Return ``state_recovery.<key>`` as a lower-case string."""
    return _string(block, key, default).lower()


def mode_output_base(cfg: PODConfig) -> tuple[str, str]:
    """Split ``output_file_name`` into directory and stem. Pure.

    Returns
    -------
    tuple of str
        ``(directory, stem)``; the directory is empty for the working
        directory and the stem has its last extension removed.
    """
    file_name = os.path.normpath(cfg.mode_output_file_name)
    out_dir = os.path.dirname(file_name)
    out_stem = os.path.splitext(os.path.basename(file_name))[0]
    return out_dir, out_stem


def check_mode_output_options(cfg: PODConfig) -> None:
    """Check the mode-output settings that need no runtime. Pure.

    Nothing is checked unless ``write_modes`` is on. Run from
    :func:`load_pod_config`, so a bad setting stops the launch at start-up
    and not after the first forward run.

    Raises
    ------
    PODConfigError
        For an unknown ``output_format``, an ``output_file_name`` without a
        usable stem, a directory in the name of ``vtkhdf`` output, or more
        fields than an fld file can name.
    """
    if not cfg.write_modes:
        return

    fmt = cfg.mode_output_format
    if fmt not in MODE_OUTPUT_FORMATS:
        raise PODConfigError(
            f"state_recovery.output_format = {_show(fmt)} is not supported "
            "for writing the POD modes; use one of "
            + ", ".join(f'"{name}"' for name in MODE_OUTPUT_FORMATS)
            + ', or set "write_modes" to false.'
        )

    out_dir, out_stem = mode_output_base(cfg)
    if out_stem in ("", ".", ".."):
        raise PODConfigError(
            "state_recovery.output_file_name = "
            f"{_show(cfg.mode_output_file_name)} has no file name part."
        )

    if fmt == "vtkhdf" and out_dir:
        # Every file after the first links to the mesh in the first one.
        # pySEMTools opens that file by the name stored in the link, which
        # HDF5 resolves against the directory of the linking file but
        # pySEMTools against the working directory.
        raise PODConfigError(
            "state_recovery.output_file_name = "
            f"{_show(cfg.mode_output_file_name)}: \"vtkhdf\" mode files "
            "must be written to the working directory, because each file "
            "links to the mesh in the first one by its bare name. Remove "
            f"the directory '{out_dir}' from the name or use "
            '"output_format": "fld".'
        )

    if fmt in FLD_OUTPUT_FORMATS:
        if "." in out_stem:
            raise PODConfigError(
                "state_recovery.output_file_name = "
                f"{_show(cfg.mode_output_file_name)}: the name "
                f"'{out_stem}' must not contain a '.' for the "
                f'"{fmt}" format.'
            )
        n_total = cfg.keep_modes * cfg.n_fields
        if n_total > MAX_FLD_FIELDS:
            raise PODConfigError(
                f"state_recovery.n_modes = {cfg.keep_modes} with "
                f"{cfg.n_fields} fields per mode gives {n_total} fields, "
                f'but one "{fmt}" file holds at most {MAX_FLD_FIELDS} '
                f"(n_modes <= {MAX_FLD_FIELDS // cfg.n_fields}). Use "
                '"output_format": "vtkhdf" or set "write_modes" to false.'
            )


def load_pod_config(case_path: str) -> tuple[dict, PODConfig]:
    """Read the case file and validate ``unsteady`` and ``state_recovery``.

    Called on every rank before any MPI communication with Neko, so that a
    bad case file stops the launch at once. Keys and defaults match the
    Fortran side (``POD_state_recover.f90``). ``batch_size`` is used by the
    Python driver only, but the Fortran side reads and range-checks it too.

    Parameters
    ----------
    case_path : str
        Path of the case file.

    Returns
    -------
    tuple
        The whole case as a dictionary, and the :class:`PODConfig`.

    Raises
    ------
    PODConfigError
        With the offending key and value in the message.
    """
    case = load_case_config(case_path)

    # Neko-TOP reads "unsteady" (default false) and creates state recovery,
    # and so the POD streams, only for unsteady problems.
    unsteady = case.get("unsteady", False)
    if unsteady is not True:
        raise PODConfigError(
            f"unsteady = {_show(unsteady)} in '{case_path}', but Neko-TOP "
            "uses state recovery, and opens the POD streams, only for "
            'unsteady problems. Set "unsteady": true, or run the case '
            "without the POD driver."
        )

    if "state_recovery" not in case:
        raise PODConfigError(
            f"The case file '{case_path}' has no 'state_recovery' object; "
            'POD state recovery needs "state_recovery": {"type": "pod", '
            "...}."
        )
    state_recovery = case["state_recovery"]
    if not isinstance(state_recovery, dict):
        raise PODConfigError(
            f"state_recovery = {_show(state_recovery)} must be an object."
        )

    # Neko-TOP's default when the key is absent is "checkpoint".
    recover_type = state_recovery.get("type", "checkpoint")
    if recover_type != "pod":
        raise PODConfigError(
            f"state_recovery.type = {_show(recover_type)}, but the POD "
            'driver only serves "pod". Neko-TOP would not open the POD '
            "streams for this case."
        )

    batch_size = _positive_int(state_recovery, "batch_size")
    keep_modes = _positive_int(state_recovery, "n_modes")
    i_stream = _positive_int(state_recovery, "i_stream")

    dtype_name = _keyword(state_recovery, "dtype", "double")
    if dtype_name == "single":
        # The same restriction, for the same reason, as on the Fortran
        # side: pySEMTools defines the return variable py2f_field as
        # double, whatever the precision of the snapshots.
        raise PODConfigError(
            'state_recovery.dtype = "single" is not supported: the driver '
            "streams the POD modes back to Neko in double precision. Use "
            '"double" with a double-precision Neko.'
        )
    if dtype_name != "double":
        raise PODConfigError(
            f"state_recovery.dtype = {_show(dtype_name)} is not supported; "
            'use "double".'
        )

    output_precision = _keyword(state_recovery, "output_precision", "sp")
    if output_precision in ("sp", "single"):
        mode_output_dtype = np.float32
    elif output_precision in ("dp", "double"):
        mode_output_dtype = np.float64
    else:
        raise PODConfigError(
            f"state_recovery.output_precision = {_show(output_precision)} "
            'is not supported; use "sp", "single", "dp" or "double".'
        )

    n_scalars = count_scalars(case)
    if n_scalars > 1:
        raise PODConfigError(
            f"The case has {n_scalars} scalars (case.scalars), but POD "
            "state recovery supports at most one."
        )

    case_block = case.get("case")
    time_block = None
    if isinstance(case_block, dict):
        time_block = case_block.get("time")
    timestep = None
    if isinstance(time_block, dict):
        timestep = time_block.get("timestep")
    if isinstance(timestep, bool) or not isinstance(timestep, (int, float)):
        snapshot_dt = None
    else:
        snapshot_dt = float(timestep) * i_stream

    cfg = PODConfig(
        batch_size=batch_size,
        keep_modes=keep_modes,
        i_stream=i_stream,
        dtype=np.float64,
        write_modes=as_bool(state_recovery.get("write_modes")),
        mode_output_dtype=mode_output_dtype,
        mode_output_format=_keyword(state_recovery, "output_format", "fld"),
        mode_output_file_name=_string(
            state_recovery, "output_file_name", "POD_modes"
        ),
        include_scalar=n_scalars > 0,
        debug=as_bool(state_recovery.get("debug")),
        snapshot_dt=snapshot_dt,
    )
    check_mode_output_options(cfg)
    return case, cfg


def get_open_timeout() -> Optional[int]:
    """Return the stream-open timeout from ``NEKO_POD_OPEN_TIMEOUT``.

    Pure; called on every rank before any stream is opened.

    Returns
    -------
    int or None
        Seconds, or ``None`` when the variable is unset or empty and the
        default of pySEMTools applies.

    Raises
    ------
    ValueError
        If the value is not a positive integer.
    """
    value = os.getenv(OPEN_TIMEOUT_ENV)
    if value is None or not value.strip():
        return None
    try:
        timeout = int(value)
    except ValueError:
        timeout = 0
    if timeout < 1:
        raise ValueError(
            f"{OPEN_TIMEOUT_ENV}={value!r} must be a positive integer "
            "number of seconds."
        )
    return timeout


def default_open_timeout(streamer_class: type = DataStreamer) -> Optional[int]:
    """Return the open timeout the streamer class uses by default. Pure.

    Returns
    -------
    int or None
        Seconds, or ``None`` when the class has no ``timeout_seconds``
        argument (pySEMTools 1.3.0 and older) and the default of ADIOS2
        applies (60 s).
    """
    parameters = inspect.signature(streamer_class.__init__).parameters
    if "timeout_seconds" not in parameters:
        return None
    return parameters["timeout_seconds"].default


def check_open_timeout_support(
    open_timeout: Optional[int],
    streamer_class: type = DataStreamer,
) -> None:
    """Check that a requested open timeout can be honoured. Pure.

    Called on every rank before any stream is opened.

    Raises
    ------
    RuntimeError
        If a timeout was requested but the installed pySEMTools cannot set
        one.
    """
    if open_timeout is None:
        return
    parameters = inspect.signature(streamer_class.__init__).parameters
    if "timeout_seconds" not in parameters:
        raise RuntimeError(
            f"{OPEN_TIMEOUT_ENV}={open_timeout} is set, but the installed "
            "pySEMTools cannot set the stream-open timeout (its "
            "DataStreamer has no 'timeout_seconds' argument). Install the "
            "pySEMTools version of requirements-pod.txt or unset the "
            "variable."
        )


def open_streams(
    comm: MPI.Comm,
    open_timeout: Optional[int] = None,
) -> DataStreamer:
    """Open the two ADIOS2/SST streams shared with Neko.

    Collective: call once on every rank. Opens ``globalArray_f2py`` for
    reading, then ``globalArray_py2f`` for writing, and reads the header
    step. Blocks until Neko has opened its side, at most ``open_timeout``
    seconds for the first stream.

    Parameters
    ----------
    comm : MPI.Comm
        Communicator of the Python ranks.
    open_timeout : int, optional
        Seconds to wait for Neko. ``None``: the default of pySEMTools.
    """
    if open_timeout is None:
        return DataStreamer(comm)
    return DataStreamer(comm, timeout_seconds=open_timeout)


def check_stream_layout(ds, n_ranks: int) -> None:
    """Check what the stream header says about the mesh.

    Pure; called on every rank right after :func:`open_streams`. Every rank
    sees the same header, so all ranks raise together.

    Parameters
    ----------
    ds : DataStreamer
        The opened streams; ``glb_nelv``, ``lxyz``, ``gdim``, ``lx``, ``ly``
        and ``lz`` are read.
    n_ranks : int
        Number of Python ranks.

    Raises
    ------
    RuntimeError
        If the mesh is not three-dimensional, the polynomial order was not
        recovered exactly, or there are more Python ranks than elements.
    """
    if ds.gdim != 3:
        raise RuntimeError(
            f"Neko streams a mesh of dimension {ds.gdim}; POD state "
            "recovery needs a three-dimensional mesh."
        )
    if ds.lx * ds.ly * ds.lz != ds.lxyz:
        raise RuntimeError(
            f"Neko streams {ds.lxyz} points per element, which is not "
            f"lx * ly * lz = {ds.lx} * {ds.ly} * {ds.lz}."
        )
    if ds.glb_nelv < n_ranks:
        raise RuntimeError(
            f"The mesh has {ds.glb_nelv} element(s) but the driver runs on "
            f"{n_ranks} Python ranks; every Python rank needs at least one "
            "element. Use fewer Python ranks."
        )


def check_mode_output_runtime(comm: MPI.Comm, cfg: PODConfig) -> None:
    """Check that the modes can be written with the installed packages.

    Called on every rank before any stream is opened; no MPI communication.
    Nothing is done unless ``write_modes`` is on. On rank 0 the output
    directory is created.

    Raises
    ------
    RuntimeError
        If h5py or the pySEMTools writers cannot be imported, if several
        Python ranks are to write ``vtkhdf`` files without an MPI-enabled
        h5py, or (rank 0) if the output directory cannot be written.
    """
    if not cfg.write_modes:
        return

    try:
        import h5py
        import pysemtools.io.hdf.vtkhdf  # noqa: F401
        import pysemtools.io.wrappers  # noqa: F401
    except ImportError as exc:
        raise RuntimeError(
            'state_recovery.write_modes is true, but the packages that '
            f"write the modes cannot be imported ({exc}). Install h5py or "
            'set "write_modes" to false.'
        ) from exc

    n_ranks = comm.Get_size()
    if (
        cfg.mode_output_format == "vtkhdf"
        and n_ranks > 1
        and not h5py.get_config().mpi
    ):
        raise RuntimeError(
            'state_recovery.output_format = "vtkhdf" on '
            f"{n_ranks} Python ranks needs an h5py built with MPI, but "
            f"h5py {h5py.__version__} here is a serial build. Use "
            '"output_format": "fld", one Python rank, or set '
            '"write_modes" to false.'
        )

    if comm.Get_rank() == 0:
        out_dir, _ = mode_output_base(cfg)
        try:
            if out_dir:
                os.makedirs(out_dir, exist_ok=True)
        except OSError as exc:
            raise RuntimeError(
                "state_recovery.output_file_name = "
                f"{_show(cfg.mode_output_file_name)}: cannot create the "
                f"directory '{out_dir}': {exc.strerror}."
            ) from exc
        if not os.access(out_dir or os.curdir, os.W_OK | os.X_OK):
            raise RuntimeError(
                "state_recovery.output_file_name = "
                f"{_show(cfg.mode_output_file_name)}: the directory "
                f"'{out_dir or os.getcwd()}' is not writable."
            )


def check_working_directory(comm: MPI.Comm) -> None:
    """Check that the coefficient files can be written (rank 0 acts).

    Called on every rank before any stream is opened; no MPI communication.

    Raises
    ------
    RuntimeError
        On rank 0, if the working directory is not writable.
    """
    if comm.Get_rank() != 0:
        return
    if not os.access(os.curdir, os.W_OK | os.X_OK):
        raise RuntimeError(
            f"The working directory '{os.getcwd()}' is not writable; the "
            f"driver writes {TIME_COEFFS_FILE} and {SINGULAR_VALUES_FILE} "
            "there."
        )


def recv_field(ds: DataStreamer, dtype: type) -> np.ndarray:
    """Receive one field from Neko.

    Collective: call on every rank. Blocks until Neko has streamed the next
    step of ``globalArray_f2py``.

    Parameters
    ----------
    ds : DataStreamer
        The opened streams.
    dtype : type
        Floating-point type of the result.

    Returns
    -------
    numpy.ndarray
        The local part of the field, shape ``(nelv, lz, ly, lx)``, in the
        unit Neko holds it in.

    Raises
    ------
    RuntimeError
        If the stream has ended, or if Neko streams anything but double
        precision.
    """
    raw = ds.recieve()
    if raw is None:
        raise RuntimeError(
            "The snapshot stream from Neko ended while a field was "
            f"expected (ADIOS2 step status: {ds.step_status}). Neko has "
            "closed the stream or stopped."
        )
    if raw.dtype != np.float64:
        raise RuntimeError(
            f"Neko streams {raw.dtype} fields, but POD state recovery "
            "needs a double-precision Neko: the driver streams the POD "
            "modes back to Neko in double precision."
        )
    field = get_fld_from_ndarray(raw, ds.lx, ds.ly, ds.lz, ds.nelv)
    return field.astype(dtype, copy=False)


def recv_fields(
    ds: DataStreamer, n_fields: int, dtype: type
) -> list[np.ndarray]:
    """Receive ``n_fields`` consecutive fields, see :func:`recv_field`.

    Collective: call on every rank.
    """
    return [recv_field(ds, dtype) for _ in range(n_fields)]


def make_pod(
    comm: MPI.Comm,
    bm: np.ndarray,
    cfg: PODConfig,
) -> tuple[POD, IoHelp]:
    """Create an empty POD and its snapshot buffer.

    Call on every rank; no MPI communication.

    Parameters
    ----------
    comm : MPI.Comm
        Communicator of the Python ranks.
    bm : numpy.ndarray
        Mass matrix of the local elements, shape ``(nelv, lz, ly, lx)``.
    cfg : PODConfig
        Settings of the driver.

    Returns
    -------
    tuple
        The POD object, updated globally and truncated to
        ``cfg.keep_modes`` modes, and the buffer of ``cfg.batch_size``
        snapshots. The buffer holds the square root of the mass matrix,
        repeated for every field, in ``bm1sqrt`` of shape
        ``(n_fields * n_local, 1)``.
    """
    pod = POD(
        comm,
        number_of_modes_to_update=cfg.keep_modes,
        global_updates=True,
        auto_expand=False,
        bckend="numpy",
    )
    ioh = IoHelp(
        comm,
        number_of_fields=cfg.n_fields,
        batch_size=cfg.batch_size,
        field_size=bm.size,
        field_data_type=cfg.dtype,
        mass_matrix_data_type=cfg.dtype,
    )
    mass_fields = [np.copy(np.sqrt(bm)) for _ in range(cfg.n_fields)]
    ioh.copy_fieldlist_to_xi(mass_fields)
    ioh.bm1sqrt[:, :] = np.copy(ioh.xi[:, :])
    return pod, ioh


def flush_buffer(comm: MPI.Comm, pod: POD, ioh: IoHelp) -> None:
    """Update the POD with a partly filled buffer.

    Collective: call on every rank, at the end of a forward run.
    """
    if ioh.buffer_index > 0 and not ioh.update_from_buffer:
        log(comm, f"POD.update(buff) buffer_index={ioh.buffer_index}")
        pod.update(comm, buff=ioh.buff[:, :ioh.buffer_index])
        ioh.buffer_index = 0


def add_snapshot(
    comm: MPI.Comm,
    pod: POD,
    ioh: IoHelp,
    bm: np.ndarray,
    fields: list[np.ndarray],
    tcur: Optional[float],
    times: list[float],
    energy: EnergyState,
) -> None:
    """Add one snapshot to the buffer and update the POD when it is full.

    Collective: call on every rank. The snapshot is scaled by the square
    root of the mass matrix before it enters the buffer.

    Parameters
    ----------
    comm : MPI.Comm
        Communicator of the Python ranks.
    pod : POD
        The POD to update.
    ioh : IoHelp
        The snapshot buffer of ``pod``.
    bm : numpy.ndarray
        Mass matrix, shape ``(nelv, lz, ly, lx)``.
    fields : list of numpy.ndarray
        The ``n_fields`` fields of the snapshot, each of the shape of
        ``bm``.
    tcur : float or None
        Time of the snapshot since the start of the forward run; appended
        to ``times`` unless ``None``.
    times : list of float
        Times of the snapshots added so far; extended in place.
    energy : EnergyState
        Running snapshot energy; updated in place.
    """
    if tcur is not None:
        times.append(float(tcur))

    energy.add(comm, fields, bm)
    ioh.copy_fieldlist_to_xi(fields)
    ioh.load_buffer(scale_snapshot=True)

    if ioh.update_from_buffer:
        log(comm, f"POD.update(buff) buffer_index={ioh.buffer_index}")
        pod.update(comm, buff=ioh.buff[:, :ioh.buffer_index])
        ioh.buffer_index = 0
        ioh.update_from_buffer = False


def available_modes(pod: POD, keep_modes: int) -> int:
    """Return how many of the ``keep_modes`` modes the POD holds. Pure.

    Fewer snapshots than requested modes give fewer modes.
    """
    if pod.u_1t is None:
        return 0
    return min(keep_modes, pod.u_1t.shape[1])


def build_time_coefficients(
    comm: MPI.Comm,
    pod: POD,
    cfg: PODConfig,
    times: list[float],
) -> tuple[np.ndarray, str, int]:
    """Build the table of time coefficients that Neko interpolates.

    Call on every rank; no MPI communication (the singular values and the
    right singular vectors are held identically on every rank).

    Parameters
    ----------
    comm : MPI.Comm
        Communicator of the Python ranks.
    pod : POD
        The POD after the last update of the forward run.
    cfg : PODConfig
        Settings of the driver.
    times : list of float
        Time of every snapshot since the start of the forward run.

    Returns
    -------
    data : numpy.ndarray
        Shape ``(n_snapshots, 1 + cfg.keep_modes)``: the time, then the
        coefficient of every mode at that time (singular value times right
        singular vector). Columns of modes the POD does not hold are zero.
    header : str
        ``t,a1,...,a<keep_modes>``.
    n_avail : int
        Number of modes the POD holds, at most ``cfg.keep_modes``.

    Raises
    ------
    RuntimeError
        If the number of times differs from the number of snapshots in the
        POD and the case has no fixed time step to rebuild the time axis.
    """
    n_avail = available_modes(pod, cfg.keep_modes)
    if n_avail > 0:
        coeffs = (
            pod.d_1t[:n_avail, None] * pod.vt_1t[:n_avail, :]
        ).T
    else:
        coeffs = np.zeros((0, 0), dtype=np.float64)

    n_snaps = coeffs.shape[0]
    if len(times) == n_snaps:
        time_vec = np.asarray(times, dtype=np.float64)
    elif n_snaps == 0:
        time_vec = np.zeros(0, dtype=np.float64)
    else:
        if cfg.snapshot_dt is None:
            raise RuntimeError(
                f"{len(times)} snapshot times for {n_snaps} snapshots in "
                "the POD, and the case has no case.time.timestep to "
                "rebuild the time axis from."
            )
        if comm.Get_rank() == 0:
            print(
                f"Warning: {len(times)} snapshot times for {n_snaps} "
                "snapshots in the POD; using a uniform time axis with "
                f"spacing {cfg.snapshot_dt}.",
                file=sys.stderr,
                flush=True,
            )
        time_vec = np.arange(n_snaps, dtype=np.float64) * cfg.snapshot_dt

    if coeffs.shape[1] < cfg.keep_modes:
        coeffs = np.hstack(
            [
                coeffs,
                np.zeros(
                    (n_snaps, cfg.keep_modes - coeffs.shape[1]),
                    dtype=coeffs.dtype,
                ),
            ]
        )

    header = "t," + ",".join(f"a{i + 1}" for i in range(cfg.keep_modes))
    return np.column_stack([time_vec, coeffs]), header, n_avail


def write_time_coefficients(
    comm: MPI.Comm,
    data: np.ndarray,
    header: str,
    rotate_existing: bool,
) -> None:
    """Write the time coefficients to ``pod_time_coeffs.csv``.

    Call on every rank; only rank 0 writes. Neko reads the file after the
    driver has answered the end of the forward run, so it must be complete
    before that answer is sent.

    Parameters
    ----------
    comm : MPI.Comm
        Communicator of the Python ranks.
    data : numpy.ndarray
        Table from :func:`build_time_coefficients`.
    header : str
        Its header line; the file has exactly one.
    rotate_existing : bool
        Keep an existing file under a numbered name instead of overwriting
        it.
    """
    if comm.Get_rank() != 0:
        return

    if rotate_existing:
        rotated = rotate_existing_file(TIME_COEFFS_FILE)
        if rotated:
            log(comm, f"archived {TIME_COEFFS_FILE} -> {rotated}")

    np.savetxt(
        TIME_COEFFS_FILE,
        data,
        delimiter=",",
        header=header,
        comments="",
    )


def singular_value_header(keep_modes: int) -> str:
    """Return the header line of ``pod_singular_values.csv``. Pure."""
    return "iteration,total_energy," + ",".join(
        f"sigma{i + 1}" for i in range(keep_modes)
    )


def singular_value_row(
    pod: POD,
    keep_modes: int,
    iteration: int,
) -> np.ndarray:
    """Build one row of ``pod_singular_values.csv``. Pure.

    Returns
    -------
    numpy.ndarray
        Shape ``(2 + keep_modes,)``: the iteration, the sum of the squared
        singular values kept, and the singular values, zero padded.
    """
    if pod.d_1t is None:
        singular_values = np.zeros(0, dtype=np.float64)
    else:
        singular_values = np.asarray(pod.d_1t, dtype=np.float64).reshape(-1)

    if singular_values.size < keep_modes:
        singular_values = np.pad(
            singular_values,
            (0, keep_modes - singular_values.size),
            mode="constant",
        )
    else:
        singular_values = singular_values[:keep_modes]

    total_energy = float(np.sum(singular_values * singular_values))
    return np.concatenate(
        [
            np.array([float(iteration), total_energy], dtype=np.float64),
            singular_values,
        ]
    )


def write_singular_values(
    comm: MPI.Comm,
    pod: POD,
    keep_modes: int,
    iteration: int,
    rotate_existing: bool,
) -> None:
    """Append the singular values of one forward run to their CSV file.

    Call on every rank; only rank 0 writes.

    Parameters
    ----------
    comm : MPI.Comm
        Communicator of the Python ranks.
    pod : POD
        The POD after the last update of the forward run.
    keep_modes : int
        Number of singular values per row.
    iteration : int
        Counter of forward runs in this process, from 1.
    rotate_existing : bool
        Start a new file with a header, keeping an existing one under a
        numbered name; otherwise append.
    """
    if comm.Get_rank() != 0:
        return

    path = SINGULAR_VALUES_FILE
    if rotate_existing:
        rotated = rotate_existing_file(path)
        if rotated:
            log(comm, f"archived {path} -> {rotated}")

    mode = "w" if rotate_existing else "a"
    row = singular_value_row(pod, keep_modes, iteration)
    fmt = ["%d", "%.18e"] + ["%.18e"] * keep_modes

    with open(path, mode, encoding="utf-8") as handle:
        if rotate_existing:
            handle.write(singular_value_header(keep_modes) + "\n")
        np.savetxt(
            handle,
            row.reshape(1, -1),
            delimiter=",",
            fmt=fmt,
        )


def report_energy_capture(
    pod: POD,
    energy: EnergyState,
    keep_modes: int,
) -> None:
    """Print the share of the snapshot energy every mode captures.

    Rank 0 only. The share of a mode is its squared singular value over the
    summed energy of all snapshots, in per cent.
    """
    if energy.total <= 0.0 or energy.count == 0:
        print("POD energy capture: no snapshot energy available.", flush=True)
        return

    singular_values = pod.d_1t
    if singular_values is None or singular_values.size == 0:
        print("POD energy capture: no singular values available.", flush=True)
        return

    energies = np.asarray(singular_values, dtype=np.float64) ** 2
    fractions = 100.0 * energies / energy.total
    n_report = min(keep_modes, fractions.size)

    print("POD energy capture (% of snapshot energy):", flush=True)
    for idx in range(n_report):
        print(f"  mode {idx + 1}: {fractions[idx]:.6f}%", flush=True)
    print(
        f"  sum first {n_report}: "
        f"{np.sum(fractions[:n_report]):.6f}%",
        flush=True,
    )


def stream_mode_fields(
    ds: DataStreamer,
    ioh: IoHelp,
    pod: POD,
    cfg: PODConfig,
    zero_field: np.ndarray,
    n_avail: int,
) -> None:
    """Send the POD modes to Neko.

    Collective: call on every rank. One step of ``globalArray_py2f`` per
    field, mode by mode, each mode as u, v, w and the scalar if there is
    one: ``cfg.keep_modes * cfg.n_fields`` steps. Neko reads them in the
    same order. Modes the POD does not hold are sent as zeros.

    Parameters
    ----------
    ds : DataStreamer
        The opened streams.
    ioh : IoHelp
        The snapshot buffer, used to split a mode into fields.
    pod : POD
        The POD with its modes already divided by the square root of the
        mass matrix.
    cfg : PODConfig
        Settings of the driver.
    zero_field : numpy.ndarray
        ``n_local`` zeros.
    n_avail : int
        Number of modes the POD holds.
    """
    for idx in range(cfg.keep_modes):
        for field in mode_fields_1d(
            ioh, pod, cfg, zero_field, n_avail, idx
        ):
            ds.stream(field.astype(cfg.dtype, copy=False))


def mode_fields_1d(
    ioh: IoHelp,
    pod: POD,
    cfg: PODConfig,
    zero_field: np.ndarray,
    n_avail: int,
    idx: int,
) -> list[np.ndarray]:
    """Return the fields of mode ``idx`` (from 0) as flat arrays.

    Any rank; no MPI communication.

    Returns
    -------
    list of numpy.ndarray
        ``cfg.n_fields`` arrays of ``n_local`` values; ``zero_field``
        repeated when the POD does not hold the mode.
    """
    if idx < n_avail:
        return ioh.split_narray_to_1dfields(pod.u_1t[:, idx])
    return [zero_field for _ in range(cfg.n_fields)]


def fld_mode_output_paths(cfg: PODConfig) -> tuple[str, str, str]:
    """Return directory, file base and index file of fld output. Pure.

    The mode files are ``<base>.f00000``, ``<base>.f00001``, ... and the
    index file is ``<base>.nek5000``, with ``<base> = <stem>0``.
    """
    out_dir, out_stem = mode_output_base(cfg)
    sample_base = os.path.join(out_dir, f"{out_stem}0")
    meta_path = os.path.join(out_dir, f"{out_stem}0.nek5000")
    return out_dir, sample_base, meta_path


def ensure_mode_output_dir(comm: MPI.Comm, out_dir: str) -> None:
    """Create the output directory. Collective: call on every rank.

    Rank 0 creates it; a barrier keeps the other ranks from writing first.
    """
    if comm.Get_rank() == 0 and out_dir:
        os.makedirs(out_dir, exist_ok=True)
    comm.Barrier()


def fld_mode_field_names(n_total: int) -> list[str]:
    """Return the fld field names used for ``n_total`` mode fields. Pure.

    An fld file names its fields p, u, v, w, t, s0, s1, ...; the mode
    fields are stored under these names in stream order.

    Raises
    ------
    ValueError
        Unless ``1 <= n_total <= 99``.
    """
    if n_total < 1 or n_total > MAX_FLD_FIELDS:
        raise ValueError(
            f"Unsupported number of POD output fields: {n_total}"
        )

    if n_total == 1:
        return ["p"]
    if n_total == 2:
        return ["p", "t"]
    if n_total == 3:
        return ["u", "v", "w"]
    if n_total == 4:
        return ["p", "u", "v", "w"]

    names = ["p", "u", "v", "w", "t"]
    names.extend(f"s{i}" for i in range(n_total - 5))
    return names


def build_mode_output_data(
    ioh: IoHelp,
    pod: POD,
    cfg: PODConfig,
    zero_field: np.ndarray,
    n_avail: int,
    field_names: list[str],
) -> dict[str, np.ndarray]:
    """Collect every field of every mode under its output name.

    Any rank; no MPI communication. Holds a second copy of all modes.

    Returns
    -------
    dict
        ``cfg.keep_modes * cfg.n_fields`` flat arrays of ``n_local`` values
        in the output precision, keyed by ``field_names`` in stream order.
    """
    flat_fields = []
    for mode_idx in range(cfg.keep_modes):
        flat_fields.extend(
            mode_fields_1d(ioh, pod, cfg, zero_field, n_avail, mode_idx)
        )

    return {
        name: np.asarray(field, dtype=cfg.mode_output_dtype)
        for name, field in zip(field_names, flat_fields)
    }


def write_nek_index_file(
    comm: MPI.Comm,
    sample_base: str,
    meta_path: str,
    n_steps: int,
) -> None:
    """Write the ``.nek5000`` index of the fld mode files.

    Call on every rank; only rank 0 writes.

    Parameters
    ----------
    comm : MPI.Comm
        Communicator of the Python ranks.
    sample_base : str
        File base from :func:`fld_mode_output_paths`.
    meta_path : str
        Path of the index file.
    n_steps : int
        Number of mode files written so far.
    """
    if comm.Get_rank() != 0:
        return

    series_name = os.path.basename(sample_base[:-1])
    with open(meta_path, "w", encoding="utf-8") as handle:
        handle.write(
            f"filetemplate:         {series_name}%01d.f%05d\n"
        )
        handle.write(f"firsttimestep: {0:5d}\n")
        handle.write(f"numtimesteps: {n_steps:5d}\n")


def vtk_mode_field_names(cfg: PODConfig) -> list[str]:
    """Return the point-data names of vtkhdf mode output. Pure.

    ``u_mode_1, v_mode_1, w_mode_1[, s_mode_1], u_mode_2, ...`` in stream
    order.
    """
    names = []
    for mode_idx in range(cfg.keep_modes):
        names.extend(
            [
                f"u_mode_{mode_idx + 1}",
                f"v_mode_{mode_idx + 1}",
                f"w_mode_{mode_idx + 1}",
            ]
        )
        if cfg.include_scalar:
            names.append(f"s_mode_{mode_idx + 1}")
    return names


def vtk_mode_output_path(
    cfg: PODConfig,
    output_index: int,
) -> tuple[str, str, str]:
    """Return directory, file and mesh link of vtkhdf output. Pure.

    The file is ``<stem>_<output_index:05d>.vtkhdf``; files after the first
    link to the mesh stored in the first.
    """
    out_dir, out_stem = mode_output_base(cfg)
    vtk_path = os.path.join(out_dir, f"{out_stem}_{output_index:05d}.vtkhdf")
    mesh_link = f"{out_stem}_{0:05d}.vtkhdf"
    return out_dir, vtk_path, mesh_link


def write_modes_to_vtkhdf(
    comm: MPI.Comm,
    mesh: Mesh,
    ioh: IoHelp,
    pod: POD,
    cfg: PODConfig,
    zero_field: np.ndarray,
    n_avail: int,
    output_index: int,
) -> int:
    """Write all modes to one vtkhdf file.

    Collective: call on every rank. With more than one Python rank the
    file is written through MPI-IO, which needs an h5py built with MPI.

    Returns
    -------
    int
        ``output_index + 1``.
    """
    from pysemtools.io.hdf.vtkhdf import VTKHDFFile

    out_dir, vtk_path, mesh_link = vtk_mode_output_path(
        cfg, output_index
    )
    ensure_mode_output_dir(comm, out_dir)
    mode_data = build_mode_output_data(
        ioh,
        pod,
        cfg,
        zero_field,
        n_avail,
        vtk_mode_field_names(cfg),
    )

    vtk_file = VTKHDFFile(
        comm,
        vtk_path,
        "w",
        parallel=comm.Get_size() > 1,
    )

    if output_index == 0:
        vtk_file.write_mesh_data(mesh.x, mesh.y, mesh.z)
    else:
        vtk_file.link_to_existing_mesh(mesh_link)

    for name, field in mode_data.items():
        vtk_file.write_point_data(name, field)

    vtk_file.close()
    return output_index + 1


def write_modes_to_disk(
    comm: MPI.Comm,
    mesh: Mesh,
    ioh: IoHelp,
    pod: POD,
    cfg: PODConfig,
    zero_field: np.ndarray,
    n_avail: int,
    output_index: int,
) -> int:
    """Write the modes of one forward run to disk, if asked to.

    Collective: call on every rank, after the modes were sent to Neko. Does
    nothing unless ``cfg.write_modes`` is on. All modes of one forward run
    go into one file; ``output_index`` numbers the files from 0 in every
    process, so a restarted job overwrites the files of the previous one.

    Parameters
    ----------
    comm : MPI.Comm
        Communicator of the Python ranks.
    mesh : Mesh
        The mesh of the local elements.
    ioh : IoHelp
        The snapshot buffer, used to split a mode into fields.
    pod : POD
        The POD with its modes divided by the square root of the mass
        matrix.
    cfg : PODConfig
        Settings of the driver.
    zero_field : numpy.ndarray
        ``n_local`` zeros.
    n_avail : int
        Number of modes the POD holds.
    output_index : int
        Index of the file to write.

    Returns
    -------
    int
        Index of the next file: ``output_index + 1`` after a write.
    """
    if not cfg.write_modes:
        return output_index

    fmt = cfg.mode_output_format
    if fmt in FLD_OUTPUT_FORMATS:
        from pysemtools.io.wrappers import write_data

        out_dir, sample_base, meta_path = fld_mode_output_paths(cfg)
        ensure_mode_output_dir(comm, out_dir)

        mode_data = build_mode_output_data(
            ioh,
            pod,
            cfg,
            zero_field,
            n_avail,
            fld_mode_field_names(cfg.keep_modes * cfg.n_fields),
        )

        write_data(
            comm,
            fname=f"{sample_base}.f{output_index:05d}",
            data_dict=mode_data,
            parallel_io=False,
            dtype=cfg.mode_output_dtype,
            msh=[mesh.x, mesh.y, mesh.z],
            write_mesh=output_index == 0,
        )
        comm.Barrier()
        write_nek_index_file(
            comm,
            sample_base,
            meta_path,
            output_index + 1,
        )
        comm.Barrier()
        return output_index + 1

    if fmt == "vtkhdf":
        return write_modes_to_vtkhdf(
            comm,
            mesh,
            ioh,
            pod,
            cfg,
            zero_field,
            n_avail,
            output_index,
        )

    raise ValueError(f"Unsupported output_format '{fmt}'")
