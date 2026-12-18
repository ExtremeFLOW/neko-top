#!/usr/bin/env python3

"""MPI plumbing shared by the Python peers of a coupled Neko launch.

Neko and the Python peer are two programs of one MPI launch (MPMD), so they
share ``MPI_COMM_WORLD``. This module holds what both the POD driver
(``pod_state_recover.py``) and the control-channel regression peer need:

- the communicator split that separates the Python ranks from the Neko
  ranks (:func:`make_local_comm`);
- the control channel between the two root ranks (:class:`CtrlClient`), the
  counterpart of ``ctrl_stream_t`` in ``sources/neko_ext/neko_ctrl_mod.f90``;
- the failure handling that turns an uncaught exception on any Python rank
  into an abort of the whole MPI job (:func:`install_abort_hook`,
  :func:`run_guarded`).

Environment variables (set by the launcher for the Python program):

``NEKO_COMM_ID``
    Colour of the Python ranks in the split of ``MPI_COMM_WORLD``. A Neko
    built with ADIOS2 splits the world with colour 0, so the value must be a
    positive integer. The launchers use 1.
``NEKO_CTRL_PEER_ROOT``
    World rank of Neko's rank 0, the only rank the control channel talks to.

Control protocol. All messages travel on ``MPI_COMM_WORLD`` between Neko's
rank 0 and rank 0 of the Python communicator:

- ``mode`` describes the coarse solver stage, ``phase`` the synchronisation
  point inside that stage.
- ``MODE_IDLE`` + ``PHASE_INIT`` is a one-off start-up tick that proves the
  control channel is alive. The Python driver ignores it.
- ``MODE_FORWARD`` + ``PHASE_FWD_RUNNING`` means Neko is in the forward
  solve and is streaming one snapshot to Python.
- ``MODE_FORWARD`` + ``PHASE_FWD_DONE`` means the forward window is
  complete. Neko is now blocked at the forward-to-adjoint boundary while
  Python finalises the POD basis, writes outputs and prepares the adjoint
  data.
- ``MODE_ADJOINT`` + ``PHASE_ADJ_RUNNING`` is Python's reply that the POD
  modes and the time coefficients are ready, so Neko may enter the adjoint
  restore. Neko also sends it once per adjoint run; Python ignores that.
- ``MODE_ADJOINT`` + ``PHASE_ADJ_DONE`` means the previous window is over.
  Neko sends it on reset after an adjoint pass, or after a forward run that
  saved any step, so it also ends a forward window that had no adjoint
  pass. The Python side discards the old POD state and waits for a new
  forward window.
- ``MODE_STOP`` is the terminal shutdown message. Neko pairs it with
  ``PHASE_ADJ_DONE`` as a placeholder; the phase carries no meaning once
  ``MODE_STOP`` is seen.

A state message is three 32-bit integers ``(mode, phase, step)`` on tag
``CTRL_TAG_STATE_INT`` followed by one 64-bit real time, in the time unit
of the case, on tag ``CTRL_TAG_STATE_REAL``. With ``PHASE_FWD_RUNNING`` the
real is the time of the snapshot counted from the start of the forward run
(saved steps times the time step); with ``PHASE_FWD_DONE`` and
``PHASE_ADJ_RUNNING`` it is the absolute simulation time of the case; every
other message carries 0. A command is two 32-bit integers
``(mode, phase)`` on tag ``CTRL_TAG_CMD``.
"""

import os
import sys
import traceback
from typing import Callable
from typing import Optional
from typing import TextIO

import numpy as np
from mpi4py import MPI


MODE_IDLE = 0
MODE_FORWARD = 1
MODE_ADJOINT = 2
MODE_STOP = 9

PHASE_INIT = 0
PHASE_FWD_RUNNING = 10
PHASE_FWD_DONE = 11
PHASE_ADJ_RUNNING = 20
PHASE_ADJ_DONE = 21

CTRL_TAG_STATE_INT = 4101
CTRL_TAG_STATE_REAL = 4102
CTRL_TAG_CMD = 4103

COMM_ID_ENV = "NEKO_COMM_ID"
PEER_ROOT_ENV = "NEKO_CTRL_PEER_ROOT"

# Colour of Neko's own split of MPI_COMM_WORLD (ADIOS2 builds of Neko).
NEKO_WORLD_COLOUR = 0


def abort_job(
    world: Optional[MPI.Comm] = None,
    exc: Optional[BaseException] = None,
    code: int = 1,
    stream: Optional[TextIO] = None,
) -> None:
    """Report an error with the rank and abort the whole MPI job.

    Called on the rank that failed, on any rank. Every line of the traceback
    is written to ``stream`` with the world rank as prefix and flushed, then
    standard output is flushed, and ``world.Abort`` takes down every process
    of the launch, Neko included. The abort happens even when one of the
    streams cannot be written. Without this a failed rank would leave the
    other Python ranks and Neko blocked in MPI calls until the wall-clock
    limit.

    Parameters
    ----------
    world : MPI.Comm, optional
        Communicator to abort. Default ``MPI.COMM_WORLD``.
    exc : BaseException, optional
        Exception to report. Default: the exception being handled.
    code : int, optional
        Error code handed to ``MPI_Abort``; zero is replaced by 1.
    stream : file object, optional
        Where the report goes. Default ``sys.stderr``.
    """
    if world is None:
        world = MPI.COMM_WORLD
    if stream is None:
        stream = sys.stderr
    if exc is None:
        exc = sys.exc_info()[1]
    if code == 0:
        code = 1

    try:
        tag = f"[py world r={world.Get_rank()}/{world.Get_size()}]"
    except Exception:  # MPI not initialised or already finalised.
        tag = "[py world r=?]"

    if exc is None:
        text = ["Aborting without an active exception.\n"]
    else:
        text = traceback.format_exception(type(exc), exc, exc.__traceback__)
    lines = "".join(text).splitlines()
    lines.append(f"Aborting the MPI job with error code {code}.")

    # The report goes out first and on its own: it must not depend on the
    # state of standard output (full file system, closed pipe). Whatever
    # fails here, the job is aborted.
    try:
        try:
            stream.write("".join(f"{tag} {line}\n" for line in lines))
            stream.flush()
        finally:
            try:
                sys.stdout.flush()
            except Exception:  # Nothing more can be done for this stream.
                pass
    finally:
        world.Abort(code)


def install_abort_hook(world: Optional[MPI.Comm] = None) -> None:
    """Make every uncaught exception of this process abort the MPI job.

    Replaces ``sys.excepthook`` by a call of :func:`abort_job`. Call it on
    every rank, as early as possible: installed before the remaining imports
    of a script it also covers an import error on one node. It does not see
    ``SystemExit``; wrap the entry point in :func:`run_guarded` for that.

    Parameters
    ----------
    world : MPI.Comm, optional
        Communicator to abort. Default ``MPI.COMM_WORLD``.
    """

    def abort_excepthook(_exc_type, exc, exc_traceback) -> None:
        """Report the uncaught exception and abort the MPI job."""
        abort_job(world, exc.with_traceback(exc_traceback))

    sys.excepthook = abort_excepthook


def run_guarded(
    func: Callable[..., object],
    *args: object,
    world: Optional[MPI.Comm] = None,
) -> object:
    """Run ``func(*args)`` and abort the MPI job if it does not succeed.

    Called on every rank around the entry point of a Python peer. Any
    exception, a keyboard interrupt and a ``SystemExit`` with a non-zero
    status included, ends in :func:`abort_job`. A normal return and a
    ``SystemExit`` with status zero or ``None`` pass through, so a clean
    shutdown still ends with exit status 0 and a regular ``MPI_Finalize``.

    Parameters
    ----------
    func : callable
        Entry point to run.
    *args
        Positional arguments of ``func``.
    world : MPI.Comm, optional
        Communicator to abort on failure. Default ``MPI.COMM_WORLD``.

    Returns
    -------
    object
        Whatever ``func`` returns.
    """
    try:
        return func(*args)
    except SystemExit as exc:
        if exc.code is None or exc.code == 0:
            raise
        abort_job(world, exc)
    except BaseException as exc:
        abort_job(world, exc)
    return None


def get_comm_color() -> int:
    """Return the colour of the Python ranks, read from ``NEKO_COMM_ID``.

    Pure; called on every rank before the communicator split.

    Returns
    -------
    int
        The colour, a positive integer.

    Raises
    ------
    ValueError
        If the variable is unset, not an integer, or not positive. A Neko
        built with ADIOS2 splits ``MPI_COMM_WORLD`` with colour 0, so an
        unset variable or a zero would leave the two programs issuing
        mismatched collective calls and the launch would hang.
    """
    value = os.getenv(COMM_ID_ENV)
    if value is None or not value.strip():
        raise ValueError(
            f"{COMM_ID_ENV} is not set. The Python peer needs a positive "
            f"integer that differs from Neko's colour {NEKO_WORLD_COLOUR}; "
            "the launchers use 1."
        )
    try:
        comm_color = int(value)
    except ValueError as exc:
        raise ValueError(
            f"{COMM_ID_ENV}={value!r} is not an integer."
        ) from exc
    if comm_color <= NEKO_WORLD_COLOUR:
        raise ValueError(
            f"{COMM_ID_ENV}={comm_color} is not allowed for the Python "
            f"peer: Neko splits MPI_COMM_WORLD with colour "
            f"{NEKO_WORLD_COLOUR}, so the Python ranks need a positive "
            "integer; the launchers use 1."
        )
    return comm_color


def get_peer_root(world_size: Optional[int] = None) -> int:
    """Return the world rank of Neko's rank 0, from ``NEKO_CTRL_PEER_ROOT``.

    Pure; called on every rank (only rank 0 of the Python communicator uses
    the value for communication).

    Parameters
    ----------
    world_size : int, optional
        Number of ranks in ``MPI_COMM_WORLD``. When given, the rank is also
        checked against it.

    Returns
    -------
    int
        World rank of the control peer.

    Raises
    ------
    ValueError
        If the variable is unset, not an integer, negative, or not a rank of
        a world of ``world_size`` ranks.
    """
    value = os.getenv(PEER_ROOT_ENV)
    if value is None or not value.strip():
        raise ValueError(
            f"{PEER_ROOT_ENV} is not set. It must hold the rank of Neko's "
            "rank 0 in MPI_COMM_WORLD."
        )
    try:
        peer_root = int(value)
    except ValueError as exc:
        raise ValueError(
            f"{PEER_ROOT_ENV}={value!r} is not an integer."
        ) from exc
    if peer_root < 0 or (world_size is not None and peer_root >= world_size):
        raise ValueError(not_in_world_message(peer_root, world_size))
    return peer_root


def not_in_world_message(peer_root: int, world_size: Optional[int]) -> str:
    """Return the error text for a peer root outside the world. Pure.

    Neko-TOP (``neko_ctrl_mod.f90``) applies the same rule and reports it
    in the same form, so that the two programs report a wrong
    ``NEKO_CTRL_PEER_ROOT`` alike.

    Parameters
    ----------
    peer_root : int
        World rank from ``NEKO_CTRL_PEER_ROOT``.
    world_size : int, optional
        Number of ranks in ``MPI_COMM_WORLD``, if known.
    """
    text = f"{PEER_ROOT_ENV} is {peer_root}, not a rank of MPI_COMM_WORLD"
    if world_size is None:
        return text + "."
    return text + f", which has {world_size} rank(s)."


def make_local_comm(world: MPI.Comm) -> MPI.Comm:
    """Split the Python ranks off ``MPI_COMM_WORLD``.

    Collective on ``world``, called once on every Python rank; it matches
    the first ``MPI_Comm_split`` of an ADIOS2 build of Neko. The world rank
    is the key, so the Python ranks keep their relative order.

    Parameters
    ----------
    world : MPI.Comm
        ``MPI_COMM_WORLD`` of the coupled launch.

    Returns
    -------
    MPI.Comm
        Communicator holding the Python ranks only.

    Raises
    ------
    ValueError
        If ``NEKO_COMM_ID`` is not usable, see :func:`get_comm_color`.
    """
    return world.Split(get_comm_color(), world.Get_rank())


def local_world_ranks(world: MPI.Comm, comm: MPI.Comm) -> list[int]:
    """Return the world ranks of the members of ``comm``, in ``comm`` order.

    Local operation, any rank.

    Parameters
    ----------
    world : MPI.Comm
        ``MPI_COMM_WORLD`` of the coupled launch.
    comm : MPI.Comm
        Communicator returned by :func:`make_local_comm`.

    Returns
    -------
    list of int
        ``comm.Get_size()`` world ranks.
    """
    local_group = comm.Get_group()
    world_group = world.Get_group()
    try:
        ranks = MPI.Group.Translate_ranks(
            local_group, list(range(local_group.Get_size())), world_group
        )
    finally:
        local_group.Free()
        world_group.Free()
    return [int(rank) for rank in ranks]


def check_peer_root(
    peer_root: int,
    world_size: int,
    python_world_ranks: list[int],
) -> None:
    """Check that the control peer is a rank of the other program.

    Pure; called on every rank after the communicator split and before any
    stream is opened. Neko-TOP applies the same rule to its own value: the
    peer root must be inside the world and not one of the program's own
    ranks.

    Parameters
    ----------
    peer_root : int
        World rank from ``NEKO_CTRL_PEER_ROOT``.
    world_size : int
        Number of ranks in ``MPI_COMM_WORLD``.
    python_world_ranks : list of int
        World ranks of the Python communicator, from
        :func:`local_world_ranks`.

    Raises
    ------
    ValueError
        If ``peer_root`` is outside the world, if it is one of the Python
        ranks, or if the Python ranks fill the whole world (Neko is not
        part of the launch).
    """
    if not 0 <= peer_root < world_size:
        raise ValueError(not_in_world_message(peer_root, world_size))
    if len(python_world_ranks) >= world_size:
        raise ValueError(
            f"All {world_size} rank(s) of MPI_COMM_WORLD belong to the "
            "Python peer: Neko is not part of this launch. Start both "
            "programs with one mpirun/srun (MPMD)."
        )
    if peer_root in python_world_ranks:
        raise ValueError(
            f"{PEER_ROOT_ENV} is {peer_root}, a rank of the Python peer "
            f"(world ranks {min(python_world_ranks)} to "
            f"{max(python_world_ranks)}), but it must be the world rank of "
            "Neko's rank 0."
        )


class CtrlClient:
    """Python end of the control channel; used on Python rank 0 only.

    Parameters
    ----------
    world : MPI.Comm
        ``MPI_COMM_WORLD`` of the coupled launch.
    peer_root : int
        World rank of Neko's rank 0.
    debug : bool
        Print every message received and sent.
    """

    def __init__(
        self,
        world: MPI.Comm,
        peer_root: int,
        debug: bool,
    ):
        self.debug = debug
        self.world = world
        self.peer_root = peer_root

    def read_state(self) -> tuple[int, int, int, float]:
        """Block until Neko sends its next state and return it.

        Returns
        -------
        tuple
            ``(mode, phase, step, time)``: the ``MODE_*`` and ``PHASE_*``
            constants, the time-step counter Neko attached, and the time
            in the time unit of the case: for ``PHASE_FWD_RUNNING`` the
            snapshot time counted from the start of the forward run, for
            ``PHASE_FWD_DONE`` and ``PHASE_ADJ_RUNNING`` the absolute
            simulation time, otherwise 0.
        """
        state_i = np.zeros(3, dtype=np.int32)
        state_t = np.zeros(1, dtype=np.float64)

        self.world.Recv(
            [state_i, MPI.INT],
            source=self.peer_root,
            tag=CTRL_TAG_STATE_INT,
        )
        self.world.Recv(
            [state_t, MPI.DOUBLE],
            source=self.peer_root,
            tag=CTRL_TAG_STATE_REAL,
        )

        result = (
            int(state_i[0]),
            int(state_i[1]),
            int(state_i[2]),
            float(state_t[0]),
        )
        if self.debug:
            print(
                "recv_state mode="
                f"{result[0]} phase={result[1]} "
                f"step={result[2]} t={result[3]}",
                flush=True,
            )
        return result

    def send_cmd(self, mode_cmd: int, phase_cmd: int) -> None:
        """Send a command to Neko's rank 0.

        Parameters
        ----------
        mode_cmd : int
            One of the ``MODE_*`` constants.
        phase_cmd : int
            One of the ``PHASE_*`` constants.
        """
        if self.debug:
            print(
                f"send_cmd mode={mode_cmd} phase={phase_cmd}",
                flush=True,
            )
        cmd = np.asarray([mode_cmd, phase_cmd], dtype=np.int32)
        self.world.Send(
            [cmd, MPI.INT],
            dest=self.peer_root,
            tag=CTRL_TAG_CMD,
        )
