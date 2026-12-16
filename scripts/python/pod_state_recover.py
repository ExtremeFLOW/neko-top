#!/usr/bin/env python3

"""POD state-recovery driver: the Python program of a coupled Neko-TOP run.

Usage, as one program of an MPMD launch next to Neko-TOP::

    NEKO_COMM_ID=1 NEKO_CTRL_PEER_ROOT=<world rank of Neko's rank 0> \\
        python pod_state_recover.py <case-file>

The case file is the one Neko-TOP runs; its ``state_recovery`` block must
have ``"type": "pod"``. Both programs must run in the same working
directory. The number of Python ranks is independent of the number of Neko
ranks.

What the driver does:

1. Start-up. It checks its environment and the case file, splits its ranks
   off ``MPI_COMM_WORLD``, opens the two ADIOS2/SST streams (snapshots from
   Neko first, then modes to Neko), and receives the mesh and the initial
   state, which becomes the snapshot at time 0.
2. Forward run. For every state message of Neko it receives one snapshot
   (u, v, w, and the scalar if the case has one) and adds it to an
   incremental, mass-weighted POD truncated to ``n_modes`` modes.
3. End of the forward run. It writes ``pod_time_coeffs.csv`` (time and one
   coefficient per mode for every snapshot) and appends to
   ``pod_singular_values.csv``, tells Neko to go on, streams the modes to
   Neko and, if asked, writes them to disk.
4. End of the adjoint run. It discards the POD and starts a new one from
   the initial state.
5. Stop message. It closes the streams and exits with status 0.

Failure handling: an uncaught exception on any rank prints its traceback
with the rank on standard error and aborts ``MPI_COMM_WORLD`` with a
non-zero error code, which also stops Neko. The command line, the
environment and the case file are checked before the first MPI call shared
with Neko, the split of ``MPI_COMM_WORLD``. The checks that need the rank or
the size of the Python communicator (the peer root, a writable working
directory, and with ``write_modes`` the h5py import and the mode output
directory) follow right after the split, before any stream is opened.

Environment variables: ``NEKO_COMM_ID`` and ``NEKO_CTRL_PEER_ROOT`` (see
``neko_communicator.py``), ``NEKO_POD_OPEN_TIMEOUT`` (see
``pod_state_recover_tools.py``), and ``PYSEMTOOLS_HIDE_LOG=1`` to silence
the log of pySEMTools.
"""

import os
import sys
from typing import Optional

from mpi4py import MPI

from neko_communicator import install_abort_hook

if __name__ == "__main__":
    # Installed before the remaining imports, so that a package missing on
    # one node aborts the whole launch instead of leaving Neko and the other
    # ranks waiting for this one. mpi4py and numpy (which neko_communicator
    # imports) are loaded before the hook and are not covered.
    install_abort_hook(MPI.COMM_WORLD)

import numpy as np  # noqa: E402

from pysemtools.datatypes.coef import Coef  # noqa: E402
from pysemtools.datatypes.msh import Mesh  # noqa: E402
from pysemtools.io.adios2.stream import DataStreamer  # noqa: E402
from pysemtools.rom.io_help import IoHelp  # noqa: E402
from pysemtools.rom.pod import POD  # noqa: E402

from neko_communicator import (  # noqa: E402
    MODE_ADJOINT,
    MODE_FORWARD,
    MODE_IDLE,
    MODE_STOP,
    PHASE_ADJ_DONE,
    PHASE_ADJ_RUNNING,
    PHASE_FWD_DONE,
    PHASE_FWD_RUNNING,
    PHASE_INIT,
    CtrlClient,
    check_peer_root,
    get_comm_color,
    get_peer_root,
    local_world_ranks,
    make_local_comm,
    run_guarded,
)
from pod_state_recover_tools import (  # noqa: E402
    EnergyState,
    PODConfig,
    add_snapshot,
    build_time_coefficients,
    check_mode_output_runtime,
    check_open_timeout_support,
    check_stream_layout,
    check_working_directory,
    default_open_timeout,
    flush_buffer,
    get_open_timeout,
    load_pod_config,
    make_pod,
    open_streams,
    recv_field,
    recv_fields,
    report_energy_capture,
    set_debug,
    stream_mode_fields,
    write_modes_to_disk,
    write_singular_values,
    write_time_coefficients,
)

# States of Neko that need no action from the driver: the start-up tick and
# Neko's own notice that the adjoint run has started.
IGNORED_STATES = (
    (MODE_IDLE, PHASE_INIT),
    (MODE_ADJOINT, PHASE_ADJ_RUNNING),
)


def case_path_from_args(argv: list[str]) -> str:
    """Return the absolute path of the case file named on the command line.

    Pure; called on every rank.

    Parameters
    ----------
    argv : list of str
        ``sys.argv``: the script name, then the case file.

    Raises
    ------
    ValueError
        If no case file is named.
    """
    if len(argv) < 2 or not argv[1].strip():
        script = os.path.basename(argv[0]) if argv else "pod_state_recover.py"
        raise ValueError(f"No case file given. Usage: {script} <case-file>")
    return os.path.abspath(argv[1])


def describe_open_timeout(open_timeout: Optional[int]) -> str:
    """Describe the stream-open timeout in effect, for the start-up line.

    Pure; rank 0.

    Parameters
    ----------
    open_timeout : int or None
        Seconds from ``NEKO_POD_OPEN_TIMEOUT``, ``None`` when unset.
    """
    if open_timeout is not None:
        return f"{open_timeout} s"
    default = default_open_timeout(DataStreamer)
    if default is None:
        return "ADIOS2 default"
    return f"{default} s (pySEMTools default)"


def init_runtime(
    comm: MPI.Comm,
    cfg: PODConfig,
    open_timeout: Optional[int] = None,
) -> tuple[
    DataStreamer,
    Mesh,
    np.ndarray,
    POD,
    IoHelp,
    list[np.ndarray],
]:
    """Open the streams and build the mesh, the mass matrix and the POD.

    Collective: call once on every rank. Blocks until Neko has opened its
    side of the streams and has streamed the mesh and the initial state.

    Parameters
    ----------
    comm : MPI.Comm
        Communicator of the Python ranks.
    cfg : PODConfig
        Settings of the driver.
    open_timeout : int, optional
        Seconds to wait for Neko when opening the snapshot stream.

    Returns
    -------
    ds : DataStreamer
        The opened streams.
    mesh : Mesh
        Mesh of the local elements; coordinates ``(nelv, lz, ly, lx)`` in
        the length unit of the case.
    bm : numpy.ndarray
        Mass matrix of the local elements, same shape.
    pod : POD
        An empty POD.
    ioh : IoHelp
        Its snapshot buffer.
    initial_fields : list of numpy.ndarray
        The fields of the initial state, each of the shape of ``bm``.
    """
    ds = open_streams(comm, open_timeout)
    check_stream_layout(ds, comm.Get_size())

    x = recv_field(ds, cfg.dtype)
    y = recv_field(ds, cfg.dtype)
    z = recv_field(ds, cfg.dtype)

    initial_fields = recv_fields(ds, cfg.n_fields, cfg.dtype)

    mesh = Mesh(comm, x=x, y=y, z=z, create_connectivity=False)
    coef = Coef(mesh, comm)
    pod, ioh = make_pod(comm, coef.B, cfg)
    return ds, mesh, coef.B, pod, ioh, initial_fields


def main(argv: list[str]) -> None:
    """Run the driver until Neko sends the stop message.

    Called on every Python rank. Returns after a clean shutdown; every
    failure is raised as an exception, which the caller turns into an abort
    of the MPI job.

    Parameters
    ----------
    argv : list of str
        ``sys.argv``.
    """
    world = MPI.COMM_WORLD

    # Checks that need no peer come first: a failure here aborts the launch
    # before the first collective call shared with Neko.
    case_path = case_path_from_args(argv)
    get_comm_color()
    peer_root = get_peer_root(world.Get_size())
    open_timeout = get_open_timeout()
    check_open_timeout_support(open_timeout)
    _, cfg = load_pod_config(case_path)
    set_debug(cfg.debug)

    comm = make_local_comm(world)
    rank = comm.Get_rank()
    check_peer_root(
        peer_root, world.Get_size(), local_world_ranks(world, comm)
    )
    check_working_directory(comm)
    check_mode_output_runtime(comm, cfg)

    if rank == 0:
        print(
            f"POD driver: {comm.Get_size()} Python rank(s), case "
            f"'{case_path}', n_modes={cfg.keep_modes}, "
            f"batch_size={cfg.batch_size}, i_stream={cfg.i_stream}, "
            f"{cfg.n_fields} fields per snapshot, write_modes="
            f"{cfg.write_modes}, stream-open timeout "
            f"{describe_open_timeout(open_timeout)}.",
            flush=True,
        )

    ds, mesh, bm, pod, ioh, initial_fields = init_runtime(
        comm, cfg, open_timeout
    )
    times = []
    energy = EnergyState()
    add_snapshot(comm, pod, ioh, bm, initial_fields, 0.0, times, energy)
    mode_output_index = 0
    pod_iteration = 0
    singular_value_history_new = True

    ctrl = None
    if rank == 0:
        ctrl = CtrlClient(world, peer_root, cfg.debug)

    zero_field = np.zeros(initial_fields[0].size, dtype=cfg.dtype)

    while True:
        state = ctrl.read_state() if rank == 0 else None
        mode, phase, step, tcur = comm.bcast(state, root=0)

        if mode == MODE_STOP:
            break

        if mode == MODE_FORWARD and phase == PHASE_FWD_RUNNING:
            fields = recv_fields(ds, cfg.n_fields, cfg.dtype)
            add_snapshot(comm, pod, ioh, bm, fields, tcur, times, energy)
            continue

        if mode == MODE_FORWARD and phase == PHASE_FWD_DONE:
            flush_buffer(comm, pod, ioh)
            pod.scale_modes(comm, bm1sqrt=ioh.bm1sqrt, op="div")

            coeffs, header, n_avail = build_time_coefficients(
                comm, pod, cfg, times
            )
            write_time_coefficients(
                comm, coeffs, header, cfg.write_modes
            )
            pod_iteration += 1
            write_singular_values(
                comm,
                pod,
                cfg.keep_modes,
                pod_iteration,
                singular_value_history_new,
            )
            singular_value_history_new = False
            if rank == 0:
                report_energy_capture(pod, energy, cfg.keep_modes)
                ctrl.send_cmd(MODE_ADJOINT, PHASE_ADJ_RUNNING)

            stream_mode_fields(ds, ioh, pod, cfg, zero_field, n_avail)
            mode_output_index = write_modes_to_disk(
                comm,
                mesh,
                ioh,
                pod,
                cfg,
                zero_field,
                n_avail,
                mode_output_index,
            )
            continue

        if mode == MODE_ADJOINT and phase == PHASE_ADJ_DONE:
            pod, ioh = make_pod(comm, bm, cfg)
            times = []
            energy = EnergyState()
            add_snapshot(
                comm,
                pod,
                ioh,
                bm,
                initial_fields,
                0.0,
                times,
                energy,
            )
            continue

        if (mode, phase) in IGNORED_STATES:
            continue

        raise RuntimeError(
            f"Unexpected control state from Neko: mode={mode}, "
            f"phase={phase}, step={step}, time={tcur}."
        )

    # Clean shutdown only: every rank has received the stop message. A
    # failure never reaches this point, it aborts the MPI job instead.
    comm.Barrier()
    ds.finalize()


if __name__ == "__main__":
    run_guarded(main, sys.argv, world=MPI.COMM_WORLD)
