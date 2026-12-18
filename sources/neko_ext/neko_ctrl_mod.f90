!> @file neko_ctrl_mod.f90
!! @copyright
!! Copyright (c) 2025-2026, The Neko-TOP Authors
!! All rights reserved.
!!
!! Redistribution and use in source and binary forms, with or without
!! modification, are permitted provided that the following conditions
!! are met:
!!
!!   * Redistributions of source code must retain the above copyright
!!     notice, this list of conditions and the following disclaimer.
!!
!!   * Redistributions in binary form must reproduce the above copyright
!!     notice, this list of conditions and the following disclaimer in the
!!     documentation and/or other materials provided with the distribution.
!!
!!   * Neither the name of the authors nor the names of its contributors may
!!     be used to endorse or promote products derived from this software
!!     without specific prior written permission.
!!
!! THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
!! AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
!! IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
!! ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT OWNER OR CONTRIBUTORS BE
!! LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR
!! CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF
!! SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS
!! INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN
!! CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE)
!! ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
!! POSSIBILITY OF SUCH DAMAGE.
!
!> @brief Control stream helpers for POD in-situ coordination.
module neko_ctrl_mod
  use num_types, only: i4, dp
  use comm, only: neko_comm
  use utils, only: neko_error
  use mpi_f08, only: MPI_Bcast, MPI_Comm_rank, MPI_Comm_size, &
       MPI_INTEGER4, MPI_COMM_WORLD, MPI_Send, MPI_Recv, &
       MPI_REAL8, MPI_STATUS_IGNORE, MPI_Group, MPI_Comm_group, &
       MPI_Group_translate_ranks, MPI_Group_free, MPI_UNDEFINED
  implicit none
  private

  ! Control protocol:
  ! - mode describes the coarse solver stage, while phase describes the
  !   synchronisation point inside that stage.
  ! - MODE_IDLE + PHASE_INIT is a one-off start-up tick used to prove that the
  !   control channel is alive. The Python driver may ignore it.
  ! - MODE_FORWARD + PHASE_FWD_RUNNING means Neko is in the forward solve and
  !   is currently streaming snapshots to Python.
  ! - MODE_FORWARD + PHASE_FWD_DONE means the forward window is complete. Neko
  !   is now blocked at the forward-to-adjoint boundary while Python finalises
  !   the POD basis, writes outputs, and prepares the adjoint data.
  ! - MODE_ADJOINT + PHASE_ADJ_RUNNING is Python's reply that POD modes and
  !   time coefficients are ready, so Neko may enter adjoint
  !   restore/reconstruction.
  ! - MODE_ADJOINT + PHASE_ADJ_DONE means the previous window is over: it is
  !   sent on reset after an adjoint pass or after a forward run, and the
  !   Python side should discard the old POD state and wait for a new
  !   forward window.
  ! - MODE_STOP is a terminal shutdown message. The current implementation
  !   pairs it with PHASE_ADJ_DONE as a placeholder phase, but the phase is not
  !   semantically important once MODE_STOP is seen.
  ! The integers travel as MPI_INTEGER4 and the time as MPI_REAL8, so the
  ! kinds below are i4 and dp whatever the working precision is.
  integer(i4), public, parameter :: MODE_IDLE = 0_i4
  integer(i4), public, parameter :: MODE_FORWARD = 1_i4
  integer(i4), public, parameter :: MODE_ADJOINT = 2_i4
  integer(i4), public, parameter :: MODE_STOP = 9_i4

  integer(i4), public, parameter :: PHASE_INIT = 0_i4
  integer(i4), public, parameter :: PHASE_FWD_RUNNING = 10_i4
  integer(i4), public, parameter :: PHASE_FWD_DONE = 11_i4
  integer(i4), public, parameter :: PHASE_ADJ_RUNNING = 20_i4
  integer(i4), public, parameter :: PHASE_ADJ_DONE = 21_i4

  integer, parameter :: CTRL_TAG_STATE_INT = 4101
  integer, parameter :: CTRL_TAG_STATE_REAL = 4102
  integer, parameter :: CTRL_TAG_CMD = 4103

  !> Lightweight control channel for coordinating POD streaming phases.
  type, public :: ctrl_stream_t
     private
     !> Whether the channel has been initialised.
     logical :: inited = .false.
     !> Whether to print rank-tagged debug messages.
     logical :: debug = .false.
     !> World rank of the root of the Python peer.
     integer :: peer_root = -1
   contains
     !> Initialise the channel.
     procedure, public, pass(this) :: init => ctrl_stream_init
     !> Release the channel.
     procedure, public, pass(this) :: free => ctrl_stream_free
     !> Whether the channel has been initialised.
     procedure, public, pass(this) :: is_inited => ctrl_stream_is_inited
     !> Send the current state to the peer.
     procedure, public, pass(this) :: send => ctrl_stream_send
     !> Receive a command from the peer.
     procedure, public, pass(this) :: receive => ctrl_stream_receive
  end type ctrl_stream_t

contains

  !> Debug print for the control stream, tagged with the rank.
  !! @details Written by every rank, not through the logger, which prints on
  !! the root only.
  !! @param this Control stream.
  !! @param msg Message to print.
  subroutine ctrl_dbg_print(this, msg)
    class(ctrl_stream_t), intent(in) :: this
    character(len=*), intent(in) :: msg
    integer :: r, s, ierr

    if (.not. this%debug) return
    call MPI_Comm_rank(neko_comm, r, ierr)
    call MPI_Comm_size(neko_comm, s, ierr)
    write(*, '(A,I0,A,I0,A,A)') '[neko_ctrl r:', r, '/', s, '] ', trim(msg)
  end subroutine ctrl_dbg_print

  !> Convert a mode to a human-readable name.
  !! @param m Mode.
  !! @return Name of the mode.
  function mode_name(m) result(nm)
    integer(i4), intent(in) :: m
    character(len=16) :: nm

    select case (m)
    case (MODE_IDLE)
       nm = 'IDLE'
    case (MODE_FORWARD)
       nm = 'FORWARD'
    case (MODE_ADJOINT)
       nm = 'ADJOINT'
    case (MODE_STOP)
       nm = 'STOP'
    case default
       nm = 'UNKNOWN'
    end select
  end function mode_name

  !> Convert a phase to a human-readable name.
  !! @param p Phase.
  !! @return Name of the phase.
  function phase_name(p) result(nm)
    integer(i4), intent(in) :: p
    character(len=16) :: nm

    select case (p)
    case (PHASE_INIT)
       nm = 'INIT'
    case (PHASE_FWD_RUNNING)
       nm = 'FWD_RUNNING'
    case (PHASE_FWD_DONE)
       nm = 'FWD_DONE'
    case (PHASE_ADJ_RUNNING)
       nm = 'ADJ_RUNNING'
    case (PHASE_ADJ_DONE)
       nm = 'ADJ_DONE'
    case default
       nm = 'UNKNOWN'
    end select
  end function phase_name

  !> Read the world rank of the peer root from `NEKO_CTRL_PEER_ROOT`.
  !! @details The rank must be inside `MPI_COMM_WORLD` and outside Neko's
  !! communicator, as the Python driver checks for its own value.
  !! @param this Control stream.
  subroutine ctrl_stream_init_peer_root(this)
    class(ctrl_stream_t), intent(inout) :: this
    character(len=32) :: env_val
    character(len=256) :: msg
    integer :: env_len, env_status
    integer :: ios, world_size, ierr
    integer :: neko_rank(1)
    type(MPI_Group) :: world_group, neko_group

    call get_environment_variable("NEKO_CTRL_PEER_ROOT", env_val, env_len, &
         env_status)
    if (env_status .eq. -1) then
       write(msg, '(A,I0,A,I0,A)') 'NEKO_CTRL_PEER_ROOT has ', env_len, &
            ' characters, more than ', len(env_val), &
            ': it must be the world rank of the Python driver''s rank 0.'
       call neko_error(msg)
    else if (env_status .ne. 0 .or. env_len .le. 0) then
       call neko_error('NEKO_CTRL_PEER_ROOT must be set for POD MPI control.')
    end if

    read(env_val, *, iostat = ios) this%peer_root
    if (ios .ne. 0) then
       call neko_error('Invalid NEKO_CTRL_PEER_ROOT for POD MPI control.')
    end if

    call MPI_Comm_size(MPI_COMM_WORLD, world_size, ierr)
    if (this%peer_root .lt. 0 .or. this%peer_root .ge. world_size) then
       write(msg, '(A,I0,A,I0,A)') 'NEKO_CTRL_PEER_ROOT is ', this%peer_root, &
            ', not a rank of MPI_COMM_WORLD, which has ', world_size, &
            ' rank(s).'
       call neko_error(msg)
    end if

    ! The world rank must not belong to Neko's own communicator.
    call MPI_Comm_group(MPI_COMM_WORLD, world_group, ierr)
    call MPI_Comm_group(neko_comm, neko_group, ierr)
    call MPI_Group_translate_ranks(world_group, 1, [this%peer_root], &
         neko_group, neko_rank, ierr)
    call MPI_Group_free(world_group, ierr)
    call MPI_Group_free(neko_group, ierr)
    if (neko_rank(1) .ne. MPI_UNDEFINED) then
       write(msg, '(A,I0,A)') 'NEKO_CTRL_PEER_ROOT is ', this%peer_root, &
            ', a rank of Neko, but it must be the world rank of the ' // &
            'Python driver''s rank 0.'
       call neko_error(msg)
    end if
  end subroutine ctrl_stream_init_peer_root

  !> Initialise the MPI control stream.
  !! @param this Control stream.
  !! @param debug Optional; whether to print rank-tagged debug messages.
  subroutine ctrl_stream_init(this, debug)
    class(ctrl_stream_t), intent(inout) :: this
    logical, intent(in), optional :: debug

    call this%free()
    if (present(debug)) this%debug = debug
    call ctrl_stream_init_peer_root(this)
    call ctrl_dbg_print(this, 'ctrl_init: MPI control ready')
    this%inited = .true.
  end subroutine ctrl_stream_init

  !> Whether the MPI control stream has been initialised.
  !! @param this Control stream.
  !! @return Whether `init` has been called since the last `free`.
  pure logical function ctrl_stream_is_inited(this)
    class(ctrl_stream_t), intent(in) :: this

    ctrl_stream_is_inited = this%inited
  end function ctrl_stream_is_inited

  !> Release the MPI control stream and reset it to its defaults.
  !! @details Safe before `init` and when called twice.
  !! @param this Control stream.
  subroutine ctrl_stream_free(this)
    class(ctrl_stream_t), intent(inout) :: this

    if (this%inited) then
       call ctrl_dbg_print(this, 'ctrl_finalise: MPI control done')
    end if
    this%inited = .false.
    this%debug = .false.
    this%peer_root = -1
  end subroutine ctrl_stream_free

  !> Send the current mode, phase, step and time over the control stream.
  !! @details Only the root of `neko_comm` sends; the other ranks return.
  !! @param this Control stream.
  !! @param mode Mode to send.
  !! @param phase Phase to send.
  !! @param step Time step to send.
  !! @param time Time to send.
  subroutine ctrl_stream_send(this, mode, phase, step, time)
    class(ctrl_stream_t), intent(inout) :: this
    integer(i4), intent(in) :: mode, phase, step
    real(dp), intent(in) :: time
    integer(i4) :: state_i(3)
    character(len=128) :: msg
    integer :: ierr
    integer :: rank

    if (.not. this%inited) return

    call MPI_Comm_rank(neko_comm, rank, ierr)
    if (rank .ne. 0) return

    state_i(1) = mode
    state_i(2) = phase
    state_i(3) = step

    write(msg, '(A,A,A,A,A,I0,A,ES12.4)') 'ctrl_send: mode:', &
         trim(mode_name(mode)), ' phase:', trim(phase_name(phase)), &
         ' step:', step, ' t:', time
    call ctrl_dbg_print(this, msg)
    ! MPI_COMM_WORLD intentionally crosses from the Neko group to Python.
    call MPI_Send(state_i, size(state_i), MPI_INTEGER4, this%peer_root, &
         CTRL_TAG_STATE_INT, MPI_COMM_WORLD, ierr)
    call MPI_Send(time, 1, MPI_REAL8, this%peer_root, &
         CTRL_TAG_STATE_REAL, MPI_COMM_WORLD, ierr)
  end subroutine ctrl_stream_send

  !> Receive a control command on the root and broadcast it to all ranks.
  !! @param this Control stream.
  !! @param mode_cmd Received mode; on entry only used in debug output.
  !! @param phase_cmd Received phase; on entry only used in debug output.
  subroutine ctrl_stream_receive(this, mode_cmd, phase_cmd)
    class(ctrl_stream_t), intent(inout) :: this
    integer(i4), intent(inout) :: mode_cmd, phase_cmd
    integer :: ierr, rank
    integer(i4) :: mode_i, phase_i
    integer(i4) :: cmd_i(2)
    character(len=128) :: msg

    if (.not. this%inited) return

    call MPI_Comm_rank(neko_comm, rank, ierr)

    write(msg, '(A,A,A,A)') 'ctrl_receive: enter with defaults mode:', &
         trim(mode_name(mode_cmd)), ' phase:', trim(phase_name(phase_cmd))
    call ctrl_dbg_print(this, msg)

    if (rank .eq. 0) then
       call ctrl_dbg_print(this, 'ctrl_receive: rank0 waiting on MPI cmd')
       ! Only the Neko root receives from Python; the reply is broadcast below.
       call MPI_Recv(cmd_i, size(cmd_i), MPI_INTEGER4, this%peer_root, &
            CTRL_TAG_CMD, MPI_COMM_WORLD, MPI_STATUS_IGNORE, ierr)
       mode_i = cmd_i(1)
       phase_i = cmd_i(2)
    else
       call ctrl_dbg_print(this, &
            'ctrl_receive: non-root waiting for Bcast from rank0')
       mode_i = 0_i4
       phase_i = 0_i4
    end if

    call ctrl_dbg_print(this, 'ctrl_receive: MPI_Bcast(mode)')
    call MPI_Bcast(mode_i, 1, MPI_INTEGER4, 0, neko_comm, ierr)
    call ctrl_dbg_print(this, 'ctrl_receive: MPI_Bcast(phase)')
    call MPI_Bcast(phase_i, 1, MPI_INTEGER4, 0, neko_comm, ierr)

    mode_cmd = mode_i
    phase_cmd = phase_i

    write(msg, '(A,A,A,A)') 'ctrl_receive: exit with mode:', &
         trim(mode_name(mode_cmd)), ' phase:', trim(phase_name(phase_cmd))
    call ctrl_dbg_print(this, msg)
  end subroutine ctrl_stream_receive

end module neko_ctrl_mod
