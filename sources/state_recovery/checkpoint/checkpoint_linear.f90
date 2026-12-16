!> @file checkpoint_linear.f90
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
!!   * Redistributions in binary form must reproduce the above
!!     copyright notice, this list of conditions and the following
!!     disclaimer in the documentation and/or other materials provided
!!     with the distribution.
!!
!!   * Neither the name of the authors nor the names of its
!!     contributors may be used to endorse or promote products derived
!!     from this software without specific prior written permission.
!!
!! THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
!! "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
!! LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS
!! FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE
!! COPYRIGHT OWNER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT,
!! INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING,
!! BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES;
!! LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
!! CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT
!! LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN
!! ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
!! POSSIBILITY OF SUCH DAMAGE.
!

!> Implementation for the Linear Checkpointing algorithm.
!! In this case, we save the state of the simulation every `n_saves_memory`
!! time steps. When restoring to a given time step, we load the nearest
!! checkpoint and then we fill our cache with the following
!! `n_saves_memory` time steps. Finally, we copy the required time step from
!! our cache.
!!
!! This algorithm is the simplest one and do a minimum of re-computation. But
!! requires large amounts of memory and disk space.
submodule (state_recover_checkpoint) checkpoint_linear
  use num_types, only: dp
  use simulation, only: simulation_step, simulation_restart
  use time_step_controller, only: time_step_controller_t
  use profiler, only: profiler_start_region, profiler_end_region
  implicit none

contains

  !> Save the current state of the simulation in a linear fashion.
  !! We save every `n_saves_memory` time steps to disk and we always save
  !! any timestep leading up to the `first_valid_timestep` time steps to disk.
  !! The states of the block the run is expected to end in are kept in RAM
  !! as well, so that the adjoint finds the first states it restores there.
  module subroutine checkpoint_save_linear(this)
    class(state_recover_checkpoint_t), intent(inout) :: this
    integer :: index, tstep, counter, n_estimate
    real(kind=dp) :: time, end_time, dt, remaining

    time = this%neko_case%time%t
    dt = this%neko_case%time%dt
    tstep = this%neko_case%time%tstep
    end_time = this%neko_case%time%end_time

    ! We save to disk only every n_saves_memory time steps
    index = modulo(tstep, this%n_saves_memory)
    if (index .eq. 0 .or. tstep .le. this%first_valid_timestep) then
       counter = determine_counter(tstep, this%n_saves_memory, &
            this%first_valid_timestep)

       call this%chkp_output%set_counter(counter)
       call profiler_start_region("Checkpoint write to disk")
       call this%chkp_output%sample(time)
       call profiler_end_region("Checkpoint write to disk")
       this%n_saves_disc = this%n_saves_disc + 1
    end if

    ! Only save to RAM from the last disk checkpoint to the end of the forward
    ! simulation. The last step is estimated from the time left at the
    ! current time step, which is exact for a fixed time step. The slots are
    ! tagged with their time step, so a wrong estimate under a variable time
    ! step only costs a recompute when the state is restored.
    remaining = (end_time - time) / dt
    if (remaining .lt. real(this%n_saves_memory, dp)) then
       n_estimate = tstep + max(0, nint(remaining))
       if (n_estimate / this%n_saves_memory .eq. &
            tstep / this%n_saves_memory) then
          call this%save_data(index + 1, tstep)
       end if
    end if

  end subroutine checkpoint_save_linear

  !> Restore the forward simulation state in a linear fashion.
  !! If the requested time step is not in memory, we load the nearest
  !! checkpoint from disk and then we step forward in time to fill our cache.
  !! Finally, we copy the requested time step from our cache.
  !! @details The steps forward replay the recorded time steps with the
  !! default time-step controller, which keeps the time step it is given.
  !! The checkpoint file restores the time and its history but not the time
  !! step, which is set from the record as well.
  !! @param this The checkpoint object.
  !! @param tstep The time step to restore.
  module subroutine checkpoint_restore_linear(this, tstep)
    class(state_recover_checkpoint_t), intent(inout) :: this
    integer, intent(in) :: tstep
    type(time_step_controller_t) :: dt_controller
    integer :: k, previous_save, next_save, local_idx, counter

    ! Determine the nearest save states on both sides
    previous_save = tstep - modulo(tstep, this%n_saves_memory)
    next_save = previous_save + this%n_saves_memory

    ! Before the first valid state we always load from disk and we do not step
    ! forward in time.
    if (tstep .lt. this%first_valid_timestep) then
       previous_save = tstep
       next_save = previous_save + 1
    else if (previous_save .lt. this%first_valid_timestep) then
       previous_save = this%first_valid_timestep
    end if

    ! Load a new batch of checkpoints unless the slot holds the state
    local_idx = modulo(tstep, this%n_saves_memory) + 1
    if (this%slot_tstep(local_idx) .ne. tstep) then

       ! Restart the simulation from the checkpoint file
       counter = determine_counter(previous_save, this%n_saves_memory, &
            this%first_valid_timestep)
       call this%chkp_output%set_counter(counter)
       call profiler_start_region("Checkpoint read from disk")
       call this%chkp_output%file_%read(this%neko_case%chkp)
       call profiler_end_region("Checkpoint read from disk")

       ! The checkpoint file holds no time step, and the restart anchors the
       ! schedules in time steps at the current one, so it is set first
       this%neko_case%time%tstep = previous_save
       call simulation_restart(this%neko_case, this%neko_case%chkp)

       ! Continue from the recorded time step of the checkpoint
       this%neko_case%time%dt = this%get_dt(previous_save)
       call check_restart_time(this, previous_save)

       call profiler_start_region("Checkpoint recompute")
       ! Step through the simulation and store field states in memory
       do k = previous_save, min(next_save - 1, this%get_n_timesteps())

          ! Do not run simulation step on the first iteration
          if (k .ne. previous_save) then
             this%neko_case%time%dt = this%get_dt(k)
             call simulation_step(this%neko_case, dt_controller)
          end if

          ! Save the restored state in memory
          call this%save_data(modulo(k, this%n_saves_memory) + 1, k)
       end do
       call profiler_end_region("Checkpoint recompute")

       if (this%slot_tstep(local_idx) .ne. tstep) then
          call neko_error("Checkpoint recompute did not reach the " // &
               "requested time step")
       end if
    end if

    ! Restore the required time step from memory
    call this%load_data(local_idx)
  end subroutine checkpoint_restore_linear

  !> Stop with an error if the time state restored from the checkpoint file
  !! of state `k` is not the recorded one, for instance a file left behind by
  !! another run in the same directory.
  !! @param this The checkpoint object, whose case holds the restored time.
  !! @param k Index of the restored state.
  subroutine check_restart_time(this, k)
    class(state_recover_checkpoint_t), intent(in) :: this
    integer, intent(in) :: k
    real(kind=dp) :: tol
    character(len=256) :: msg

    tol = this%neko_case%time%tolerance()
    if (abs(this%neko_case%time%t - this%get_summed_time(k)) .gt. tol .or. &
         abs(this%neko_case%time%dtlag(1) - this%get_dt(k)) .gt. tol) then
       write(msg, '(A,I0,A,3(ES24.16,A),ES24.16)') &
            "Checkpoint file of step ", k, " has t = ", &
            this%neko_case%time%t, ", recorded ", &
            this%get_summed_time(k), &
            ", and dt = ", this%neko_case%time%dtlag(1), ", recorded ", &
            this%get_dt(k)
       call neko_error(trim(msg))
    end if
  end subroutine check_restart_time

  pure function determine_counter(tstep, n_memory, first) result(counter)
    integer, intent(in) :: tstep, n_memory, first
    integer :: counter

    if (tstep .le. first) then
       counter = tstep
    else
       counter = first + tstep / n_memory
    end if

  end function determine_counter

end submodule checkpoint_linear
