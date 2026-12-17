!> @file state_recover.f90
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
!> @brief Abstract interface for state recovery strategies.
!!
!! @par Factory API
!! `state_recover_factory(recover, neko_case, params)` allocates a recovery
!! implementation selected by the `type` entry in `params`, initializes it,
!! and associates it with `neko_case`. The allocatable `recover` argument is
!! replaced if it is already allocated.
!!
!! `state_recover_allocator(recover, recover_type)` only allocates the
!! implementation selected by `recover_type`; the caller remains responsible
!! for initializing it. The allocatable `recover` argument is replaced if it
!! is already allocated.
module state_recover
  use num_types, only: dp, rp, i8
  use case, only: case_t
  use json_file_module, only: json_file
  use time_state, only: time_state_t
  use time_scheme_controller, only: time_scheme_controller_t
  use utils, only: neko_error
  use nekotop_logger, only: nekotop_log, LOG_SIZE
  implicit none
  private

  !> Number of steps the time grid has room for at first. The grid doubles
  !! whenever a run takes more steps.
  integer, parameter :: TIME_GRID_INITIAL_CAPACITY = 64

  !> Abstract base type for state recovery implementations.
  !!
  !! @details Besides the states, which the implementations store, the base
  !! type records the time grid of the forward run: the time of every saved
  !! state, the time step that produced it and the coefficients of the time
  !! scheme of the fluid in that step. The grid is replicated on every rank
  !! and holds a few scalars per step. A copy of it can be frozen as a
  !! prescribed grid, which later runs replay step by step and which a
  !! `reset` leaves in place.
  type, abstract, public :: state_recover_t
     private
     !> Case associated with this recovery strategy at initialization.
     class(case_t), pointer, public :: neko_case => null()
     !> Number of states recorded by this recovery strategy.
     integer :: n_timesteps = 0
     !> Times of the recorded states, \f$ t_0 \f$ to \f$ t_N \f$, as the
     !! time state of the run held them, summed step by step.
     real(kind=dp), allocatable :: t_hist(:)
     !> Times the recorded states are sampled at, \f$ t_0 \f$ to
     !! \f$ t_N \f$: counted in steps with `count_time`, otherwise those of
     !! `t_hist`.
     real(kind=dp), allocatable :: t_sample(:)
     !> Whether the times of the samples are counted in steps from the
     !! start time, see `time_after_steps`. A reset clears it.
     logical :: count_time = .false.
     !> Time steps that produced the recorded states, \f$ \Delta t_1 \f$ to
     !! \f$ \Delta t_N \f$.
     real(kind=dp), allocatable :: dt_hist(:)
     !> Coefficients of the BDF scheme of the fluid in the steps that
     !! produced the recorded states, `diffusion_coeffs` of its time scheme.
     real(kind=rp), allocatable :: bdf_hist(:,:)
     !> Coefficients of the EXT scheme of the fluid in the steps that
     !! produced the recorded states, `advection_coeffs` of its time scheme.
     real(kind=rp), allocatable :: ext_hist(:,:)
     !> Orders of the BDF and the EXT scheme in the steps that produced the
     !! recorded states.
     integer, allocatable :: order_hist(:,:)
     !> The time step of the time state before the first step.
     real(kind=dp) :: dt0 = 0.0_dp
     !> The time-step history before the first step, as the first step
     !! used it.
     real(kind=dp) :: dtlag0(10) = 0.0_dp
     !> The time history before the first step, as the first step used it.
     real(kind=dp) :: tlag0(10) = 0.0_dp
     !> Whether the time state before the first step has been recorded.
     logical :: initial_time_recorded = .false.
     !> Time steps of a frozen time grid, replayed by later runs.
     real(kind=dp), allocatable :: prescribed_dt(:)
   contains
     procedure(state_recover_init), pass(this), public, deferred :: init
     procedure(state_recover_free), pass(this), public, deferred :: free
     procedure(state_recover_reset), pass(this), public, deferred :: reset
     procedure(state_recover_save), pass(this), public, deferred :: save
     procedure(state_recover_restore), pass(this), public, deferred :: restore
     procedure, pass(this), public :: get_n_timesteps => &
          state_recover_get_n_timesteps
     procedure, pass(this), public :: set_n_timesteps => &
          state_recover_set_n_timesteps
     !> Free the time grid, for the `free` of the implementations.
     procedure, pass(this), public, non_overridable :: free_base => &
          state_recover_free_base
     !> Clear the time grid, for the `reset` of the implementations.
     procedure, pass(this), public, non_overridable :: reset_base => &
          state_recover_reset_base
     !> Record the time of the state with the current index.
     procedure, pass(this), public, non_overridable :: record_time => &
          state_recover_record_time
     !> Count the times of the samples in steps from the start time.
     procedure, pass(this), public, non_overridable :: set_count_time => &
          state_recover_set_count_time
     !> Time a recorded state is sampled at.
     procedure, pass(this), public, non_overridable :: get_time => &
          state_recover_get_time
     !> Time of a recorded state as the time state of the run held it.
     procedure, pass(this), public, non_overridable :: get_summed_time => &
          state_recover_get_summed_time
     !> Time step that produced a recorded state.
     procedure, pass(this), public, non_overridable :: get_dt => &
          state_recover_get_dt
     !> Time of the last recorded state.
     procedure, pass(this), public, non_overridable :: get_end_time => &
          state_recover_get_end_time
     !> BDF coefficients of the step that produced a recorded state.
     procedure, pass(this), public, non_overridable :: get_bdf_coeffs => &
          state_recover_get_bdf_coeffs
     !> EXT coefficients of the step that produced a recorded state.
     procedure, pass(this), public, non_overridable :: get_ext_coeffs => &
          state_recover_get_ext_coeffs
     !> Orders of the time schemes of the step that produced a recorded
     !! state.
     procedure, pass(this), public, non_overridable :: get_scheme_orders => &
          state_recover_get_scheme_orders
     !> BDF coefficients of the exact transpose of the forward run for the
     !! adjoint of a recorded state.
     procedure, pass(this), public, non_overridable :: &
          get_adjoint_bdf_column => state_recover_get_adjoint_bdf_column
     !> EXT coefficients of the exact transpose of the forward run for the
     !! adjoint of a recorded state.
     procedure, pass(this), public, non_overridable :: &
          get_adjoint_ext_column => state_recover_get_adjoint_ext_column
     !> EXT coefficients of the exact transpose of the forward run for the
     !! coupling of an adjoint scalar to the adjoint of a recorded state.
     procedure, pass(this), public, non_overridable :: &
          get_adjoint_scalar_column => &
          state_recover_get_adjoint_scalar_column
     !> Time state as Neko had it after a recorded step.
     procedure, pass(this), public, non_overridable :: get_time_state => &
          state_recover_get_time_state
     !> Number of steps the time grid has room for.
     procedure, pass(this), public, non_overridable :: time_grid_capacity => &
          state_recover_time_grid_capacity
     !> Freeze the recorded time grid as the prescribed grid.
     procedure, pass(this), public, non_overridable :: freeze_time_grid => &
          state_recover_freeze_time_grid
     !> Drop the prescribed grid.
     procedure, pass(this), public, non_overridable :: unfreeze_time_grid => &
          state_recover_unfreeze_time_grid
     !> Whether a prescribed grid is set.
     procedure, pass(this), public, non_overridable :: has_prescribed_grid => &
          state_recover_has_prescribed_grid
     !> Time step of a step of the prescribed grid.
     procedure, pass(this), public, non_overridable :: get_prescribed_dt => &
          state_recover_get_prescribed_dt
  end type state_recover_t

  abstract interface
     !> Initialize state recovery from JSON parameters.
     !! @param[inout] this State recovery instance.
     !! @param[inout] neko_case Case data structure.
     !! @param[inout] params JSON parameters.
     subroutine state_recover_init(this, neko_case, params)
       import state_recover_t, case_t, json_file
       class(state_recover_t), intent(inout) :: this
       class(case_t), target, intent(inout) :: neko_case
       type(json_file), intent(inout) :: params
     end subroutine state_recover_init

     !> Free state recovery resources.
     !! @param[inout] this State recovery instance.
     subroutine state_recover_free(this)
       import state_recover_t
       class(state_recover_t), intent(inout) :: this
     end subroutine state_recover_free

     !> Reset state recovery bookkeeping.
     !! @param[inout] this State recovery instance.
     subroutine state_recover_reset(this)
       import state_recover_t
       class(state_recover_t), intent(inout) :: this
     end subroutine state_recover_reset

     !> Save forward state for recovery.
     !! @details Saved before the first step, at time step 0, the state is
     !! the initial condition, restored as state 0. Saved after a step, it is
     !! the next state. Either way its time is recorded.
     !! @param[inout] this State recovery instance.
     subroutine state_recover_save(this)
       import state_recover_t
       class(state_recover_t), intent(inout) :: this
     end subroutine state_recover_save

     !> Restore forward state for adjoint.
     !! @param[inout] this State recovery instance.
     !! @param[in] tstep Timestep to restore, 0 for the initial condition.
     subroutine state_recover_restore(this, tstep)
       import state_recover_t
       class(state_recover_t), intent(inout) :: this
       integer, intent(in) :: tstep
     end subroutine state_recover_restore
  end interface

  interface
     ! Construct and initialize a state recovery object from JSON parameters.
     module subroutine state_recover_factory(recover, neko_case, params)
       class(state_recover_t), allocatable, intent(inout) :: recover
       class(case_t), target, intent(inout) :: neko_case
       type(json_file), intent(inout) :: params
     end subroutine state_recover_factory
  end interface

  public :: state_recover_factory
  public :: time_after_steps

contains

  !> Get the number of states recorded by this recovery strategy.
  !! @param[in] this State recovery instance.
  !! @return \f$ N \f$, the index of the last recorded state, 0 until the
  !! first step is recorded.
  pure function state_recover_get_n_timesteps(this) result(n)
    class(state_recover_t), intent(in) :: this
    integer :: n

    n = this%n_timesteps
  end function state_recover_get_n_timesteps

  !> Set the number of states recorded by this recovery strategy.
  !! @param[inout] this State recovery instance.
  !! @param[in] n Number of recorded states.
  subroutine state_recover_set_n_timesteps(this, n)
    class(state_recover_t), intent(inout) :: this
    integer, intent(in) :: n

    this%n_timesteps = n
  end subroutine state_recover_set_n_timesteps

  ! ========================================================================== !
  ! Time grid

  !> Free the time grid, including the prescribed grid, and the counters.
  !! @param[inout] this State recovery instance.
  subroutine state_recover_free_base(this)
    class(state_recover_t), intent(inout) :: this

    if (allocated(this%t_hist)) deallocate(this%t_hist)
    if (allocated(this%t_sample)) deallocate(this%t_sample)
    if (allocated(this%dt_hist)) deallocate(this%dt_hist)
    if (allocated(this%bdf_hist)) deallocate(this%bdf_hist)
    if (allocated(this%ext_hist)) deallocate(this%ext_hist)
    if (allocated(this%order_hist)) deallocate(this%order_hist)
    if (allocated(this%prescribed_dt)) deallocate(this%prescribed_dt)

    this%n_timesteps = 0
    this%dt0 = 0.0_dp
    this%dtlag0 = 0.0_dp
    this%tlag0 = 0.0_dp
    this%initial_time_recorded = .false.
    this%count_time = .false.
    nullify(this%neko_case)
  end subroutine state_recover_free_base

  !> Clear the recorded time grid for a new run. The capacity and the
  !! prescribed grid are kept. The times are no longer counted in steps,
  !! so a run that counts them sets `set_count_time` after the reset.
  !! @param[inout] this State recovery instance.
  subroutine state_recover_reset_base(this)
    class(state_recover_t), intent(inout) :: this

    this%n_timesteps = 0
    this%dt0 = 0.0_dp
    this%dtlag0 = 0.0_dp
    this%tlag0 = 0.0_dp
    this%initial_time_recorded = .false.
    this%count_time = .false.
  end subroutine state_recover_reset_base

  !> Record the time of the state with the current index, the number of
  !! recorded states, 0 for the state before the first step.
  !! @details State \f$ i \f$ is recorded right after step \f$ i \f$, when
  !! `time` holds \f$ t_i \f$ and the step \f$ \Delta t_i \f$ that produced
  !! it, and the time scheme of the fluid the coefficients that step used.
  !! State 0 is recorded before the first step, with the time state the
  !! run starts from. The history the first step used is taken from the
  !! time state after it, which is the history before it except that Neko
  !! replaces the second entry by the first step when the time scheme starts
  !! from order zero. The time the state is sampled at is that of the time
  !! state, or with `count_time` the time counted in steps from that of
  !! state 0, with the time step of the step. Counting assumes a fixed time
  !! step, so with `count_time` every step must take the first one, bit for
  !! bit, or the run stops.
  !! @param[inout] this State recovery instance.
  !! @param[in] time The time state of the run.
  !! @param[in] ext_bdf The time scheme of the fluid of the run.
  subroutine state_recover_record_time(this, time, ext_bdf)
    class(state_recover_t), intent(inout) :: this
    type(time_state_t), intent(in) :: time
    type(time_scheme_controller_t), intent(in) :: ext_bdf
    character(len=LOG_SIZE) :: log_buf
    integer :: n

    n = this%n_timesteps
    call state_recover_ensure_capacity(this, n)
    this%t_hist(n) = time%t

    if (n .eq. 0) then
       this%t_sample(0) = time%t
       this%dt0 = time%dt
       this%dtlag0 = time%dtlag
       this%tlag0 = time%tlag
       this%initial_time_recorded = .true.
       return
    end if

    this%dt_hist(n) = time%dt
    this%bdf_hist(:, n) = ext_bdf%diffusion_coeffs%x(1:4)
    this%ext_hist(:, n) = ext_bdf%advection_coeffs%x(1:4)
    this%order_hist(:, n) = [ext_bdf%ndiff, ext_bdf%nadv]
    if (n .eq. 1) then
       this%t_hist(0) = time%tlag(1)
       this%t_sample(0) = time%tlag(1)
       this%dtlag0(1:9) = time%dtlag(2:10)
       this%tlag0(1:9) = time%tlag(2:10)
    end if
    if (this%count_time) then
       if (transfer(time%dt, 0_i8) .ne. transfer(this%dt_hist(1), 0_i8)) then
          write(log_buf, '(A,I0,A,ES24.17)') 'Time step ', n, ': dt = ', &
               time%dt
          call nekotop_log%message(log_buf)
          write(log_buf, '(A,ES24.17)') 'Time step 1: dt = ', &
               this%dt_hist(1)
          call nekotop_log%message(log_buf)
          call neko_error("The state recovery counts the times in " // &
               "steps, which takes a fixed time step")
       end if
       this%t_sample(n) = time_after_steps(this%t_sample(0), time%dt, n)
    else
       this%t_sample(n) = time%t
    end if
  end subroutine state_recover_record_time

  !> Make room in the time grid for state `n`, doubling the capacity.
  !! @param[inout] this State recovery instance.
  !! @param[in] n Index of the state to record.
  subroutine state_recover_ensure_capacity(this, n)
    class(state_recover_t), intent(inout) :: this
    integer, intent(in) :: n
    real(kind=dp), allocatable :: t_tmp(:), ts_tmp(:), dt_tmp(:)
    real(kind=rp), allocatable :: bdf_tmp(:,:), ext_tmp(:,:)
    integer, allocatable :: order_tmp(:,:)
    integer :: capacity, old_capacity

    if (.not. allocated(this%dt_hist)) then
       capacity = max(TIME_GRID_INITIAL_CAPACITY, n)
       allocate(this%t_hist(0:capacity))
       allocate(this%t_sample(0:capacity))
       allocate(this%dt_hist(capacity))
       allocate(this%bdf_hist(4, capacity))
       allocate(this%ext_hist(4, capacity))
       allocate(this%order_hist(2, capacity))
       this%t_hist = 0.0_dp
       this%t_sample = 0.0_dp
       this%dt_hist = 0.0_dp
       this%bdf_hist = 0.0_rp
       this%ext_hist = 0.0_rp
       this%order_hist = 0
       return
    end if

    old_capacity = size(this%dt_hist)
    if (n .le. old_capacity) return

    capacity = max(2 * old_capacity, n)
    allocate(t_tmp(0:capacity))
    allocate(ts_tmp(0:capacity))
    allocate(dt_tmp(capacity))
    allocate(bdf_tmp(4, capacity))
    allocate(ext_tmp(4, capacity))
    allocate(order_tmp(2, capacity))
    t_tmp = 0.0_dp
    ts_tmp = 0.0_dp
    dt_tmp = 0.0_dp
    bdf_tmp = 0.0_rp
    ext_tmp = 0.0_rp
    order_tmp = 0
    t_tmp(0:old_capacity) = this%t_hist
    ts_tmp(0:old_capacity) = this%t_sample
    dt_tmp(1:old_capacity) = this%dt_hist
    bdf_tmp(:, 1:old_capacity) = this%bdf_hist
    ext_tmp(:, 1:old_capacity) = this%ext_hist
    order_tmp(:, 1:old_capacity) = this%order_hist
    call move_alloc(t_tmp, this%t_hist)
    call move_alloc(ts_tmp, this%t_sample)
    call move_alloc(dt_tmp, this%dt_hist)
    call move_alloc(bdf_tmp, this%bdf_hist)
    call move_alloc(ext_tmp, this%ext_hist)
    call move_alloc(order_tmp, this%order_hist)
  end subroutine state_recover_ensure_capacity

  !> Stop with an error if state `i` has no recorded time.
  !! @param[in] this State recovery instance.
  !! @param[in] i Index of the state.
  !! @param[in] first Smallest valid index.
  subroutine state_recover_check_index(this, i, first)
    class(state_recover_t), intent(in) :: this
    integer, intent(in) :: i, first
    character(len=256) :: msg
    integer :: lowest

    lowest = first
    if (lowest .eq. 0 .and. this%n_timesteps .eq. 0 .and. &
         .not. this%initial_time_recorded) lowest = 1

    if (i .lt. lowest .or. i .gt. this%n_timesteps) then
       write(msg, '(A,I0,A,I0,A,I0,A)') "No recorded time for state ", i, &
            ", recorded are [", lowest, ", ", this%n_timesteps, "]"
       call neko_error(trim(msg))
    end if
  end subroutine state_recover_check_index

  !> Count the times of the samples of the states recorded from now on in
  !! steps from the start time, or take them from the time state.
  !! @details At a fixed time step the unsteady runs of a problem count the
  !! time of a sample in steps, see `time_after_steps`, rather than take the
  !! time Neko sums step by step. With a variable time step no time is
  !! counted in steps.
  !! @param[inout] this State recovery instance.
  !! @param[in] count_time Whether to count the times in steps.
  subroutine state_recover_set_count_time(this, count_time)
    class(state_recover_t), intent(inout) :: this
    logical, intent(in) :: count_time

    this%count_time = count_time
  end subroutine state_recover_set_count_time

  !> Time a recorded state is sampled at.
  !! @param[in] this State recovery instance.
  !! @param[in] i Index of the state, 0 for the initial condition.
  !! @return \f$ t_i \f$, counted in steps with `count_time`.
  function state_recover_get_time(this, i) result(t)
    class(state_recover_t), intent(in) :: this
    integer, intent(in) :: i
    real(kind=dp) :: t

    call state_recover_check_index(this, i, 0)
    t = this%t_sample(i)
  end function state_recover_get_time

  !> Time of a recorded state as the time state of the run held it, summed
  !! step by step, which is the time a checkpoint of the state holds.
  !! @param[in] this State recovery instance.
  !! @param[in] i Index of the state, 0 for the initial condition.
  !! @return \f$ t_i \f$ as Neko summed it.
  function state_recover_get_summed_time(this, i) result(t)
    class(state_recover_t), intent(in) :: this
    integer, intent(in) :: i
    real(kind=dp) :: t

    call state_recover_check_index(this, i, 0)
    t = this%t_hist(i)
  end function state_recover_get_summed_time

  !> Time step that produced a recorded state.
  !! @param[in] this State recovery instance.
  !! @param[in] i Index of the state, from 1.
  !! @return \f$ \Delta t_i \f$, as the run took it. The recorded times
  !! differ by it up to round-off only.
  function state_recover_get_dt(this, i) result(dt)
    class(state_recover_t), intent(in) :: this
    integer, intent(in) :: i
    real(kind=dp) :: dt

    call state_recover_check_index(this, i, 1)
    dt = this%dt_hist(i)
  end function state_recover_get_dt

  !> Time of the last recorded state.
  !! @param[in] this State recovery instance.
  !! @return \f$ t_N \f$.
  function state_recover_get_end_time(this) result(t)
    class(state_recover_t), intent(in) :: this
    real(kind=dp) :: t

    t = this%get_time(this%n_timesteps)
  end function state_recover_get_end_time

  !> BDF coefficients of the step that produced a recorded state.
  !! @param[in] this State recovery instance.
  !! @param[in] i Index of the state, from 1.
  !! @return `diffusion_coeffs` of the time scheme of the fluid in step
  !! \f$ i \f$, \f$ \Delta t_i \f$ times the coefficients of its BDF
  !! scheme, 0 past its order.
  function state_recover_get_bdf_coeffs(this, i) result(bd)
    class(state_recover_t), intent(in) :: this
    integer, intent(in) :: i
    real(kind=rp) :: bd(4)

    call state_recover_check_index(this, i, 1)
    bd = this%bdf_hist(:, i)
  end function state_recover_get_bdf_coeffs

  !> EXT coefficients of the step that produced a recorded state.
  !! @param[in] this State recovery instance.
  !! @param[in] i Index of the state, from 1.
  !! @return `advection_coeffs` of the time scheme of the fluid in step
  !! \f$ i \f$, 0 past its order.
  function state_recover_get_ext_coeffs(this, i) result(ab)
    class(state_recover_t), intent(in) :: this
    integer, intent(in) :: i
    real(kind=rp) :: ab(4)

    call state_recover_check_index(this, i, 1)
    ab = this%ext_hist(:, i)
  end function state_recover_get_ext_coeffs

  !> Orders of the time schemes of the step that produced a recorded state.
  !! @param[in] this State recovery instance.
  !! @param[in] i Index of the state, from 1.
  !! @param[out] ndiff Order of the BDF scheme in step \f$ i \f$.
  !! @param[out] nadv Order of the EXT scheme in step \f$ i \f$.
  subroutine state_recover_get_scheme_orders(this, i, ndiff, nadv)
    class(state_recover_t), intent(in) :: this
    integer, intent(in) :: i
    integer, intent(out) :: ndiff, nadv

    call state_recover_check_index(this, i, 1)
    ndiff = this%order_hist(1, i)
    nadv = this%order_hist(2, i)
  end subroutine state_recover_get_scheme_orders

  !> BDF coefficients of the exact transpose of the forward run for the
  !! adjoint of a recorded state.
  !! @details The adjoint of state \f$ m \f$ is the adjoint unknown paired
  !! with \f$ u_m \f$. Step \f$ m \f$ solves for \f$ u_m \f$ with its own
  !! \f$ b_1^{(m)} / \Delta t_m \f$, and the BDF histories of steps
  !! \f$ m + 1 \f$ to \f$ m + 3 \f$ weight \f$ u_m \f$ by their
  !! \f$ b_2 \f$, \f$ b_3 \f$ and \f$ b_4 \f$, the coefficients of
  !! `get_bdf_coeffs`. The column is
  !! \f$ (b_1^{(m)}, b_2^{(m+1)}, b_3^{(m+2)}, b_4^{(m+3)}) \f$, with 0 for a
  !! step past the last one. Divided by the adjoint's \f$ \Delta t_m \f$
  !! alone, as Neko's BDF terms are, it is the exact transpose, because the
  !! adjoint is scaled by \f$ 1 / \Delta t_m \f$, which cancels the
  !! \f$ \Delta t_{m+j} \f$ of each step.
  !! @param[in] this State recovery instance.
  !! @param[in] m Index of the state, from 1.
  !! @param[out] col The column, \f$ b_{j+1}^{(m+j)} \f$ in element
  !! \f$ j + 1 \f$.
  subroutine state_recover_get_adjoint_bdf_column(this, m, col)
    class(state_recover_t), intent(in) :: this
    integer, intent(in) :: m
    real(kind=rp), intent(out) :: col(4)
    integer :: j

    call state_recover_check_index(this, m, 1)
    col = 0.0_rp
    col(1) = this%bdf_hist(1, m)
    do j = 1, 3
       if (m + j .le. this%n_timesteps) col(j + 1) = this%bdf_hist(j + 1, m + j)
    end do
  end subroutine state_recover_get_adjoint_bdf_column

  !> EXT coefficients of the exact transpose of the forward run for the
  !! adjoint of a recorded state.
  !! @details The explicit terms of steps \f$ m + 1 \f$ to \f$ m + 3 \f$
  !! extrapolate those evaluated at \f$ u_m \f$ with their \f$ a_1 \f$,
  !! \f$ a_2 \f$ and \f$ a_3 \f$, the coefficients of `get_ext_coeffs`.
  !! In the adjoint scaled by \f$ 1 / \Delta t_m \f$ these become
  !! \f$ a_j^{(m+j)} \Delta t_{m+j} / \Delta t_m \f$, with 0 for a step past
  !! the last one. The initial state, \f$ m = 0 \f$, was produced by no
  !! step, and \f$ \Delta t_1 \f$ takes the place of \f$ \Delta t_m \f$.
  !! @param[in] this State recovery instance.
  !! @param[in] m Index of the state, 0 for the initial state.
  !! @param[out] col The column, \f$ a_j^{(m+j)} \Delta t_{m+j} /
  !! \Delta t_m \f$ in element \f$ j \f$ and 0 in element 4.
  subroutine state_recover_get_adjoint_ext_column(this, m, col)
    class(state_recover_t), intent(in) :: this
    integer, intent(in) :: m
    real(kind=rp), intent(out) :: col(4)
    real(kind=dp) :: dt_m
    integer :: j

    call state_recover_check_index(this, m, 0)
    col = 0.0_rp
    do j = 1, 3
       if (m + j .gt. this%n_timesteps) exit
       dt_m = this%dt_hist(max(m, 1))
       col(j) = real(real(this%ext_hist(j, m + j), dp) * &
            this%dt_hist(m + j) / dt_m, rp)
    end do
  end subroutine state_recover_get_adjoint_ext_column

  !> EXT coefficients of the exact transpose of the forward run for the
  !! coupling of an adjoint scalar to the adjoint of a recorded state.
  !! @details The scalar step of a forward step follows its fluid step, so
  !! scalar step \f$ m \f$ already advects with \f$ u_m \f$. The explicit
  !! terms of scalar steps \f$ m \f$ to \f$ m + 2 \f$ extrapolate that
  !! advection with their \f$ a_1 \f$, \f$ a_2 \f$ and \f$ a_3 \f$. In the
  !! adjoint scaled by \f$ 1 / \Delta t_m \f$ these become
  !! \f$ a_{j+1}^{(m+j)} \Delta t_{m+j} / \Delta t_m \f$, \f$ j = 0, 1, 2 \f$,
  !! with 0 for a step past the last one. The column is one level below the
  !! one of `get_adjoint_ext_column`, and is not 0 at \f$ m = N \f$.
  !! @param[in] this State recovery instance.
  !! @param[in] m Index of the state, from 1.
  !! @param[out] col The column, \f$ a_{j+1}^{(m+j)} \Delta t_{m+j} /
  !! \Delta t_m \f$ in element \f$ j + 1 \f$ and 0 in element 4.
  subroutine state_recover_get_adjoint_scalar_column(this, m, col)
    class(state_recover_t), intent(in) :: this
    integer, intent(in) :: m
    real(kind=rp), intent(out) :: col(4)
    integer :: j

    call state_recover_check_index(this, m, 1)
    col = 0.0_rp
    do j = 0, 2
       if (m + j .gt. this%n_timesteps) exit
       col(j + 1) = real(real(this%ext_hist(j + 1, m + j), dp) * &
            this%dt_hist(m + j) / this%dt_hist(m), rp)
    end do
  end subroutine state_recover_get_adjoint_scalar_column

  !> Time state as Neko had it after a recorded step.
  !! @details Fills `t`, `dt`, `tstep` and the histories `dtlag` and `tlag`
  !! of `time`, leaving its start and end time as they are. After step
  !! \f$ i \f$ the histories are \f$ \Delta t_{i-j+1} \f$ and
  !! \f$ t_{i-j} \f$ for \f$ j \le i \f$ and the history before the first
  !! step beyond that. The times are those the states are sampled at, see
  !! `get_time`, so with `count_time` they are counted in steps, `tlag`
  !! included, where the time state of the run held summed ones.
  !! @param[in] this State recovery instance.
  !! @param[in] i Index of the state, 0 for the state before the first step.
  !! @param[inout] time The time state to fill.
  subroutine state_recover_get_time_state(this, i, time)
    class(state_recover_t), intent(in) :: this
    integer, intent(in) :: i
    type(time_state_t), intent(inout) :: time
    integer :: j

    call state_recover_check_index(this, i, 0)
    if (i .eq. 0 .and. .not. this%initial_time_recorded) then
       call neko_error("The time state before the first step was not " // &
            "recorded")
    end if

    time%tstep = i
    time%t = this%t_sample(i)
    if (i .eq. 0) then
       time%dt = this%dt0
    else
       time%dt = this%dt_hist(i)
    end if

    do j = 1, size(time%dtlag)
       if (j .le. i) then
          time%dtlag(j) = this%dt_hist(i - j + 1)
          time%tlag(j) = this%t_sample(i - j)
       else
          time%dtlag(j) = this%dtlag0(j - i)
          time%tlag(j) = this%tlag0(j - i)
       end if
    end do
  end subroutine state_recover_get_time_state

  !> Number of steps the time grid has room for before it grows.
  !! @param[in] this State recovery instance.
  !! @return The number of steps, 0 before the first state is recorded.
  pure function state_recover_time_grid_capacity(this) result(capacity)
    class(state_recover_t), intent(in) :: this
    integer :: capacity

    capacity = 0
    if (allocated(this%dt_hist)) capacity = size(this%dt_hist)
  end function state_recover_time_grid_capacity

  !> Freeze the time steps of the recorded grid as the prescribed grid, which
  !! later runs replay and a `reset` keeps.
  !! @param[inout] this State recovery instance.
  subroutine state_recover_freeze_time_grid(this)
    class(state_recover_t), intent(inout) :: this

    if (this%n_timesteps .lt. 1) then
       call neko_error("There is no recorded time grid to freeze")
    end if

    if (allocated(this%prescribed_dt)) deallocate(this%prescribed_dt)
    allocate(this%prescribed_dt(this%n_timesteps))
    this%prescribed_dt = this%dt_hist(1:this%n_timesteps)
  end subroutine state_recover_freeze_time_grid

  !> Drop the prescribed grid, so that runs choose their time steps again.
  !! @param[inout] this State recovery instance.
  subroutine state_recover_unfreeze_time_grid(this)
    class(state_recover_t), intent(inout) :: this

    if (allocated(this%prescribed_dt)) deallocate(this%prescribed_dt)
  end subroutine state_recover_unfreeze_time_grid

  !> Whether a prescribed grid is set.
  !! @param[in] this State recovery instance.
  !! @return `.true.` from `freeze_time_grid` until `unfreeze_time_grid`.
  pure function state_recover_has_prescribed_grid(this) result(has_grid)
    class(state_recover_t), intent(in) :: this
    logical :: has_grid

    has_grid = allocated(this%prescribed_dt)
  end function state_recover_has_prescribed_grid

  !> Time step of a step of the prescribed grid.
  !! @param[in] this State recovery instance.
  !! @param[in] n Index of the step, from 1.
  !! @return \f$ \Delta t_n \f$ of the frozen grid.
  function state_recover_get_prescribed_dt(this, n) result(dt)
    class(state_recover_t), intent(in) :: this
    integer, intent(in) :: n
    real(kind=dp) :: dt
    character(len=256) :: msg

    if (.not. allocated(this%prescribed_dt)) then
       call neko_error("No prescribed time grid is set")
    end if
    if (n .lt. 1 .or. n .gt. size(this%prescribed_dt)) then
       write(msg, '(A,I0,A,I0,A)') "Step ", n, &
            " is past the prescribed time grid of ", &
            size(this%prescribed_dt), " steps"
       call neko_error(trim(msg))
    end if

    dt = this%prescribed_dt(n)
  end function state_recover_get_prescribed_dt

  !> The time of an unsteady run after a number of its time steps.
  !!
  !! The time is counted in steps from the time the run starts from, rather
  !! than summed step by step as the simulation's own time is. The round-off
  !! of that sum grows with the number of steps, and after a few hundred
  !! thousand of them it reaches the tolerance of `1e-6 * dt` that the time
  !! windows of the functionals allow, so a window boundary on a step could
  !! fall on the wrong side of it. At a fixed time step the state recovery
  !! therefore records the time of each sample counted here, and the
  !! forward and the adjoint run both take the time of a sample, and the
  !! adjoint run that of each of its steps, from that record.
  !! @note With a variable time step no time is counted in steps, and the
  !! record holds the time the simulation sums.
  !! @param start_time The time the run starts from.
  !! @param dt The time step.
  !! @param n_steps The number of time steps taken.
  !! @return The time after `n_steps` time steps.
  pure function time_after_steps(start_time, dt, n_steps) result(t)
    real(kind=dp), intent(in) :: start_time
    real(kind=dp), intent(in) :: dt
    integer, intent(in) :: n_steps
    real(kind=dp) :: t

    t = start_time + real(n_steps, kind=dp) * dt
  end function time_after_steps
end module state_recover
