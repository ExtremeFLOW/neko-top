!> @file objective.f90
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

!> Implements the `objective_t` type.
module objective
  use base_functional, only: base_functional_t
  use simulation_m, only: simulation_t
  use design, only: design_t
  use num_types, only: rp, dp, xp
  use point_zone_registry, only: neko_point_zone_registry
  use json_module, only: json_file
  use time_state, only: time_state_t
  use source_term, only: source_term_t
  use source_term_handler, only: source_term_handler_t
  use utils, only: neko_error, NEKO_FNAME_LEN
  use nekotop_logger, only: nekotop_log
  use continuation_scheduler, only: nekotop_continuation
  implicit none
  private

  public :: objective_t, objective_factory, objective_wrapper_t
  public :: objective_allocator, register_objective, objective_allocate

  !> The abstract objective type.
  !!
  !! This is the base class for objectives, which is a type of base functional.
  !! Each objective contain a weight that is used to scale the objective value.
  type, abstract, extends(base_functional_t) :: objective_t
     !> Weight of the objective in the overall cost function
     real(kind=rp) :: weight = 1.0_rp
     !> Scale of the objective's adjoint forcing. The forcing source term
     !! is a copy held by the adjoint, and the objective is moved after
     !! building it, so the two share this scale through an allocated
     !! pointer. It is one outside an unsteady adjoint run, during which
     !! `update_forcing_scale` sets it before every adjoint step.
     real(kind=rp), pointer :: forcing_scale => null()
     !> The source terms of the adjoint equation the adjoint forcing was
     !! added to, see `add_forcing`.
     class(source_term_handler_t), pointer :: forcing_handler => null()
     !> The adjoint forcing, as held by `forcing_handler`.
     class(source_term_t), pointer :: forcing_term => null()

   contains

     !> Initializer for the base class
     procedure, pass(this) :: init_base => objective_init_base
     !> Destructor of the base class
     procedure, pass(this) :: free_base => objective_free_base
     !> Get the weight of the objective
     procedure, pass(this) :: get_weight => objective_get_weight
     !> Get the time window to give the adjoint forcing source term
     procedure, pass(this) :: get_forcing_window => &
          objective_get_forcing_window
     !> Set the adjoint forcing scale for one unsteady adjoint step
     procedure, pass(this) :: update_forcing_scale => &
          objective_update_forcing_scale
     !> Reset the adjoint forcing scale to one
     procedure, pass(this) :: reset_forcing_scale => &
          objective_reset_forcing_scale
     !> Add the adjoint forcing to the adjoint equation it forces
     procedure, pass(this) :: add_forcing => objective_add_forcing
     !> Get number of log entries for this objective
     procedure, pass(this) :: get_log_size => objective_get_log_size
     !> Get header labels for this objective's log entries
     procedure, pass(this) :: get_log_headers => objective_get_log_headers
     !> Get values for this objective's log entries
     procedure, pass(this) :: get_log_values => objective_get_log_values

  end type objective_t

  !> Wrapper for objectives for use in lists.
  type :: objective_wrapper_t
     class(objective_t), allocatable :: objective
   contains
     procedure, pass(this) :: free => objective_wrapper_free
  end type objective_wrapper_t

  ! -------------------------------------------------------------------------- !
  ! Explicit interfaces

  !> Factory function
  !! Allocates and initialises an objective from its JSON entry. The type is
  !! given by the entry's `type`, either built-in or registered with
  !! `register_objective`. The objective is initialised with the simulation
  !! when one is given and without it otherwise.
  !! @param object The objective to be created.
  !! @param json The JSON entry of the objective.
  !! @param design The design.
  !! @param simulation The simulation. [optional]
  interface objective_factory
     module subroutine objective_factory(object, json, design, simulation)
       class(objective_t), allocatable, intent(inout) :: object
       type(json_file), intent(inout) :: json
       class(design_t), intent(in) :: design
       type(simulation_t), target, optional, intent(inout) :: simulation
     end subroutine objective_factory
  end interface objective_factory

  !> Allocator
  !! Allocates an objective of the type with the given name, looking first
  !! among the built-in types and then among the registered ones.
  !! @param object The objective to be allocated.
  !! @param type_name The name of the type to allocate.
  interface objective_allocator
     module subroutine objective_allocator(object, type_name)
       class(objective_t), allocatable, intent(inout) :: object
       character(len=*), intent(in) :: type_name
     end subroutine objective_allocator
  end interface objective_allocator

  ! -------------------------------------------------------------------------- !
  ! Machinery for injecting user-defined types

  !> Interface for an objective allocator.
  !! Implemented in user code, it should allocate `object` to the custom
  !! objective type.
  !! @param object The objective to be allocated.
  abstract interface
     subroutine objective_allocate(object)
       import objective_t
       class(objective_t), allocatable, intent(inout) :: object
     end subroutine objective_allocate
  end interface

  !> Register a custom objective type.
  !! Called in user code, before the problem is initialised, to make a
  !! custom objective available to the case file under a type name.
  !! @param type_name The name of the type, as given in the case file.
  !! @param allocator The allocator for the custom type.
  interface register_objective
     module subroutine register_objective(type_name, allocator)
       character(len=*), intent(in) :: type_name
       procedure(objective_allocate), pointer, intent(in) :: allocator
     end subroutine register_objective
  end interface register_objective

contains

  ! -------------------------------------------------------------------------- !
  ! Implementations for the base class

  !> Initialize the objective base class.
  !! @param this The objective.
  !! @param name The name of the objective.
  !! @param design_size The number of design variables.
  !! @param weight The weight of the objective function.
  !! @param mask_name The name design the mask. [optional]
  !! @param start_time start of the integration window. [optional]
  !! @param end_time end of the integration window. [optional]
  subroutine objective_init_base(this, name, design_size, weight, mask_name, &
       start_time, end_time)
    class(objective_t), intent(inout) :: this
    character(len=*), intent(in) :: name
    integer, intent(in) :: design_size
    real(kind=rp), intent(in) :: weight
    character(len=*), intent(in), optional :: mask_name
    real(kind=dp), intent(in), optional :: start_time
    real(kind=dp), intent(in), optional :: end_time

    call this%free_base()

    this%name = trim(name)
    call this%sensitivity%init(design_size)

    this%weight = weight

    allocate(this%forcing_scale)
    this%forcing_scale = 1.0_rp

    if (present(mask_name)) then
       if (mask_name .ne. "") then
          this%has_mask = .true.
          this%mask => neko_point_zone_registry%get_point_zone(mask_name)
       end if
    end if

    if (present(start_time)) then
       this%start_time = start_time
    else
       this%start_time = 0.0_dp
    end if

    if (present(end_time)) then
       this%end_time = end_time
    else
       this%end_time = huge(0.0_dp)
    end if

  end subroutine objective_init_base

  !> Free the base class
  subroutine objective_free_base(this)
    class(objective_t), target, intent(inout) :: this

    ! Nothing may keep a pointer into a freed objective: neither the adjoint
    ! to the weight and the forcing scale, through the adjoint forcing, nor
    ! the continuation scheduler to the weight, deregistered below.
    if (associated(this%forcing_handler)) then
       call this%forcing_handler%remove_source_term(this%forcing_term)
    end if
    nullify(this%forcing_handler)
    nullify(this%forcing_term)

    if (allocated(this%name)) deallocate(this%name)
    call nekotop_continuation%deregister(this%weight)
    this%weight = 1.0_rp
    if (associated(this%forcing_scale)) deallocate(this%forcing_scale)

    this%value = 0.0_rp
    this%value_weight = 0.0_xp
    this%sensitivity_weight = 0.0_xp
    this%start_time = 0.0_dp
    this%end_time = huge(0.0_dp)
    call this%sensitivity%free()

    this%has_mask = .false.
    if (associated(this%mask)) nullify(this%mask)

  end subroutine objective_free_base

  !> Return number of log entries for this objective.
  !! @param[in] this The objective object.
  !! @return n Number of log entries.
  function objective_get_log_size(this) result(n)
    class(objective_t), intent(in) :: this
    integer :: n

    n = 2
  end function objective_get_log_size

  !> Populate log header labels for this objective.
  !! @param[in] this The objective object.
  !! @param[out] headers Header labels for each log entry.
  subroutine objective_get_log_headers(this, headers)
    class(objective_t), intent(in) :: this
    character(len=*), intent(out) :: headers(:)
    character(len=:), allocatable :: prefix

    if (size(headers) .lt. 1) return
    prefix = this%get_name()
    headers(1) = prefix
    if (size(headers) .lt. 2) return
    headers(2) = prefix // '.weight'
  end subroutine objective_get_log_headers

  !> Populate log values for this objective.
  !! @param[in] this The objective object.
  !! @param[out] values Values corresponding to the log headers.
  subroutine objective_get_log_values(this, values)
    class(objective_t), intent(in) :: this
    real(kind=rp), intent(out) :: values(:)

    if (size(values) .lt. 1) return
    values(1) = this%value
    if (size(values) .lt. 2) return
    values(2) = this%weight
  end subroutine objective_get_log_values

  ! -------------------------------------------------------------------------- !
  ! Implementations for the wrapper

  !> Free the objective wrapper.
  subroutine objective_wrapper_free(this)
    class(objective_wrapper_t), intent(inout) :: this
    if (allocated(this%objective)) then
       call this%objective%free()
       deallocate(this%objective)
    end if
  end subroutine objective_wrapper_free

  !> Get the weight of the objective
  pure function objective_get_weight(this) result(w)
    class(objective_t), intent(in) :: this
    real(kind=rp) :: w
    w = this%weight
  end function objective_get_weight

  !> Get the time window to give the adjoint forcing source term.
  !!
  !! A source term compares its window with the adjoint clock, not with the
  !! time of the primal state the forcing consumes, so it always gets an
  !! open window. On the unsteady path `update_forcing_scale` gates the
  !! forcing by the objective's window instead. A steady problem evaluates
  !! its objectives once, on the converged field, and ignores the window, so
  !! a steady problem with one says so in the log.
  !! @param this The objective.
  !! @param simulation The simulation.
  !! @param start_time Start of the source term's window.
  !! @param end_time End of the source term's window.
  subroutine objective_get_forcing_window(this, simulation, start_time, &
       end_time)
    class(objective_t), intent(in) :: this
    type(simulation_t), intent(in) :: simulation
    real(kind=rp), intent(out) :: start_time
    real(kind=rp), intent(out) :: end_time
    character(len=NEKO_FNAME_LEN) :: log_buf

    start_time = 0.0_rp
    end_time = huge(0.0_rp)

    ! The objective's window is the open default unless the case set one
    if (.not. simulation%unsteady .and. &
         (this%start_time .gt. 0.0_dp .or. this%end_time .lt. huge(0.0_dp)) &
         ) then
       log_buf = "Note: objective '" // this%get_name() // &
            "' has a time window, which a steady problem ignores."
       call nekotop_log%message(log_buf)
    end if
  end subroutine objective_get_forcing_window

  !> Set the adjoint forcing scale for one unsteady adjoint step.
  !!
  !! The objective is the mean over its window, of length `value_weight`,
  !! and its forcing is the plain derivative of the integrand. The design
  !! coupling term is the mean over the whole run instead. The forcing is
  !! therefore scaled by the run length over the window length, and is off
  !! when the primal sample the step consumes lies outside the window. For
  !! an objective without a window the scale is exactly one.
  !! @param this The objective.
  !! @param time The time state of the primal sample the step consumes.
  !! @param run_time Length of the forward run, summed as `value_weight`.
  subroutine objective_update_forcing_scale(this, time, run_time)
    class(objective_t), intent(inout) :: this
    type(time_state_t), intent(in) :: time
    real(kind=xp), intent(in) :: run_time

    if (this%in_window(time) .and. this%value_weight .gt. 0.0_xp) then
       this%forcing_scale = real(run_time / this%value_weight, kind=rp)
    else
       this%forcing_scale = 0.0_rp
    end if
  end subroutine objective_update_forcing_scale

  !> Reset the adjoint forcing scale to one.
  !!
  !! The unsteady path calls this after its last adjoint step, so that the
  !! scale set for that step does not outlive the run. Everywhere else, as
  !! on the steady path, the forcing is applied unscaled.
  !! @param this The objective.
  subroutine objective_reset_forcing_scale(this)
    class(objective_t), intent(inout) :: this

    this%forcing_scale = 1.0_rp
  end subroutine objective_reset_forcing_scale

  !> Add the adjoint forcing of the objective to the source terms of the
  !! adjoint equation it forces. These hold a copy of the forcing, which
  !! `free_base` removes again, so that re-initialising the objective leaves
  !! one forcing rather than adding a second. An objective adds one forcing,
  !! and adding a second is an error.
  !! @param this The objective.
  !! @param handler The source terms of the adjoint equation. Must stay
  !! valid until the objective is freed.
  !! @param forcing The adjoint forcing.
  subroutine objective_add_forcing(this, handler, forcing)
    class(objective_t), intent(inout) :: this
    class(source_term_handler_t), target, intent(inout) :: handler
    class(source_term_t), intent(in) :: forcing
    integer :: n

    if (associated(this%forcing_term)) then
       call neko_error("Objective " // this%get_name() // &
            " adds a second adjoint forcing")
    end if

    call handler%add_source_term(forcing)

    ! The handler appends the copy.
    n = size(handler%source_terms)
    this%forcing_handler => handler
    this%forcing_term => handler%source_terms(n)%source_term
  end subroutine objective_add_forcing

end module objective

