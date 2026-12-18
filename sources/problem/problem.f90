!> @file problem.f90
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

!> Module for handling the optimization problem.
!!
!! This module defines the `problem_t` type which is the main interface for
!! the optimization problem. The problem is defined by a set of objectives and
!! constraints that are evaluated based on the design variables. The problem
!! also handles the output of the problem and the simulation.
module problem
  use num_types, only: rp, dp, xp
  use design, only: design_t
  use base_functional, only: base_functional_t
  use objective, only: objective_t, objective_wrapper_t, objective_factory
  use constraint, only: constraint_t, constraint_wrapper_t, constraint_factory
  use augmented_lagrangian_objective, only: augmented_lagrangian_objective_t
  use vector, only: vector_t
  use matrix, only: matrix_t
  use field, only: field_t
  use field_math, only: field_copy
  use device, only: HOST_TO_DEVICE, DEVICE_TO_HOST
  use json_module, only: json_file
  use json_utils, only: json_extract_item, json_get, json_get_or_default
  use simulation_m, only: simulation_t
  use nekotop_logger, only: nekotop_log
  use math, only: copy
  use time_state, only: time_state_t
  use vector_math, only: vector_add2, vector_cfill
  use time_step_controller, only: time_step_controller_t
  use simulation_adjoint, only: simulation_adjoint_init, &
       simulation_adjoint_step, simulation_adjoint_finalize
  use simulation, only: simulation_init, simulation_step, simulation_finalize
  use mpi_f08, only: MPI_WTIME
  use profiler, only: profiler_start_region, profiler_end_region
  use utils, only: neko_error, NEKO_FNAME_LEN
  implicit none
  private
  public :: time_after_steps

  !> The abstract problem type.
  type, public :: problem_t
     private

     !> The number of design variables.
     integer :: n_design = 0
     !> Number of objectives in the problem.
     integer :: n_objectives = 0
     !> Number of constraints in the problem.
     integer :: n_constraints = 0
     !> The time the last unsteady forward run started from: the start time
     !! of the case, or the time of the checkpoint a restarted run read.
     real(kind=dp) :: run_start_time = 0.0_dp
     !> Length of the last unsteady forward run. It is summed step by step
     !! as the functionals sum `value_weight`, so that it equals that of a
     !! functional without a time window bit for bit.
     real(kind=xp) :: run_time = 0.0_xp
     !> The velocity the last unsteady forward run started from. Its first
     !! step applies the design's Brinkman force to it, but the state
     !! recovery holds only the states after each step.
     type(field_t) :: u_initial
     !> See `u_initial`.
     type(field_t) :: v_initial
     !> See `u_initial`.
     type(field_t) :: w_initial
     !> During the unsteady adjoint run, the velocity of the primal step after
     !! the restored one. It advects the adjoint scalar.
     type(field_t) :: u_next
     !> See `u_next`.
     type(field_t) :: v_next
     !> See `u_next`.
     type(field_t) :: w_next

     !> The objective of the problem.
     class(objective_wrapper_t), allocatable, dimension(:) :: objective_list
     !> The constraints of the problem.
     class(constraint_wrapper_t), allocatable, dimension(:) :: constraint_list
   contains

     ! ----------------------------------------------------------------------- !
     ! Interfaces

     !> Constructor for the base class.
     procedure, pass(this), public :: init => problem_init
     !> Destructor for the base class.
     procedure, pass(this), public :: free => problem_free

     !> Evaluate the optimization problem.
     !! This is the main function that evaluates the problem. It should be
     !! implemented in the derived classes.
     procedure, pass(this), public :: compute => problem_compute

     !> Evaluate the sensitivity of the optimization problem.
     !! This is the main function that evaluates the problem sensitivity to the
     !! design. It should be implemented in the derived classes.
     procedure, pass(this), public :: compute_sensitivity => &
          problem_compute_sensitivity
     !> Run the unsteady problem forward in time while time integrating the
     !! objective function.
     procedure, pass(this), public :: run_forward_unsteady => &
          problem_run_forward_unsteady
     !> Run the unsteady adjoint backwards in time while time integrating the
     !! sensitivity.
     procedure, pass(this), public :: run_backward_unsteady => &
          problem_run_backward_unsteady
     !> Warn about objectives whose time window never overlapped the run.
     procedure, pass(this) :: check_objective_windows => &
          problem_check_objective_windows
     ! ----------------------------------------------------------------------- !
     ! Base class methods

     !> Read objective json-file.
     procedure, pass(this), public :: read_objectives => problem_read_objectives
     !> Read constraint json-file.
     procedure, pass(this), public :: read_constraints => &
          problem_read_constraints

     ! ----------------------------------------------------------------------- !
     ! Actual methods

     !> Sample the problem.
     procedure, pass(this), public :: write => problem_write
     !> Fill optimization log values.
     procedure, pass(this), public :: get_log_values => problem_get_log_values

     !> Add an objective to the list.
     procedure, pass(this), public :: add_objective => problem_add_objective
     !> Add a constraint to the list.
     procedure, pass(this), public :: add_constraint => problem_add_constraint

     ! ----------------------------------------------------------------------- !
     ! Internal Updater methods

     !> Update the objective function.
     procedure, pass(this) :: update_objectives => &
          problem_update_objectives
     !> Update the constraints.
     procedure, pass(this) :: update_constraints => &
          problem_update_constraints
     !> Update the objective sensitivities.
     procedure, pass(this) :: update_objective_sensitivities => &
          problem_update_objective_sensitivities
     !> Update the constraint sensitivities.
     procedure, pass(this) :: update_constraint_sensitivities => &
          problem_update_constraint_sensitivities

     !> Reset the objective function.
     procedure, pass(this) :: reset_objectives => &
          problem_reset_objectives
     !> Reset the constraints.
     procedure, pass(this) :: reset_constraints => &
          problem_reset_constraints
     !> Reset the objective sensitivities.
     procedure, pass(this) :: reset_objective_sensitivities => &
          problem_reset_objective_sensitivities
     !> Reset the constraint sensitivities.
     procedure, pass(this) :: reset_constraint_sensitivities => &
          problem_reset_constraint_sensitivities

     !> Accumulate the objective function.
     procedure, pass(this) :: accumulate_objectives => &
          problem_accumulate_objectives
     !> Accumulate the constraints.
     procedure, pass(this) :: accumulate_constraints => &
          problem_accumulate_constraints
     !> Accumulate the objective sensitivities.
     procedure, pass(this) :: accumulate_objective_sensitivities => &
          problem_accumulate_objective_sensitivities
     !> Accumulate the constraint sensitivities.
     procedure, pass(this) :: accumulate_constraint_sensitivities => &
          problem_accumulate_constraint_sensitivities

     ! ----------------------------------------------------------------------- !
     ! Public Getters

     !> Return the objective.
     procedure, pass(this), public :: get_objective_value => &
          problem_get_objective_value
     !> Return all components of the objective.
     procedure, pass(this), public :: get_all_objective_values => &
          problem_get_all_objective_values
     !> Return the constraints.
     procedure, pass(this), public :: get_constraint_values => &
          problem_get_constraint_values
     !> Return the sensitivity of the objective.
     procedure, pass(this), public :: get_objective_sensitivities => &
          problem_get_objective_sensitivities
     !> Return the sensitivity of the constraints.
     procedure, pass(this), public :: get_constraint_sensitivities => &
          problem_get_constraint_sensitivities

     !> Return the number of objectives.
     procedure, pass(this) :: get_n_objectives => problem_get_num_objectives
     !> Return the number of constraints.
     procedure, pass(this) :: get_n_constraints => problem_get_num_constraints
     !> Return the name of a constraint.
     procedure, pass(this), public :: get_constraint_name => &
          problem_get_constraint_name

     !> Return the logfile header
     procedure, pass(this) :: get_log_header => problem_get_log_header
     !> Return the logfile base size (excluding iter and optimizer extras)
     procedure, pass(this) :: get_log_size => problem_get_log_size

  end type problem_t

contains

  ! ========================================================================== !
  ! Base class methods

  !> The constructor for the base problem.
  subroutine problem_init(this, parameters, design, simulation)
    class(problem_t), intent(inout) :: this
    type(json_file), intent(inout) :: parameters
    class(design_t), intent(in) :: design
    type(simulation_t), optional, intent(inout) :: simulation

    call this%free()

    this%n_design = design%size()

    ! Read the objectives and constraints
    call this%read_objectives(parameters, design, simulation)
    call this%read_constraints(parameters, design, simulation)

  end subroutine problem_init

  !> Destructor for the base class
  subroutine problem_free(this)
    class(problem_t), intent(inout) :: this
    integer :: i

    this%n_design = 0
    this%n_objectives = 0
    this%n_constraints = 0
    this%run_start_time = 0.0_dp
    this%run_time = 0.0_xp
    call this%u_initial%free()
    call this%v_initial%free()
    call this%w_initial%free()
    call this%u_next%free()
    call this%v_next%free()
    call this%w_next%free()

    ! Free the objective list
    if (allocated(this%objective_list)) then
       do i = 1, size(this%objective_list)
          call this%objective_list(i)%free()
       end do
       deallocate(this%objective_list)
    end if

    ! Free the constraint list
    if (allocated(this%constraint_list)) then
       do i = 1, size(this%constraint_list)
          call this%constraint_list(i)%free()
       end do
       deallocate(this%constraint_list)
    end if
  end subroutine problem_free

  !> Sample the fields/design.
  subroutine problem_write(this, idx)
    class(problem_t), intent(inout) :: this
    integer, intent(in) :: idx

  end subroutine problem_write

  !> Fill optimization log values in caller-provided array.
  !! @param[in] this The problem object.
  !! @param[out] values Array to populate with log values.
  !! @param[in] include_constraints Include constraints in the log values.
  subroutine problem_get_log_values(this, values, include_constraints)
    class(problem_t), intent(in) :: this
    real(kind=rp), intent(out) :: values(:)
    logical, intent(in), optional :: include_constraints
    integer :: i, n, offset
    real(kind=rp) :: objective_value
    real(kind=rp), allocatable :: tmp(:)
    logical :: do_constraints

    if (present(include_constraints)) then
       do_constraints = include_constraints
    else
       do_constraints = .true.
    end if

    call this%get_objective_value(objective_value)
    values = 0.0_rp
    values(1) = objective_value

    offset = 2
    do i = 1, this%n_objectives
       n = this%objective_list(i)%objective%get_log_size()
       if (n .gt. 0) then
          allocate(tmp(n))
          call this%objective_list(i)%objective%get_log_values(tmp)
          values(offset:offset + n - 1) = tmp
          offset = offset + n
          deallocate(tmp)
       end if
    end do

    if (do_constraints) then
       do i = 1, this%n_constraints
          n = this%constraint_list(i)%constraint%get_log_size()
          if (n .gt. 0) then
             allocate(tmp(n))
             call this%constraint_list(i)%constraint%get_log_values(tmp)
             values(offset:offset + n - 1) = tmp
             offset = offset + n
             deallocate(tmp)
          end if
       end do
    end if
  end subroutine problem_get_log_values

  ! ========================================================================== !
  ! Handling constraints and objectives

  !> Read the objective from a parameters file.
  subroutine problem_read_objectives(this, parameters, design, simulation)
    class(problem_t), intent(inout) :: this
    type(json_file), intent(inout) :: parameters
    class(design_t), intent(in) :: design
    type(simulation_t), optional, intent(inout) :: simulation
    class(objective_t), allocatable :: objective

    ! A single objective term as its own json_file.
    character(len=:), allocatable :: path, type
    type(json_file) :: objective_json
    integer :: n_objectives, i
    logical :: dealias, dealias_fallback

    call nekotop_log%section("Reading objectives")

    ! Get the number of objectives.
    path = "optimization.objectives"
    if (parameters%valid_path(path)) then
       call parameters%info(path, n_children = n_objectives)

       ! Grab a single parameters entry and create a constraint from it.
       do i = 1, n_objectives
          call json_extract_item(parameters, path, i, objective_json)
          call json_get(objective_json, "type", type)
          call nekotop_log%message(type)

          call objective_factory(objective, objective_json, design, simulation)
          call this%add_objective(objective)
       end do
    end if

    if (present(simulation)) then
       if (allocated(objective)) deallocate(objective)
       allocate(augmented_lagrangian_objective_t::objective)
       select type (ALO => objective)
       class is (augmented_lagrangian_objective_t)
          call json_get(parameters, 'case.numerics.dealias', dealias_fallback)
          call json_get_or_default(parameters, &
               "optimization.augmented_lagrangian.dealias_sensitivity", &
               dealias, dealias_fallback)
          call ALO%init_from_attributes(design, simulation, weight = 1.0_rp, &
               name = "Augmented Lagrangian", mask_name = "", &
               dealias = dealias)
       end select
       call this%add_objective(objective)
    end if

    call nekotop_log%end_section()

  end subroutine problem_read_objectives

  !> Read the constraint from a parameters file.
  subroutine problem_read_constraints(this, parameters, design, simulation)
    class(problem_t), intent(inout) :: this
    type(json_file), intent(inout) :: parameters
    class(design_t), intent(in) :: design
    class(constraint_t), allocatable :: constraint
    type(simulation_t), optional, intent(inout) :: simulation

    ! A single constraint term as its own json_file.
    character(len=:), allocatable :: path, type
    type(json_file) :: constraint_json
    integer :: n_constraints, i

    call nekotop_log%section("Reading constraints")

    ! Get the number of constraints.
    path = "optimization.constraints"

    if (parameters%valid_path(path)) then
       call parameters%info(path, n_children = n_constraints)

       ! Grab a single parameters entry and create a constraint from it.
       do i = 1, n_constraints
          call json_extract_item(parameters, path, i, constraint_json)
          call json_get(constraint_json, "type", type)
          call nekotop_log%message(type)

          call constraint_factory(constraint, constraint_json, design, &
               simulation)
          call this%add_constraint(constraint)
       end do
    end if

    call nekotop_log%end_section()

  end subroutine problem_read_constraints

  !> Add an objective to the list.
  subroutine problem_add_objective(this, objective)
    class(problem_t), intent(inout) :: this
    class(objective_t), allocatable, intent(inout) :: objective
    class(objective_wrapper_t), allocatable, dimension(:) :: temp_list
    integer :: i, n

    n = 0
    if (allocated(this%objective_list)) then
       n = size(this%objective_list)
       call move_alloc(this%objective_list, temp_list)
       allocate(this%objective_list(n + 1))
       if (allocated(temp_list)) then
          do i = 1, n
             call move_alloc(temp_list(i)%objective, &
                  this%objective_list(i)%objective)
          end do
       end if
    else
       allocate(this%objective_list(1))
    end if

    call move_alloc(objective, this%objective_list(n + 1)%objective)
    this%n_objectives = n + 1
  end subroutine problem_add_objective

  !> Add an objective to the list.
  subroutine problem_add_constraint(this, constraint)
    class(problem_t), intent(inout) :: this
    class(constraint_t), allocatable, intent(inout) :: constraint
    class(constraint_wrapper_t), allocatable, dimension(:) :: temp_list
    integer :: i, n

    n = 0
    if (allocated(this%constraint_list)) then
       n = size(this%constraint_list)
       call move_alloc(this%constraint_list, temp_list)
       allocate(this%constraint_list(n + 1))
       if (allocated(temp_list)) then
          do i = 1, n
             call move_alloc(temp_list(i)%constraint, &
                  this%constraint_list(i)%constraint)
          end do
       end if
    else
       allocate(this%constraint_list(1))
    end if

    call move_alloc(constraint, this%constraint_list(n + 1)%constraint)
    this%n_constraints = n + 1
  end subroutine problem_add_constraint

  ! ========================================================================== !
  ! Problem part computation

  !> The computation of the objective function and constraints.
  subroutine problem_compute(this, design, simulation)
    class(problem_t), intent(inout) :: this
    class(design_t), intent(inout) :: design
    class(simulation_t), optional, intent(inout) :: simulation

    if (present(simulation)) then
       call simulation%reset()
       if (simulation%unsteady) then
          ! Objective value accumulated
          call this%run_forward_unsteady(simulation, design)
       else
          call simulation%run_forward()
          ! Compute objective value on steady field
          call this%update_objectives(design)
       end if
    else
       call this%update_objectives(design)
    end if

    call this%update_constraints(design)

  end subroutine problem_compute

  !> The computation of the objective function and constraints.
  subroutine problem_compute_sensitivity(this, design, simulation)
    class(problem_t), intent(inout) :: this
    class(design_t), intent(inout) :: design
    class(simulation_t), optional, intent(inout) :: simulation

    type(vector_t) :: objective_sensitivity

    if (present(simulation)) then
       if (simulation%unsteady) then
          ! Objective sensitivity accumulated
          call this%run_backward_unsteady(simulation, design)
       else
          call simulation%run_backward()
          ! Compute sensitivity on steady field
          call this%update_objective_sensitivities(design)
       end if
    else
       call this%update_objective_sensitivities(design)
    end if

    call this%update_constraint_sensitivities(design)

    call objective_sensitivity%init(this%n_design)
    call this%get_objective_sensitivities(objective_sensitivity)

    call design%map_backward(objective_sensitivity)

    call objective_sensitivity%free()
  end subroutine problem_compute_sensitivity

  !> Run the forward backwards
  subroutine problem_run_forward_unsteady(this, simulation, design)
    class(problem_t), intent(inout) :: this
    class(simulation_t), intent(inout) :: simulation
    class(design_t), intent(inout) :: design
    type(time_step_controller_t) :: dt_controller
    type(json_file) :: dt_params
    real(kind=dp) :: loop_start
    type(time_state_t) :: sample_time

    call json_get(simulation%neko_case%params, 'case.time', dt_params)
    call dt_controller%init(dt_params)

    call simulation%reset()
    call simulation_init(simulation%neko_case, dt_controller)
    call simulation%check_forward_density()

    ! Keep the velocity the first step starts from, for the adjoint run
    if (.not. allocated(this%u_initial%x)) then
       call this%u_initial%init(simulation%fluid%dm_Xh, "u_initial")
       call this%v_initial%init(simulation%fluid%dm_Xh, "v_initial")
       call this%w_initial%init(simulation%fluid%dm_Xh, "w_initial")
    end if
    call field_copy(this%u_initial, simulation%fluid%u)
    call field_copy(this%v_initial, simulation%fluid%v)
    call field_copy(this%w_initial, simulation%fluid%w)

    ! Reset the objective value to zero
    call this%reset_objectives()

    if (.not. allocated(simulation%state_recover)) then
       call neko_error("State recovery not initialized.")
    end if

    call profiler_start_region("Forward simulation")
    loop_start = MPI_WTIME()
    simulation%n_timesteps = 0
    this%run_time = 0.0_xp
    ! A restart from a checkpoint moves the time, but not the start time
    this%run_start_time = simulation%neko_case%time%t
    do while (.not. simulation%neko_case%time%is_done())
       simulation%n_timesteps = simulation%n_timesteps + 1
       ! step forward
       call simulation_step(simulation%neko_case, dt_controller, loop_start)
       call simulation%check_forward_density()
       this%run_time = this%run_time + &
            real(simulation%neko_case%time%dt, kind=xp)
       ! accumulate objective value, at the time the adjoint run gives the
       ! same sample, see `time_after_steps`
       sample_time = simulation%neko_case%time
       sample_time%t = time_after_steps(this%run_start_time, &
            simulation%neko_case%time%dt, simulation%n_timesteps)
       call this%accumulate_objectives(design, sample_time)
       ! save a checkpoint
       call simulation%state_recover%save()
    end do
    call profiler_end_region("Forward simulation")

    call this%check_objective_windows()

    call simulation_finalize(simulation%neko_case)

  end subroutine problem_run_forward_unsteady

  !> Warn about objectives whose time window never overlapped the run.
  !!
  !! Such an objective accumulates nothing and reports zero, which is easy to
  !! mistake for a well-performing design. Say so rather than staying silent.
  !! @param this The problem.
  subroutine problem_check_objective_windows(this)
    class(problem_t), intent(inout) :: this
    character(len=NEKO_FNAME_LEN) :: log_buf
    integer :: i

    do i = 1, this%n_objectives
       if (this%objective_list(i)%objective%value_weight .gt. 0.0_xp) cycle

       log_buf = "Objective '" // &
            this%objective_list(i)%objective%get_name() // &
            "' was never sampled; its time window misses the run."
       call nekotop_log%warning(log_buf)
    end do
  end subroutine problem_check_objective_windows

  !> Run the adjoint backwards
  subroutine problem_run_backward_unsteady(this, simulation, design)
    class(problem_t), target, intent(inout) :: this
    class(simulation_t), intent(inout) :: simulation
    class(design_t), intent(inout) :: design
    type(time_step_controller_t) :: dt_controller
    type(json_file) :: dt_params
    real(kind=dp) :: loop_start
    real(kind=dp) :: cfl
    integer :: i, j
    type(time_state_t) :: accumulation_time
    logical :: have_scalar

    if (.not. allocated(this%u_initial%x)) then
       call neko_error("The unsteady adjoint needs the initial velocity " // &
            "of a forward run of this problem.")
    end if

    call json_get(simulation%neko_case%params, 'case.time', dt_params)
    call dt_controller%init(dt_params)

    call simulation_adjoint_init(simulation%adjoint_case, dt_controller)

    ! Primal step i + 1 advects the scalar of step i with the new velocity of
    ! step i + 1. The adjoint scalar step after restoring step i transposes
    ! that advection, so it is advected with the velocity kept before the
    ! restore rather than with the restored one.
    have_scalar = allocated(simulation%adjoint_case%adjoint_scalars)
    if (have_scalar) then
       if (.not. allocated(this%u_next%x)) then
          call this%u_next%init(simulation%fluid%dm_Xh, "u_next")
          call this%v_next%init(simulation%fluid%dm_Xh, "v_next")
          call this%w_next%init(simulation%fluid%dm_Xh, "w_next")
       end if
       call set_adjoint_scalar_velocity(simulation, this%u_next, &
            this%v_next, this%w_next)
    end if

    ! Reset the sensitivity value to zero
    call this%reset_objective_sensitivities()

    cfl = simulation%adjoint_case%fluid_adj%compute_cfl( &
         simulation%adjoint_case%time%dt)
    loop_start = MPI_WTIME()

    if (.not. allocated(simulation%state_recover)) then
       call neko_error("State recovery not initialized.")
    end if

    call profiler_start_region("Adjoint simulation")

    do i = simulation%n_timesteps, 1, -1
       ! Keep the velocity of the step after the one to restore. Before the
       ! first restore it is that of the last step, which advects only the
       ! zero terminal adjoint scalar.
       if (have_scalar) then
          call field_copy(this%u_next, simulation%fluid%u)
          call field_copy(this%v_next, simulation%fluid%v)
          call field_copy(this%w_next, simulation%fluid%w)
       end if
       ! restore primal field
       call simulation%state_recover%restore(i)
       ! accumulate objective sensitivity
       accumulation_time = simulation%adjoint_case%time
       ! at the time the forward run sampled the restored state at, after i
       ! of its steps, rather than one derived from the adjoint's own time
       accumulation_time%t = time_after_steps(this%run_start_time, &
            simulation%neko_case%time%dt, i)
       call this%accumulate_objective_sensitivities(design, accumulation_time)
       ! The step's forcings consume the same primal sample, so each
       ! objective gates and scales its forcing by its own window there.
       do j = 1, this%n_objectives
          call this%objective_list(j)%objective%update_forcing_scale( &
               accumulation_time, this%run_time)
       end do
       ! Step the adjoint backwards over forward step i, at the time that
       ! step started from. Like the time of a sample, it is counted in
       ! steps from the time the run started from, rather than taken off the
       ! length of the run: the round-off of that difference can leave the
       ! last step just before the start, outside the window of every source
       ! term that starts there.
       call simulation_adjoint_step(simulation%adjoint_case, dt_controller, &
            cfl, loop_start, forward_time = time_after_steps( &
            this%run_start_time, simulation%neko_case%time%dt, i - 1))
    end do

    ! Each sample above pairs the restored velocity of step i with the
    ! adjoint velocity of the adjoint step before it: the design coupling
    ! term of primal step i + 1, whose Brinkman force acts on the velocity of
    ! step i. That leaves out primal step 1, whose force acts on the initial
    ! velocity, so its term, the initial velocity against the adjoint
    ! velocity of the last adjoint step, is added here, at the start time of
    ! the run. It takes over the time step of the sample at the end of the
    ! run, which pairs the last velocity with the zero terminal adjoint
    ! velocity and adds nothing else. The copy overwrites the restored first
    ! state, which nothing reads after this.
    call field_copy(simulation%fluid%u, this%u_initial)
    call field_copy(simulation%fluid%v, this%v_initial)
    call field_copy(simulation%fluid%w, this%w_initial)
    accumulation_time = simulation%adjoint_case%time
    accumulation_time%t = this%run_start_time
    do j = 1, this%n_objectives
       select type (o => this%objective_list(j)%objective)
       class is (augmented_lagrangian_objective_t)
          call o%accumulate_sensitivity(design, accumulation_time, &
               count_time = .false.)
       end select
    end do

    ! Point the adjoint scalars back at the primal velocity, so that they do
    ! not keep pointing at the velocity fields of this problem, which the
    ! drivers free before the simulation
    if (have_scalar) then
       call set_adjoint_scalar_velocity(simulation, simulation%fluid%u, &
            simulation%fluid%v, simulation%fluid%w)
    end if

    ! Leave every forcing scale at one, as the steady path assumes
    do j = 1, this%n_objectives
       call this%objective_list(j)%objective%reset_forcing_scale()
    end do

    call profiler_end_region("Adjoint simulation")

    call simulation_adjoint_finalize(simulation%adjoint_case)

  end subroutine problem_run_backward_unsteady

  !> Point the velocity that advects the adjoint scalars at the given fields.
  !! @param simulation The simulation.
  !! @param u The x-component of the velocity.
  !! @param v The y-component of the velocity.
  !! @param w The z-component of the velocity.
  subroutine set_adjoint_scalar_velocity(simulation, u, v, w)
    class(simulation_t), intent(inout) :: simulation
    type(field_t), target, intent(inout) :: u, v, w
    integer :: i

    associate(fields => &
         simulation%adjoint_case%adjoint_scalars%adjoint_scalar_fields)
      do i = 1, size(fields)
         fields(i)%u => u
         fields(i)%v => v
         fields(i)%w => w
      end do
    end associate
  end subroutine set_adjoint_scalar_velocity

  ! ========================================================================== !
  ! Update the objectives and constraints

  !> Update the objectives.
  !!
  !! This function should be called after the design has been updated.
  !! It will update the value of all the objectives.
  !! @param[inout] this The problem to update the objectives with.
  !! @param[in] design The design to update the objectives with.
  subroutine problem_update_objectives(this, design)
    class(problem_t), intent(inout) :: this
    class(design_t), intent(in) :: design
    integer :: i

    do i = 1, this%n_objectives
       call this%objective_list(i)%objective%update_value(design)
    end do
  end subroutine problem_update_objectives

  !> Update the constraints.
  !!
  !! This function should be called after the design has been updated.
  !! It will update the value of all the constraints.
  !! @param[inout] this The problem to update the objectives with.
  !! @param[in] design The design to update the constraints with.
  subroutine problem_update_constraints(this, design)
    class(problem_t), intent(inout) :: this
    class(design_t), intent(in) :: design
    integer :: i

    do i = 1, this%n_constraints
       call this%constraint_list(i)%constraint%update_value(design)
    end do
  end subroutine problem_update_constraints

  !> Update the sensitivity of the objectives.
  !!
  !! This function should be called after the design has been updated.
  !! It will update the sensitivity of all the objectives.
  !! @param[inout] this The problem to update the objectives with.
  !! @param[in] design The design to update the objectives with.
  subroutine problem_update_objective_sensitivities(this, design)
    class(problem_t), intent(inout) :: this
    class(design_t), intent(in) :: design
    integer :: i

    do i = 1, this%n_objectives
       call this%objective_list(i)%objective%update_sensitivity(design)
    end do
  end subroutine problem_update_objective_sensitivities

  !> Update the sensitivity of the constraints.
  !!
  !! This function should be called after the design has been updated.
  !! It will update the sensitivity of all the constraints.
  !! @param[inout] this The problem to update the objectives with.
  !! @param[in] design The design to update the constraints with.
  subroutine problem_update_constraint_sensitivities(this, design)
    class(problem_t), intent(inout) :: this
    class(design_t), intent(in) :: design
    integer :: i

    do i = 1, this%n_constraints
       call this%constraint_list(i)%constraint%update_sensitivity(design)
    end do
  end subroutine problem_update_constraint_sensitivities

  ! ========================================================================== !
  ! Reset the objectives and constraints

  !> Reset the objectives.
  !!
  !! This function will reset all objectives to zero.
  !! @param[inout] this The problem to reset the objectives with.
  subroutine problem_reset_objectives(this)
    class(problem_t), intent(inout) :: this
    integer :: i

    do i = 1, this%n_objectives
       call this%objective_list(i)%objective%reset_value()
    end do
  end subroutine problem_reset_objectives

  !> Reset the constraints.
  !!
  !! This function will reset all the constraints to zero.
  !! @param[inout] this The problem to reset the objectives with.
  subroutine problem_reset_constraints(this)
    class(problem_t), intent(inout) :: this
    integer :: i

    do i = 1, this%n_constraints
       call this%constraint_list(i)%constraint%reset_value()
    end do
  end subroutine problem_reset_constraints

  !> Reset the sensitivity of the objectives.
  !!
  !! This function will reset all the objective sensitivity to zero.
  !! @param[inout] this The problem to reset the objectives with.
  subroutine problem_reset_objective_sensitivities(this)
    class(problem_t), intent(inout) :: this
    integer :: i

    do i = 1, this%n_objectives
       call this%objective_list(i)%objective%reset_sensitivity()
    end do
  end subroutine problem_reset_objective_sensitivities

  !> Reset the sensitivity of the constraints.
  !!
  !! This function will reset all the constraint sensitivity to zero.
  !! @param[inout] this The problem to reset the objectives with.
  subroutine problem_reset_constraint_sensitivities(this)
    class(problem_t), intent(inout) :: this
    integer :: i

    do i = 1, this%n_constraints
       call this%constraint_list(i)%constraint%reset_sensitivity()
    end do
  end subroutine problem_reset_constraint_sensitivities

  ! ========================================================================== !
  ! Accumulate the objectives and constraints

  !> Accumulate the objectives.
  !!
  !! This function will accumulate all objectives.
  !! @param[inout] this The problem to accumulate the objectives with.
  !! @param[in] design The design to accumulate the objectives with.
  !! @param[in] time The current time state.
  subroutine problem_accumulate_objectives(this, design, time)
    class(problem_t), intent(inout) :: this
    class(design_t), intent(in) :: design
    type(time_state_t), intent(in) :: time
    integer :: i

    do i = 1, this%n_objectives
       call this%objective_list(i)%objective%accumulate_value(design, time)
    end do
  end subroutine problem_accumulate_objectives

  !> Accumulate the constraints.
  !!
  !! This function will accumulate all the constraints.
  !! @param[inout] this The problem to accumulate the objectives with.
  !! @param[in] design The design to accumulate the constraints with.
  !! @param[in] time The current time state.
  subroutine problem_accumulate_constraints(this, design, time)
    class(problem_t), intent(inout) :: this
    class(design_t), intent(in) :: design
    type(time_state_t), intent(in) :: time
    integer :: i

    do i = 1, this%n_constraints
       call this%constraint_list(i)%constraint%accumulate_value(design, time)
    end do
  end subroutine problem_accumulate_constraints

  !> Accumulate the sensitivity of the objectives.
  !!
  !! This function will accumulate all the objective sensitivity.
  !! @param[inout] this The problem to accumulate the objectives with.
  !! @param[in] design The design to accumulate the objectives with.
  !! @param[in] time The current time state.
  subroutine problem_accumulate_objective_sensitivities(this, design, time)
    class(problem_t), intent(inout) :: this
    class(design_t), intent(in) :: design
    type(time_state_t), intent(in) :: time
    integer :: i

    do i = 1, this%n_objectives
       call this%objective_list(i)%objective%accumulate_sensitivity(design, &
            time)
    end do
  end subroutine problem_accumulate_objective_sensitivities

  !> Accumulate the sensitivity of the constraints.
  !!
  !! This function will accumulate all the constraint sensitivity.
  !! @param[inout] this The problem to accumulate the objectives with.
  !! @param[in] design The design to accumulate the constraints with.
  !! @param[in] time The current time state.
  subroutine problem_accumulate_constraint_sensitivities(this, design, time)
    class(problem_t), intent(inout) :: this
    class(design_t), intent(in) :: design
    type(time_state_t), intent(in) :: time
    integer :: i

    do i = 1, this%n_constraints
       call this%constraint_list(i)%constraint%accumulate_sensitivity(design, &
            time)
    end do
  end subroutine problem_accumulate_constraint_sensitivities

  ! ========================================================================== !
  ! Problem part getters

  !> Construct and get the objective.
  !!
  !! This function constructs the objective value from the individual
  !! objectives and their weights.
  !! @param[in] this The problem to update the objectives with.
  !! @param[out] objective_value The weighted sum of all objective values.
  subroutine problem_get_objective_value(this, objective_value)
    class(problem_t), intent(in) :: this
    real(kind=rp), intent(out) :: objective_value
    integer :: i

    objective_value = 0.0_rp
    do i = 1, this%n_objectives
       objective_value = objective_value + &
            this%objective_list(i)%objective%get_weight() * &
            this%objective_list(i)%objective%get_value()
    end do

  end subroutine problem_get_objective_value

  !> Construct and get the objective.
  !!
  !! This function returns all the indivual objectives comprising the
  !! objective function
  !! @param[in] this The problem to update the objectives with.
  !! @param[inout] all_objective_values A vector containing all objectives
  subroutine problem_get_all_objective_values(this, all_objective_values)
    class(problem_t), intent(in) :: this
    type(vector_t), intent(inout) :: all_objective_values
    integer :: i

    do i = 1, this%n_objectives
       all_objective_values%x(i) = this%objective_list(i)%objective%value
    end do

    call all_objective_values%copy_from(HOST_TO_DEVICE, sync = .true.)

  end subroutine problem_get_all_objective_values

  !> Construct and get the constraints.
  !!
  !! This function constructs the constraint values from the individual
  !! constraints.
  !! @param[in] this The problem to update the objectives with.
  !! @param[inout] constraint_value The vector of all constraint values.
  subroutine problem_get_constraint_values(this, constraint_value)
    class(problem_t), intent(in) :: this
    type(vector_t), intent(inout) :: constraint_value
    integer :: i

    do i = 1, this%n_constraints
       constraint_value%x(i) = this%constraint_list(i)%constraint%value
    end do

    call constraint_value%copy_from(HOST_TO_DEVICE, sync = .true.)

  end subroutine problem_get_constraint_values

  !> Construct and get the sensitivity of the objective.
  !!
  !! This function constructs the sensitivity of the objective value from the
  !! individual objectives and their weights.
  !! @param[in] this The problem to update the objectives with.
  !! @param[inout] sensitivity The weighted sum of all objective sensitivities.
  subroutine problem_get_objective_sensitivities(this, sensitivity)
    class(problem_t), intent(in) :: this
    type(vector_t), intent(inout) :: sensitivity
    integer :: i

    call vector_cfill(sensitivity, 0.0_rp)
    do i = 1, this%n_objectives
       call vector_add2(sensitivity, &
            this%objective_list(i)%objective%sensitivity)
    end do

  end subroutine problem_get_objective_sensitivities

  !> Construct and get the sensitivity of the constraints.
  !!
  !! This function constructs the sensitivity of the constraint values from the
  !! individual constraints.
  !!
  !! **Layout**: row \f$i\f$ of `sensitivity` holds the sensitivity of
  !! constraint \f$i\f$, so the matrix is `(n_constraints, n_design)` and
  !! *not* the other way round. That is asserted on below rather than assumed,
  !! because a transposed allocation is silent at `n_constraints == 1` -- the
  !! two shapes hold the same number of entries and the single row spans the
  !! whole allocation -- and becomes memory corruption the moment a second
  !! constraint is added. A caller got this wrong for exactly that reason.
  !!
  !! @param[in] this The problem to update the objectives with.
  !! @param[inout] sensitivity The matrix of all constraint sensitivities,
  !!        shaped `(n_constraints, n_design)`.
  subroutine problem_get_constraint_sensitivities(this, sensitivity)
    class(problem_t), intent(inout) :: this
    type(matrix_t), intent(inout) :: sensitivity
    character(len=128) :: shape_str
    integer :: i, j

    if (sensitivity%get_nrows() .ne. this%n_constraints .or. &
         sensitivity%get_ncols() .ne. this%n_design) then
       write(shape_str, '(A,I0,A,I0,A,I0,A,I0,A)') &
            ' expected (', this%n_constraints, ', ', this%n_design, &
            '), got (', sensitivity%get_nrows(), ', ', &
            sensitivity%get_ncols(), ')'
       call neko_error('get_constraint_sensitivities: the destination ' // &
            'matrix must be (n_constraints, n_design);' // trim(shape_str))
    end if

    ! Copy all constraint sensitivities to host, sync on last one
    do i = 1, this%n_constraints
       call this%constraint_list(i)%constraint%sensitivity%copy_from( &
            DEVICE_TO_HOST, sync = i .eq. this%n_constraints)
    end do

    ! Written element-wise rather than through a contiguous row pointer: a
    ! row of a column-major matrix is strided, so remapping it onto a
    ! contiguous array is non-conforming and aliases the neighbouring rows.
    do i = 1, this%n_constraints
       do j = 1, this%n_design
          sensitivity%x(i, j) = &
               this%constraint_list(i)%constraint%sensitivity%x(j)
       end do
    end do

    call sensitivity%copy_from(HOST_TO_DEVICE, sync = .true.)

  end subroutine problem_get_constraint_sensitivities

  ! ========================================================================== !
  ! Simple getters

  !> Return the number of objectives.
  pure function problem_get_num_objectives(this) result(n)
    class(problem_t), intent(in) :: this
    integer :: n

    n = this%n_objectives
  end function problem_get_num_objectives

  !> Return the number of constraints.
  pure function problem_get_num_constraints(this) result(n)
    class(problem_t), intent(in) :: this
    integer :: n

    n = this%n_constraints
  end function problem_get_num_constraints

  !> Return the name of a constraint.
  !!
  !! The constraint list is private, so a caller selecting a constraint by
  !! the name it was given in the case file has no other way to resolve it.
  !!
  !! @param[in] this The problem object.
  !! @param[in] i 1-based index of the constraint, in case-file order.
  !! @return The constraint's name.
  function problem_get_constraint_name(this, i) result(name)
    class(problem_t), intent(in) :: this
    integer, intent(in) :: i
    character(len=25) :: name

    if (i .lt. 1 .or. i .gt. this%n_constraints) then
       call neko_error('get_constraint_name: constraint index out of range')
    end if

    name = this%constraint_list(i)%constraint%name

  end function problem_get_constraint_name

  !> Return the header for the problem.
  !! @param[in] this The problem object.
  !! @param[in] include_constraints Include constraints in the header.
  !! @return buff Comma-separated header string.
  function problem_get_log_header(this, include_constraints) result(buff)
    class(problem_t), intent(in) :: this
    logical, intent(in), optional :: include_constraints
    character(len=:), allocatable :: buff
    integer :: i
    logical :: do_constraints

    buff = "Total objective function"
    if (present(include_constraints)) then
       do_constraints = include_constraints
    else
       do_constraints = this%get_n_constraints() .gt. 0
    end if

    do i = 1, this%get_n_objectives()
       call problem_append_log_headers(buff, this%objective_list(i)%objective)
    end do

    if (do_constraints) then
       do i = 1, this%get_n_constraints()
          call problem_append_log_headers(buff, &
               this%constraint_list(i)%constraint)
       end do
    end if

  end function problem_get_log_header

  !> Append the log headers of a functional to a comma-separated header.
  !!
  !! The headers are the functional's name plus a suffix of its own choosing,
  !! such as `.weight`. Their buffer holds at least `min_width` characters,
  !! the room every header has always had, and grows with the name to leave
  !! `suffix_len` characters after it. A name of any length therefore
  !! arrives in full, and a short name still leaves room for a long suffix.
  !! Only a header longer than both can be cut, and that cut is made inside
  !! `get_log_headers`, which fills a buffer of fixed length. A header that
  !! fills its buffer is reported, since it may have been cut. A cut that
  !! leaves a blank as the last character kept looks like padding, and
  !! cannot be detected through this interface.
  !! @param[inout] buff The header to append to.
  !! @param[in] functional The functional whose headers are appended.
  subroutine problem_append_log_headers(buff, functional)
    character(len=:), allocatable, intent(inout) :: buff
    class(base_functional_t), intent(in) :: functional
    integer, parameter :: min_width = 256
    integer, parameter :: suffix_len = 32
    character(len=NEKO_FNAME_LEN) :: log_buf
    integer :: j, n, width

    n = functional%get_log_size()
    if (n .lt. 1) return

    width = max(min_width, len(functional%get_name()) + suffix_len)
    block
      character(len=width) :: headers(n)

      call functional%get_log_headers(headers)

      do j = 1, n
         if (len_trim(headers(j)) .eq. width) then
            log_buf = "Log header may be truncated: " // headers(j)
            call nekotop_log%warning(log_buf)
         end if
         buff = buff // ", " // trim(headers(j))
      end do
    end block
  end subroutine problem_append_log_headers

  !> Return the base log size (excluding iter and optimizer extras).
  !! @param[in] this The problem object.
  !! @param[in] include_constraints Include constraints in the size count.
  !! @return n Number of log entries excluding iteration and optimizer extras.
  function problem_get_log_size(this, include_constraints) result(n)
    class(problem_t), intent(in) :: this
    logical, intent(in), optional :: include_constraints
    integer :: n, i
    logical :: do_constraints

    n = 1
    if (present(include_constraints)) then
       do_constraints = include_constraints
    else
       do_constraints = .true.
    end if
    do i = 1, this%get_n_objectives()
       n = n + this%objective_list(i)%objective%get_log_size()
    end do

    if (do_constraints) then
       do i = 1, this%get_n_constraints()
          n = n + this%constraint_list(i)%constraint%get_log_size()
       end do
    end if

  end function problem_get_log_size

  !> The time of an unsteady run after a number of its time steps.
  !!
  !! The time is counted in steps from the time the run starts from, rather
  !! than summed step by step as the simulation's own time is. The round-off
  !! of that sum grows with the number of steps, and after a few hundred
  !! thousand of them it reaches the tolerance of `1e-6 * dt` that the time
  !! windows of the functionals allow. A window boundary on a step could then
  !! be decided differently by the forward run and by the adjoint run, which
  !! sums a time of its own. Both therefore take the time of a sample from
  !! here, and the adjoint run the time of each of its steps too.
  !! @note All the steps are of the same length: `simulation_t` rejects a
  !! variable time step for an unsteady problem. With a variable one the time
  !! after each step would have to be recorded instead.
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
end module problem
