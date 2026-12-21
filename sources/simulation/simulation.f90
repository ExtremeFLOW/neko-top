!> @file simulation.f90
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
!> Implements the `steady_problem_t` type.
! Here, we simply march forward to steady state solutions
module simulation_m
  use case, only: case_t
  use user_access_singleton, only: neko_user_access
  use adjoint_case, only: adjoint_case_t
  use adjoint_density, only: adjoint_density_check
  use fluid_scheme_incompressible, only: fluid_scheme_incompressible_t
  use adjoint_fluid_scheme, only: adjoint_fluid_scheme_t
  use adjoint_fluid_scheme_incompressible, only: &
       adjoint_fluid_scheme_incompressible_t
  use adjoint_fluid_pnpn, only: adjoint_fluid_pnpn_t
  use adjoint_scalars, only: adjoint_scalars_t
  use scalars, only: scalars_t
  use fluid_pnpn, only: fluid_pnpn_t
  use time_step_controller, only: time_step_controller_t
  use field_output, only: field_output_t
  use simcomp_executor, only: neko_simcomps
  use neko_ext, only: reset, reset_adjoint
  use json_file_module, only: json_file
  use json_utils, only: json_get, json_get_or_default, json_extract_item
  use num_types, only: rp, sp, dp
  use mpi_f08, only: MPI_WTIME
  use profiler, only: profiler_start, profiler_stop, &
       profiler_start_region, profiler_end_region
  use simulation_adjoint, only: simulation_adjoint_init, &
       simulation_adjoint_step, simulation_adjoint_finalize
  use simulation, only: simulation_init, simulation_step, simulation_finalize, &
       simulation_restart
  use state_recover, only: state_recover_t, state_recover_factory
  use runtime_stats, only: neko_rt_stats
  use comm, only: is_mpmd
  use utils, only: neko_error
  use comm, only: is_mpmd
  implicit none
  private

  type :: simulation_t

     !> and primal case
     type(case_t), public :: neko_case
     !> and adjoint case
     type(adjoint_case_t), public :: adjoint_case
     !> The fluid
     class(fluid_scheme_incompressible_t), public, pointer :: fluid => null()
     !> The scalar
     type(scalars_t), public, pointer :: scalars => null()
     !> The adjoint fluid
     class(adjoint_fluid_scheme_t), public, pointer :: adjoint_fluid => null()
     !> The adjoint scalar
     type(adjoint_scalars_t), public, pointer :: adjoint_scalars => null()
     !> An output sampler for the forward problem.
     !! This should probably be an output controller at some point instead.
     type(field_output_t), public :: output_forward
     !> An output sampler for the adjoint problem.
     !! This should probably be an output controller at some point instead.
     type(field_output_t), public :: output_adjoint
     !> Base output filename for Neko's own forward field output
     !! (`neko_case%f_out`), captured before any design-iteration tag is
     !! spliced into it, so that tag can be rebuilt fresh on every reset.
     character(len=:), allocatable :: forward_field_base_fname
     !> Base output filename for Neko's own adjoint field output
     !! (`adjoint_case%f_out`), captured before any design-iteration tag is
     !! spliced into it, so that tag can be rebuilt fresh on every reset.
     character(len=:), allocatable :: adjoint_field_base_fname
     !> The current design iteration. Used so that `reset` can keep Neko's
     !! own field output (`neko_case%f_out` / `adjoint_case%f_out`) from
     !! overwriting the previous design iteration's output.
     integer :: current_design_iteration = 0
     !> Whether the simulation is steady or unsteady
     logical :: unsteady = .false.
     !> Whether the unsteady adjoint is the exact discrete transpose of the
     !! time scheme of the forward run. Set before the objectives are
     !! created, which add their adjoint forcing accordingly.
     logical :: exact_adjoint = .false.

     logical :: have_scalar = .false.
     integer :: n_timesteps = 0
     !> The forward time step as initialised from the case file. A variable
     !! timestep changes `neko_case%time%dt` during a run, and `reset` starts
     !! the next run's time-step history from it, so it is restored first.
     real(kind=dp) :: forward_init_dt = 0.0_dp
     !> The adjoint time step as initialised from the case file, restored on
     !! `reset` for the same reason as `forward_init_dt`.
     real(kind=dp) :: adjoint_init_dt = 0.0_dp

     ! ----------------------------------------------------------------------- !
     ! State recovery system

     !> The state recovery system data
     class(state_recover_t), allocatable :: state_recover

   contains
     !> Initialize the simulation
     procedure, pass(this) :: init => simulation_initialize
     !> Free the simulation
     procedure, pass(this) :: free => simulation_free
     !> Run the simulation
     procedure, pass(this) :: run_forward => simulation_run_forward
     !> Run the adjoint simulation
     procedure, pass(this) :: run_backward => simulation_run_backward
     !> Check that the forward density is uniform in space
     procedure, pass(this) :: check_forward_density => &
          simulation_check_forward_density
     !> Reset the simulation
     procedure, pass(this) :: reset => simulation_reset
     !> Initialise a time-step controller from the case's time settings.
     procedure, pass(this) :: init_dt_controller => &
          simulation_init_dt_controller
     !> Set simulation output counters.
     procedure, pass(this) :: set_output_counter => &
          simulation_set_output_counter
     !> Set the current design iteration.
     procedure, pass(this) :: set_design_iteration => &
          simulation_set_design_iteration
     !> Write current state of the simulation to disk
     procedure, pass(this) :: write => simulation_write
     !> Write current state of the forward simulation to disk
     procedure, pass(this) :: write_forward => simulation_write_forward
     !> Write current state of the adjoint simulation to disk
     procedure, pass(this) :: write_adjoint => simulation_write_adjoint

  end type simulation_t
  public :: simulation_t
contains

  !> Initialize the simulation
  subroutine simulation_initialize(this, parameters)
    class(simulation_t), intent(inout), target :: this
    type(json_file), intent(inout) :: parameters
    type(json_file) :: state_recovery_params
    integer :: i, n_scalars
    character(len=:), allocatable :: output_directory, precision_s, file_format
    integer :: precision
    logical :: unsteady, subdivide

    if (is_mpmd()) then
       call neko_error("Neko-TOP optimisation and sensitivity problems " // &
            "do not support MPMD runs")
    end if

    ! initialize the primal Neko objects
    call this%neko_case%init(parameters)
    call neko_user_access%init(this%neko_case)

    call neko_rt_stats%init(parameters)
    call neko_simcomps%init(this%neko_case)

    ! initialize the adjoint
    call this%adjoint_case%init(this%neko_case)

    ! Capture Neko's own field output filenames before any design-iteration
    ! tag ever gets spliced into them (see `reset`/`neko_ext::reset`).
    this%forward_field_base_fname = &
         trim(this%neko_case%f_out%file_%get_base_fname())
    this%adjoint_field_base_fname = &
         trim(this%adjoint_case%f_out%file_%get_base_fname())

    ! Record the initial time steps, which `reset` restores.
    this%forward_init_dt = this%neko_case%time%dt
    this%adjoint_init_dt = this%adjoint_case%time%dt

    ! Start the profiler
    call profiler_start

    select type (fluid => this%neko_case%fluid)
    type is (fluid_pnpn_t)
       this%fluid => fluid
    end select

    select type (adjoint_fluid => this%adjoint_case%fluid_adj)
    type is (adjoint_fluid_pnpn_t)
       this%adjoint_fluid => adjoint_fluid
    end select

    if (allocated(this%neko_case%scalars)) then
       this%scalars => this%neko_case%scalars
    end if

    if (allocated(this%adjoint_case%adjoint_scalars)) then
       this%adjoint_scalars => this%adjoint_case%adjoint_scalars
    end if

    !---------------------------------------------------------
    ! Initialize the output types

    ! Read settings for the output types, with some reasonable defaults
    call json_get_or_default(parameters, 'case.output_directory', &
         output_directory, '')
    call json_get_or_default(parameters, 'case.output_precision', precision_s, &
         'single')
    call json_get_or_default(parameters, 'case.fluid.output_format', &
         file_format, 'fld')
    call json_get_or_default(parameters, 'case.fluid.output_subdivide', &
         subdivide, .false.)

    if (trim(precision_s) .eq. 'double') then
       precision = dp
    else
       precision = sp
    end if

    ! Allocate the output type
    n_scalars = 0
    if (allocated(this%neko_case%scalars)) then
       n_scalars = size(this%neko_case%scalars%scalar_fields)
    end if
    call this%output_forward%init('forward_fields', 4 + n_scalars, &
         precision = precision, &
         path = trim(output_directory), &
         format = trim(file_format))
    call this%output_forward%file_%set_subdivide(subdivide)

    call this%output_forward%fields%assign(1, this%fluid%p)
    call this%output_forward%fields%assign(2, this%fluid%u)
    call this%output_forward%fields%assign(3, this%fluid%v)
    call this%output_forward%fields%assign(4, this%fluid%w)

    ! Assign all scalar fields
    if (allocated(this%neko_case%scalars)) then
       do i = 1, n_scalars
          call this%output_forward%fields%assign(4 + i, &
               this%scalars%scalar_fields(i)%scalar%s)
       end do
    end if

    ! Read settings for the output types, with some reasonable defaults
    call json_get_or_default(parameters, &
         'case.adjoint_fluid.output_format', file_format, 'fld')
    call json_get_or_default(parameters, &
         'case.adjoint_fluid.output_subdivide', subdivide, .false.)

    n_scalars = 0
    if (allocated(this%adjoint_case%adjoint_scalars)) then
       n_scalars = size(this%adjoint_case%adjoint_scalars%adjoint_scalar_fields)
    end if
    call this%output_adjoint%init('adjoint_fields', 4 + n_scalars, &
         precision = precision, &
         path = trim(output_directory), &
         format = trim(file_format))
    call this%output_adjoint%file_%set_subdivide(subdivide)

    call this%output_adjoint%fields%assign(1, this%adjoint_fluid%p_adj)
    call this%output_adjoint%fields%assign(2, this%adjoint_fluid%u_adj)
    call this%output_adjoint%fields%assign(3, this%adjoint_fluid%v_adj)
    call this%output_adjoint%fields%assign(4, this%adjoint_fluid%w_adj)

    ! Assign all scalar fields
    if (allocated(this%adjoint_case%adjoint_scalars)) then
       do i = 1, n_scalars
          call this%output_adjoint%fields%assign(4 + i, &
               this%adjoint_scalars%adjoint_scalar_fields(i)%s_adj)
       end do
    end if

    ! Check if the simulation is steady or unsteady
    call json_get_or_default(parameters, "unsteady", unsteady, .false.)
    this%unsteady = unsteady

    ! State recovery is only needed for unsteady runs.
    if (this%unsteady) then
       call simulation_init_unsteady_time(this)
       call simulation_init_time_transpose(this)

       ! The `steady` component drives a steady problem to convergence and
       ! freezes the fluid there, which an unsteady problem must not do.
       if (has_steady_component(parameters)) then
          call neko_error("The steady simulation component is not " // &
               "supported for unsteady problems")
       end if
       ! The unsteady adjoint couples the adjoint scalar to the scalar from
       ! before each step, see `adjoint_case_set_coupling_scalar`.
       call this%adjoint_case%set_coupling_scalar(.true.)

       call json_get(parameters, 'state_recovery', state_recovery_params)
       call state_recover_factory(this%state_recover, this%neko_case, &
            state_recovery_params)
    end if


  end subroutine simulation_initialize

  !> Whether the case holds a `steady` simulation component.
  !! @param parameters The case parameters.
  !! @return `.true.` if `case.simulation_components` has a `steady` entry.
  function has_steady_component(parameters) result(found_steady)
    type(json_file), intent(inout) :: parameters
    logical :: found_steady
    type(json_file) :: component
    character(len=:), allocatable :: component_type
    integer :: n_components, i

    found_steady = .false.
    if (.not. parameters%valid_path('case.simulation_components')) return

    call parameters%info('case.simulation_components', &
         n_children = n_components)
    do i = 1, n_components
       call json_extract_item(parameters, 'case.simulation_components', i, &
            component)
       call json_get(component, 'type', component_type)
       if (component_type .eq. 'steady') found_steady = .true.
    end do
    call component%destroy()
  end function has_steady_component

  !> Free the simulation
  subroutine simulation_free(this)
    class(simulation_t), intent(inout) :: this

    ! Stop the profiler
    call profiler_stop

    if (allocated(this%state_recover)) then
       call this%state_recover%free()
       deallocate(this%state_recover)
    end if

    ! Free the objects
    call this%neko_case%free()
    call this%adjoint_case%free()
    call this%output_forward%free()
    call this%output_adjoint%free()

    ! Nullify pointers
    nullify(this%fluid)
    nullify(this%scalars)
    nullify(this%adjoint_fluid)
    nullify(this%adjoint_scalars)

    ! Reset flags and counters
    this%unsteady = .false.
    this%exact_adjoint = .false.
    this%have_scalar = .false.
    this%n_timesteps = 0
    this%forward_init_dt = 0.0_dp
    this%adjoint_init_dt = 0.0_dp
    this%current_design_iteration = 0
    if (allocated(this%forward_field_base_fname)) then
       deallocate(this%forward_field_base_fname)
    end if
    if (allocated(this%adjoint_field_base_fname)) then
       deallocate(this%adjoint_field_base_fname)
    end if

    ! Close global objects
    call neko_simcomps%free()

  end subroutine simulation_free

  !> Check the time settings of an unsteady problem.
  !! @details With a variable time step, every run has to end exactly at the
  !! end time, so that the objective is a smooth function of the design, and
  !! needs `timestep` or `max_timestep` for its first step. The Krylov
  !! projection spaces are cleared when the controller flags a change of the
  !! time step, which neither a replay of a recorded grid, nor the recompute
  !! of the state recovery, nor the adjoint, replaying the forward steps,
  !! does, so they are not supported with a variable time step, in the
  !! forward or in the adjoint. Nor is an MPMD run: there the controller
  !! takes an `MPI_Allreduce` over the coupled simulations in `init`,
  !! `set_dt` and `land`, and the prediction of the first step, a replay
  !! and the adjoint, keeping the step they are given, call these where the
  !! coupled simulations do not, or skip them where they do. The unmatched
  !! collectives would deadlock the coupled simulations.
  !! @param this The simulation object.
  subroutine simulation_init_unsteady_time(this)
    class(simulation_t), intent(inout) :: this
    type(time_step_controller_t) :: dt_controller
    logical :: projection
    integer :: i

    call this%init_dt_controller(dt_controller)
    if (.not. dt_controller%is_variable_dt) return

    if (.not. dt_controller%exact_output_time) then
       call neko_error("case.time.variable_timestep needs " // &
            "case.time.exact_output_time in an unsteady problem, so that " // &
            "every run ends exactly at the end time")
    end if
    if (dt_controller%init_dt .ge. huge(0.0_dp) .and. &
         dt_controller%max_dt .ge. huge(0.0_dp)) then
       call neko_error("case.time.variable_timestep needs " // &
            "case.time.timestep or case.time.max_timestep in an unsteady " // &
            "problem, for the first time step of its runs")
    end if

    projection = .false.
    select type (fluid => this%neko_case%fluid)
    class is (fluid_scheme_incompressible_t)
       projection = fluid%vel_projection_dim .gt. 0 .or. &
            fluid%pr_projection_dim .gt. 0
    end select
    if (allocated(this%neko_case%scalars)) then
       do i = 1, size(this%neko_case%scalars%scalar_fields)
          projection = projection .or. &
               this%neko_case%scalars%scalar_fields(i)%scalar%projection_dim &
               .gt. 0
       end do
    end if
    ! The adjoint has projection spaces of its own, sized by the adjoint
    ! keys or by the primal ones, and replays the forward steps with the
    ! default controller, so it never clears them either.
    select type (fluid_adj => this%adjoint_case%fluid_adj)
    class is (adjoint_fluid_scheme_incompressible_t)
       projection = projection .or. fluid_adj%vel_projection_dim .gt. 0 &
            .or. fluid_adj%pr_projection_dim .gt. 0
    end select
    if (allocated(this%adjoint_case%adjoint_scalars)) then
       do i = 1, &
            size(this%adjoint_case%adjoint_scalars%adjoint_scalar_fields)
          projection = projection .or. this%adjoint_case%adjoint_scalars% &
               adjoint_scalar_fields(i)%projection_dim .gt. 0
       end do
    end if
    if (projection) then
       call neko_error("case.time.variable_timestep does not support " // &
            "projection_space_size, of the fluid, the scalars or their " // &
            "adjoints, in an unsteady problem")
    end if

    if (is_mpmd()) then
       call neko_error("case.time.variable_timestep in an unsteady " // &
            "problem is not supported in an MPMD run")
    end if

  end subroutine simulation_init_unsteady_time

  !> Select the time transpose of the unsteady adjoint,
  !! `case.adjoint_fluid.time_transpose`.
  !! @details With `"exact"`, the default, the adjoint fluid is the exact
  !! discrete transpose of the variable-step BDF/EXT scheme of the forward
  !! run, built from the coefficients the state recovery records. With
  !! `"reverse"` the adjoint replays the forward steps in reverse with the
  !! coefficients of its own time-step history, which is exact at a fixed
  !! time step only, so it is rejected with a variable time step: there its
  !! error in the gradient does not converge as the time step is refined.
  !! The key covers the adjoint scalars as well, which the adjoint couples to
  !! the fluid. The exact transpose does not support a frozen adjoint fluid,
  !! which the reset of every run sets from `case.adjoint_fluid.freeze_flow`.
  !! @param this The simulation object.
  subroutine simulation_init_time_transpose(this)
    class(simulation_t), intent(inout) :: this
    character(len=:), allocatable :: time_transpose
    logical :: freeze, variable_dt

    call json_get_or_default(this%neko_case%params, &
         'case.adjoint_fluid.time_transpose', time_transpose, 'exact')

    select case (trim(time_transpose))
    case ('exact')
       this%exact_adjoint = .true.
    case ('reverse')
       this%exact_adjoint = .false.
       call json_get_or_default(this%neko_case%params, &
            'case.time.variable_timestep', variable_dt, .false.)
       if (variable_dt) then
          call neko_error("case.adjoint_fluid.time_transpose ""reverse"" " // &
               "requires a fixed time step (case.time.variable_timestep " // &
               "false); use ""exact"" with a variable time step")
       end if
    case default
       call neko_error("case.adjoint_fluid.time_transpose must be " // &
            "'exact' or 'reverse', not '" // trim(time_transpose) // "'")
    end select

    if (this%exact_adjoint) then
       call json_get_or_default(this%neko_case%params, &
            'case.adjoint_fluid.freeze_flow', freeze, .false.)
       if (freeze) then
          call neko_error("The exact time transpose of the unsteady " // &
               "adjoint does not support a frozen adjoint fluid, " // &
               "case.adjoint_fluid.freeze_flow")
       end if
       call this%adjoint_case%init_exact_transpose()
    end if

  end subroutine simulation_init_time_transpose

  !> Initialise a time-step controller from the time settings of the case,
  !! `case.time`.
  !! @param this The simulation object.
  !! @param dt_controller The time-step controller to initialise.
  subroutine simulation_init_dt_controller(this, dt_controller)
    class(simulation_t), intent(inout) :: this
    type(time_step_controller_t), intent(inout) :: dt_controller
    type(json_file) :: dt_params

    call json_get(this%neko_case%params, 'case.time', dt_params)
    call dt_controller%init(dt_params)
    call dt_params%destroy()

  end subroutine simulation_init_dt_controller

  !> Run the simulation
  subroutine simulation_run_forward(this)
    class(simulation_t), intent(inout) :: this
    type(time_step_controller_t) :: dt_controller
    real(kind=dp) :: loop_start

    call this%init_dt_controller(dt_controller)

    call this%neko_case%time%reset()
    call simulation_init(this%neko_case, dt_controller)
    call this%check_forward_density()

    call profiler_start_region("Forward simulation")
    loop_start = MPI_WTIME()
    this%n_timesteps = 0
    do while (.not. this%neko_case%time%is_done())
       this%n_timesteps = this%n_timesteps + 1

       call simulation_step(this%neko_case, dt_controller, loop_start)
       call this%check_forward_density()

       if (this%unsteady) then
          call this%state_recover%save()
       end if
    end do
    call profiler_end_region("Forward simulation")

    call simulation_finalize(this%neko_case)

  end subroutine simulation_run_forward

  !> Stop with an error if the density of the forward fluid varies in space,
  !! which the adjoint does not support (see `adjoint_density`).
  !! @details The forward density is the registry field of the fluid, which
  !! a user material properties routine and every user hook can write. It is
  !! therefore checked after the forward run is initialised and after every
  !! forward step, whatever set it, at the cost of two global reductions.
  !! @param this The simulation object.
  subroutine simulation_check_forward_density(this)
    class(simulation_t), intent(in) :: this

    call adjoint_density_check(this%neko_case%fluid%rho, "fluid")

  end subroutine simulation_check_forward_density

  !> Run the simulation
  subroutine simulation_run_backward(this)
    class(simulation_t), intent(inout) :: this
    type(time_step_controller_t) :: dt_controller
    real(kind=dp) :: loop_start
    real(kind=dp) :: cfl
    integer :: i

    call this%init_dt_controller(dt_controller)

    call simulation_adjoint_init(this%adjoint_case, dt_controller)

    call profiler_start_region("Adjoint simulation")
    cfl = this%adjoint_case%fluid_adj%compute_cfl(this%adjoint_case%time%dt)
    loop_start = MPI_WTIME()
    do i = this%n_timesteps, 1, -1
       if (this%unsteady) then
          call this%state_recover%restore(i)
       end if

       call simulation_adjoint_step(this%adjoint_case, dt_controller, cfl, &
            loop_start)
    end do
    call profiler_end_region("Adjoint simulation")

    call simulation_adjoint_finalize(this%adjoint_case)

  end subroutine simulation_run_backward

  !> Reset the simulation
  subroutine simulation_reset(this)
    class(simulation_t), intent(inout) :: this

    ! Start every run from the same time-step history. Otherwise a variable
    ! timestep carries the previous run's last dt into this run's first steps.
    this%neko_case%time%dt = this%forward_init_dt
    this%adjoint_case%time%dt = this%adjoint_init_dt
    call reset(this%neko_case, this%current_design_iteration, &
         this%forward_field_base_fname)
    call reset_adjoint(this%adjoint_case, this%neko_case, &
         this%current_design_iteration, this%adjoint_field_base_fname)
    if (this%unsteady) then
       call this%state_recover%reset()
    end if

  end subroutine simulation_reset

  !> Set the current design iteration, so that the next `reset` tags Neko's
  !! own field output (forward and adjoint) with it instead of overwriting
  !! the previous design iteration's output.
  !! @param this The simulation object.
  !! @param iteration The current design iteration.
  subroutine simulation_set_design_iteration(this, iteration)
    class(simulation_t), intent(inout) :: this
    integer, intent(in) :: iteration

    this%current_design_iteration = iteration

  end subroutine simulation_set_design_iteration

  subroutine simulation_set_output_counter(this, idx)
    class(simulation_t), intent(inout) :: this
    integer, intent(in) :: idx

    call this%output_forward%set_counter(idx)
    call this%output_adjoint%set_counter(idx)

  end subroutine simulation_set_output_counter

  !> Write current state of the simulation to disk
  subroutine simulation_write(this, idx)
    class(simulation_t), intent(inout) :: this
    integer, intent(in) :: idx

    call this%output_forward%sample(real(idx, kind=dp))
    call this%output_adjoint%sample(real(idx, kind=dp))

  end subroutine simulation_write

  !> Write current state of the forward simulation to disk
  subroutine simulation_write_forward(this, idx)
    class(simulation_t), intent(inout) :: this
    integer, intent(in) :: idx

    call this%output_forward%sample(real(idx, kind=dp))

  end subroutine simulation_write_forward

  !> Write current state of the adjoint simulation to disk
  subroutine simulation_write_adjoint(this, idx)
    class(simulation_t), intent(inout) :: this
    integer, intent(in) :: idx

    call this%output_adjoint%sample(real(idx, kind=dp))

  end subroutine simulation_write_adjoint

end module simulation_m
