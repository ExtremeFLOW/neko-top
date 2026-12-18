!> @file optimizer.f90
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

!> Defines the abstract type `optimizer`.
!! @details
!! The optimizer type is defined to provide a generic interface to underlying
!! optimization methods. Specific optimizers should extend this type and
!! implement the deferred methods.
module optimizer
  use json_module, only: json_file
  use simulation_m, only: simulation_t
  use problem, only: problem_t
  use design, only: design_t
  use num_types, only: rp, dp
  use nekotop_logger, only: nekotop_log, LOG_SIZE
  use profiler, only: profiler_start_region, profiler_end_region
  use mpi_f08, only: MPI_Wtime, MPI_Allreduce, MPI_MAX, MPI_Bcast, &
       MPI_LOGICAL, MPI_Barrier, MPI_INTEGER
  use utils, only: neko_error, filename_path, filename_suffix, read_duration, &
       mkdir, filename_suffix_pos
  use csv_file, only: csv_file_t
  use vector, only: vector_t
  use json_utils, only: json_get_or_default
  use comm, only: pe_rank, MPI_REAL_PRECISION, NEKO_COMM
  use continuation_scheduler, only: nekotop_continuation
  use math, only: Neko_EPS
  use, intrinsic :: iso_fortran_env, only : error_unit, output_unit
  use, intrinsic :: iso_c_binding, only : c_char, c_int, c_null_char

  implicit none
  private

  !> Abstract optimizer class.
  type, abstract, public :: optimizer_t

     !> The type of the optimizer
     character(len=64), private :: optimizer_type = ''
     !> The maximum number of iterations
     integer, private :: max_iterations = 0
     !> The current iteration number
     integer, private :: current_iteration = 0
     !> The smallest change in design variables.
     real(kind=rp), private :: stop_design_change = NEKO_EPS
     !> The maximum observed design change.
     real(kind=rp), public :: max_design_change = 0.0_rp
     !> The norm of the design change, `design%norm`, logged as
     !! `norm_design_change`.
     real(kind=rp), public :: norm_design_change = 0.0_rp

     ! ----------------------------------------------------------------------- !
     ! Restart related members

     ! Internal initialization flag to ensure correct ordering.
     logical, private :: initialized = .false.

     !> Checkpoint file to be restarted from.
     character(len=:), allocatable, private :: restart_file

     ! Checkpoint related information, defaulted by
     ! optimizer_default_file_settings
     character(len=:), allocatable, private :: checkpoint_path
     character(len=:), allocatable, private :: checkpoint_base
     character(len=:), allocatable, private :: checkpoint_format
     integer, private :: checkpoint_interval = -1
     logical, private :: checkpoint_overwrite = .false.

     ! Variables for the runtime-based stopping criteria
     real(kind=rp), private :: max_runtime = -1.0_rp
     real(kind=dp), private :: start_time = 0.0_dp
     real(kind=rp), private :: average_time = 0.0_rp
     integer, private :: step_count = 0

     ! Logging state
     logical, private :: log_initialized = .false.
     logical, private :: log_include_constraints = .true.
     integer, private :: log_extra_size = 0
     type(csv_file_t), private :: log_file
     type(vector_t), private :: log_data
     !> Whether the header of the log that a restart appends to is checked
     logical, private :: log_checked = .false.

   contains

     !  ---------------------------------------------------------------------- !
     ! Deferred procedures for specific optimizers

     !> Initialize the optimizer, associate it with a specific problem
     procedure(optimizer_init_from_json), pass(this), public, deferred :: &
          init_from_json
     !> Free resources.
     procedure(optimizer_free), pass(this), public, deferred :: free

     !> Prepare the optimizer before starting the optimization loop
     procedure(optimizer_initialize), pass(this), public, deferred :: initialize
     !> Perform a single optimization step
     procedure(optimizer_step), pass(this), public, deferred :: step
     !> Validate the solution
     procedure(optimizer_validate), pass(this), public, deferred :: validate

     !> Write the progress of the optimizer to the log file
     procedure(optimizer_write), pass(this), public, deferred :: write
     !> Save optimizer-specific components to checkpoint
     procedure(optimizer_save_checkpoint_components), pass(this), deferred :: &
          save_checkpoint_components
     !> Load optimizer-specific components from checkpoint
     procedure(optimizer_load_checkpoint_components), pass(this), deferred :: &
          load_checkpoint_components

     !> Save a checkpoint of the optimizer state
     procedure, pass(this) :: save_checkpoint => optimizer_save_checkpoint
     !> Restore the optimizer state from a checkpoint
     procedure, pass(this) :: load_checkpoint => optimizer_load_checkpoint

     ! ----------------------------------------------------------------------- !
     ! Public procedures

     !> Run the optimization loop
     procedure, pass(this), public :: run => optimizer_run

     ! ----------------------------------------------------------------------- !
     ! Private procedures

     !> The base initializer
     procedure, pass(this) :: init_base => optimizer_init_base
     !> Free base resources.
     procedure, pass(this) :: free_base => optimizer_free_base
     !> Read settings from JSON parameters file
     procedure, pass(this) :: read_base_settings => optimizer_read_base_settings
     !> Return the current iteration number.
     procedure, pass(this) :: get_iteration => optimizer_get_iteration
     !> Print status message
     procedure, pass(this) :: print_status => optimizer_print_status
     !> Estimate if we are out of time
     procedure, pass(this) :: out_of_time => optimizer_out_of_time
     !> Initialize optimization log
     procedure, pass(this) :: init_log => optimizer_init_log
     !> Write optimization log entry
     procedure, pass(this) :: write_log => optimizer_write_log
  end type optimizer_t

  ! -------------------------------------------------------------------------- !
  ! Interface for the optimizer module.

  abstract interface
     !> Interface for optimizer initialization
     subroutine optimizer_init_from_json(this, parameters, problem, design, &
          simulation)
       import optimizer_t, json_file, simulation_t, problem_t, design_t, rp
       class(optimizer_t), intent(inout) :: this
       type(json_file), intent(inout) :: parameters
       class(problem_t), intent(inout) :: problem
       class(design_t), intent(in) :: design
       type(simulation_t), optional, intent(in) :: simulation
     end subroutine optimizer_init_from_json

     !> Interface for running an optimization initialization
     !! This subroutine initializes the optimizer before starting the
     !! optimization loop. It writes the simulation output of the starting
     !! design only on a fresh start (`get_iteration() == 0`); on a restart,
     !! that output was written by the run that produced the checkpoint.
     subroutine optimizer_initialize(this, problem, design, simulation)
       import optimizer_t, simulation_t, problem_t, design_t
       class(optimizer_t), intent(inout) :: this
       class(problem_t), intent(inout) :: problem
       class(design_t), intent(inout) :: design
       type(simulation_t), optional, intent(inout) :: simulation
     end subroutine optimizer_initialize

     !> Interface for freeing resources
     subroutine optimizer_free(this)
       import optimizer_t
       class(optimizer_t), intent(inout) :: this
     end subroutine optimizer_free

     !> Interface for running an optimization step
     logical function optimizer_step(this, iter, problem, design, simulation)
       import optimizer_t, simulation_t, problem_t, design_t
       class(optimizer_t), intent(inout) :: this
       integer, intent(in) :: iter
       class(problem_t), intent(inout) :: problem
       class(design_t), intent(inout) :: design
       type(simulation_t), optional, intent(inout) :: simulation
     end function optimizer_step

     !> Interface for validating the solution
     subroutine optimizer_validate(this, problem, design)
       import optimizer_t, problem_t, design_t
       class(optimizer_t), intent(inout) :: this
       class(problem_t), intent(in) :: problem
       class(design_t), intent(in) :: design
     end subroutine optimizer_validate

     !> Interface for writing the optimizer progress
     subroutine optimizer_write(this, iter, problem)
       import optimizer_t, simulation_t, problem_t, design_t
       class(optimizer_t), intent(inout) :: this
       integer, intent(in) :: iter
       class(problem_t), intent(inout) :: problem
     end subroutine optimizer_write

     !> Interface for saving optimizer-specific components to checkpoint
     !! @param this The optimizer object.
     !! @param filename The temporary file to write the components into. It
     !! is new for every save and already holds the base optimizer state;
     !! write into this file only, and derive no other file names from it.
     !! Once every writer is done, the whole file replaces any existing
     !! checkpoint of the final name.
     !! @param overwrite Whether to overwrite existing components.
     subroutine optimizer_save_checkpoint_components(this, filename, overwrite)
       import optimizer_t
       class(optimizer_t), intent(inout) :: this
       character(len=*), intent(in) :: filename
       logical, intent(in), optional :: overwrite
     end subroutine optimizer_save_checkpoint_components

     !> Interface for loading optimizer-specific components from checkpoint
     subroutine optimizer_load_checkpoint_components(this, filename)
       import optimizer_t
       class(optimizer_t), intent(inout) :: this
       character(len=*), intent(in) :: filename
     end subroutine optimizer_load_checkpoint_components

  end interface

  ! -------------------------------------------------------------------------- !
  ! Interfaces for the factory functions

  !> Factory function for the optimizer
  !! Allocates and initialises an optimizer from the case file. The type is
  !! given by `optimization.solver.type`, either built-in or registered with
  !! `register_optimizer`.
  !! @param object The optimizer object to be created.
  !! @param parameters The JSON file containing the optimizer parameters.
  !! @param problem The problem object.
  !! @param design The design object.
  !! @param simulation The simulation object. [optional]
  interface optimizer_factory
     module subroutine optimizer_factory(object, parameters, problem, design, &
          simulation)
       class(optimizer_t), allocatable, intent(inout) :: object
       type(json_file), intent(inout) :: parameters
       class(problem_t), intent(inout) :: problem
       class(design_t), intent(in) :: design
       type(simulation_t), optional, intent(in) :: simulation
     end subroutine optimizer_factory
  end interface optimizer_factory

  !> Allocator
  !! Allocates an optimizer of the type with the given name, looking first
  !! among the built-in types and then among the registered ones.
  !! @param object The optimizer to be allocated.
  !! @param type_name The name of the type to allocate.
  interface optimizer_allocator
     module subroutine optimizer_allocator(object, type_name)
       class(optimizer_t), allocatable, intent(inout) :: object
       character(len=*), intent(in) :: type_name
     end subroutine optimizer_allocator
  end interface optimizer_allocator

  ! -------------------------------------------------------------------------- !
  ! Machinery for injecting user-defined types

  !> Interface for an optimizer allocator.
  !! Implemented in user code, it should allocate `object` to the custom
  !! optimizer type.
  !! @param object The optimizer to be allocated.
  abstract interface
     subroutine optimizer_allocate(object)
       import optimizer_t
       class(optimizer_t), allocatable, intent(inout) :: object
     end subroutine optimizer_allocate
  end interface

  !> Register a custom optimizer type.
  !! Called in user code, before the optimizer is created, to make a custom
  !! optimizer available to the case file under a type name.
  !! @param type_name The name of the type, as given in the case file.
  !! @param allocator The allocator for the custom type.
  interface register_optimizer
     module subroutine register_optimizer(type_name, allocator)
       character(len=*), intent(in) :: type_name
       procedure(optimizer_allocate), pointer, intent(in) :: allocator
     end subroutine register_optimizer
  end interface register_optimizer

  ! -------------------------------------------------------------------------- !
  ! IO routines for HDF5 checkpoints

  interface
     !> Interface for writing a checkpoint
     module subroutine optimizer_save_checkpoint_hdf5(object, filename, &
          overwrite)
       class(optimizer_t), intent(inout) :: object
       character(len=*), intent(in) :: filename
       logical, intent(in), optional :: overwrite
     end subroutine optimizer_save_checkpoint_hdf5

     !> Interface for reading a checkpoint
     module subroutine optimizer_load_checkpoint_hdf5(object, filename)
       class(optimizer_t), intent(inout) :: object
       character(len=*), intent(in) :: filename
     end subroutine optimizer_load_checkpoint_hdf5
  end interface

  ! -------------------------------------------------------------------------- !
  ! C library routines

  interface
     !> ISO C `rename`, which on POSIX replaces `newpath` atomically.
     !! @param oldpath The null-terminated name of the file to rename.
     !! @param newpath The null-terminated new name.
     !! @return Zero on success.
     function c_rename(oldpath, newpath) bind(C, name = "rename") &
          result(ierr)
       import c_char, c_int
       character(kind=c_char), intent(in) :: oldpath(*)
       character(kind=c_char), intent(in) :: newpath(*)
       integer(c_int) :: ierr
     end function c_rename
  end interface

  public :: optimizer_factory
  public :: optimizer_allocator, register_optimizer, optimizer_allocate
  public :: checkpoint_partial_filename

contains

  ! -------------------------------------------------------------------------- !
  ! Base initializer and free routines

  !> Base initializer for the optimizer
  !! @param this The optimizer object.
  !! @param optimizer_type The type of the optimizer.
  !! @param max_iterations The maximum number of iterations.
  !! @param max_runtime The maximum runtime in seconds.
  !! @param stop_design_change The stopping criteria for design change.
  !! @param restart_file The checkpoint file to restart from.
  !! @param checkpoint_path The path for saving checkpoint files.
  !! @param checkpoint_base The base name for checkpoint files.
  !! @param checkpoint_format The file format for checkpoint files.
  !! @param checkpoint_interval The interval for saving checkpoints in
  !!        iterations.
  !! @param checkpoint_overwrite Whether to overwrite existing checkpoint files.
  subroutine optimizer_init_base(this, optimizer_type, max_iterations, &
       max_runtime, stop_design_change, restart_file, checkpoint_path, &
       checkpoint_base, checkpoint_format, checkpoint_interval, &
       checkpoint_overwrite)
    class(optimizer_t), intent(inout) :: this
    character(len=*), intent(in) :: optimizer_type
    integer, intent(in) :: max_iterations
    real(kind=rp), intent(in), optional :: max_runtime
    real(kind=rp), intent(in), optional :: stop_design_change
    character(len=*), intent(in), optional :: restart_file
    character(len=*), intent(in), optional :: checkpoint_path
    character(len=*), intent(in), optional :: checkpoint_base
    character(len=*), intent(in), optional :: checkpoint_format
    integer, intent(in), optional :: checkpoint_interval
    logical, intent(in), optional :: checkpoint_overwrite
    character(len=LOG_SIZE) :: msg
    character(len=:), allocatable :: file_name
    integer :: i
    logical :: exists

    ! Initialize internals
    this%start_time = MPI_Wtime()

    ! Mandatory settings
    this%optimizer_type = optimizer_type
    this%max_iterations = max_iterations

    ! Optional settings
    call optimizer_default_file_settings(this)
    if (present(max_runtime)) this%max_runtime = max_runtime
    if (present(stop_design_change)) then
       this%stop_design_change = stop_design_change
    end if
    if (present(restart_file)) this%restart_file = restart_file
    if (present(checkpoint_path)) this%checkpoint_path = checkpoint_path
    if (present(checkpoint_base)) this%checkpoint_base = checkpoint_base
    if (present(checkpoint_format)) this%checkpoint_format = checkpoint_format
    if (present(checkpoint_interval)) then
       this%checkpoint_interval = checkpoint_interval
    end if
    if (present(checkpoint_overwrite)) then
       this%checkpoint_overwrite = checkpoint_overwrite
    end if

    if (this%max_runtime .gt. 0.0_rp) then
       write(msg, '(A,F0.0,A)') 'Optimizer will stop after: ', &
            this%max_runtime, ' seconds.'
       call nekotop_log%message(msg)
    end if

    ! If no restart file have been specified, look for the latest checkpoint
    ! file in the path. This helps us recover from a crash and automatic
    ! restart. The checkpoint written on running out of time is named like
    ! the interval checkpoints, so it is found here as well.
    if (len_trim(this%restart_file) .eq. 0) then
       i = -1
       if (pe_rank .eq. 0) then
          ! Set before the loop, which runs zero times for max_iterations < 1
          exists = .false.
          do i = this%max_iterations, 1, -1
             file_name = checkpoint_filename(this, iteration = i)
             inquire(file = file_name, exist = exists)
             if (exists) exit
          end do
          if (.not. exists) i = -1
       end if

       call MPI_Bcast(i, 1, MPI_INTEGER, 0, NEKO_COMM)
       if (i .gt. 0) then
          this%restart_file = checkpoint_filename(this, iteration = i)
       end if
    end if

    this%initialized = .true.
  end subroutine optimizer_init_base

  !> Base free routine for the optimizer
  !! @param this The optimizer object.
  subroutine optimizer_free_base(this)
    class(optimizer_t), intent(inout) :: this

    this%optimizer_type = ''
    this%max_iterations = 0
    this%max_runtime = -1.0_rp
    this%stop_design_change = -1.0_rp
    this%max_design_change = 0.0_rp
    if (allocated(this%restart_file)) deallocate(this%restart_file)
    if (allocated(this%checkpoint_path)) deallocate(this%checkpoint_path)
    if (allocated(this%checkpoint_base)) deallocate(this%checkpoint_base)
    if (allocated(this%checkpoint_format)) deallocate(this%checkpoint_format)
    call optimizer_default_file_settings(this)
    this%checkpoint_interval = -1
    this%checkpoint_overwrite = .false.

    this%start_time = 0.0_dp
    this%average_time = 0.0_dp
    this%step_count = 0
    this%current_iteration = 0
    this%norm_design_change = 0.0_rp
    call this%log_data%free()
    this%log_initialized = .false.
    this%log_checked = .false.
    this%log_extra_size = 0
    this%log_include_constraints = .true.

    ! Most files have no "free" method, must be done manually here
    this%log_file%header = ''
    this%log_file%header_is_written = .false.
    call this%log_file%set_overwrite(.false.)

    this%initialized = .false.

  end subroutine optimizer_free_base

  !> Read settings from JSON parameters file.
  !! @param this The optimizer object.
  !! @param solver_params The JSON file containing the optimizer parameters.
  subroutine optimizer_read_base_settings(this, solver_params)
    class(optimizer_t), intent(inout) :: this
    type(json_file), intent(inout) :: solver_params
    integer :: read_int
    logical :: read_logical
    character(len=:), allocatable :: read_str

    if (this%initialized) then
       call neko_error('optimizer: Base settings already initialized.')
    end if

    ! The current settings are the defaults of the reads below
    call optimizer_default_file_settings(this)

    call json_get_or_default(solver_params, 'max_runtime', read_str, "")
    call read_duration(read_str, this%max_runtime)
    call json_get_or_default(solver_params, 'stop_design_change', &
         this%stop_design_change, NEKO_EPS)

    call json_get_or_default(solver_params, 'restart_file', read_str, &
         this%restart_file)
    this%restart_file = read_str

    call json_get_or_default(solver_params, 'checkpoint.path', read_str, &
         this%checkpoint_path)
    this%checkpoint_path = read_str
    call json_get_or_default(solver_params, 'checkpoint.base', read_str, &
         this%checkpoint_base)
    this%checkpoint_base = read_str
    call json_get_or_default(solver_params, 'checkpoint.format', read_str, &
         this%checkpoint_format)
    this%checkpoint_format = read_str
    call json_get_or_default(solver_params, 'checkpoint.interval', read_int, &
         this%checkpoint_interval)
    this%checkpoint_interval = read_int
    call json_get_or_default(solver_params, 'checkpoint.overwrite', &
         read_logical, this%checkpoint_overwrite)
    this%checkpoint_overwrite = read_logical

  end subroutine optimizer_read_base_settings

  !> Give the restart file and the checkpoint settings their defaults, where
  !! they are not set yet. They have deferred length, since a checkpoint
  !! name can be longer than any fixed buffer.
  !! @param this The optimizer object.
  subroutine optimizer_default_file_settings(this)
    class(optimizer_t), intent(inout) :: this

    if (.not. allocated(this%restart_file)) this%restart_file = ''
    if (.not. allocated(this%checkpoint_path)) then
       this%checkpoint_path = './checkpoints/'
    end if
    if (.not. allocated(this%checkpoint_base)) then
       this%checkpoint_base = 'optimizer_checkpoint'
    end if
    if (.not. allocated(this%checkpoint_format)) then
       this%checkpoint_format = 'hdf5'
    end if
  end subroutine optimizer_default_file_settings

  ! -------------------------------------------------------------------------- !
  ! Optimization loop routine

  !> Define the optimization loop
  !! This subroutine runs the optimization loop until convergence
  !! or the maximum number of iterations is reached.
  !!
  !! The optimization loop can be terminated based on a maximum runtime. In this
  !! case, a cumulative average is used to determine if the next iteration would
  !! exceed the maximum runtime. A checkpoint of the last iteration is then
  !! saved under the same name as an interval checkpoint, unless the interval
  !! checkpoint of that iteration was just saved.
  !!
  !! When restarting from a checkpoint, the continuation parameters are set to
  !! their values at the checkpointed iteration before the problem is
  !! re-evaluated. The log entry and the field output of the checkpointed
  !! iteration are not written again, as the run that produced the checkpoint
  !! already wrote them; the first output after a restart is that of the
  !! following iteration.
  !!
  !! @param this The optimizer object.
  !! @param problem The problem object.
  !! @param design The design object.
  !! @param simulation The simulation object.
  subroutine optimizer_run(this, problem, design, simulation)
    class(optimizer_t), intent(inout) :: this
    class(problem_t), intent(inout) :: problem
    class(design_t), intent(inout) :: design
    type(simulation_t), optional, intent(inout) :: simulation
    real(kind=rp) :: iteration_time
    real(kind=dp) :: iteration_start
    character(len=LOG_SIZE) :: msg
    character(len=10) :: clock
    logical :: converged, checkpoint_saved
    integer :: stop_flag

    ! Initialize variables
    stop_flag = -1
    converged = .false.

    if (len_trim(this%restart_file) .gt. 0) then
       call this%load_checkpoint(design, this%restart_file)
    end if

    ! On a restart, the output of the checkpointed iteration was already
    ! written by the earlier run and is not written again. Set the output
    ! counters to the checkpointed iteration, so that the next sample, of
    ! iteration current_iteration + 1, is appended as the step after it.
    if (this%current_iteration .ne. 0) then
       call design%set_output_counter(this%current_iteration)
       if (present(simulation)) then
          call simulation%set_output_counter(this%current_iteration)
       end if
    end if

    ! On a restart, restore the continuation parameters of the checkpointed
    ! iteration, so that the problem is re-evaluated with the same values as
    ! in the original run. A fresh start has nothing to restore, and update(0)
    ! would index the parameter values at 0.
    if (this%current_iteration .gt. 0) then
       call nekotop_continuation%update(this%current_iteration)
    end if

    ! Prepare the problem state before starting the optimization
    if (present(simulation)) then
       call simulation%set_design_iteration(this%current_iteration)
    end if
    call this%initialize(problem, design, simulation)

    ! Log and save the initial state of the problem. On a restart, both were
    ! written by the run that produced the checkpoint.
    if (this%current_iteration .eq. 0) then
       call this%write(this%current_iteration, problem)
       call design%write(this%current_iteration)
    end if

    call nekotop_log%section('Optimization Loop')

    do while (this%current_iteration .lt. this%max_iterations)
       this%current_iteration = this%current_iteration + 1
       write(msg, '(A,I0,A,I0)') 'Iteration ', this%current_iteration, &
            ' of ', this%max_iterations
       call nekotop_log%section(msg)

       ! A section header is only written with the first message in it. Log
       ! the start time and flush, so that the iteration shows in the log
       ! while it runs.
       call date_and_time(time = clock)
       write(msg, '(A,A,A,A,A,A)') 'Start time: ', clock(1:2), ':', &
            clock(3:4), ':', clock(5:6)
       call nekotop_log%message(msg)
       call nekotop_log%flush()

       call profiler_start_region('Optimizer iteration')
       iteration_start = MPI_Wtime()

       ! Update the parameters in continuation scheduler
       call nekotop_continuation%update(this%current_iteration)

       if (present(simulation)) then
          call simulation%set_design_iteration(this%current_iteration)
       end if
       converged = this%step(this%current_iteration, problem, design, &
            simulation)

       iteration_time = real(MPI_Wtime() - iteration_start, kind=rp)
       call profiler_end_region('Optimizer iteration')

       ! Log the progress and outputs
       call this%write(this%current_iteration, problem)
       call design%write(this%current_iteration)

       ! Save checkpoint if enabled
       ! The conditions are nested, since mod with an interval of 0 traps.
       checkpoint_saved = .false.
       if (this%checkpoint_interval .gt. 0) then
          if (mod(this%current_iteration, this%checkpoint_interval) .eq. 0) then
             call this%save_checkpoint(design)
             checkpoint_saved = .true.
          end if
       end if

       ! --------------------------------------------------------------------- !
       ! Check stopping criteria

       if (converged) then
          stop_flag = 0
       else if (this%current_iteration .ge. this%max_iterations) then
          stop_flag = 1
       else if (this%max_design_change .lt. this%stop_design_change) then
          stop_flag = 2
       else if (this%out_of_time(iteration_time)) then
          ! The checkpoint is named like an interval checkpoint, so that a
          ! restart finds it as the latest one. An interval checkpoint of
          ! this iteration already holds the same state.
          if (.not. checkpoint_saved) call this%save_checkpoint(design)
          stop_flag = 3
       end if

       call nekotop_log%end_section()
       if (stop_flag .ne. -1) exit
    end do
    call nekotop_log%end_section()

    ! A loop that ran no iteration, as with max_iterations = 0 or a restart
    ! at the iteration limit, stopped at max_iterations.
    if (stop_flag .eq. -1) stop_flag = 1

    ! Check that the final design is valid
    call this%validate(problem, design)
    call this%print_status(stop_flag, this%current_iteration)

  end subroutine optimizer_run

  ! ========================================================================== !
  ! Helper routines

  !> Get the current iteration number.
  !! @param this The optimizer object.
  !! @return The current iteration number.
  pure function optimizer_get_iteration(this) result(iteration)
    class(optimizer_t), intent(in) :: this
    integer :: iteration

    iteration = this%current_iteration
  end function optimizer_get_iteration

  !> Print status message
  !! Supported flags:
  !! 0: Converged successfully                       (SUCCESS)
  !! 1: Did not converge in max iterations           (WARNING)
  !! 2: Stopped due to design change below threshold (SUCCESS)
  !! 3: Stopped after reaching max runtime           (ERROR)
  !! *: Unknown reason                               (FATAL_ERROR)
  !!
  !! @param this The optimizer object.
  !! @param stop_flag The stopping flag.
  !! @param iteration The number of iterations performed.
  subroutine optimizer_print_status(this, stop_flag, iteration)
    class(optimizer_t), intent(in) :: this
    integer, intent(in) :: stop_flag
    integer, intent(in) :: iteration
    character(len=LOG_SIZE) :: msg

    select case (stop_flag)
    case (0)
       write(msg, '(A,I0,A)') 'Optimizer converged successfully after ', &
            iteration, ' iterations.'
       call nekotop_log%message(msg)
    case (1)
       write(msg, '(A,I0,A)') 'Optimizer did not converge in ', &
            this%max_iterations, ' iterations.'
       call nekotop_log%warning(msg)
    case (2)
       write(msg, '(A,A,ES12.4,A)') 'Optimizer stopped, design change ', &
            'below threshold of: ', this%stop_design_change, '.'
       call nekotop_log%warning(msg)
    case (3)
       if (pe_rank .eq. 0) then
          write(error_unit, '(A)') &
               '*** Error: Optimizer stopped due to runtime limit. ***'
       end if

    case default
       write(msg, '(A)') 'Optimizer stopped for an unknown reason.'
       call neko_error(msg)
    end select
  end subroutine optimizer_print_status

  !> Estimate if we are out of time.
  !! This function uses a cumulative average of iteration times to
  !! estimate if the next iteration would exceed the maximum runtime.
  !! @param this The optimizer object.
  !! @param step_time The time taken for the latest iteration.
  !! @return out_of_time Logical indicating if we are out of time.
  function optimizer_out_of_time(this, step_time) result(out_of_time)
    class(optimizer_t), intent(inout) :: this
    real(kind=rp), intent(in) :: step_time
    logical :: out_of_time
    real(kind=rp) :: elapsed, step, old_avg_weight

    out_of_time = .false.
    if (this%max_runtime .lt. 0.0_rp) then
       return
    end if

    call MPI_Allreduce(step_time, step, 1, MPI_REAL_PRECISION, MPI_MAX, &
         NEKO_COMM)

    this%step_count = this%step_count + 1
    old_avg_weight = real(this%step_count - 1, kind=rp) / &
         real(this%step_count, kind=rp)

    ! Estimate Cumulative Average iteration step
    this%average_time = step / real(this%step_count, kind=rp) + &
         this%average_time * old_avg_weight

    ! Determine if next iteration would exceed max runtime
    elapsed = real(MPI_Wtime() - this%start_time, kind=rp)
    out_of_time = (elapsed + this%average_time) .gt. 0.99_rp * this%max_runtime

  end function optimizer_out_of_time

  ! ========================================================================== !
  ! Logging helpers

  !> Initialize optimization log.
  !! @param[inout] this The optimizer object.
  !! @param[in] problem The problem object.
  !! @param[in] extra_headers Header labels for extra log entries.
  !! @param[in] include_constraints Include constraints in the log.
  !! @param[in] filename Output filename for the log.
  !! @note An optimizer at iteration 0 overwrites the target log file and
  !! writes a fresh header. Otherwise, logging appends to the existing file,
  !! and a header that differs from that of this run is an error, see
  !! optimizer_check_restart_log.
  subroutine optimizer_init_log(this, problem, extra_headers, &
       include_constraints, filename)
    class(optimizer_t), intent(inout) :: this
    class(problem_t), intent(in) :: problem
    character(len=*), intent(in), optional :: extra_headers(:)
    logical, intent(in), optional :: include_constraints
    character(len=*), intent(in), optional :: filename

    character(len=:), allocatable :: header
    integer :: total_size, base_size, i, n_cont
    character(len=256) :: log_name

    if (present(include_constraints)) then
       this%log_include_constraints = include_constraints
    end if

    n_cont = nekotop_continuation%get_n_params()
    base_size = problem%get_log_size(this%log_include_constraints)
    this%log_extra_size = 0
    if (present(extra_headers)) this%log_extra_size = size(extra_headers)

    total_size = 1 + base_size + this%log_extra_size + 2 + n_cont
    call this%log_data%init(total_size)

    if (present(filename)) then
       log_name = trim(filename)
    else
       log_name = 'optimization_data.csv'
    end if

    call this%log_file%init(trim(log_name))

    header = 'iter, ' // problem%get_log_header(this%log_include_constraints)
    if (present(extra_headers)) then
       do i = 1, size(extra_headers)
          if (trim(extra_headers(i)) .eq. '') then
             call neko_error('some headers are empty')
          end if
          header = header // ', ' // trim(extra_headers(i))
       end do
    end if

    header = header // ', max_design_change, norm_design_change'

    ! continuation parameters
    do i = 1, n_cont
       header = header // ', ' // trim(nekotop_continuation%get_name(i))
    end do

    call this%log_file%set_header(header)

    this%log_initialized = .true.
    this%log_checked = .false.
  end subroutine optimizer_init_log

  !> Write optimization log entry.
  !! @param[inout] this The optimizer object.
  !! @param[in] iter Current iteration number.
  !! @param[in] problem The problem object.
  !! @param[in] extra_values Extra log values appended after problem entries.
  subroutine optimizer_write_log(this, iter, problem, extra_values)
    class(optimizer_t), intent(inout) :: this
    integer, intent(in) :: iter
    class(problem_t), intent(in) :: problem
    real(kind=rp), intent(in), optional :: extra_values(:)
    integer :: base_size, offset, n_cont, i
    logical :: mismatch

    if (.not. this%log_initialized) return

    ! Iteration 0 starts a new log; later iterations append to the existing
    ! log without writing its header again. The first write of a restart
    ! checks the header of the log that it appends to.
    if (this%current_iteration .eq. 0) then
       call this%log_file%set_overwrite(.true.)
       this%log_file%header_is_written = .false.
       this%log_checked = .true.
    else
       call this%log_file%set_overwrite(.false.)
       this%log_file%header_is_written = .true.
       if (.not. this%log_checked) then
          call optimizer_check_restart_log(this, mismatch)
          if (mismatch) return
       end if
    end if

    ! Number of continuation parameters
    n_cont = nekotop_continuation%get_n_params()

    base_size = problem%get_log_size(this%log_include_constraints)
    this%log_data%x(1) = real(iter, kind=rp)

    call problem%get_log_values( &
         this%log_data%x(2:base_size + 1), this%log_include_constraints)
    offset = 2 + base_size

    if (present(extra_values)) then
       if (this%log_extra_size .ne. size(extra_values)) then
          call neko_error('got extra values but no headers')
       end if
       this%log_data%x(offset:offset + size(extra_values) - 1) = extra_values
       offset = offset + size(extra_values)
    end if

    ! Save maximum design change
    this%log_data%x(offset:offset + 1 - 1) = this%max_design_change
    this%log_data%x(offset + 1:offset + 2 - 1) = this%norm_design_change
    offset = offset + 2

    ! Continuation parameter values, starting at the first slot after the
    ! design change entries.
    do i = 1, n_cont
       this%log_data%x(offset + i - 1) = nekotop_continuation%get_value(i)
    end do

    call this%log_file%write(this%log_data)

  end subroutine optimizer_write_log

  !> Check the header of the log that a restart appends to. Headers are
  !! compared without their whitespace and line endings. A log with the
  !! header of this run is appended to as before, and one that does not
  !! exist, is empty, or whose first line is empty, gets the header of this
  !! run written to it first. A log with another header, such as one written
  !! by an earlier version or for another setup, is an error, and nothing is
  !! written to it: the log has to be moved or renamed before the restart.
  !! A log that exists but cannot be read is an error.
  !! @param[inout] this The optimizer object.
  !! @param[out] mismatch Whether the log has another header, so that
  !! nothing may be written to it.
  subroutine optimizer_check_restart_log(this, mismatch)
    class(optimizer_t), intent(inout) :: this
    logical, intent(out) :: mismatch
    character(len=:), allocatable :: fname, first
    logical :: exists, has_header

    fname = trim(this%log_file%get_fname())
    has_header = .true.
    mismatch = .false.

    ! Only the rank that writes the log reads it
    if (pe_rank .eq. 0) then
       call read_log_header(fname, exists, first)
       has_header = exists .and. len(first) .gt. 0
       mismatch = has_header .and. &
            first .ne. without_whitespace(this%log_file%header)
    end if
    call MPI_Bcast(has_header, 1, MPI_LOGICAL, 0, NEKO_COMM)
    call MPI_Bcast(mismatch, 1, MPI_LOGICAL, 0, NEKO_COMM)

    if (mismatch) then
       call neko_error('optimizer: the log "' // fname // '" has another ' // &
            'header than this run. Move or rename it before restarting.')
       return
    end if

    this%log_checked = .true.
    this%log_file%header_is_written = has_header

  end subroutine optimizer_check_restart_log

  !> Whether a file exists, and its first line without whitespace and line
  !! endings. A file that exists but cannot be read is an error.
  !! @param[in] fname The name of the file.
  !! @param[out] exists Whether the file exists.
  !! @param[out] first The first line of the file without whitespace and
  !! line endings, empty if the file does not exist or is empty.
  subroutine read_log_header(fname, exists, first)
    character(len=*), intent(in) :: fname
    logical, intent(out) :: exists
    character(len=:), allocatable, intent(out) :: first
    character(len=:), allocatable :: line
    character(len=256) :: chunk
    integer :: unit, ios, n

    first = ''
    inquire(file = fname, exist = exists)
    if (.not. exists) return

    open(newunit = unit, file = fname, status = 'old', action = 'read', &
         iostat = ios)
    if (ios .ne. 0) then
       call neko_error('optimizer: the log "' // fname // &
            '" exists but cannot be read.')
       return
    end if
    line = ''
    do
       read(unit, '(A)', advance = 'no', iostat = ios, size = n) chunk
       line = line // chunk(1:n)
       if (ios .ne. 0) exit
    end do
    close(unit)

    first = without_whitespace(line)

  end subroutine read_log_header

  !> A string without its blanks, tabs and line endings.
  !! @param[in] text The string.
  !! @return The string without them.
  pure function without_whitespace(text) result(stripped)
    character(len=*), intent(in) :: text
    character(len=:), allocatable :: stripped
    integer :: i

    stripped = ''
    do i = 1, len(text)
       select case (text(i:i))
       case (' ', achar(9), achar(10), achar(13))
       case default
          stripped = stripped // text(i:i)
       end select
    end do

  end function without_whitespace

  ! ========================================================================== !
  ! IO Functions

  !> Construct a checkpoint filename from path/basename/format, applying the
  !! optimizer's stored `checkpoint_path`/`checkpoint_base`/`checkpoint_format`
  !! defaults for any component not given. Shared by `optimizer_load_checkpoint`
  !! and `optimizer_run`'s restart logic so the default path is built in one
  !! place.
  !! @param this The optimizer object.
  !! @param path The path where the checkpoint file is located.
  !! @param basename The base name of the checkpoint file.
  !! @param format The file format of the checkpoint file.
  !! @param iteration The iteration number.
  function checkpoint_filename(this, path, basename, format, iteration) &
       result(file_full)
    class(optimizer_t), intent(in) :: this
    character(len=*), intent(in), optional :: path
    character(len=*), intent(in), optional :: basename
    character(len=*), intent(in), optional :: format
    integer, intent(in), optional :: iteration
    character(len=:), allocatable :: file_full
    character(len=:), allocatable :: file_path, file_base, file_format
    character(len=:), allocatable :: file_ext
    character(len=5) :: iteration_str

    ! Default, read from the optimizer's stored checkpoint settings
    file_path = trim(this%checkpoint_path)
    file_base = trim(this%checkpoint_base)
    file_format = trim(this%checkpoint_format)

    ! Override with any provided arguments
    if (present(path)) file_path = trim(path)
    if (present(basename)) file_base = trim(basename)
    if (present(format)) file_format = trim(format)

    ! Ensure the path ends with a '/'
    if (len(file_path) .eq. 0) then
       file_path = './'
    else if (file_path(len(file_path):len(file_path)) .ne. '/') then
       file_path = file_path // '/'
    end if

    select case (trim(file_format))
    case ('h5', 'hdf5', 'hf5', 'hdf')
       file_ext = 'h5'
    case default
       call neko_error('optimizer: Unsupported checkpoint format: "' // &
            trim(file_format) // '"')
    end select

    ! Construct the full filename based on overwrite flag. It is built by
    ! concatenation, since the path alone can fill a fixed-length buffer.
    if (present(iteration)) then
       write(iteration_str, '(I5.5)') iteration
       file_full = file_path // file_base // "_" // iteration_str // "." // &
            file_ext
    else
       file_full = file_path // file_base // "." // file_ext
    end if

  end function checkpoint_filename

  !> Save the optimizer checkpoint to a file.
  !! @param this The optimizer object.
  !! @param design The design object.
  !! @param overwrite Whether to overwrite the file if it exists.
  !! @param filename The name of the file to save the checkpoint to.
  !! @param path The path where the checkpoint file will be saved.
  !! @param basename The base name of the file to save the checkpoint.
  !! @param format The file format to use for the checkpoint file.
  !! @param iteration The iteration used to construct the checkpoint filename.
  subroutine optimizer_save_checkpoint(this, design, overwrite, filename, &
       path, basename, format, iteration)
    class(optimizer_t), intent(inout) :: this
    class(design_t), intent(inout) :: design
    logical, intent(in), optional :: overwrite
    character(len=*), intent(in), optional :: filename
    character(len=*), intent(in), optional :: path
    character(len=*), intent(in), optional :: basename
    character(len=*), intent(in), optional :: format
    integer, intent(in), optional :: iteration
    character(len=:), allocatable :: file_full, file_path, file_part
    character(len=12) :: suffix
    character(len=LOG_SIZE) :: msg
    logical :: exists, overwrite_flag

    call nekotop_log%section('Optimizer save checkpoint')
    call profiler_start_region('Optimizer save checkpoint')

    ! Ensure support for external iterators.
    if (present(iteration)) this%current_iteration = iteration
    if (.not. present(overwrite)) then
       overwrite_flag = this%checkpoint_overwrite
    else
       overwrite_flag = overwrite
    end if

    ! Create the full filename and extract relevant components. The check is
    ! kept apart from the assignment, so that every path defines file_full.
    if (present(filename) .and. (present(path) .or. present(basename) .or. &
         present(format) .or. present(iteration))) then
       call neko_error('optimizer: Cannot specify both filename and ' // &
            'path/basename/format/iteration for checkpoint saving.')
    end if
    if (present(filename)) then
       file_full = trim(filename)
    else
       file_full = checkpoint_filename(this, path, basename, format, &
            this%current_iteration)
    end if

    ! Throw an error if the file already exists
    if (pe_rank .eq. 0) then
       inquire(file = file_full, exist = exists)
       if (exists .and. .not. overwrite_flag) then
          call neko_error('optimizer: Checkpoint file "' // &
               trim(file_full) // '" already exists and overwrite is false.')
       end if
    end if

    ! Extract the path and suffix from the full filename.
    allocate(character(len=len(file_full) + 2) :: file_path)
    call filename_path(trim(file_full), file_path)
    call filename_suffix(trim(file_full), suffix)

    ! Create the path if it does not exist
    exists = .false.
    if (pe_rank .eq. 0) inquire(file=file_path, exist=exists)
    call MPI_Bcast(exists, 1, MPI_LOGICAL, 0, NEKO_COMM)
    if (.not. exists) then
       if (pe_rank .eq. 0) call mkdir(trim(file_path))
       call MPI_Barrier(NEKO_COMM)
    end if

    select case (trim(suffix))
    case ('h5', 'hdf5', 'hf5')
    case default
       call neko_error('optimizer: Unsupported checkpoint format: "' // &
            trim(suffix) // '"')
    end select

    ! Everything is written to a partial file, which is renamed to the final
    ! name once complete. A job killed during the save thus never leaves an
    ! incomplete file under a name that a restart would pick, and with
    ! overwrite an existing file stays intact until it is replaced as a
    ! whole. The partial file is always new: one left by a killed job is
    ! removed.
    file_part = checkpoint_partial_filename(file_full)
    call remove_partial_file(file_part)

    call nekotop_log%message('Save general optimizer components')
    call optimizer_save_checkpoint_hdf5(this, file_part, .false.)

    write(msg, '(2A)') 'Saving components of ', trim(this%optimizer_type)
    call nekotop_log%message(msg)
    call this%save_checkpoint_components(file_part, .false.)

    call nekotop_log%message('Save design checkpoint')
    call design%save_checkpoint(file_part, .false.)

    call commit_partial_file(file_part, file_full)

    call profiler_end_region('Optimizer save checkpoint')
    call nekotop_log%end_section()

  end subroutine optimizer_save_checkpoint

  !> Name of the partial file that a checkpoint is written to before it is
  !! renamed to its final name. `.partial` is inserted before the suffix, so
  !! the file is in the same directory, keeps the suffix that selects the
  !! format, and never has the `<base>_<iter>.<ext>` form that a restart
  !! looks for.
  !! @param file_full The final name of the checkpoint file.
  !! @return The name of the partial file.
  function checkpoint_partial_filename(file_full) result(file_part)
    character(len=*), intent(in) :: file_full
    character(len=:), allocatable :: file_part
    integer :: pos

    pos = filename_suffix_pos(file_full)
    if (pos .gt. 0) then
       file_part = file_full(1:pos - 1) // '.partial' // trim(file_full(pos:))
    else
       file_part = trim(file_full) // '.partial'
    end if
  end function checkpoint_partial_filename

  !> Remove a partial checkpoint file, if there is one. Collective: rank 0
  !! removes the file, and all ranks return only once it is gone.
  !! @param file_part The name of the partial file.
  subroutine remove_partial_file(file_part)
    character(len=*), intent(in) :: file_part
    logical :: exists
    integer :: unit, ios

    exists = .false.
    if (pe_rank .eq. 0) then
       inquire(file = file_part, exist = exists)
       if (exists) then
          open(newunit = unit, file = file_part, status = 'old', &
               access = 'stream', iostat = ios)
          if (ios .eq. 0) close(unit, status = 'delete', iostat = ios)
          inquire(file = file_part, exist = exists)
       end if
    end if
    call MPI_Bcast(exists, 1, MPI_LOGICAL, 0, NEKO_COMM)

    if (exists) then
       call neko_error('optimizer: Could not remove the partial ' // &
            'checkpoint file "' // trim(file_part) // '".')
    end if
  end subroutine remove_partial_file

  !> Rename a complete partial checkpoint file to its final name, replacing
  !! any file of that name. Collective: every rank must have closed the
  !! file, and all ranks return only once the rename is done.
  !! @param file_part The name of the partial file.
  !! @param file_full The final name of the checkpoint file.
  subroutine commit_partial_file(file_part, file_full)
    character(len=*), intent(in) :: file_part
    character(len=*), intent(in) :: file_full
    integer :: ierr

    call MPI_Barrier(NEKO_COMM)
    ierr = 0
    if (pe_rank .eq. 0) then
       ierr = int(c_rename(trim(file_part) // c_null_char, &
            trim(file_full) // c_null_char))
    end if
    call MPI_Bcast(ierr, 1, MPI_INTEGER, 0, NEKO_COMM)

    if (ierr .ne. 0) then
       call neko_error('optimizer: Could not rename the checkpoint file "' &
            // trim(file_part) // '" to "' // trim(file_full) // '".')
    end if
  end subroutine commit_partial_file

  !> Load the optimizer checkpoint from a file based on file suffix.
  !! If `filename` is not given, the file is located from `path`/`basename`/
  !! `format`, defaulting to `this%checkpoint_path`/`checkpoint_base`/
  !! `checkpoint_format` exactly as `optimizer_save_checkpoint` does when
  !! saving in overwrite mode.
  !! @param this The optimizer object.
  !! @param filename The name of the file to load the checkpoint from.
  !! @param design The design object.
  !! @param path The path where the checkpoint file is located.
  !! @param basename The base name of the file to load the checkpoint from.
  !! @param format The file format to use for the checkpoint file.
  !! @param iteration The iteration to load.
  subroutine optimizer_load_checkpoint(this, design, filename, &
       path, basename, format, iteration)
    class(optimizer_t), intent(inout) :: this
    class(design_t), intent(inout) :: design
    character(len=*), intent(in), optional :: filename
    character(len=*), intent(in), optional :: path
    character(len=*), intent(in), optional :: basename
    character(len=*), intent(in), optional :: format
    integer, intent(in), optional :: iteration
    character(len=:), allocatable :: file_full
    character(len=12) :: suffix
    character(len=LOG_SIZE) :: msg

    call nekotop_log%section('Optimizer loading checkpoint')
    call profiler_start_region('Optimizer load checkpoint')

    ! Check that the provided inputs are a valid combination. file_full is
    ! set first, so that the error path defines it too.
    file_full = ''
    if (present(filename) .and. (present(path) .or. present(basename) .or. &
         present(format) .or. present(iteration))) then
       call neko_error('optimizer: Cannot specify both filename and ' // &
            'path/basename/format/iteration for checkpoint loading.')
    else if (present(filename)) then
       file_full = trim(filename)
    else
       file_full = checkpoint_filename(this, path, basename, format, iteration)
    end if

    if (pe_rank .eq. 0) then
       block
         logical :: exists
         inquire(file = file_full, exist = exists)
         if (.not. exists) then
            call neko_error('optimizer: Checkpoint file "' // &
                 trim(file_full) // '" does not exist.')
         end if
       end block
    end if
    call MPI_Barrier(NEKO_COMM)

    ! Get the file extension
    call filename_suffix(trim(file_full), suffix)
    select case (trim(suffix))
    case ('h5', 'hdf5', 'hf5')
       call optimizer_load_checkpoint_hdf5(this, trim(file_full))
    case default
       call neko_error('optimizer: Unsupported checkpoint format: "' // &
            trim(suffix) // '"')
    end select

    call this%load_checkpoint_components(trim(file_full))
    call design%load_checkpoint(trim(file_full))

    ! Set the current iteration to the loaded iteration
    write(msg, '(A)') 'Restarted simulation from checkpoint.'
    call nekotop_log%message(msg)
    write(msg, '(A,A,A)') '    Checkpoint file: "', trim(file_full), '"'
    call nekotop_log%message(msg)
    write(msg, '(A,I0)') '    Iteration      : ', this%current_iteration
    call nekotop_log%message(msg)

    call profiler_end_region('Optimizer load checkpoint')
    call nekotop_log%end_section()

  end subroutine optimizer_load_checkpoint

  ! ========================================================================== !
  ! Dummy implementations for module procedures

#if !HAVE_HDF5
  module subroutine optimizer_save_checkpoint_hdf5(object, filename, &
       overwrite)
    class(optimizer_t), intent(inout) :: object
    character(len=*), intent(in) :: filename
    logical, intent(in), optional :: overwrite
    call neko_error('optimizer: HDF5 support not enabled rebuild with ' // &
         'HAVE_HDF5')
  end subroutine optimizer_save_checkpoint_hdf5

  module subroutine optimizer_load_checkpoint_hdf5(object, filename)
    class(optimizer_t), intent(inout) :: object
    character(len=*), intent(in) :: filename
    call neko_error('optimizer: HDF5 support not enabled rebuild with ' // &
         'HAVE_HDF5')
  end subroutine optimizer_load_checkpoint_hdf5
#endif

end module optimizer
