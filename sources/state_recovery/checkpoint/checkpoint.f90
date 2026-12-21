!> @file checkpoint.f90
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
!> @brief Checkpoint-based state recovery for adjoint runs.
module state_recover_checkpoint
  use case, only: case_t
  use json_file_module, only: json_file
  use json_utils, only: json_get, json_get_or_default
  use chkp_output, only: chkp_output_t
  use field, only: field_t
  use field_list, only: field_list_t
  use nekotop_logger, only: nekotop_log, LOG_SIZE, NEKO_LOG_DEBUG
  use utils, only: neko_error, mkdir, NEKO_FNAME_LEN
  use math, only: copy, rzero
  use host_array, only: host_array_t
  use profiler, only: profiler_start_region, profiler_end_region
  use state_recover, only: state_recover_t
  use comm, only: pe_rank, NEKO_COMM
  use neko_config, only: NEKO_BCKND_DEVICE
  use device, only: device_memcpy, DEVICE_TO_HOST, HOST_TO_DEVICE
  use registry, only: neko_registry
  use mpi_f08, only: MPI_Barrier
  implicit none
  private

  ! Backend Implementations
  integer, parameter :: CHECKPOINT_LINEAR = 1

  type, public, extends(state_recover_t) :: state_recover_checkpoint_t
     private

     ! ----------------------------------------------------------------------- !
     ! User parameters

     !> The checkpointing algorithm to use
     character(len=256) :: algorithm = ""
     !> The name of the checkpoint file
     character(len=256) :: filename = "forward_checkpoint"
     !> The path to the checkpoint file (directory)
     character(len=256) :: path = "checkpoints/"
     !> The format of the checkpoint file
     character(len=8) :: fmt = "chkp"
     !> Number of checkpoints to keep in memory
     integer :: n_saves_memory = 10
     !> Whether to keep the checkpoint files on disk after the simulation ends
     logical :: keep_checkpoints = .false.

     ! Internal parameters
     integer :: algorithm_id = 0
     integer :: n_saves_disc = 0
     integer :: first_valid_timestep = 2

     ! Field pointers
     type(field_list_t) :: state_list
     !> RAM storage of the states, a slot per state and field. Slots 1 to
     !! `n_saves_memory` are a ring over the time steps, slot 0 holds the
     !! initial state.
     type(host_array_t), dimension(:,:), allocatable :: state_storage
     !> The time step of the state each RAM slot holds, -1 if none.
     integer, allocatable :: slot_tstep(:)

     ! Structures to hold the checkpoint data
     type(chkp_output_t) :: chkp_output

   contains
     !> Initialization from a JSON file
     procedure, public, pass(this) :: init => checkpoint_init_from_json
     !> Initialization from components
     procedure, public, pass(this) :: init_from_components => &
          checkpoint_init_from_components
     !> Free
     procedure, public, pass(this) :: free => checkpoint_free
     !> Reset the checkpoint data
     procedure, public, pass(this) :: reset => checkpoint_reset
     !> Save the current state of the simulation to disk
     procedure, public, pass(this) :: save => checkpoint_save
     !> Restore the forward simulation state
     procedure, public, pass(this) :: restore => checkpoint_restore

     !> Save current data to the ram checkpoint at index
     procedure, pass(this) :: save_data => checkpoint_save_data
     !> Restore data from the ram checkpoint at index to the current state
     procedure, pass(this) :: load_data => checkpoint_load_data
  end type state_recover_checkpoint_t

  ! ========================================================================== !
  ! Module procedures for our algorithm implementations.

  interface
     !> Save the current state of the simulation in a linear fashion
     module subroutine checkpoint_save_linear(this)
       class(state_recover_checkpoint_t), intent(inout) :: this
     end subroutine checkpoint_save_linear

     !> Restore the forward simulation state in a linear fashion
     module subroutine checkpoint_restore_linear(this, tstep)
       class(state_recover_checkpoint_t), intent(inout) :: this
       integer, intent(in) :: tstep
     end subroutine checkpoint_restore_linear

  end interface

contains

  ! ========================================================================== !
  ! Initialization and deallocation

  !> Initialization
  !! @param[inout] this Checkpointing implementation.
  !! @param[inout] neko_case Case data structure.
  !! @param[inout] params JSON parameters.
  subroutine checkpoint_init_from_json(this, neko_case, params)
    class(state_recover_checkpoint_t), intent(inout) :: this
    class(case_t), target, intent(inout) :: neko_case
    type(json_file), intent(inout) :: params
    integer :: n_saves_memory
    character(len=:), allocatable :: path, filename, algorithm, fmt
    character(len=256), dimension(:), allocatable :: extra_field_names
    type(field_list_t) :: extra_fields
    type(field_t), pointer :: fi
    integer :: i
    logical :: keep_checkpoints

    call json_get_or_default(params, "algorithm", algorithm, "linear")
    call json_get_or_default(params, "n_memory", n_saves_memory, 10)
    call json_get_or_default(params, "path", path, "checkpoints/")
    call json_get_or_default(params, "filename", filename, "checkpoint")
    call json_get_or_default(params, "format", fmt, "chkp")
    call json_get_or_default(params, "keep_checkpoints", keep_checkpoints, &
         .false.)

    if ("extra_fields" .in. params) then
       call json_get(params, "extra_fields", extra_field_names)
       call extra_fields%init(size(extra_field_names))
       do i = 1, size(extra_field_names)
          fi => neko_registry%get_field(extra_field_names(i))
          call extra_fields%assign(i, fi)
       end do
       ! Create a field list for the extra fields
       call this%init_from_components(neko_case, algorithm, n_saves_memory, &
            path, filename, fmt, keep_checkpoints, extra_fields)
    else
       ! Create a field list without the extra fields
       call this%init_from_components(neko_case, algorithm, n_saves_memory, &
            path, filename, fmt, keep_checkpoints)
    end if

    nullify(fi)

  end subroutine checkpoint_init_from_json

  !> Initialization from components
  !! @param[inout] this Checkpointing implementation.
  !! @param[inout] neko_case Case data structure.
  !! @param[in] algorithm Checkpointing algorithm identifier.
  !! @param[in] n_saves_memory Number of checkpoints in memory.
  !! @param[in] path Output directory for checkpoint files.
  !! @param[in] filename Checkpoint base filename.
  !! @param[in] fmt Checkpoint file format.
  !! @param[in] keep_checkpoints Whether to keep checkpoint files on disk.
  !! @param[inout] extra_fields Additional fields to include in checkpoints.
  subroutine checkpoint_init_from_components(this, neko_case, algorithm, &
       n_saves_memory, path, filename, fmt, keep_checkpoints, extra_fields)
    class(state_recover_checkpoint_t), intent(inout), target :: this
    class(case_t), target, intent(inout) :: neko_case
    character(len=*), intent(in) :: algorithm
    integer, optional, intent(in) :: n_saves_memory
    character(len=*), optional, intent(in) :: path
    character(len=*), optional, intent(in) :: filename
    character(len=*), optional, intent(in) :: fmt
    logical, optional, intent(in) :: keep_checkpoints
    type(field_list_t), optional, intent(inout) :: extra_fields
    type(field_t), pointer :: si
    character(len=LOG_SIZE) :: msg
    character(len=NEKO_FNAME_LEN) :: fname_msg
    integer :: i, j, n_states
    logical :: exists

    call this%free()
    this%neko_case => neko_case

    ! Assign parameters from arguments or defaults
    if (present(n_saves_memory)) this%n_saves_memory = n_saves_memory
    if (present(path)) this%path = trim(path)
    if (present(filename)) this%filename = trim(filename)
    if (present(fmt)) this%fmt = trim(fmt)
    if (present(keep_checkpoints)) this%keep_checkpoints = keep_checkpoints

    ! Assign the checkpointing algorithm
    select case (trim(algorithm))
    case ("linear", "LINEAR", "Linear")
       this%algorithm = "linear"
       this%algorithm_id = CHECKPOINT_LINEAR
    case default
       call neko_error("Only the linear checkpoint strategy is supported.")
    end select

    inquire(file = trim(this%path), exist = exists)
    if (.not. exists) then
       call MPI_Barrier(NEKO_COMM)
       if (pe_rank .eq. 0) then
          call mkdir(trim(this%path))
       end if
       call MPI_Barrier(NEKO_COMM)
    end if

    ! Initialize the Neko checkpoint output
    call this%chkp_output%init(neko_case%chkp, this%filename, &
         fmt = this%fmt, path = this%path, overwrite = .true.)

    ! A scalar step advects the scalar from before the step, its first lag
    ! after the step, with the new velocity, at every time order. The
    ! adjoint of that advection reads the lag, so it is kept with every
    ! state (see `adjoint_case_set_coupling_scalar`). It is kept whether or
    ! not there is an adjoint scalar, which the state recovery does not
    ! know.
    n_states = 4
    if (allocated(neko_case%scalars)) then
       n_states = n_states + 2 * size(neko_case%scalars%scalar_fields)
    end if
    if (present(extra_fields)) then
       n_states = n_states + extra_fields%size()
    end if

    call this%state_list%init(n_states)

    ! Assign fluid pointers
    call this%state_list%assign(1, neko_case%fluid%p)
    call this%state_list%assign(2, neko_case%fluid%u)
    call this%state_list%assign(3, neko_case%fluid%v)
    call this%state_list%assign(4, neko_case%fluid%w)
    n_states = 4

    ! Assign scalar pointers
    if (allocated(neko_case%scalars)) then
       do i = 1, size(neko_case%scalars%scalar_fields)
          si => neko_case%scalars%scalar_fields(i)%scalar%s
          call this%state_list%assign(n_states + i, si)
       end do
       n_states = n_states + size(neko_case%scalars%scalar_fields)

       do i = 1, size(neko_case%scalars%scalar_fields)
          si => neko_case%scalars%scalar_fields(i)%scalar%slag%lf(1)
          call this%state_list%assign(n_states + i, si)
       end do
       n_states = n_states + size(neko_case%scalars%scalar_fields)
    end if

    ! Assign any extra fields specified by the user
    if (present(extra_fields)) then
       do i = 1, extra_fields%size()
          si => extra_fields%get_by_index(i)
          call this%state_list%assign(n_states + i, si)
       end do
       n_states = n_states + extra_fields%size()
    end if

    ! Allocate the storage for the RAM checkpoints and the initial state
    allocate(this%state_storage(0:this%n_saves_memory, &
         this%state_list%size()))
    allocate(this%slot_tstep(0:this%n_saves_memory))
    this%slot_tstep = -1
    do i = 0, this%n_saves_memory
       do j = 1, this%state_list%size()
          si => this%state_list%get(j)
          call this%state_storage(i, j)%init(si%size())
       end do
    end do

    ! Write a status message with the parameters set
    call nekotop_log%section("Checkpointing")

    ! The path and file name can be longer than a LOG_SIZE line, so they go
    ! through a buffer of file name length instead.
    msg = "Algorithm:                    " // trim(this%algorithm)
    call nekotop_log%message(msg)
    write(msg, '(A,I0)') "Number of checkpoints in RAM: ", this%n_saves_memory
    call nekotop_log%message(msg)
    fname_msg = "Checkpoint file path:         " // trim(this%path)
    call nekotop_log%message(fname_msg)
    fname_msg = "Checkpoint file name:         " // trim(this%filename)
    call nekotop_log%message(fname_msg)
    msg = "Checkpoint file format:       " // trim(this%fmt)
    call nekotop_log%message(msg)

    if (.not. this%keep_checkpoints) then
       call nekotop_log%message("Checkpoint files will be deleted.")
    else
       call nekotop_log%message("Checkpoint files will be kept.")
    end if

    call nekotop_log%message("Fields in checkpoint:", NEKO_LOG_DEBUG)
    do i = 1, this%state_list%size()
       si => this%state_list%get(i)
       msg = "  - " // trim(si%name)
       call nekotop_log%message(msg, NEKO_LOG_DEBUG)
    end do

    call nekotop_log%end_section()

    nullify(si)

  end subroutine checkpoint_init_from_components

  !> Free checkpointing resources.
  !! @param[inout] this Checkpointing implementation.
  subroutine checkpoint_free(this)
    class(state_recover_checkpoint_t), intent(inout) :: this
    integer :: i, j
    character(len=1024) :: file_name
    logical :: exists
    integer :: stat, unit

    ! Free the RAM Checkpoints
    if (allocated(this%state_storage)) then
       do i = lbound(this%state_storage, 1), ubound(this%state_storage, 1)
          do j = 1, size(this%state_storage, 2)
             call this%state_storage(i, j)%free()
          end do
       end do
    end if

    call this%state_list%free()
    if (allocated(this%state_storage)) deallocate(this%state_storage)
    if (allocated(this%slot_tstep)) deallocate(this%slot_tstep)

    ! Delete the checkpoint file list
    if (.not. this%keep_checkpoints .and. pe_rank .eq. 0) then
       do i = this%get_n_timesteps(), 1, -1
          call this%chkp_output%set_counter(i)
          file_name = this%chkp_output%file_%get_fname()
          inquire(file = trim(file_name), exist = exists)
          if (exists) then
             open(newunit = unit, file = trim(file_name), iostat = stat, &
                  status = 'old')
             if (stat .eq. 0) close(unit, status = 'delete')
          end if
       end do
    end if
    call MPI_Barrier(NEKO_COMM)

    ! Reset to default values
    this%filename = "checkpoint"
    this%fmt = "chkp"
    this%algorithm = "linear"
    this%n_saves_memory = 10
    this%keep_checkpoints = .false.

    this%n_saves_disc = 0
    this%first_valid_timestep = 2
    call this%free_base()

  end subroutine checkpoint_free

  ! ========================================================================== !
  ! Saving and Restoring

  !> Save forward state.
  !! @details Before the first step, at time step 0, the initial state is
  !! copied to a RAM slot of its own, from which `restore(0)` returns it.
  !! After a step, the state is saved by the checkpointing algorithm. The
  !! time of the state is recorded either way, and after a step also the
  !! coefficients and orders of the time scheme the step used.
  !! @param[inout] this Checkpointing implementation.
  subroutine checkpoint_save(this)
    class(state_recover_checkpoint_t), intent(inout) :: this

    call profiler_start_region("Checkpoint save")

    if (.not. allocated(this%neko_case%fluid%ext_bdf)) then
       call neko_error("The state recovery records the time scheme of " // &
            "the fluid, which has none")
    end if

    if (this%neko_case%time%tstep .eq. 0) then
       if (this%get_n_timesteps() .ne. 0) then
          call neko_error("The initial state is saved before the first step")
       end if
       call this%record_time(this%neko_case%time, &
            this%neko_case%fluid%ext_bdf)
       call this%save_data(0, 0)
       call profiler_end_region("Checkpoint save")
       return
    end if

    ! Update the number of recorded timesteps
    call this%set_n_timesteps(this%get_n_timesteps() + 1)
    call this%record_time(this%neko_case%time, this%neko_case%fluid%ext_bdf)

    select case (this%algorithm_id)
    case (CHECKPOINT_LINEAR)
       call checkpoint_save_linear(this)
    case default
       call neko_error("Unknown checkpoint algorithm: " // this%algorithm)
    end select

    call profiler_end_region("Checkpoint save")
  end subroutine checkpoint_save

  !> Restore forward state for adjoint.
  !! @param[inout] this Checkpointing implementation.
  !! @param[in] tstep Timestep to restore, 0 for the initial condition.
  subroutine checkpoint_restore(this, tstep)
    class(state_recover_checkpoint_t), intent(inout) :: this
    integer, intent(in) :: tstep
    character(len=256) :: msg

    call profiler_start_region("Checkpoint restore")

    if (tstep .lt. 0 .or. tstep .gt. this%get_n_timesteps()) then
       write(msg, '(A,I0,A,I0,A)') "Requested timestep ", tstep, &
            " is out of range [0, ", this%get_n_timesteps(), "]"
       call neko_error(trim(msg))
    end if

    if (tstep .eq. 0) then
       if (this%slot_tstep(0) .ne. 0) then
          call neko_error("The initial state was not saved")
       end if
       call this%load_data(0)
       call profiler_end_region("Checkpoint restore")
       return
    end if

    select case (this%algorithm_id)
    case (CHECKPOINT_LINEAR)
       call checkpoint_restore_linear(this, tstep)
    case default
       call neko_error("Unknown checkpoint algorithm: " // this%algorithm)
    end select

    call profiler_end_region("Checkpoint restore")
  end subroutine checkpoint_restore

  !> Save current data to the RAM checkpoint at the specified index.
  !! @param this The checkpoint object.
  !! @param index The index in the RAM checkpoint to save to, 0 for the
  !! initial state.
  !! @param tstep The time step of the state, which the slot is tagged with.
  subroutine checkpoint_save_data(this, index, tstep)
    class(state_recover_checkpoint_t), intent(inout) :: this
    integer, intent(in) :: index
    integer, intent(in) :: tstep
    type(field_t), pointer :: si !< Pointer to the i'th state field
    integer :: i
    character(len=1024) :: msg

    if (index .lt. 0 .or. index .gt. this%n_saves_memory) then
       write(msg, '(A,I0,A,I0,A)') "Checkpoint save index ", index, &
            " is out of range [0, ", this%n_saves_memory, "]"
       call neko_error(trim(msg))
    end if

    ! Allocate the RAM checkpoint if not already allocated
    do i = 1, this%state_list%size()
       if (.not. this%state_storage(index, i)%is_allocated()) then
          si => this%state_list%get(i)
          call this%state_storage(index, i)%init(si%size())
       end if
    end do

    ! Save the current iterates to memory
    if (NEKO_BCKND_DEVICE .eq. 0) then
       do i = 1, this%state_list%size()
          si => this%state_list%get(i)
          call copy(this%state_storage(index, i)%x, si%x, si%size())
       end do
    else
       do i = 1, this%state_list%size()
          si => this%state_list%get(i)
          call device_memcpy(this%state_storage(index, i)%x, si%x_d, &
               si%size(), DEVICE_TO_HOST, this%state_list%size() .eq. i)
       end do
    end if

    this%slot_tstep(index) = tstep
    nullify(si)
  end subroutine checkpoint_save_data

  !> Restore data from the RAM checkpoint at the specified index to the current
  !! state.
  !! @param this The checkpoint object.
  !! @param index The index in the RAM checkpoint to restore from, 0 for the
  !! initial state.
  subroutine checkpoint_load_data(this, index)
    class(state_recover_checkpoint_t), intent(inout) :: this
    integer, intent(in) :: index
    type(field_t), pointer :: si
    character(len=1024) :: msg
    integer :: i

    if (index .lt. 0 .or. index .gt. this%n_saves_memory) then
       write(msg, '(A,I0,A,I0,A)') "Checkpoint save index ", index, &
            " is out of range [0, ", this%n_saves_memory, "]"
       call neko_error(trim(msg))
    end if

    ! Save the current iterates to memory
    if (NEKO_BCKND_DEVICE .eq. 0) then
       do i = 1, this%state_list%size()
          si => this%state_list%get(i)
          call copy(si%x, this%state_storage(index, i)%x, si%size())
       end do
    else
       do i = 1, this%state_list%size()
          si => this%state_list%get(i)
          call device_memcpy(this%state_storage(index, i)%x, si%x_d, &
               si%size(), HOST_TO_DEVICE, this%state_list%size() .eq. i)
       end do
    end if

    nullify(si)
  end subroutine checkpoint_load_data

  ! ========================================================================== !
  ! Meta handling

  !> Reset checkpointing state.
  !! @param[inout] this Checkpointing implementation.
  subroutine checkpoint_reset(this)
    class(state_recover_checkpoint_t), intent(inout) :: this
    integer :: i, j

    ! Reset our checkpoints
    this%n_saves_disc = 0
    this%slot_tstep = -1
    call this%reset_base()

    do i = lbound(this%state_storage, 1), ubound(this%state_storage, 1)
       do j = 1, size(this%state_storage, 2)
          call rzero(this%state_storage(i, j)%x, &
               this%state_storage(i, j)%size())
       end do
    end do

  end subroutine checkpoint_reset

end module state_recover_checkpoint
