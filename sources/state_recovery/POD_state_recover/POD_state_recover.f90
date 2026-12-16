!> @file POD_state_recover.f90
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
!> @brief POD-based state recovery using in-situ streaming and reconstruction.
module simulation_POD_state_recover
  use num_types, only: rp, sp, dp, i4
  use case, only: case_t
  use json_file_module, only: json_file
  use json_utils, only: json_get, json_get_or_default, json_get_or_lookup
  use field, only: field_t
  use file, only: file_t
  use matrix, only: matrix_t
  use field_output, only: field_output_t
  use coefs, only: coef_t
  use data_streamer, only: data_streamer_t
  use profiler, only: profiler_start_region, profiler_end_region
  use state_recover, only: state_recover_t
  use time_state, only: time_state_t
  use logger, only: neko_log
  use comm, only: neko_comm, mpi_real_precision, pe_rank, global_pe_size
  use mpi_f08, only: MPI_Allreduce, MPI_Bcast, MPI_Comm_size, &
       MPI_IN_PLACE, MPI_SUM, MPI_INTEGER, MPI_COMM_WORLD

  use neko_config, only: NEKO_BCKND_DEVICE
  use device, only: DEVICE_TO_HOST, device_memcpy, HOST_TO_DEVICE
  use utils, only: neko_error
  use vector, only: vector_t
  use field_math, only: field_add2s2, field_rzero

  use neko_ctrl_mod, only: ctrl_stream_t, &
       MODE_IDLE, MODE_FORWARD, MODE_ADJOINT, MODE_STOP, &
       PHASE_INIT, PHASE_FWD_RUNNING, PHASE_FWD_DONE, &
       PHASE_ADJ_RUNNING, PHASE_ADJ_DONE
  use, intrinsic :: iso_fortran_env, only: iostat_eor, iostat_end

  implicit none
  private

  ! Control protocol used by save()/restore() and the Python POD driver:
  ! - MODE_IDLE + PHASE_INIT is a start-up tick sent after ctrl init.
  ! - MODE_FORWARD + PHASE_FWD_RUNNING is emitted before each streamed forward
  !   snapshot batch.
  ! - MODE_FORWARD + PHASE_FWD_DONE marks the forward-to-adjoint boundary.
  !   Neko then blocks until Python has updated the POD basis and responds with
  !   MODE_ADJOINT + PHASE_ADJ_RUNNING.
  ! - MODE_ADJOINT + PHASE_ADJ_RUNNING means restore() may reconstruct states
  !   from the received POD basis and time coefficients.
  ! - MODE_ADJOINT + PHASE_ADJ_DONE is emitted on reset after an adjoint pass
  !   so that Python can clear its old POD state before the next forward pass.
  ! - MODE_STOP is emitted during free() to terminate the Python control loop.
  !
  ! Times: state k is the state after k forward steps of the run. The time
  ! of snapshot k sent to Python, and the time column of the coefficient
  ! table, is k * dt, counted from the state the run started from. The row
  ! at 0 is the case's initial condition, streamed at init; runs restarted
  ! from case.restart_file are therefore rejected.
  !> POD state recovery implementation for forward/adjoint runs.
  type, public, extends(state_recover_t) :: POD_state_recover_t
     private

     !> Whether the object is initialised, so that save and restore act.
     logical :: enabled = .false.

     !> Snapshot stride in time steps.
     integer :: i_stream = 0
     !> Number of POD modes.
     integer :: n_modes = 0
     !> Number of fields in a snapshot: u, v, w and the scalar if any.
     integer :: n_flds = 3
     !> Number of forward steps saved since the last reset.
     integer :: pod_tstep = 0
     !> Time of the state the forward run started from.
     real(kind=dp) :: run_start_time = 0.0_dp
     !> Whether the scalar is part of the snapshots.
     logical :: include_scalar = .false.
     !> Floating-point type of the streamed data.
     character(len=16) :: dtype = "double"
     !> Coefficients of the fluid space.
     type(coef_t), pointer :: coef => null()

     !> Streamer for both directions, open for the lifetime of the object.
     type(data_streamer_t) :: dstream
     !> Whether the streamer has been opened.
     logical :: streamer_open = .false.

     !> POD modes of the velocity components.
     type(field_t), allocatable :: u_modes(:), v_modes(:), w_modes(:)
     !> POD modes of the scalar.
     type(field_t), allocatable :: s_modes(:)
     !> The primal scalar.
     type(field_t), pointer :: s => null()
     !> First lag of the primal scalar: the scalar of the previous state.
     type(field_t), pointer :: s_lag => null()

     !> Reader of the time coefficient table written by Python.
     type(file_t) :: csv_reader
     !> Time coefficient table: time, then one column per mode.
     type(matrix_t) :: time_coefs
     !> Time coefficients interpolated at the state to restore.
     type(vector_t) :: a_interp

     !> Precision of the POD mode output, read by the Python driver.
     integer :: mode_output_precision = sp
     !> Format of the POD mode output, read by the Python driver.
     character(len=32) :: mode_output_format = 'fld'
     !> Base name of the POD mode output, read by the Python driver.
     character(len=80) :: mode_file_name = 'POD_modes'
     !> Whether the Python driver writes the POD modes.
     logical :: write_modes = .false.
     !> Whether the reconstructed states are written.
     logical :: output_reconstruction = .false.
     !> Output of the reconstructed states.
     type(field_output_t) :: recon_output
     !> Precision of the reconstruction output.
     integer :: recon_output_precision = sp
     !> Format of the reconstruction output.
     character(len=32) :: recon_output_format = 'fld'
     !> Base name of the reconstruction output.
     character(len=80) :: recon_file_name = 'pod_reconstruction'
     !> Output control of the reconstruction output, as in Neko's cases.
     character(len=16) :: recon_output_control = "never"
     !> Output value of the reconstruction output, as in Neko's cases.
     real(kind=rp) :: recon_output_value = 0.0_rp
     !> Time between reconstruction outputs, for time-based controls.
     real(kind=rp) :: recon_time_interval = 0.0_rp
     !> Time steps between reconstruction outputs, for tsteps.
     integer :: recon_nsteps = 0

     !> Control channel to the Python driver.
     type(ctrl_stream_t) :: ctrl

     !> Whether the modes of the current adjoint pass have been received.
     logical :: have_received_modes = .false.
     !> Whether an adjoint pass has started since the last reset.
     logical :: adjoint_started = .false.
     !> Whether ADJ_RUNNING has been sent in the current adjoint pass.
     logical :: adj_running_sent = .false.
   contains
     procedure, public, pass(this) :: init => POD_state_recover_init_from_json
     procedure, public, pass(this) :: init_from_json => &
          POD_state_recover_init_from_json
     procedure, public, pass(this) :: init_from_components => &
          POD_state_recover_init_from_components
     procedure, public, pass(this) :: free => POD_state_recover_free
     procedure, public, pass(this) :: reset => POD_state_recover_reset
     procedure, public, pass(this) :: save => POD_state_recover_save
     procedure, public, pass(this) :: restore => POD_state_recover_restore
  end type POD_state_recover_t

contains

  !> Initialise POD state recovery from JSON parameters.
  !! @param[inout] this POD state recovery instance.
  !! @param[inout] neko_case Case data structure.
  !! @param[inout] params JSON parameters.
  subroutine POD_state_recover_init_from_json(this, neko_case, params)
    class(POD_state_recover_t), intent(inout) :: this
    class(case_t), target, intent(inout) :: neko_case
    type(json_file), intent(inout) :: params
    integer :: i_stream, n_modes, batch_size
    logical :: write_modes
    logical :: debug
    logical :: output_reconstruction
    character(len=:), allocatable :: recon_output_precision_str
    character(len=:), allocatable :: output_control
    real(kind=rp) :: output_value
    integer :: output_count
    character(len=:), allocatable :: dtype
    character(len=:), allocatable :: mode_output_precision_str
    character(len=:), allocatable :: mode_output_format
    character(len=:), allocatable :: mode_file_name
    character(len=:), allocatable :: recon_output_format
    character(len=:), allocatable :: recon_file_name
    integer :: mode_output_precision
    integer :: recon_output_precision
    character(len=256) :: msg

    call json_get(params, "i_stream", i_stream)
    call json_get(params, "n_modes", n_modes)
    call json_get_or_default(params, "dtype", dtype, "double")
    call json_get_or_default(params, "write_modes", write_modes, .false.)
    call json_get_or_default(params, "debug", debug, .false.)
    call json_get_or_default(params, "output_reconstruction", &
         output_reconstruction, .false.)
    call json_get_or_default(params, "output_precision", &
         mode_output_precision_str, "sp")
    call json_get_or_default(params, "output_format", &
         mode_output_format, "fld")
    call json_get_or_default(params, "output_file_name", mode_file_name, &
         "POD_modes")

    ! Only the Python driver uses the batch size, but it is checked here so
    ! that a bad value stops the run before the streams are opened.
    call json_get(params, "batch_size", batch_size)
    if (batch_size .lt. 1) then
       write(msg, '(A,I0)') &
            "state_recovery.batch_size must be at least 1, got ", batch_size
       call neko_error(trim(msg))
    end if

    mode_output_precision = precision_from_string(mode_output_precision_str, &
         'state_recovery.output_precision')

    recon_output_precision = mode_output_precision
    recon_output_precision_str = trim(mode_output_precision_str)
    recon_output_format = trim(mode_output_format)
    recon_file_name = 'pod_reconstruction'
    output_control = 'never'
    output_value = 0.0_rp

    if (output_reconstruction) then
       if (.not. ('output_precision' .in. params)) then
          call json_get_or_default(neko_case%params, 'case.output_precision', &
               recon_output_precision_str, 'single')
          recon_output_precision = precision_from_string( &
               recon_output_precision_str, &
               'state_recovery.reconstruction_output_precision')
       end if
       if ('reconstruction_output_precision' .in. params) then
          call json_get(params, 'reconstruction_output_precision', &
               recon_output_precision_str)
          recon_output_precision = precision_from_string( &
               recon_output_precision_str, &
               'state_recovery.reconstruction_output_precision')
       end if
       if ('reconstruction_output_format' .in. params) then
          call json_get(params, 'reconstruction_output_format', &
               recon_output_format)
       end if
       call json_get_or_default(params, 'reconstruction_output_file_name', &
            recon_file_name, 'pod_reconstruction')

       call json_get_or_default(neko_case%params, 'case.fluid.output_control', &
            output_control, 'org')
       ! Read the cadence with the type Neko's case reader uses for each
       ! control: an integer count for org, nsamples and tsteps, a real
       ! time for simulationtime.
       select case (trim(lower_string(output_control)))
       case ('org')
          call json_get_or_lookup(neko_case%params, 'case.nsamples', &
               output_count)
          output_value = real(output_count, kind=rp)
       case ('nsamples', 'tsteps')
          call json_get_or_lookup(neko_case%params, &
               'case.fluid.output_value', output_count)
          output_value = real(output_count, kind=rp)
       case ('simulationtime')
          call json_get_or_lookup(neko_case%params, &
               'case.fluid.output_value', output_value)
       case ('never')
          output_value = 0.0_rp
       case default
          write(msg, '(A,A)') &
               'Unsupported case.fluid.output_control for the POD ' // &
               'reconstruction output: ', trim(output_control)
          call neko_error(trim(msg))
       end select
    end if

    call this%init_from_components(neko_case, i_stream, n_modes, dtype, &
         write_modes, output_reconstruction, output_control, output_value, &
         debug, mode_output_precision, &
         mode_output_format, mode_file_name, recon_output_precision, &
         recon_output_format, recon_file_name)
  end subroutine POD_state_recover_init_from_json


  !> Initialise POD state recovery from explicit components.
  !! @param[inout] this POD state recovery instance.
  !! @param[inout] neko_case Case data structure.
  !! @param[in] i_stream Snapshot stride in time steps, at least 1.
  !! @param[in] n_modes Number of POD modes to keep, at least 1.
  !! @param[in] dtype POD floating-point type; only "double" is supported.
  !! @param[in] write_modes Whether Python should persist POD modes.
  !! @param[in] output_reconstruction Whether to output reconstructions.
  !! @param[in] output_control Reconstruction output cadence control.
  !! @param[in] output_value Reconstruction cadence value.
  !! @param[in] debug Optional debug flag of the control channel.
  !! @param[in] mode_output_precision Optional POD mode output precision.
  !! @param[in] mode_output_format Optional POD mode output format.
  !! @param[in] mode_file_name Optional POD mode output base name.
  !! @param[in] recon_output_precision Optional reconstruction precision.
  !! @param[in] recon_output_format Optional reconstruction output format.
  !! @param[in] recon_file_name Optional reconstruction output base name.
  subroutine POD_state_recover_init_from_components(this, neko_case, &
       i_stream, n_modes, dtype, write_modes, output_reconstruction, &
       output_control, output_value, debug, &
       mode_output_precision, mode_output_format, mode_file_name, &
       recon_output_precision, recon_output_format, recon_file_name)
    class(POD_state_recover_t), intent(inout), target :: this
    class(case_t), target, intent(inout) :: neko_case
    integer, intent(in) :: i_stream, n_modes
    character(len=*), intent(in) :: dtype
    logical, intent(in) :: write_modes
    logical, intent(in) :: output_reconstruction
    character(len=*), intent(in) :: output_control
    real(kind=rp), intent(in) :: output_value
    logical, intent(in), optional :: debug
    integer, intent(in), optional :: mode_output_precision
    character(len=*), intent(in), optional :: mode_output_format
    character(len=*), intent(in), optional :: mode_file_name
    integer, intent(in), optional :: recon_output_precision
    character(len=*), intent(in), optional :: recon_output_format
    character(len=*), intent(in), optional :: recon_file_name
    integer :: i, world_size, ierr
    character(len=80) :: str
    character(len=256) :: msg
    character(len=:), allocatable :: restart_file
    logical :: found

    call this%free()

    if (i_stream .lt. 1) then
       write(msg, '(A,I0)') &
            "state_recovery.i_stream must be at least 1, got ", i_stream
       call neko_error(trim(msg))
    end if
    if (n_modes .lt. 1) then
       write(msg, '(A,I0)') &
            "state_recovery.n_modes must be at least 1, got ", n_modes
       call neko_error(trim(msg))
    end if

    ! The start state is streamed below, before any forward run reads a
    ! restart file, so the snapshot at time 0 would not be the state a
    ! restarted run starts from.
    call neko_case%params%get('case.restart_file', restart_file, found)
    if (found) then
       if (len_trim(restart_file) .gt. 0) then
          call neko_error("POD state recovery does not support a restart " // &
               "from case.restart_file: the start state is streamed " // &
               "before the restart file is read.")
       end if
    end if

    this%neko_case => neko_case
    this%i_stream = i_stream
    this%n_modes = n_modes
    this%dtype = adjustl(dtype)
    this%write_modes = write_modes
    this%output_reconstruction = output_reconstruction
    this%coef => neko_case%fluid%c_Xh

    this%include_scalar = allocated(neko_case%scalars)

    if (present(mode_output_precision)) then
       if (mode_output_precision .ne. sp .and. &
            mode_output_precision .ne. dp) then
          call neko_error('mode_output_precision must be either sp or dp')
       end if
       this%mode_output_precision = mode_output_precision
    end if
    if (present(mode_output_format)) then
       this%mode_output_format = trim(mode_output_format)
    end if
    if (present(mode_file_name)) then
       this%mode_file_name = trim(mode_file_name)
    end if
    if (present(recon_output_precision)) then
       if (recon_output_precision .ne. sp .and. &
            recon_output_precision .ne. dp) then
          call neko_error('recon_output_precision must be either sp or dp')
       end if
       this%recon_output_precision = recon_output_precision
    end if
    if (present(recon_output_format)) then
       this%recon_output_format = trim(recon_output_format)
    end if
    if (present(recon_file_name)) then
       this%recon_file_name = trim(recon_file_name)
    end if

    ! The Python driver always streams the modes back in double precision
    ! (pySEMTools defines the return variable from a double), whatever dtype
    ! says, so the modes can only be received into a double-precision build.
    select case (trim(lower_string(this%dtype)))
    case ('single')
       call neko_error("POD dtype single is not supported: the Python " // &
            "driver streams the modes back in double precision.")
    case ('double')
       if (rp .ne. dp) then
          call neko_error("POD state recovery needs a double-precision " // &
               "build of Neko.")
       end if
    case default
       call neko_error("Unsupported POD dtype: " // trim(this%dtype))
    end select

    if (this%include_scalar) then
       if (size(neko_case%scalars%scalar_fields) .ne. 1) then
          call neko_error('POD scalar recovery currently supports ' // &
               'exactly one scalar.')
       end if
       this%s => neko_case%scalars%scalar_fields(1)%scalar%s
       this%s_lag => neko_case%scalars%scalar_fields(1)%scalar%slag%lf(1)
       this%n_flds = 4
    end if

    ! The Python driver must run in the same launch, outside Neko's
    ! communicator. A Neko built with ADIOS2 splits it off at start-up; one
    ! built without keeps the whole launch, and the streams would then wait
    ! for a peer that cannot connect.
    call MPI_Comm_size(MPI_COMM_WORLD, world_size, ierr)
    if (world_size .le. global_pe_size) then
       call neko_error("POD state recovery needs the Python POD driver " // &
            "in the same MPI launch, outside Neko's communicator. Neko's " // &
            "communicator spans the whole launch: either the driver was " // &
            "not launched or Neko was built without ADIOS2.")
    end if

    allocate(this%u_modes(this%n_modes))
    allocate(this%v_modes(this%n_modes))
    allocate(this%w_modes(this%n_modes))
    if (this%include_scalar) allocate(this%s_modes(this%n_modes))

    do i = 1, this%n_modes
       write(str, '(A,I0)') "u_mode_", i
       call this%u_modes(i)%init(this%coef%dof, trim(str))

       write(str, '(A,I0)') "v_mode_", i
       call this%v_modes(i)%init(this%coef%dof, trim(str))

       write(str, '(A,I0)') "w_mode_", i
       call this%w_modes(i)%init(this%coef%dof, trim(str))

       if (this%include_scalar) then
          write(str, '(A,I0)') "s_mode_", i
          call this%s_modes(i)%init(this%s%dof, trim(str))
       end if
    end do

    if (this%output_reconstruction) then
       call this%recon_output%init(trim(this%recon_file_name), this%n_flds, &
            precision = this%recon_output_precision, &
            path = trim(neko_case%output_directory), &
            format = trim(this%recon_output_format))
       call this%recon_output%fields%assign_to_field(1, neko_case%fluid%u)
       call this%recon_output%fields%assign_to_field(2, neko_case%fluid%v)
       call this%recon_output%fields%assign_to_field(3, neko_case%fluid%w)
       if (this%include_scalar) then
          call this%recon_output%fields%assign_to_field(4, this%s)
       end if

       this%recon_output_control = trim(lower_string(output_control))
       this%recon_output_value = output_value

       select case (this%recon_output_control)
       case ('org')
          this%recon_output_control = 'nsamples'
          if (output_value .gt. 0.0_rp) then
             this%recon_time_interval = (neko_case%time%end_time - &
                  neko_case%time%start_time) / output_value
          end if
       case ('nsamples')
          if (output_value .gt. 0.0_rp) then
             this%recon_time_interval = (neko_case%time%end_time - &
                  neko_case%time%start_time) / output_value
          end if
       case ('simulationtime')
          this%recon_time_interval = output_value
       case ('tsteps')
          this%recon_nsteps = int(output_value)
       case ('never')
       case default
          write(msg, '(A,A)') &
               'Unsupported output_control for reconstruction: ', &
               trim(output_control)
          call neko_error(trim(msg))
       end select
    end if

    call this%a_interp%init(this%n_modes)
    call this%csv_reader%init('pod_time_coeffs.csv')

    ! Single lifetime streamer: init once, keep open
    call this%dstream%init(this%coef)
    this%streamer_open = .true.

    ! Send mesh once
    call this%dstream%stream(this%coef%dof%x%x)
    call this%dstream%stream(this%coef%dof%y%x)
    call this%dstream%stream(this%coef%dof%z%x)

    ! Stream the initial condition before the forward time loop begins.
    call POD_state_recover_stream_fields(this, neko_case)

    ! Control init for root-to-root MPI coordination with Python.
    if (present(debug)) then
       this%ctrl%debug = debug
    end if
    call this%ctrl%init()

    ! Fire an init tick (python might miss it; harmless)
    call this%ctrl%send(MODE_IDLE, PHASE_INIT, 0_i4, 0.0_dp)
    call this%set_n_timesteps(0)

    this%enabled = .true.

  end subroutine POD_state_recover_init_from_components


  !> Release POD state recovery resources and reset to the defaults.
  !! @details Safe before `init` and when called twice. STOP is sent and the
  !! streams are closed only if they were opened.
  !! @param[inout] this POD state recovery instance.
  subroutine POD_state_recover_free(this)
    class(POD_state_recover_t), intent(inout) :: this
    integer :: i

    if (this%ctrl%inited .and. this%streamer_open) then
       call this%ctrl%send(MODE_STOP, PHASE_ADJ_DONE, 0_i4, 0.0_dp)
    end if

    if (allocated(this%u_modes)) then
       do i = 1, size(this%u_modes); call this%u_modes(i)%free(); end do
       deallocate(this%u_modes)
    end if
    if (allocated(this%v_modes)) then
       do i = 1, size(this%v_modes); call this%v_modes(i)%free(); end do
       deallocate(this%v_modes)
    end if
    if (allocated(this%w_modes)) then
       do i = 1, size(this%w_modes); call this%w_modes(i)%free(); end do
       deallocate(this%w_modes)
    end if
    if (allocated(this%s_modes)) then
       do i = 1, size(this%s_modes); call this%s_modes(i)%free(); end do
       deallocate(this%s_modes)
    end if

    call this%recon_output%free()
    if (this%streamer_open) then
       call this%dstream%free()
       this%streamer_open = .false.
    end if
    call this%csv_reader%free()
    call this%time_coefs%free()
    call this%a_interp%free()
    nullify(this%coef)
    nullify(this%neko_case)
    nullify(this%s)
    nullify(this%s_lag)

    call this%ctrl%free()

    this%enabled = .false.
    this%i_stream = 0
    this%n_modes = 0
    this%n_flds = 3
    this%pod_tstep = 0
    this%run_start_time = 0.0_dp
    this%include_scalar = .false.
    this%dtype = "double"
    this%mode_output_precision = sp
    this%mode_output_format = 'fld'
    this%mode_file_name = 'POD_modes'
    this%write_modes = .false.
    this%output_reconstruction = .false.
    this%recon_output_precision = sp
    this%recon_output_format = 'fld'
    this%recon_file_name = 'pod_reconstruction'
    this%recon_output_control = 'never'
    this%recon_output_value = 0.0_rp
    this%recon_time_interval = 0.0_rp
    this%recon_nsteps = 0
    this%have_received_modes = .false.
    this%adjoint_started = .false.
    this%adj_running_sent = .false.
    call this%set_n_timesteps(0)
  end subroutine POD_state_recover_free


  !> Reset POD state recovery to initial control state.
  !! @param[inout] this POD state recovery instance.
  subroutine POD_state_recover_reset(this)
    class(POD_state_recover_t), intent(inout) :: this
    integer :: i

    if (.not. this%enabled) return

    ! If we were in adjoint previously, emit ADJ_DONE once on reset
    if (this%ctrl%inited .and. this%adjoint_started) then
       call this%ctrl%send(MODE_ADJOINT, PHASE_ADJ_DONE, 0_i4, 0.0_dp)
    end if

    this%have_received_modes = .false.
    this%adjoint_started = .false.
    this%adj_running_sent = .false.
    this%pod_tstep = 0
    this%run_start_time = 0.0_dp

    call this%set_n_timesteps(0)

    do i = 1, this%n_modes
       call field_rzero(this%u_modes(i))
       call field_rzero(this%v_modes(i))
       call field_rzero(this%w_modes(i))
       if (this%include_scalar) call field_rzero(this%s_modes(i))
    end do

  end subroutine POD_state_recover_reset

  !> Stream the current velocity, and the scalar if any, to Python.
  !! @param[inout] this POD state recovery instance.
  !! @param[inout] neko_case Case holding the fields.
  subroutine POD_state_recover_stream_fields(this, neko_case)
    class(POD_state_recover_t), intent(inout) :: this
    class(case_t), intent(inout) :: neko_case
    type(field_t), pointer :: u, v, w
    integer :: n

    u => neko_case%fluid%u
    v => neko_case%fluid%v
    w => neko_case%fluid%w
    n = u%dof%size()

    if (NEKO_BCKND_DEVICE .eq. 1) then
       call device_memcpy(u%x, u%x_d, n, DEVICE_TO_HOST, sync = .true.)
       call device_memcpy(v%x, v%x_d, n, DEVICE_TO_HOST, sync = .true.)
       call device_memcpy(w%x, w%x_d, n, DEVICE_TO_HOST, sync = .true.)
       if (this%include_scalar) then
          call device_memcpy(this%s%x, this%s%x_d, n, DEVICE_TO_HOST, &
               sync = .true.)
       end if
    end if

    call this%dstream%stream(u%x)
    call this%dstream%stream(v%x)
    call this%dstream%stream(w%x)
    if (this%include_scalar) call this%dstream%stream(this%s%x)
  end subroutine POD_state_recover_stream_fields


  !> Stream forward state for POD updates.
  !! @param[inout] this POD state recovery instance.
  subroutine POD_state_recover_save(this)
    class(POD_state_recover_t), intent(inout) :: this
    class(case_t), pointer :: neko_case
    if (.not. this%enabled) return
    if (.not. associated(this%neko_case)) then
       call neko_error('POD state recovery is not associated with a case.')
    end if
    neko_case => this%neko_case

    this%pod_tstep = this%pod_tstep + 1
    ! The run started one step before the first save
    if (this%pod_tstep .eq. 1) then
       this%run_start_time = neko_case%time%t - neko_case%time%dt
    end if
    call this%set_n_timesteps(max(this%get_n_timesteps(), this%pod_tstep))
    if (mod(this%pod_tstep, this%i_stream) .ne. 0) return

    call neko_log%message(" ")
    call neko_log%message("----------------")
    call neko_log%message("Streaming fields")
    call neko_log%message("----------------")
    call neko_log%message(" ")

    call profiler_start_region("POD save")

    ! The time of the snapshot is counted in steps from the start of the
    ! run, like the time restore() interpolates the coefficients at.
    if (this%ctrl%inited) then
       call this%ctrl%send(MODE_FORWARD, PHASE_FWD_RUNNING, &
            int(this%pod_tstep, i4), &
            real(this%pod_tstep, dp) * neko_case%time%dt)
    end if

    call POD_state_recover_stream_fields(this, neko_case)

    call profiler_end_region("POD save")
  end subroutine POD_state_recover_save


  !> Reconstruct and restore state from POD during adjoint.
  !! @details Restores the velocity and the scalar of state `tstep`, and,
  !! as the first lag of the scalar, the scalar of state `tstep - 1`, which
  !! the unsteady adjoint reads. State 0 is the case's initial condition;
  !! runs restarted from case.restart_file are rejected at init.
  !! @param[inout] this POD state recovery instance.
  !! @param[in] tstep Forward-state index to restore, in [1, n_timesteps].
  subroutine POD_state_recover_restore(this, tstep)
    class(POD_state_recover_t), intent(inout) :: this
    integer, intent(in) :: tstep
    class(case_t), pointer :: neko_case
    type(time_state_t) :: time
    type(time_state_t) :: time_out
    real(kind=rp) :: t_pod
    character(len=256) :: msg

    if (.not. this%enabled) return
    if (.not. associated(this%neko_case)) then
       call neko_error('POD state recovery is not associated with a case.')
    end if
    neko_case => this%neko_case

    if (tstep .lt. 1 .or. tstep .gt. this%get_n_timesteps()) then
       write(msg, '(A,I0,A,I0,A)') "Requested timestep ", tstep, &
            " is out of range [1, ", this%get_n_timesteps(), "]"
       call neko_error(trim(msg))
    end if

    time = neko_case%time
    time%tstep = tstep
    time%t = this%run_start_time + real(tstep, dp) * neko_case%time%dt

    ! First restore() call is the phase boundary forward->adjoint
    if (.not. this%have_received_modes) then
       call POD_state_recover_receive_modes(this, time)
    end if

    ! Emit ADJ_RUNNING only once (avoid flooding SST)
    if (this%ctrl%inited .and. .not. this%adj_running_sent) then
       call this%ctrl%send(MODE_ADJOINT, PHASE_ADJ_RUNNING, &
            int(time%tstep, i4), time%t)
       this%adj_running_sent = .true.
    end if

    call profiler_start_region("POD restore")
    t_pod = real(real(tstep, dp) * neko_case%time%dt, rp)
    call interpolate_time_coeffs_vec(this%a_interp, this%time_coefs, t_pod)
    call reconstruct_from_coeffs(this, neko_case, this%a_interp)
    if (this%include_scalar) then
       t_pod = real(real(tstep - 1, dp) * neko_case%time%dt, rp)
       call interpolate_time_coeffs_vec(this%a_interp, this%time_coefs, t_pod)
       call reconstruct_scalar_lag(this, this%a_interp)
    end if
    if (this%output_reconstruction) then
       if (recon_should_output(this, time, time_out)) then
          call this%recon_output%sample(time_out%t)
       end if
    end if
    call profiler_end_region("POD restore")
  end subroutine POD_state_recover_restore

  !> Receive POD modes at the forward-to-adjoint boundary.
  !! @param[inout] this POD state recovery instance.
  !! @param[in] time Target time state.
  subroutine POD_state_recover_receive_modes(this, time)
    class(POD_state_recover_t), intent(inout) :: this
    type(time_state_t), intent(in) :: time
    integer :: i, ierr, nrows, ncols, n, n_expected
    integer :: table_shape(2)
    integer(i4) :: mode_cmd, phase_cmd
    character(len=256) :: msg

    call profiler_start_region("POD receive modes")

    if (this%ctrl%inited) then
       call this%ctrl%send(MODE_FORWARD, PHASE_FWD_DONE, &
            int(time%tstep, i4), time%t)

       mode_cmd = MODE_FORWARD
       phase_cmd = PHASE_FWD_DONE

       ! BLOCK until Python says "go adjoint"
       call this%ctrl%receive(mode_cmd, phase_cmd)

       if (mode_cmd .ne. MODE_ADJOINT) then
          call neko_error('Expected MODE_ADJOINT from Python at ' // &
               'forward-to-adjoint boundary.')
       end if
    end if

    this%adjoint_started = .true.

    ! Receive modes (Python streams after sending cmd)
    do i = 1, this%n_modes
       call this%dstream%recieve(this%u_modes(i)%x)
       call this%dstream%recieve(this%v_modes(i)%x)
       call this%dstream%recieve(this%w_modes(i)%x)
       if (this%include_scalar) then
          call this%dstream%recieve(this%s_modes(i)%x)
       end if
    end do

    ! Move modes back to GPU
    n = this%u_modes(1)%dof%size()
    if (NEKO_BCKND_DEVICE .eq. 1) then
       do i = 1, this%n_modes
          call device_memcpy(this%u_modes(i)%x, this%u_modes(i)%x_d, n, &
               HOST_TO_DEVICE, sync = .true.)
          call device_memcpy(this%v_modes(i)%x, this%v_modes(i)%x_d, n, &
               HOST_TO_DEVICE, sync = .true.)
          call device_memcpy(this%w_modes(i)%x, this%w_modes(i)%x_d, n, &
               HOST_TO_DEVICE, sync = .true.)
          if (this%include_scalar) then
             call device_memcpy(this%s_modes(i)%x, this%s_modes(i)%x_d, &
                  n, HOST_TO_DEVICE, sync = .true.)
          end if
       end do
    end if

    ! Check the shape of the table on the root, which alone reads it: a
    ! header, then one row per snapshot (the initial condition and every
    ! i_stream-th state) of the time and one coefficient per mode.
    table_shape = 0
    if (pe_rank .eq. 0) then
       call csv_file_shape(trim(this%csv_reader%get_fname()), &
            table_shape(1), table_shape(2))
    end if
    call MPI_Bcast(table_shape, 2, MPI_INTEGER, 0, neko_comm, ierr)
    nrows = table_shape(1) - 1
    ncols = 1 + this%n_modes
    n_expected = 1 + this%get_n_timesteps() / this%i_stream
    if (nrows .lt. 1) then
       call neko_error("The POD time coefficient table " // &
            trim(this%csv_reader%get_fname()) // " has no rows.")
    end if
    if (table_shape(2) .ne. ncols) then
       write(msg, '(A,I0,A,I0,A)') "The POD time coefficient table has ", &
            table_shape(2), " columns, expected ", ncols, &
            " (the time and n_modes coefficients)"
       call neko_error(trim(msg))
    end if
    if (nrows .ne. n_expected) then
       write(msg, '(A,I0,A,I0,A)') "The POD time coefficient table has ", &
            nrows, " rows, expected ", n_expected, ": one per snapshot"
       call neko_error(trim(msg))
    end if

    call this%time_coefs%init(nrows, ncols)
    call this%csv_reader%read(this%time_coefs)

    call MPI_Allreduce(MPI_IN_PLACE, this%time_coefs%x, &
         this%time_coefs%size(), mpi_real_precision, MPI_SUM, &
         neko_comm, ierr)

    this%have_received_modes = .true.
    call profiler_end_region("POD receive modes")
  end subroutine POD_state_recover_receive_modes

  !> Whether to write the reconstructed state, and at which time.
  !! @param[in] this POD state recovery instance.
  !! @param[in] time Time state of the restored state.
  !! @param[out] time_out Time state to write the output at.
  !! @return Whether to write the reconstructed state.
  logical function recon_should_output(this, time, time_out)
    class(POD_state_recover_t), intent(in) :: this
    type(time_state_t), intent(in) :: time
    type(time_state_t), intent(out) :: time_out
    real(kind=rp) :: t_rel, tol, interval

    recon_should_output = .false.
    time_out = time

    select case (this%recon_output_control)
    case ('tsteps')
       if (this%recon_nsteps .gt. 0) then
          recon_should_output = mod(time%tstep, this%recon_nsteps) .eq. 0
       end if
    case ('simulationtime', 'nsamples')
       interval = this%recon_time_interval
       if (interval .gt. 0.0_rp) then
          t_rel = real(time_out%t - time%start_time, rp)
          tol = 0.1_rp * real(abs(time%dt), rp)
          recon_should_output = abs(t_rel - nint(t_rel / interval) * interval) &
               .le. tol
       end if
    case ('never')
       recon_should_output = .false.
    case default
       recon_should_output = .false.
    end select
  end function recon_should_output

  !> Convert a precision name to a kind.
  !! @param str Precision name: sp, dp, single or double.
  !! @param name Name of the option, for the error message.
  !! @return The kind, sp or dp.
  integer function precision_from_string(str, name) result(precision)
    character(len=*), intent(in) :: str
    character(len=*), intent(in) :: name

    select case (trim(lower_string(str)))
    case ('sp', 'single')
       precision = sp
    case ('dp', 'double')
       precision = dp
    case default
       call neko_error('Invalid ' // trim(name) // '. Expected ''sp'', ' // &
            '''dp'', ''single'', or ''double''.')
    end select
  end function precision_from_string

  !> Convert a string to lower case.
  !! @param str String to convert.
  !! @return The string in lower case.
  pure function lower_string(str) result(out)
    character(len=*), intent(in) :: str
    character(len=len(str)) :: out
    integer :: i, c

    do i = 1, len(str)
       c = iachar(str(i:i))
       if (c .ge. iachar('A') .and. c .le. iachar('Z')) then
          out(i:i) = achar(c + 32)
       else
          out(i:i) = str(i:i)
       end if
    end do
  end function lower_string


  !> Count the lines of a csv file and the columns of its first line.
  !! @param fname Name of the file.
  !! @param n_lines Number of lines.
  !! @param n_cols Number of comma-separated columns in the first line, 0
  !! for an empty file.
  subroutine csv_file_shape(fname, n_lines, n_cols)
    character(len=*), intent(in) :: fname
    integer, intent(out) :: n_lines, n_cols
    character(len=256) :: chunk
    integer :: ierr, file_unit, n_read, i

    n_lines = 0
    n_cols = 0

    open(file = fname, status = 'old', action = 'read', &
         newunit = file_unit, iostat = ierr)
    if (ierr .ne. 0) then
       call neko_error("Error opening " // fname)
    end if

    ! The first line can be longer than any fixed buffer, so it is read in
    ! chunks until the end of the record
    do
       read(file_unit, '(A)', advance = 'no', size = n_read, &
            iostat = ierr) chunk
       do i = 1, n_read
          if (chunk(i:i) .eq. ',') n_cols = n_cols + 1
       end do
       if (ierr .ne. 0) exit
    end do

    if (ierr .eq. iostat_eor) then
       n_lines = 1
       n_cols = n_cols + 1
       do
          read(file_unit, *, iostat = ierr)
          if (ierr .ne. 0) exit
          n_lines = n_lines + 1
       end do
    else if (ierr .eq. iostat_end) then
       n_cols = 0
    else
       call neko_error("Error reading " // fname)
    end if

    close(unit = file_unit)
  end subroutine csv_file_shape


  !> Find the rows of the coefficient table bracketing a time.
  !! @param i0 Row at or before the time.
  !! @param i1 Row after `i0`.
  !! @param time_coefs Coefficient table, time in the first column, strictly
  !! increasing, at least two rows.
  !! @param tq Time to bracket.
  subroutine find_bracket_time(i0, i1, time_coefs, tq)
    integer, intent(out) :: i0, i1
    type(matrix_t), intent(in) :: time_coefs
    real(kind=rp), intent(in) :: tq
    integer :: lo, hi, mid
    real(kind=rp) :: tm

    lo = 1
    hi = time_coefs%get_nrows()

    do while (hi - lo .gt. 1)
       mid = (lo + hi) / 2
       tm = time_coefs%x(mid, 1)
       if (tm .le. tq) then
          lo = mid
       else
          hi = mid
       end if
    end do

    i0 = lo
    i1 = lo + 1
  end subroutine find_bracket_time


  !> Interpolate the time coefficients linearly at a time.
  !! @details Outside the table the first or last row is used.
  !! @param a_out Interpolated coefficients, one per mode.
  !! @param time_coefs Coefficient table, time in the first column.
  !! @param tq Time to interpolate at, counted like the first column.
  subroutine interpolate_time_coeffs_vec(a_out, time_coefs, tq)
    type(vector_t), intent(inout) :: a_out
    type(matrix_t), intent(in) :: time_coefs
    real(kind=rp), intent(in) :: tq
    integer :: nrows, ncols, j, i0, i1
    real(kind=rp) :: t0, t1, w

    nrows = time_coefs%get_nrows()
    ncols = time_coefs%get_ncols()

    if (ncols .lt. 2) then
       call neko_error("time_coefs must have (t + coeffs) columns")
    end if
    if (size(a_out%x) .ne. ncols-1) call neko_error("a_out wrong size")

    if (tq .le. time_coefs%x(1,1)) then
       do j = 1, ncols-1
          a_out%x(j) = time_coefs%x(1, j+1)
       end do
       return
    end if

    if (tq .ge. time_coefs%x(nrows,1)) then
       do j = 1, ncols-1
          a_out%x(j) = time_coefs%x(nrows, j+1)
       end do
       return
    end if

    call find_bracket_time(i0, i1, time_coefs, tq)
    t0 = time_coefs%x(i0,1)
    t1 = time_coefs%x(i1,1)

    if (abs(t1 - t0) .lt. tiny(1.0_rp)) then
       w = 0.0_rp
    else
       w = (tq - t0) / (t1 - t0)
    end if

    do j = 1, ncols-1
       a_out%x(j) = (1.0_rp - w) * time_coefs%x(i0, j+1) + &
            w * time_coefs%x(i1, j+1)
    end do
  end subroutine interpolate_time_coeffs_vec


  !> Rebuild the velocity, and the scalar if any, from the POD modes.
  !! @param[inout] this POD state recovery instance.
  !! @param[inout] neko_case Case holding the fields.
  !! @param[in] a Time coefficient of each mode.
  subroutine reconstruct_from_coeffs(this, neko_case, a)
    class(POD_state_recover_t), intent(inout) :: this
    class(case_t), intent(inout) :: neko_case
    type(vector_t), intent(in) :: a
    integer :: j
    type(field_t), pointer :: u, v, w

    u => neko_case%fluid%u
    v => neko_case%fluid%v
    w => neko_case%fluid%w

    call field_rzero(u)
    call field_rzero(v)
    call field_rzero(w)
    if (this%include_scalar) call field_rzero(this%s)

    do j = 1, this%n_modes
       call field_add2s2(u, this%u_modes(j), a%x(j))
       call field_add2s2(v, this%v_modes(j), a%x(j))
       call field_add2s2(w, this%w_modes(j), a%x(j))
       if (this%include_scalar) then
          call field_add2s2(this%s, this%s_modes(j), a%x(j))
       end if
    end do
  end subroutine reconstruct_from_coeffs


  !> Rebuild the first lag of the scalar from the scalar POD modes.
  !! @details Like the fields above, only the device copy is written on a
  !! device backend.
  !! @param[inout] this POD state recovery instance.
  !! @param[in] a Time coefficient of each mode at the previous state.
  subroutine reconstruct_scalar_lag(this, a)
    class(POD_state_recover_t), intent(inout) :: this
    type(vector_t), intent(in) :: a
    integer :: j

    call field_rzero(this%s_lag)
    do j = 1, this%n_modes
       call field_add2s2(this%s_lag, this%s_modes(j), a%x(j))
    end do
  end subroutine reconstruct_scalar_lag

end module simulation_POD_state_recover
