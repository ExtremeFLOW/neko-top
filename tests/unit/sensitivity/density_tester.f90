!> @file density_tester.f90
!! Driver checking that a density which varies in space stops a run that
!! builds an adjoint, at the setup, in the forward run or in the adjoint run,
!! wherever it starts to vary, and that a uniform density set by a user
!! routine does not.
!!
!! Arguments: the case file, then the phase the density varies in: `none`,
!! `setup`, `forward` or `adjoint`. The density is uniform in every other
!! phase, so each varying phase is caught only by the check made there.
!! Optionally, the user routine that makes it vary: `material_properties`
!! (the default), `initialize` or `preprocess`, and the run to drive:
!! `simulation` (the default), the forward and adjoint runs of
!! `simulation_t`, or `problem`, which evaluates the problem of the case file
!! and its sensitivity, as the optimizer does.
!!
!! The run prints "Density tester: forward run" and "Density tester: adjoint
!! run" to the standard output when it starts each run, so a test can tell
!! in which phase it stopped. It logs "The density was accepted" and exits
!! with status 0 if no check stopped it.
program density_tester

  use simulation_m, only: simulation_t
  use brinkman_design, only: brinkman_design_t
  use problem, only: problem_t
  use neko, only: neko_init, neko_finalize
  use json_module, only: json_file
  use json_utils, only: json_get
  use json_utils_ext, only: json_read_file
  use utils, only: neko_error
  use neko_top, only: neko_top_register_types
  use logger, only: neko_log
  use comm, only: pe_rank
  use num_types, only: dp
  use iso_fortran_env, only: output_unit
  use density_tester_user, only: density_tester_user_setup, phase, &
       varying_phase, varying_source, PHASE_NONE, PHASE_SETUP, &
       PHASE_FORWARD, PHASE_ADJOINT, SOURCE_MATERIAL_PROPERTIES, &
       SOURCE_INITIALIZE, SOURCE_PREPROCESS
  implicit none

  integer :: argc
  character(len=256) :: parameter_file, varying_arg, source_arg, driver_arg
  type(json_file) :: parameters, design_parameters
  type(simulation_t) :: sim
  type(brinkman_design_t) :: des
  type(problem_t) :: prob
  logical :: drive_problem, found

  call neko_init()
  call neko_top_register_types()

  argc = command_argument_count()
  if (argc .lt. 2) then
     call neko_error('Usage: density_tester_bin CASE ' // &
          'none|setup|forward|adjoint ' // &
          '[material_properties|initialize|preprocess [simulation|problem]]')
  end if
  call get_command_argument(1, parameter_file)
  call get_command_argument(2, varying_arg)
  source_arg = 'material_properties'
  if (argc .ge. 3) call get_command_argument(3, source_arg)
  driver_arg = 'simulation'
  if (argc .ge. 4) call get_command_argument(4, driver_arg)

  select case (trim(varying_arg))
  case ('none')
     varying_phase = PHASE_NONE
  case ('setup')
     varying_phase = PHASE_SETUP
  case ('forward')
     varying_phase = PHASE_FORWARD
  case ('adjoint')
     varying_phase = PHASE_ADJOINT
  case default
     call neko_error('Unknown phase ' // trim(varying_arg))
  end select

  select case (trim(source_arg))
  case ('material_properties')
     varying_source = SOURCE_MATERIAL_PROPERTIES
  case ('initialize')
     varying_source = SOURCE_INITIALIZE
  case ('preprocess')
     varying_source = SOURCE_PREPROCESS
  case default
     call neko_error('Unknown user routine ' // trim(source_arg))
  end select

  select case (trim(driver_arg))
  case ('simulation')
     drive_problem = .false.
  case ('problem')
     drive_problem = .true.
  case default
     call neko_error('Unknown driver ' // trim(driver_arg))
  end select

  parameters = json_read_file(trim(parameter_file))
  if (drive_problem) then
     ! Five steps are enough, and the checkpoints of each test go to a
     ! directory of their own, apart from the sensitivity test of the case
     call parameters%update('case.time.end_time', 0.005_dp, found)
     call parameters%update('state_recovery.path', 'checkpoints_density_' // &
          trim(varying_arg) // '_' // trim(source_arg) // '/', found)
  end if

  ! The routine must be registered before the case is built
  call density_tester_user_setup(sim%neko_case%user)

  phase = PHASE_SETUP
  call sim%init(parameters)
  if (drive_problem) then
     call json_get(parameters, 'optimization.design', design_parameters)
     call des%init(design_parameters, sim)
     call prob%init(parameters, des, sim)
  end if

  phase = PHASE_FORWARD
  call print_marker('Density tester: forward run')
  if (drive_problem) then
     call prob%compute(des, sim)
  else
     call sim%run_forward()
  end if

  phase = PHASE_ADJOINT
  call print_marker('Density tester: adjoint run')
  if (drive_problem) then
     call prob%compute_sensitivity(des, sim)
  else
     call sim%run_backward()
  end if

  call neko_log%message('The density was accepted')

  if (drive_problem) then
     call prob%free()
     call des%free()
  end if
  call sim%free()
  call neko_finalize()

contains

  !> Print a marker to the standard output, once, for the test to match.
  !! The log may go to a file, so the marker is not logged.
  !! @param marker The marker.
  subroutine print_marker(marker)
    character(len=*), intent(in) :: marker

    if (pe_rank .eq. 0) then
       write(output_unit, '(A)') marker
       flush(output_unit)
    end if
  end subroutine print_marker

end program density_tester
