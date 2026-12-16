!> @file density_tester.f90
!! Driver checking that a density which varies in space stops a run that
!! builds an adjoint, at the setup, in the forward run or in the adjoint run,
!! wherever it starts to vary, and that a uniform density set by a user
!! routine does not.
!!
!! Arguments: the case file, then the phase the density varies in: `none`,
!! `setup`, `forward` or `adjoint`. The density is uniform in every other
!! phase, so each varying phase is caught only by the check made there. The
!! run logs "The density was accepted" and exits with status 0 if no check
!! stopped it.
program density_tester

  use simulation_m, only: simulation_t
  use neko, only: neko_init, neko_finalize
  use json_module, only: json_file
  use json_utils_ext, only: json_read_file
  use utils, only: neko_error
  use neko_top, only: neko_top_register_types
  use logger, only: neko_log
  use density_tester_user, only: density_tester_user_setup, phase, &
       varying_phase, PHASE_NONE, PHASE_SETUP, PHASE_FORWARD, PHASE_ADJOINT
  implicit none

  integer :: argc
  character(len=256) :: parameter_file, varying_arg
  type(json_file) :: parameters
  type(simulation_t) :: sim

  call neko_init()
  call neko_top_register_types()

  argc = command_argument_count()
  if (argc .lt. 2) then
     call neko_error('Usage: density_tester_bin CASE ' // &
          'none|setup|forward|adjoint')
  end if
  call get_command_argument(1, parameter_file)
  call get_command_argument(2, varying_arg)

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

  parameters = json_read_file(trim(parameter_file))

  ! The routine must be registered before the case is built
  call density_tester_user_setup(sim%neko_case%user)

  phase = PHASE_SETUP
  call sim%init(parameters)
  phase = PHASE_FORWARD
  call sim%run_forward()
  phase = PHASE_ADJOINT
  call sim%run_backward()

  call neko_log%message('The density was accepted')

  call sim%free()
  call neko_finalize()

end program density_tester
