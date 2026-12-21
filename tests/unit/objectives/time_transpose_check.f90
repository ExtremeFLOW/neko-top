!> @file time_transpose_check.f90
!! The check of the time transpose in effect, shared by the adjoint step
!! tests `adjoint_sample_steps` and `adjoint_step_time`, whose reverse twins
!! run the same binaries on a copy of the case.
module time_transpose_check
  use simulation_m, only: simulation_t
  use logger, only: neko_log, LOG_SIZE
  implicit none
  private

  public :: check_time_transpose

contains

  !> Check that the adjoint ran with the time transpose the environment
  !! variable `TIME_TRANSPOSE` names, `exact` if it is not set, as the
  !! reverse twin of a test, run on a copy of the case, must replay the
  !! time scheme in reverse.
  !! @param sim The simulation.
  !! @param mismatch The failure to record, blank if the transpose is the
  !! expected one.
  subroutine check_time_transpose(sim, mismatch)
    type(simulation_t), intent(in) :: sim
    character(len=*), intent(out) :: mismatch
    character(len=16) :: expected, actual
    character(len=LOG_SIZE) :: log_buf
    integer :: status

    call get_environment_variable('TIME_TRANSPOSE', expected, status = status)
    if (status .ne. 0) expected = 'exact'
    actual = merge('exact  ', 'reverse', sim%exact_adjoint)
    write(log_buf, '(A,A,A,L1,A)') 'Time transpose: ', trim(actual), &
         ' (exact_adjoint = ', sim%exact_adjoint, ')'
    call neko_log%message(log_buf)
    mismatch = ''
    if (trim(actual) .ne. trim(expected)) then
       write(mismatch, '(A,A,A,A)') 'The adjoint ran with time transpose ', &
            trim(actual), ' instead of ', trim(expected)
    end if
  end subroutine check_time_transpose

end module time_transpose_check
