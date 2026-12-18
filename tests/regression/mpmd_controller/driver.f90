program mpmd_controller_driver
  use num_types, only: i4, dp
  use neko, only: neko_finalize, neko_init
  use neko_ctrl_mod, only: MODE_ADJOINT, MODE_FORWARD, PHASE_ADJ_RUNNING, &
       PHASE_FWD_DONE, ctrl_stream_t
  implicit none

  type(ctrl_stream_t) :: controller
  integer(i4) :: mode_cmd
  integer(i4) :: phase_cmd

  call neko_init()
  call controller%init()
  call controller%send(MODE_FORWARD, PHASE_FWD_DONE, 7_i4, 1.25_dp)

  mode_cmd = 0_i4
  phase_cmd = 0_i4
  call controller%receive(mode_cmd, phase_cmd)

  if (mode_cmd /= MODE_ADJOINT .or. phase_cmd /= PHASE_ADJ_RUNNING) then
     error stop 'Unexpected command from Python MPMD controller peer.'
  end if

  call controller%free()
  call neko_finalize()
end program mpmd_controller_driver
