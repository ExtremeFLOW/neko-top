!> @file density_tester_user.f90
!! User material properties routine for the density check driver,
!! density_tester.f90. It sets a uniform density, except in the one phase of
!! the run the driver asks to vary it in, where it raises the density at one
!! point.
module density_tester_user
  use num_types, only: rp
  use field, only: field_t
  use field_list, only: field_list_t
  use field_math, only: field_cfill
  use time_state, only: time_state_t
  use user_intf, only: user_t
  use neko_config, only: NEKO_BCKND_DEVICE
  use device, only: device_memcpy, HOST_TO_DEVICE
  use comm, only: pe_rank
  implicit none
  private

  !> The phases of a run: the setup, the forward run and the adjoint run.
  integer, parameter, public :: PHASE_SETUP = 0, PHASE_FORWARD = 1, &
       PHASE_ADJOINT = 2
  !> A phase no run reaches, to keep the density uniform throughout.
  integer, parameter, public :: PHASE_NONE = -1

  !> The phase the run is in, set by the driver.
  integer, public :: phase = PHASE_SETUP
  !> The phase in which the density varies in space.
  integer, public :: varying_phase = PHASE_NONE

  !> The uniform density and the dynamic viscosity, which give Re = 100.
  real(kind=rp), parameter :: rho_val = 2.5_rp
  real(kind=rp), parameter :: mu_val = 0.025_rp

  public :: density_tester_user_setup

contains

  !> Register the material properties routine on a case's `user_t`.
  !! @param user The user interface to populate.
  subroutine density_tester_user_setup(user)
    type(user_t), intent(inout) :: user

    user%material_properties => material_properties
  end subroutine density_tester_user_setup

  !> Set the density and the dynamic viscosity of the fluid and of the
  !! adjoint fluid, which come first and second in the list.
  !! @param scheme_name The name of the scheme.
  !! @param properties The material properties.
  !! @param time The time state.
  subroutine material_properties(scheme_name, properties, time)
    character(len=*), intent(in) :: scheme_name
    type(field_list_t), intent(inout) :: properties
    type(time_state_t), intent(in) :: time
    type(field_t), pointer :: rho, mu

    rho => properties%get_by_index(1)
    mu => properties%get_by_index(2)

    call field_cfill(mu, mu_val)

    if (phase .eq. varying_phase) then
       ! Ten per cent more at one point of the first rank
       rho%x = rho_val
       if (pe_rank .eq. 0) rho%x(1, 1, 1, 1) = 1.1_rp * rho_val
       if (NEKO_BCKND_DEVICE .eq. 1) then
          call device_memcpy(rho%x, rho%x_d, rho%size(), HOST_TO_DEVICE, &
               .true.)
       end if
    else
       call field_cfill(rho, rho_val)
    end if
  end subroutine material_properties

end module density_tester_user
