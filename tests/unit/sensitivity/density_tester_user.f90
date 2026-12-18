!> @file density_tester_user.f90
!! User routines for the density check driver, density_tester.f90. The
!! density is uniform, except in the one phase of the run the driver asks to
!! vary it in, where one of the user routines raises it at one point. The
!! driver also chooses which routine: the material properties routine, the
!! `initialize` hook or the `preprocess` hook. The hooks write the registry
!! field of the fluid density. With `initialize` the material properties
!! routine is also set, and makes the density uniform again in the first
!! step, so only a check made before that step sees it vary. With
!! `preprocess` no material properties routine is set.
module density_tester_user
  use num_types, only: rp
  use field, only: field_t
  use field_list, only: field_list_t
  use field_math, only: field_cfill, field_glmax
  use time_state, only: time_state_t
  use user_intf, only: user_t
  use registry, only: neko_registry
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

  !> The user routines that can make the density vary.
  integer, parameter, public :: SOURCE_MATERIAL_PROPERTIES = 0, &
       SOURCE_INITIALIZE = 1, SOURCE_PREPROCESS = 2

  !> The phase the run is in, set by the driver.
  integer, public :: phase = PHASE_SETUP
  !> The phase in which the density varies in space.
  integer, public :: varying_phase = PHASE_NONE
  !> The user routine that makes the density vary.
  integer, public :: varying_source = SOURCE_MATERIAL_PROPERTIES

  !> The uniform density and the dynamic viscosity, which give Re = 100.
  real(kind=rp), parameter :: rho_val = 2.5_rp
  real(kind=rp), parameter :: mu_val = 0.025_rp

  public :: density_tester_user_setup

contains

  !> Register the user routines on a case's `user_t`, as the module
  !! documentation describes for each varying routine.
  !! @param user The user interface to populate.
  subroutine density_tester_user_setup(user)
    type(user_t), intent(inout) :: user

    select case (varying_source)
    case (SOURCE_MATERIAL_PROPERTIES)
       user%material_properties => material_properties
    case (SOURCE_INITIALIZE)
       user%material_properties => material_properties
       user%initialize => initialize
    case (SOURCE_PREPROCESS)
       user%preprocess => preprocess
    end select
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

    if (phase .eq. varying_phase .and. &
         varying_source .eq. SOURCE_MATERIAL_PROPERTIES) then
       call make_vary(rho, rho_val)
    else
       call field_cfill(rho, rho_val)
    end if
  end subroutine material_properties

  !> Make the fluid density vary in the varying phase, through the
  !! registry, when the run starts.
  !! @param time The time state.
  subroutine initialize(time)
    type(time_state_t), intent(in) :: time

    if (phase .eq. varying_phase) call vary_registry_density()
  end subroutine initialize

  !> Make the fluid density vary in the varying phase, through the
  !! registry, at the start of a time step.
  !! @param time The time state.
  subroutine preprocess(time)
    type(time_state_t), intent(in) :: time

    if (phase .eq. varying_phase) call vary_registry_density()
  end subroutine preprocess

  !> Raise the fluid density, a registry field, at one point.
  subroutine vary_registry_density()
    type(field_t), pointer :: rho

    rho => neko_registry%get_field("fluid_rho")
    call make_vary(rho, field_glmax(rho))
  end subroutine vary_registry_density

  !> Set a density to a value, ten per cent more at one point of the first
  !! rank.
  !! @param rho The density.
  !! @param val The value.
  subroutine make_vary(rho, val)
    type(field_t), intent(inout) :: rho
    real(kind=rp), intent(in) :: val

    rho%x = val
    if (pe_rank .eq. 0) rho%x(1, 1, 1, 1) = 1.1_rp * val
    if (NEKO_BCKND_DEVICE .eq. 1) then
       call device_memcpy(rho%x, rho%x_d, rho%size(), HOST_TO_DEVICE, &
            .true.)
    end if
  end subroutine make_vary

end module density_tester_user
