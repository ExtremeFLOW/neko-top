!> The user module of the Borrvall-Petersson validation example, built
!! against an installed Neko-TOP with the `topopt-user` driver.
!!
!! It defines a volume constraint of its own, `user_volume_t`, and
!! `user_setup` registers it under the type name `user_volume`, so that a
!! case file can use it in place of the built-in `volume` constraint. The
!! cases of the example use the built-in one.
module user
  use user_intf, only: user_t
  use num_types, only: rp
  use json_module, only: json_file
  use json_utils, only: json_get, json_get_or_default
  use constraint, only: constraint_t, constraint_allocate, &
       register_constraint
  use design, only: design_t
  use simulation_m, only: simulation_t
  use coefs, only: coef_t
  use vector, only: vector_t
  use vector_math, only: vector_cfill
  use math_ext, only: glsc2_mask
  use device_math, only: device_glsc2
  use mask_ops, only: mask_exterior_const
  use scratch_registry, only: neko_scratch_registry
  use neko_config, only: NEKO_BCKND_DEVICE
  use utils, only: neko_error
  implicit none
  private

  public :: user_setup

  !> A minimum volume constraint on a point zone,
  !! \f$ V_\text{min} - \frac{1}{|\Omega_O|}\int_{\Omega_O} \rho d\Omega
  !! \le 0 \f$, with \f$\Omega_O\f$ the point zone.
  !! Unlike the built-in `volume` constraint, it has no maximum volume
  !! (`is_max`) and no `mapping` of the design.
  type, extends(constraint_t) :: user_volume_t
     !> The minimum volume fraction \f$V_\text{min}\f$
     real(kind=rp) :: limit = 0.0_rp
     !> The volume of the point zone
     real(kind=rp) :: volume_domain = 0.0_rp
     !> The coefficients of the mesh
     type(coef_t), pointer :: c_Xh => null()
   contains
     !> Constructor from the JSON entry of the case file
     procedure, pass(this) :: init_json_sim => user_volume_init_json_sim
     !> Destructor
     procedure, pass(this) :: free => user_volume_free
     !> Compute the value of the constraint
     procedure, pass(this) :: update_value => user_volume_update_value
     !> Compute the sensitivity of the constraint
     procedure, pass(this) :: update_sensitivity => &
          user_volume_update_sensitivity
  end type user_volume_t

contains

  !> Register the volume constraint as `user_volume`. The `topopt-user`
  !! driver calls it before it creates the problem.
  !! @param user The user interface of the simulation, left unchanged.
  subroutine user_setup(user)
    type(user_t), intent(inout) :: user
    procedure(constraint_allocate), pointer :: allocator

    allocator => user_volume_allocate
    call register_constraint("user_volume", allocator)
  end subroutine user_setup

  !> Allocate a constraint as a `user_volume_t`.
  !! @param object The constraint to allocate.
  subroutine user_volume_allocate(object)
    class(constraint_t), allocatable, intent(inout) :: object
    allocate(user_volume_t::object)
  end subroutine user_volume_allocate

  !> Constructor from the JSON entry of the case file.
  !! @param this The constraint.
  !! @param json The JSON entry, with the point zone `mask_name`, the minimum
  !! volume fraction `limit` and an optional `name`.
  !! @param design The design.
  !! @param simulation The simulation.
  subroutine user_volume_init_json_sim(this, json, design, simulation)
    class(user_volume_t), intent(inout) :: this
    type(json_file), intent(inout) :: json
    class(design_t), intent(in) :: design
    type(simulation_t), target, intent(inout) :: simulation
    character(len=:), allocatable :: name, mask_name
    type(vector_t) :: ones

    call this%free()

    call json_get_or_default(json, "name", name, "User volume")
    call json_get(json, "mask_name", mask_name)
    call json_get(json, "limit", this%limit)

    call this%init_base(name, design%size(), mask_name)
    if (.not. this%has_mask) then
       call neko_error("user_volume: mask_name must name a point zone")
    end if
    this%c_Xh => simulation%neko_case%fluid%c_Xh

    ! The volume of the point zone
    call ones%init(design%size())
    call vector_cfill(ones, 1.0_rp)
    this%volume_domain = zone_integral(this, ones)
    call ones%free()

    ! The sensitivity is constant: -1 / |Omega_O| in the zone, 0 outside
    call vector_cfill(this%sensitivity, -1.0_rp / this%volume_domain)
    call mask_exterior_const(this%sensitivity, this%mask, 0.0_rp)

    ! The value is computed by update_value, which the problem calls before
    ! it uses the value.
  end subroutine user_volume_init_json_sim

  !> Destructor.
  !! @param this The constraint.
  subroutine user_volume_free(this)
    class(user_volume_t), intent(inout) :: this

    nullify(this%c_Xh)
    call this%free_base()
  end subroutine user_volume_free

  !> Compute the value of the constraint.
  !! @param this The constraint.
  !! @param design The design.
  subroutine user_volume_update_value(this, design)
    class(user_volume_t), intent(inout) :: this
    class(design_t), intent(in) :: design
    type(vector_t), pointer :: values
    integer :: ind

    call neko_scratch_registry%request(values, ind, design%size(), .false.)
    call design%get_values(values)

    this%value = this%limit - zone_integral(this, values) / this%volume_domain

    call neko_scratch_registry%relinquish(ind)
  end subroutine user_volume_update_value

  !> Compute the sensitivity of the constraint, which is constant and set
  !! by the constructor.
  !! @param this The constraint.
  !! @param design The design.
  subroutine user_volume_update_sensitivity(this, design)
    class(user_volume_t), intent(inout) :: this
    class(design_t), intent(in) :: design
  end subroutine user_volume_update_sensitivity

  !> The integral of a vector over the point zone. On a device the vector is
  !! set to zero outside the zone.
  !! @param this The constraint.
  !! @param v The vector, of the size of the design.
  function zone_integral(this, v) result(integral)
    class(user_volume_t), intent(in) :: this
    type(vector_t), intent(inout) :: v
    real(kind=rp) :: integral

    if (NEKO_BCKND_DEVICE .eq. 1) then
       call mask_exterior_const(v, this%mask, 0.0_rp)
       integral = device_glsc2(v%x_d, this%c_Xh%B_d, v%size())
    else
       integral = glsc2_mask(v%x, this%c_Xh%B, v%size(), &
            this%mask%mask%get(), this%mask%size)
    end if
  end function zone_integral

end module user
