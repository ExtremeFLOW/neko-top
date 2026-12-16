!> @file adjoint_density.f90
!! @copyright
!! Copyright (c) 2026, The Neko-TOP Authors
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
!> Check that the density is uniform in space, as the adjoint requires.
!! @details Like Neko's fluid step, the adjoint step multiplies its explicit
!! terms by the density field point by point, but the time derivative and
!! the pressure solve of both take the density at a single point. With a
!! density that varies in space the adjoint is then not the transpose of the
!! forward step, and the sensitivities are wrong. A varying density is
!! therefore an error. The forward density is a registry field, which a user
!! `material_properties` routine or any user hook can write, so it is
!! checked whenever a user routine may have changed it. The adjoint density
!! belongs to the adjoint scheme, and only a user `material_properties`
!! routine changes it after setup.
module adjoint_density
  use num_types, only: rp
  use field, only: field_t
  use field_math, only: field_glmin, field_glmax
  use user_intf, only: user_material_properties_intf, &
       dummy_user_material_properties
  use utils, only: neko_error
  implicit none
  private

  public :: adjoint_density_check, adjoint_density_can_vary

contains

  !> Stop with an error if a density field is not uniform in space.
  !! @details The minimum and the maximum are reduced over all points and
  !! all ranks, on the device when the field lives there, so every rank
  !! takes the same decision. A uniform density is set by a single value,
  !! written to every point (as `field_cfill` does), so its minimum and
  !! maximum are equal exactly; no tolerance is applied, and any difference
  !! is a varying density. A density computed point by point is rejected if
  !! the round-off makes it differ between points.
  !! @param rho The density field.
  !! @param label The fluid the density belongs to, for the message.
  subroutine adjoint_density_check(rho, label)
    type(field_t), intent(in) :: rho
    character(len=*), intent(in) :: label
    real(kind=rp) :: rho_min, rho_max
    character(len=64) :: min_str, max_str

    rho_min = field_glmin(rho)
    rho_max = field_glmax(rho)

    if (rho_max .gt. rho_min) then
       write(min_str, '(G0)') rho_min
       write(max_str, '(G0)') rho_max
       call neko_error("The density of the " // trim(label) // &
            " must be uniform in space for adjoint sensitivities and " // &
            "topology optimisation, but it varies from " // &
            trim(adjustl(min_str)) // " to " // trim(adjustl(max_str)) // &
            ". A varying density is not supported.")
    end if

  end subroutine adjoint_density_check

  !> Whether the adjoint fluid's density can change after setup.
  !! @details The adjoint density is not a registry field, so only a user
  !! `material_properties` routine changes it after setup; without one, it
  !! keeps the value of the case file. This does not hold for the forward
  !! density, which every user hook can write through the registry.
  !! @param material_properties The fluid's material properties routine.
  !! @return True if the routine is a user routine.
  function adjoint_density_can_vary(material_properties) result(can_vary)
    procedure(user_material_properties_intf), pointer, intent(in) :: &
         material_properties
    logical :: can_vary
    ! A local pointer, as Neko uses to compare with the dummy routine
    procedure(user_material_properties_intf), pointer :: dummy

    dummy => dummy_user_material_properties
    can_vary = .not. associated(material_properties, dummy)

  end function adjoint_density_can_vary

end module adjoint_density
