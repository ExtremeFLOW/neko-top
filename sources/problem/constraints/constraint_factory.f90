!> @file constraint_factory.f90
!! @copyright
!! Copyright (c) 2024-2025, The Neko-TOP Authors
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

!> Submodule for the constraint function factory
submodule (constraint) constraint_factory_mod
  use json_utils, only: json_get
  use utils, only: neko_error, neko_type_error, neko_type_registration_error
  use utils, only: NEKO_TYPENAME_LEN

  ! Import the constraint function types
  use volume_constraint, only: volume_constraint_t

  implicit none

  !> Known function types
  character(len=25), parameter :: KNOWN_TYPES(1) = [ character(len=25) :: &
       "volume"]

  ! The registry of user-defined types is kept here rather than in the
  ! parent module, since only the allocator and the registration use it.

  !> A name-allocator pair for a user-defined constraint type.
  type :: allocator_entry
     !> The type name given in the case file
     character(len=NEKO_TYPENAME_LEN) :: type_name
     !> The allocator for the type
     procedure(constraint_allocate), pointer, nopass :: allocator => null()
  end type allocator_entry

  !> Registry of allocators for user-defined constraint types.
  type(allocator_entry), allocatable :: constraint_registry(:)

  !> The number of entries in `constraint_registry`.
  integer :: constraint_registry_size = 0

contains

  ! -------------------------------------------------------------------------- !
  ! Factory function

  !> Factory function
  !! @param object The constraint to be created.
  !! @param json The JSON entry of the constraint.
  !! @param design The design.
  !! @param simulation The simulation. [optional]
  module subroutine constraint_factory(object, json, design, simulation)
    class(constraint_t), allocatable, intent(inout) :: object
    type(json_file), intent(inout) :: json
    class(design_t), intent(in) :: design
    type(simulation_t), target, optional, intent(inout) :: simulation
    character(len=:), allocatable :: type_name

    call json_get(json, "type", type_name)

    ! Allocate
    call constraint_allocator(object, type_name)

    ! The allocator has raised an error if the object is unallocated.
    ! Initialise nothing if the error handler does not stop.
    if (.not. allocated(object)) return

    ! Initialise
    if (present(simulation)) then
       call object%init(json, design, simulation)
    else
       call object%init(json, design)
    end if
  end subroutine constraint_factory

  !> Allocator
  !! @param object The constraint to be allocated.
  !! @param type_name The name of the type to allocate.
  module subroutine constraint_allocator(object, type_name)
    class(constraint_t), allocatable, intent(inout) :: object
    character(len=*), intent(in) :: type_name
    character(len=NEKO_TYPENAME_LEN), allocatable :: all_types(:)
    integer :: i

    if (allocated(object)) then
       call object%free()
       deallocate(object)
    end if

    select case (trim(type_name))
    case ("volume")
       allocate(volume_constraint_t::object)

    case default
       do i = 1, constraint_registry_size
          if (trim(type_name) .eq. trim(constraint_registry(i)%type_name)) then
             call constraint_registry(i)%allocator(object)
             if (.not. allocated(object)) then
                call neko_error("Constraint type '" // trim(type_name) // &
                     "' was not allocated by its allocator")
             end if
             return
          end if
       end do

       ! List the built-in and the registered types in the error
       allocate(all_types(size(KNOWN_TYPES) + constraint_registry_size))
       all_types(1:size(KNOWN_TYPES)) = KNOWN_TYPES
       do i = 1, constraint_registry_size
          all_types(size(KNOWN_TYPES) + i) = constraint_registry(i)%type_name
       end do
       call neko_type_error("Constraint", type_name, all_types)
    end select
  end subroutine constraint_allocator

  !> Register a custom constraint type.
  !! The name must differ from every built-in type and every type already
  !! registered.
  !! @param type_name The name of the type, as given in the case file.
  !! @param allocator The allocator for the custom type.
  module subroutine register_constraint(type_name, allocator)
    character(len=*), intent(in) :: type_name
    procedure(constraint_allocate), pointer, intent(in) :: allocator
    type(allocator_entry), allocatable :: temp(:)
    integer :: i

    do i = 1, size(KNOWN_TYPES)
       if (trim(type_name) .eq. trim(KNOWN_TYPES(i))) then
          call neko_type_registration_error("constraint", type_name, .true.)
          return
       end if
    end do

    do i = 1, constraint_registry_size
       if (trim(type_name) .eq. trim(constraint_registry(i)%type_name)) then
          call neko_type_registration_error("constraint", type_name, .false.)
          return
       end if
    end do

    ! Expand the registry
    if (constraint_registry_size .eq. 0) then
       allocate(constraint_registry(1))
    else
       allocate(temp(constraint_registry_size + 1))
       temp(1:constraint_registry_size) = constraint_registry
       call move_alloc(temp, constraint_registry)
    end if

    constraint_registry_size = constraint_registry_size + 1
    constraint_registry(constraint_registry_size)%type_name = type_name
    constraint_registry(constraint_registry_size)%allocator => allocator
  end subroutine register_constraint

end submodule constraint_factory_mod
