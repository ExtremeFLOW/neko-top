!> @file optimizer_factory.f90
!! @copyright
!! Copyright (c) 2025, The Neko-TOP Authors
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

submodule(optimizer) optimizer_factory_mod
  use json_utils, only: json_get
  use utils, only: neko_type_error, neko_type_registration_error
  use utils, only: NEKO_TYPENAME_LEN
  use mma_optimizer, only: mma_optimizer_t
  use steepest_descent_optimizer, only: steepest_descent_optimizer_t


  implicit none

  !> Known function types
  character(len=25), parameter :: KNOWN_TYPES(2) = [ character(len=25) :: &
       "mma", &
       "steepest_descent"]

  ! The registry of user-defined types is kept here rather than in the
  ! parent module, since only the allocator and the registration use it.

  !> A name-allocator pair for a user-defined optimizer type.
  type :: allocator_entry
     !> The type name given in the case file
     character(len=NEKO_TYPENAME_LEN) :: type_name
     !> The allocator for the type
     procedure(optimizer_allocate), pointer, nopass :: allocator => null()
  end type allocator_entry

  !> Registry of allocators for user-defined optimizer types.
  type(allocator_entry), allocatable :: optimizer_registry(:)

  !> The number of entries in `optimizer_registry`.
  integer :: optimizer_registry_size = 0

contains

  ! -------------------------------------------------------------------------- !
  ! Interfaces for the factory functions

  !> @brief Factory function for the optimizer.
  !! @details This function creates an optimizer object based on the type
  !! specified in the JSON file under "optimization.solver.type", either
  !! built-in or registered with `register_optimizer`.
  !!
  !! @param object The optimizer object to be created.
  !! @param parameters The JSON file containing the optimizer parameters.
  !! @param problem The problem object.
  !! @param design The design object.
  !! @param simulation The simulation object. [optional]
  module subroutine optimizer_factory(object, parameters, problem, design, &
       simulation)
    class(optimizer_t), allocatable, intent(inout) :: object
    type(json_file), intent(inout) :: parameters
    class(problem_t), intent(inout) :: problem
    class(design_t), intent(in) :: design
    type(simulation_t), optional, intent(in) :: simulation

    character(len=:), allocatable :: type_name

    ! Get the type of the optimizer
    call json_get(parameters, "optimization.solver.type", type_name)

    ! Allocate
    call optimizer_allocator(object, type_name)

    ! The allocator has raised an error if the object is unallocated.
    ! Initialise nothing if the error handler does not stop.
    if (.not. allocated(object)) return

    ! Initialise
    call object%init_from_json(parameters, problem, design, simulation)

  end subroutine optimizer_factory

  !> Allocator
  !! @param object The optimizer to be allocated.
  !! @param type_name The name of the type to allocate.
  module subroutine optimizer_allocator(object, type_name)
    class(optimizer_t), allocatable, intent(inout) :: object
    character(len=*), intent(in) :: type_name
    character(len=NEKO_TYPENAME_LEN), allocatable :: all_types(:)
    integer :: i

    if (allocated(object)) then
       call object%free()
       deallocate(object)
    end if

    select case (trim(type_name))
    case ("mma")
       allocate(mma_optimizer_t::object)
    case ("steepest_descent")
       allocate(steepest_descent_optimizer_t::object)

    case default
       do i = 1, optimizer_registry_size
          if (trim(type_name) .eq. trim(optimizer_registry(i)%type_name)) then
             call optimizer_registry(i)%allocator(object)
             if (.not. allocated(object)) then
                call neko_error("Optimizer type '" // trim(type_name) // &
                     "' was not allocated by its allocator")
             end if
             return
          end if
       end do

       ! List the built-in and the registered types in the error
       allocate(all_types(size(KNOWN_TYPES) + optimizer_registry_size))
       all_types(1:size(KNOWN_TYPES)) = KNOWN_TYPES
       do i = 1, optimizer_registry_size
          all_types(size(KNOWN_TYPES) + i) = optimizer_registry(i)%type_name
       end do
       call neko_type_error("Optimizer", type_name, all_types)
    end select
  end subroutine optimizer_allocator

  !> Register a custom optimizer type.
  !! The name must differ from every built-in type and every type already
  !! registered.
  !! @param type_name The name of the type, as given in the case file.
  !! @param allocator The allocator for the custom type.
  module subroutine register_optimizer(type_name, allocator)
    character(len=*), intent(in) :: type_name
    procedure(optimizer_allocate), pointer, intent(in) :: allocator
    type(allocator_entry), allocatable :: temp(:)
    integer :: i

    do i = 1, size(KNOWN_TYPES)
       if (trim(type_name) .eq. trim(KNOWN_TYPES(i))) then
          call neko_type_registration_error("optimizer", type_name, .true.)
          return
       end if
    end do

    do i = 1, optimizer_registry_size
       if (trim(type_name) .eq. trim(optimizer_registry(i)%type_name)) then
          call neko_type_registration_error("optimizer", type_name, .false.)
          return
       end if
    end do

    ! Expand the registry
    if (optimizer_registry_size .eq. 0) then
       allocate(optimizer_registry(1))
    else
       allocate(temp(optimizer_registry_size + 1))
       temp(1:optimizer_registry_size) = optimizer_registry
       call move_alloc(temp, optimizer_registry)
    end if

    optimizer_registry_size = optimizer_registry_size + 1
    optimizer_registry(optimizer_registry_size)%type_name = type_name
    optimizer_registry(optimizer_registry_size)%allocator => allocator
  end subroutine register_optimizer

end submodule optimizer_factory_mod
