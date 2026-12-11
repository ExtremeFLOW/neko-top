!> @file continuation_scheduler.f90
!! @copyright
!! Copyright (c) 2025-2026, The Neko-TOP Authors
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

!> Continuation scheduler for the optimization loop
module continuation_scheduler
  use num_types, only: rp
  use json_module, only: json_file
  use json_utils, only: json_get_or_lookup, json_get, &
       json_get_or_lookup_or_default
  use registry, only: neko_const_registry
  use utils, only: neko_error
  implicit none
  private

  public :: continuation_scheduler_t
  integer :: default_iterations = 1

  !> Continuation parameter
  type continuation_parameter_t
     private
     logical :: active = .false. !< Whether the parameter is active
     character(len=:), allocatable :: name !< Parameter name
     real(rp), pointer :: target => null() !< Parameter to update
     real(rp), allocatable :: values(:) !< Values to step through
     integer :: iterations_per_value = 0 !< How many iterations per value
   contains
     procedure, public :: init => continuation_parameter_init
     procedure, public :: free => continuation_parameter_free
     procedure, public :: update => continuation_parameter_update
     procedure, public :: is_active => continuation_parameter_is_active
     procedure, public :: get_name => continuation_parameter_get_name
     procedure, public :: get_value => continuation_parameter_get_value
  end type continuation_parameter_t

  !> Continuation scheduler
  type continuation_scheduler_t
     type(continuation_parameter_t), allocatable, private :: params(:)
   contains
     procedure :: init => continuation_scheduler_init
     procedure :: free => continuation_scheduler_free
     procedure :: json_get_or_register => continuation_scheduler_json_register
     procedure :: register_parameter => continuation_scheduler_register
     procedure :: deregister => continuation_scheduler_deregister
     procedure :: update => continuation_scheduler_update
     procedure :: get_name => continuation_scheduler_get_name
     procedure :: get_value => continuation_scheduler_get_value
     procedure :: get_n_params => continuation_scheduler_get_n_params
  end type continuation_scheduler_t

  !> Global continuation object
  type(continuation_scheduler_t), public, target :: nekotop_continuation

contains

  !> Initialize the continuation scheduler from JSON defaults
  subroutine continuation_scheduler_init(this, json)
    class(continuation_scheduler_t), intent(inout) :: this
    type(json_file), intent(inout) :: json
    integer :: n_default

    call this%free()

    call json_get_or_lookup_or_default(json, &
         'optimization.solver.continuation_iterations', n_default, 1)

    default_iterations = n_default

  end subroutine continuation_scheduler_init

  !> Free the continuation scheduler. The owner of every registered variable
  !! must deregister it first, see `deregister`; a parameter that is still
  !! registered is an error, since the scheduler cannot tell whether its
  !! target is still valid.
  subroutine continuation_scheduler_free(this)
    class(continuation_scheduler_t), intent(inout) :: this
    integer :: i

    do i = 1, this%get_n_params()
       if (this%params(i)%is_active()) then
          call neko_error("Continuation parameter '" // &
               trim(this%params(i)%name) // "' was not deregistered " // &
               "before the continuation scheduler was freed")
       end if
    end do

    if (allocated(this%params)) deallocate(this%params)
  end subroutine continuation_scheduler_free

  !> Read a parameter from JSON and optionally register it for continuation.
  !! If the parameter is given as a scalar, its value is returned.
  !! If it is given as an array, the first entry is used as the initial value
  !! and the full array is registered for continuation.
  !! If it is given as a string, it names an entry of `case.constants`: a
  !! vector constant is used as the array form, a real one as the scalar form.
  !! If the parameter is not found and no default_value is provided,
  !! the routine terminates with an error.
  !! @param this The continuation scheduler instance.
  !! @param json The json_file object.
  !! @param name The parameter name.
  !! @param target Variable that may be registered for continuation. Its
  !! owner deregisters it, see `deregister`, before it is deallocated.
  !! @param value Returned value of the parameter.
  !! @param default_value Optional default value if the parameter is not found.
  subroutine continuation_scheduler_json_register(this, json, name, target, &
       value, default_value)
    class(continuation_scheduler_t), intent(inout) :: this
    type(json_file), intent(inout) :: json
    character(len=*), intent(in) :: name
    real(kind=rp), target, intent(inout) :: target
    real(kind=rp), intent(out) :: value
    real(kind=rp), intent(in), optional :: default_value
    real(kind=rp), allocatable :: values(:)
    real(kind=rp) :: scalar_parameter
    character(len=:), allocatable :: const_name
    logical :: found
    integer :: var_type, iter

    ! Inspect JSON for the parameter
    call json%info(name, found=found, var_type=var_type)

    ! A string names a constant: take the form of the constant it names
    if (found .and. var_type == 7) then
       call json_get(json, name, const_name)
       if (neko_const_registry%vector_exists(const_name)) then
          var_type = 3
       else if (neko_const_registry%real_scalar_exists(const_name)) then
          var_type = 6
       end if
    end if

    if (.not. found) then
       if (present(default_value)) then
          value = default_value
       else
          call neko_error(trim(name) // " not found and no default provided")
       end if
    else if (var_type == 6) then ! scalar
       if (present(default_value)) then
          call json_get_or_lookup_or_default(json, name, scalar_parameter, &
               default_value)
       else
          call json_get_or_lookup(json, name, scalar_parameter)
       end if
       value = scalar_parameter
    else if (var_type == 3) then ! array
       call json_get_or_lookup(json, name, values)
       value = values(1)
       ! Read optional iterations per parameter step
       call json_get_or_lookup_or_default(json, trim(name)//'_iterations', &
            iter, default_iterations)
       ! Register the parameter for continuation
       call this%register_parameter(name, target, values, iter)
    else if (var_type == 7) then ! a name no real or vector constant has
       if (neko_const_registry%integer_scalar_exists(const_name)) then
          call neko_error(trim(name) // ": the constant '" // const_name // &
               "' is an integer. Give its value as a real, e.g. 2.0.")
       else
          call neko_error(trim(name) // ": no real or vector constant '" // &
               const_name // "' in case.constants.")
       end if
    else
       call neko_error(trim(name)// &
            " can only be a real, a real array or the name of a constant!")
    end if

  end subroutine continuation_scheduler_json_register

  !> Register a continuation parameter
  !! @param this The continuation scheduler instance.
  !! @param name The parameter name.
  !! @param target Variable to update. Its owner deregisters it, see
  !! `deregister`, before it is deallocated.
  !! @param values Values to step through.
  !! @param iterations Iterations per value, by default those of the
  !! scheduler.
  subroutine continuation_scheduler_register(this, name, target, values, &
       iterations)
    class(continuation_scheduler_t), intent(inout) :: this
    character(len=*), intent(in) :: name
    real(rp), target, intent(inout) :: target
    real(rp), intent(in) :: values(:)
    integer, optional, intent(in) :: iterations

    integer :: n
    type(continuation_parameter_t), allocatable :: tmp(:)

    ! Append new parameter
    if (.not. allocated(this%params)) then
       n = 0
       allocate(this%params(1))
    else
       n = this%get_n_params()
       call move_alloc(this%params, tmp)
       allocate(this%params(n + 1))
       this%params(1:n) = tmp
       deallocate(tmp)
    end if
    call this%params(n + 1)%init(name, target, values, iterations)
  end subroutine continuation_scheduler_register

  !> Deregister every parameter that updates `target`, so that the scheduler
  !! keeps no pointer to it. The owner of a registered variable calls this
  !! before the variable is deallocated, typically in its destructor.
  !! Matching parameters are freed in place; the array keeps its size, so
  !! every other parameter keeps its index. Freed entries are skipped by
  !! `update`.
  !! @param this The continuation scheduler instance.
  !! @param target Variable to stop updating.
  subroutine continuation_scheduler_deregister(this, target)
    class(continuation_scheduler_t), intent(inout) :: this
    real(kind=rp), target, intent(in) :: target
    integer :: i

    do i = 1, this%get_n_params()
       if (associated(this%params(i)%target, target)) then
          call this%params(i)%free()
       end if
    end do

  end subroutine continuation_scheduler_deregister

  !> Update all registered parameters for the current iteration
  subroutine continuation_scheduler_update(this, iter)
    class(continuation_scheduler_t), intent(inout) :: this
    integer, intent(in) :: iter
    integer :: i

    do i = 1, this%get_n_params()
       call this%params(i)%update(iter)
    end do
  end subroutine continuation_scheduler_update

  !> Get the name ith param in the scheduler
  character(len=32) function continuation_scheduler_get_name(this, i) &
       result(name)
    class(continuation_scheduler_t), intent(in) :: this
    integer, intent(in) :: i

    if (i .gt. this%get_n_params()) then
       call neko_error("continuation:get_name: index out of bounds")
    end if

    name = ''
    if (this%params(i)%is_active()) name = this%params(i)%name
  end function continuation_scheduler_get_name

  !> Get the value of ith param in the scheduler
  real(rp) function continuation_scheduler_get_value(this, i) &
       result(value)
    class(continuation_scheduler_t), intent(in) :: this
    integer, intent(in) :: i

    if (i .gt. this%get_n_params()) then
       call neko_error("continuation:get_value: index out of bounds")
    end if

    value = -huge(0.0_rp)
    if (this%params(i)%is_active()) value = this%params(i)%target
  end function continuation_scheduler_get_value

  !> Get the number of params in the scheduler
  function continuation_scheduler_get_n_params(this) result(n)
    class(continuation_scheduler_t), intent(in) :: this
    integer :: n
    if (allocated(this%params)) then
       n = size(this%params)
    else
       n = 0
    end if
  end function continuation_scheduler_get_n_params

  ! ========================================================================== !
  ! Continuation parameter methods

  !> Initialize a single continuation parameter
  subroutine continuation_parameter_init(this, name, target, values, iterations)
    class(continuation_parameter_t), intent(inout) :: this
    character(len=*), intent(in) :: name
    real(rp), target, intent(inout) :: target
    real(rp), intent(in) :: values(:)
    integer, optional, intent(in) :: iterations

    call this%free()

    this%name = name
    this%target => target
    allocate(this%values(size(values)))
    this%values = values
    if (present(iterations)) then
       this%iterations_per_value = iterations
    else
       this%iterations_per_value = default_iterations
    end if
    this%active = .true.
  end subroutine continuation_parameter_init

  !> Free a single continuation parameter
  subroutine continuation_parameter_free(this)
    class(continuation_parameter_t), intent(inout) :: this
    if (allocated(this%name)) deallocate(this%name)
    if (allocated(this%values)) deallocate(this%values)
    if (associated(this%target)) nullify(this%target)
    this%iterations_per_value = 0
    this%active = .false.
  end subroutine continuation_parameter_free

  !> Update a single parameter based on the iteration
  subroutine continuation_parameter_update(this, iter)
    class(continuation_parameter_t), intent(inout) :: this
    integer, intent(in) :: iter
    integer :: idx

    if (.not. this%active) return

    idx = (iter - 1) / this%iterations_per_value + 1
    idx = min(idx, size(this%values))

    this%target = this%values(idx)
  end subroutine continuation_parameter_update

  !> Check if the parameter is active
  logical pure function continuation_parameter_is_active(this) result(is_active)
    class(continuation_parameter_t), intent(in) :: this
    is_active = this%active
  end function continuation_parameter_is_active

  !> Get the name of the parameter
  character(len=32) function continuation_parameter_get_name(this)
    class(continuation_parameter_t), intent(in) :: this
    continuation_parameter_get_name = this%name
  end function continuation_parameter_get_name

  !> Get the current value of the parameter
  real(rp) function continuation_parameter_get_value(this)
    class(continuation_parameter_t), intent(in) :: this
    continuation_parameter_get_value = this%target
  end function continuation_parameter_get_value

end module continuation_scheduler
