!> @file mma.f90
!! @copyright
!! Copyright (c) 2024-2026, The Neko-TOP Authors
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

!===========================================================================!
!                       Method of Moving Asymptotes                         !
! This implementation is based on the following documents:                  !
!        1-https://people.kth.se/~krille/mmagcmma.pdf                       !
!        2-https://people.kth.se/~krille/originalmma.pdf                    !
!        2-https://comsolyar.com/wp-content/uploads/2020/03/gcmma.pdf       !
! ------------------------------------------------------------------------- !
!                                                                           !
! This module solves the following original optimization problem:           !
!                                                                           !
!      Minimize  f_0(x) + a_0*z + sum( c_i*y_i + 0.5*d_i*(y_i)^2 )          !
!    subject to  f_i(x) - a_i*z - y_i <= 0,  i = 1,...,m                    !
!                xmin_j <= x_j <= xmax_j,    j = 1,...,n                    !
!                z >= 0,   y_i >= 0,         i = 1,...,m                    !
!                                                                           !
! by first creating the following convex approximation of the original      !
! problem:                                                                  !
!                                                                           !
!      Minimize sum_{j = 1,...,n} (p0j / (upp_j-x_j) + q0j / (x_j-low_j)) + !
!                        a0*z + sum_i = 1,...,m(c_i*y_i + 0.5*d_i*y_i^2)    !
!    subject to sum_{j = 1,...,n} (pij / (upp_j-x_j) + qij / (x_j-low_j)) + !
!                    a_i*z + y_i <= b_i,                       i = 1,...,m  !
!               xmin_j <= alpha_j <= x_j <= beta_j <= xmax_j   j = 1,...,n  !
!               y_i>=0                                         i = 1,...,m  !
!               z>=0                                                        !
!                                                                           !
! note that based on eq(3.5) there should be r0 in the approximated problem !
! however since it is just a constant added to a minimization problem, it   !
! is ignored.                                                               !
! A primal-dual algorithm is then employed to solve the approximated        !
! problem using interior point method.                                      !
!===========================================================================!

!> MMA module
module mma
  ! Inclusions from Neko
  use num_types, only: rp, dp, sp
  use json_module, only: json_file
  use json_utils, only: json_get_or_default, json_get_or_lookup_or_default
  use vector, only: vector_t
  use matrix, only: matrix_t
  use comm, only: pe_rank, NEKO_COMM, pe_size, MPI_REAL_PRECISION
  use utils, only: neko_error, filename_suffix
  use neko_config, only: NEKO_BCKND_DEVICE, NEKO_BCKND_CUDA, NEKO_BCKND_HIP, &
       NEKO_BCKND_OPENCL
  use device, only: device_memcpy, HOST_TO_DEVICE, DEVICE_TO_HOST
  use device_mma_math, only: device_solve_linear_system_free
  use, intrinsic :: iso_c_binding, only: c_ptr
  use logger, only: neko_log
  use mpi_f08, only: MPI_SUM, MPI_Allreduce, MPI_INTEGER
  use scratch_registry, only: scratch_registry_t
  use profiler, only: profiler_start_region, profiler_end_region

  implicit none
  private

  !> MMA type
  type, public :: mma_t
     private
     integer :: n, m, n_global
     !> Iteration limit of the subsolvers, 0 when m = 0
     integer :: max_iter
     real(kind=rp) :: asyinit, asyincr, asydecr, residumax, residunorm
     !> Smallest barrier parameter of the subsolvers, 0 when m = 0
     real(kind=rp) :: epsimin
     !> Coefficient of z in the subproblem, 0 when m = 0
     real(kind=rp) :: a0
     real(kind=rp) :: move_limit = 0.2_rp
     type(vector_t) :: xold1, xold2, low, upp, alpha, beta, xmax, xmin
     !> Penalty parameters of the constraints, only initialised when m > 0
     type(vector_t) :: a, c, d
     logical :: is_initialized = .false.
     logical :: is_updated = .false.
     !> No constraints (m = 0): the constraint parameters, the subproblem
     !! terms of the constraints and the duals are never initialised
     logical :: unconstrained_problem = .false.
     type(scratch_registry_t) :: scratch
     character(len=:), allocatable :: subsolver, bcknd
     !> Bracket and bisection safeguard in the dip subsolver (m = 1), false
     !! when m = 0
     logical :: bisection = .false.

     ! Internal dummy variables for MMA
     type(vector_t) :: p0j, q0j
     !> Subproblem terms of the constraints, only initialised when m > 0
     type(matrix_t) :: pij, qij
     type(vector_t) :: bi

     !---nesessary for KKT check after updating df0dx, fval, dfdx --------
     !> The variable z of the subproblem and its dual, 0 when m = 0
     real(kind=rp) :: z, zeta
     ! Duals of the subproblem, only initialised when m > 0
     type(vector_t) :: y, lambda, s, mu
     type(vector_t) :: xsi, eta
   contains
     !> Interface for initializing the MMA object
     generic, public :: init => init_from_json, init_from_components
     procedure, public, pass(this) :: init_from_json => mma_init_from_json
     procedure, public, pass(this) :: init_from_components => &
          mma_init_from_components
     procedure, public, pass(this) :: free => mma_free
     procedure, public, pass(this) :: get_n => mma_get_n
     procedure, public, pass(this) :: get_m => mma_get_m
     procedure, public, pass(this) :: get_residumax => mma_get_residumax
     procedure, public, pass(this) :: get_residunorm => mma_get_residunorm
     procedure, public, pass(this) :: get_max_iter => mma_get_max_iter
     procedure, public, pass(this) :: get_bisection => mma_get_bisection
     procedure, public, pass(this) :: get_backend_and_subsolver => &
          mma_get_backend_and_subsolver

     generic, public :: update => update_vector, update_cpu, update_device
     procedure, pass(this) :: update_vector => mma_update_vector
     procedure, pass(this) :: update_cpu => mma_update_cpu
     procedure, pass(this) :: update_device => mma_update_device

     generic, public :: kkt => KKT_vector, KKT_cpu, KKT_device
     procedure, pass(this) :: KKT_vector => mma_KKT_vector
     procedure, pass(this) :: KKT_cpu => mma_KKT_cpu
     procedure, pass(this) :: KKT_device => mma_KKT_device

     procedure, pass(this) :: save_checkpoint => mma_save_checkpoint
     procedure, pass(this) :: load_checkpoint => mma_load_checkpoint

     ! Private utilities
     procedure, pass(this) :: copy_from => mma_copy_from
     procedure, private, pass(this) :: has_constraint_data => &
          mma_has_constraint_data

  end type mma_t

  ! ========================================================================== !
  ! Default parameters

  real(kind=rp), parameter :: a0_default = 1.0_rp
  real(kind=rp), parameter :: a_default = 0.0_rp
  real(kind=rp), parameter :: c_default = 1000.0_rp
  real(kind=rp), parameter :: d_default = 0.0_rp
  real(kind=rp), parameter :: xmin_default = 0.0_rp
  real(kind=rp), parameter :: xmax_default = 1.0_rp

  real(kind=rp), parameter :: asyinit_default = 0.2_rp
  real(kind=rp), parameter :: asyincr_default = 1.05_rp
  real(kind=rp), parameter :: asydecr_default = 0.65_rp
  real(kind=rp), parameter :: move_limit_default = 0.2_rp

  integer, parameter :: max_iter_default = 100
  character(len=*), parameter :: subsolver_default = "dip"
  real(kind=rp), parameter :: scale_default = 1.0_rp
  logical, parameter :: auto_scale_default = .false.
  logical, parameter :: dip_bisection_default = .false.

  !> Error message for constraint data missing with constraints
  character(len=*), parameter :: missing_constraint_data = &
       "MMA: the constraint values and sensitivities are required " // &
       "when there are constraints."

  ! ========================================================================== !
  ! interface for cpu backend module subroutines

  interface
     !> CPU update function, runs one iteration of MMA.
     !! @param this The MMA object.
     !! @param iter The outer iteration number.
     !! @param x The design variables, updated in place.
     !! @param df0dx The sensitivities of the objective.
     !! @param fval The constraint values, of size m. Required when m > 0,
     !! not referenced when m = 0.
     !! @param dfdx The constraint sensitivities, m x n. Required when
     !! m > 0, not referenced when m = 0.
     module subroutine mma_update_cpu(this, iter, x, df0dx, fval, dfdx)
       class(mma_t), intent(inout) :: this
       integer, intent(in) :: iter
       real(kind=rp), dimension(this%n), intent(inout) :: x
       real(kind=rp), dimension(this%n), intent(in) :: df0dx
       real(kind=rp), dimension(this%m), intent(in), optional :: fval
       real(kind=rp), dimension(this%m, this%n), intent(in), optional :: dfdx
     end subroutine mma_update_cpu

     !> CPU KKT check for convergence.
     !! @param this The MMA object.
     !! @param x The design variables.
     !! @param df0dx The sensitivities of the objective.
     !! @param fval The constraint values, of size m. Required when m > 0,
     !! not referenced when m = 0.
     !! @param dfdx The constraint sensitivities, m x n. Required when
     !! m > 0, not referenced when m = 0.
     module subroutine mma_KKT_cpu(this, x, df0dx, fval, dfdx)
       class(mma_t), intent(inout) :: this
       real(kind=rp), dimension(this%n), intent(in) :: x
       real(kind=rp), dimension(this%n), intent(in) :: df0dx
       real(kind=rp), dimension(this%m), intent(in), optional :: fval
       real(kind=rp), dimension(this%m, this%n), intent(in), optional :: dfdx
     end subroutine mma_KKT_cpu

     ! ========================================================================== !
     ! interface for device backend module subroutines

     !> Device update function, runs one iteration of MMA.
     !! @param this The MMA object.
     !! @param iter The outer iteration number.
     !! @param x The device pointer of the design variables, updated in
     !! place.
     !! @param df0dx The device pointer of the sensitivities of the objective.
     !! @param fval The device pointer of the constraint values. Required
     !! when m > 0, not referenced when m = 0.
     !! @param dfdx The device pointer of the constraint sensitivities.
     !! Required when m > 0, not referenced when m = 0.
     module subroutine mma_update_device(this, iter, x, df0dx, fval, dfdx)
       class(mma_t), intent(inout) :: this
       integer, intent(in) :: iter
       type(c_ptr), intent(inout) :: x
       type(c_ptr), intent(in) :: df0dx
       type(c_ptr), intent(in), optional :: fval, dfdx
     end subroutine mma_update_device

     !> Device KKT check for convergence.
     !! @param this The MMA object.
     !! @param x The device pointer of the design variables.
     !! @param df0dx The device pointer of the sensitivities of the objective.
     !! @param fval The device pointer of the constraint values. Required
     !! when m > 0, not referenced when m = 0.
     !! @param dfdx The device pointer of the constraint sensitivities.
     !! Required when m > 0, not referenced when m = 0.
     module subroutine mma_KKT_device(this, x, df0dx, fval, dfdx)
       class(mma_t), intent(inout) :: this
       type(c_ptr), intent(in) :: x, df0dx
       type(c_ptr), intent(in), optional :: fval, dfdx
     end subroutine mma_KKT_device

  end interface

  ! ========================================================================== !
  ! Interface for IO routines

  interface
     module subroutine mma_save_checkpoint_hdf5(object, filename, overwrite)
       class(mma_t), intent(inout) :: object
       character(len=*), intent(in) :: filename
       logical, intent(in), optional :: overwrite
     end subroutine mma_save_checkpoint_hdf5

     module subroutine mma_load_checkpoint_hdf5(object, filename)
       class(mma_t), intent(inout) :: object
       character(len=*), intent(in) :: filename
     end subroutine mma_load_checkpoint_hdf5
  end interface

contains

  ! ========================================================================== !
  ! Initializers and destructors

  !> Read attributes from the case file, and calling the init function
  subroutine mma_init_from_json(this, x, n, m, json, scale, auto_scale)
    ! ----------------------------------------------------- !
    ! Initializing the mma object and all the parameters    !
    ! required for MMA method. (a_i, c_i, d_i, ...)         !
    ! x: the design varaibles(DV), n: number of DV,         !
    ! m: number of constraints                              !
    !                                                       !
    ! Note that residumax & residunorm of the KKT conditions!
    ! are initialized with huge(0.0_rp). This is done to    !
    ! avoid unnecessary extra computation of KKT norms for  !
    ! the initial design.                                   !
    ! ----------------------------------------------------- !
    class(mma_t), intent(inout) :: this
    integer, intent(in) :: n, m
    type(vector_t), intent(in) :: x

    type(json_file), intent(inout) :: json

    ! Read the scaling info for fval and dfdx from json, only with
    ! constraints: without, scale is its default and auto_scale is false
    real(kind=rp), intent(out) :: scale
    logical, intent(out) :: auto_scale
    ! -------------------------------------------------------------------!
    !      Internal parameters for MMA                                   !
    !      Minimize  f_0(x) + a_0*z + sum( c_i*y_i + 0.5*d_i*(y_i)^2 )   !
    !    subject to  f_i(x) - a_i*z - y_i <= 0,  i = 1,...,m             !
    !                xmin_j <= x_j <= xmax_j,    j = 1,...,n             !
    !                z >= 0,   y_i >= 0,         i = 1,...,m             !
    ! -------------------------------------------------------------------!
    real(kind=rp), dimension(n) :: xmax, xmin
    real(kind=rp), allocatable :: a(:), c(:), d(:)
    character(len=:), allocatable :: subsolver, bcknd, bcknd_default

    ! For reading the values from json and then set the value for the arrays
    real(kind=rp) :: a0 , xmax_const, xmin_const, a_const, c_const, d_const
    real(kind=rp) :: move_limit
    logical :: bisection

    integer :: max_iter, n_global, ierr
    real(kind=rp) :: epsimin, asyinit, asyincr, asydecr

    call MPI_Allreduce(n, n_global, 1, MPI_INTEGER, &
         MPI_SUM, NEKO_COMM, ierr)

    ! Assign default values for the backend based on the NEKO_BCKND_DEVICE
    if (NEKO_BCKND_DEVICE .eq. 1) then
       bcknd_default = "device"
    else
       bcknd_default = "cpu"
    end if

    ! ------------------------------------------------------------------------ !
    ! Assign defaults if nothing is parsed

    ! Following parameters are set based on eq.3.8:--------
    call json_get_or_lookup_or_default(json, 'mma.asyinit', asyinit, &
         asyinit_default)
    call json_get_or_lookup_or_default(json, 'mma.asyincr', asyincr, &
         asyincr_default)
    call json_get_or_lookup_or_default(json, 'mma.asydecr', asydecr, &
         asydecr_default)

    call json_get_or_default(json, 'mma.backend', bcknd, bcknd_default)
    call json_get_or_default(json, 'mma.subsolver', subsolver, subsolver_default)

    call json_get_or_lookup_or_default(json, 'mma.xmin', xmin_const, &
         xmin_default)
    call json_get_or_lookup_or_default(json, 'mma.xmax', xmax_const, &
         xmax_default)
    call json_get_or_lookup_or_default(json, 'mma.move_limit', move_limit, &
         move_limit_default)

    xmin = xmin_const
    xmax = xmax_const

    ! ------------------------------------------------------------------------ !
    ! Initialize the MMA object with the parameters read from json. The
    ! parameters that only apply with constraints are only read when there
    ! are any: the iteration limit, the smallest barrier parameter and the
    ! bisection safeguard of the subsolvers, which a problem without
    ! constraints does not use; a0, the coefficient of z, which only exists
    ! with constraints; and the scale and the automatic scale, which is taken
    ! from the value of the first constraint, and only apply to the
    ! constraints.

    scale = scale_default
    auto_scale = .false.
    if (m .gt. 0) then
       ! Based on the Cpp Code by Niels
       call json_get_or_lookup_or_default(json, 'mma.epsimin', epsimin, &
            1.0e-9_rp * sqrt(real(m + n_global, rp)))
       call json_get_or_lookup_or_default(json, 'mma.max_iter', max_iter, &
            max_iter_default)
       call json_get_or_default(json, 'mma.bisection', bisection, &
            dip_bisection_default)

       call json_get_or_lookup_or_default(json, 'mma.scale', scale, &
            scale_default)
       call json_get_or_default(json, 'mma.auto_scale', auto_scale, &
            auto_scale_default)

       call json_get_or_lookup_or_default(json, 'mma.a0', a0, a0_default)
       call json_get_or_lookup_or_default(json, 'mma.a', a_const, &
            a_default)
       call json_get_or_lookup_or_default(json, 'mma.c', c_const, &
            c_default)
       call json_get_or_lookup_or_default(json, 'mma.d', d_const, &
            d_default)

       allocate(a(m), c(m), d(m))
       a = a_const
       c = c_const
       d = d_const

       call this%init(x, n, m, a0, a, c, d, xmin, xmax, &
            max_iter, epsimin, asyinit, asyincr, asydecr, bcknd, subsolver, &
            move_limit, bisection)
    else
       call this%init(x, n, m, xmin = xmin, xmax = xmax, asyinit = asyinit, &
            asyincr = asyincr, asydecr = asydecr, bcknd = bcknd, &
            subsolver = subsolver, move_limit = move_limit)
    end if

  end subroutine mma_init_from_json

  !> Deallocate mma object
  subroutine mma_free(this)
    class(mma_t), intent(inout) :: this
    ! Deallocate the internal vectors
    call this%xold1%free()
    call this%xold2%free()
    call this%alpha%free()
    call this%beta%free()
    call this%a%free()
    call this%c%free()
    call this%d%free()
    call this%low%free()
    call this%upp%free()
    call this%xmax%free()
    call this%xmin%free()
    call this%p0j%free()
    call this%q0j%free()
    call this%bi%free()
    call this%y%free()
    call this%lambda%free()
    call this%s%free()
    call this%mu%free()
    call this%xsi%free()
    call this%eta%free()

    ! Deallocate the internal dummy matrices
    call this%pij%free()
    call this%qij%free()
    call this%scratch%free()

    ! Release the solver handle and the buffers that the device linear solver
    ! keeps between solves
    if (NEKO_BCKND_DEVICE .eq. 1) call device_solve_linear_system_free()

    ! The parameters that only exist with constraints, so that none survives
    ! into an object without constraints initialised after one with
    this%max_iter = 0
    this%epsimin = 0.0_rp
    this%bisection = .false.
    this%z = 0.0_rp
    this%zeta = 0.0_rp
    this%a0 = 0.0_rp

    this%is_initialized = .false.
    this%is_updated = .false.
  end subroutine mma_free

  !> Initialize the mma object from its components
  !! @param this The mma object.
  !! @param x The initial design variables, stored as the two previous
  !! iterates.
  !! @param n Number of design variables on this rank.
  !! @param m Number of constraints.
  !! @param a0 MMA parameter \f$ a_0 \f$, the coefficient of z in the
  !! objective of the subproblem. Required when m > 0, not referenced when
  !! m = 0, as z only exists with constraints.
  !! @param a MMA parameters \f$ a_i \f$, of size m, the coefficients of z
  !! in the constraints. Required when m > 0, not referenced when m = 0.
  !! @param c MMA parameters \f$ c_i \f$, of size m, the linear penalties
  !! on y. Required when m > 0, not referenced when m = 0.
  !! @param d MMA parameters \f$ d_i \f$, of size m, the quadratic
  !! penalties on y. Required when m > 0, not referenced when m = 0.
  !! @param xmin Lower bounds of the design variables, of size n.
  !! @param xmax Upper bounds of the design variables, of size n.
  !! @param max_iter Max iterations for the subproblem (default 100). Not
  !! referenced when m = 0, as the subproblem is then solved in closed form.
  !! @param epsimin Smallest barrier parameter of the subsolvers, must be
  !! positive (default 1e-9 * sqrt(m + n_global)). Not referenced when
  !! m = 0.
  !! @param asyinit Initial asymptote distance (default 0.2).
  !! @param asyincr Asymptote expansion (default 1.05).
  !! @param asydecr Asymptote contraction (default 0.65).
  !! @param bcknd Backend, "cpu" or "device" (default "cpu" on a host
  !! build, "device" on a device build).
  !! @param subsolver Subsolver type (default "dip").
  !! @param move_limit Move limit for updating the design variables
  !! (default 0.2).
  !! @param bisection Bracket and bisection safeguard in the dip
  !! subsolver, for a single constraint only (default false). Not
  !! referenced when m = 0.
  subroutine mma_init_from_components(this, x, n, m, a0, a, c, d, xmin, xmax, &
       max_iter, epsimin, asyinit, asyincr, asydecr, bcknd, subsolver, &
       move_limit, bisection)
    ! ----------------------------------------------------- !
    ! Initializing the mma object and all the parameters    !
    ! required for MMA method. (a_i, c_i, d_i, ...)         !
    ! x: the design varaibles(DV), n: number of DV,         !
    ! m: number of constraints                              !
    !                                                       !
    ! Note that residumax & residunorm of the KKT conditions!
    ! are initialized with huge(0.0_rp). This is done to    !
    ! avoid unnecessary extra computation of KKT norms for  !
    ! the initial design.                                   !
    ! ----------------------------------------------------- !
    class(mma_t), intent(inout) :: this
    integer, intent(in) :: n, m
    type(vector_t), intent(in) :: x
    ! -------------------------------------------------------------------!
    !      Internal parameters for MMA                                   !
    !      Minimize  f_0(x) + a_0*z + sum( c_i*y_i + 0.5*d_i*(y_i)^2 )   !
    !    subject to  f_i(x) - a_i*z - y_i <= 0,  i = 1,...,m             !
    !                xmin_j <= x_j <= xmax_j,    j = 1,...,n             !
    !                z >= 0,   y_i >= 0,         i = 1,...,m             !
    ! -------------------------------------------------------------------!
    real(kind=rp), intent(in), dimension(n) :: xmax, xmin
    real(kind=rp), intent(in), dimension(m), optional :: a, c, d
    real(kind=rp), intent(in), optional :: a0
    integer, intent(in), optional :: max_iter
    real(kind=rp), intent(in), optional :: epsimin, asyinit, asyincr, asydecr
    real(kind=rp), intent(in), optional :: move_limit
    character(len=*), intent(in), optional :: bcknd, subsolver
    logical, intent(in), optional :: bisection
    character(len=256) :: log_msg
    integer :: i, ierr

    call this%free()
    call this%scratch%init()

    this%n = n
    this%m = m
    this%unconstrained_problem = m .eq. 0

    if (.not. this%unconstrained_problem .and. .not. (present(a0) .and. &
         present(a) .and. present(c) .and. present(d))) then
       call neko_error("MMA: the parameters a0, a, c and d are required " // &
            "when there are constraints.")
       return
    end if

    call mma_vector_init(this%xold1, n)
    call mma_vector_init(this%xold2, n)
    this%xold1 = x
    this%xold2 = x
    ! On device builds the assignment copies device memory only, while the
    ! cpu backend keeps its state on the host
    if (NEKO_BCKND_DEVICE .eq. 1) then
       call this%xold1%copy_from(DEVICE_TO_HOST, sync = .false.)
       call this%xold2%copy_from(DEVICE_TO_HOST, sync = .true.)
    end if

    call mma_vector_init(this%alpha, n)
    call mma_vector_init(this%beta, n)

    call mma_vector_init(this%low, n)
    call mma_vector_init(this%upp, n)
    call mma_vector_init(this%xmax, n)
    call mma_vector_init(this%xmin, n)

    !internal dummy variables for MMA
    call mma_vector_init(this%p0j, n)
    call mma_vector_init(this%q0j, n)

    ! The parameters, the subproblem terms and the duals of the constraints
    if (.not. this%unconstrained_problem) then
       this%z = 0.0_rp
       this%zeta = 0.0_rp
       this%a0 = a0
       call this%a%init(m)
       call this%c%init(m)
       call this%d%init(m)

       call this%pij%init(m, n)
       call this%qij%init(m, n)
       call this%bi%init(m)

       ! Necessary for KKT check after updating df0dx, fval, dfdx
       call this%y%init(m)
       call this%lambda%init(m)
       call this%s%init(m)
       call this%mu%init(m)
       call mma_vector_init(this%xsi, n)
       call mma_vector_init(this%eta, n)

       this%a%x = a
       this%c%x = c
       this%d%x = d
    end if

    ! Set the bounds for the design variable based on the problem
    this%xmax%x = xmax
    this%xmin%x = xmin

    if (NEKO_BCKND_DEVICE .eq. 1) then
       if (.not. this%unconstrained_problem) then
          call this%a%copy_from(HOST_TO_DEVICE, sync = .false.)
          call this%c%copy_from(HOST_TO_DEVICE, sync = .false.)
          call this%d%copy_from(HOST_TO_DEVICE, sync = .false.)
       end if
       call this%xmax%copy_from(HOST_TO_DEVICE, sync = .false.)
       call this%xmin%copy_from(HOST_TO_DEVICE, sync = .true.)
    end if

    ! Set KKT norms to a large number for the initial design
    this%residumax = huge(0.0_rp)
    this%residunorm = huge(0.0_rp)

    ! Sync parameters across MPI
    call MPI_Allreduce(n, this%n_global, 1, MPI_INTEGER, MPI_SUM, neko_comm, &
         ierr)

    ! ------------------------------------------------------------------------ !
    ! Assign defaults if nothing is parsed

    ! Following parameters are set based on eq.3.8
    if (.not. present(asyinit)) this%asyinit = asyinit_default
    if (.not. present(asyincr)) this%asyincr = asyincr_default
    if (.not. present(asydecr)) this%asydecr = asydecr_default
    if (.not. present(move_limit)) this%move_limit = move_limit_default

    ! Set default backend based on NEKO_BCKND_DEVICE
    if (.not. present(bcknd) .and. NEKO_BCKND_DEVICE .eq. 0) then
       this%bcknd = "cpu"
    else if (.not. present(bcknd)) then
       this%bcknd = "device"
    end if

    ! Set default subsolver
    if (.not. present(subsolver)) this%subsolver = subsolver_default

    ! Assign values from inputs when present
    if (present(asyinit)) this%asyinit = asyinit
    if (present(asyincr)) this%asyincr = asyincr
    if (present(asydecr)) this%asydecr = asydecr
    if (present(move_limit)) this%move_limit = move_limit
    if (present(bcknd)) this%bcknd = bcknd
    if (present(subsolver)) this%subsolver = subsolver

    ! The backend selects the implementation of the update and the KKT check
    if (this%bcknd .ne. "cpu" .and. this%bcknd .ne. "device") then
       call neko_error("MMA: unknown backend '" // trim(this%bcknd) // &
            "', expected 'cpu' or 'device'.")
    end if

    ! The parameters of the subsolvers of the constraints, which a problem
    ! without constraints does not use
    if (.not. this%unconstrained_problem) then
       ! Based on the Cpp Code by Niels
       this%max_iter = max_iter_default
       if (present(max_iter)) this%max_iter = max_iter
       this%epsimin = 1.0e-9_rp * sqrt(real(this%m + this%n_global, rp))
       if (present(epsimin)) this%epsimin = epsimin
       this%bisection = dip_bisection_default
       if (present(bisection)) this%bisection = bisection

       ! The subsolvers reduce epsilon towards epsimin by factors of 10
       if (.not. (this%epsimin .gt. 0.0_rp)) then
          call neko_error("MMA: epsimin must be positive.")
       end if

       ! The safeguard exists in the dip subsolver for a single constraint
       ! only
       if (this%bisection .and. this%subsolver .ne. "dip") then
          call neko_error("MMA: DIP bisection requires subsolver 'dip'.")
       end if
       if (this%bisection .and. this%m .ne. 1) then
          call neko_error("MMA: DIP bisection requires a single constraint.")
       end if
    end if

    call neko_log%section('MMA Parameters')

    call neko_log%message('backend    ' // trim(this%bcknd))
    call neko_log%message('subsolver  ' // trim(this%subsolver))

    write(log_msg, '(A10,1X,I0)') 'n         ', this%n_global
    call neko_log%message(log_msg)
    write(log_msg, '(A10,1X,I0)') 'm         ', this%m
    call neko_log%message(log_msg)
    if (.not. this%unconstrained_problem) then
       write(log_msg, '(A10,1X,I0)') 'max_iter  ', this%max_iter
       call neko_log%message(log_msg)

       if (trim(this%subsolver) == 'dip') then
          write(log_msg, '(A10,1X,L1)') 'DIP bisect', this%bisection
          call neko_log%message(log_msg)
       end if

       write(log_msg, '(A10,1X,E11.5)') 'epsimin   ', this%epsimin
       call neko_log%message(log_msg)
    end if

    write(log_msg, '(A10,1X,E11.5)') 'asyinit   ', this%asyinit
    call neko_log%message(log_msg)
    write(log_msg, '(A10,1X,E11.5)') 'asyincr   ', this%asyincr
    call neko_log%message(log_msg)
    write(log_msg, '(A10,1X,E11.5)') 'asydecr   ', this%asydecr
    call neko_log%message(log_msg)
    write(log_msg, '(A10,1X,E11.5)') 'movelimit ', this%move_limit
    call neko_log%message(log_msg)

    if (.not. this%unconstrained_problem) then
       write(log_msg, '(A10,1X,E11.5)') 'a0        ', this%a0
       call neko_log%message(log_msg)
       call neko_log%message('Parameters a')
       do i = 1, this%m
          write(log_msg, '(3X,A,I2,A,E11.5)') 'a(', i, ') = ', this%a%x(i)
          call neko_log%message(log_msg)
       end do
       call neko_log%message('Parameters c')
       do i = 1, this%m
          write(log_msg, '(3X,A,I2,A,E11.5)') 'c(', i, ') = ', this%c%x(i)
          call neko_log%message(log_msg)
       end do
       call neko_log%message('Parameters d')
       do i = 1, this%m
          write(log_msg, '(3X,A,I2,A,E11.5)') 'd(', i, ') = ', this%d%x(i)
          call neko_log%message(log_msg)
       end do
    end if

    call neko_log%end_section()

    ! The object is correctly initialized
    this%is_initialized = .true.
  end subroutine mma_init_from_components

  ! ========================================================================== !
  ! Updator and KKT checker

  !> Call the update function based on the backend
  !! @param this The MMA object.
  !! @param iter The outer iteration number.
  !! @param x The design variables, updated in place.
  !! @param df0dx The sensitivities of the objective.
  !! @param fval The constraint values. Required when m > 0, not referenced
  !! when m = 0.
  !! @param dfdx The constraint sensitivities. Required when m > 0, not
  !! referenced when m = 0.
  subroutine mma_update_vector(this, iter, x, df0dx, fval, dfdx)
    class(mma_t), intent(inout) :: this
    integer, intent(in) :: iter
    type(vector_t), intent(inout) :: x
    type(vector_t), intent(inout) :: df0dx
    type(vector_t), intent(inout), optional :: fval
    type(matrix_t), intent(inout), optional :: dfdx
    real(kind=rp) :: x_empty(0), df0dx_empty(0)

    if (this%unconstrained_problem) then
       call mma_update_unconstrained_vector(this, iter, x, df0dx)
       return
    end if
    if (.not. this%has_constraint_data(present(fval), present(dfdx))) then
       call neko_error(missing_constraint_data)
       return
    end if

    call profiler_start_region('FullMMAupdate')
    ! Select backend type
    select case (this%bcknd)

    case ("cpu")
       if (NEKO_BCKND_DEVICE .eq. 1) then
          call x%copy_from(DEVICE_TO_HOST, sync = .false.)
          call df0dx%copy_from(DEVICE_TO_HOST, sync = .false.)
          call fval%copy_from(DEVICE_TO_HOST, sync = .false.)
          call dfdx%copy_from(DEVICE_TO_HOST, sync = .true.)
       end if

       ! The host arrays of the design and its sensitivities may be
       ! unallocated on a rank without design variables
       if (this%n .gt. 0) then
          call mma_update_cpu(this, iter, x%x, df0dx%x, fval%x, dfdx%x)
       else
          call mma_update_cpu(this, iter, x_empty, df0dx_empty, fval%x, &
               dfdx%x)
       end if

       if (NEKO_BCKND_DEVICE .eq. 1) then
          call x%copy_from(HOST_TO_DEVICE, sync = .true.)
       end if

    case ("device")
       call mma_update_device(this, iter, x%x_d, df0dx%x_d, fval%x_d, dfdx%x_d)
    case default
       call neko_error('mma_update_vector: Unknown backend: ' // &
            trim(this%bcknd))
    end select
    call profiler_end_region('FullMMAupdate')
  end subroutine mma_update_vector

  !> Call the update function of a problem without constraints based on the
  !! backend
  !! @param this The MMA object, with m = 0.
  !! @param iter The outer iteration number.
  !! @param x The design variables, updated in place.
  !! @param df0dx The sensitivities of the objective.
  subroutine mma_update_unconstrained_vector(this, iter, x, df0dx)
    class(mma_t), intent(inout) :: this
    integer, intent(in) :: iter
    type(vector_t), intent(inout) :: x
    type(vector_t), intent(inout) :: df0dx
    real(kind=rp) :: x_empty(0), df0dx_empty(0)

    call profiler_start_region('FullMMAupdate')
    select case (this%bcknd)
    case ("cpu")
       if (NEKO_BCKND_DEVICE .eq. 1) then
          call x%copy_from(DEVICE_TO_HOST, sync = .false.)
          call df0dx%copy_from(DEVICE_TO_HOST, sync = .true.)
       end if

       ! The host arrays of the design and its sensitivities may be
       ! unallocated on a rank without design variables
       if (this%n .gt. 0) then
          call mma_update_cpu(this, iter, x%x, df0dx%x)
       else
          call mma_update_cpu(this, iter, x_empty, df0dx_empty)
       end if

       if (NEKO_BCKND_DEVICE .eq. 1) then
          call x%copy_from(HOST_TO_DEVICE, sync = .true.)
       end if

    case ("device")
       call mma_update_device(this, iter, x%x_d, df0dx%x_d)
    case default
       call neko_error('mma_update_vector: Unknown backend: ' // &
            trim(this%bcknd))
    end select
    call profiler_end_region('FullMMAupdate')
  end subroutine mma_update_unconstrained_vector

  !> Call the KKT ckeck function based on the backend
  !! @param this The MMA object.
  !! @param x The design variables.
  !! @param df0dx The sensitivities of the objective.
  !! @param fval The constraint values. Required when m > 0, not referenced
  !! when m = 0.
  !! @param dfdx The constraint sensitivities. Required when m > 0, not
  !! referenced when m = 0.
  subroutine mma_KKT_vector(this, x, df0dx, fval, dfdx)
    class(mma_t), intent(inout) :: this
    type(vector_t), intent(inout) :: x, df0dx
    type(vector_t), intent(inout), optional :: fval
    type(matrix_t), intent(inout), optional :: dfdx
    real(kind=rp) :: x_empty(0), df0dx_empty(0)

    if (this%unconstrained_problem) then
       call mma_KKT_unconstrained_vector(this, x, df0dx)
       return
    end if
    if (.not. this%has_constraint_data(present(fval), present(dfdx))) then
       call neko_error(missing_constraint_data)
       return
    end if

    ! Select backend type
    select case (this%bcknd )
    case ("cpu")
       if (NEKO_BCKND_DEVICE .eq. 1) then
          call x%copy_from(DEVICE_TO_HOST, sync = .false.)
          call df0dx%copy_from(DEVICE_TO_HOST, sync = .false.)
          call fval%copy_from(DEVICE_TO_HOST, sync = .false.)
          call dfdx%copy_from(DEVICE_TO_HOST, sync = .true.)
       end if

       ! The host arrays of the design and its sensitivities may be
       ! unallocated on a rank without design variables
       if (this%n .gt. 0) then
          call mma_KKT_cpu(this, x%x, df0dx%x, fval%x, dfdx%x)
       else
          call mma_KKT_cpu(this, x_empty, df0dx_empty, fval%x, dfdx%x)
       end if
    case ("device")
       call mma_KKT_device(this, x%x_d, df0dx%x_d, fval%x_d, dfdx%x_d)
    case default
       call neko_error('mma_KKT_vector: Unknown backend: ' // &
            trim(this%bcknd))
    end select
  end subroutine mma_KKT_vector

  !> Call the KKT check function of a problem without constraints based on
  !! the backend
  !! @param this The MMA object, with m = 0.
  !! @param x The design variables.
  !! @param df0dx The sensitivities of the objective.
  subroutine mma_KKT_unconstrained_vector(this, x, df0dx)
    class(mma_t), intent(inout) :: this
    type(vector_t), intent(inout) :: x, df0dx
    real(kind=rp) :: x_empty(0), df0dx_empty(0)

    select case (this%bcknd)
    case ("cpu")
       if (NEKO_BCKND_DEVICE .eq. 1) then
          call x%copy_from(DEVICE_TO_HOST, sync = .false.)
          call df0dx%copy_from(DEVICE_TO_HOST, sync = .true.)
       end if

       ! The host arrays of the design and its sensitivities may be
       ! unallocated on a rank without design variables
       if (this%n .gt. 0) then
          call mma_KKT_cpu(this, x%x, df0dx%x)
       else
          call mma_KKT_cpu(this, x_empty, df0dx_empty)
       end if
    case ("device")
       call mma_KKT_device(this, x%x_d, df0dx%x_d)
    case default
       call neko_error('mma_KKT_vector: Unknown backend: ' // &
            trim(this%bcknd))
    end select
  end subroutine mma_KKT_unconstrained_vector

  ! ========================================================================== !
  ! IO Functions

  !> Save the mma checkpoint to a file based on file suffix.
  !! @param this The mma object.
  !! @param filename The name of the file to save the checkpoint.
  !! @param overwrite Whether to overwrite the file if it exists.
  subroutine mma_save_checkpoint(this, filename, overwrite)
    class(mma_t), intent(inout) :: this
    character(len=*), intent(in) :: filename
    logical, intent(in), optional :: overwrite
    character(len=12) :: file_ext

    ! Get the file extension
    call filename_suffix(filename, file_ext)

    select case (trim(file_ext))
    case ('h5', 'hdf5', 'hf5')
       call mma_save_checkpoint_hdf5(this, filename, overwrite)
    case default
       call neko_error('mma_save_checkpoint: Unsupported file format: ' // &
            trim(file_ext))
    end select

  end subroutine mma_save_checkpoint

  !> Load the mma checkpoint from a file based on file suffix.
  !! @param this The mma object.
  !! @param filename The name of the file to load the checkpoint from.
  subroutine mma_load_checkpoint(this, filename)
    class(mma_t), intent(inout) :: this
    character(len=*), intent(in) :: filename
    character(len=12) :: file_ext

    ! Get the file extension
    call filename_suffix(filename, file_ext)

    select case (trim(file_ext))
    case ('h5', 'hdf5', 'hf5')
       call mma_load_checkpoint_hdf5(this, filename)
    case default
       call neko_error('mma_load_checkpoint: Unsupported file format: ' // &
            trim(file_ext))
    end select
  end subroutine mma_load_checkpoint

  ! ========================================================================== !
  ! Getters and setters

  !> Get the number of design variables (nloc)
  pure function mma_get_n(this) result(n)
    class(mma_t), intent(in) :: this
    integer :: n
    n = this%n
  end function mma_get_n

  !> Get the number of constriants
  pure function mma_get_m(this) result(m)
    class(mma_t), intent(in) :: this
    integer :: m
    m = this%m
  end function mma_get_m

  !> Get L^{inf} norm (Max Norm) of the KKT conditions
  pure function mma_get_residumax(this) result(residumax)
    class(mma_t), intent(in) :: this
    real(kind=rp) :: residumax
    residumax = this%residumax
  end function mma_get_residumax

  !> Get L^{2} norm (Euclidean Norm) of the KKT conditions
  pure function mma_get_residunorm(this) result(residunorm)
    class(mma_t), intent(in) :: this
    real(kind=rp) :: residunorm
    residunorm = this%residunorm
  end function mma_get_residunorm

  !> Get the maximum number of iterations for the mma_subsolve inner loop.
  !! It is 0 without constraints, as the subproblem is then solved in closed
  !! form.
  !! @param this The MMA object.
  pure function mma_get_max_iter(this) result(max_iter_value)
    class(mma_t), intent(in) :: this
    integer :: max_iter_value
    max_iter_value = this%max_iter
  end function mma_get_max_iter

  !> Get whether the dip subsolver safeguards its dual iteration by a
  !! bracket and bisection. It is false without constraints.
  !! @param this The MMA object.
  pure function mma_get_bisection(this) result(bisection)
    class(mma_t), intent(in) :: this
    logical :: bisection
    bisection = this%bisection
  end function mma_get_bisection

  !> Get the maximum number of iterations for the mma_subsolve inner loop
  pure function mma_get_backend_and_subsolver(this) result(backend_subsolver)
    class(mma_t), intent(in) :: this
    character(len=:), allocatable :: backend_subsolver
    character(len=:), allocatable :: backend

    if (NEKO_BCKND_CUDA .eq. 1) then
       backend = "cuda"
    else if (NEKO_BCKND_HIP .eq. 1) then
       backend = "hip"
    else if (NEKO_BCKND_OPENCL .eq. 1) then
       backend = "opencl"
    else
       backend = "cpu"
    end if

    backend_subsolver = 'backend:' // trim(backend) // ', subsolver:' // &
         trim(this%subsolver)
  end function mma_get_backend_and_subsolver

  ! ========================================================================== !
  ! Private utilities

  !> Whether the constraint data needed by the problem was passed: none
  !! without constraints, the values and the sensitivities with constraints.
  !! @param this The MMA object.
  !! @param has_fval Whether the constraint values were passed.
  !! @param has_dfdx Whether the constraint sensitivities were passed.
  !! @return `.true.` if the problem has no constraints, or if both were
  !! passed.
  pure function mma_has_constraint_data(this, has_fval, has_dfdx) &
       result(has_data)
    class(mma_t), intent(in) :: this
    logical, intent(in) :: has_fval, has_dfdx
    logical :: has_data

    has_data = this%unconstrained_problem .or. (has_fval .and. has_dfdx)

  end function mma_has_constraint_data

  !> Initialise a vector of n design variables, with a host array also for
  !! n = 0. vector_t leaves the host array of an empty vector unallocated,
  !! but the cpu backend references the host arrays of these vectors on every
  !! rank, so a rank without design variables gets zero-size ones. They are
  !! allocated before the vector is initialised, which then keeps them and
  !! does not pass an unallocated array on.
  !! @param v The vector.
  !! @param n The number of design variables on this rank.
  subroutine mma_vector_init(v, n)
    type(vector_t), intent(inout) :: v
    integer, intent(in) :: n

    if (n .eq. 0 .and. .not. allocated(v%x)) allocate(v%x(0))
    call v%init(n)

  end subroutine mma_vector_init

  !> Copy all internal vectors/matrices between host and device.
  !! Only the device backend keeps the state on the device. With the cpu
  !! backend the live state is on the host and the device copies are stale,
  !! so nothing is copied.
  !! @param this The MMA object.
  !! @param direction HOST_TO_DEVICE or DEVICE_TO_HOST.
  !! @param sync Whether to synchronise after the last copy.
  subroutine mma_copy_from(this, direction, sync)
    class(mma_t), intent(inout) :: this
    integer, intent(in) :: direction
    logical, intent(in) :: sync

    if (this%bcknd .ne. "device") return

    call this%xold1%copy_from(direction, sync = .false.)
    call this%xold2%copy_from(direction, sync = .false.)
    call this%xmax%copy_from(direction, sync = .false.)
    call this%xmin%copy_from(direction, sync = .false.)

    call this%low%copy_from(direction, sync = .false.)
    call this%upp%copy_from(direction, sync = .false.)

    call this%p0j%copy_from(direction, sync = .false.)
    call this%q0j%copy_from(direction, sync = .false.)
    call this%alpha%copy_from(direction, sync = .false.)

    ! Without constraints the state ends here
    if (this%unconstrained_problem) then
       call this%beta%copy_from(direction, sync = sync)
       return
    end if
    call this%beta%copy_from(direction, sync = .false.)

    call this%a%copy_from(direction, sync = .false.)
    call this%c%copy_from(direction, sync = .false.)
    call this%d%copy_from(direction, sync = .false.)
    call this%y%copy_from(direction, sync = .false.)
    call this%s%copy_from(direction, sync = .false.)

    call this%pij%copy_from(direction, sync = .false.)
    call this%qij%copy_from(direction, sync = .false.)
    call this%bi%copy_from(direction, sync = .false.)

    call this%lambda%copy_from(direction, sync = .false.)
    call this%mu%copy_from(direction, sync = .false.)
    call this%xsi%copy_from(direction, sync = .false.)
    call this%eta%copy_from(direction, sync = sync)

  end subroutine mma_copy_from

  ! ========================================================================== !
  ! Dummy implementations for module procedures

#if !HAVE_HDF5
  module subroutine mma_save_checkpoint_hdf5(object, filename, overwrite)
    class(mma_t), intent(inout) :: object
    character(len=*), intent(in) :: filename
    logical, intent(in), optional :: overwrite
    call neko_error('mma: HDF5 support not enabled rebuild with HAVE_HDF5')
  end subroutine mma_save_checkpoint_hdf5

  module subroutine mma_load_checkpoint_hdf5(object, filename)
    class(mma_t), intent(inout) :: object
    character(len=*), intent(in) :: filename
    call neko_error('mma: HDF5 support not enabled rebuild with HAVE_HDF5')
  end subroutine mma_load_checkpoint_hdf5
#endif

end module mma
