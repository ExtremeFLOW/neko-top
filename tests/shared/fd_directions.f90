!> Perturbation directions of the finite-difference sensitivity check.
!!
!! The check in `sensitivity` compares the analytic sensitivity with a
!! one-sided finite difference along a few directions \f$d\f$ of the design,
!! each paired with the sensitivity as \f$D = \sum_j s_j d_j\f$. This module
!! builds those directions and their pairings. It works on host arrays and
!! global reductions only; the one routine that needs the mesh,
!! `fd_assemble`, takes the gather-scatter handle as an argument. That keeps
!! the arithmetic testable in pFUnit without a simulation.
!!
!! **Directions.** Each direction is \f$d = \sigma\,\omega/\max\omega\f$ with
!! \f$\omega \ge 0\f$ and \f$\sigma = +1\f$ where the design is at most 0.5,
!! \f$-1\f$ elsewhere, so that a step of at most 0.5 along \f$d\f$ keeps the
!! design in \f$[0, 1]\f$:
!!  * `void`: a smooth weight where \f$\sigma = +1\f$;
!!  * `solid`: the same weight where \f$\sigma = -1\f$;
!!  * `gradient`: the dominant half of \f$\sigma G\f$, \f$G\f$ the assembled
!!    sensitivity;
!!  * `local`: one design node, the one the historical single-point check
!!    selected (`fd_local_select`), with every copy of it.
!!
!! **Pairing and normalisation.** \f$D = \sum_j s_j d_j\f$ over every local
!! copy on every rank, with `s` one entry per copy. \f$d\f$ is single-valued,
!! so this is the assembled gradient paired with the direction; the mass
!! weighting is already inside `s`. Errors are normalised by
!! \f$S = \sum_j |s_j|\,|d_j|\f$, or by the largest \f$|s_j|\f$ when that is
!! larger for `void` and `solid`, so a pairing that cancels needs no guard.
!! `local` is the exception: `sensitivity` normalises it by \f$|D|\f$, as
!! the historical single-point check did. The two agree when the copies of
!! the node have sensitivities of one sign; otherwise \f$S > |D|\f$ and
!! \f$S\f$ would shrink the error.
!!
!! **Sign convention.** Each direction carries a reporting sign \f$t\f$, the
!! sign of \f$\sum_j d_j\f$ (+1 when that is zero). A step \f$h > 0\f$ along
!! \f$d\f$ is reported as the signed step \f$t h\f$ along \f$t d\f$, and the
!! pairing as \f$t D\f$. For `local`, \f$t = \sigma\f$ at the node, which is
!! the sign the historical check gave its step, so the `local` rows carry the
!! same perturbation, difference quotient and error as that check did.
module fd_directions
  use num_types, only: rp, i8
  use math, only: glsum, glmax, glmin, glamax, glimax, glsc2, abscmp
  use vector, only: vector_t
  use gather_scatter, only: gs_t, GS_OP_ADD
  use neko_config, only: NEKO_BCKND_DEVICE
  use device, only: device_memcpy, DEVICE_TO_HOST, HOST_TO_DEVICE
  use comm, only: pe_rank, NEKO_COMM
  use mpi_f08, only: MPI_Exscan, MPI_SUM, MPI_INTEGER8
  use utils, only: neko_error
  implicit none
  private

  !> Identifiers of the four directions, also their order in a run.
  integer, parameter, public :: FD_DIR_VOID = 1
  integer, parameter, public :: FD_DIR_SOLID = 2
  integer, parameter, public :: FD_DIR_GRADIENT = 3
  integer, parameter, public :: FD_DIR_LOCAL = 4
  integer, parameter, public :: FD_N_DIRECTIONS = 4

  !> Names of the directions, indexed by identifier.
  character(len=8), parameter, public :: fd_direction_names(4) = &
       [character(len=8) :: 'void', 'solid', 'gradient', 'local']

  !> One perturbation direction and its pairing with the sensitivity.
  type, public :: fd_direction_t
     !> Identifier, one of the `FD_DIR_*` constants.
     integer :: id = 0
     !> Single-valued direction, one entry per local design copy.
     real(kind=rp), allocatable :: d(:)
     !> Pairing \f$D = \sum_j s_j d_j\f$.
     real(kind=rp) :: pairing = 0.0_rp
     !> Absolute pairing \f$S = \sum_j |s_j|\,|d_j|\f$.
     real(kind=rp) :: abs_pairing = 0.0_rp
     !> Normaliser of the errors.
     real(kind=rp) :: scale = 0.0_rp
     !> \f$|D| / S\f$.
     real(kind=rp) :: kappa = 0.0_rp
     !> Reporting sign, see the module header.
     real(kind=rp) :: sign = 1.0_rp
     !> Number of design nodes the direction moves.
     real(kind=rp) :: n_active = 0.0_rp
   contains
     procedure, pass(this) :: init => fd_direction_init
     procedure, pass(this) :: free => fd_direction_free
  end type fd_direction_t

  public :: fd_direction_weights, fd_local_select, fd_assemble, &
       fd_normalise, fd_pairing, fd_reporting_sign, fd_smooth_weight, &
       fd_global_offset

contains

  !> Initialise a direction of `n` entries, all zero.
  !! @param id Identifier, one of the `FD_DIR_*` constants.
  !! @param n Number of local design copies.
  subroutine fd_direction_init(this, id, n)
    class(fd_direction_t), intent(inout) :: this
    integer, intent(in) :: id
    integer, intent(in) :: n

    call this%free()
    if (id .lt. 1 .or. id .gt. FD_N_DIRECTIONS) then
       call neko_error('fd_direction_t: unknown direction identifier')
    end if
    this%id = id
    allocate(this%d(n))
    this%d = 0.0_rp

  end subroutine fd_direction_init

  !> Free a direction.
  subroutine fd_direction_free(this)
    class(fd_direction_t), intent(inout) :: this

    if (allocated(this%d)) deallocate(this%d)
    this%id = 0
    this%pairing = 0.0_rp
    this%abs_pairing = 0.0_rp
    this%scale = 0.0_rp
    this%kappa = 0.0_rp
    this%sign = 1.0_rp
    this%n_active = 0.0_rp

  end subroutine fd_direction_free

  !> Non-negative weight of a global direction.
  !!
  !! `void` and `solid` take the smooth weight on their side of the design;
  !! `gradient` takes \f$\max(c_g a, 0)\f$ with \f$a = \sigma G\f$ and
  !! \f$c_g = +1\f$ when the sum of \f$a^2/\mathrm{copies}\f$ over
  !! \f$a > 0\f$ is at least the sum over \f$a < 0\f$, else \f$-1\f$, so that
  !! every term of its pairing has the same sign. `local` is not a weight and
  !! is refused; see `fd_local_select`.
  !!
  !! Collective: every rank must call this.
  !!
  !! @param kind `FD_DIR_VOID`, `FD_DIR_SOLID` or `FD_DIR_GRADIENT`.
  !! @param sigma Side of each copy, +1 or -1, single-valued.
  !! @param a \f$\sigma G\f$, single-valued.
  !! @param w Smooth weight, single-valued.
  !! @param copies Number of copies of each node.
  !! @param n Number of local design copies.
  !! @param omega The weight.
  !! @param c_g (Optional) The sign chosen for `gradient`.
  subroutine fd_direction_weights(kind, sigma, a, w, copies, n, omega, c_g)
    integer, intent(in) :: kind
    real(kind=rp), intent(in) :: sigma(:), a(:), w(:), copies(:)
    integer, intent(in) :: n
    real(kind=rp), intent(out) :: omega(:)
    real(kind=rp), intent(out), optional :: c_g

    real(kind=rp) :: work(2), positive, negative, sign_g
    integer :: j

    sign_g = 1.0_rp
    select case (kind)
    case (FD_DIR_VOID)
       do j = 1, n
          omega(j) = merge(w(j), 0.0_rp, sigma(j) .gt. 0.0_rp)
       end do
    case (FD_DIR_SOLID)
       do j = 1, n
          omega(j) = merge(w(j), 0.0_rp, sigma(j) .lt. 0.0_rp)
       end do
    case (FD_DIR_GRADIENT)
       work = 0.0_rp
       do j = 1, n
          if (a(j) .gt. 0.0_rp) work(1) = work(1) + a(j)**2 / copies(j)
          if (a(j) .lt. 0.0_rp) work(2) = work(2) + a(j)**2 / copies(j)
       end do
       positive = glsum(work(1:1), 1)
       negative = glsum(work(2:2), 1)
       if (positive .lt. negative) sign_g = -1.0_rp
       do j = 1, n
          omega(j) = max(sign_g * a(j), 0.0_rp)
       end do
    case default
       call neko_error('fd_direction_weights: not a global direction')
    end select
    if (present(c_g)) c_g = sign_g

  end subroutine fd_direction_weights

  !> Select the copy the historical single-point check probed.
  !!
  !! The largest \f$|s_j|\f$ over the local copies, first index on a rank,
  !! and among the ranks whose local maximum equals the global one to within
  !! `abscmp`, the highest rank. This is the regression driver's rule; on one
  !! rank it is the unit driver's `maxloc`. The tolerance of `abscmp` is part
  !! of the rule: mirror-image nodes on different ranks can hold maxima a few
  !! units of round-off apart, and an exact comparison would then pick a
  !! different node than the historical check. The highest tied rank is found
  !! by an integer reduction, so the choice is unique in any working
  !! precision.
  !!
  !! Collective: every rank must call this.
  !!
  !! @param s Per-copy sensitivity.
  !! @param n Number of local design copies.
  !! @param i Local index of the selected copy on the owning rank, -1 on
  !!        every other rank.
  subroutine fd_local_select(s, n, i)
    real(kind=rp), intent(in) :: s(:)
    integer, intent(in) :: n
    integer, intent(out) :: i

    real(kind=rp) :: local_max, global_max
    integer :: i_local, candidate(1), owner
    logical :: tie

    i_local = 0
    local_max = 0.0_rp
    if (n .gt. 0) then
       i_local = maxloc(abs(s(1:n)), dim = 1)
       local_max = abs(s(i_local))
    end if
    global_max = glamax(s, n)

    tie = n .gt. 0 .and. abscmp(local_max, global_max)
    candidate(1) = merge(pe_rank, -1, tie)
    owner = glimax(candidate, 1)

    i = -1
    if (tie .and. pe_rank .eq. owner) i = i_local

  end subroutine fd_local_select

  !> Sum a vector over the copies of each node, in place.
  !!
  !! On a device build the host values are copied to the device, summed
  !! there and copied back, so that the gather-scatter works on the array it
  !! is mapped to.
  !!
  !! @param gs_h Gather-scatter handle of the design's dofmap.
  !! @param v The vector, valid on the host on entry and on exit.
  subroutine fd_assemble(gs_h, v)
    type(gs_t), intent(inout) :: gs_h
    type(vector_t), intent(inout) :: v

    if (NEKO_BCKND_DEVICE .eq. 1) then
       call device_memcpy(v%x, v%x_d, v%size(), HOST_TO_DEVICE, .true.)
    end if
    call gs_h%op(v%x, v%size(), GS_OP_ADD)
    if (NEKO_BCKND_DEVICE .eq. 1) then
       call device_memcpy(v%x, v%x_d, v%size(), DEVICE_TO_HOST, .true.)
    end if

  end subroutine fd_assemble

  !> Build \f$d = \sigma\,\omega / \max\omega\f$.
  !!
  !! Collective: every rank must call this.
  !!
  !! @param sigma Side of each copy, +1 or -1.
  !! @param omega Non-negative, single-valued weight.
  !! @param n Number of local design copies.
  !! @param d The direction, of max norm 1.
  !! @param empty True when the weight is zero everywhere; `d` is then zero.
  subroutine fd_normalise(sigma, omega, n, d, empty)
    real(kind=rp), intent(in) :: sigma(:), omega(:)
    integer, intent(in) :: n
    real(kind=rp), intent(out) :: d(:)
    logical, intent(out) :: empty

    real(kind=rp) :: omega_max
    integer :: j

    omega_max = glmax(omega, n)
    empty = .not. (omega_max .gt. 0.0_rp)
    do j = 1, n
       d(j) = 0.0_rp
       if (.not. empty) d(j) = sigma(j) * omega(j) / omega_max
    end do

  end subroutine fd_normalise

  !> Pair a sensitivity with a direction.
  !!
  !! Plain sums over every local copy on every rank, accumulated and reduced
  !! in extended precision by `glsc2`. No multiplicity is applied: `s` holds
  !! one partial derivative per copy and `d` is single-valued, so the sum is
  !! the assembled gradient paired with `d`.
  !!
  !! Collective: every rank must call this.
  !!
  !! @param s Per-copy sensitivity.
  !! @param d Single-valued direction.
  !! @param n Number of local design copies.
  !! @param pairing \f$D = \sum_j s_j d_j\f$.
  !! @param abs_pairing \f$S = \sum_j |s_j|\,|d_j|\f$.
  subroutine fd_pairing(s, d, n, pairing, abs_pairing)
    real(kind=rp), intent(in) :: s(:), d(:)
    integer, intent(in) :: n
    real(kind=rp), intent(out) :: pairing, abs_pairing

    pairing = glsc2(s, d, n)
    abs_pairing = glsc2(abs(s(1:n)), abs(d(1:n)), n)

  end subroutine fd_pairing

  !> Reporting sign of a direction: the sign of \f$\sum_j d_j\f$, or +1.
  !!
  !! Collective: every rank must call this.
  !!
  !! @param d The direction.
  !! @param n Number of local design copies.
  !! @return +1 or -1.
  function fd_reporting_sign(d, n) result(t)
    real(kind=rp), intent(in) :: d(:)
    integer, intent(in) :: n
    real(kind=rp) :: t

    t = 1.0_rp
    if (glsum(d, n) .lt. 0.0_rp) t = -1.0_rp

  end function fd_reporting_sign

  !> Smooth weight in \f$[1/7, 1]\f$ from the coordinates.
  !!
  !! \f$w = (4 + \cos 2\pi(\xi - 0.15) + \cos 2\pi(\eta - 0.35)
  !! + \cos 2\pi(\zeta - 0.60)) / 7\f$, with \f$\xi, \eta, \zeta\f$ the
  !! coordinates normalised to the bounding box of the design (0 along an
  !! axis of zero extent). The phases differ so that no symmetry of the box
  !! makes the weight symmetric too.
  !!
  !! Collective: every rank must call this.
  !!
  !! @param cx x-coordinate of each copy.
  !! @param cy y-coordinate of each copy.
  !! @param cz z-coordinate of each copy.
  !! @param n Number of local design copies.
  !! @param w The weight.
  subroutine fd_smooth_weight(cx, cy, cz, n, w)
    real(kind=rp), intent(in) :: cx(:), cy(:), cz(:)
    integer, intent(in) :: n
    real(kind=rp), intent(out) :: w(:)

    real(kind=rp), parameter :: pi = 4.0_rp * atan(1.0_rp)
    real(kind=rp) :: lo(3), hi(3), xi, eta, zeta
    integer :: j

    lo = [glmin(cx, n), glmin(cy, n), glmin(cz, n)]
    hi = [glmax(cx, n), glmax(cy, n), glmax(cz, n)]
    do j = 1, n
       xi = 0.0_rp
       eta = 0.0_rp
       zeta = 0.0_rp
       if (hi(1) .gt. lo(1)) xi = (cx(j) - lo(1)) / (hi(1) - lo(1))
       if (hi(2) .gt. lo(2)) eta = (cy(j) - lo(2)) / (hi(2) - lo(2))
       if (hi(3) .gt. lo(3)) zeta = (cz(j) - lo(3)) / (hi(3) - lo(3))
       w(j) = (4.0_rp + cos(2.0_rp * pi * (xi - 0.15_rp)) + &
            cos(2.0_rp * pi * (eta - 0.35_rp)) + &
            cos(2.0_rp * pi * (zeta - 0.60_rp))) / 7.0_rp
    end do

  end subroutine fd_smooth_weight

  !> Offset of this rank's design copies in the concatenated design vector.
  !!
  !! Collective: every rank must call this.
  !!
  !! @param n Number of local design copies.
  !! @return The number held by all lower-numbered ranks together.
  function fd_global_offset(n) result(offset)
    integer, intent(in) :: n
    integer(kind=i8) :: offset

    integer(kind=i8) :: local(1), scanned(1)
    integer :: ierr

    local(1) = int(n, i8)
    scanned(1) = 0_i8
    call MPI_Exscan(local, scanned, 1, MPI_INTEGER8, MPI_SUM, NEKO_COMM, ierr)
    ! The result on rank 0 is undefined by the standard, so do not read it.
    if (pe_rank .eq. 0) scanned(1) = 0_i8
    offset = scanned(1)

  end function fd_global_offset

end module fd_directions
