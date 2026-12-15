!> Shared finite-difference sensitivity checker.
!!
!! This module is compiled into both the unit driver
!! (`tests/unit/sensitivity/problem_tester.f90`) and the regression driver
!! (`tests/regression/sensitivity/problem_tester.f90`). It compares the
!! analytic sensitivity \f$s\f$ of one objective or constraint with one-sided
!! finite differences along a few directions of the design, built by
!! `fd_directions`: `void`, `solid`, `gradient` and `local` (one design node,
!! the one the historical single-point check probed). A case may run a
!! subset (`optimization.fd_test_directions`).
!!
!! **Per direction.** With \f$q(h) = (F(x + h d) - F_0)/h\f$ and the pairing
!! \f$D = \sum_j s_j d_j\f$, the error at a step is \f$(q(h) - D)/N\f$, with
!! \f$N\f$ the normaliser of `fd_directions` (\f$|D|\f$ when every term of
!! the pairing has one sign), except for `local`, which keeps the historical
!! \f$\max(|D|, \epsilon)\f$. The error is written for every step, with its
!! two-point and three-point Richardson extrapolations to zero step. Signs
!! follow the reporting convention of `fd_directions`, under which the
!! `local` rows are those of the historical check.
!!
!! **Assertions,** made only after every row and verdict has been written,
!! and outside any rank guard:
!!  * the guards: the sensitivity is not identically zero
!!    (`fd_require_sensitivity`), the functional responds to the largest
!!    step of each direction (`fd_require_response`), and every functional
!!    value is finite;
!!  * without `optimization.fd_test_strict`: the two-point and the
!!    three-point extrapolated error at the smallest step are within the
!!    tolerance. The extrapolation removes the truncation of the one-sided
!!    difference, so what is asserted is the bias of the gradient rather
!!    than the step it was measured at. For `local` the first-order error at
!!    the smallest step, which is what the historical check asserted, is
!!    asserted as well until the bounds are re-derived for the extrapolated
!!    error;
!!  * with `optimization.fd_test_strict`: the criterion of `fd_criterion`
!!    on the first-order sweep of each direction, its verdict written to
!!    `FD_verdict_<case>.csv` with a leading direction column.
!!
!! **Steps.** `local` takes `optimization.fd_test_perturbations`
!! (default 1e-1 to 1e-4), the other directions
!! `optimization.fd_test_global_perturbations` (default 1e-2 to 1e-4).
!! Steps are positive magnitudes of at most 0.5; the direction carries the
!! sign.
!!
!! **Inner product.** The pairing is the Euclidean one on the nodal design
!! coefficients, with no further mass weighting, because the \f$B\f$
!! weighting is already inside the sensitivities the harness is handed: the
!! drivers call `design%convert_to_directional_derivative`, which
!! post-multiplies the adjoint's \f$L^2\f$ Riesz representative
!! \f$g_{L^2}\f$ by \f$B\f$, so what arrives here is \f$s = B g_{L^2}\f$,
!! the vector of partial derivatives with respect to the nodal coefficients.
!! Those are the variables the finite difference perturbs, so
!! \f$ \langle s, d\rangle_2 = d^\mathsf{T} B g_{L^2}
!!     = \int_\Omega g_{L^2}\, d \,\mathrm{d}\Omega \f$.
!! Applying \f$B\f$ a second time would count it twice.
!!
!! An unsteady problem is differentiated on a frozen time grid:
!! `freeze_time_grid` freezes the grid of the baseline run, which every
!! perturbed run then replays, and `unfreeze_time_grid` drops it again.
module sensitivity
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use simulation_m, only: simulation_t
  use design, only: design_t
  use utils, only: neko_error
  use num_types, only: rp, dp, i8
  use time_step_controller, only: time_step_controller_t, LANDING_TOL
  use math, only: abscmp, NEKO_EPS, glsum, glmin, glmax, glimax, glamax, &
       glsc2
  use vector, only: vector_t
  use neko_config, only: NEKO_BCKND_DEVICE
  use problem, only : problem_t
  use device, only: device_memcpy, DEVICE_TO_HOST, HOST_TO_DEVICE
  use comm, only: pe_rank, NEKO_COMM
  use mpi_f08, only: MPI_Allreduce, MPI_SUM, MPI_INTEGER8
  use gather_scatter, only : gs_t
  use json_module, only: json_file
  use json_utils, only: json_get, json_get_or_default, json_extract_item
  use fd_criterion, only: fd_strict_options_t, fd_verdict_t, fd_evaluate, &
       fd_verdict_print, fd_branch_name, fd_status_name, fd_c_hat_kind, &
       fd_extrapolate_two, fd_extrapolate_three, fd_min_richardson_ratio, &
       fd_min_order_ratios, FD_STATUS_FLOOR_EXCEEDED, FD_STATUS_UNREACHABLE
  use fd_directions, only: fd_direction_t, fd_direction_names, &
       fd_direction_weights, fd_local_select, fd_assemble, fd_normalise, &
       fd_pairing, fd_reporting_sign, fd_smooth_weight, fd_global_offset, &
       FD_DIR_VOID, FD_DIR_SOLID, FD_DIR_GRADIENT, FD_DIR_LOCAL, &
       FD_N_DIRECTIONS
  implicit none
  private

  public :: fd_target_t, fd_settings_t, fd_read_targets, &
       fd_read_strict_options, compute_sensitivity, evaluate_perturbed, &
       fd_require_sensitivity, fd_require_response, freeze_time_grid, &
       unfreeze_time_grid

  !> One thing a finite-difference driver checks: either the weighted total
  !! of every objective, or one individual constraint.
  !!
  !! A run checks a *list* of these, so that a case can gate on its objective
  !! and its constraints in the same invocation rather than being restricted
  !! to one or the other.
  type :: fd_target_t
     !> True when the target is the weighted total of all objectives, false
     !! when it is the constraint at `constraint_index`.
     logical :: is_objective = .true.
     !> 1-based index of the constraint to check. Meaningless, and ignored,
     !! when `is_objective` is true.
     integer :: constraint_index = 1
     !> Suffix appended to this target's CSV file names. Deliberately empty
     !! whenever the run has a single target, so that a one-target run keeps
     !! writing exactly `FD_check_<case>.csv`.
     character(len=32) :: suffix = ''
  end type fd_target_t

  !> The settings of a finite-difference check, read from the case file.
  type :: fd_settings_t
     !> Bound on the errors of the global directions.
     real(kind=rp) :: tolerance = 0.0_rp
     !> Bound on the errors of `local`.
     real(kind=rp) :: local_tolerance = 0.0_rp
     !> Steps of `local`, descending.
     real(kind=rp), allocatable :: local_steps(:)
     !> Steps of the global directions, descending.
     real(kind=rp), allocatable :: global_steps(:)
     !> Which directions run, indexed by direction identifier.
     logical :: use_direction(FD_N_DIRECTIONS) = .true.
     !> Settings of the strict criterion.
     type(fd_strict_options_t) :: strict
   contains
     procedure, pass(this) :: init => fd_settings_init
     procedure, pass(this) :: free => fd_settings_free
  end type fd_settings_t

  !> Status returned by `get_environment_variable` when the value did not fit
  !! in the buffer supplied. Silently accepting a truncated list would run a
  !! different sweep from the one that was asked for.
  integer, parameter :: fd_env_truncated = -1

  !> Field separator of the CSV files the check writes, named once so that
  !! the rows and their headers cannot disagree about it.
  character(len=1), parameter :: fd_csv_sep = ','

  !> Default steps of `local`: four points spanning three decades, the
  !! historical sweep. Its smallest step is the one the historical check
  !! asserted at.
  real(kind=rp), parameter :: fd_default_perturbations(4) = [ &
       1e-1_rp, 1e-2_rp, 1e-3_rp, 1e-4_rp]

  !> Default steps of the global directions. A step along `void` or `solid`
  !! moves the whole of one side of the design, so the ladder starts a
  !! decade below the `local` one.
  real(kind=rp), parameter :: fd_default_global_perturbations(3) = [ &
       1e-2_rp, 1e-3_rp, 1e-4_rp]

  !> The `local` sweep the strict criterion defaults to: nine points,
  !! geometric with ratio \f$\sqrt{10}\f$, from 1e-1 down to 1e-5.
  !! Geometric because the order estimate is a statement about consecutive
  !! *ratios*; nine points so that a truncation run and a plateau both have
  !! room to appear.
  real(kind=rp), parameter :: fd_strict_perturbations(9) = [ &
       1.0e-1_rp, 3.1622776601683794e-2_rp, 1.0e-2_rp, &
       3.1622776601683794e-3_rp, 1.0e-3_rp, 3.1622776601683794e-4_rp, &
       1.0e-4_rp, 3.1622776601683794e-5_rp, 1.0e-5_rp]

  !> Largest step. Every direction points into \f$[0, 1]\f$ from a design
  !! on the side of 0.5 it starts from, so a step of at most 0.5 keeps the
  !! design inside its bounds.
  real(kind=rp), parameter :: fd_max_step = 0.5_rp

  !> Fraction of the largest sensitivity below which the pairing of `local`
  !! is degenerate, as in the historical single-point check: its error is
  !! then normalised by a guard, and the first-order assertion is made
  !! whatever the strict criterion says.
  real(kind=rp), parameter :: fd_sensitivity_floor = 1e-10_rp

contains

  !> Read the settings of a finite-difference check.
  !!
  !! @param params The case file.
  !! @param tolerance Bound on the errors, `optimization.fd_test_tolerance`
  !!        as read by the driver. `local` uses
  !!        `optimization.fd_test_local_tolerance` instead when the case sets
  !!        it.
  subroutine fd_settings_init(this, params, tolerance)
    class(fd_settings_t), intent(inout) :: this
    type(json_file), intent(inout) :: params
    real(kind=rp), intent(in) :: tolerance

    call this%free()

    call fd_reject_removed_options(params)

    if (.not. (tolerance .gt. 0.0_rp)) then
       call neko_error('optimization.fd_test_tolerance must be positive')
    end if
    this%tolerance = tolerance
    call json_get_or_default(params, 'optimization.fd_test_local_tolerance', &
         this%local_tolerance, tolerance)
    if (.not. (this%local_tolerance .gt. 0.0_rp)) then
       call neko_error('optimization.fd_test_local_tolerance must be ' // &
            'positive')
    end if

    call fd_read_strict_options(params, this%strict)

    if (this%strict%enabled) then
       call fd_read_steps(params, 'optimization.fd_test_perturbations', &
            'NEKO_TOP_FD_PERTURBATIONS', fd_strict_perturbations, &
            this%local_steps)
    else
       call fd_read_steps(params, 'optimization.fd_test_perturbations', &
            'NEKO_TOP_FD_PERTURBATIONS', fd_default_perturbations, &
            this%local_steps)
    end if
    call fd_read_steps(params, 'optimization.fd_test_global_perturbations', &
         'NEKO_TOP_FD_GLOBAL_PERTURBATIONS', &
         fd_default_global_perturbations, this%global_steps)

    call fd_read_directions(params, this%use_direction)

    if (this%use_direction(FD_DIR_LOCAL)) then
       call fd_check_ladder(this%local_steps, &
            'optimization.fd_test_perturbations', this%strict%enabled)
    end if
    if (any(this%use_direction(FD_DIR_VOID:FD_DIR_GRADIENT))) then
       call fd_check_ladder(this%global_steps, &
            'optimization.fd_test_global_perturbations', &
            this%strict%enabled)
    end if

  end subroutine fd_settings_init

  !> Free the settings.
  subroutine fd_settings_free(this)
    class(fd_settings_t), intent(inout) :: this

    if (allocated(this%local_steps)) deallocate(this%local_steps)
    if (allocated(this%global_steps)) deallocate(this%global_steps)
    this%tolerance = 0.0_rp
    this%local_tolerance = 0.0_rp
    this%use_direction = .true.

  end subroutine fd_settings_free

  !> Stop if the case or the environment asks for an option that is gone.
  !!
  !! The single-point mode switch, the probe index and the central
  !! difference belonged to the single-point check this harness replaced.
  !! Ignoring them would run a different check from the one asked for.
  !!
  !! @param params The case file.
  subroutine fd_reject_removed_options(params)
    type(json_file), intent(inout) :: params

    character(len=*), parameter :: keys(2) = [character(len=40) :: &
         'optimization.fd_test_mode', &
         'optimization.fd_test_central_difference']
    character(len=*), parameter :: envs(3) = [character(len=24) :: &
         'NEKO_TOP_FD_MODE', 'NEKO_TOP_FD_PROBE_INDEX', 'NEKO_TOP_FD_CENTRAL']
    character(len=64) :: env_value
    integer :: k, env_status

    do k = 1, size(keys)
       if (params%valid_path(trim(keys(k)))) then
          call neko_error(trim(keys(k)) // ' is no longer supported: the ' // &
               'finite-difference check perturbs along the directions of ' // &
               'optimization.fd_test_directions, one-sided. Remove the key.')
       end if
    end do
    do k = 1, size(envs)
       call get_environment_variable(trim(envs(k)), env_value, &
            status = env_status)
       if (env_status .ne. 1 .and. len_trim(env_value) .gt. 0) then
          call neko_error(trim(envs(k)) // ' is no longer supported: the ' // &
               'finite-difference check perturbs along the directions of ' // &
               'optimization.fd_test_directions, one-sided. Unset it.')
       end if
    end do

  end subroutine fd_reject_removed_options

  !> Read a list of finite-difference steps.
  !!
  !! Sources, highest precedence first: the environment variable `env_name`,
  !! a comma- or space-separated list such as `1e-1,5e-2,1e-2`, which lets
  !! one sweep be driven across every case file without editing any of them;
  !! the case-file key `key`, a JSON array of numbers; `defaults`. The result
  !! is sorted into descending order.
  !!
  !! @param params The case file.
  !! @param key The case-file key.
  !! @param env_name The environment variable.
  !! @param defaults The steps to use when neither source is set.
  !! @param steps Allocated and filled with the steps, descending.
  subroutine fd_read_steps(params, key, env_name, defaults, steps)
    type(json_file), intent(inout) :: params
    character(len=*), intent(in) :: key
    character(len=*), intent(in) :: env_name
    real(kind=rp), intent(in) :: defaults(:)
    real(kind=rp), allocatable, intent(out) :: steps(:)

    !> Characters accepted between values. A blank is included so that
    !! replacing one below is a harmless no-op.
    character(len=*), parameter :: separators = ', ;'
    character(len=1024) :: env_value
    real(kind=rp) :: swap
    integer :: env_status, n_values, ios, ic, i, j

    call get_environment_variable(env_name, env_value, status = env_status)
    if (env_status .eq. fd_env_truncated) then
       call neko_error(env_name // ' is longer than the buffer available ' // &
            'to read it; shorten the sweep or use the case file')
    end if

    if (env_status .eq. 0 .and. len_trim(env_value) .gt. 0) then
       ! Accept commas and semicolons as separators by turning them into the
       ! blanks that list-directed input already understands.
       do ic = 1, len_trim(env_value)
          if (scan(env_value(ic:ic), separators) .gt. 0) then
             env_value(ic:ic) = ' '
          end if
       end do

       n_values = count_tokens(env_value)
       if (n_values .lt. 1) then
          call neko_error(env_name // ' is set but contains no values')
       end if

       allocate(steps(n_values))
       ! List-directed input stops quietly at a '/' and expands repeat
       ! counts such as 2*1e-2, both with iostat still zero, leaving any
       ! trailing elements unassigned. Pre-fill with a negative sentinel so
       ! every element the read skips fails the positivity check instead of
       ! carrying whatever the allocation happened to hold.
       steps = -1.0_rp
       read(env_value, *, iostat = ios) steps
       if (ios .ne. 0) then
          call neko_error(env_name // ' could not be parsed as a list of ' // &
               'numbers')
       end if

    else if (params%valid_path(key)) then
       call json_get(params, key, steps)
       ! json-fortran deallocates its result on an exception and Neko's
       ! json_get never checks failed(), so a key of the wrong type comes
       ! back unallocated rather than raising an error.
       if (.not. allocated(steps)) then
          call neko_error(key // ' could not be read as an array of numbers')
       end if

    else
       allocate(steps(size(defaults)))
       steps = defaults
    end if

    ! Descending, by a deterministic insertion sort.
    do i = 2, size(steps)
       swap = steps(i)
       j = i - 1
       do while (j .ge. 1)
          if (steps(j) .ge. swap) exit
          steps(j + 1) = steps(j)
          j = j - 1
       end do
       steps(j + 1) = swap
    end do

  end subroutine fd_read_steps

  !> Refuse a list of steps the check cannot use.
  !!
  !! Every test is collective-safe: the list is the same on every rank.
  !!
  !! @param steps The steps, descending.
  !! @param name Where the steps came from, for the messages.
  !! @param strict True when the strict criterion is in use.
  subroutine fd_check_ladder(steps, name, strict)
    real(kind=rp), intent(in) :: steps(:)
    character(len=*), intent(in) :: name
    logical, intent(in) :: strict

    character(len=16) :: count_str
    integer :: k

    if (size(steps) .lt. 2) then
       call neko_error(name // ' needs at least two steps: the asserted ' // &
            'error is extrapolated from the two smallest.')
    end if
    if (.not. all(steps .gt. 0.0_rp)) then
       call neko_error(name // ': every step must be a positive magnitude; ' &
            // 'the direction carries the sign.')
    end if
    if (any(steps .gt. fd_max_step)) then
       call neko_error(name // ': a step is larger than 0.5, which can ' // &
            'take the design outside [0, 1].')
    end if
    ! The quotient, as `fd_richardson` computes it, so that every ladder
    ! accepted here is extrapolated there.
    do k = 1, size(steps) - 1
       if (steps(k) / steps(k + 1) .lt. fd_min_richardson_ratio) then
          call neko_error(name // ': two steps are closer than a ratio ' // &
               'of 1.3, too close to extrapolate between.')
       end if
    end do
    if (strict .and. size(steps) .lt. fd_min_order_ratios + 2) then
       write(count_str, '(I0)') fd_min_order_ratios + 2
       call neko_error(name // ' is too short for the strict criterion, ' // &
            'which needs at least ' // trim(count_str) // ' steps. List ' // &
            'the steps in the case file.')
    end if

  end subroutine fd_check_ladder

  !> Read which directions a case checks.
  !!
  !! Optional case-file key `optimization.fd_test_directions`, an array of
  !! direction names (`void`, `solid`, `gradient`, `local`). Default: all
  !! four.
  !!
  !! @param params The case file.
  !! @param use_direction Which directions run, by identifier.
  subroutine fd_read_directions(params, use_direction)
    type(json_file), intent(inout) :: params
    logical, intent(out) :: use_direction(FD_N_DIRECTIONS)

    character(len=*), parameter :: key = 'optimization.fd_test_directions'
    character(len=32), allocatable :: names(:)
    integer :: i, k
    logical :: found

    use_direction = .true.
    if (.not. params%valid_path(key)) return

    call json_get(params, key, names)
    if (.not. allocated(names)) then
       call neko_error(key // ' could not be read as an array of names')
    end if
    if (size(names) .lt. 1) call neko_error(key // ' is empty')

    use_direction = .false.
    do i = 1, size(names)
       call fd_lowercase(names(i))
       found = .false.
       do k = 1, FD_N_DIRECTIONS
          if (trim(adjustl(names(i))) .eq. trim(fd_direction_names(k))) then
             if (use_direction(k)) then
                call neko_error(key // ' lists "' // trim(names(i)) // &
                     '" twice')
             end if
             use_direction(k) = .true.
             found = .true.
          end if
       end do
       if (.not. found) then
          call neko_error(key // ': unknown direction "' // &
               trim(names(i)) // '". The directions are void, solid, ' // &
               'gradient and local.')
       end if
    end do
    deallocate(names)

  end subroutine fd_read_directions

  !> Read the strict finite-difference criterion's settings for a case.
  !!
  !! All four keys are optional; with `optimization.fd_test_strict` false the
  !! harness asserts the extrapolated errors instead.
  !!
  !!  * `optimization.fd_test_strict` -- apply the strict criterion.
  !!  * `optimization.fd_test_order` -- the truncation order to expect.
  !!  * `optimization.fd_test_order_tolerance` -- half-width of the accepted
  !!    band around that order.
  !!  * `optimization.fd_test_plateau_fraction` -- how flat, as a fraction of
  !!    the tolerance, a window must be to bound the bias.
  !!
  !! The last two are the criterion's calibration constants and are exposed
  !! as case-file keys precisely so that re-tuning them does not need a
  !! recompile.
  !!
  !! @param params The case file to read the optional keys from.
  !! @param opts The settings to use.
  subroutine fd_read_strict_options(params, opts)
    type(json_file), intent(inout) :: params
    type(fd_strict_options_t), intent(out) :: opts

    type(fd_strict_options_t) :: defaults

    call json_get_or_default(params, 'optimization.fd_test_strict', &
         opts%enabled, defaults%enabled)
    call json_get_or_default(params, 'optimization.fd_test_order', &
         opts%p_expected, defaults%p_expected)
    call json_get_or_default(params, &
         'optimization.fd_test_order_tolerance', opts%order_tolerance, &
         defaults%order_tolerance)
    call json_get_or_default(params, &
         'optimization.fd_test_plateau_fraction', opts%plateau_fraction, &
         defaults%plateau_fraction)

    ! A non-positive setting here does not merely misbehave: it makes the
    ! criterion inert -- no ratio can match a band of zero width, and no
    ! window can be flatter than a zero spread -- while still reporting a
    ! verdict, so it must be refused rather than accepted.
    if (opts%p_expected .le. 0.0_rp) then
       call neko_error('optimization.fd_test_order must be positive')
    end if
    if (opts%order_tolerance .le. 0.0_rp) then
       call neko_error('optimization.fd_test_order_tolerance must be ' // &
            'positive')
    end if
    if (opts%plateau_fraction .le. 0.0_rp) then
       call neko_error('optimization.fd_test_plateau_fraction must be ' // &
            'positive')
    end if

    ! A band at least as wide as the order it is centred on is meaningless --
    ! it accepts every measured order down to zero as "the expected one" --
    ! and it is not merely useless: it admits p_hat ~ 0, where the Richardson
    ! extrapolation is singular. `fd_solve_order` bisects [0, 6] sixty times,
    ! so its smallest non-zero root is 3/2**60 = 2.6e-18, at which
    ! `ratio**p - 1.0_rp` is exactly 0.0 in double precision. Removing the
    ! invalid state here is preferable to guarding the division downstream.
    if (opts%order_tolerance .ge. opts%p_expected) then
       call neko_error('optimization.fd_test_order_tolerance must be ' // &
            'smaller than optimization.fd_test_order: a band at least as ' // &
            'wide as the expected order accepts a measured order of zero, ' &
            // 'which is not a truncation branch at all and makes the ' // &
            'Richardson extrapolation singular.')
    end if

  end subroutine fd_read_strict_options

  !> Read the list of finite-difference targets to check for a case.
  !!
  !! Optional case-file key `optimization.fd_test_targets`, an array of
  !! objects:
  !!
  !! ```json
  !! "fd_test_targets": [
  !!     { "kind": "objective" },
  !!     { "kind": "constraint", "index": 1 },
  !!     { "kind": "constraint", "name": "volume" }
  !! ]
  !! ```
  !!
  !! A constraint is named by `index` (1-based, in case-file order) or by
  !! `name` (the constraint's own name), exactly one of the two.
  !!
  !! `kind: "objective"` means the **weighted total of every objective**, and
  !! only that; supplying an `index` beside it is an error rather than a
  !! per-objective check. See the error text raised below for why that is a
  !! structural property of the adjoint rather than a missing feature.
  !!
  !! **When the key is absent the historical dispatch is reproduced exactly**:
  !! the objective total if the case has no constraints, and constraint 1
  !! otherwise. Every existing case file therefore behaves as before.
  !!
  !! @param params The case file to read the optional key from.
  !! @param problem The problem, used to bound the constraint indices and to
  !!        resolve constraint names.
  !! @param targets The targets to check, in the order they were listed.
  subroutine fd_read_targets(params, problem, targets)
    type(json_file), intent(inout) :: params
    class(problem_t), intent(in) :: problem
    type(fd_target_t), allocatable, intent(out) :: targets(:)

    character(len=*), parameter :: path = 'optimization.fd_test_targets'
    type(json_file) :: target_json
    character(len=:), allocatable :: kind, name
    character(len=32) :: index_str, count_str
    integer :: n_targets, n_constraints, i, j, constraint_index
    logical :: has_index, has_name, found

    n_constraints = problem%get_n_constraints()

    if (.not. params%valid_path(path)) then
       allocate(targets(1))
       if (n_constraints .eq. 0) then
          targets(1)%is_objective = .true.
       else
          targets(1)%is_objective = .false.
          targets(1)%constraint_index = 1

          ! Not an error, because the historical dispatch is what is being
          ! reproduced here, but not silent either: a case with several
          ! constraints and no target list gets exactly one of them checked,
          ! and that is worth saying out loud.
          if (n_constraints .gt. 1 .and. pe_rank .eq. 0) then
             write(*, '(A,I0,A)') ' FD targets: WARNING -- this case has ', &
                  n_constraints, ' constraints but no'
             write(*, '(A)') ' FD targets: WARNING -- ' // path // &
                  ', so only constraint 1 is checked. List the others'
             write(*, '(A)') ' FD targets: WARNING -- explicitly to check' &
                  // ' them too.'
          end if
       end if
       call fd_name_targets(targets)
       return
    end if

    call params%info(path, n_children = n_targets)
    if (n_targets .lt. 1) then
       call neko_error(path // ' is present but lists no targets. Remove ' &
            // 'the key to take the default target, or list at least one.')
    end if

    allocate(targets(n_targets))
    do i = 1, n_targets
       call json_extract_item(params, path, i, target_json)
       call json_get(target_json, 'kind', kind)
       call fd_lowercase(kind)

       has_index = target_json%valid_path('index')
       has_name = target_json%valid_path('name')

       select case (trim(kind))
       case ('objective')

          ! The one place this restriction is stated. An objective gradient
          ! does not decompose per objective, so an index here would assert
          ! something meaningless rather than something narrower.
          if (has_index .or. has_name) then
             call neko_error('fd_test_targets: an "objective" target ' // &
                  'takes neither "index" nor "name" -- it is always the ' // &
                  'weighted total of every objective. The objective ' // &
                  'gradient does not decompose per objective: ' // &
                  'problem_read_objectives injects an augmented ' // &
                  'Lagrangian objective into every case, and that single ' // &
                  'object carries all of the PDE-mediated d/dchi, ' // &
                  'computed from one adjoint solve forced by the sum of ' // &
                  'every objective''s forcing. The individual objectives ' // &
                  '(viscous_dissipation, scalar_mixing) have empty ' // &
                  'update_sensitivity bodies and contribute only that ' // &
                  'forcing. Objective values decompose per objective; ' // &
                  'objective gradients do not, so there is no "objective ' // &
                  'i''s share of u_adj" to check against.')
          end if

          targets(i)%is_objective = .true.

       case ('constraint')

          if (has_index .and. has_name) then
             call neko_error('fd_test_targets: a "constraint" target ' // &
                  'takes either "index" or "name", not both.')
          else if (.not. (has_index .or. has_name)) then
             call neko_error('fd_test_targets: a "constraint" target ' // &
                  'needs an "index" (1-based, in case-file order) or a ' // &
                  '"name".')
          end if

          if (has_index) then
             call json_get(target_json, 'index', constraint_index)
          else
             call json_get(target_json, 'name', name)
             found = .false.
             constraint_index = 0
             do j = 1, n_constraints
                if (trim(problem%get_constraint_name(j)) .eq. trim(name)) &
                     then
                   if (found) then
                      call neko_error('fd_test_targets: the constraint ' // &
                           'name "' // trim(name) // '" is carried by ' // &
                           'more than one constraint in this case; ' // &
                           'select it by "index" instead.')
                   end if
                   found = .true.
                   constraint_index = j
                end if
             end do
             if (.not. found) then
                call neko_error('fd_test_targets: no constraint in this ' // &
                     'case is named "' // trim(name) // '".')
             end if
          end if

          if (constraint_index .lt. 1 .or. &
               constraint_index .gt. n_constraints) then
             write(index_str, '(I0)') constraint_index
             write(count_str, '(I0)') n_constraints
             call neko_error('fd_test_targets: constraint index ' // &
                  trim(index_str) // ' is out of range; this case has ' // &
                  trim(count_str) // ' constraints.')
          end if

          targets(i)%is_objective = .false.
          targets(i)%constraint_index = constraint_index

       case default
          call neko_error('fd_test_targets: unknown target kind "' // &
               trim(kind) // '". The kinds are "objective" and ' // &
               '"constraint".')
       end select
    end do

    call fd_name_targets(targets)

  end subroutine fd_read_targets

  !> Give each target the suffix its CSV files carry.
  !!
  !! A single-target run gets an **empty** suffix, so that it keeps writing
  !! `FD_check_<case>.csv` and `FD_verdict_<case>.csv` under exactly the
  !! names it has always used -- the reference data those are compared
  !! against is matched by name. Only a multi-target run, which would
  !! otherwise interleave several targets into one file, suffixes them.
  !!
  !! @param targets The targets to name, updated in place.
  subroutine fd_name_targets(targets)
    type(fd_target_t), intent(inout) :: targets(:)

    character(len=16) :: index_str
    integer :: i

    if (size(targets) .eq. 1) then
       targets(1)%suffix = ''
       return
    end if

    do i = 1, size(targets)
       if (targets(i)%is_objective) then
          targets(i)%suffix = '__objective'
       else
          write(index_str, '(I0)') targets(i)%constraint_index
          targets(i)%suffix = '__constraint_' // trim(index_str)
       end if
    end do

  end subroutine fd_name_targets

  !> Add a test-only error to the sensitivity, if one is requested, and pair
  !! the directions with the result.
  !!
  !! Applied after the directions are built, so that the directions are
  !! those of the true sensitivity and the error is seen only through the
  !! pairings. `NEKO_TOP_FD_INJECT` selects the error \f$e\f$; each is sized
  !! to three times the bound on the direction it is aimed at:
  !!  * `scale`: \f$e = 3\,\mathrm{tol}\, s\f$, seen by every direction whose
  !!    pairing has one sign;
  !!  * `local`: \f$e = 3\,\mathrm{tol}_\mathrm{local}\, s\f$ on the copies
  !!    of the `local` node only;
  !!  * `orthogonal`: \f$e\f$ along `void` where the assembled sensitivity
  !!    is non-zero, with its components along `gradient` and `local`
  !!    removed, so that those two pairings do not change and `void` must
  !!    catch it inside the design domain;
  !!  * `exterior`: \f$e\f$ along `void` where the assembled sensitivity is
  !!    exactly zero, as outside a design mask; no other direction moves
  !!    those nodes.
  !! The change of every pairing, relative to its normaliser, is printed. It
  !! exists so that a test can show the check failing on a wrong gradient,
  !! and announces itself loudly so that it is never mistaken for a real
  !! result.
  !!
  !! Collective: every rank must call this.
  !!
  !! @param dirs The directions; their pairings are recomputed.
  !! @param settings The settings of the check.
  !! @param sensitivities The sensitivity, changed in place on the host and,
  !!        on a device build, on the device.
  !! @param a The side times the assembled sensitivity.
  !! @param n Number of local design copies.
  !! @param s_max Largest \f$|s_j|\f$, updated.
  subroutine fd_apply_injection(dirs, settings, sensitivities, a, n, s_max)
    type(fd_direction_t), intent(inout) :: dirs(:)
    type(fd_settings_t), intent(in) :: settings
    type(vector_t), intent(inout) :: sensitivities
    real(kind=rp), intent(in) :: a(:)
    integer, intent(in) :: n
    real(kind=rp), intent(inout) :: s_max

    character(len=*), parameter :: env_name = 'NEKO_TOP_FD_INJECT'
    character(len=32) :: env_value, inject
    real(kind=rp), allocatable :: e(:), u(:)
    real(kind=rp) :: old_pairing
    integer :: env_status, j, k

    call get_environment_variable(env_name, env_value, status = env_status)
    if (env_status .eq. 1 .or. len_trim(env_value) .eq. 0) return
    if (env_status .ne. 0) then
       call neko_error(env_name // ' could not be read')
    end if
    inject = trim(adjustl(env_value))

    allocate(e(n), u(n))
    e = 0.0_rp
    select case (trim(inject))
    case ('scale')
       e = 3.0_rp * settings%tolerance * sensitivities%x(1:n)
    case ('local')
       call fd_require_injection_direction(inject, settings, FD_DIR_LOCAL)
       do j = 1, n
          if (abs(dirs(FD_DIR_LOCAL)%d(j)) .gt. 0.0_rp) then
             e(j) = 3.0_rp * settings%local_tolerance * sensitivities%x(j)
          end if
       end do
    case ('orthogonal')
       call fd_require_injection_direction(inject, settings, FD_DIR_VOID)
       call fd_require_injection_direction(inject, settings, &
            FD_DIR_GRADIENT)
       call fd_require_injection_direction(inject, settings, FD_DIR_LOCAL)
       ! Only where the assembled sensitivity is non-zero: outside a design
       ! mask the error would be an `exterior` one, which `void` catches
       ! whatever its components along the other two directions.
       do j = 1, n
          if (abs(a(j)) .gt. 0.0_rp) e(j) = dirs(FD_DIR_VOID)%d(j)
       end do
       call fd_remove_component(e, dirs(FD_DIR_GRADIENT)%d, n)
       ! `local` without its `gradient` component, so that removing it
       ! keeps e orthogonal to `gradient`.
       u = dirs(FD_DIR_LOCAL)%d(1:n)
       call fd_remove_component(u, dirs(FD_DIR_GRADIENT)%d, n)
       call fd_remove_component(e, u, n)
       call fd_size_injection(inject, e, dirs(FD_DIR_VOID), &
            settings%tolerance, n)
    case ('exterior')
       call fd_require_injection_direction(inject, settings, FD_DIR_VOID)
       do j = 1, n
          if (.not. (abs(a(j)) .gt. 0.0_rp)) e(j) = dirs(FD_DIR_VOID)%d(j)
       end do
       call fd_size_injection(inject, e, dirs(FD_DIR_VOID), &
            settings%tolerance, n)
    case default
       call neko_error(env_name // ' = "' // trim(env_value) // '" is not ' // &
            'a known injection; the known ones are "scale", "local", ' // &
            '"orthogonal" and "exterior".')
    end select

    sensitivities%x(1:n) = sensitivities%x(1:n) + e
    if (NEKO_BCKND_DEVICE .eq. 1) then
       call device_memcpy(sensitivities%x, sensitivities%x_d, &
            sensitivities%size(), HOST_TO_DEVICE, .true.)
    end if
    s_max = glamax(sensitivities%x, n)

    if (pe_rank .eq. 0) then
       write(*, '(A)') ' FD INJECTION: ******************************' // &
            '************************'
       write(*, '(A)') ' FD INJECTION: TEST ONLY -- ' // env_name // ' = ' &
            // trim(inject) // ' adds an error to the sensitivity.'
       write(*, '(A)') ' FD INJECTION: This run must FAIL.'
    end if
    do k = 1, size(dirs)
       if (.not. settings%use_direction(k)) cycle
       old_pairing = dirs(k)%pairing
       call fd_pair_direction(dirs(k), sensitivities%x, n, s_max)
       if (pe_rank .eq. 0) then
          write(*, '(A,A8,A,ES12.4,A,ES24.16E3)') ' FD INJECTION: ', &
               fd_direction_names(k), ' change of D / N = ', &
               dirs(k)%sign * (dirs(k)%pairing - old_pairing) / &
               dirs(k)%scale, '  N = ', dirs(k)%scale
       end if
    end do
    if (pe_rank .eq. 0) then
       write(*, '(A)') ' FD INJECTION: ******************************' // &
            '************************'
    end if
    deallocate(e, u)

  end subroutine fd_apply_injection

  !> Stop unless an injection's direction is checked.
  !!
  !! @param inject The injection.
  !! @param settings The settings of the check.
  !! @param k The direction the injection needs.
  subroutine fd_require_injection_direction(inject, settings, k)
    character(len=*), intent(in) :: inject
    type(fd_settings_t), intent(in) :: settings
    integer, intent(in) :: k

    if (.not. settings%use_direction(k)) then
       call neko_error('NEKO_TOP_FD_INJECT = ' // trim(inject) // ' needs ' &
            // 'the direction ' // trim(fd_direction_names(k)) // '.')
    end if

  end subroutine fd_require_injection_direction

  !> Remove from `v` its component along `w`, in the pairing's inner
  !! product. A zero `w` leaves `v` unchanged.
  !!
  !! Collective: every rank must call this.
  !!
  !! @param v The vector, changed in place.
  !! @param w The direction to remove.
  !! @param n Number of local design copies.
  subroutine fd_remove_component(v, w, n)
    real(kind=rp), intent(inout) :: v(:)
    real(kind=rp), intent(in) :: w(:)
    integer, intent(in) :: n

    real(kind=rp) :: ww

    ww = glsc2(w, w, n)
    if (ww .gt. 0.0_rp) v(1:n) = v(1:n) - glsc2(v, w, n) / ww * w(1:n)

  end subroutine fd_remove_component

  !> Scale an injected error so that it moves the pairing of `dir` by three
  !! times the bound, relative to the normaliser of `dir`.
  !!
  !! Collective: every rank must call this.
  !!
  !! @param inject The injection, for the message.
  !! @param e The error, scaled in place.
  !! @param dir The direction the error is aimed at.
  !! @param tolerance The bound of that direction.
  !! @param n Number of local design copies.
  subroutine fd_size_injection(inject, e, dir, tolerance, n)
    character(len=*), intent(in) :: inject
    real(kind=rp), intent(inout) :: e(:)
    type(fd_direction_t), intent(in) :: dir
    real(kind=rp), intent(in) :: tolerance
    integer, intent(in) :: n

    real(kind=rp) :: seen

    seen = glsc2(e, dir%d, n)
    if (.not. (abs(seen) .gt. 0.0_rp)) then
       call neko_error('NEKO_TOP_FD_INJECT = ' // trim(inject) // ' has ' // &
            'no component along ' // trim(fd_direction_names(dir%id)) // &
            ' on this design.')
    end if
    e(1:n) = 3.0_rp * tolerance * dir%scale / seen * e(1:n)

  end subroutine fd_size_injection

  !> Check an analytic sensitivity against finite differences along the
  !! requested directions.
  !!
  !! In order: the common fields; every direction and its pairing, printed
  !! before the first perturbed solve, paired again if a test asks for an
  !! injected error (`fd_apply_injection`); the sweep of each direction; one
  !! zero-step solve that restores the baseline design; the rows and
  !! verdicts; the assertions.
  !!
  !! Collective: every rank must call this.
  !!
  !! @param problem The problem supplying the objective/constraint value.
  !! @param sim The simulation driving each forward solve.
  !! @param des The design being perturbed.
  !! @param sensitivities The analytic sensitivity, one entry per local
  !!        design copy, already converted to a directional derivative.
  !! @param settings The settings of the check.
  !! @param file_name The case file name, used to name the CSV logs.
  !! @param is_objective True to test an objective, false a constraint.
  !! @param gs_h Gather-scatter handle for the design's dofmap.
  !! @param constraint_index 1-based index of the constraint to read when
  !!        `is_objective` is false.
  !! @param suffix Suffix of the CSV file names, empty for a single target.
  subroutine compute_sensitivity(problem, sim, des, sensitivities, settings, &
       file_name, is_objective, gs_h, constraint_index, suffix)
    class(problem_t), intent(inout) :: problem
    type(simulation_t), intent(inout) :: sim
    class(design_t), intent(inout) :: des
    type(vector_t), intent(inout) :: sensitivities
    type(fd_settings_t), intent(in) :: settings
    character(len=*), intent(in) :: file_name
    logical, intent(in) :: is_objective
    type(gs_t), intent(inout) :: gs_h
    integer, intent(in) :: constraint_index
    character(len=*), intent(in) :: suffix

    type(fd_direction_t) :: dirs(FD_N_DIRECTIONS)
    type(vector_t) :: design_vector, design_perturbed, constraint_vec
    type(vector_t) :: copies, xbar, weight, work, cx, cy, cz
    real(kind=rp), allocatable :: sigma(:), a(:), omega(:)
    real(kind=rp), allocatable :: steps(:, :), values(:, :), errors(:, :)
    real(kind=rp), allocatable :: extrap2(:, :), extrap3(:, :)
    integer :: n_steps(FD_N_DIRECTIONS)
    real(kind=rp) :: f0, f, s_max, c_g, restored
    integer :: n, k, ip, i_write, n_max, last, guard_k
    logical :: passed(FD_N_DIRECTIONS), any_failed, degenerate
    character(len=512) :: guard_message

    n = des%size()
    if (sensitivities%size() .lt. n) then
       call neko_error('compute_sensitivity: the sensitivity vector is ' // &
            'shorter than the design')
    end if
    call sensitivities%copy_from(DEVICE_TO_HOST, sync = .true.)
    call fd_require_sensitivity(sensitivities)

    call design_vector%init(n)
    call design_perturbed%init(n)
    call constraint_vec%init(problem%get_n_constraints())
    call des%get_values(design_vector)
    call design_vector%copy_from(DEVICE_TO_HOST, sync = .true.)

    if (is_objective) then
       call problem%get_objective_value(f0)
    else
       call problem%get_constraint_values(constraint_vec)
       f0 = constraint_vec%x(constraint_index)
    end if

    ! ---- Common fields ---------------------------------------------------
    allocate(sigma(n), a(n), omega(n))
    call copies%init(n)
    call xbar%init(n)
    call weight%init(n)
    call work%init(n)
    call cx%init(n)
    call cy%init(n)
    call cz%init(n)

    copies%x = 1.0_rp
    call fd_assemble(gs_h, copies)

    ! The design the mapping cascade sees, and the side of 0.5 it is on.
    xbar%x = design_vector%x
    call fd_assemble(gs_h, xbar)
    xbar%x = xbar%x / copies%x
    sigma = merge(1.0_rp, -1.0_rp, xbar%x .le. 0.5_rp)

    work%x = sensitivities%x(1:n)
    call fd_assemble(gs_h, work)
    a = sigma * work%x
    s_max = glamax(sensitivities%x, n)

    call des%get_x(cx)
    call des%get_y(cy)
    call des%get_z(cz)
    call cx%copy_from(DEVICE_TO_HOST, sync = .true.)
    call cy%copy_from(DEVICE_TO_HOST, sync = .true.)
    call cz%copy_from(DEVICE_TO_HOST, sync = .true.)
    call fd_smooth_weight(cx%x, cy%x, cz%x, n, weight%x)
    ! Exactly single-valued, whatever the coordinates of the copies hold.
    call fd_assemble(gs_h, weight)
    weight%x = weight%x / copies%x

    if (pe_rank .eq. 0) then
       write(*, '(A,A)') ' FD check: target ', &
            trim(fd_base_name(file_name)) // trim(suffix)
       write(*, '(A,ES24.16E3,A,ES24.16E3)') ' FD check: F0 = ', f0, &
            '   largest |s| = ', s_max
    end if

    ! ---- Directions and their pairings -------------------------------------
    do k = 1, FD_N_DIRECTIONS
       if (.not. settings%use_direction(k)) cycle
       call dirs(k)%init(k, n)
       c_g = 1.0_rp
       if (k .eq. FD_DIR_LOCAL) then
          call fd_local_omega(sensitivities%x, gs_h, work, n, omega, &
               design_vector%x, cx%x, cy%x, cz%x, copies%x)
       else
          call fd_direction_weights(k, sigma, a, weight%x, copies%x, n, &
               omega, c_g)
       end if
       call fd_build_direction(dirs(k), sensitivities%x, sigma, omega, &
            copies%x, design_vector%x, xbar%x, n, s_max, f0, c_g)
    end do

    call fd_apply_injection(dirs, settings, sensitivities, a, n, s_max)

    ! ---- Sweeps --------------------------------------------------------------
    n_max = max(size(settings%local_steps), size(settings%global_steps))
    allocate(steps(n_max, FD_N_DIRECTIONS), values(n_max, FD_N_DIRECTIONS))
    allocate(errors(n_max, FD_N_DIRECTIONS))
    allocate(extrap2(n_max, FD_N_DIRECTIONS), extrap3(n_max, FD_N_DIRECTIONS))
    steps = 0.0_rp
    values = 0.0_rp
    errors = 0.0_rp
    extrap2 = 0.0_rp
    extrap3 = 0.0_rp
    n_steps = 0

    ! A guard that fails stops the sweeps; the rows and verdicts gathered
    ! so far are written before the error is raised. `f` is a global value,
    ! so every rank takes the same branch.
    i_write = 0
    last = 0
    guard_k = 0
    guard_message = ''
    sweeps: do k = 1, FD_N_DIRECTIONS
       if (.not. settings%use_direction(k)) cycle
       last = k
       if (k .eq. FD_DIR_LOCAL) then
          n_steps(k) = size(settings%local_steps)
          steps(1:n_steps(k), k) = settings%local_steps
       else
          n_steps(k) = size(settings%global_steps)
          steps(1:n_steps(k), k) = settings%global_steps
       end if

       do ip = 1, n_steps(k)
          i_write = i_write + 1
          call evaluate_perturbed(problem, sim, des, design_vector, &
               design_perturbed, dirs(k)%d, steps(ip, k), is_objective, &
               constraint_index, i_write, constraint_vec, f)
          values(ip, k) = f
          if (.not. ieee_is_finite(f)) then
             guard_message = 'The functional is not finite after a step ' &
                  // 'along the direction ' // trim(fd_direction_names(k))
          else if (ip .eq. 1) then
             ! The largest step comes first: if it leaves F unchanged, none
             ! reaches it.
             call fd_response_message(f0, f, steps(ip, k), guard_message)
          end if
          if (len_trim(guard_message) .gt. 0) then
             guard_k = k
             n_steps(k) = ip - 1
             exit sweeps
          end if

          ! Signed step and difference quotient of the reporting convention.
          errors(ip, k) = ((f - f0) / (dirs(k)%sign * steps(ip, k)) - &
               dirs(k)%sign * dirs(k)%pairing) / dirs(k)%scale
          if (pe_rank .eq. 0) then
             write(*, '(A,A8,A,ES12.4,A,ES24.16E3,A,ES24.16E3)') &
                  ' FD row: ', fd_direction_names(k), ' h = ', &
                  dirs(k)%sign * steps(ip, k), '  F = ', f, '  error = ', &
                  errors(ip, k)
          end if
       end do
    end do sweeps

    ! Restore the unperturbed design, so that the next target starts from
    ! the baseline. The zero-step solve doubles as a reproducibility check;
    ! reported only, never asserted on.
    if (last .gt. 0) then
       i_write = i_write + 1
       call evaluate_perturbed(problem, sim, des, design_vector, &
            design_perturbed, dirs(last)%d, 0.0_rp, is_objective, &
            constraint_index, i_write, constraint_vec, restored)
       if (pe_rank .eq. 0) then
          write(*, '(A,ES15.6E3)') ' FD check: baseline restored; ' // &
               're-evaluated functional minus stored baseline = ', &
               restored - f0
       end if
    end if

    ! ---- Rows, verdicts and assertions -------------------------------------
    ! Everything from here on is built from globally reduced quantities and
    ! is therefore bit-identical on every rank, so every rank runs it, with
    ! only the writes guarded.
    do k = 1, FD_N_DIRECTIONS
       if (.not. settings%use_direction(k)) cycle
       do ip = 1, n_steps(k)
          extrap2(ip, k) = errors(ip, k)
          extrap3(ip, k) = errors(ip, k)
          if (ip .ge. 2) then
             extrap2(ip, k) = fd_extrapolate_two(steps(ip - 1, k), &
                  steps(ip, k), errors(ip - 1, k), errors(ip, k))
             extrap3(ip, k) = extrap2(ip, k)
          end if
          if (ip .ge. 3) then
             extrap3(ip, k) = fd_extrapolate_three(steps(ip - 2:ip, k), &
                  errors(ip - 2:ip, k))
          end if
       end do
    end do

    call fd_write_rows(file_name, suffix, settings%use_direction, dirs, &
         n_steps, steps, values, errors, extrap2, extrap3, f0)

    ! A direction whose sweep a guard stopped, and those after it, are not
    ! judged: the guard's error below is their verdict.
    any_failed = .false.
    do k = 1, FD_N_DIRECTIONS
       if (.not. settings%use_direction(k)) cycle
       if (guard_k .gt. 0 .and. k .ge. guard_k) exit
       ! The historical floor of the single-point check, below which its
       ! relative error was not relative and its first-order assertion was
       ! made whatever the strict criterion said.
       degenerate = k .eq. FD_DIR_LOCAL .and. abs(dirs(k)%pairing) .le. &
            max(NEKO_EPS, fd_sensitivity_floor * s_max)
       call fd_judge_direction(dirs(k), settings, steps(1:n_steps(k), k), &
            errors(1:n_steps(k), k), extrap2(n_steps(k), k), &
            extrap3(n_steps(k), k), degenerate, file_name, suffix, passed(k))
       if (.not. passed(k)) any_failed = .true.
    end do

    if (guard_k .gt. 0) call neko_error(trim(guard_message))

    if (any_failed) then
       call neko_error('Finite difference estimate does not match ' // &
            'sensitivity along at least one direction; the "FD check ' // &
            'FAILED" lines above name each direction and its errors.')
    end if

    do k = 1, FD_N_DIRECTIONS
       call dirs(k)%free()
    end do
    call design_vector%free()
    call design_perturbed%free()
    call constraint_vec%free()
    call copies%free()
    call xbar%free()
    call weight%free()
    call work%free()
    call cx%free()
    call cy%free()
    call cz%free()
    deallocate(sigma, a, omega, steps, values, errors, extrap2, extrap3)

  end subroutine compute_sensitivity

  !> Weight of `local`: one on every copy of the selected node, zero
  !! elsewhere, and a report of the node.
  !!
  !! Collective: every rank must call this.
  !!
  !! @param s Per-copy sensitivity.
  !! @param gs_h Gather-scatter handle of the design's dofmap.
  !! @param work Work vector of `n` entries.
  !! @param n Number of local design copies.
  !! @param omega The weight.
  !! @param x The design.
  !! @param cx x-coordinate of each copy.
  !! @param cy y-coordinate of each copy.
  !! @param cz z-coordinate of each copy.
  !! @param copies Number of copies of each node.
  subroutine fd_local_omega(s, gs_h, work, n, omega, x, cx, cy, cz, copies)
    real(kind=rp), intent(in) :: s(:)
    type(gs_t), intent(inout) :: gs_h
    type(vector_t), intent(inout) :: work
    integer, intent(in) :: n
    real(kind=rp), intent(out) :: omega(:)
    real(kind=rp), intent(in) :: x(:), cx(:), cy(:), cz(:), copies(:)

    integer(kind=i8) :: send(4), recv(4), offset
    real(kind=rp) :: info(6), total(6), work_arr(1)
    integer :: i, k, ierr

    call fd_local_select(s, n, i)
    offset = fd_global_offset(n)

    work%x = 0.0_rp
    if (i .gt. 0) work%x(i) = 1.0_rp
    call fd_assemble(gs_h, work)
    omega(1:n) = merge(1.0_rp, 0.0_rp, work%x .gt. 0.0_rp)

    ! Report the node: global index of the selected copy, owner, local index,
    ! and its coordinates, design value, sensitivity and copy count.
    send = 0_i8
    info = 0.0_rp
    if (i .gt. 0) then
       send(1) = offset + int(i, i8)
       send(2) = int(pe_rank, i8)
       send(3) = int(i, i8)
       send(4) = 1_i8
       info = [cx(i), cy(i), cz(i), x(i), s(i), copies(i)]
    end if
    call MPI_Allreduce(send, recv, 4, MPI_INTEGER8, MPI_SUM, NEKO_COMM, ierr)
    do k = 1, 6
       work_arr(1) = info(k)
       total(k) = glsum(work_arr, 1)
    end do

    if (recv(4) .ne. 1_i8) then
       call neko_error('The local direction must start from exactly one ' // &
            'selected copy.')
    end if

    if (pe_rank .eq. 0) then
       write(*, '(A,I0,A,I0,A,I0,A)') ' FD local: node of global design ' // &
            'index ', recv(1), ' (rank ', recv(2), ', local index ', &
            recv(3), ')'
       write(*, '(A,3ES15.6E3,A,F10.6,A,ES24.16E3,A,I0)') &
            ' FD local: location', total(1:3), ', design value', &
            total(4), ', s = ', total(5), ', copies ', nint(total(6))
    end if

  end subroutine fd_local_omega

  !> Turn a weight into a direction, pair it with the sensitivity and
  !! print the pairing.
  !!
  !! Collective: every rank must call this.
  !!
  !! @param dir The direction, initialised; filled in here.
  !! @param s Per-copy sensitivity.
  !! @param sigma Side of each copy.
  !! @param omega Non-negative weight.
  !! @param copies Number of copies of each node.
  !! @param x The design.
  !! @param xbar The design averaged over the copies of each node.
  !! @param n Number of local design copies.
  !! @param s_max Largest \f$|s_j|\f$.
  !! @param f0 The functional at the baseline design.
  !! @param c_g Sign chosen for `gradient`, printed for that direction.
  subroutine fd_build_direction(dir, s, sigma, omega, copies, x, xbar, n, &
       s_max, f0, c_g)
    type(fd_direction_t), intent(inout) :: dir
    real(kind=rp), intent(in) :: s(:), sigma(:), omega(:), copies(:)
    real(kind=rp), intent(in) :: x(:), xbar(:)
    integer, intent(in) :: n
    real(kind=rp), intent(in) :: s_max, f0, c_g

    real(kind=rp), allocatable :: tmp(:)
    real(kind=rp) :: disagree, x_low, x_high
    character(len=8) :: name
    logical :: empty
    integer :: j

    name = fd_direction_names(dir%id)
    call fd_normalise(sigma, omega, n, dir%d, empty)
    if (empty) then
       call neko_error('The direction ' // trim(name) // ' has an empty ' // &
            'support on this design. Leave it out of ' // &
            'optimization.fd_test_directions for this case.')
    end if

    call fd_pair_direction(dir, s, n, s_max)
    dir%sign = fd_reporting_sign(dir%d, n)

    allocate(tmp(n))
    do j = 1, n
       tmp(j) = merge(1.0_rp / copies(j), 0.0_rp, abs(dir%d(j)) .gt. 0.0_rp)
    end do
    dir%n_active = glsum(tmp, n)
    do j = 1, n
       tmp(j) = 0.0_rp
       if (abs(dir%d(j)) .gt. 0.0_rp .and. abs(x(j) - xbar(j)) .gt. &
            10.0_rp * NEKO_EPS * max(1.0_rp, abs(xbar(j)))) then
          tmp(j) = 1.0_rp / copies(j)
       end if
    end do
    disagree = glsum(tmp, n)

    ! The largest step must keep the design inside its bounds.
    tmp = x(1:n) + fd_max_step * dir%d(1:n)
    x_low = glmin(tmp, n)
    x_high = glmax(tmp, n)
    deallocate(tmp)
    if (x_low .lt. 0.0_rp .or. x_high .gt. 1.0_rp) then
       call neko_error('The direction ' // trim(name) // ' leaves [0, 1] ' &
            // 'at a step of 0.5: the design is outside its bounds.')
    end if

    if (pe_rank .eq. 0) then
       write(*, '(A,A8,A,ES24.16E3,A,ES24.16E3)') ' FD direction ', name, &
            ' D = ', dir%sign * dir%pairing, '  S = ', dir%abs_pairing
       write(*, '(A,A8,A,ES24.16E3,A,ES12.4,A,ES12.4)') ' FD direction ', &
            name, ' N = ', dir%scale, '  kappa = ', dir%kappa, '  K_dir = ', &
            abs(f0) / dir%scale
       write(*, '(A,A8,A,I0,A,I0,A,F5.1)') ' FD direction ', name, &
            ' active nodes = ', nint(dir%n_active), &
            '  disagreeing design copies at nodes = ', nint(disagree), &
            '  reporting sign = ', dir%sign
       if (dir%id .eq. FD_DIR_GRADIENT) then
          write(*, '(A,F5.1)') ' FD direction gradient c_g = ', c_g
       end if
    end if

  end subroutine fd_build_direction

  !> Pair a direction with the sensitivity, and set its normaliser and
  !! \f$\kappa\f$.
  !!
  !! Collective: every rank must call this.
  !!
  !! @param dir The direction, built; its pairing is set here.
  !! @param s Per-copy sensitivity.
  !! @param n Number of local design copies.
  !! @param s_max Largest \f$|s_j|\f$.
  subroutine fd_pair_direction(dir, s, n, s_max)
    type(fd_direction_t), intent(inout) :: dir
    real(kind=rp), intent(in) :: s(:)
    integer, intent(in) :: n
    real(kind=rp), intent(in) :: s_max

    call fd_pairing(s, dir%d, n, dir%pairing, dir%abs_pairing)
    if (dir%id .eq. FD_DIR_VOID .or. dir%id .eq. FD_DIR_SOLID) then
       dir%scale = max(dir%abs_pairing, s_max)
    else if (dir%id .eq. FD_DIR_LOCAL) then
       ! The historical single-point check divided by |D|, guarded. S equals
       ! |D| only when every copy of the node has a sensitivity of the same
       ! sign; otherwise S is larger and would shrink the error.
       dir%scale = max(abs(dir%pairing), NEKO_EPS)
    else
       dir%scale = dir%abs_pairing
    end if
    dir%kappa = 0.0_rp
    if (dir%abs_pairing .gt. 0.0_rp) then
       dir%kappa = abs(dir%pairing) / dir%abs_pairing
    end if

  end subroutine fd_pair_direction

  !> Write the rows of every direction to `FD_check_<case><suffix>.csv`.
  !!
  !! Rank 0 only; the open status is reduced, so that a failure stops every
  !! rank rather than rank 0 alone.
  !!
  !! @param file_name The case file name.
  !! @param suffix Suffix of the file name.
  !! @param use_direction Which directions ran.
  !! @param dirs The directions.
  !! @param n_steps Number of steps of each direction.
  !! @param steps The steps, descending, per direction.
  !! @param values The functional at each step.
  !! @param errors The first-order errors.
  !! @param extrap2 The two-point extrapolated errors.
  !! @param extrap3 The three-point extrapolated errors.
  !! @param f0 The functional at the baseline design.
  subroutine fd_write_rows(file_name, suffix, use_direction, dirs, n_steps, &
       steps, values, errors, extrap2, extrap3, f0)
    character(len=*), intent(in) :: file_name, suffix
    logical, intent(in) :: use_direction(:)
    type(fd_direction_t), intent(in) :: dirs(:)
    integer, intent(in) :: n_steps(:)
    real(kind=rp), intent(in) :: steps(:, :), values(:, :), errors(:, :)
    real(kind=rp), intent(in) :: extrap2(:, :), extrap3(:, :)
    real(kind=rp), intent(in) :: f0

    character(len=1), parameter :: sep = fd_csv_sep
    character(len=*), parameter :: header = &
         'direction' // sep // 'perturbation' // sep // 'F0' // sep // &
         'F' // sep // 'pairing' // sep // 'scale' // sep // 'dFdx' // sep // &
         'error' // sep // 'error_extrapolated' // sep // 'error_extrapolated3'
    character(len=*), parameter :: row_format = '(I0,9(",",ES24.16E3))'
    integer :: unit_id, ios, k, ip, write_status(1)
    logical :: exists
    real(kind=rp) :: h

    write_status(1) = 0
    if (pe_rank .eq. 0) then
       inquire(file = 'FD_check_' // trim(fd_base_name(file_name)) // &
            trim(suffix) // '.csv', exist = exists)
       open(newunit = unit_id, file = 'FD_check_' // &
            trim(fd_base_name(file_name)) // trim(suffix) // '.csv', &
            action = 'write', position = 'append', status = 'unknown', &
            iostat = ios)
       write_status(1) = ios
       if (ios .eq. 0) then
          if (.not. exists) write(unit_id, '(A)') header
          do k = 1, size(dirs)
             if (.not. use_direction(k)) cycle
             do ip = 1, n_steps(k)
                h = dirs(k)%sign * steps(ip, k)
                write(unit_id, row_format) k, h, f0, values(ip, k), &
                     dirs(k)%sign * dirs(k)%pairing, dirs(k)%scale, &
                     (values(ip, k) - f0) / h, errors(ip, k), &
                     extrap2(ip, k), extrap3(ip, k)
             end do
          end do
          close(unit_id)
       end if
    end if

    ! Raised outside the rank guard, on a globally reduced status:
    ! `neko_error` is an `error stop`, so raising it inside the guard would
    ! abort rank 0 while every other rank walked into the next collective.
    if (glimax(write_status, 1) .ne. 0) then
       call neko_error('Could not open the FD check CSV of this case for ' &
            // 'writing')
    end if

  end subroutine fd_write_rows

  !> Decide one direction, print its verdict, and write the strict verdict.
  !!
  !! Prints and records only; the caller raises the error once every
  !! direction has been judged. Collective-free apart from the reduced status
  !! of the verdict write.
  !!
  !! @param dir The direction.
  !! @param settings The settings of the check.
  !! @param steps The steps, descending.
  !! @param errors The first-order errors.
  !! @param extrap2 The two-point extrapolated error at the smallest step.
  !! @param extrap3 The three-point extrapolated error at the smallest step.
  !! @param degenerate True when the pairing of `local` is below the
  !!        historical floor; the first-order error is then asserted, as the
  !!        historical check did, and the strict criterion only reports.
  !! @param file_name The case file name.
  !! @param suffix Suffix of the verdict file name.
  !! @param passed True if the direction passed.
  subroutine fd_judge_direction(dir, settings, steps, errors, extrap2, &
       extrap3, degenerate, file_name, suffix, passed)
    type(fd_direction_t), intent(in) :: dir
    type(fd_settings_t), intent(in) :: settings
    real(kind=rp), intent(in) :: steps(:), errors(:)
    real(kind=rp), intent(in) :: extrap2, extrap3
    logical, intent(in) :: degenerate
    character(len=*), intent(in) :: file_name, suffix
    logical, intent(out) :: passed

    type(fd_verdict_t) :: verdict
    character(len=8) :: name
    real(kind=rp) :: tol, first_order
    integer :: m, write_status(1)
    logical :: held
    character(len=256) :: reason

    name = fd_direction_names(dir%id)
    tol = settings%tolerance
    if (dir%id .eq. FD_DIR_LOCAL) tol = settings%local_tolerance
    m = size(steps)
    first_order = errors(m)

    ! The historical assertion on a degenerate `local`.
    held = abs(first_order) .le. tol
    reason = 'an asserted error exceeds the tolerance.'
    if (degenerate) reason = 'the first-order error exceeds the tolerance.'

    if (.not. settings%strict%enabled) then
       ! Negated `.le.`, so that a NaN fails.
       passed = abs(extrap2) .le. tol
       if (m .ge. 3) passed = passed .and. abs(extrap3) .le. tol
       if (dir%id .eq. FD_DIR_LOCAL) passed = passed .and. held
       if (pe_rank .eq. 0) then
          write(*, '(A,A8,A,ES12.4,A,ES12.4,A,ES12.4,A,ES10.2)') &
               ' FD verdict: ', name, ' extrapolated', extrap2, &
               '  three-point', extrap3, '  first-order', first_order, &
               '  tolerance', tol
       end if
    else if (.not. all(ieee_is_finite(errors))) then
       ! fd_evaluate would stop the run before the later verdicts.
       passed = .false.
       reason = 'an error of the sweep is not finite.'
    else
       call fd_evaluate(dir%sign * steps, errors, tol, settings%strict, &
            verdict, degenerate)
       passed = verdict%passed
       if (degenerate) passed = held
       if (.not. degenerate) reason = fd_strict_failure(verdict)
       write_status(1) = 0
       if (pe_rank .eq. 0) then
          write(*, '(A,A)') ' FD strict: direction ', trim(name)
          call fd_verdict_print(verdict, tol)
          call fd_write_verdict(file_name, suffix, dir%id, verdict, &
               write_status(1))
       end if
       if (glimax(write_status, 1) .ne. 0) then
          call neko_error('Could not open the strict-verdict CSV for ' // &
               'this case for writing')
       end if
    end if

    if (pe_rank .eq. 0 .and. degenerate) then
       write(*, '(A)') ' FD verdict: the local pairing is below the ' // &
            'historical floor.'
    end if
    if (pe_rank .eq. 0 .and. .not. passed) then
       write(*, '(A,A,A,A)') ' FD check FAILED on direction ', trim(name), &
            ': ', trim(reason)
    end if

  end subroutine fd_judge_direction

  !> Why a strict verdict did not certify, in one line.
  !!
  !! The distinction is the whole point of the strict criterion: a floor that
  !! exceeds the tolerance is a statement about the *gradient*, while an
  !! inadequate sweep or an unreachable tolerance are statements about the
  !! *test*.
  !!
  !! @param verdict The verdict.
  !! @return The reason.
  function fd_strict_failure(verdict) result(reason)
    type(fd_verdict_t), intent(in) :: verdict
    character(len=256) :: reason

    select case (verdict%status)
    case (FD_STATUS_FLOOR_EXCEEDED)
       reason = 'the finite-difference floor of this sweep exceeds the ' // &
            'tolerance (see the FD strict lines above).'
    case (FD_STATUS_UNREACHABLE)
       reason = 'the tolerance is below what the functional''s ' // &
            'reproducibility permits. This is NOT evidence that the ' // &
            'gradient is wrong.'
    case default
       reason = 'the sweep is inadequate to decide this gradient. Widen ' // &
            'or deepen it. This is NOT evidence that the gradient is wrong.'
    end select

  end function fd_strict_failure

  !> The case name without directory and without its `.case` extension.
  !! @param file_name The case file name.
  !! @return The base name.
  function fd_base_name(file_name) result(base)
    character(len=*), intent(in) :: file_name
    character(len=len(file_name)) :: base

    integer :: name_len, slash

    name_len = len_trim(file_name)
    slash = index(file_name(:name_len), '/', back = .true.)
    base = file_name(slash + 1:name_len - 5)

  end function fd_base_name

  !> Append a strict verdict to `FD_verdict_<case>.csv`.
  !!
  !! A separate file from `FD_check_<case>.csv`, which holds the rows of the
  !! sweeps.
  !!
  !! One row per direction, appended, matching how the sweep log itself
  !! accumulates; the first column is the direction identifier. Rank 0 only
  !! -- every rank holds the same verdict, and several ranks opening one
  !! path is a genuine race.
  !!
  !! The open status is *returned* rather than raised here: this runs inside
  !! a rank-0 guard, and `neko_error` is an `error stop`, so failing here
  !! would take rank 0 down alone and hang the others in the next collective.
  !! The caller reduces the status and raises the error on every rank.
  !!
  !! @param file_name The case file name, used to name the CSV.
  !! @param suffix Suffix inserted before `.csv`, empty for a single-target
  !!        run so that the historical name is kept.
  !! @param direction Identifier of the direction the verdict is for.
  !! @param verdict The verdict to record.
  !! @param write_status Zero on success, the `iostat` of the failed open
  !!        otherwise.
  subroutine fd_write_verdict(file_name, suffix, direction, verdict, &
       write_status)
    character(len=*), intent(in) :: file_name
    character(len=*), intent(in) :: suffix
    integer, intent(in) :: direction
    type(fd_verdict_t), intent(in) :: verdict
    integer, intent(out) :: write_status

    character(len=1), parameter :: sep = fd_csv_sep
    character(len=*), parameter :: header = &
         'direction' // sep // 'p_hat' // sep // 'C_hat' // sep // &
         'branch' // sep // &
         'status' // sep // 'bracketed' // sep // 'min_abs_error' // sep // &
         'min_perturbation' // sep // 'n_truncation_points' // sep // &
         'n_sign_crossings' // sep // 'C_hat_kind' // sep // 'tol_min'
    character(len=512) :: path, row
    character(len=32) :: p_str, c_str, min_str, pert_str, tol_str
    character(len=32) :: trunc_str, cross_str, dir_str
    integer :: unit_id, ios, name_len, slash
    logical :: exists

    name_len = len_trim(file_name)
    slash = index(file_name(:name_len), '/', back = .true.)
    path = 'FD_verdict_' // trim(file_name(slash+1:name_len-5)) // &
         trim(suffix) // '.csv'

    ! A field the criterion could not measure is written as `nan` rather
    ! than as a zero that would read as a measurement.
    p_str = 'nan'
    if (verdict%has_p_hat) write(p_str, '(E17.10E3)') verdict%p_hat
    c_str = 'nan'
    if (verdict%has_c_hat) write(c_str, '(E17.10E3)') verdict%c_hat
    tol_str = 'nan'
    if (verdict%has_tol_min) write(tol_str, '(E17.10E3)') verdict%tol_min
    write(min_str, '(E17.10E3)') verdict%min_abs_error
    write(pert_str, '(E17.10E3)') verdict%min_perturbation
    write(trunc_str, '(I0)') verdict%n_truncation_points
    write(cross_str, '(I0)') verdict%n_sign_crossings
    write(dir_str, '(I0)') direction

    row = trim(dir_str) // sep // trim(adjustl(p_str)) // sep // &
         trim(adjustl(c_str)) // sep // &
         trim(fd_branch_name(verdict%branch)) // sep // &
         trim(fd_status_name(verdict%status)) // sep
    if (verdict%bracketed) then
       row = trim(row) // 'true' // sep
    else
       row = trim(row) // 'false' // sep
    end if
    row = trim(row) // trim(adjustl(min_str)) // sep // &
         trim(adjustl(pert_str)) // sep // trim(adjustl(trunc_str)) // &
         sep // trim(adjustl(cross_str)) // sep // &
         trim(fd_c_hat_kind(verdict)) // sep // trim(adjustl(tol_str))

    inquire(file = trim(path), exist = exists)
    open(newunit = unit_id, file = trim(path), action = 'write', &
         position = 'append', status = 'unknown', iostat = ios)
    write_status = ios
    if (ios .ne. 0) return
    if (.not. exists) write(unit_id, '(A)') header
    write(unit_id, '(A)') trim(row)
    close(unit_id)

  end subroutine fd_write_verdict

  !> Evaluate the objective (or constraint) at the design displaced by
  !! `step * direction`.
  !!
  !! The one perturbation path of the check, also used with a zero step to
  !! restore the baseline design.
  !!
  !! The design field is stored per element, (lx, ly, lz, nelv), so a dof on an
  !! element interface has one copy per adjoining element, possibly on
  !! different MPI ranks. `direction` must therefore be **single-valued**:
  !! equal on every copy of a shared dof, on every rank holding one;
  !! `fd_directions` builds every direction from assembled, single-valued
  !! fields to guarantee that. Displacing only
  !! one copy would leave the design multi-valued at that point, which is not a
  !! perturbation of any real design variable.
  !!
  !! @param problem The problem supplying the objective/constraint value.
  !! @param sim The simulation driving the forward solve.
  !! @param des The design, updated in place with the perturbed values.
  !! @param design_vector The unperturbed design values.
  !! @param design_perturbed Work vector receiving the perturbed design.
  !! @param direction Single-valued perturbation direction; zero entries are
  !!        left untouched.
  !! @param step The signed step scaling `direction`.
  !! @param is_objective True to read the objective, false the constraint.
  !! @param constraint_index 1-based index of the constraint to read when
  !!        `is_objective` is false.
  !! @param write_index Output index handed to `sim%write`.
  !! @param constraint_vec Work vector for the constraint values.
  !! @param functional The resulting objective or constraint value.
  subroutine evaluate_perturbed(problem, sim, des, design_vector, &
       design_perturbed, direction, step, is_objective, constraint_index, &
       write_index, constraint_vec, functional)
    class(problem_t), intent(inout) :: problem
    type(simulation_t), intent(inout) :: sim
    class(design_t), intent(inout) :: des
    type(vector_t), intent(in) :: design_vector
    type(vector_t), intent(inout) :: design_perturbed
    real(kind=rp), intent(in) :: direction(:)
    real(kind=rp), intent(in) :: step
    logical, intent(in) :: is_objective
    integer, intent(in) :: constraint_index
    integer, intent(in) :: write_index
    type(vector_t), intent(inout) :: constraint_vec
    real(kind=rp), intent(out) :: functional

    integer :: j

    ! Reset the design field
    design_perturbed%x = design_vector%x

    ! Displace along the direction, keeping the design single-valued. Entries
    ! with a zero direction are skipped rather than having zero added, so that
    ! the untouched part of the design is bit-for-bit the baseline.
    do j = 1, size(direction)
       if (abs(direction(j)) .gt. 0.0_rp) then
          design_perturbed%x(j) = design_vector%x(j) + step * direction(j)
       end if
    end do

    if (NEKO_BCKND_DEVICE .eq. 1) then
       call device_memcpy(design_perturbed%x, design_perturbed%x_d, &
            design_perturbed%size(), HOST_TO_DEVICE, .true.)
    end if
    call des%update_design(design_perturbed)

    ! Compute the objective value of the perturbed design
    call problem%compute(des, sim)
    if (is_objective) then
       call problem%get_objective_value(functional)
    else
       call problem%get_constraint_values(constraint_vec)
       functional = constraint_vec%x(constraint_index)
    end if
    ! The compute solved the forward problem only, after a reset that
    ! zeroed the adjoint fields, so only the forward fields are written
    call sim%write_forward(write_index)
    call sim%reset()

  end subroutine evaluate_perturbed

  !> Fold a string to lower case, in place.
  !! @param string The string to fold.
  subroutine fd_lowercase(string)
    character(len=*), intent(inout) :: string
    integer :: ic

    do ic = 1, len(string)
       if (string(ic:ic) .ge. 'A' .and. string(ic:ic) .le. 'Z') then
          string(ic:ic) = achar(iachar(string(ic:ic)) + 32)
       end if
    end do

  end subroutine fd_lowercase

  !> Count the blank-separated tokens in a string.
  !! @param string The string to inspect.
  !! @return The number of tokens found.
  function count_tokens(string) result(n_tokens)
    character(len=*), intent(in) :: string
    integer :: n_tokens
    integer :: ic, n
    logical :: in_token

    n = len_trim(string)
    n_tokens = 0
    in_token = .false.
    do ic = 1, n
       if (string(ic:ic) .eq. ' ' .or. string(ic:ic) .eq. achar(9)) then
          in_token = .false.
       else if (.not. in_token) then
          in_token = .true.
          n_tokens = n_tokens + 1
       end if
    end do

  end function count_tokens

  !> Stop unless the analytic sensitivity is non-zero somewhere.
  !!
  !! An identically zero sensitivity, such as that of an adjoint which was
  !! never forced because the objective's time window missed every step it
  !! sampled, leaves no design variable worth probing. `maxloc` then returns
  !! the first one, which need not lie inside the design domain; perturbing it
  !! leaves the functional unchanged, and the finite difference of zero agrees
  !! exactly with the zero it is compared with.
  !!
  !! Collective: every rank must call this.
  !! @param sensitivities The analytic sensitivities, on the host.
  subroutine fd_require_sensitivity(sensitivities)
    type(vector_t), intent(in) :: sensitivities

    if (glamax(sensitivities%x, sensitivities%size()) .gt. 0.0_rp) return

    call neko_error('The computed sensitivity is identically zero, so ' // &
         'the finite-difference check has nothing to test. Check that ' // &
         'the adjoint is forced, e.g. that the objective''s time window ' // &
         'overlaps the run.')
  end subroutine fd_require_sensitivity

  !> Stop if the functional did not change under the largest perturbation.
  !!
  !! A perturbation that never reaches the functional, of design variables
  !! outside the design domain for instance, leaves it unchanged, and every
  !! finite difference of the sweep is then zero. That zero agrees with an
  !! analytic sensitivity which is zero there too, or merely far below
  !! `NEKO_EPS`, to within any tolerance. A change within ten units of
  !! round-off of the functional counts as no change.
  !!
  !! Collective: the functional values are globally reduced, so every rank
  !! takes the same branch.
  !! @param value The functional at the unperturbed design.
  !! @param perturbed_value The functional at the largest perturbation.
  !! @param perturb The largest perturbation.
  subroutine fd_require_response(value, perturbed_value, perturb)
    real(kind=rp), intent(in) :: value, perturbed_value, perturb
    character(len=512) :: message

    call fd_response_message(value, perturbed_value, perturb, message)
    if (len_trim(message) .gt. 0) call neko_error(trim(message))

  end subroutine fd_require_response

  !> The error `fd_require_response` raises, or blank if it raises none.
  !!
  !! @param value The functional at the unperturbed design.
  !! @param perturbed_value The functional at the largest perturbation.
  !! @param perturb The largest perturbation.
  !! @param message The error message, blank when the functional responds.
  subroutine fd_response_message(value, perturbed_value, perturb, message)
    real(kind=rp), intent(in) :: value, perturbed_value, perturb
    character(len=*), intent(out) :: message
    character(len=16) :: change_str, perturb_str

    message = ''
    if (abs(perturbed_value - value) .gt. &
         10.0_rp * NEKO_EPS * max(abs(value), abs(perturbed_value))) return

    write(change_str, '(ES12.4)') perturbed_value - value
    write(perturb_str, '(ES12.4)') perturb
    message = 'The functional changed by ' // &
         trim(adjustl(change_str)) // ' under the largest perturbation (' // &
         trim(adjustl(perturb_str)) // '), within round-off of its value, ' // &
         'so the perturbation did not reach it and the finite-difference ' // &
         'check has nothing to test. Check that the direction moves ' // &
         'design variables inside the design domain.'

  end subroutine fd_response_message

  !> Freeze the time grid of the baseline run of an unsteady problem, so that
  !! every perturbed run replays it.
  !! @details The adjoint of an unsteady problem differentiates the objective
  !! on the time grid of the forward run, so the finite differences have to
  !! compare runs on that grid too. A case with a variable time step has to
  !! vary it, or it tests nothing a fixed time step does not: its frozen grid
  !! must hold at least two different time steps, and the first one must not
  !! be the placeholder of 1 of Neko's time state. Call it after the baseline
  !! run, before the simulation is reset. A steady problem keeps no time
  !! grid and is left alone.
  !! @param sim The simulation, after its baseline run.
  subroutine freeze_time_grid(sim)
    type(simulation_t), intent(inout) :: sim
    type(time_step_controller_t) :: dt_controller
    real(kind=dp), allocatable :: distinct(:)
    real(kind=dp) :: dt
    integer :: n, n_distinct, k

    if (.not. sim%unsteady) return

    call sim%state_recover%freeze_time_grid()

    call sim%init_dt_controller(dt_controller)
    if (.not. dt_controller%is_variable_dt) return

    n = sim%state_recover%get_n_timesteps()
    allocate(distinct(n))
    n_distinct = 0
    do k = 1, n
       dt = sim%state_recover%get_prescribed_dt(k)
       if (any(abs(distinct(1:n_distinct) - dt) .le. LANDING_TOL * dt)) cycle
       n_distinct = n_distinct + 1
       distinct(n_distinct) = dt
    end do

    if (pe_rank .eq. 0) then
       write(*, '(A,I0,A,I0,A)') 'Frozen time grid: ', n, ' steps, ', &
            n_distinct, ' distinct time steps'
       write(*, '(4X,ES24.16)') distinct(1:n_distinct)
    end if

    if (n_distinct .lt. 2 .or. &
         abscmp(sim%state_recover%get_prescribed_dt(1), 1.0_dp)) then
       call neko_error('The case varies the time step, but its time ' // &
            'grid holds a single time step or starts from the ' // &
            'placeholder of 1')
    end if

    deallocate(distinct)
  end subroutine freeze_time_grid

  !> Drop the time grid frozen by `freeze_time_grid`.
  !! @param sim The simulation.
  subroutine unfreeze_time_grid(sim)
    type(simulation_t), intent(inout) :: sim

    if (.not. sim%unsteady) return
    call sim%state_recover%unfreeze_time_grid()
  end subroutine unfreeze_time_grid

end module sensitivity
