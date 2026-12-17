program problem_tester

  use simulation_m, only: simulation_t
  use brinkman_design, only: brinkman_design_t
  use problem, only : problem_t

  ! Standard modules shared by most of our tests
  use neko, only: neko_init, neko_finalize
  use json_module, only: json_file
  use json_utils, only: json_get, json_get_or_default
  use json_utils_ext, only: json_read_file
  use utils, only: neko_error
  use neko_top, only: neko_top_register_types
  use nekotop_logger, only: nekotop_log
  use mask_ops, only: mask_exterior_const
  use device, only: HOST_TO_DEVICE

  ! Modules specific to this test
  use num_types, only: rp
  use vector, only: vector_t
  use matrix, only: matrix_t
  use math, only: abscmp
  use sensitivity, only: compute_sensitivity, fd_read_targets, &
       fd_target_t, fd_settings_t, freeze_time_grid, unfreeze_time_grid
  use logger, only: neko_log, LOG_SIZE
  use continuation_scheduler, only: nekotop_continuation
  implicit none

  ! JSON related arguments
  integer :: argc
  character(len=256) :: parameter_file
  type(json_file) :: parameters, design_parameters

  !> The simulation we are working with
  type(simulation_t) :: sim
  !> The design type
  type(brinkman_design_t) :: des
  !> The problem type
  type(problem_t) :: prob

  !> Bound on the finite-difference errors, `optimization.fd_test_tolerance`.
  !! Every case sets its own: the right bound depends on the functional, so
  !! there is no default.
  real(kind=rp) :: tolerance
  !> Settings of the finite-difference check: steps, directions and the
  !! strict criterion, see `fd_settings_t` in tests/shared/sensitivity.f90.
  type(fd_settings_t) :: settings

  !> The analytic sensitivity of each target, read out before any sweep
  !! perturbs the design.
  type(vector_t), allocatable :: target_sensitivities(:)
  type(matrix_t) :: constraint_sensitivity

  integer :: continuation_iteration

  !> What this run checks: the weighted objective total, individual
  !! constraints, or any mixture of the two. Defaults to the historical
  !! single target when the case file names none.
  type(fd_target_t), allocatable :: targets(:)
  integer :: it, j, n_targets
  !> True once the constraint sensitivity matrix has been filled, so that a
  !! run checking several constraints reads it once rather than per target.
  logical :: constraints_read

  ! -------------------------------------------------------------------------- !
  ! Initialize the Neko environment

  call neko_init()
  call nekotop_log%init(env_prefix = "NEKO_TOP")
  call neko_top_register_types()

  ! -------------------------------------------------------------------------- !
  ! Read the parameters file as the first terminal argument

  argc = command_argument_count()
  if (argc .lt. 1) call neko_error('Missing parameter file')
  call get_command_argument(1, parameter_file)

  ! Read the parameters file
  parameters = json_read_file(trim(parameter_file))
  call json_get(parameters, 'optimization.design', design_parameters)
  if (.not. parameters%valid_path('optimization.fd_test_tolerance')) then
     call neko_error('optimization.fd_test_tolerance is missing: every ' // &
          'finite-difference case sets its own bound.')
  end if
  call json_get(parameters, 'optimization.fd_test_tolerance', tolerance)
  ! Optionally advance the continuation scheduler to the given optimisation
  ! iteration before differentiating, as the optimizer does.
  call json_get_or_default(parameters, &
       'optimization.fd_test_continuation_iteration', continuation_iteration, &
       0)

  call settings%init(parameters, tolerance)

  ! -------------------------------------------------------------------------- !
  ! Initialization of the components

  call nekotop_continuation%init(parameters)
  call sim%init(parameters)
  call des%init(design_parameters, sim)
  call prob%init(parameters, des, sim)
  if (continuation_iteration .gt. 0) then
     call nekotop_continuation%update(continuation_iteration)
  end if

  ! -------------------------------------------------------------------------- !
  ! Determine what to check. A case may name any mixture of the weighted
  ! objective total and individual constraints; a case that names nothing
  ! falls back to the historical dispatch.

  call fd_read_targets(parameters, prob, targets)
  n_targets = size(targets)

  ! -------------------------------------------------------------------------- !
  ! Compute the sensitivity with our method

  call prob%compute(des, sim)
  ! Every perturbed run replays the time grid of this one
  call freeze_time_grid(sim)

  ! Diagnostic only: print each individual objective's own value (the
  ! weighted-sum total the FD check gates on hides this). Cheap and
  ! harmless for every existing single-objective case; exists so a
  ! multi-objective case (e.g. a Pe study) can be inspected from the log
  ! alone instead of new throwaway Fortran per investigation.
  block
    type(vector_t) :: obj_values
    character(len=LOG_SIZE) :: log_buf
    integer :: obj_i
    if (prob%get_n_objectives() .gt. 1) then
       call obj_values%init(prob%get_n_objectives())
       call prob%get_all_objective_values(obj_values)
       do obj_i = 1, prob%get_n_objectives()
          write(log_buf, '(A,I0,A,ES16.9)') ' Objective ', obj_i, &
               ' value = ', obj_values%x(obj_i)
          call neko_log%message(log_buf)
       end do
       call obj_values%free()
    end if
  end block

  call prob%compute_sensitivity(des, sim)

  ! Read every target's analytic sensitivity out *before* running any sweep:
  ! a sweep perturbs the design and re-evaluates the problem, and only
  ! `compute_sensitivity` refills the sensitivity fields it would read.
  allocate(target_sensitivities(n_targets))
  constraints_read = .false.
  do it = 1, n_targets
     call target_sensitivities(it)%init(des%size())

     if (targets(it)%is_objective) then
        call des%get_sensitivity(target_sensitivities(it))
     else
        if (.not. constraints_read) then
           call constraint_sensitivity%init(prob%get_n_constraints(), &
                des%size())
           call prob%get_constraint_sensitivities(constraint_sensitivity)

           ! The layout is (n_constraints, n_design), so constraint i is a
           ! *row*. Asserted at the call site as well as inside the getter
           ! because the transposed allocation this replaces was silent at
           ! one constraint and corrupted memory at two.
           if (constraint_sensitivity%get_nrows() .ne. &
                prob%get_n_constraints() .or. &
                constraint_sensitivity%get_ncols() .ne. des%size()) then
              call neko_error('The constraint sensitivity matrix is not ' &
                   // 'shaped (n_constraints, n_design)')
           end if
           constraints_read = .true.
        end if

        do j = 1, des%size()
           target_sensitivities(it)%x(j) = &
                constraint_sensitivity%x(targets(it)%constraint_index, j)
        end do
        call target_sensitivities(it)%copy_from(HOST_TO_DEVICE, &
             sync = .true.)
     end if

     call des%convert_to_directional_derivative(target_sensitivities(it))
  end do

  call des%write(1)
  ! Write the adjoint fields before the reset below zeroes them
  call sim%write_adjoint(0)
  ! --------------------------------------
  ! Reset the simulation
  call sim%reset()

  ! -------------------------------------------------------------------------- !
  ! Compare the sensitivity computed by our method with finite differences
  ! along the case's directions, once per target. The check runs on any
  ! number of ranks.

  do it = 1, n_targets
     call compute_sensitivity(prob, sim, des, target_sensitivities(it), &
          settings, trim(parameter_file), targets(it)%is_objective, &
          sim%fluid%gs_Xh, targets(it)%constraint_index, &
          trim(targets(it)%suffix))
  end do

  call unfreeze_time_grid(sim)

  ! -------------------------------------------------------------------------- !
  ! Clean up the components

  call settings%free()

  do it = 1, n_targets
     call target_sensitivities(it)%free()
  end do
  deallocate(target_sensitivities)
  deallocate(targets)
  call constraint_sensitivity%free()

  call prob%free()
  call des%free()
  call sim%free()
  call nekotop_continuation%free()

  ! Finalize the Neko environment
  call nekotop_log%free()
  call neko_finalize()

end program problem_tester
