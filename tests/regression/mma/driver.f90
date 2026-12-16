program usrneko

  use problem, only: problem_t
  use optimizer, only: optimizer_t, optimizer_factory

  use json_module, only: json_file
  use utils, only: neko_error
  use json_utils_ext, only: json_read_file

  use mpi_f08, only: MPI_Init, MPI_Wtime, MPI_COMM_WORLD, MPI_Barrier

  use example_problem_1d_beam, only: example_problem_1d_beam_register_types

  use design_3dto1d , only: design_3dto1d_t
  use neko, only: neko_init, neko_finalize
  use nekotop_logger, only: nekotop_log
  use nekotop_header, only: nekotop_log_header
  use case, only: case_t
  use field, only: field_t
  use num_types, only: rp, dp
  use vector, only: vector_t

  use comm, only: pe_rank, neko_comm
  use device, only: DEVICE_TO_HOST

  implicit none

  ! JSON related arguments
  integer :: argc
  type(json_file) :: parameters
  character(len=256) :: parameter_file

  ! MPI parameters
  integer :: ierr

  !> neko case and field types
  type(case_t) :: neko_case
  type(field_t) :: neko_field

  ! !> The design
  type(design_3dto1d_t) :: des

  !> The problem type
  type(problem_t) :: prob

  !> The optimizer (in this case mma)
  class(optimizer_t), allocatable :: opt

  integer :: nloc, i
  type(vector_t) :: initdesign
  real(kind=dp) :: t_start, t_end

  !> For getting objectives and constraints values though getters in problem_t
  type(vector_t) :: all_objectives, constraint_value
  real(rp) :: objective_value

  ! -------------------------------------------------------------------------- !
  ! Initialize the MPI environment

  call MPI_Init(ierr)

  ! -------------------------------------------------------------------------- !
  ! Read the parameters file as the first terminal argument

  argc = command_argument_count()
  if (argc .lt. 1) call neko_error('Missing parameter file')
  call get_command_argument(1, parameter_file)

  ! Read the parameters file
  parameters = json_read_file(trim(parameter_file))

  ! -------------------------------------------------------------------------- !
  ! Initialization of the components
  call neko_init(neko_case)
  call nekotop_log%init(env_prefix = "NEKO_TOP")
  call nekotop_log_header()
  call neko_field%init(neko_case%msh, neko_case%fluid%Xh, "neko_field")
  nloc = neko_field%dof%size()

  call des%init_from_components(nloc)

  ! initialize the design
  call initdesign%init(des%size())
  initdesign = 0.5_rp
  call des%update_design(initdesign)

  ! -------------------------------------------------------------------------- !
  ! Construct the problem

  ! Make the beam objective and constraints known to the factories, so that
  ! the problem creates them from optimization.objectives and
  ! optimization.constraints in the case file.
  call example_problem_1d_beam_register_types()

  ! initialize the problem
  call prob%init(parameters, des)

  call MPI_Barrier(neko_comm, ierr)
  ! -------------------------------------------------------------------------- !
  ! Perform finite difference validation of the tip deflection
  !   if (pe_rank .eq. 0) then
  !      print *, "Performing finite difference validation..."
  !   end if
  !   call finite_difference_validation(des, 1, 1.0e-6_rp)

  call prob%update_objectives(des)
  call prob%update_objective_sensitivities(des)
  call prob%update_constraints(des)
  call prob%update_constraint_sensitivities(des)

  call all_objectives%init(prob%get_n_objectives())
  call constraint_value%init(prob%get_n_constraints())

  call prob%get_objective_value(objective_value)
  call prob%get_all_objective_values(all_objectives)
  call prob%get_constraint_values(constraint_value)

  call all_objectives%copy_from(DEVICE_TO_HOST, sync = .false.)
  call constraint_value%copy_from(DEVICE_TO_HOST, sync = .true.)

  if (pe_rank .eq. 0) then
     write(*, '(A,I0)') "Global number of design variables: ", des%size_global()
     write(*, '(A,I0)') "Number of objectives: ", prob%get_n_objectives()
     write(*, '(A,I0)') "Number of constraints: ", prob%get_n_constraints()
     write(*, '(A,F12.6)') "Objective value: ", objective_value
     do i = 1, all_objectives%size()
        write(*, '(A,I2,A,F12.6)') "  Objective ", i, ": ", &
             all_objectives%x(i)
     end do
     write(*, '(A)') "Constraint values:"
     do i = 1, constraint_value%size()
        write(*, '(A,I2,A,F12.6)') "  Constraint ", i, ": ", &
             constraint_value%x(i)
     end do
  end if

  ! -------------------------------------------------------------------------- !
  ! Execute the optimization
  call optimizer_factory(opt, parameters, prob, des)

  call MPI_Barrier(MPI_COMM_WORLD, ierr)
  t_start = MPI_Wtime()

  call opt%run(prob, des)

  call MPI_Barrier(MPI_COMM_WORLD, ierr)
  t_end = MPI_Wtime()

  if (pe_rank .eq. 0) then
     write(*,'(A,F12.6,A)') "Optimizer execution time:", t_end - t_start, "s"
  end if

  ! -------------------------------------------------------------------------- !
  ! Clean up the components
  call initdesign%free()
  call all_objectives%free()
  call constraint_value%free()
  call opt%free()
  call prob%free()
  call des%free()

  if (allocated(opt)) deallocate(opt)

  call nekotop_log%free()

  ! Finalize the Neko environment last, since it also finalizes the device
  call neko_finalize(neko_case)

end program usrneko


! ========================================================================== !
! Finite difference validation subroutines
! ========================================================================== !

subroutine finite_difference_validation(des, k_test, delta)
  use comm, only: pe_rank
  use example_problem_1d_beam, only: deflection_con
  use design_3dto1d, only: design_3dto1d_t
  use num_types, only: rp
  use vector, only: vector_t

  type(design_3dto1d_t), intent(in) :: des
  integer, intent(in) :: k_test
  real(rp), intent(in) :: delta

  type(vector_t) :: designvec
  type(design_3dto1d_t) :: pert_design
  type(deflection_con) :: obj
  real(rp) :: f_original, f_perturbed, fd_derivative, analytical_derivative
  real(rp) :: error, rel_error
  integer :: n
  real(rp), allocatable :: sensitivities(:)

  ! Initialize objective
  call obj%deflection_con_init(des)

  ! Get original value and sensitivities
  call obj%update_value(des)
  call obj%update_sensitivity(des)
  f_original = obj%value

  n = des%size()
  allocate(sensitivities(n))
  sensitivities = obj%sensitivity%x

  ! Create perturbed design
  call pert_design%init_from_components(n)
  call designvec%init(n)
  call des%get_values(designvec)
  if (k_test >= 1 .and. k_test <= n) then
     designvec%x(k_test) = designvec%x(k_test) + delta
  end if
  call pert_design%update_design(designvec)


  ! Compute perturbed value
  call obj%update_value(pert_design)
  f_perturbed = obj%value

  ! Finite difference derivative
  fd_derivative = (f_perturbed - f_original) / delta
  analytical_derivative = sensitivities(k_test)

  ! Calculate error
  error = abs(fd_derivative - analytical_derivative)
  if (abs(analytical_derivative) > 1.0e-12_rp) then
     rel_error = error / abs(analytical_derivative)
  else
     rel_error = error
  end if

  ! Output results
  if (pe_rank .eq. 0) then
     print *, "=============================================="
     print *, "FINITE DIFFERENCE VALIDATION"
     print *, "=============================================="
     print *, "Test variable index:      ", k_test
     print *, "Perturbation size (delta):", delta
     print *, "Original function value:  ", f_original
     print *, "Perturbed function value: ", f_perturbed
     print *, "Finite difference deriv:  ", fd_derivative
     print *, "Analytical derivative:    ", analytical_derivative
     print *, "Absolute error:           ", error
     print *, "Relative error:           ", rel_error
     print *, "=============================================="
  end if

  deallocate(sensitivities)
  call obj%free()
end subroutine finite_difference_validation
