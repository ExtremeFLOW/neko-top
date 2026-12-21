!> @file adjoint_case.f90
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

! Implements the `adjoint_case_t` type.
module adjoint_case
  use num_types, only: dp, sp
  use case, only: case_t
  use adjoint_fluid_scheme, only: adjoint_fluid_scheme_t
  use adjoint_fluid_fctry, only: adjoint_fluid_scheme_factory
  use adjoint_fluid_pnpn, only: adjoint_fluid_pnpn_t
  use adjoint_curl_curl, only: adjoint_curl_curl_check
  use adjoint_density, only: adjoint_density_check
  use fluid_pnpn, only: fluid_pnpn_t
  use adjoint_output, only: adjoint_output_t
  use scalar_ic, only: set_scalar_ic
  use checkpoint, only: chkp_t
  use chkp_output, only: chkp_output_t
  use flow_ic, only: set_flow_ic
  use output_controller, only: output_controller_t
  use time_based_controller, only: time_based_controller_t
  use file, only: file_t
  use json_module, only: json_file
  use json_utils, only: json_get, json_get_or_default, json_extract_item, &
       json_get_or_lookup, json_get_or_lookup_or_default
  use adjoint_scalar_scheme, only: adjoint_scalar_scheme_t
  use adjoint_scalar_pnpn, only : adjoint_scalar_pnpn_t
  use logger, only : neko_log
  use time_state, only : time_state_t
  use utils, only: neko_error
  use adjoint_scalar_convection_source_term, only: &
       adjoint_scalar_convection_source_term_t
  use json_utils_ext, only: json_key_fallback
  use adjoint_scalars, only: adjoint_scalars_t
  use field, only: field_t
  implicit none
  private
  public :: adjoint_case_t

  !> Adjoint case type.
  !! Todo: This should Ideally be a subclass of case_t, however, that is not yet
  !! supported by Neko.
  type :: adjoint_case_t
     !> Adjoint fluid
     class(adjoint_fluid_scheme_t), allocatable :: fluid_adj
     !> Adjoint scalar
     type(adjoint_scalars_t), allocatable :: adjoint_scalars
     !> Source term coupling the adjoint scalar to the adjoint fluid. The
     !! source-term handler of the adjoint fluid computes a copy of it, added
     !! at initialisation; this one is never computed, and
     !! `set_coupling_scalar` points it at the scalar the copy reads.
     !! `init_exact_transpose` changes the copy alone.
     type(adjoint_scalar_convection_source_term_t), allocatable :: &
          adjoint_convection_term
     type(case_t), pointer :: case
     type(time_state_t) :: time
     type(chkp_t) :: chkp
     type(chkp_output_t) :: chkp_out

     ! Fields
     type(adjoint_output_t) :: f_out
     type(output_controller_t) :: output_controller
     type(time_based_controller_t) :: norm_output_ctrl
     type(file_t) :: norm_output_file
     logical :: norm_output_enabled = .false.

     logical :: have_scalar = .false.

   contains
     procedure, pass(this) :: init => adjoint_init_from_json
     procedure, pass(this) :: free => adjoint_free
     !> Point the coupling term at the primal scalar or at its first lag.
     procedure, pass(this) :: set_coupling_scalar => &
          adjoint_case_set_coupling_scalar
     !> Prepare the adjoint scalars for the exact transpose of the time
     !! scheme.
     procedure, pass(this) :: init_exact_transpose => &
          adjoint_case_init_exact_transpose
  end type adjoint_case_t

contains

  !> Constructor from JSON.
  !! @param this The adjoint case.
  !! @param neko_case The primal case, whose parameters set up the adjoint.
  subroutine adjoint_init_from_json(this, neko_case)
    class(adjoint_case_t), target, intent(inout) :: this
    type(case_t), target, intent(inout) :: neko_case

    call this%free()

    this%case => neko_case
    call adjoint_case_init_common(this, neko_case)

  end subroutine adjoint_init_from_json

  !> Initialise the adjoint case from the (loaded) params object of the
  !! primal case.
  !! @param this The adjoint case.
  !! @param neko_case The primal case.
  subroutine adjoint_case_init_common(this, neko_case)
    class(adjoint_case_t), target, intent(inout) :: this
    type(case_t), target, intent(inout) :: neko_case
    integer :: lx
    real(kind=dp) :: real_val
    character(len=:), allocatable :: string_val, file_format, name
    character(len=:), allocatable :: norm_control, norm_file
    integer :: precision, integer_val, layout
    integer :: n_scalars_primal, n_scalars_adjoint, i
    logical :: scalar
    logical :: logical_val

    ! extra things for json
    type(json_file) :: ic_json, numerics_params
    type(json_file) :: scalar_params_primal, scalar_params_adjoint, json_subdict
    character(len=:), allocatable :: json_key
    logical :: dealias

    !
    ! Setup adjoint fluid
    !
    call json_get(neko_case%params, 'case.fluid.scheme', string_val)
    call adjoint_fluid_scheme_factory(this%fluid_adj, trim(string_val))

    call json_get(neko_case%params, 'case.numerics.polynomial_order', lx)
    lx = lx + 1 ! add 1 to get number of gll points

    call this%chkp%init()
    call this%chkp%add_time_state(this%time)

    ! Checked before the adjoint fluid is initialised, which assumes a
    ! three-dimensional mesh.
    if (neko_case%msh%gdim .ne. 3) then
       call neko_error("The adjoint requires a three-dimensional mesh: " // &
            "the transpose of the curl-curl pressure term is exact in " // &
            "three dimensions only.")
    end if

    select type (f => this%fluid_adj)
    type is (adjoint_fluid_pnpn_t)
       call f%init(neko_case%msh, lx, neko_case%params, &
            neko_case%user, this%chkp)

       ! Reject the cases for which the adjoint curl-curl load is not the
       ! transpose of the primal's term. Both boundary condition lists are
       ! complete only here.
       select type (pf => neko_case%fluid)
       type is (fluid_pnpn_t)
          call adjoint_curl_curl_check(pf%bc_sym_surface, f%bc_sym_surface, &
               pf%c_Xh%cyclic)
       class default
          call neko_error("The adjoint requires the Pn/Pn primal fluid " // &
               "scheme (case.fluid.scheme = pnpn).")
       end select
    end select

    ! The adjoint is the transpose of the forward step only for a density
    ! uniform in space. Both densities are set by now; they are checked
    ! again wherever a user routine may change them later.
    call adjoint_density_check(neko_case%fluid%rho, "fluid")
    call adjoint_density_check(this%fluid_adj%rho, "adjoint fluid")
    !
    ! Setup adjoint scalar
    !
    ! @todo no adjoint_scalars factory for now, probably not needed

    ! check how many adjoint scalars
    scalar = .false.
    n_scalars_adjoint = 0
    if (neko_case%params%valid_path('case.adjoint_scalar')) then
       call json_get_or_default(neko_case%params, &
            'case.adjoint_scalar.enabled', scalar, .true.)
       n_scalars_adjoint = 1
       n_scalars_primal = 1
    else if (neko_case%params%valid_path('case.adjoint_scalars')) then
       call neko_case%params%info('case.adjoint_scalars', &
            n_children = n_scalars_adjoint)
       call neko_case%params%info('case.scalars', n_children = n_scalars_primal)
       if (n_scalars_adjoint > 0) then
          scalar = .true.
       end if
    end if

    this%have_scalar = scalar






    if (this%have_scalar) then
       allocate(this%adjoint_scalars)
       call json_get(neko_case%params, 'case.numerics', &
            numerics_params)
       if (neko_case%params%valid_path('case.adjoint_scalar')) then
          ! For backward compatibility
          call json_get(neko_case%params, 'case.adjoint_scalar', &
               scalar_params_adjoint)
          call json_get(neko_case%params, 'case.scalar', &
               scalar_params_primal)
          call this%adjoint_scalars%init(neko_case%msh, neko_case%fluid%c_Xh, &
               neko_case%fluid%gs_Xh, scalar_params_adjoint, &
               scalar_params_primal, numerics_params, neko_case%user, &
               this%chkp, neko_case%fluid%ulag, neko_case%fluid%vlag, &
               neko_case%fluid%wlag, neko_case%fluid%ext_bdf, &
               neko_case%fluid%rho)
          ! allocate the coupling term
          allocate(this%adjoint_convection_term)
          ! The coupling term is the transpose of the linearised primal
          ! scalar advection, so it is dealiased exactly when that advection
          ! is.
          call json_get(numerics_params, 'dealias', dealias)

          ! The over-integration stack is only needed if this term dealiases
          if (dealias) then
             call this%fluid_adj%require_gauss_stack()
          end if

          ! initialize the coupling term
          call this%adjoint_convection_term%init_from_components( &
               this%fluid_adj%f_adj_x, this%fluid_adj%f_adj_y, &
               this%fluid_adj%f_adj_z, &
               this%case%scalars%scalar_fields(1)%scalar%s, &
               this%adjoint_scalars%adjoint_scalar_fields(1)%s_adj, &
               this%fluid_adj%c_Xh, this%fluid_adj%c_Xh_GL, &
               this%fluid_adj%GLL_to_GL, &
               dealias, this%fluid_adj%scratch_GL)

          select type (f => this%fluid_adj)
          type is (adjoint_fluid_pnpn_t)
             ! append the coupling term to the adjoint velocity equation
             call f%source_term%add(this%adjoint_convection_term)
          end select
       else
          ! Multiple scalars

          call json_get(this%case%params, &
               'case.adjoint_scalars', scalar_params_adjoint)
          call json_get(this%case%params, &
               'case.scalars', scalar_params_primal)
          call this%adjoint_scalars%init(n_scalars_adjoint, n_scalars_primal, &
               neko_case%msh, neko_case%fluid%c_Xh, neko_case%fluid%gs_Xh, &
               scalar_params_adjoint, scalar_params_primal, numerics_params, &
               neko_case%user, this%chkp, neko_case%fluid%ulag, &
               neko_case%fluid%vlag, neko_case%fluid%wlag, &
               neko_case%fluid%ext_bdf, neko_case%fluid%rho)
          call neko_error('The adjoint scaling coupling term have not yet' // &
               'been implemented for multiple scalars')
       end if
    end if

    !
    ! Time control
    !
    call json_get(this%case%params, 'case.time', json_subdict)
    call this%time%init(json_subdict)

    !
    ! Setup user defined conditions
    !
    ! if (neko_case%params%valid_path('case.fluid.inflow_condition')) then
    !    call json_get(neko_case%params, 'case.fluid.inflow_condition.type', &
    !         string_val)
    !    if (trim(string_val) .eq. 'user') then
    !       call neko_case%fluid%set_usr_inflow(neko_case%user%fluid_user_if)
    !    end if
    ! end if

    ! Setup user boundary conditions for the scalar.
    ! if (adjoint_scalars) then
    !    call neko_case%adjoint_scalars%set_user_bc(&
    !         neko_case%user%scalar_user_bc)
    ! end if

    !
    ! Setup initial conditions
    !

    call neko_log%section("Adjoint initial condition")
    json_key = json_key_fallback(neko_case%params, &
         'case.adjoint_fluid.initial_condition', 'case.fluid.initial_condition')

    call json_get(neko_case%params, json_key, ic_json)
    call json_get(ic_json, 'type', string_val)

    if (trim(string_val) .ne. 'user') then
       call set_flow_ic( &
            this%fluid_adj%u_adj, this%fluid_adj%v_adj, this%fluid_adj%w_adj, &
            this%fluid_adj%p_adj, this%fluid_adj%c_Xh, this%fluid_adj%gs_Xh, &
            string_val, ic_json)
    else
       call set_flow_ic( &
            this%fluid_adj%u_adj, this%fluid_adj%v_adj, this%fluid_adj%w_adj, &
            this%fluid_adj%p_adj, this%fluid_adj%c_Xh, this%fluid_adj%gs_Xh, &
            neko_case%user%initial_conditions, neko_case%fluid%name)
    end if

    call neko_log%end_section()

    if (this%have_scalar) then

       if (neko_case%params%valid_path('case.adjoint_scalar')) then
          ! we shouldn't fallback to the primal here.
          call json_get(neko_case%params, &
               'case.adjoint_scalar.initial_condition.type', string_val)
          call json_get(neko_case%params, &
               'case.adjoint_scalar.initial_condition', ic_json)

          !call neko_log%section("Adjoint scalar initial condition ")

          if (trim(string_val) .ne. 'user') then
             ! Adjoint scalar k defaults to field-file slot k - 1, where
             ! adjoint_output_t writes it (the first in the temperature
             ! slot); the same rule as Neko's scalars_set_initial_conditions.
             ! Here k = 1.
             call set_scalar_ic(&
                  this%adjoint_scalars%adjoint_scalar_fields(1)%s_adj, &
                  this%adjoint_scalars%adjoint_scalar_fields(1)%c_Xh, &
                  this%adjoint_scalars%adjoint_scalar_fields(1)%gs_Xh, &
                  string_val, ic_json, 0)
          else
             call neko_error("user ICs not implemented for adjoint scalar")
             ! call set_scalar_ic(this%adjoint_scalars%s_adj, &
             !      this%adjoint_scalars%c_Xh, this%adjoint_scalars%gs_Xh, &
             !      this%usr%scalar_user_ic, neko_case%params)
          end if

          ! call neko_log%end_section()
       else

          ! Handle multiple scalars
          do i = 1, n_scalars_adjoint
             call json_extract_item(neko_case%params, 'case.adjoint_scalars', &
                  i, scalar_params_adjoint)
             call json_get(scalar_params_adjoint, &
                  'initial_condition.type', string_val)
             call json_get(scalar_params_adjoint, &
                  'initial_condition', json_subdict)

             if (trim(string_val) .ne. 'user') then
                ! Adjoint scalar i defaults to field-file slot i - 1, where
                ! adjoint_output_t writes it (the first in the temperature
                ! slot); the same rule as Neko's
                ! scalars_set_initial_conditions.
                call set_scalar_ic(&
                     this%adjoint_scalars%adjoint_scalar_fields(i)%s_adj, &
                     this%adjoint_scalars%adjoint_scalar_fields(i)%c_Xh, &
                     this%adjoint_scalars%adjoint_scalar_fields(i)%gs_Xh, &
                     string_val, json_subdict, i - 1)
             else
                call neko_error("user ICs not implemented for adjoint scalar")
             end if
          end do
       end if
    end if

    ! Add initial conditions to BDF fluid_adj (if present)
    select type (f => this%fluid_adj)
    type is (adjoint_fluid_pnpn_t)
       call f%ulag%set(f%u_adj)
       call f%vlag%set(f%v_adj)
       call f%wlag%set(f%w_adj)
    end select

    !
    ! Validate that the neko_case is properly setup for time-stepping
    !
    call this%fluid_adj%validate

    if (this%have_scalar) then
       call this%adjoint_scalars%validate()
    end if

    !
    ! Setup output precision of the field files
    !
    call json_get_or_default(neko_case%params, 'case.output_precision', &
         string_val, 'single')

    if (trim(string_val) .eq. 'double') then
       precision = dp
    else
       precision = sp
    end if

    !
    ! Setup output layout of the field bp file
    !
    call json_get_or_lookup_or_default(neko_case%params, &
         'case.output_layout', layout, 1)

    !
    ! Setup output_controller
    !
    call json_get_or_default(neko_case%params, &
         'case.adjoint_fluid.output_filename', name, "adjoint")
    call json_get_or_default(neko_case%params, &
         'case.adjoint_fluid.output_format', file_format, 'fld')
    call json_get_or_default(neko_case%params, &
         'case.adjoint_fluid.output_mesh_in_all_files', &
         logical_val, .false.)
    call this%output_controller%init(this%time%end_time)
    if (scalar) then
       call this%f_out%init(precision, this%fluid_adj, &
            this%adjoint_scalars, name = name, &
            path = trim(neko_case%output_directory), &
            fmt = trim(file_format), layout = layout, &
            always_write_mesh = logical_val)
    else
       call this%f_out%init(precision, this%fluid_adj, name = name, &
            path = trim(neko_case%output_directory), &
            fmt = trim(file_format), layout = layout, &
            always_write_mesh = logical_val)
    end if

    call json_get_or_default(neko_case%params, &
         'case.adjoint_fluid.output_subdivide', logical_val, .false.)
    call this%f_out%file_%set_subdivide(logical_val)

    call json_get_or_default(neko_case%params, &
         'case.adjoint_fluid.output_control', string_val, 'never')

    if (trim(string_val) .eq. 'org') then
       ! yes, it should be real_val below for type compatibility
       call json_get_or_lookup(neko_case%params, 'case.nsamples', integer_val)
       real_val = real(integer_val, kind=dp)
       call this%output_controller%add(this%f_out, real_val, 'nsamples')
    else if (trim(string_val) .eq. 'never') then
       call this%output_controller%add(this%f_out, 0.0_dp, 'never')
    else if (trim(string_val) .eq. 'tsteps' .or. &
         trim(string_val) .eq. 'nsamples') then
       call json_get_or_lookup(neko_case%params, &
            'case.adjoint_fluid.output_value', integer_val)
       real_val = real(integer_val, kind=dp)
       call this%output_controller%add(this%f_out, real_val, string_val)
    else if (trim(string_val) .eq. 'simulationtime') then
       call json_get_or_lookup(neko_case%params, &
            'case.adjoint_fluid.output_value', real_val)
       call this%output_controller%add(this%f_out, real_val, string_val)
    else
       call neko_log%error('Unknown output control type for the fluid: ' // &
            trim(string_val))
    end if

    !
    ! Setup adjoint norm output
    !
    call json_get_or_default(neko_case%params, &
         'case.adjoint_fluid.norm_output_control', norm_control, 'never')
    if (trim(norm_control) .ne. 'never') then
       call json_get_or_default(neko_case%params, &
            'case.adjoint_fluid.norm_output_value', real_val, 1.0_dp)
       call json_get_or_default(neko_case%params, &
            'case.adjoint_fluid.norm_output_file', norm_file, &
            'adjoint_norm.csv')
       call this%norm_output_file%init(trim(neko_case%output_directory) // &
            trim(norm_file))
       call this%norm_output_file%set_header('Time, Norm')
       call this%norm_output_file%set_overwrite(.true.)
       call this%norm_output_ctrl%init(this%time%start_time, &
            this%time%end_time, trim(norm_control), real_val)
       this%norm_output_enabled = .true.
    end if

    ! !
    ! ! Save checkpoints (if nothing specified, default to saving at end of sim)
    ! !
    ! call json_get_or_default(neko_case%params, 'case.output_checkpoints',&
    !      logical_val, .true.)
    ! if (logical_val) then
    !    call json_get_or_default(neko_case%params, 'case.checkpoint_format', &
    !         string_val, "chkp")
    !   neko_case%f_chkp = chkp_output_t(this%fluid_adj%chkp, &
    ! path = output_directory, &
    !         ! fmt = trim(string_val))
    !    call json_get_or_default(neko_case%params, 'case.checkpoint_control', &
    !         string_val, "simulationtime")
    !    call json_get_or_default(neko_case%params, 'case.checkpoint_value', &
    ! real_val,&
    !         1e10_rp)
    !   call this%output_controller%add(this%f_chkp, real_val, string_val)
    ! end if

    !
    ! Initialize time and step
    !
    this%time%t = 0.0_dp
    this%time%tstep = 0

  end subroutine adjoint_case_init_common

  !> Destructor.
  !! @param this The adjoint case.
  subroutine adjoint_free(this)
    class(adjoint_case_t), intent(inout) :: this

    if (allocated(this%fluid_adj)) then
       call this%fluid_adj%free()
       deallocate(this%fluid_adj)
    end if

    if (allocated(this%adjoint_scalars)) then
       call this%adjoint_scalars%free()
       deallocate(this%adjoint_scalars)
    end if

    if (allocated(this%adjoint_convection_term)) then
       call this%adjoint_convection_term%free()
       deallocate(this%adjoint_convection_term)
    end if

    nullify(this%case)

    ! call this%time%free()
    call this%chkp%free()
    call this%chkp_out%free()

    ! Fields
    call this%f_out%free()
    call this%output_controller%free()
    call this%norm_output_ctrl%free()
    call this%norm_output_file%free()
    this%norm_output_enabled = .false.

    this%have_scalar = .false.

  end subroutine adjoint_free

  !> Point the term coupling the adjoint scalar to the adjoint fluid at the
  !! primal scalar or at its first lag.
  !! @details Forward scalar step \f$ m \f$ advects the scalar of state
  !! \f$ m - 1 \f$ with the velocity of state \f$ m \f$, at every time
  !! order. The coupling term of the adjoint of state \f$ m \f$ to the
  !! adjoint fluid transposes that advection, so an unsteady simulation has
  !! it read, from initialisation on, the scalar of state \f$ m - 1 \f$,
  !! which the state recovery restores as the first lag of the primal
  !! scalar. The adjoint fluid extrapolates the term over the adjoint steps,
  !! which transposes the extrapolation of the advection over the forward
  !! steps rather than shifting its level, so the lag is the right level at
  !! every order, and at a constant time step the transpose is exact. The
  !! steady adjoint reads the primal scalar itself. The source-term handler
  !! of the adjoint fluid holds a copy of the term, added at
  !! initialisation, so that copy is the one changed here; this one, never
  !! computed, is pointed at the same scalar only so that both read one
  !! field. `init_exact_transpose` changes the copy alone, so the two need
  !! not agree otherwise. Anything but exactly one such term stops the run.
  !! @param this The adjoint case.
  !! @param lagged Whether the term reads the first lag of the primal
  !! scalar rather than the primal scalar.
  subroutine adjoint_case_set_coupling_scalar(this, lagged)
    class(adjoint_case_t), target, intent(inout) :: this
    logical, intent(in) :: lagged
    type(field_t), pointer :: s
    integer :: i, n_coupling

    if (.not. allocated(this%adjoint_convection_term)) return

    if (lagged) then
       s => this%case%scalars%scalar_fields(1)%scalar%slag%lf(1)
    else
       s => this%case%scalars%scalar_fields(1)%scalar%s
    end if
    this%adjoint_convection_term%s => s

    n_coupling = 0
    select type (f => this%fluid_adj)
    type is (adjoint_fluid_pnpn_t)
       if (allocated(f%source_term%source_terms)) then
          do i = 1, size(f%source_term%source_terms)
             select type (st => f%source_term%source_terms(i)%source_term)
             type is (adjoint_scalar_convection_source_term_t)
                n_coupling = n_coupling + 1
                st%s => s
             end select
          end do
       end if
    class default
       call neko_error("The adjoint scalar coupling term needs " // &
            "adjoint_fluid_pnpn_t")
    end select
    nullify(s)

    if (n_coupling .ne. 1) then
       call neko_error("The adjoint scalar needs exactly one term " // &
            "coupling it to the adjoint fluid")
    end if
  end subroutine adjoint_case_set_coupling_scalar

  !> Prepare the adjoint scalars for the exact transpose of the time scheme.
  !! @details Forward scalar step \f$ m \f$ advects the scalar of state
  !! \f$ m - 1 \f$ with the velocity of state \f$ m \f$, and scalar steps
  !! \f$ m \f$ to \f$ m + 2 \f$ extrapolate that advection. The coupling
  !! term of the adjoint of state \f$ m \f$ to the adjoint fluid therefore
  !! reads the scalar of state \f$ m - 1 \f$, which the state recovery
  !! restores as the first lag of the primal scalar and which
  !! `set_coupling_scalar` points it at in either time transpose, and the
  !! combination of the adjoint scalar levels \f$ m \f$ to \f$ m + 2 \f$
  !! that the exact step forms, and is added without extrapolation. The
  !! source-term handler of the adjoint fluid holds a copy of the term, added
  !! at initialisation, so that copy is the one changed here. Anything but
  !! exactly one such term stops the run.
  !! @param this The adjoint case.
  subroutine adjoint_case_init_exact_transpose(this)
    class(adjoint_case_t), target, intent(inout) :: this
    integer :: i, n_coupling

    if (.not. allocated(this%adjoint_scalars)) return
    do i = 1, size(this%adjoint_scalars%adjoint_scalar_fields)
       call this%adjoint_scalars%adjoint_scalar_fields(i)%init_exact()
    end do

    n_coupling = 0
    select type (f => this%fluid_adj)
    type is (adjoint_fluid_pnpn_t)
       if (allocated(f%source_term%source_terms)) then
          do i = 1, size(f%source_term%source_terms)
             select type (st => f%source_term%source_terms(i)%source_term)
             type is (adjoint_scalar_convection_source_term_t)
                n_coupling = n_coupling + 1
                st%s_adj => &
                     this%adjoint_scalars%adjoint_scalar_fields(1)%s_adj_c
                if (st%extrapolate) then
                   st%extrapolate = .false.
                   f%source_term%n_unextrapolated = &
                        f%source_term%n_unextrapolated + 1
                end if
             end select
          end do
       end if
    class default
       call neko_error("The exact time transpose needs adjoint_fluid_pnpn_t")
    end select

    if (n_coupling .ne. 1) then
       call neko_error("The exact time transpose of the adjoint scalar " // &
            "needs exactly one term coupling it to the adjoint fluid")
    end if
  end subroutine adjoint_case_init_exact_transpose

end module adjoint_case
