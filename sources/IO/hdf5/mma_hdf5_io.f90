!> @file mma_hdf5_checkpoint.f90
!! @brief HDF5 IO submodule for the mma object.
!! @details
!! This submodule provides routines for saving and loading the mma
!! optimization object to and from HDF5 files in a parallel-aware manner.
!! @copyright
!! Copyright (c) 2024-2026, The Neko-TOP Authors
!! All rights reserved.
!!
!! Redistribution and use in source and binary forms, with or without
!! modification, are permitted provided that the following conditions
!! are met:
!!
!!   * Redistributions of source code must retain the above copyright
!!     notice, object list of conditions and the following disclaimer.
!!
!!   * Redistributions in binary form must reproduce the above
!!     copyright notice, object list of conditions and the following
!!     disclaimer in the documentation and/or other materials provided
!!     with the distribution.
!!
!!   * Neither the name of the authors nor the names of its
!!     contributors may be used to endorse or promote products derived
!!     from object software without specific prior written permission.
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

!> Submodule for handling HDF5 IO for the mma object.
submodule (mma) mma_hdf5_io
  use hdf5
  use mpi_f08, only: MPI_Scan, MPI_INFO_NULL, MPI_INTEGER8, MPI_MAX, MPI_MIN, &
       MPI_IN_PLACE, MPI_Bcast, MPI_LOGICAL
  use math, only: abscmp
  use comm, only: pe_size
  use hdf5_session, only: hdf5_session_init, hdf5_session_finalize
  implicit none

  !> Format of the MMA checkpoint, written as the attribute `format`.
  !! Checkpoints of earlier versions have no such attribute; they may hold
  !! the dummy constraint of a problem without constraints.
  integer, parameter :: MMA_CHECKPOINT_FORMAT = 2

contains

  !> Write the MMA object to an HDF5 file (parallel-aware).
  !! For the device backend this routine first copies all vectors and
  !! matrices from the device to the host, then performs the write; the cpu
  !! backend keeps its state on the host (see mma_copy_from). Currently the
  !! low-level HDF5 write is delegated to the project's I/O layer. If no I/O
  !! layer is available at link time a runtime error will be raised.
  !! @param object The MMA object to save.
  !! @param filename The HDF5 file to write to.
  !! @param overwrite Logical flag to allow overwriting existing files.
  module subroutine mma_save_checkpoint_hdf5(object, filename, overwrite)
    class(mma_t), intent(inout) :: object
    character(len=*), intent(in) :: filename
    logical, intent(in), optional :: overwrite
    integer(hid_t) :: fapl_id, xf_id, file_id, dset_id, filespace, memspace, &
         attr_id, grp_id, str_type, mma_grp_id
    integer(hid_t) :: H5T_NEKO_REAL
    integer(hsize_t), dimension(1) :: ddim, dcount, doffset
    integer :: ierr, info, drank
    logical :: file_exists, mma_exists, overwrite_flag
    integer :: n_accum, n_array(pe_size)

    overwrite_flag = .false.
    if (present(overwrite)) overwrite_flag = overwrite

    ! For the device backend, copy the state to the host; the cpu backend
    ! keeps its state on the host (see mma_copy_from)
    call object%copy_from(DEVICE_TO_HOST, sync = .true.)

    ! Gather the per-rank n values
    n_array = -1
    n_array(pe_rank + 1) = object%n
    call MPI_Allreduce(MPI_IN_PLACE, n_array, pe_size, MPI_INTEGER, MPI_MAX, &
         NEKO_COMM, ierr)

    ! ------------------------------------------------------------------------ !
    ! Prepare the HDF5 file, settings for MPIO access and groups

    call hdf5_session_init()
    call h5pcreate_f(H5P_FILE_ACCESS_F, fapl_id, ierr)
    info = MPI_INFO_NULL%mpi_val
    call h5pset_fapl_mpio_f(fapl_id, NEKO_COMM%mpi_val, info, ierr)

    ! Handle overwriting if the file exists
    ! Rank 0 decides, so that every rank takes the same collective path
    file_exists = .false.
    if (pe_rank .eq. 0) inquire(file=trim(filename), exist=file_exists)
    call MPI_Bcast(file_exists, 1, MPI_LOGICAL, 0, NEKO_COMM)
    if (.not. file_exists) then
       call h5fcreate_f(trim(filename), H5F_ACC_TRUNC_F, file_id, ierr, &
            access_prp = fapl_id)

       ! Create the MMA/checkpoint group
       call h5gcreate_f(file_id, "MMA", mma_grp_id, ierr)
       call h5gcreate_f(mma_grp_id, "checkpoint", grp_id, ierr)

    else
       call h5fopen_f(trim(filename), H5F_ACC_RDWR_F, file_id, ierr, fapl_id)

       ! Check for existing MMA group
       mma_exists = .false.
       call h5lexists_f(file_id, '/MMA', mma_exists, ierr)

       if (.not. mma_exists) then
          ! Create the MMA/checkpoint group
          call h5gcreate_f(file_id, "MMA", mma_grp_id, ierr)
          call h5gcreate_f(mma_grp_id, "checkpoint", grp_id, ierr)
       else
          ! Open the existing "MMA" group
          call h5gopen_f(file_id, 'MMA', mma_grp_id, ierr)
          call h5lexists_f(mma_grp_id, 'checkpoint', mma_exists, ierr)

          if (mma_exists .and. overwrite_flag) then
             call h5gunlink_f(mma_grp_id, "checkpoint", ierr)
             call h5gcreate_f(mma_grp_id, "checkpoint", grp_id, ierr)
          else
             call neko_error('mma: HDF5 file "' // trim(filename) // '" ' // &
                  'already contains MMA group; use overwrite option to replace')
          end if
       end if
    end if
    call h5gclose_f(mma_grp_id, ierr)

    ! Assign the correct HDF5 data type based on the neko real kind
    select case (rp)
    case (dp)
       H5T_NEKO_REAL = H5T_NATIVE_DOUBLE
    case (sp)
       H5T_NEKO_REAL = H5T_NATIVE_REAL
    case default
       call neko_error('mma: unsupported real kind for HDF5')
    end select

    ! ------------------------------------------------------------------------ !
    ! Write basic Parameters attributes

    ! Integer-valued attributes
    ddim = 1
    call h5screate_f(H5S_SCALAR_F, filespace, ierr)

    call h5acreate_f(grp_id, 'n_global', H5T_NATIVE_INTEGER, filespace, &
         attr_id, ierr, h5p_default_f, h5p_default_f)
    call h5awrite_f(attr_id, H5T_NATIVE_INTEGER, object%n_global, ddim, ierr)
    call h5aclose_f(attr_id, ierr)

    call h5acreate_f(grp_id, 'm', H5T_NATIVE_INTEGER, filespace, attr_id, &
         ierr, h5p_default_f, h5p_default_f)
    call h5awrite_f(attr_id, H5T_NATIVE_INTEGER, object%m, ddim, ierr)
    call h5aclose_f(attr_id, ierr)

    ! The iteration limit and the smallest barrier parameter of the
    ! subsolvers only exist with constraints
    if (.not. object%unconstrained_problem) then
       call h5acreate_f(grp_id, 'max_iter', H5T_NATIVE_INTEGER, filespace, &
            attr_id, ierr, h5p_default_f, h5p_default_f)
       call h5awrite_f(attr_id, H5T_NATIVE_INTEGER, object%max_iter, ddim, &
            ierr)
       call h5aclose_f(attr_id, ierr)
    end if

    call h5acreate_f(grp_id, 'format', H5T_NATIVE_INTEGER, filespace, &
         attr_id, ierr, h5p_default_f, h5p_default_f)
    call h5awrite_f(attr_id, H5T_NATIVE_INTEGER, MMA_CHECKPOINT_FORMAT, ddim, &
         ierr)
    call h5aclose_f(attr_id, ierr)

    ! Real-valued attributes

    call h5acreate_f(grp_id, 'asyinit', H5T_NEKO_REAL, filespace, attr_id, &
         ierr, h5p_default_f, h5p_default_f)
    call h5awrite_f(attr_id, H5T_NEKO_REAL, object%asyinit, ddim, ierr)
    call h5aclose_f(attr_id, ierr)

    call h5acreate_f(grp_id, 'asyincr', H5T_NEKO_REAL, filespace, attr_id, &
         ierr, h5p_default_f, h5p_default_f)
    call h5awrite_f(attr_id, H5T_NEKO_REAL, object%asyincr, ddim, ierr)
    call h5aclose_f(attr_id, ierr)

    call h5acreate_f(grp_id, 'asydecr', H5T_NEKO_REAL, filespace, attr_id, &
         ierr, h5p_default_f, h5p_default_f)
    call h5awrite_f(attr_id, H5T_NEKO_REAL, object%asydecr, ddim, ierr)
    call h5aclose_f(attr_id, ierr)

    if (.not. object%unconstrained_problem) then
       call h5acreate_f(grp_id, 'epsimin', H5T_NEKO_REAL, filespace, &
            attr_id, ierr, h5p_default_f, h5p_default_f)
       call h5awrite_f(attr_id, H5T_NEKO_REAL, object%epsimin, ddim, ierr)
       call h5aclose_f(attr_id, ierr)
    end if

    call h5acreate_f(grp_id, 'move_limit', H5T_NEKO_REAL, filespace, attr_id, &
         ierr, h5p_default_f, h5p_default_f)
    call h5awrite_f(attr_id, H5T_NEKO_REAL, object%move_limit, ddim, ierr)
    call h5aclose_f(attr_id, ierr)

    ! String-valued attributes

    ! Create the string type
    call h5tcopy_f(H5T_FORTRAN_S1, str_type, ierr)
    call h5tset_strpad_f(str_type, H5T_STR_SPACEPAD_F, ierr)

    ddim(1) = len_trim(object%bcknd)
    call h5tset_size_f(str_type, ddim(1), ierr)
    call h5acreate_f(grp_id, 'bcknd', str_type, filespace, attr_id, &
         ierr, h5p_default_f, h5p_default_f)
    call h5awrite_f(attr_id, str_type, object%bcknd, ddim, ierr)
    call h5aclose_f(attr_id, ierr)

    ddim(1) = len_trim(object%subsolver)
    call h5tset_size_f(str_type, ddim(1), ierr)
    call h5acreate_f(grp_id, 'subsolver', str_type, filespace, attr_id, &
         ierr, h5p_default_f, h5p_default_f)
    call h5awrite_f(attr_id, str_type, object%subsolver, ddim, ierr)
    call h5aclose_f(attr_id, ierr)

    ! Close the string type
    call h5tclose_f(str_type, ierr)

    ! Close the scalar filespace
    call h5sclose_f(filespace, ierr)

    ! Array-valued attributes
    drank = 1
    ddim = pe_size
    call h5screate_simple_f(drank, ddim, filespace, ierr)

    call h5acreate_f(grp_id, 'n', H5T_NATIVE_INTEGER, filespace, attr_id, ierr)
    call h5awrite_f(attr_id, H5T_NATIVE_INTEGER, n_array, ddim, ierr)
    call h5aclose_f(attr_id, ierr)

    call h5sclose_f(filespace, ierr)

    ! ------------------------------------------------------------------------ !
    ! Global arrays datasets

    ! The penalty parameters, a0 and the vectors of size m, only exist when
    ! there are constraints
    if (.not. object%unconstrained_problem) then
       ddim(1) = 1
       call h5screate_f(H5S_SCALAR_F, filespace, ierr)

       call h5dcreate_f(grp_id, 'a0', H5T_NEKO_REAL, filespace, dset_id, ierr)
       call h5dwrite_f(dset_id, H5T_NEKO_REAL, object%a0, ddim, ierr)
       call h5dclose_f(dset_id, ierr)
       call h5sclose_f(filespace, ierr)

       ddim(1) = object%m
       drank = 1

       call h5screate_simple_f(drank, ddim, filespace, ierr)

       call h5dcreate_f(grp_id, 'a', H5T_NEKO_REAL, filespace, dset_id, ierr)
       call h5dwrite_f(dset_id, H5T_NEKO_REAL, object%a%x, ddim, ierr)
       call h5dclose_f(dset_id, ierr)

       call h5dcreate_f(grp_id, 'c', H5T_NEKO_REAL, filespace, dset_id, ierr)
       call h5dwrite_f(dset_id, H5T_NEKO_REAL, object%c%x, ddim, ierr)
       call h5dclose_f(dset_id, ierr)

       call h5dcreate_f(grp_id, 'd', H5T_NEKO_REAL, filespace, dset_id, ierr)
       call h5dwrite_f(dset_id, H5T_NEKO_REAL, object%d%x, ddim, ierr)
       call h5dclose_f(dset_id, ierr)

       ! Close the filespace
       call h5sclose_f(filespace, ierr)
    end if

    ! ------------------------------------------------------------------------ !
    ! Write per-rank datasets

    ! Define the sizes and offsets
    call MPI_Scan(object%n, n_accum, 1, MPI_INTEGER, MPI_SUM, NEKO_COMM, ierr)

    drank = 1
    dcount(1) = object%n
    doffset(1) = n_accum - object%n
    ddim(1) = object%n_global

    ! Create a file and memory space
    call h5screate_simple_f(drank, ddim, filespace, ierr)
    call h5screate_simple_f(drank, dcount, memspace, ierr)

    ! Dataset transfer property list: collective
    call h5pcreate_f(H5P_DATASET_XFER_F, xf_id, ierr)
    call h5pset_dxpl_mpio_f(xf_id, H5FD_MPIO_COLLECTIVE_F, ierr)

    ! Select hyperslab in the file space
    call h5sselect_hyperslab_f(filespace, H5S_SELECT_SET_F, doffset, dcount, &
         ierr)

    ! Write the bounds, the previous designs and the asymptotes
    call mma_write_dist(grp_id, 'xmin', object%xmin, H5T_NEKO_REAL, &
         filespace, memspace, xf_id)
    call mma_write_dist(grp_id, 'xmax', object%xmax, H5T_NEKO_REAL, &
         filespace, memspace, xf_id)
    call mma_write_dist(grp_id, 'xold1', object%xold1, H5T_NEKO_REAL, &
         filespace, memspace, xf_id)
    call mma_write_dist(grp_id, 'xold2', object%xold2, H5T_NEKO_REAL, &
         filespace, memspace, xf_id)
    call mma_write_dist(grp_id, 'low', object%low, H5T_NEKO_REAL, &
         filespace, memspace, xf_id)
    call mma_write_dist(grp_id, 'upp', object%upp, H5T_NEKO_REAL, &
         filespace, memspace, xf_id)

    ! Close the spaces used
    call h5sclose_f(filespace, ierr)
    call h5sclose_f(memspace, ierr)
    call h5pclose_f(xf_id, ierr)

    ! ------------------------------------------------------------------------ !
    ! Close the group and file

    call h5gclose_f(grp_id, ierr)
    call h5fclose_f(file_id, ierr)
    call h5pclose_f(fapl_id, ierr)

    call hdf5_session_finalize()

  end subroutine mma_save_checkpoint_hdf5

  !> Read the MMA object from an HDF5 file (parallel-aware).
  !! This routine performs the read and then, for the device backend, copies
  !! all vectors and matrices from the host to the device; the cpu backend
  !! keeps its state on the host (see mma_copy_from).
  !! @param object The MMA object to load data into.
  !! @param filename The HDF5 file to read from.
  module subroutine mma_load_checkpoint_hdf5(object, filename)
    class(mma_t), intent(inout) :: object
    character(len=*), intent(in) :: filename
    integer(hid_t) :: fapl_id, file_id, dset_id, attr_id, grp_id
    integer(hid_t) :: str_type, filespace, memspace, xf_id, space_id
    integer(hid_t) :: H5T_NEKO_REAL
    integer(hsize_t), dimension(1) :: ddim, dcount, doffset
    integer(hsize_t) :: n_stored
    integer :: ierr, info, mpi_comm, mismatch
    integer :: n, n_global, m, max_iter, n_accum, n_array(pe_size)
    real(kind=rp) :: asyinit, asyincr, asydecr, epsimin, move_limit
    logical :: move_limit_exists, format_exists, dummy_constraint
    logical :: subsolver_parameters

    character(len=*), parameter :: h5_group = '/MMA/checkpoint'
    character(len=12) :: bcknd, subsolver
    character(len=128) :: msg

    ! Initialize reader values
    n = -1
    n_global = -1
    m = -1
    max_iter = -1
    asyinit = -1.0_rp
    asyincr = -1.0_rp
    asydecr = -1.0_rp
    epsimin = -1.0_rp
    move_limit = object%move_limit

    bcknd = ''
    subsolver = ''

    ! MPI interfaces
    info = MPI_INFO_NULL%mpi_val
    mpi_comm = NEKO_COMM%mpi_val

    ! Open file and prepare reading
    call hdf5_session_init()
    call h5pcreate_f(H5P_FILE_ACCESS_F, fapl_id, ierr)
    call h5pset_fapl_mpio_f(fapl_id, mpi_comm, info, ierr)
    call h5fopen_f(trim(filename), H5F_ACC_RDONLY_F, file_id, ierr, &
         access_prp = fapl_id)
    call h5gopen_f(file_id, h5_group, grp_id, ierr)

    if (ierr .ne. 0) then
       call neko_error('mma: unable to open HDF5 file "' // trim(filename) // &
            '" or group "' // trim(h5_group) // '".')
    end if

    ! Assign the correct HDF5 data type based on the neko real kind
    select case (rp)
    case (dp)
       H5T_NEKO_REAL = H5T_NATIVE_DOUBLE
    case (sp)
       H5T_NEKO_REAL = H5T_NATIVE_REAL
    case default
       call neko_error('mma: unsupported real kind for HDF5')
    end select

    ! ------------------------------------------------------------------------ !
    ! Read basic Parameters attributes

    ! Read scalar attributes
    ddim(1) = 1
    call h5aopen_f(grp_id, 'n_global', attr_id, ierr)
    call h5aread_f(attr_id, H5T_NATIVE_INTEGER, n_global, ddim, ierr)
    call h5aclose_f(attr_id, ierr)

    call h5aopen_f(grp_id, 'm', attr_id, ierr)
    call h5aread_f(attr_id, H5T_NATIVE_INTEGER, m, ddim, ierr)
    call h5aclose_f(attr_id, ierr)

    ! The iteration limit and the smallest barrier parameter of the
    ! subsolvers only exist with constraints. They are read and compared
    ! when both the problem and the checkpoint have constraints, as every
    ! checkpoint with constraints holds them. A problem without constraints
    ! ignores them, also in the checkpoints of earlier versions that hold
    ! them: those without constraints, and those with the dummy constraint.
    subsolver_parameters = .not. object%unconstrained_problem .and. m .gt. 0
    if (subsolver_parameters) then
       call h5aopen_f(grp_id, 'max_iter', attr_id, ierr)
       call h5aread_f(attr_id, H5T_NATIVE_INTEGER, max_iter, ddim, ierr)
       call h5aclose_f(attr_id, ierr)
    end if

    call h5aopen_f(grp_id, 'asyinit', attr_id, ierr)
    call h5aread_f(attr_id, H5T_NEKO_REAL, asyinit, ddim, ierr)
    call h5aclose_f(attr_id, ierr)

    call h5aopen_f(grp_id, 'asyincr', attr_id, ierr)
    call h5aread_f(attr_id, H5T_NEKO_REAL, asyincr, ddim, ierr)
    call h5aclose_f(attr_id, ierr)

    call h5aopen_f(grp_id, 'asydecr', attr_id, ierr)
    call h5aread_f(attr_id, H5T_NEKO_REAL, asydecr, ddim, ierr)
    call h5aclose_f(attr_id, ierr)

    if (subsolver_parameters) then
       call h5aopen_f(grp_id, 'epsimin', attr_id, ierr)
       call h5aread_f(attr_id, H5T_NEKO_REAL, epsimin, ddim, ierr)
       call h5aclose_f(attr_id, ierr)
    end if

    format_exists = .false.
    call h5aexists_f(grp_id, 'format', format_exists, ierr)

    move_limit_exists = .false.
    call h5aexists_f(grp_id, 'move_limit', move_limit_exists, ierr)
    if (move_limit_exists) then
       call h5aopen_f(grp_id, 'move_limit', attr_id, ierr)
       call h5aread_f(attr_id, H5T_NEKO_REAL, move_limit, ddim, ierr)
       call h5aclose_f(attr_id, ierr)
    end if

    ! Read strings
    call h5aopen_f(grp_id, 'bcknd', attr_id, ierr)
    call h5aget_type_f(attr_id, str_type, ierr)
    call h5aread_f(attr_id, str_type, bcknd, ddim, ierr)
    call h5tclose_f(str_type, ierr)
    call h5aclose_f(attr_id, ierr)

    call h5aopen_f(grp_id, 'subsolver', attr_id, ierr)
    call h5aget_type_f(attr_id, str_type, ierr)
    call h5aread_f(attr_id, str_type, subsolver, ddim, ierr)
    call h5tclose_f(str_type, ierr)
    call h5aclose_f(attr_id, ierr)

    ! Read array attribute n. The read fills the stored extent, one entry per
    ! rank of the run that wrote the checkpoint, so it must match the rank
    ! count. The extent is the same on every rank, so all of them stop here.
    call h5aopen_f(grp_id, 'n', attr_id, ierr)
    if (ierr .ne. 0) then
       call neko_error('mma: checkpoint has no attribute n')
    end if
    call h5aget_space_f(attr_id, space_id, ierr)
    call h5sget_simple_extent_npoints_f(space_id, n_stored, ierr)
    call h5sclose_f(space_id, ierr)
    if (n_stored .ne. int(pe_size, hsize_t)) then
       write(msg, '(A,I0,A,I0,A)') 'mma: checkpoint was written with a ' // &
            'different number of ranks (', n_stored, ', this run has ', &
            pe_size, ')'
       call neko_error(trim(msg))
    end if

    n_array = -1
    ddim(1) = int(pe_size, hsize_t)
    call h5aread_f(attr_id, H5T_NATIVE_INTEGER, n_array, ddim, ierr)
    call h5aclose_f(attr_id, ierr)

    ! ------------------------------------------------------------------------ !
    ! Ensure the MMA object is allocated with the same configuration as the file

    if (n_global .ne. object%n_global) then
       call neko_error('mma: mismatch in n_global during HDF5 read')
    end if

    ! The local sizes differ per rank, so agree on the outcome before the
    ! collective reads
    mismatch = 0
    if (n_array(pe_rank + 1) .ne. object%n) mismatch = 1
    call MPI_Allreduce(MPI_IN_PLACE, mismatch, 1, MPI_INTEGER, MPI_MAX, &
         NEKO_COMM, ierr)
    if (mismatch .ne. 0) then
       call neko_error('mma: mismatch in n during HDF5 read')
    end if

    ! Earlier versions gave a problem without constraints one dummy
    ! constraint, with value -1, sensitivity 0 and no log column, so that
    ! their checkpoints of such a problem hold m = 1. Those checkpoints have
    ! no format attribute, and hold nothing of the constraint but a, c and d,
    ! which come from the case file, so that the dummy constraint cannot be
    ! told from a genuine one. A checkpoint without a format attribute and
    ! with one constraint is therefore taken into a problem without any,
    ! with a warning, and only the state of the design variables is read
    ! from it. Any other mismatch in m is an error.
    dummy_constraint = object%unconstrained_problem .and. m .eq. 1 .and. &
         .not. format_exists
    if (dummy_constraint) then
       call neko_log%warning('mma: the checkpoint "' // trim(filename) // &
            '" is from an earlier version and has one constraint, but ' // &
            'the problem has none. It is taken to hold the dummy ' // &
            'constraint those versions gave a problem without ' // &
            'constraints, and only the state of the design variables is ' // &
            'read. If it came from a problem with a real constraint, that ' // &
            'constraint is now dropped.')
    else if (m .ne. object%m) then
       call neko_error('mma: mismatch in m during HDF5 read')
    end if
    if (subsolver_parameters) then
       if (max_iter .ne. object%max_iter) then
          call neko_error('mma: mismatch in max_iter during HDF5 read')
       end if
    end if
    if (.not. abscmp(asyinit, object%asyinit)) then
       call neko_error('mma: mismatch in asyinit during HDF5 read')
    end if
    if (.not. abscmp(asyincr, object%asyincr)) then
       call neko_error('mma: mismatch in asyincr during HDF5 read')
    end if
    if (.not. abscmp(asydecr, object%asydecr)) then
       call neko_error('mma: mismatch in asydecr during HDF5 read')
    end if
    if (subsolver_parameters) then
       if (.not. abscmp(epsimin, object%epsimin)) then
          call neko_error('mma: mismatch in epsimin during HDF5 read')
       end if
    end if
    if (move_limit_exists) then
       if (.not. abscmp(move_limit, object%move_limit)) then
          call neko_error('mma: mismatch in move_limit during HDF5 read')
       end if
    end if
    if (trim(bcknd) .ne. trim(object%bcknd)) then
       call neko_error('mma: mismatch in bcknd during HDF5 read')
    end if
    if (trim(subsolver) .ne. trim(object%subsolver)) then
       call neko_error('mma: mismatch in subsolver during HDF5 read')
    end if

    ! ------------------------------------------------------------------------ !
    ! Global arrays datasets

    ! The penalty parameters only exist when there are constraints; m
    ! matches the object, checked above. Those of a dummy constraint are not
    ! read, as the problem has no constraints.
    if (.not. object%unconstrained_problem) then
       ddim(1) = 1
       call h5dopen_f(grp_id, 'a0', dset_id, ierr)
       call h5dread_f(dset_id, H5T_NEKO_REAL, object%a0, ddim, ierr)
       call h5dclose_f(dset_id, ierr)

       ddim(1) = m
       call h5dopen_f(grp_id, 'a', dset_id, ierr)
       call h5dread_f(dset_id, H5T_NEKO_REAL, object%a%x, ddim, ierr)
       call h5dclose_f(dset_id, ierr)

       call h5dopen_f(grp_id, 'c', dset_id, ierr)
       call h5dread_f(dset_id, H5T_NEKO_REAL, object%c%x, ddim, ierr)
       call h5dclose_f(dset_id, ierr)

       call h5dopen_f(grp_id, 'd', dset_id, ierr)
       call h5dread_f(dset_id, H5T_NEKO_REAL, object%d%x, ddim, ierr)
       call h5dclose_f(dset_id, ierr)
    end if

    ! ------------------------------------------------------------------------ !
    ! Read per-rank datasets

    ddim(1) = object%n

    ! Define the sizes and offsets (each pe_rank reads its local n from the global array)
    call MPI_Scan(object%n, n_accum, 1, MPI_INTEGER, MPI_SUM, NEKO_COMM, ierr)

    dcount(1) = object%n
    doffset(1) = n_accum - object%n
    ddim(1) = object%n_global

    ! Create file and memory space (pe_rank = 1 for 1D arrays)
    call h5screate_simple_f(1, ddim, filespace, ierr)
    call h5screate_simple_f(1, dcount, memspace, ierr)

    ! Dataset transfer property list: MPI collective I/O
    call h5pcreate_f(H5P_DATASET_XFER_F, xf_id, ierr)
    call h5pset_dxpl_mpio_f(xf_id, H5FD_MPIO_COLLECTIVE_F, ierr)

    ! Select hyperslab in the file space for object pe_rank
    call h5sselect_hyperslab_f(filespace, H5S_SELECT_SET_F, doffset, dcount, &
         ierr)

    call mma_read_dist(grp_id, 'xmin', object%xmin, H5T_NEKO_REAL, &
         filespace, memspace, xf_id)
    call mma_read_dist(grp_id, 'xmax', object%xmax, H5T_NEKO_REAL, &
         filespace, memspace, xf_id)
    call mma_read_dist(grp_id, 'xold1', object%xold1, H5T_NEKO_REAL, &
         filespace, memspace, xf_id)
    call mma_read_dist(grp_id, 'xold2', object%xold2, H5T_NEKO_REAL, &
         filespace, memspace, xf_id)
    call mma_read_dist(grp_id, 'low', object%low, H5T_NEKO_REAL, &
         filespace, memspace, xf_id)
    call mma_read_dist(grp_id, 'upp', object%upp, H5T_NEKO_REAL, &
         filespace, memspace, xf_id)

    ! Close transfer property list and dataspaces
    call h5pclose_f(xf_id, ierr)
    call h5sclose_f(memspace, ierr)
    call h5sclose_f(filespace, ierr)

    ! ------------------------------------------------------------------------ !
    ! Close the group and file

    call h5gclose_f(grp_id, ierr)
    call h5fclose_f(file_id, ierr)
    call h5pclose_f(fapl_id, ierr)

    call hdf5_session_finalize()

    ! For the device backend, copy the state to the device; the cpu backend
    ! keeps its state on the host (see mma_copy_from)
    call object%copy_from(HOST_TO_DEVICE, sync = .true.)

  end subroutine mma_load_checkpoint_hdf5

  ! -------------------------------------------------------------------------- !
  ! Private helpers

  !> Write this rank's part of a distributed vector to a new dataset,
  !! collectively.
  !! @details A rank without design variables still takes part in the
  !! collective write, with an empty selection and a placeholder buffer, since
  !! the host array of an empty vector may be unallocated.
  !! @param grp_id The group to create the dataset in.
  !! @param name The name of the dataset.
  !! @param vec The local part of the vector.
  !! @param h5t_real The HDF5 type of the values.
  !! @param filespace The file space, with this rank's part selected.
  !! @param memspace The memory space of this rank's part.
  !! @param xf_id The dataset transfer property list.
  subroutine mma_write_dist(grp_id, name, vec, h5t_real, filespace, memspace, &
       xf_id)
    integer(hid_t), intent(in) :: grp_id, h5t_real, filespace, memspace, xf_id
    character(len=*), intent(in) :: name
    type(vector_t), intent(in) :: vec
    integer(hid_t) :: dset_id
    integer(hsize_t) :: dcount(1)
    real(kind=rp) :: empty(1)
    integer :: ierr

    empty = 0.0_rp
    dcount(1) = int(vec%size(), hsize_t)

    call h5dcreate_f(grp_id, name, h5t_real, filespace, dset_id, ierr)
    if (vec%size() .gt. 0) then
       call h5dwrite_f(dset_id, h5t_real, vec%x, dcount, ierr, &
            file_space_id = filespace, mem_space_id = memspace, &
            xfer_prp = xf_id)
    else
       call h5dwrite_f(dset_id, h5t_real, empty, dcount, ierr, &
            file_space_id = filespace, mem_space_id = memspace, &
            xfer_prp = xf_id)
    end if
    call h5dclose_f(dset_id, ierr)

  end subroutine mma_write_dist

  !> Read this rank's part of a distributed vector from a dataset,
  !! collectively.
  !! @details A rank without design variables still takes part in the
  !! collective read, with an empty selection and a placeholder buffer, since
  !! the host array of an empty vector may be unallocated.
  !! @param grp_id The group holding the dataset.
  !! @param name The name of the dataset.
  !! @param vec The local part of the vector, read into its host array.
  !! @param h5t_real The HDF5 type of the values.
  !! @param filespace The file space, with this rank's part selected.
  !! @param memspace The memory space of this rank's part.
  !! @param xf_id The dataset transfer property list.
  subroutine mma_read_dist(grp_id, name, vec, h5t_real, filespace, memspace, &
       xf_id)
    integer(hid_t), intent(in) :: grp_id, h5t_real, filespace, memspace, xf_id
    character(len=*), intent(in) :: name
    type(vector_t), intent(inout) :: vec
    integer(hid_t) :: dset_id
    integer(hsize_t) :: dcount(1)
    real(kind=rp) :: empty(1)
    integer :: ierr

    dcount(1) = int(vec%size(), hsize_t)

    call h5dopen_f(grp_id, name, dset_id, ierr)
    if (vec%size() .gt. 0) then
       call h5dread_f(dset_id, h5t_real, vec%x, dcount, ierr, &
            file_space_id = filespace, mem_space_id = memspace, &
            xfer_prp = xf_id)
    else
       call h5dread_f(dset_id, h5t_real, empty, dcount, ierr, &
            file_space_id = filespace, mem_space_id = memspace, &
            xfer_prp = xf_id)
    end if
    call h5dclose_f(dset_id, ierr)

  end subroutine mma_read_dist

end submodule mma_hdf5_io
