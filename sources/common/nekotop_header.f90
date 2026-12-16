!> @file nekotop_header.f90
!! @copyright
!! Copyright (c) 2026, The Neko-TOP Authors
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

!> @brief Header of the Neko-TOP log.
!! @details
!! Writes the Neko-TOP banner, the build of Neko-TOP and of the Neko it was
!! built against, and the job information to `nekotop_log`. Neko writes the
!! same for itself to `neko_log`.
module nekotop_header
  use, intrinsic :: iso_fortran_env, only: real32, real64, real128
  !$ use omp_lib, only: omp_get_max_threads
  use num_types, only: rp
  use comm, only: pe_size
  use system, only: system_cpu_name
  use device, only: device_name
  use utils, only: NEKO_FNAME_LEN
  use neko_config, only: NEKO_VERSION, NEKO_BUILD_INFO, NEKO_BCKND_SX, &
       NEKO_BCKND_XSMM, NEKO_BCKND_CUDA, NEKO_BCKND_HIP, NEKO_BCKND_OPENCL, &
       NEKO_BCKND_METAL, NEKO_BCKND_DEVICE
  use nekotop_config, only: NEKOTOP_VERSION, NEKOTOP_GIT_SHA, &
       NEKOTOP_BUILD_TYPE, NEKOTOP_FC, NEKOTOP_FC_FLAGS
  use nekotop_logger, only: nekotop_log, LOG_SIZE, NEKO_LOG_QUIET
  implicit none
  private

  public :: nekotop_log_header

  !> Number of characters of the compiler flags per log line.
  integer, parameter :: FLAGS_PER_LINE = 60

contains

  !> Write the header and the job information to the Neko-TOP log.
  !! @details
  !! Call once, right after `nekotop_log%init`. Only rank 0 writes.
  !! @param date Start date of the job, as from `date_and_time`. Defaults
  !! to the time of the call, as does `time`.
  !! @param time Start time of the job, as from `date_and_time`.
  subroutine nekotop_log_header(date, time)
    character(len=8), intent(in), optional :: date
    character(len=10), intent(in), optional :: time
    character(len=LOG_SIZE) :: log_buf
    character(len=NEKO_FNAME_LEN) :: info_buf
    character(len=8) :: start_date
    character(len=10) :: start_time
    integer :: nthrds, i

    call nekotop_log%newline(NEKO_LOG_QUIET)
    call nekotop_log%message( &
         '    _  __  ____  __ __  ____        ______  ____    ___', &
         NEKO_LOG_QUIET)
    call nekotop_log%message( &
         '   / |/ / / __/ / //_/ / __ \  ___ /_  __/ / __ \  / _ \', &
         NEKO_LOG_QUIET)
    call nekotop_log%message( &
         '  /    / / _/  / ,<   / /_/ / /__/  / /   / /_/ / / ___/', &
         NEKO_LOG_QUIET)
    call nekotop_log%message( &
         ' /_/|_/ /___/ /_/|_|  \____/       /_/    \____/ /_/', &
         NEKO_LOG_QUIET)
    call nekotop_log%newline(NEKO_LOG_QUIET)

    log_buf = ' (version: ' // NEKOTOP_VERSION // ')'
    call nekotop_log%message(log_buf, NEKO_LOG_QUIET)
    log_buf = ' (build: ' // NEKOTOP_GIT_SHA // ', ' // NEKOTOP_BUILD_TYPE &
         // ', ' // NEKOTOP_FC // ')'
    call nekotop_log%message(log_buf, NEKO_LOG_QUIET)
    do i = 1, max(len(NEKOTOP_FC_FLAGS), 1), FLAGS_PER_LINE
       if (i .eq. 1) then
          log_buf = ' flags:  '
       else
          log_buf = ''
       end if
       log_buf(10:) = NEKOTOP_FC_FLAGS(i:min(i + FLAGS_PER_LINE - 1, &
            len(NEKOTOP_FC_FLAGS)))
       call nekotop_log%message(log_buf, NEKO_LOG_QUIET)
    end do
    log_buf = ' (built against Neko ' // trim(NEKO_VERSION) // ')'
    call nekotop_log%message(log_buf, NEKO_LOG_QUIET)
    info_buf = ' ' // trim(NEKO_BUILD_INFO)
    call nekotop_log%message(info_buf, NEKO_LOG_QUIET)
    call nekotop_log%newline(NEKO_LOG_QUIET)

    call nekotop_log%section('Job Information')

    call date_and_time(date = start_date, time = start_time)
    if (present(date)) start_date = date
    if (present(time)) start_time = time
    write(log_buf, '(A,A,A,A,1X,A,1X,A,A,A,A,A)') 'Start time: ', &
         start_time(1:2), ':', start_time(3:4), '/', start_date(1:4), '-', &
         start_date(5:6), '-', start_date(7:8)
    call nekotop_log%message(log_buf, NEKO_LOG_QUIET)

    ! Query the thread count without opening a parallel region, which would
    ! start an OpenMP thread pool that lives until the program exits.
    nthrds = 1
    !$ nthrds = omp_get_max_threads()
    if (pe_size .eq. 1) then
       write(log_buf, '(A,I0,A)') 'Running on: ', pe_size, ' MPI rank'
    else
       write(log_buf, '(A,I0,A)') 'Running on: ', pe_size, ' MPI ranks'
    end if
    if (nthrds .gt. 1) then
       write(log_buf(len_trim(log_buf) + 1:), '(A,I0,A)') ', using ', &
            nthrds, ' thrds each'
    end if
    call nekotop_log%message(log_buf, NEKO_LOG_QUIET)

    log_buf = 'CPU type  : '
    call system_cpu_name(log_buf(13:))
    call nekotop_log%message(log_buf, NEKO_LOG_QUIET)

    ! The same wording as in the job information of the Neko log.
    log_buf = 'Bcknd type: '
    if (NEKO_BCKND_SX .eq. 1) then
       log_buf(13:) = 'SX-Aurora'
    else if (NEKO_BCKND_XSMM .eq. 1) then
       log_buf(13:) = 'CPU (libxsmm)'
    else if (NEKO_BCKND_CUDA .eq. 1) then
       log_buf(13:) = 'Accelerator (CUDA)'
    else if (NEKO_BCKND_HIP .eq. 1) then
       log_buf(13:) = 'Accelerator (HIP)'
    else if (NEKO_BCKND_OPENCL .eq. 1) then
       log_buf(13:) = 'Accelerator (OpenCL)'
    else if (NEKO_BCKND_METAL .eq. 1) then
       log_buf(13:) = 'Accelerator (Metal)'
    else
       log_buf(13:) = 'CPU'
    end if
    call nekotop_log%message(log_buf, NEKO_LOG_QUIET)

    if (NEKO_BCKND_DEVICE .eq. 1) then
       log_buf = 'Dev. name : '
       call device_name(log_buf(13:))
       call nekotop_log%message(log_buf, NEKO_LOG_QUIET)
    end if

    select case (rp)
    case (real32)
       log_buf = 'Real type : single precision'
    case (real64)
       log_buf = 'Real type : double precision'
    case (real128)
       log_buf = 'Real type : quad precision'
    case default
       log_buf = 'Real type : unknown'
    end select
    call nekotop_log%message(log_buf, NEKO_LOG_QUIET)

    call nekotop_log%end_section()

  end subroutine nekotop_log_header

end module nekotop_header
