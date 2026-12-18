/**
 * @file mma.hip
 * @copyright
 * Copyright (c) 2025-2026, The Neko-TOP Authors
 * All rights reserved.
 *
 * Redistribution and use in source and binary forms, with or without
 * modification, are permitted provided that the following conditions
 * are met:
 *
 *   * Redistributions of source code must retain the above copyright
 *     notice, this list of conditions and the following disclaimer.
 *
 *   * Redistributions in binary form must reproduce the above
 *     copyright notice, this list of conditions and the following
 *     disclaimer in the documentation and/or other materials provided
 *     with the distribution.
 *
 *   * Neither the name of the authors nor the names of its
 *     contributors may be used to endorse or promote products derived
 *     from this software without specific prior written permission.
 *
 * THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
 * "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
 * LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS
 * FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE
 * COPYRIGHT OWNER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT,
 * INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING,
 * BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES;
 * LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
 * CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT
 * LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN
 * ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
 * POSSIBILITY OF SUCH DAMAGE.
 */

// System includes
#include <stdio.h>
#include <stdlib.h>

// Device includes
#include <hip/hip_runtime.h>
#include <hipsolver/hipsolver.h>

// Neko includes
#include <neko/device/device_config.h>
#include <neko/device/hip/check.h>
#include <neko/math/bcknd/device/device_mpi_reduce.h>
#include <neko/math/bcknd/device/device_mpi_op.h>

// LU factorisation of the n x n matrix A, and the solve with it for the
// right-hand side b, in the working precision: the overloads for float call
// the S routines of hipSOLVER and those for double the D routines.
inline hipsolverStatus_t mma_getrf_bufferSize(hipsolverDnHandle_t handle,
    int n, float* A, int* lwork) {
  return hipsolverDnSgetrf_bufferSize(handle, n, n, A, n, lwork);
}

inline hipsolverStatus_t mma_getrf_bufferSize(hipsolverDnHandle_t handle,
    int n, double* A, int* lwork) {
  return hipsolverDnDgetrf_bufferSize(handle, n, n, A, n, lwork);
}

inline hipsolverStatus_t mma_getrf(hipsolverDnHandle_t handle, int n,
    float* A, float* work, int* ipiv, int* info) {
  return hipsolverDnSgetrf(handle, n, n, A, n, work, ipiv, info);
}

inline hipsolverStatus_t mma_getrf(hipsolverDnHandle_t handle, int n,
    double* A, double* work, int* ipiv, int* info) {
  return hipsolverDnDgetrf(handle, n, n, A, n, work, ipiv, info);
}

inline hipsolverStatus_t mma_getrs(hipsolverDnHandle_t handle, int n,
    float* A, int* ipiv, float* b, int* info) {
  return hipsolverDnSgetrs(handle, HIPSOLVER_OP_N, n, 1, A, n, ipiv, b, n,
                           info);
}

inline hipsolverStatus_t mma_getrs(hipsolverDnHandle_t handle, int n,
    double* A, int* ipiv, double* b, int* info) {
  return hipsolverDnDgetrs(handle, HIPSOLVER_OP_N, n, 1, A, n, ipiv, b, n,
                           info);
}

// Local includes
#include "mma_kernel.h"

/*
 * A rank without design variables calls the wrappers below with n = 0, and a
 * grid of zero blocks is an invalid launch. The wrappers over n entries
 * therefore launch nothing for n < 1: the elementwise ones and the reductions
 * into an output array return at once, and the reductions to a scalar return
 * 0, the value their reduction starts from. The callers zero the output
 * arrays of those reductions first, so that such a rank adds zero to their
 * sums over the ranks.
 */
extern "C" {

int mma_red_s = 0;
real * mma_bufred = NULL;
real * mma_bufred_d = NULL;

void mma_unconstrained_kkt_hip(void* rex, void* x, void* xmin, void* xmax, 
                               void* df0dx, real* eps, int* n) {
    if (*n < 1) return;

    const int N = *n;
    const dim3 nthrds(1024, 1, 1);
    const dim3 nblcks((N + 1024 - 1) / 1024, 1, 1);
    const hipStream_t stream = (hipStream_t)glb_cmd_queue;

    hipLaunchKernelGGL(
        mma_unconstrained_kkt_kernel<real>, nblcks, nthrds, 0, stream,
        (real*)rex, (const real*)x, (const real*)xmin, (const real*)xmax, 
        (const real*)df0dx, *eps, N);

    HIP_CHECK(hipGetLastError());
}

void mma_update_hessian_z_hip(void* Hess, void* a, int m) {
    const int M = m;
    const int total = M * M;

    const dim3 nthrds(1024, 1, 1);
    const dim3 nblcks((total + 1024 - 1) / 1024, 1, 1);
    const hipStream_t stream = (hipStream_t)glb_cmd_queue;  // same as CUDA stream

    hipLaunchKernelGGL(
        mma_update_hessian_z_kernel<real>, nblcks, nthrds, 0, stream,
             (real*)Hess, (real*)a, M);
    HIP_CHECK(hipGetLastError());
}

// The hipSOLVER handle and the device buffers of hipSOLVER_wrapper. They are
// kept between solves, since creating a handle, which on AMD also creates a
// rocBLAS handle, costs far more than solving the small systems of the MMA
// subsolvers. The handle is created by the first solve, a buffer is only
// reallocated when a solve needs a larger one, and hipSOLVER_wrapper_free,
// called when an MMA is freed, releases them all. The next solve then
// creates them again.
static hipsolverDnHandle_t mma_solver_handle = NULL;
static real *mma_solver_work = NULL;
static int mma_solver_lwork = 0;
static int *mma_solver_ipiv = NULL;
static int mma_solver_n = 0;
static int *mma_solver_info = NULL;

void hipSOLVER_wrapper(void* A, void* b, int n, int* jj) {
    hipsolverStatus_t status;
    const hipStream_t stream = (hipStream_t)glb_cmd_queue;
    if (mma_solver_handle == NULL &&
        hipsolverDnCreate(&mma_solver_handle) != HIPSOLVER_STATUS_SUCCESS) {
        mma_solver_handle = NULL;
        *jj = -1;
        return;
    }

    // Solve on Neko's stream, ordered after the kernels assembling A and b.
    // It is set on every solve, as the device layer may have replaced it
    // since the handle was created. The stream is non-blocking, so the info
    // values are also copied on it. A failure is returned through jj, which
    // the caller reports.
    status = hipsolverDnSetStream(mma_solver_handle, stream);
    if (status != HIPSOLVER_STATUS_SUCCESS) {
        *jj = -1;
        return;
    }

    int lwork;
    int host_info = 0;  // Host variable to store the info

    // Workspace query
    status = mma_getrf_bufferSize(mma_solver_handle, n, (real*)A, &lwork);
    if (status != HIPSOLVER_STATUS_SUCCESS) {
        *jj = -1;
        return;
    }
    if (lwork > mma_solver_lwork) {
        if (mma_solver_work != NULL) HIP_CHECK(hipFree(mma_solver_work));
        HIP_CHECK(hipMalloc(&mma_solver_work, lwork * sizeof(real)));
        mma_solver_lwork = lwork;
    }
    if (n > mma_solver_n) {
        if (mma_solver_ipiv != NULL) HIP_CHECK(hipFree(mma_solver_ipiv));
        HIP_CHECK(hipMalloc(&mma_solver_ipiv, n * sizeof(int)));
        mma_solver_n = n;
    }
    if (mma_solver_info == NULL) {
        HIP_CHECK(hipMalloc(&mma_solver_info, sizeof(int)));
    }

    // LU factorization and solve
    status = mma_getrf(mma_solver_handle, n, (real*)A, mma_solver_work,
                       mma_solver_ipiv, mma_solver_info);

    // Copy info from device to host to check if factorization succeeded.
    // A failed call may leave info unwritten, so it is reported as -1.
    HIP_CHECK(hipMemcpyAsync(&host_info, mma_solver_info, sizeof(int),
                             hipMemcpyDeviceToHost, stream));
    HIP_CHECK(hipStreamSynchronize(stream));
    if (status != HIPSOLVER_STATUS_SUCCESS) {
        host_info = -1;
    }

    if (host_info == 0) {
        // Only solve if factorization was successful
        status = mma_getrs(mma_solver_handle, n, (real*)A, mma_solver_ipiv,
                           (real*)b, mma_solver_info);
        // Copy the final info value
        HIP_CHECK(hipMemcpyAsync(&host_info, mma_solver_info, sizeof(int),
                                 hipMemcpyDeviceToHost, stream));
        HIP_CHECK(hipStreamSynchronize(stream));
        if (status != HIPSOLVER_STATUS_SUCCESS) {
            host_info = -1;
        }
    }

    // Return the actual info value through jj
    *jj = host_info;
}

// Release the handle and the buffers that hipSOLVER_wrapper keeps between
// solves.
void hipSOLVER_wrapper_free() {
    if (mma_solver_work != NULL) HIP_CHECK(hipFree(mma_solver_work));
    if (mma_solver_ipiv != NULL) HIP_CHECK(hipFree(mma_solver_ipiv));
    if (mma_solver_info != NULL) HIP_CHECK(hipFree(mma_solver_info));
    if (mma_solver_handle != NULL) hipsolverDnDestroy(mma_solver_handle);
    mma_solver_handle = NULL;
    mma_solver_work = NULL;
    mma_solver_lwork = 0;
    mma_solver_ipiv = NULL;
    mma_solver_n = 0;
    mma_solver_info = NULL;
}

void mma_prepare_aa_matrix_hip(void* AA, void* s, void* lambda,
                                         void* d, void* mu, void* y,
                                         void* a, real zeta, real z, int m) {
    const int M = m;
    const int matrix_size = M + 1;
    const dim3 nthrds(256, 1, 1);
    const dim3 nblcks((M + 256 - 1) / 256, 1, 1);
    const hipStream_t stream = (hipStream_t)glb_cmd_queue;

    // Launch kernel to prepare AA matrix entirely on device
    hipLaunchKernelGGL(mma_prepare_aa_matrix_kernel<real>,
                      nblcks, nthrds, 0, stream,
                      (real*)AA, (real*)s, (real*)lambda, (real*)d,
                      (real*)mu, (real*)y, (real*)a, zeta, z, M);

    HIP_CHECK(hipGetLastError());
}

void mma_prepare_hessian_hip(void* Hess, void* y,
                                       void* mu, void* lambda, int m) {
    const int M = m;
    const dim3 nthrds(1024, 1, 1);
    const dim3 nblcks((M + 1024 - 1) / 1024, 1, 1);
    const hipStream_t stream = (hipStream_t)glb_cmd_queue;

    // Update diagonal elements
    hipLaunchKernelGGL(mma_update_hessian_diagonal_kernel<real>,
                      nblcks, nthrds, 0, stream,
                      (real*)Hess, (real*)y, (real*)mu, (real*)lambda, M);
    HIP_CHECK(hipGetLastError());

    // Synchronize to ensure diagonal updates are complete
    HIP_CHECK(hipStreamSynchronize(stream));

    // Choose kernel based on problem size
    if (M <= 1024) {
        // Single-block version (fast for small m)
        const dim3 stab_nblcks(1, 1, 1);
        hipLaunchKernelGGL(mma_stabilize_hessian_single_kernel<real>,
                          stab_nblcks, nthrds, 0, stream,
                          (real*)Hess, M);
        HIP_CHECK(hipGetLastError());
    } else {
        // Multi-block version (for large m)
        // Compute trace on host (simple and reliable)
        real* h_Hess = (real*)malloc(M * sizeof(real));

        // Extract diagonal elements
        for (int i = 0; i < M; i++) {
            HIP_CHECK(hipMemcpyAsync(&h_Hess[i],
                                   (real*)Hess + i * M + i,
                                   sizeof(real),
                                   hipMemcpyDeviceToHost, stream));
        }
        HIP_CHECK(hipStreamSynchronize(stream));

        // Compute trace and LM factor
        real trace = 0.0;
        for (int i = 0; i < M; i++) {
            trace += h_Hess[i];
        }
        real lm_factor = fmax(-1.0e-4 * trace / M, 1.0e-7);

        // Apply stabilization in parallel
        hipLaunchKernelGGL(mma_stabilize_hessian_multi_kernel<real>,
                          nblcks, nthrds, 0, stream,
                          (real*)Hess, lm_factor, M);
        HIP_CHECK(hipGetLastError());

        free(h_Hess);
    }
}

// Custom linear solver using kernel
extern "C" void hip_custom_solver(void* A, void* b, int n, int* info) {
    const hipStream_t stream = (hipStream_t) glb_cmd_queue;

    if (n <= 0) {
        *info = -1; // Use CPU fallback
        return;
    }
    const dim3 nthrds(1024, 1, 1);
    const dim3 nblcks(1, 1, 1);

    hipLaunchKernelGGL(mma_small_lu_kernel<real>, nblcks, nthrds, 0, stream,
        (real*)A, (real*)b, n);

    hipError_t err = hipGetLastError();
    if (err == hipSuccess) {
        *info = 0; // GPU solver succeeded
    } else {
        *info = -1; // GPU failed
    }
}

void delta_1dbeam_hip(void* Delta, real* L_total, real* Le,
                       int* offset, int* n) {
    if (*n < 1) return;

    const dim3 nthrds(1024, 1, 1);
    const dim3 nblcks(((*n) + 1024 - 1) / 1024, 1, 1);
    hipLaunchKernelGGL(delta_1dbeam_kernel<real>,
                      nblcks, nthrds, 0, (hipStream_t)glb_cmd_queue,
                      (real*)Delta, *L_total, *Le, *offset, *n);
    HIP_CHECK(hipGetLastError());
}

void hip_Hess(void* Hess, void* hijx, void* Ljjxinv, int *n, int *m) {
    const dim3 nthrds(1024, 1, 1);
    const dim3 nblcks(((*n) + 1024 - 1) / 1024, 1, 1);
    const int nb = ((*n) + 1024 - 1) / 1024;
    const hipStream_t stream = (hipStream_t) glb_cmd_queue;
    if (*n < 1) return;
    HIP_CHECK(hipStreamSynchronize(stream));

    if (nb > mma_red_s) {
        mma_red_s = nb;
        if (mma_bufred != NULL) {
            HIP_CHECK(hipHostFree(mma_bufred));
            HIP_CHECK(hipFree(mma_bufred_d));
        }
        HIP_CHECK(hipHostMalloc(&mma_bufred, nb * sizeof(real)));
        HIP_CHECK(hipMalloc(&mma_bufred_d, nb * sizeof(real)));
    }

    for (int i = 0; i < (*m); i++) {
        for (int j = 0; j < (*m); j++) {
            hipLaunchKernelGGL(mmasumHess_kernel<real>, nblcks, nthrds, 0, stream,
                (real*)hijx, (real*)Ljjxinv, mma_bufred_d, (*n), (*m), i, j);
            HIP_CHECK(hipGetLastError());

            hipLaunchKernelGGL(mmareduce_kernel<real>, dim3(1), dim3(1024), 0, stream,
                mma_bufred_d, nb);
            HIP_CHECK(hipGetLastError());

            hipLaunchKernelGGL(mma_copy_kernel, dim3(1), dim3(1), 0, stream,
                (real*)Hess, mma_bufred_d, 1, i + j * (*m));
            HIP_CHECK(hipGetLastError());

            HIP_CHECK(hipStreamSynchronize(stream));
        }
    }
}

void mma_Ljjxinv_hip(void* Ljjxinv, void* pjlambda, void* qjlambda, void* x,
    void* low, void* upp, void* alpha, void* beta, int* n) {
    if (*n < 1) return;

    const dim3 nthrds(1024, 1, 1);
    const dim3 nblcks(((*n) + 1024 - 1) / 1024, 1, 1);
    hipLaunchKernelGGL(mma_Ljjxinv_kernel<real>, nblcks, nthrds, 0,
        (hipStream_t)glb_cmd_queue, (real*)Ljjxinv, (real*)pjlambda, (real*)qjlambda,
        (real*)x, (real*)low, (real*)upp, (real*)alpha, (real*)beta, *n);
    HIP_CHECK(hipGetLastError());
}

void mma_dipsolvesub1_hip(void* x, void* pjlambda, void* qjlambda, void* low,
    void* upp, void* alpha, void* beta, int* n) {
    if (*n < 1) return;

    const dim3 nthrds(1024, 1, 1);
    const dim3 nblcks(((*n) + 1024 - 1) / 1024, 1, 1);
    hipLaunchKernelGGL(mma_dipsolvesub1_kernel<real>, nblcks, nthrds, 0,
        (hipStream_t)glb_cmd_queue, (real*)x, (real*)pjlambda, (real*)qjlambda,
        (real*)low, (real*)upp, (real*)alpha, (real*)beta, *n);
    HIP_CHECK(hipGetLastError());
}

void mattrans_v_mul_hip(void* output, void* pij, void* lambda, int* m, int* n) {
    if (*n < 1) return;

    const dim3 nthrds(1024, 1, 1);
    const dim3 nblcks(((*n) + 1024 - 1) / 1024, 1, 1);
    hipLaunchKernelGGL(mattrans_v_mul_kernel<real>, nblcks, nthrds, 0,
        (hipStream_t)glb_cmd_queue, (real*)output, (real*)pij, (real*)lambda, *m, *n);
    HIP_CHECK(hipGetLastError());
}

void mma_gensub4_hip(const void* x, const void* low, const void* upp,
                     const void* pij, const void* qij,
                     const int* n, const int* m, void* bi) {

  const int N = *n;
  const int M = *m;

  const dim3 nthrds(1024, 1, 1);
  const dim3 nblcks((N + 1023) / 1024, 1, 1);
  const int nb = (N + 1023) / 1024;
  const hipStream_t stream = (hipStream_t)glb_cmd_queue;

  if (N < 1) return;

  if (nb > mma_red_s) {
    mma_red_s = nb;

    if (mma_bufred != nullptr) {
      HIP_CHECK(hipHostFree(mma_bufred));
      HIP_CHECK(hipFree(mma_bufred_d));
    }

    HIP_CHECK(hipHostMalloc(&mma_bufred, nb * sizeof(real)));
    HIP_CHECK(hipMalloc(&mma_bufred_d, nb * sizeof(real)));
  }

  real* temp;
  real* bi_d = static_cast<real*>(bi);
  HIP_CHECK(hipMalloc(&temp, M * N * sizeof(real)));

  hipLaunchKernelGGL(mma_sub4_kernel<real>, nblcks, nthrds, 0, stream,
                     static_cast<const real*>(x),
                     static_cast<const real*>(low),
                     static_cast<const real*>(upp),
                     static_cast<const real*>(pij),
                     static_cast<const real*>(qij),
                     temp, N, M);
  HIP_CHECK(hipGetLastError());

  for (int i = 0; i < M; ++i) {
    hipLaunchKernelGGL(mmasum_kernel<real>, nblcks, nthrds, 0, stream,
                       temp, mma_bufred_d, N, M, i);
    HIP_CHECK(hipGetLastError());

    hipLaunchKernelGGL(mmareduce_kernel<real>, dim3(1), dim3(1024), 0, stream,
                       mma_bufred_d, nb);
    HIP_CHECK(hipGetLastError());

    HIP_CHECK(hipMemcpyAsync(
        bi_d + i, mma_bufred_d, sizeof(real),
        hipMemcpyDeviceToDevice, stream));

    HIP_CHECK(hipStreamSynchronize(stream));
  }

  HIP_CHECK(hipFree(temp));
}


void mma_gensub3_hip(void* x, void* df0dx, void* dfdx, void* low,
                     void* upp, void* xmin, void* xmax, void* alpha,
                     void* beta, void* p0j, void* q0j, void* pij,
                     void* qij, int* n, int* m) {
    if (*n < 1) return;

    const dim3 nthrds(1024, 1, 1);
    const dim3 nblcks(((*n) + 1024 - 1) / 1024, 1, 1);

    hipLaunchKernelGGL(mma_sub3_kernel<real>, nblcks, nthrds, 0,
        (hipStream_t)glb_cmd_queue,
        (real*)x, (real*)df0dx, (real*)dfdx, (real*)low,
        (real*)upp, (real*)xmin, (real*)xmax, (real*)alpha,
        (real*)beta, (real*)p0j, (real*)q0j, (real*)pij,
        (real*)qij, *n, *m);

    HIP_CHECK(hipGetLastError());
}

void mma_gensub3_dip_hip(void* x, void* df0dx, void* dfdx, void* low,
                         void* upp, void* xmin, void* xmax, void* alpha,
                         void* beta, void* p0j, void* q0j, void* pij,
                         void* qij, int* n, int* m) {
    if (*n < 1) return;

    const dim3 nthrds(1024, 1, 1);
    const dim3 nblcks(((*n) + 1024 - 1) / 1024, 1, 1);

    hipLaunchKernelGGL(mma_sub3_dip_kernel<real>, nblcks, nthrds, 0,
        (hipStream_t)glb_cmd_queue,
        (real*)x, (real*)df0dx, (real*)dfdx, (real*)low,
        (real*)upp, (real*)xmin, (real*)xmax, (real*)alpha,
        (real*)beta, (real*)p0j, (real*)q0j, (real*)pij,
        (real*)qij, *n, *m);

    HIP_CHECK(hipGetLastError());
}

void mma_gensub2_hip(void* low, void* upp, void* x, void* xold1,
                     void* xold2, void* xdiff, real* asydecr,
                     real* asyincr, int* n) {
    if (*n < 1) return;

    const dim3 nthrds(1024, 1, 1);
    const dim3 nblcks(((*n) + 1024 - 1) / 1024, 1, 1);

    hipLaunchKernelGGL(mma_sub2_kernel<real>, nblcks, nthrds, 0,
        (hipStream_t)glb_cmd_queue,
        (real*)low, (real*)upp, (real*)x, (real*)xold1,
        (real*)xold2, (real*)xdiff, *asydecr, *asyincr, *n);

    HIP_CHECK(hipGetLastError());
}

void mma_gensub1_hip(void* low, void* upp, void* x, void* xmin, void* xmax,
                     real* asyinit, int* n) {
    if (*n < 1) return;

    const dim3 nthrds(1024, 1, 1);
    const dim3 nblcks(((*n) + 1024 - 1) / 1024, 1, 1);

    hipLaunchKernelGGL(mma_sub1_kernel<real>, nblcks, nthrds, 0,
        (hipStream_t)glb_cmd_queue,
        (real*)low, (real*)upp, (real*)x, (real*)xmin, (real*)xmax,
        *asyinit, *n);

    HIP_CHECK(hipGetLastError());
}

void hip_mma_max(void* xsi, void* x, void* alpha, int* n) {
    if (*n < 1) return;

    const dim3 nthrds(1024, 1, 1);
    const dim3 nblcks(((*n) + 1024 - 1) / 1024, 1, 1);

    hipLaunchKernelGGL(mma_max2_kernel<real>, nblcks, nthrds, 0,
        (hipStream_t)glb_cmd_queue,
        (real*)xsi, (real*)x, (real*)alpha, *n);

    HIP_CHECK(hipGetLastError());
}

void hip_relambda(void* relambda, void* x, void* xupp, void* xlow,
                  void* pij, void* qij, int* n, int* m) {
    const dim3 nthrds(1024, 1, 1);
    const dim3 nblcks(((*n) + 1024 - 1) / 1024, 1, 1);
    const int nb = nblcks.x;
    const hipStream_t stream = (hipStream_t)glb_cmd_queue;

    if (*n < 1) return;

    if (nb > mma_red_s) {
        mma_red_s = nb;
        if (mma_bufred != NULL) {
            HIP_CHECK(hipHostFree(mma_bufred));
            HIP_CHECK(hipFree(mma_bufred_d));
        }
        HIP_CHECK(hipHostMalloc(&mma_bufred, nb * sizeof(real)));
        HIP_CHECK(hipMalloc(&mma_bufred_d, nb * sizeof(real)));
    }

    real* temp;
    HIP_CHECK(hipMalloc(&temp, (*n) * (*m) * sizeof(real)));

    hipLaunchKernelGGL(relambda_kernel<real>, nblcks, nthrds, 0, stream,
        temp, (real*)x, (real*)xupp, (real*)xlow,
        (real*)pij, (real*)qij, *n, *m);
    HIP_CHECK(hipGetLastError());

    for (int i = 0; i < (*m); i++) {
        hipLaunchKernelGGL(mmasum_kernel<real>, nblcks, nthrds, 0, stream,
            temp, mma_bufred_d, (*n), (*m), i);
        HIP_CHECK(hipGetLastError());

        hipLaunchKernelGGL(mmareduce_kernel<real>, dim3(1), dim3(1024), 0,
            stream, mma_bufred_d, nb);
        HIP_CHECK(hipGetLastError());

        hipLaunchKernelGGL(mma_copy_kernel, dim3(1), dim3(1), 0, stream,
            (real*)relambda, mma_bufred_d, 1, i);
        HIP_CHECK(hipGetLastError());

        HIP_CHECK(hipStreamSynchronize(stream));
    }

    HIP_CHECK(hipFree(temp));
}

void hip_sub2cons2(void* a, void* b, void* c, void* d, real* e, int* n) {
    if (*n < 1) return;

    const dim3 nthrds(1024, 1, 1);
    const dim3 nblcks(((*n) + 1024 - 1) / 1024, 1, 1);

    hipLaunchKernelGGL(sub2cons2_kernel<real>, nblcks, nthrds, 0,
        (hipStream_t)glb_cmd_queue,
        (real*)a, (real*)b, (real*)c, (real*)d, *e, *n);

    HIP_CHECK(hipGetLastError());
}

real hip_maxval(void* a, int* n) {
    if (*n < 1) return 0.0;

    const dim3 nthrds(1024, 1, 1);
    const dim3 nblcks(((*n) + 1024 - 1) / 1024, 1, 1);
    const int nb = nblcks.x;
    const hipStream_t stream = (hipStream_t)glb_cmd_queue;

    if (nb > mma_red_s) {
        mma_red_s = nb;
        if (mma_bufred != NULL) {
            HIP_CHECK(hipHostFree(mma_bufred));
            HIP_CHECK(hipFree(mma_bufred_d));
        }
        HIP_CHECK(hipHostMalloc(&mma_bufred, nb * sizeof(real)));
        HIP_CHECK(hipMalloc(&mma_bufred_d, nb * sizeof(real)));
    }

    hipLaunchKernelGGL(maxval_kernel<real>, nblcks, nthrds, 0, stream,
        (real*)a, mma_bufred_d, (*n));
    HIP_CHECK(hipGetLastError());

    hipLaunchKernelGGL(max_reduce_kernel<real>, dim3(1), dim3(1024), 0, stream,
        mma_bufred_d, nb);
    HIP_CHECK(hipGetLastError());

    HIP_CHECK(hipMemcpyAsync(mma_bufred, mma_bufred_d, sizeof(real),
                             hipMemcpyDeviceToHost, stream));
    HIP_CHECK(hipStreamSynchronize(stream));

    return mma_bufred[0];
}


void hip_delx(void* delx, void* x, void* xlow, void* xupp, void* pij,
       void* qij, void* p0j, void* q0j, void* alpha, void* beta, void* lambda,
       real* epsi, int* n, int* m) {
    if (*n < 1) return;

    const dim3 nthrds(1024, 1, 1);
    const dim3 nblcks(((*n) + 1024 - 1) / 1024, 1, 1);

    hipLaunchKernelGGL(delx_kernel<real>, nblcks, nthrds, 0,
        (hipStream_t)glb_cmd_queue,
        (real*)delx, (real*)x, (real*)xlow, (real*)xupp, (real*)pij,
        (real*)qij, (real*)p0j, (real*)q0j, (real*)alpha, (real*)beta,
        (real*)lambda, *epsi, *n, *m);
    HIP_CHECK(hipGetLastError());
}

void hip_GG(void* GG, void* x, void* xlow, void* xupp,
       void* pij, void* qij, int* n, int* m) {
    if (*n < 1) return;

    const dim3 nthrds(1024, 1, 1);
    const dim3 nblcks(((*n) + 1024 - 1) / 1024, 1, 1);

    hipLaunchKernelGGL(GG_kernel<real>, nblcks, nthrds, 0,
        (hipStream_t)glb_cmd_queue,
        (real*)GG, (real*)x, (real*)xlow, (real*)xupp, (real*)pij,
        (real*)qij, *n, *m);
    HIP_CHECK(hipGetLastError());
}

void hip_diagx(void* diagx, void* x, void* xsi, void* xlow, void* xupp,
       void* p0j, void* q0j, void* pij, void* qij, void* alpha, void* beta,
       void* eta, void* lambda, int *n, int *m) {
    if (*n < 1) return;

    const dim3 nthrds(1024, 1, 1);
    const dim3 nblcks(((*n) + 1024 - 1) / 1024, 1, 1);

    hipLaunchKernelGGL(diagx_kernel<real>, nblcks, nthrds, 0,
        (hipStream_t)glb_cmd_queue,
        (real*)diagx, (real*)x, (real*)xsi, (real*)xlow, (real*)xupp,
        (real*)p0j, (real*)q0j, (real*)pij, (real*)qij, (real*)alpha,
        (real*)beta, (real*)eta, (real*)lambda, *n, *m);
    HIP_CHECK(hipGetLastError());
}

void hip_bb(void* bb, void* GG, void* delx, void* diagx, int *n, int *m) {
    const dim3 nthrds(1024, 1, 1);
    const dim3 nblcks(((*n)+1024 - 1)/ 1024, 1, 1);
    const int nb = ((*n) + 1024 - 1)/ 1024;
    const hipStream_t stream = (hipStream_t)glb_cmd_queue;

    if (*n < 1) return;

    HIP_CHECK(hipStreamSynchronize(stream));

    if (nb > mma_red_s) {
        mma_red_s = nb;
        if (mma_bufred != NULL) {
            HIP_CHECK(hipHostFree(mma_bufred));
            HIP_CHECK(hipFree(mma_bufred_d));
        }
        HIP_CHECK(hipHostMalloc(&mma_bufred, nb * sizeof(real)));
        HIP_CHECK(hipMalloc(&mma_bufred_d, nb * sizeof(real)));
    }

    for (int i = 0; i < (*m); i++) {
        hipLaunchKernelGGL(mmasumbb_kernel<real>, nblcks, nthrds, 0, stream,
            (real*)GG, (real*)delx, (real*)diagx, mma_bufred_d, *n, *m, i);
        HIP_CHECK(hipGetLastError());

        hipLaunchKernelGGL(mmareduce_kernel<real>, 1, 1024, 0, stream,
            mma_bufred_d, nb);
        HIP_CHECK(hipGetLastError());

        hipLaunchKernelGGL(mma_copy_kernel, 1, 1, 0, stream, (real*)bb,
            mma_bufred_d, 1, i);
        HIP_CHECK(hipGetLastError());

        HIP_CHECK(hipStreamSynchronize(stream));
    }
}

void hip_AA(void* AA, void* GG, void* diagx, int *n, int *m) {
    const dim3 nthrds(1024, 1, 1);
    const dim3 nblcks(((*n)+1024 - 1)/ 1024, 1, 1);
    const int nb = ((*n) + 1024 - 1)/ 1024;
    const hipStream_t stream = (hipStream_t)glb_cmd_queue;

    if (*n < 1) return;

    HIP_CHECK(hipStreamSynchronize(stream));

    if (nb > mma_red_s) {
        mma_red_s = nb;
        if (mma_bufred != NULL) {
            HIP_CHECK(hipHostFree(mma_bufred));
            HIP_CHECK(hipFree(mma_bufred_d));
        }
        HIP_CHECK(hipHostMalloc(&mma_bufred, nb * sizeof(real)));
        HIP_CHECK(hipMalloc(&mma_bufred_d, nb * sizeof(real)));
    }

    for (int i = 0; i < (*m); i++) {
        for (int j = 0; j < (*m); j++) {
            hipLaunchKernelGGL(mmasumAA_kernel<real>, nblcks, nthrds, 0, stream,
                (real*)GG, (real*)diagx, mma_bufred_d, *n, *m, i, j);
            HIP_CHECK(hipGetLastError());

            hipLaunchKernelGGL(mmareduce_kernel<real>, 1, 1024, 0, stream,
                mma_bufred_d, nb);
            HIP_CHECK(hipGetLastError());

            hipLaunchKernelGGL(mma_copy_kernel, 1, 1, 0, stream,
                (real*)AA, mma_bufred_d, 1, i + j * (*m + 1));
            HIP_CHECK(hipGetLastError());

            HIP_CHECK(hipStreamSynchronize(stream));
        }
    }
}

void hip_dx(void* dx, void* delx, void* diagx, void* GG, void* dlambda,
       int* n, int* m) {
    if (*n < 1) return;

    const dim3 nthrds(1024, 1, 1);
    const dim3 nblcks(((*n) + 1024 - 1) / 1024, 1, 1);

    hipLaunchKernelGGL(dx_kernel<real>, nblcks, nthrds, 0,
        (hipStream_t)glb_cmd_queue,
        (real*)dx, (real*)delx, (real*)diagx, (real*)GG, (real*)dlambda, *n, *m);
    HIP_CHECK(hipGetLastError());
}

void hip_dxsi(void* dxsi, void* xsi, void* dx, void* x,
    void* alpha, real* epsi, int* n) {
    if (*n < 1) return;

    const dim3 nthrds(1024, 1, 1);
    const dim3 nblcks(((*n) + 1024 - 1) / 1024, 1, 1);

    hipLaunchKernelGGL(dxsi_kernel<real>, nblcks, nthrds, 0,
        (hipStream_t)glb_cmd_queue,
        (real*)dxsi, (real*)xsi, (real*)dx, (real*)x, (real*)alpha, *epsi, *n);
    HIP_CHECK(hipGetLastError());
}

void hip_deta(void* deta, void* eta, void* dx, void* x,
       void* beta, real* epsi, int* n) {
    if (*n < 1) return;

    const dim3 nthrds(1024, 1, 1);
    const dim3 nblcks(((*n) + 1024 - 1) / 1024, 1, 1);

    hipLaunchKernelGGL(deta_kernel<real>, nblcks, nthrds, 0,
        (hipStream_t)glb_cmd_queue,
        (real*)deta, (real*)eta, (real*)dx, (real*)x, (real*)beta, *epsi, *n);
    HIP_CHECK(hipGetLastError());
}

void hip_rex(void* rex, void* x, void* xlow, void* xupp, void* pij,
       void* p0j, void* qij, void* q0j, void* lambda, void* xsi, void* eta,
       int* n, int* m) {
    if (*n < 1) return;

    const dim3 nthrds(1024, 1, 1);
    const dim3 nblcks(((*n) + 1024 - 1) / 1024, 1, 1);

    hipLaunchKernelGGL(RexCalculation_kernel<real>, nblcks, nthrds, 0,
        (hipStream_t)glb_cmd_queue,
        (real*)rex, (real*)x, (real*)xlow, (real*)xupp, (real*)pij, (real*)p0j,
        (real*)qij, (real*)q0j, (real*)lambda, (real*)xsi, (real*)eta, *n, *m);
    HIP_CHECK(hipGetLastError());
}

void hip_rey(void* rey, void* c, void* d, void* y, void* lambda, void* mu, int* n) {
    if (*n < 1) return;

    const dim3 nthrds(1024, 1, 1);
    const dim3 nblcks(((*n) + 1024 - 1) / 1024, 1, 1);

    hipLaunchKernelGGL(rey_calculation_kernel<real>, nblcks, nthrds, 0,
        (hipStream_t)glb_cmd_queue,
        (real*)rey, (real*)c, (real*)d, (real*)y, (real*)lambda, (real*)mu, *n);
    HIP_CHECK(hipGetLastError());
}


 // a_d = b_d * c_d - d
void hip_sub2cons(void *a, void *b, void *c, real *d, int *n) {
  if (*n < 1) return;

  const dim3 nthrds(1024, 1, 1);
  const dim3 nblcks(((*n) + 1024 - 1) / 1024, 1, 1);
  hipLaunchKernelGGL(sub2cons_kernel<real>, nblcks, nthrds, 0,
       (hipStream_t)glb_cmd_queue,
       (real *)a, (real *)b, (real *)c, *d, *n);
  HIP_CHECK(hipGetLastError());
}


// sum(a^2)
real hip_norm(void* a, int* n) {
  if (*n < 1) return 0.0;

  const dim3 nthrds(1024, 1, 1);
  const dim3 nblcks(((*n) + 1024 - 1) / 1024, 1, 1);
  const int nb = ((*n) + 1024 - 1) / 1024;
  const hipStream_t stream = (hipStream_t)glb_cmd_queue;

  if (nb > mma_red_s) {
    mma_red_s = nb;
    if (mma_bufred != NULL) {
      HIP_CHECK(hipHostFree(mma_bufred));
      HIP_CHECK(hipFree(mma_bufred_d));
    }
    HIP_CHECK(hipHostMalloc(&mma_bufred, nb * sizeof(real)));
    HIP_CHECK(hipMalloc(&mma_bufred_d, nb * sizeof(real)));
  }

  hipLaunchKernelGGL(norm_kernel<real>, nblcks, nthrds, 0, stream,
       (real*)a, mma_bufred_d, (*n));
  HIP_CHECK(hipGetLastError());

  hipLaunchKernelGGL(mmareduce_kernel<real>, dim3(1), dim3(1024), 0, stream,
       mma_bufred_d, nb);
  HIP_CHECK(hipGetLastError());

  HIP_CHECK(hipMemcpyAsync(mma_bufred, mma_bufred_d, sizeof(real),
       hipMemcpyDeviceToHost, stream));

  HIP_CHECK(hipStreamSynchronize(stream));

  return mma_bufred[0];
}


void hip_dely(void* dely, void* c, void* d, void* y, void* lambda,
       real* epsi, int* n) {
  if (*n < 1) return;

  const dim3 nthrds(1024, 1, 1);
  const dim3 nblcks(((*n) + 1024 - 1) / 1024, 1, 1);
  hipLaunchKernelGGL(dely_kernel<real>, nblcks, nthrds, 0,
       (hipStream_t)glb_cmd_queue,
       (real*)dely, (real*)c, (real*)d, (real*)y, (real*)lambda, *epsi, *n);
  HIP_CHECK(hipGetLastError());
}


real hip_maxval2(void* a, void* b, real* cons, int* n) {
  if (*n < 1) return 0.0;

  const dim3 nthrds(1024, 1, 1);
  const dim3 nblcks(((*n) + 1024 - 1) / 1024, 1, 1);
  const int nb = ((*n) + 1024 - 1) / 1024;
  const hipStream_t stream = (hipStream_t)glb_cmd_queue;

  if (nb > mma_red_s) {
    mma_red_s = nb;
    if (mma_bufred != NULL) {
      HIP_CHECK(hipHostFree(mma_bufred));
      HIP_CHECK(hipFree(mma_bufred_d));
    }
    HIP_CHECK(hipHostMalloc(&mma_bufred, nb * sizeof(real)));
    HIP_CHECK(hipMalloc(&mma_bufred_d, nb * sizeof(real)));
  }

  hipLaunchKernelGGL(maxval2_kernel<real>, nblcks, nthrds, 0, stream,
       (real*)a, (real*)b, mma_bufred_d, *cons, *n);
  HIP_CHECK(hipGetLastError());

  hipLaunchKernelGGL(max_reduce_kernel<real>, dim3(1), dim3(1024), 0, stream,
       mma_bufred_d, nb);
  HIP_CHECK(hipGetLastError());

  HIP_CHECK(hipMemcpyAsync(mma_bufred, mma_bufred_d, sizeof(real),
       hipMemcpyDeviceToHost, stream));

  HIP_CHECK(hipStreamSynchronize(stream));

  return mma_bufred[0];
}


real hip_maxval3(void* a, void* b, void* c, real* cons, int* n) {
  if (*n < 1) return 0.0;

  const dim3 nthrds(1024, 1, 1);
  const dim3 nblcks(((*n) + 1024 - 1) / 1024, 1, 1);
  const int nb = ((*n) + 1024 - 1) / 1024;
  const hipStream_t stream = (hipStream_t)glb_cmd_queue;

  if (nb > mma_red_s) {
    mma_red_s = nb;
    if (mma_bufred != NULL) {
      HIP_CHECK(hipHostFree(mma_bufred));
      HIP_CHECK(hipFree(mma_bufred_d));
    }
    HIP_CHECK(hipHostMalloc(&mma_bufred, nb * sizeof(real)));
    HIP_CHECK(hipMalloc(&mma_bufred_d, nb * sizeof(real)));
  }

  hipLaunchKernelGGL(maxval3_kernel<real>, nblcks, nthrds, 0, stream,
       (real*)a, (real*)b, (real*)c, mma_bufred_d, *cons, *n);
  HIP_CHECK(hipGetLastError());
  hipLaunchKernelGGL(max_reduce_kernel<real>, dim3(1), dim3(1024), 0, stream,
       mma_bufred_d, nb);
  HIP_CHECK(hipGetLastError());

  HIP_CHECK(hipMemcpyAsync(mma_bufred, mma_bufred_d, sizeof(real),
       hipMemcpyDeviceToHost, stream));

  HIP_CHECK(hipStreamSynchronize(stream));

  return mma_bufred[0];
}


void hip_kkt_rex(void* rex, void* df0dx, void* dfdx, void* xsi,
       void* eta, void* lambda, int* n, int* m) {
  if (*n < 1) return;

  const dim3 nthrds(1024, 1, 1);
  const dim3 nblcks(((*n) + 1024 - 1) / 1024, 1, 1);
  hipLaunchKernelGGL(kkt_rex_kernel<real>, nblcks, nthrds, 0,
       (hipStream_t)glb_cmd_queue,
       (real*)rex, (real*)df0dx, (real*)dfdx, (real*)xsi,
       (real*)eta, (real*)lambda, *n, *m);
  HIP_CHECK(hipGetLastError());
}

void mma_dip_kkt_hip(void* res, void* x, void* df0dx, void* dfdx,
       void* xmin, void* xmax, void* lambda, int* n, int* m) {
  if (*n < 1) return;

  const dim3 nthrds(1024, 1, 1);
  const dim3 nblcks(((*n) + 1024 - 1) / 1024, 1, 1);
  hipLaunchKernelGGL(mma_dip_kkt_kernel<real>, nblcks, nthrds, 0,
       (hipStream_t)glb_cmd_queue,
       (real*)res, (real*)x, (real*)df0dx, (real*)dfdx, (real*)xmin,
       (real*)xmax, (real*)lambda, *n, *m);
  HIP_CHECK(hipGetLastError());
}


// a_d = max(b, c * d_d)
void hip_maxcons(void* a, real* b, real* c, void* d, int* n) {
  if (*n < 1) return;

  const dim3 nthrds(1024, 1, 1);
  const dim3 nblcks(((*n) + 1024 - 1) / 1024, 1, 1);
  hipLaunchKernelGGL(maxcons_kernel<real>, nblcks, nthrds, 0,
       (hipStream_t)glb_cmd_queue,
       (real*)a, *b, *c, (real*)d, *n);
  HIP_CHECK(hipGetLastError());
}


real hip_lcsc2(void *a, void*b, int *n) {
  if (*n < 1) return 0.0;

  const dim3 nthrds(1024, 1, 1);
  const dim3 nblcks(((*n) + 1024 - 1) / 1024, 1, 1);
  const int nb = ((*n) + 1024 - 1) / 1024;
  const hipStream_t stream = (hipStream_t)glb_cmd_queue;

  if (nb > mma_red_s) {
    mma_red_s = nb;
    if (mma_bufred != NULL) {
      HIP_CHECK(hipHostFree(mma_bufred));
      HIP_CHECK(hipFree(mma_bufred_d));
    }
    HIP_CHECK(hipHostMalloc(&mma_bufred, nb * sizeof(real)));
    HIP_CHECK(hipMalloc(&mma_bufred_d, nb * sizeof(real)));
  }

  hipLaunchKernelGGL(glsc2_kernel<real>, nblcks, nthrds, 0, stream,
       (real*)a, (real*)b, mma_bufred_d, (*n));
  HIP_CHECK(hipGetLastError());

  hipLaunchKernelGGL(mmareduce_kernel<real>, dim3(1), dim3(1024), 0, stream,
       mma_bufred_d, nb);
  HIP_CHECK(hipGetLastError());

  HIP_CHECK(hipMemcpyAsync(mma_bufred, mma_bufred_d, sizeof(real),
       hipMemcpyDeviceToHost, stream));

  HIP_CHECK(hipStreamSynchronize(stream));

  return mma_bufred[0];
}


void hip_mpisum(void *a, int *n) {
#ifdef HAVE_DEVICE_MPI
  real* temp = (real*)a;
  const hipStream_t stream = (hipStream_t)glb_cmd_queue;
  HIP_CHECK(hipStreamSynchronize(stream));
  device_mpi_allreduce_inplace(temp, *n, sizeof(real), DEVICE_MPI_SUM);
#endif
}


void hip_add2inv2(void* a, void* b, real* c, int* n) {
    if (*n < 1) return;

    const dim3 nthrds(1024, 1, 1);
    const dim3 nblcks(((*n) + 1024 - 1) / 1024, 1, 1);
    const hipStream_t stream = (hipStream_t)glb_cmd_queue;

    hipLaunchKernelGGL(add2inv2_kernel<real>, nblcks, nthrds, 0, stream,
                       (real*)a, (real*)b, *c, *n);
    HIP_CHECK(hipGetLastError());
}

void hip_max2(void* a, real* b, void* c, real* d, int* n) {
    if (*n < 1) return;

    const dim3 nthrds(1024, 1, 1);
    const dim3 nblcks(((*n) + 1024 - 1) / 1024, 1, 1);
    const hipStream_t stream = (hipStream_t)glb_cmd_queue;

    hipLaunchKernelGGL(max2_kernel<real>, nblcks, nthrds, 0, stream,
                       (real*)a, *b, (real*)c, *d, *n);
    HIP_CHECK(hipGetLastError());
}

void hip_updatebb(void* bb, void* dellambda, void* dely, void* d,
                  void* mu, void* y, real* delz, int* m) {
    const dim3 nthrds(1024, 1, 1);
    const dim3 nblcks(((*m + 1) + 1024 - 1) / 1024, 1, 1);
    const hipStream_t stream = (hipStream_t)glb_cmd_queue;

    hipLaunchKernelGGL(updatebb_kernel<real>, nblcks, nthrds, 0, stream,
                       (real*)bb, (real*)dellambda, (real*)dely, (real*)d,
                       (real*)mu, (real*)y, *delz, *m);
    HIP_CHECK(hipGetLastError());
}

void hip_updateAA(void* AA, void* globaltmp_mm, void* s, void* lambda,
                  void* d, void* mu, void* y, void* a,
                  real* zeta, real* z, int* m) {
    const dim3 nthrds(1024, 1, 1);
    const dim3 nblcks(((*m + 1) + 1024 - 1) / 1024, 1, 1);
    const hipStream_t stream = (hipStream_t)glb_cmd_queue;

    hipLaunchKernelGGL(updateAA_kernel<real>, nblcks, nthrds, 0, stream,
                       (real*)AA, (real*)globaltmp_mm, (real*)s,
                       (real*)lambda, (real*)d, (real*)mu,
                       (real*)y, (real*)a, *zeta, *z, *m);
    HIP_CHECK(hipGetLastError());
}

void hip_dy(void* dy, void* dely, void* dlambda, void* d,
            void* mu, void* y, int* n) {
    if (*n < 1) return;

    const dim3 nthrds(1024, 1, 1);
    const dim3 nblcks(((*n) + 1024 - 1) / 1024, 1, 1);
    const hipStream_t stream = (hipStream_t)glb_cmd_queue;

    hipLaunchKernelGGL(dy_kernel<real>, nblcks, nthrds, 0, stream,
                       (real*)dy, (real*)dely, (real*)dlambda, (real*)d,
                       (real*)mu, (real*)y, *n);
    HIP_CHECK(hipGetLastError());
}
}
