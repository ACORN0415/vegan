#include <algorithm>
#include <chrono>
#include "bray_kernel.h"
#ifdef VEGAN_CUDA
#include "bray_cuda.h"
#endif
#ifdef _OPENMP
#include <omp.h>
#endif
#define R_NO_REMAP
#include <Rinternals.h>
#include <R_ext/Utils.h>

static void cpu_bray(const double *input, double *output, int rows, int features,
                     PairIndex pairs, int threads, int &actual_threads)
{
    constexpr PairIndex block_size = 4096;
    constexpr PairIndex batch_pairs = 32 * block_size;
    actual_threads = 1;
    for (PairIndex first = 0; first < pairs; first += batch_pairs) {
        R_CheckUserInterrupt();
        const PairIndex end = std::min(first + batch_pairs, pairs);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) reduction(max:actual_threads)
#endif
        for (PairIndex block = first; block < end; block += block_size) {
#ifdef _OPENMP
            actual_threads = omp_get_num_threads();
#endif
            int column = find_column(block, rows);
            int row = column + 1 + (block - column_start(column, rows));
            const PairIndex limit = std::min(block + block_size, end);
            for (PairIndex index = block; index < limit; ++index) {
                output[index] = bray_pair(input, rows, features, row, column);
                if (++row == rows)
                    row = ++column + 1;
            }
        }
    }
}

#ifdef VEGAN_CUDA
struct GpuCall {
    BrayCuda state;
    const double *input;
    double *output;
    int rows;
    int features;
    int resident_repeats;
};

static SEXP compute_gpu(void *data)
{
    auto &call = *static_cast<GpuCall *>(data);
    bray_cuda_run(call.state, call.input, call.output, call.rows, call.features,
                  call.resident_repeats, R_CheckUserInterrupt);
    if (call.state.error)
        Rf_error("CUDA Bray failed to %s: %s", call.state.stage, call.state.error);
    return R_NilValue;
}

static void cleanup_gpu(void *data)
{
    bray_cuda_cleanup(static_cast<GpuCall *>(data)->state);
}
#endif

extern "C" SEXP do_bray_accel(SEXP x, SEXP gpu, SEXP thread_option, SEXP trace)
{
    const int rows = Rf_nrows(x);
    const int features = Rf_ncols(x);
    if ((TYPEOF(x) != REALSXP && TYPEOF(x) != INTSXP) || rows < 2 || features == 0)
        return R_NilValue;

    x = PROTECT(Rf_coerceVector(x, REALSXP));
    const double *input = REAL(x);
    for (R_xlen_t i = 0; i < XLENGTH(x); ++i) {
        if (i % (1 << 20) == 0)
            R_CheckUserInterrupt();
        if (!std::isfinite(input[i]) || input[i] < 0) {
            UNPROTECT(1);
            return R_NilValue;
        }
    }

    const bool use_gpu = Rf_asLogical(gpu);
#ifndef VEGAN_CUDA
    if (use_gpu)
        Rf_error("vegan was built without CUDA support");
#endif
    const PairIndex pairs = column_start(rows - 1, rows);
    SEXP result = PROTECT(Rf_allocVector(REALSXP, pairs));
    double *output = REAL(result);
    double metrics[] = {NA_REAL, NA_REAL, NA_REAL, NA_REAL, NA_REAL, NA_REAL};

#ifdef VEGAN_CUDA
    if (use_gpu) {
        int resident_repeats = 0;
        if (TYPEOF(trace) == ENVSXP) {
            SEXP probe = Rf_findVarInFrame(trace, Rf_install("resident_repeats"));
            if (probe != R_UnboundValue)
                resident_repeats = Rf_asInteger(probe);
            if (resident_repeats == NA_INTEGER || resident_repeats < 0)
                Rf_error("resident_repeats must be a nonnegative integer");
        }
        GpuCall call = {{}, input, output, rows, features, resident_repeats};
        R_ExecWithCleanup(compute_gpu, &call, cleanup_gpu, &call);
        metrics[0] = call.state.kernel_ms;
        metrics[1] = call.state.h2d_ms;
        metrics[2] = call.state.d2h_ms;
        metrics[3] = call.state.allocated_bytes;
        if (resident_repeats)
            metrics[4] = call.state.resident_ms;
    } else
#endif
    {
        int threads = Rf_asInteger(thread_option);
        if (threads == NA_INTEGER || threads < 1)
            Rf_error("vegan.bray.threads must be a positive integer");
#ifdef _OPENMP
        threads = std::min(threads, std::min(omp_get_thread_limit(), omp_get_num_procs()));
#else
        if (threads != 1)
            Rf_error("vegan was built without OpenMP support");
#endif
        int actual_threads;
        const auto start = std::chrono::steady_clock::now();
        cpu_bray(input, output, rows, features, pairs, threads, actual_threads);
        metrics[0] = std::chrono::duration<double, std::milli>(
            std::chrono::steady_clock::now() - start).count();
        metrics[5] = actual_threads;
    }

    if (TYPEOF(trace) == ENVSXP) {
        SEXP times = PROTECT(Rf_allocVector(REALSXP, 6));
        std::copy(metrics, metrics + 6, REAL(times));
        Rf_setAttrib(result, Rf_install("bray_metrics"), times);
        UNPROTECT(1);
    }
    UNPROTECT(2);
    return result;
}
