#include <algorithm>
#include <chrono>
#include <cuda_runtime.h>
#include "bray_kernel.h"
#include "bray_cuda.h"

__global__ void bray_kernel(const double *input, double *output, int rows,
                            int features, PairIndex first, PairIndex count)
{
    const PairIndex local = PairIndex(blockIdx.x) * blockDim.x + threadIdx.x;
    if (local >= count)
        return;
    const PairIndex index = first + local;
    const int column = find_column(index, rows);
    const int row = column + 1 + (index - column_start(column, rows));
    output[local] = bray_pair(input, rows, features, row, column);
}

static bool ok(BrayCuda &state, cudaError_t status, const char *stage)
{
    if (status == cudaSuccess)
        return true;
    state.error = cudaGetErrorString(status);
    state.stage = stage;
    return false;
}

static double elapsed(std::chrono::steady_clock::time_point start)
{
    return std::chrono::duration<double, std::milli>(
        std::chrono::steady_clock::now() - start).count();
}

static bool run_tile(BrayCuda &state, int rows, int features, PairIndex first,
                     PairIndex count, double &duration)
{
    const auto start = static_cast<cudaEvent_t>(state.start_event);
    const auto end = static_cast<cudaEvent_t>(state.end_event);
    constexpr int threads = 256;
    if (!ok(state, cudaEventRecord(start), "record kernel start"))
        return false;
    bray_kernel<<<(count + threads - 1) / threads, threads>>>(
        static_cast<const double *>(state.input), static_cast<double *>(state.output),
        rows, features, first, count);
    float milliseconds = 0;
    if (!ok(state, cudaGetLastError(), "launch Bray kernel") ||
        !ok(state, cudaEventRecord(end), "record kernel end") ||
        !ok(state, cudaEventSynchronize(end), "synchronize Bray kernel") ||
        !ok(state, cudaEventElapsedTime(&milliseconds, start, end), "time Bray kernel"))
        return false;
    duration += milliseconds;
    return true;
}

void bray_cuda_run(BrayCuda &state, const double *input, double *output,
                   int rows, int features, int resident_repeats,
                   void (*check_interrupt)())
{
    const PairIndex pairs = column_start(rows - 1, rows);
    const std::size_t input_bytes = std::size_t(rows) * features * sizeof(double);
    const PairIndex tile = std::min<PairIndex>(pairs, 1 << 20);
    cudaEvent_t start = nullptr;
    cudaEvent_t end = nullptr;
    if (!ok(state, cudaMalloc(&state.input, input_bytes), "allocate device input") ||
        !ok(state, cudaMalloc(&state.output, tile * sizeof(double)), "allocate device tile") ||
        !ok(state, cudaEventCreate(&start), "create kernel start event"))
        return;
    state.start_event = start;
    if (!ok(state, cudaEventCreate(&end), "create kernel end event"))
        return;
    state.end_event = end;
    state.allocated_bytes = input_bytes + tile * sizeof(double);

    auto time = std::chrono::steady_clock::now();
    if (!ok(state, cudaMemcpy(state.input, input, input_bytes, cudaMemcpyHostToDevice),
            "copy input to device"))
        return;
    state.h2d_ms = elapsed(time);

    for (PairIndex first = 0; first < pairs; first += tile) {
        check_interrupt();
        const PairIndex count = std::min(tile, pairs - first);
        if (!run_tile(state, rows, features, first, count, state.kernel_ms))
            return;
        time = std::chrono::steady_clock::now();
        if (!ok(state, cudaMemcpy(output + first, state.output, count * sizeof(double),
                                 cudaMemcpyDeviceToHost), "copy result tile to host"))
            return;
        state.d2h_ms += elapsed(time);
    }
    for (int repeat = 0; repeat < resident_repeats; ++repeat) {
        for (PairIndex first = 0; first < pairs; first += tile) {
            check_interrupt();
            if (!run_tile(state, rows, features, first, std::min(tile, pairs - first),
                          state.resident_ms))
                return;
        }
    }
    if (resident_repeats)
        state.resident_ms /= resident_repeats;
    check_interrupt();
}

void bray_cuda_cleanup(BrayCuda &state)
{
    if (state.end_event)
        cudaEventDestroy(static_cast<cudaEvent_t>(state.end_event));
    if (state.start_event)
        cudaEventDestroy(static_cast<cudaEvent_t>(state.start_event));
    if (state.output)
        cudaFree(state.output);
    if (state.input)
        cudaFree(state.input);
}
