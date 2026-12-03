#ifndef VEGAN_BRAY_CUDA_H
#define VEGAN_BRAY_CUDA_H

#include <cstddef>

struct BrayCuda {
    void *input;
    void *output;
    void *start_event;
    void *end_event;
    const char *error;
    const char *stage;
    double kernel_ms;
    double h2d_ms;
    double d2h_ms;
    double resident_ms;
    std::size_t allocated_bytes;
};

void bray_cuda_run(BrayCuda &state, const double *input, double *output,
                   int rows, int features, int resident_repeats,
                   void (*check_interrupt)());
void bray_cuda_cleanup(BrayCuda &state);

#endif
