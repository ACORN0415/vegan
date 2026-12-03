#ifndef VEGAN_BRAY_KERNEL_H
#define VEGAN_BRAY_KERNEL_H

#include <cmath>
#include <cstdint>

#ifdef __CUDACC__
#define BRAY_HD __host__ __device__
#else
#define BRAY_HD
#endif

using PairIndex = std::int64_t;

BRAY_HD inline PairIndex column_start(PairIndex column, int rows)
{
    return column * (2 * PairIndex(rows) - column - 1) / 2;
}

BRAY_HD inline int find_column(PairIndex index, int rows)
{
    int low = 0;
    int high = rows - 1;
    while (high - low > 1) {
        const int middle = low + (high - low) / 2;
        if (column_start(middle, rows) <= index)
            low = middle;
        else
            high = middle;
    }
    return low;
}

BRAY_HD inline double bray_pair(const double *input, int rows, int features,
                                int row, int column)
{
    double distance = 0;
    double total = 0;
    for (int feature = 0; feature < features; ++feature) {
        const PairIndex offset = PairIndex(feature) * rows;
        const double left = input[offset + row];
        const double right = input[offset + column];
        distance += fabs(left - right);
        total += left + right;
    }
    return distance / total;
}

#endif
