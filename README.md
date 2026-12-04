# vegan: an R package for community ecologists

[한국어](README.ko.md)

Ordination methods, diversity analysis and other functions for community and
vegetation ecologists.

<!-- badges: start -->
[![R-CMD-check](https://github.com/vegandevs/vegan/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/vegandevs/vegan/actions/workflows/R-CMD-check.yaml)
[![CRAN\_Status\_Badge](https://www.r-pkg.org/badges/version/vegan)](https://cran.r-project.org/package=vegan)
[![Downloads](https://cranlogs.r-pkg.org/badges/grand-total/vegan)](https://cran.rstudio.com/web/packages/vegan/index.html)
[![R-universe](https://vegandevs.r-universe.dev/badges/vegan)](https://vegandevs.r-universe.dev/vegan)
<!-- badges: end -->

## Experimental Bray–Curtis acceleration in this fork

The `bray-cpu-cuda` branch is based on vegan 2.7-8 and adds optional
OpenMP and CUDA backends for `vegdist(x, method = "bray")`. The default
uses the original vegan backend. The accelerated paths use double precision
for finite, nonnegative real or integer matrices with at least two rows and
one column. Other inputs, binary distances, and other methods use the
original backend.

### Install and run

On Linux, install R package build tools and vegan's dependencies, then run
the following for a CPU build. Multiple CPU threads require an
OpenMP-enabled R compiler toolchain.

```sh
git clone --branch bray-cpu-cuda https://github.com/ACORN0415/vegan.git
cd vegan
R CMD INSTALL --preclean .
```

For a CUDA build, run the following from the checkout with a compatible
NVIDIA driver and CUDA toolkit. The example targets the RTX 3080. Set the
architecture and toolkit library directory to match your system. Keep the
library directory in `LD_LIBRARY_PATH` when starting R.

```sh
toolkit=/usr/local/cuda
cuda_lib="$toolkit/lib64"
export LD_LIBRARY_PATH="$cuda_lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
VEGAN_CUDA=1 NVCC="$toolkit/bin/nvcc" VEGAN_CUDA_ARCH=sm_86 \
  VEGAN_CUDA_LIBS="-L$cuda_lib -lcudart" R CMD INSTALL --preclean .
```

```r
x <- matrix(1:12, nrow = 4)

options(vegan.bray.backend = "cpu", vegan.bray.threads = 4L)
vegan::vegdist(x, method = "bray")

# With the CUDA build installed
options(vegan.bray.backend = "gpu")
vegan::vegdist(x, method = "bray")
```

### Benchmark

On an RTX 3080 and Ryzen 5 5600, CUDA was faster than the fastest tested
CPU configuration in 6 of 8 cases. For a 1,000 × 1,024 matrix, the median
warm API call took 26.92 ms on CUDA, 295.46 ms on the fastest CPU
configuration, and 571.33 ms in original vegan. For 10,000 × 16, the
fastest CPU took 439.99 ms and CUDA took 686.04 ms. Timings include
allocation and transfers. See the [benchmark report](https://vegan-bray-benchmark.abloom-sage-9546.chatgpt.site)
for the full comparison and validation.

Website for the development version of the **vegan** package.

Vignettes are available on [R-universe](https://vegandevs.r-universe.dev/vegan)

* [Introduction to ordination in vegan](https://vegandevs.r-universe.dev/vegan/doc/intro-vegan.pdf)
* [Partition of Variation](https://vegandevs.r-universe.dev/vegan/doc/partitioning.pdf)
* [Diversity analysis in vegan](https://vegandevs.r-universe.dev/vegan/doc/diversity-vegan.pdf)
* [Design decisions and implementation](https://vegandevs.r-universe.dev/vegan/doc/decision-vegan.pdf)



# Installation

To install the development version of **vegan** you can use the usual `git` and `R CMD build -> R CMD INSTALL` dance on the cloned repo (or downloaded sources). You'll need to be able to install packages from source for that to work; if you don't have the relevant developer tools, you won't be able to install **vegan** this way.

## Using **remotes**

If you do have the developer tools installed but don't want the hassle of keeping a local source code tree up-to-date, use the **remotes** package:

```r
install.packages("remotes")
remotes::install_github("vegandevs/vegan")
```

## Installing binaries from R Universe

If you just want to install a binary version of the packages, just as you would from CRAN, you can install from our R Universe repository. Run the following in your R session:

```r
install.packages('vegan',
    repos = c('https://vegandevs.r-universe.dev','https://cloud.r-project.org'))
```

<!-- fork-validation: start -->
## Original vs. modified validation

Same inputs in separate R processes on a Ryzen 5 5600 with R 4.1.2. Synthetic inputs use seed 20261203. Timings are medians of three elapsed calls after one warm-up, in milliseconds. CPU worker counts are shown in the column headings. Extremely short timings are sensitive to call overhead.

Times cover the entire Bray–Curtis call, including host/device transfers. GPU timing uses an RTX 3080 after one warm-up call.

| Input | Original 1 | Modified 1 | Modified 8 | Modified CUDA | Result |
| --- | ---: | ---: | ---: | ---: | --- |
| dune observed counts, 20 x 30 | 0.154 | 0.235 | 0.311 | 1.345 | Identical |
| Absolute-normal dense, 1,200 × 48 | 44.72 | 31.26 | 22.96 | 10.96 | Identical |
| Dense matrix with many zero values, 4500 x 96 | 1,462.39 | 876.80 | 419.51 | 183.16 | Identical |
| Integer counts, 256 x 12 | 0.661 | 0.497 | 0.533 | 2.022 | Identical |

Results matched in all 4 cases. Equality checks cover return values, attributes and warning messages. Numeric comparisons allow a relative tolerance of 1e-12 when values are not identical.
<!-- fork-validation: end -->

## Expanded optimization

All 22 distance methods now use the shared packed traversal. The CPU path fuses output checks and optionally repacks observations and distributes pairs with OpenMP. For 1,000 rows × 768 columns, row-major Manhattan took 61.5 ms with eight threads versus 421.2 ms in original vegan. Raup–Crick remains serial.

[Project benchmarks](https://github.com/ACORN0415/r-package-performance#expanded-validation)
