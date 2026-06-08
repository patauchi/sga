# sga: Spatial Geometric Analysis

<!-- badges: start -->
[![License: GPL (>= 2)](https://img.shields.io/badge/license-GPL%20(%3E%3D%202)-blue.svg)](https://www.gnu.org/licenses/gpl-2.0.html)
[![Lifecycle: experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)
<!-- badges: end -->

**sga** is an R package for spatial multivariate analysis based on spatially
varying covariance structures, estimated by smoothing local covariances across
space.

## Installation

**Windows users:** Before installation it is important to have installed
[Rtools](https://cran.r-project.org/bin/windows/Rtools/) matching your R version.
It bundles the C++ toolchain, gfortran and OpenMP.

**Mac users:** Install the Xcode command line tools (`xcode-select --install`)
and the official CRAN gfortran from <https://mac.r-project.org/tools/>. Apple's
clang ships without OpenMP, and CRAN's gfortran must match the version your R
expects; otherwise linking fails with errors such as `library 'emutls_w' not
found`.

**Linux users:** Install `gcc`/`g++` and `gfortran` (e.g.
`sudo apt install build-essential gfortran`, or
`sudo dnf install gcc-c++ gfortran`). OpenMP ships with GCC.

`sga` compiles C++ code, so a working C/C++ toolchain and a Fortran compiler are
required. Multithreading uses **OpenMP** when the toolchain provides it; without
OpenMP the package still builds and runs, just single-threaded.

```r
if (!require('devtools')) install.packages('devtools')
devtools::install_github('patauchi/sga')

# If you want to build the vignettes, install pandoc first and then
devtools::install_github('patauchi/sga', build_vignettes = TRUE)
```

<details>
<summary>Enabling OpenMP on macOS (optional, for multithreading)</summary>

Apple clang does not enable OpenMP out of the box. Install `libomp`
(`brew install libomp`) and add to `~/.R/Makevars`:

```make
CPPFLAGS += -Xclang -fopenmp
LDFLAGS  += -lomp
```
Then reinstall the package. Without this, `sga` runs single-threaded.
</details>

## Usage

The function `gspca()`, fits Geometric Spatial PCA over a set of
coordinates and variables:

```r
library(sga)

# a regular grid with a spatially varying multivariate signal
g <- expand.grid(x = 1:30, y = 1:30)
coords <- as.matrix(g)
n <- nrow(coords)
X <- matrix(rnorm(n * 4), n, 4)
X[, 1] <- X[, 1] + 2 * sin(coords[, 1] / 5)
X[, 2] <- X[, 2] + 1.5 * cos(coords[, 2] / 6)

fit <- gspca(coords, X, k = 2, bw_cov = 5)
fit
#> <sga_fit> GSPCA
#>   n = 900 locations, p = 4 variables, k = 2 components
#>   kernel = bisquare, adaptive = FALSE, robust = FALSE
#>   bw_cov = 5, bw_smooth = 5, ridge = 1e-06

fit$loadings   # n x p x k : local component directions
fit$var        # n x k     : local variance explained
fit$disc$PC1   # length n  : how abruptly PC1 changes between neighbours (0–1)
```

## References

Please cite as:

> Atauchi, P. J., & Rondinel, N. V. (2026). *sga: Spatial Geometric Analysis*. R package version 0.1.0.
> https://github.com/patauchi/sga

## License

GPL (>= 2)
