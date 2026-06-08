#ifndef SGA_PARALLEL_H
#define SGA_PARALLEL_H

// Portable OpenMP guard. On platforms/compilers without OpenMP (e.g. macOS
// clang by default) the pragmas vanish and loops run serially — same result.
#ifdef _OPENMP
#include <omp.h>
#define SGA_HAS_OPENMP 1
#else
#define SGA_HAS_OPENMP 0
#endif

#endif
