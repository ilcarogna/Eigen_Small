# eigen_small

## Fast eigenvalue solver for small symmetric matrices (analytical for 2×2 and 3×3, Jacobi for 4×4)

[![Fortran](https://img.shields.io/badge/Fortran-2008-734f96?logo=fortran)](https://fortran-lang.org)
[![License: GPL v2+](https://img.shields.io/badge/License-GPLv2%2B-blue.svg)](LICENSE)

## Overview

`eigen_small` computes eigenvalues and eigenvectors of 2×2, 3×3 and 4×4 real, symmetric matrices without linking LAPACK. The 2×2 and 3×3 cases use **analytical formulas** (no iteration); the 4×4 case uses a cyclic Jacobi iteration (see [Algorithms](#algorithms)). It is an **almost plug-in replacement** for LAPACK's `dsyev`/`ssyev` for small matrices, offering a ~2-4× speedup (see [Performance](#performance)) with accuracy on par with LAPACK, including nearly singular matrices and clustered eigenvalues.

**Key features:**

- Analytical solution: O(1) complexity for 2×2, deterministic trigonometric method for 3×3; 4×4 is iterative (cyclic Jacobi, typically 4-6 sweeps)
- Dual precision: generic interfaces for `real32` (sp) and `real64` (dp)
- Pure routines: no heap allocation or side effects
- Packed storage: optional `uplo` parameter for triangular input (`'U'`, `'L'`, or full `'F'`)
- Eigenvalues in ascending order: λ₁ ≤ λ₂ ≤ λ₃
- Orthonormal eigenvectors: column `k` = eigenvector for λₖ

## Algorithms

- **2×2**: Exact analytical formulas (quadratic characteristic equation)
- **3×3**: eigenvalues by the Smith (1961) / Kopp (2008) trigonometric method; the eigenvector of the most isolated eigenvalue comes from row cofactors, and the remaining pair is solved by a projected 2×2 problem in the orthogonal plane (deflation), with eigenvalues refined by Rayleigh quotients

- **4×4**: cyclic Jacobi rotations with accumulation of the rotation product. The quartic characteristic polynomial has no numerically safe closed form (cancellation, nearly multiple roots, many degenerate configurations: 2+2, 3+1, 2+1+1, ...), whereas Jacobi needs no special cases: eigenvectors are orthonormal by construction, repeated and clustered eigenvalues are handled like any other, and convergence is quadratic. Unlike 2×2 and 3×3 it is **not** a closed formula: the number of sweeps depends on the data (it stops when a full sweep performs no rotation, with a safety cap of 20 sweeps; the rotations already applied keep `U` orthogonal)

### References

1. Smith, O.K. (1961). *Eigenvalues of a symmetric 3×3 matrix*. CACM **4**(4), 168. [DOI](https://doi.org/10.1145/355578.366316), [CACM](https://cacm.acm.org/research/eigenvalues-of-a-symmetric-3-x-3-matrix/)
2. Kopp, J. (2008). *Efficient numerical diagonalization of hermitian 3×3 matrices*. IJMPC **19**(03), 523. arXiv: [physics/0610206](https://arxiv.org/abs/physics/0610206)
3. Jacobi, C.G.J. (1846). *Über ein leichtes Verfahren, die in der Theorie der Säcularstörungen vorkommenden Gleichungen numerisch aufzulösen*. J. reine angew. Math. **30**, 51. The cyclic variant is described in Golub, G.H., Van Loan, C.F., *Matrix Computations* (Johns Hopkins University Press), chapter on symmetric eigenvalue problems.

## Usage

### Public Interfaces

```fortran
call eig_inplace(M, lambda [, uplo])  ! Overwrites M with eigenvectors
call eig_safe(M, lambda, U [, uplo])  ! Preserves M, stores eigenvectors in U
```

**Parameters:**

- `M`: Symmetric matrix (2×2, 3×3 or 4×4)
- `lambda`: Eigenvalues (ascending order)
- `U`: Eigenvectors (column-major, for `eig_safe` only)
- `uplo`: `'U'` (upper), `'L'` (lower), or `'F'` (full, default)

### Example

```fortran
program example
  use iso_fortran_env, only: dp => real64
  use eigen_small
  implicit none
  
  real(dp) :: M(3,3), lambda(3), U(3,3)
  
  M = reshape([6.0_dp, 2.0_dp, 1.0_dp,  &
               2.0_dp, 5.0_dp, 3.0_dp,  &
               1.0_dp, 3.0_dp, 4.0_dp], [3,3])
  
  call eig_safe(M, lambda, U)
  
  print '(a, 3f10.5)', 'Eigenvalues: ', lambda
  print '(a, 3f10.5)', 'First eigenvector: ', U(:,1)
end program example
```

**Compile and run:**

```bash
gfortran -O3 eigen_small.f90 example.f90 -o example && ./example
```

## Performance

Speedup over LAPACK `dsyev` for 3×3 double-precision matrices, measured with the bundled benchmark (`bin/test_eigen_dp`, 1M random SPD matrices, matrix generation time included in both columns; 20-core x86-64 machine):

| Toolchain | `eigen_small` | LAPACK `dsyev` | Speedup |
| --- | --- | --- | --- |
| gfortran `-O3 -march=native`, system LAPACK | ~320 ns | ~1130 ns | **~3.5×** |
| ifx `-O3 -xHost`, MKL (`-qmkl=sequential`) | ~329 ns | ~2290 ns | **~7×** |
| ifx `-O3 -xHost`, MKL (`-qmkl`, threaded) | ~323 ns | ~2650 ns | **~8×** |

`eigen_small` runs at the same speed with both compilers; the difference comes from `dsyev`, which carries a larger fixed overhead in MKL for tiny matrices. Kernel-only timings with gfortran (matrices precomputed) are ~74 ns vs ~265 ns for 2×2 and ~305 ns vs ~1050 ns for 3×3, i.e. also ~3.5×. The dedicated benchmark `bin/bench_speed_dp` / `bin/bench_speed_sp` excludes matrix generation altogether and is robust to CPU noise (interleaved methods in rotating order, paired baseline subtraction, medians over 15 repetitions; see [tests/README.md](tests/README.md)). With gfortran it gives, for 3×3 matrices with eigenvectors, a speedup over `dsyev` of **~3.2×** in dp and **~3.6×** in sp (`eig_inplace` and `eig_safe` share the same kernel and run at the same speed). Results vary with CPU, compiler and LAPACK build; run the benchmark on your own setup. For Intel builds use `make FC=ifx` after sourcing oneAPI's `setvars.sh`.

**4×4** (cyclic Jacobi, iterative), measured with `bin/bench_speed_dp 4` / `bin/bench_speed_sp 4` (same machine as above, kernel only, eigenvectors computed; ifx with `-qmkl=sequential`):

| Toolchain | Precision | `eigen_small` | LAPACK | Speedup |
| --- | --- | --- | --- | --- |
| gfortran `-O3 -march=native`, system LAPACK | dp | ~830 ns | ~1770 ns | **~2.1×** |
| gfortran `-O3 -march=native`, system LAPACK | sp | ~525 ns | ~1580 ns | **~3.0×** |
| ifx `-O3 -xHost`, MKL | dp | ~1030 ns | ~2940 ns | **~2.9×** |
| ifx `-O3 -xHost`, MKL | sp | ~510 ns | ~2220 ns | **~4.3×** |

The gain is smaller than for 3×3 because the 4×4 kernel is not a closed formula. Unlike 2×2 and 3×3, the 4×4 kernel is not equally fast with both compilers in dp (the speedup differs mostly because MKL's `dsyev` is slower than the system LAPACK on tiny matrices).

## Accuracy

Accuracy is compared with LAPACK (`dsyev`/`ssyev`) against a quad-precision Jacobi reference by the test programs `bin/test_accuracy_dp` and `bin/test_accuracy_sp` (about 20 s each; the random generator is deterministic, so the figures below are exactly reproducible). Each run uses 100,000 matrices for each of four families and for each size (2×2, 3×3, 4×4; about 1 minute per precision):

- random SPD matrices;
- random indefinite matrices;
- two nearly coincident eigenvalues (relative gap from `1e-1` down to `1e-9` in dp, `1e-5` in sp); for 4×4 two such pairs (2+2);
- eigenvalues of mixed sign spanning several orders of magnitude (up to `1e6` in dp, `1e3` in sp).

Worst case over the four families, in units of machine epsilon times `‖A‖` (eigenvectors: units of `ε‖A‖/gap`, the unavoidable error of any backward-stable solver):

| | | eigenvalues | | eigenvectors | | residual `‖AU − UΛ‖` | |
| --- | --- | --- | --- | --- | --- | --- | --- |
| | | `eigen_small` | LAPACK | `eigen_small` | LAPACK | `eigen_small` | LAPACK |
| dp | 2×2 | 1.3 | 2.1 | 1.3 | 1.6 | 1.6 | 2.4 |
| dp | 3×3 | 3.5 | 7.7 | 2.6 | 5.2 | 3.5 | 6.8 |
| dp | 4×4 | 4.2 | 8.5 | 3.5 | 5.2 | 4.4 | 8.1 |
| sp | 2×2 | 1.4 | 1.9 | 1.2 | 1.6 | 1.7 | 2.2 |
| sp | 3×3 | 4.1 | 7.8 | 2.4 | 5.0 | 3.7 | 7.1 |
| sp | 4×4 | 3.2 | 8.8 | 3.1 | 4.6 | 3.9 | 8.5 |

On these classes of matrices `eigen_small` is as accurate as LAPACK or better: about the same for 2×2 and up to about 2× smaller errors for 3×3 and 4×4. All errors are a few units of `ε‖A‖`, as expected for a backward-stable computation. This also holds for clustered eigenvalues, where naive analytical formulas lose accuracy; the deflation scheme described above (3×3) and the Jacobi rotations (4×4) are what avoid that. The test passes when, for every family and quantity, the error of `eigen_small` is at most `1.5 ×` LAPACK's `+ 1` and at most 20 units, so it also guards against accuracy regressions.

The figures are empirical, measured on the families listed, not a proof of a bound. Not covered: errors measured *relative to each eigenvalue* (very small eigenvalues next to large ones are accurate to `ε‖A‖`, like LAPACK's), matrices larger than 4×4, and non-symmetric input.

## Testing

Test suite in `tests/double/` (dp) and `tests/single/` (sp) validates against LAPACK:

```bash
make help    # Print a help message
make double  # Double precision only
make single  # Single precision only
```

Speed benchmark (matrix generation excluded): `bin/bench_speed_dp` and `bin/bench_speed_sp`; pass the matrix size as an optional argument (`bin/bench_speed_dp 4`, default 3).

The 4×4 kernel is iterative, so it has a dedicated suite, `bin/test_eigen4_dp` / `bin/test_eigen4_sp`: known spectra (distinct, 2+1+1, 2+2, 3+1, 4-fold, null, negative, graded) over 500 random rotations each, clusters down to `~1e-13` (dp), scale invariance, `uplo` handling (the unselected triangle is filled with `1e30` and must not be read), and 500,000 random matrices against LAPACK. It exits with a non-zero status on failure.

Tests verify eigenvalue accuracy, orthonormality (`U^T U = I`), the residual `‖M U − U Λ‖`, and reconstruction (`M = U Λ U^T`), including extreme scales and nearly coincident eigenvalues, and compare accuracy with LAPACK against a quad-precision reference (2×2, 3×3 and 4×4).

## Limitations

- **Fixed size**: only 2×2, 3×3 and 4×4 (use LAPACK for larger matrices). Any other size stops with `error stop`
- **4×4 is iterative**: unlike 2×2 and 3×3, the cost depends on the data (typically 4-6 Jacobi sweeps). The routine stays `pure`, allocation-free and thread-safe
- **Symmetry not checked**: undefined behavior for non-symmetric input if `uplo`=`'F'`
- **Accuracy**: eigenvectors of eigenvalues separated by a relative gap `g` carry the unavoidable error ~`ε/g`, as with any backward-stable solver; against a quad-precision reference the errors are at or below LAPACK's for all gaps tested (down to `1e-9·λ_max` in dp)

## License

Copyright (C) 2026 Giancarlo de Gasperis

This program is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by the Free Software Foundation, either version 2 of the License, or (at your option) any later version (SPDX: `GPL-2.0-or-later`). See the [LICENSE](LICENSE) file for details.

## Acknowledgments

This implementation was developed independently from scratch, following the algorithms described in:

- **Smith, O.K. (1961)**: *Eigenvalues of a symmetric 3×3 matrix*. Analytical formulas for eigendecomposition ([CACM](https://cacm.acm.org/research/eigenvalues-of-a-symmetric-3-x-3-matrix/), [ACM DOI](https://dl.acm.org/doi/10.1145/355578.366316)).
- **Kopp, J. (2008)**: *Efficient numerical diagonalization of hermitian 3×3 matrices*. Trigonometric method for 3×3 eigendecomposition ([arXiv:physics/0610206](https://arxiv.org/abs/physics/0610206)).

Implementation: Modern Fortran 2008 with dual precision (sp/dp) support. The 4×4 kernel (cyclic Jacobi) was added in version 1.1.

**Note**: Kopp's original C/C++/Fortran implementations (more comprehensive, includes complex/hermitian matrices) are available under LGPL at: <https://www.mpi-hd.mpg.de/personalhomes/globes/3x3/>

---

**Author**: Giancarlo de Gasperis  
**Version**: 1.1 (November 2026)
