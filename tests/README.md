# Test Suite for eigen_small

This directory contains comprehensive test programs for the `eigen_small` module, organized by precision:

- **`double/`**: Double precision (dp, `real64`) tests
- **`single/`**: Single precision (sp, `real32`) tests

Each test is available in both precision variants with `_dp` and `_sp` suffixes in the compiled binaries.

---

## Test Programs

### 1. `test_eigen` — Comprehensive Validation Suite

**Purpose**: Exhaustive validation of `eigen_small` accuracy and performance vs LAPACK.

**Test coverage (9 tests):**

1. **Symmetrize correctness**: Verifies `uplo='U'`, `'L'`, `'F'` produce identical eigenvalues
2. **2×2 known cases**: Identity, diagonal, dense symmetric, repeated eigenvalues, null matrix
3. **3×3 known cases**: Identity, diagonal (unsorted), dense, repeated eigenvalues, near-singular, scaled (large/small)
4. **Degenerate cases**: Null matrix, scalar multiples (`αI`), block-diagonal, nearly-coincident eigenvalues
5. **Negative eigenvalues**: Tests indefinite matrices (both 2×2 and 3×3)
6. **Interface consistency**: `eig_inplace` vs `eig_safe` vs `uplo` variants
7. **Statistical test**: 2M random SPD matrices, reports max error vs LAPACK
8. **Eigenvector accuracy** (`TEST 8`): residual `‖AU − UΛ‖` and orthonormality on
   - 2×2 at extreme scales (`1e-20`, `1e20`) and with a tiny off-diagonal term (cancellation in `λ₁ − a₁₁`)
   - 3×3 with two nearly coincident eigenvalues (relative gap down to `1e-8` in dp), cluster at the bottom and at the top; the isolated eigenvector must stay accurate against LAPACK
   - 200k random SPD matrices, max residual
9. **Benchmark**: Performance comparison (eigen_small vs LAPACK on 1M matrices; includes matrix generation time — see `bench_speed` for a kernel-only measurement)

**Validation strategy**: Uses LAPACK (`dsyev`/`ssyev`) as reference oracle, not hard-coded values. Checks:

- `|λ_eigen_small - λ_LAPACK| < ε`
- `max|U^T U - I| < ε` (orthonormality)
- `max|M - U Λ U^T| < ε` (reconstruction)

**Build & run:**

```bash
make double  # Compiles bin/test_eigen_dp
bin/test_eigen_dp

make single  # Compiles bin/test_eigen_sp
bin/test_eigen_sp
```

**Expected output**: `TOTALE: X OK, 0 FAIL` (all tests pass), plus benchmark timings.

---

### 2. `test_pseudoinverse` — Pseudo-Inverse via Eigendecomposition (`eig_safe`)

**Purpose**: Demonstrates using eigendecomposition to compute the Moore-Penrose pseudo-inverse and solve linear systems `Ax = b`.

**Algorithm**:

1. Compute `M = U Λ U^T` via `eig_safe`
2. Construct pseudo-inverse: `M^+ = U Λ^+ U^T` where `Λ^+_ii = 1/λ_i` if `λ_i > threshold`, else `0`
3. Solve: `x = M^+ b`

**Validation**: Compares `eigen_small` pseudo-inverse with LAPACK's eigendecomposition on a 3×3 test matrix. Checks residual `|Ax - b|`.

**Build & run:**

```bash
bin/test_pseudoinverse_dp   # Double precision
bin/test_pseudoinverse_sp   # Single precision
```

---

### 3. `test_pseudoinverse_inplace` — Pseudo-Inverse via `eig_inplace`

**Purpose**: Same as `test_pseudoinverse`, but uses `eig_inplace` (overwrites matrix with eigenvectors) instead of `eig_safe`.

**Use case**: When you don't need to preserve the original matrix, `eig_inplace` avoids the copy overhead.

**Build & run:**

```bash
bin/test_pseudoinverse_inplace_dp
bin/test_pseudoinverse_inplace_sp
```

---

### 4. `test_multiple_matrices` — Batch Processing of Linear Systems

**Purpose**: Tests solving **1000 linear systems** `A_i x = b_i` in batch mode using pseudo-inverse.

**Workflow**:

1. Generate 1000 random 3×3 SPD matrices and corresponding `b` vectors
2. Solve each system via eigendecomposition (both `eigen_small` and LAPACK)
3. Compute residuals: `r_i = |A_i x_i - b_i|`
4. Report statistics: max/mean residuals, max discrepancy between methods

**Validation**: Verifies that `eigen_small` and LAPACK produce consistent solutions across multiple systems.

**Build & run:**

```bash
bin/test_multiple_matrices_dp
bin/test_multiple_matrices_sp
```

**Note**: Adjust `N_MATRICES` parameter in source to test with more/fewer systems.

---

### 5. `test_eigen4` — 4×4 Jacobi Kernel

**Purpose**: The 4×4 kernel is iterative, so besides correctness it must be checked for convergence on degenerate and nearly degenerate spectra. LAPACK is **not** the oracle for the known-spectrum cases: matrices are built as `A = Q diag(D) Q^T` with `Q` a random 4×4 rotation (six Givens rotations), so the expected eigenvalues are exactly `D`.

**Checks** (errors in units of `ε`, threshold 30 for each quantity, which leaves a wide margin: observed worst cases are ≲ 12 `ε`):

- eigenvalue error `max|λ − D| / max|D|`, residual `max|AU − UΛ| / max|D|`, orthonormality `max|U^T U − I|`, ascending order;
- spectra: distinct, 2+1+1, 2+2, 3+1, 4-fold, null, singular, negative, indefinite, graded (`1e-6 … 1e3`), each for the unrotated matrix and 500 random rotations;
- known matrices: identity, null, all ones, tridiagonal Toeplitz `[-1, 2, -1]` (`λ_k = 2 − 2cos(kπ/5)`), two decoupled 2×2 blocks, `−5·I`;
- four cluster configurations with gap `g = 1e-1 … 1e-(−log10 ε − 2)`;
- scale invariance (`10^±20` in dp, `10^±18` in sp);
- `uplo = 'U','u','L','l'`: the unselected triangle is filled with `1e30` and the result must be bit-identical to `uplo='F'`; `eig_inplace` must be bit-identical to `eig_safe`;
- 500,000 random SPD and 500,000 random symmetric matrices against LAPACK.

The suite was checked to detect defects: with the sweep cap reduced to one, or with a wrong sign in one eigenvector rotation, it fails (20 and 29 failed checks respectively). Exits with a non-zero status on failure.

**Build & run:**

```bash
bin/test_eigen4_dp   # Double precision
bin/test_eigen4_sp   # Single precision
```

---

### 6. `test_accuracy` — Accuracy vs LAPACK against a Quad-Precision Reference

**Purpose**: Check that `eigen_small` is as accurate as LAPACK, not only that it agrees with it. LAPACK is not used as the oracle here: both solvers are compared with a cyclic Jacobi solver in quad precision (`real128`) run on the same matrix.

**Coverage**: 2×2, 3×3 and 4×4; four families (random SPD, random indefinite, two nearly coincident eigenvalues, mixed-sign eigenvalues on different scales); 100,000 matrices per family and size (for 4×4 the cluster family has two nearly coincident pairs, and the scale family has four eigenvalues of mixed sign). Measures the maximum error of eigenvalues (relative to `max|λ|`), eigenvectors (angle × gap, relative to `ε‖A‖`; skipped when `gap < 100 ε‖A‖`) and residual `‖AU − UΛ‖`.

**Pass criterion**: for every family and quantity, error(`eigen_small`) ≤ 1.5 × error(LAPACK) + 1 and ≤ 20 (in units of `ε`). Exits with a non-zero status on failure.

**Determinism**: the random generator is a fixed-seed LCG, so results are reproducible and match the table in the main README.

**Run time**: about 1 minute per precision.

**Build & run:**

```bash
bin/test_accuracy_dp   # Double precision
bin/test_accuracy_sp   # Single precision
```

---

### 7. `bench_speed` — Speed Benchmark, Matrix Generation Excluded

**Purpose**: Measure the real speed ratio between `eigen_small` and LAPACK (`dsyev`/`ssyev`) for 2×2, 3×3 or 4×4 matrices (optional command-line argument, default 3), without counting the cost of producing the test matrices (unlike the benchmark in `test_eigen`).

**Methods timed**: `eig_inplace`, `eig_safe`, LAPACK `dsyev`/`ssyev` with `jobz='V'` (eigenvectors computed) and a preallocated workspace of optimal size (from a `lwork=-1` query).

**Design**:

- All 1M matrices are generated beforehand in `A(n,n,N)`; the timed loops contain no I/O.
- `eig_inplace` and LAPACK overwrite their input, so each iteration copies `A(:,:,k)` into a work matrix. The cost of that copy is timed by a baseline loop (same copy and checksum, no computation) and subtracted.
- Robust to CPU frequency drift, machine load and execution order: one untimed warm-up pass; the four methods are interleaved inside each repetition, in an order rotated at every repetition; each net time is `time − baseline` from the *same* repetition (paired measurement).
- 15 repetitions; reports **median** and minimum net time per matrix and the spread `(max − min)/median`. Speedups are ratios of medians. If any spread exceeds 10 % a warning is printed: the machine is noisy and the figures are unreliable (pin the process to one core, e.g. `taskset -c 2 bin/bench_speed_dp`, and check the CPU governor).
- Eigenvalue checksums prevent the compiler from removing the computation and verify that the methods agree.
- In the `sp` version timers, statistics and checksums are kept in double precision.

**Typical output** (gfortran `-O3 -march=native`, medians; varies with CPU and LAPACK build): a speedup of `eig_inplace` ≈ `eig_safe` over LAPACK of about 3.2× (dp) and 3.6× (sp), i.e. a few hundred ns per matrix against roughly one µs. `eig_inplace` and `eig_safe` must come out equal within noise: they share the same kernel.

**Build & run:**

```bash
bin/bench_speed_dp   # Double precision
bin/bench_speed_sp   # Single precision
```

---

## Building All Tests

```bash
make double        # Build all dp tests
make single        # Build all sp tests
make all           # Build both dp and sp tests
make list-double   # List dp test executables
make list-single   # List sp test executables
```

Executables are placed in `bin/` with `_dp` (double) or `_sp` (single) suffixes.

---

## Compilation Requirements

- **Fortran compiler**: `gfortran ≥9.0` or Intel `ifx ≥2023`
- **LAPACK/BLAS**: Required for all tests (comparison with reference implementation)
  - Linux: `-llapack -lblas` (default)
  - Intel MKL: `-mkl` (when using `ifx`)

See main `Makefile` in project root for compiler options.

---

## Expected Test Results

All tests should **pass** (0 FAIL) on standard hardware with:

- **Double precision**: Errors ≲ 10⁻¹³ (eigenvalues), ≲ 10⁻¹⁴ (orthonormality and residual `‖AU − UΛ‖`)
- **Single precision**: Errors ≲ 10⁻⁵ (eigenvalues and residual), ≲ 10⁻⁶ (orthonormality)

Benchmark speedup (`bench_speed`, matrix generation excluded): ~3.2× (dp) and ~3.6× (sp) faster than LAPACK for 3×3 matrices, and ~2.1× (dp) and ~3.0× (sp) for 4×4, with gfortran and system LAPACK; ~7-9× (3×3) and ~2.9× (dp) / ~4.3× (sp) (4×4) with ifx and MKL (varies with CPU, compiler and LAPACK build; see the main README).
