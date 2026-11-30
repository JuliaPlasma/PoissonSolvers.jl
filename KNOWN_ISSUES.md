# Known issues

### K1 · Evaluating a spline potential at a scalar point allocates one buffer per call.

- **location:** `src/potential.jl`
- **evidence:** `p(x)`, `p(x, d)` and `derivative(p, d)(x)` on a spline basis call SimpleSplines'
  `Spline`, whose `evaluate` takes one `local_width` buffer per scalar call: 96 B at `Float64` and
  80 B at `Float32` at order 5 with SimpleSplines 0.4.0; the size grows with the order.
  `scripts/measure_allocations.jl` gives the `Float64` figure beside the grid backend's, which
  evaluates with no allocation. SimpleSplines 0.4's `evaluate!` takes a caller's buffer and
  allocates nothing, so a buffer held by `Potential` would remove the allocation. The author
  accepts it: point evaluation of a `Potential` serves mainly plotting, and the hot paths of the
  callers evaluate through `evaluate_all!` with their own buffer.
- **kind:** defect
- **found:** 2026-09-14; accepted by the author on 2026-11-03

### K2 · A `Float32` periodic spline is rejected at a fine resolution.

- **location:** —
- **evidence:** `SimpleSplines`' `_reciprocal_eigenvalues` treats an eigenvalue below
  `n * eps(T) * maximum(abs, ĉ)` as zero, which is `pinv`'s own relative cutoff, and the smallest
  nonzero eigenvalue of a periodic stiffness matrix falls under it at a fine resolution. A
  `PeriodicBasisSpline` at `Float32` builds at n = 256 for orders 2 to 5, and fails with
  `ArgumentError: the matrix is singular beyond the constants: a second mode of the transform
  vanishes as well` at n = 512 at order 2 and at n = 1024 at order 4. The `Float32` Dirichlet
  spline and the `Float32` grid solvers build at n = 256, 512 and 1024. The fix is upstream.
- **kind:** upstream
- **found:** 2026-09-14

### K3 · Revise prints EMFILE errors in the test log.

- **location:** `test/quality/jet.jl`
- **evidence:** JET 0.12 loads Revise, and its file watcher runs out of file handles. On Julia
  1.13.1, `grep -c 'UNHANDLED TASK ERROR'` counts 5 blocks in the `run-tests.jl` log of a full
  `Pkg.test()` of the branch that adds `test/quality/jet.jl`, each an
  `IOError: FolderMonitor: too many open files (EMFILE)` stack trace. The same count on a full run
  of `origin/main` at eda0615 gives 0: its test environment holds no JET, so no Revise. These
  blocks are not test failures, and the test totals do not change.
- **kind:** upstream
- **found:** 2026-10-01

### K4 · A constant right-hand side near `floatmax` solves to `NaN`, not to zero.

- **location:** `src/poisson_fft.jl:139`
- **evidence:** `solve(PoissonSolver(FFTWBasis(T.((0, 1)), 64)), x -> floatmax(T) / 2)` returns a
  vector that is not all finite, in `Float32` and in `Float64`. A constant is in the kernel of the
  periodic operator and the k = 0 factor is zero instead of `1/k²`, so the mean-free solution is
  zero; the transform's range instead overflows the DC mode and `Inf * 0` reaches the result. The
  input is outside the density and scale domain of `test/verification/tight_solves.jl` (`1`, `3e-8`,
  `3e8`).
- **kind:** found late
- **found:** 2026-10-11; reproduced on base commit `6146203` as well as this branch.

### K5 · A periodic spline solver does not build beside FFTA 0.3.2.

- **location:** —
- **evidence:** `PeriodicBasisSpline` builds its mass operator through SimpleSplines'
  `CirculantMass`, which calls `plan_rfft(c; flags)`. FFTA 0.3.2 adds a `plan_rfft` method that is
  ambiguous with FFTW 1.10's, so with FFTA loaded, as CairoMakie loads it, the build raises
  `MethodError: … plan_rfft … is ambiguous` with SimpleSplines 0.3.4. The FFT solver has the same
  call and builds beside FFTA; `test/integration/ffta.jl` checks that and runs last in `core`, so
  that the spline tests do not run beside FFTA. The fix is upstream, in JuliaDEC/SimpleSplines.jl
  PR #43.
- **kind:** upstream
- **found:** 2026-11-02

### K6 · Unscaled Galerkin operators overflow or underflow at extreme parameter or domain scales.

- **location:** `src/poisson_spline_2d.jl:115`
- **evidence:** `HelmholtzSolverSpline` and 2D `PoissonSolverSpline` assemble unscaled Galerkin
  operators `α * M + β * K` and invert eigenvalues directly. At extreme scales outside the normal
  domain: `HelmholtzSolverSpline(BSplineBasis(UniformMesh(8, (0.0f0, 1.0f0)), 2, Free()) ⊗
  BSplineBasis(UniformMesh(8, (0.0f0, 1.0f0)), 2, Free()), floatmin(Float32), 1.0f0)` returns
  non-finite (`Inf`) entries on `solve(h, ones(Float32, 10, 10))`; `HelmholtzSolverSpline` with
  `β = floatmax(Float32) / 2` on a 1D `Dirichlet()` basis produces `NaN`; and a 2D `Float32`
  uniform periodic `HelmholtzSolverSpline` on domain `(0.0f0, 1.0f-20)` produces non-finite solve
  outputs (and `PosDefException` on the 2D `eigen` path). Rescaling by `max(α, β)` or normalising
  domain length before assembly would widen the dynamic range.
- **kind:** found late
- **found:** 2026-11-30

### K7 · A 1D `Float32` periodic `HelmholtzSolverSpline` with small `α / β` is rejected by `SimpleSplines`.

- **location:** `src/helmholtz_spline.jl:63`
- **evidence:** `HelmholtzSolverSpline(BSplineBasis(UniformMesh(16, (0.0f0, 1.0f0)), 2, Periodic()),
  1.0f-4, 1.0f0)` throws `ArgumentError: the circulant mass matrix has a zero eigenvalue and is not
  invertible; pass kernel = :project to solve in the complement of the kernel instead` inside
  `SimpleSplines._reciprocal_eigenvalues`, because `SimpleSplines` treats eigenvalues below
  `n * eps(T) * maximum(abs, ĉ)` as zero even when `α > 0` makes the operator strictly positive
  definite. The fix is upstream in `SimpleSplines`.
- **kind:** upstream
- **found:** 2026-11-30; K2

### K8 · 2D `solve` with a mismatched RHS element type silently narrows floats and throws `InexactError` on integers.

- **location:** `src/helmholtz_spline.jl:116`
- **evidence:** Matching 1D `solve(p::PoissonSolver, rhs::AbstractVector) = solve!(similar(rhs), p, rhs)`
  in `src/poisson.jl:68`, 2D `solve(p::_SplineSolver2D, rhs::AbstractMatrix)` writes into
  `similar(rhs)` through `DT`-typed scratch arrays. On a `Float32` 2D periodic `PoissonSolverSpline`
  `p32`, `solve(p32, randn(Float64, size(p32)))` returns a `Matrix{Float64}` whose entries equal
  `Float64.(solve(p32, Float32.(rhs)))` (maximum difference `0.0`), while
  `solve(p32, [i == 1 ? 1 : 0 for i in 1:8, j in 1:8])` throws `InexactError` inside `copyto!`.
- **kind:** found late
- **found:** 2026-11-30

### K9 · `README.md` still describes only one-dimensional solvers.

- **location:** `README.md:8`
- **evidence:** `README.md:8` reads ``Solvers for the one-dimensional Poisson equation `-Δϕ = ρ`,
  with two backends:``, omitting `PoissonSolverMatrixFree`, the 2D tensor-product B-spline Poisson
  solver, and 1D/2D `HelmholtzSolverSpline`.
- **kind:** docs
- **found:** 2026-11-30

### K10 · A 2D spline solve with right-hand side entries near `floatmax` returns non-finite values.

- **location:** `src/poisson_spline_2d.jl:161`
- **evidence:** `solve(s, fill(floatmax(T) / 2, size(s)))` returns non-finite (`NaN`/`Inf`)
  entries in both `Float64` and `Float32` on both the 2D `rfft` and 2D eigendecomposition paths
  (for both `PoissonSolverSpline` and `HelmholtzSolverSpline`), because `rfft` and the matrix
  products in `_apply_operator_2d!` sum `n1 * n2` entries past `floatmax(T)`. Rescaling the
  right-hand side before `solve!` avoids the overflow.
- **kind:** found late
- **found:** 2026-11-30
