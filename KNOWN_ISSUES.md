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

- **location:** `src/poisson_fft.jl` `function solve!(coeffs::AbstractVector, p::PoissonSolverFFT`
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

- **location:** `src/poisson_spline_2d.jl` `λ = α * m1hat[i] * m2hat[j] +`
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

### K10 · A 2D spline solve with right-hand side entries near `floatmax` returns non-finite values.

- **location:** `src/poisson_spline_2d.jl` `op::SpectralOperator,`
- **evidence:** `solve(s, fill(floatmax(T) / 2, size(s)))` returns non-finite (`NaN`/`Inf`)
  entries in both `Float64` and `Float32` on both the 2D `rfft` and 2D eigendecomposition paths
  (for both `PoissonSolverSpline` and `HelmholtzSolverSpline`), because `rfft` and the matrix
  products in `_apply_operator_2d!` sum `n1 * n2` entries past `floatmax(T)`. Rescaling the
  right-hand side before `solve!` avoids the overflow.
- **kind:** found late
- **found:** 2026-11-30

### K11 · A 2D spline solver in `Float16` or `BigFloat` fails or computes in `Float32`.

- **location:** `src/poisson_spline_2d.jl` `F1 = eigen(Symmetric(K1), Symmetric(M1))`
- **evidence:** The spectral path takes `Float32` and `Float64` only, so a 2D
  `PoissonSolverSpline` or `HelmholtzSolverSpline` of another element type takes the generalised
  eigendecomposition `eigen(Symmetric(K), Symmetric(M))` on each axis, also on a uniform periodic
  basis. With Julia 1.13.5 and SimpleSplines 0.7.0, on `PeriodicBSplineBasis(UniformMesh(8,
  (zero(T), one(T))), 2)` in both axes: in `BigFloat` both solvers raise `MethodError: no method
  matching eigen!(::Symmetric{BigFloat, Matrix{BigFloat}}, ::Symmetric{BigFloat,
  Matrix{BigFloat}})`; in `Float16` both build and solve into `Float16`, but `eigen` returns
  `Float32` eigenvalues, so the eigenbasis is computed in `Float32` and rounded. The 1D solvers of
  both types take the factorisation path and solve in their own type.
- **kind:** defect
- **found:** the requirement "A spline solver of an element type FFTW lacks takes the
  factorisation path", which leaves the 2D solvers of these types out; 2026-12-15
