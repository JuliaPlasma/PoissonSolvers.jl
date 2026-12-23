# Release Notes

All notable changes to PoissonSolvers.jl.

This package is pre-1.0, so *every* minor release is potentially breaking in the sense of
[SemVer](https://semver.org) for `0.x` versions. The sections below name what actually
changed, so that a compat-only bump can be told apart from a rename or a change in results.

This file was started on 2026-08-31. 11 versions were released before it, the most recent
`v0.3.7`, and none of them are written up here: the record of that history is `git log` and
the tags. That gap is deliberate, and is named rather than
reconstructed, because a changelog assembled after the fact loses exactly the reasoning that
makes it worth keeping. The record proper begins with the section below.

## [Unreleased]

### Internal

- Run `ExplicitImports.test_explicit_imports(PoissonSolvers)` in `test/quality/explicit_imports.jl`
  (`core` test group) to guard against implicit, stale, and non-public imports. No source code
  changes.
- Move allocation checks onto a shared `min_allocated` function barrier in
  `test/helpers/allocations.jl` (one warm-up call followed by the minimum of five `@allocated`
  readings by default), replacing the per-file single-reading helpers and the local helper in
  `test/verification/tight_solves.jl` across all six test files with allocation assertions, and
  add unit tests for `min_allocated`. No source code changes.

## [0.12.1] — 2026-12-20

### New Features

- **`SplineOperator2DEigen` takes a keyword `eigtype` for the type of its eigendecomposition.**
  `SplineOperator2DEigen(b; eigtype = Float64)` assembles the mass and stiffness matrices in the
  element type `T` of `b`, computes the two generalised eigendecompositions in `eigtype`, and
  stores the eigenvectors rounded to `T`, so they carry the accuracy of `eigtype` up to that
  rounding. With a LAPACK type such as `Float64`, a `BigFloat` basis, for which
  `LinearAlgebra.eigen` has no method, builds an operator (known issue K11); a basis whose
  matrices or generalised eigenvalues leave the range of `eigtype` fails, loses accuracy or solves
  to non-finite values (known issue K14).
  The default `eigtype = T` gives the same operator as before, bit for bit, in `Float16`,
  `Float32` and `Float64`, and `PoissonSolverSpline` and `HelmholtzSolverSpline` do not change. A
  `Rational{Int}` basis raises a `MethodError` in place of the `InexactError` of its quadrature,
  because its default `eigtype` is no `AbstractFloat`; neither error builds an operator.

### Bug Fixes

- The test "the function path reduces to the load vector" compares the solve from an offset
  view with the solve from the vector to `rtol = 8 * eps(Float64)`, in place of `==`. The
  periodic solve deflates the right-hand side with `sum(rhs)`, and the order of that sum may
  differ between a view and a `Vector`, so the two results can differ by rounding alone. On
  Julia nightly two entries differed by one ulp, and the test failed. No source code changes.

### Changed

- The eight `@test_throws` of the testset "rejected input" in `test/poisson_spline.jl` match
  the message of the check they test, with an anchored pattern, in place of the exception type
  alone. A `DimensionMismatch` from a transform or a broadcast, or an `ArgumentError` from
  another guard, no longer passes them. The length checks are pinned with the lengths they
  report, and the periodic-basis check with the degree it names. The code does not change; the
  comment above `checkbasis` no longer says that the factorisation always rejects a singular
  stiffness matrix, because on some bases it does not.

## [0.12.0] — 2026-12-18

### Breaking Changes

- **SimpleSplines 0.8 is no longer supported** (`SimpleSplines = "0.9"`, from `"0.8.0"`). An
  environment that pins SimpleSplines 0.8 cannot install this version. No name or method of
  PoissonSolvers changes: its code uses none of the names that SimpleSplines 0.9 removes, such
  as `grid`, `Basis`, the lazy derivative `b'`, or `size` and `length` on a 1D basis. Results do
  not change beyond rounding: in a local comparison the FFT, finite-difference and spline
  solvers give bit-identical results to those on SimpleSplines 0.8.2, in `Float64` and
  `Float32`, and on Julia nightly one spline test sees differences of one ulp. A caller that uses those names of
  SimpleSplines in its own code follows the SimpleSplines 0.9 release notes.

## [0.11.1] — 2026-12-17

### New Features

- **`SplineOperator2DEigen` is public, with a constructor from a 2D basis and its own
  `solve!`.** `SplineOperator2DEigen(b::TensorProductBasis{T, 2})` builds the inverse of the 2D
  stiffness operator of `-Δφ = ρ` by 1D generalised eigendecomposition, with the basis checks,
  the error messages and the deflation of `PoissonSolverSpline`. Its type is
  `SplineOperator2DEigen{T}` for every mesh, a uniform periodic basis included, so a caller can
  hold it in a concrete field without a type parameter for the mesh, which the type of
  `PoissonSolverSpline` carries. `solve!(out, op, rhs)` checks the element types and the shapes
  as the 2D `PoissonSolverSpline` does, takes `Matrix` and flat column-major `Vector` buffers
  and `out === rhs`, and allocates zero bytes in `Float32` and `Float64`; on a basis where
  `PoissonSolverSpline` takes the eigen path, the two give bit-identical results. `size` and
  `eltype` answer for the operator. It is declared `public`, not exported: call it as
  `PoissonSolvers.SplineOperator2DEigen`. The results of `PoissonSolverSpline` and
  `HelmholtzSolverSpline` do not change: both build their eigen operator through the same code.

## [0.11.0] — 2026-12-17

### Breaking Changes

- **`PoissonSolverFFT` holds a SimpleSplines `SpectralOperator`, and its type parameters and
  fields change.** The type is `PoissonSolverFFT{DT, BT, OT}`, with `OT <: SpectralOperator{DT,
  1}`, in place of `PoissonSolverFFT{DT, BT, PT, IT}`; the fields `plan`, `iplan`, `ρ̂` and
  `k⁻²` give way to one field `operator`, which holds the inverse symbol, and `basis` stays. A
  method or a test that names four type parameters, or reads `plan`, `iplan`, `ρ̂` or `k⁻²`,
  must change; `solver isa PoissonSolverFFT` and `PoissonSolverFFT{DT}` still match. `solve!`
  checks its arguments as before and computes the same mean-free solution, with zero
  allocations on a vector of grid values or a view of one.
- **`solve!` of the 1D uniform periodic `HelmholtzSolverSpline` and of the 2D uniform periodic
  `PoissonSolverSpline` and `HelmholtzSolverSpline`, of element type `Float32` or `Float64`,
  raises an `ArgumentError` for a device array.** On 0.10.3 these solvers accepted such an array
  (checked with a `JLArray`) by copying it through a host buffer. They now apply SimpleSplines'
  `SpectralOperator`, which refuses an array whose `parent` chain ends in a GPUArraysCore
  `AbstractGPUArray`, such as an `MtlArray` or a `CuArray`, or a view or reshape of one. A caller
  that passes a device array must copy it to host memory first. Every array in host memory is
  accepted without a copy, a view or a reshape of an `Array` included, contiguous or strided. The
  restriction holds on the spectral path only: a uniform periodic basis of another element type,
  such as `Float16` or `BigFloat`, takes the factorisation path (1D) or the generalised
  eigendecomposition (2D) and never reaches `SpectralOperator`. The FFT solver and the 1D
  `PoissonSolverSpline` did not accept device arrays on 0.10.3 either. No test covered the old
  behaviour.

### New Features

- **`solve!` of `PoissonSolverFFT` accepts a view with a non-unit stride, without allocating.**
  On 0.10.3 it raised `ArgumentError: FFTW plan applied to wrong-strides array`. A testset
  covers it.

### Changed

- **FFTW is no longer a dependency.** The FFT solver and the uniform periodic 1D Helmholtz and 2D
  spline solvers apply SimpleSplines' `SpectralOperator`, which plans the transforms, in place
  of three copies of that operator in this package. Each solver still builds its own symbol: the
  stiffness factor of the constant mode stays exactly zero, so a small `α / β` keeps its positive
  constant mode, and the `m = 0` factor of the FFT solver stays zero. The symbols of the spline
  solvers are the cosine sums of the first column of the circulant mass and stiffness matrices,
  in place of their FFT, so some results move in the last bits, and more for a Helmholtz solve.
  Against 0.10.3, in `Float32` and `Float64` on 86 fixed problems, the FFT solver and the 1D
  `PoissonSolverSpline` are bitwise unchanged; the 2D uniform periodic Poisson and Helmholtz
  solutions move by up to 5 eps, and the 1D uniform periodic Helmholtz solutions by up to 53 eps
  (degree 2, n = 63 and 64), normwise in units of eps(T)·max|u|. Both versions have the same
  forward error against a 256-bit solve of the same matrices: the difference is the rounding of
  the symbol, amplified by the condition number of the system, not a loss of accuracy. The
  SimpleSplines floor rises to 0.8.0, the release whose `SpectralOperator` applies to a
  contiguous view without allocating, so that `solve!` into such a view allocates nothing.
- **A 1D `PoissonSolverSpline` or `HelmholtzSolverSpline` on a uniform periodic basis in
  `Float16` or `BigFloat` builds and solves in that type.** It takes the factorisation path that
  SimpleSplines chooses for the type. Before, both raised an error inside SimpleSplines 0.6's
  circulant mass operator, which their `SplineQuadrature` builds. A 2D solver of these types
  takes the generalised eigendecomposition, which fails in `BigFloat` and computes in `Float32`
  for `Float16`: known issue K11.
- **`scripts/verify_kernel_projection.jl` takes `rfft` from FFTA** and runs with
  `--project=test`, the environment that holds FFTA. It calls FFTA's `plan_rfft` method by
  `invoke`, so it also runs with FFTA 0.3.2, whose method is ambiguous with FFTW's.
- **Known issue K5 leaves `KNOWN_ISSUES.md`: it no longer reproduces.** The fix is upstream,
  SimpleSplines.jl PR #43 (JuliaDEC/SimpleSplines.jl). A 1D `PoissonSolverSpline`, a 1D
  `HelmholtzSolverSpline` and a `PoissonSolverFFT` build and solve beside FFTA 0.3.2, in
  `Float32` and `Float64`, also on 0.10.3 with SimpleSplines 0.6.6, so K5 was already stale
  before this change.

## [0.10.3] — 2026-12-16

### Fixed

- **A B-spline basis of degree 0 is refused: `issolvable(basis)` is `false` and the solvers
  raise.** The stiffness form of `-Δφ = ρ`, and the stiffness term β K of the Helmholtz
  operator, need an H¹-conforming basis, so `issolvable` now requires degree ≥ 1 (`order ≥ 2`)
  on every axis, in addition to the singular-stiffness condition of 0.10.2.
  `PoissonSolverSpline` (1D and 2D) and `HelmholtzSolverSpline` with `α == 0` use `issolvable`
  as their condition, so they raise an `ArgumentError` beginning "a basis of degree 0 (order 1)
  is not H¹-conforming". That error comes before the singular-stiffness one: a clamped degree-0 basis (`Free()`, `BSplineBasis(mesh, 0)`), which
  0.10.2 already refused with "the stiffness matrix of this basis is singular", now gets the
  degree-0 message, as does any basis that fails both. `HelmholtzSolverSpline` (1D and 2D)
  refuses a basis of degree 0 on any axis whenever `β > 0`, including `α > 0`, with the same
  `ArgumentError`; with `β == 0`, the L² projection scaled by 1/α, a degree-0 basis is still
  accepted. The guard runs before the α branch, so it also fires first for `α == 0`.
  `issolvable` itself is unchanged by this: `HelmholtzSolverSpline` with `α > 0` still does not
  call it and checks only the degree. The first line of the `issolvable` docstring now says it
  covers B-spline bases only.

  On 0.10.2 a periodic or Dirichlet degree-0 basis gave `issolvable == true`, and what followed
  depended on the basis:
  - `PoissonSolverSpline` on `PeriodicBasisSpline((0.0, 1.0), 1, 16)` raised "the matrix is
    singular beyond the constants", and on `DirichletBasisSpline((0.0, 1.0), 1, 16)` "the mass
    matrix is not positive definite".
  - `HelmholtzSolverSpline` with `α == 0` on `PeriodicBasisSpline((0.0, 1.0), 1, 16)` built,
    and its solve returned `NaN`.
  - `PoissonSolverSpline` on a 2D `Periodic() ⊗ Periodic()` basis of degree 0 on both axes
    built, and its solve returned `NaN`.
  - `HelmholtzSolverSpline` with `α = β = 1` on a periodic degree-0 basis built and returned
    f/α, because the stiffness term vanishes. For u = sin(2πx) and f = (1 + 4π²) sin(2πx), the
    maximum error is 38.8 at n = 16 and 39.4 at n = 64, about 4π², with no convergence; degree 1
    gives 0.0185 and 0.00118 at the same n. Every degree-0 case also built with `α = β = 1` in
    2D, `Periodic()` degree 0 `⊗ Dirichlet()` degree 2 among them.
  - **A 2D basis with degree 0 on only one axis built and returned a finite but wrong
    solution, with no error.** For `Periodic()` degree 0 `⊗ Dirichlet()` degree 2 and
    u = sin(2πx) sin(πy), the maximum error is 3.96 at n = 16 and 3.99 at n = 32, so it does
    not converge; `Dirichlet()` degree 2 `⊗ Dirichlet()` degree 0 also solved, with maximum
    error 0.27 at n = 16. Any result of `PoissonSolverSpline`, or of `HelmholtzSolverSpline`
    with `β > 0`, computed on 0.10.2 with a basis of degree 0 on any axis is wrong and should
    be recomputed; those constructors now raise. Results with `β == 0` are unaffected.

## [0.10.2] — 2026-12-15

### New Features

- **`issolvable(basis)` reports whether `PoissonSolverSpline(basis)` accepts a basis.** It
  takes a 1D B-spline basis or a 2D `TensorProductBasis`, and it is `false` exactly when the
  constructor raises its singular-stiffness `ArgumentError`: a basis that represents the
  constants without being periodic in 1D, and in 2D a product whose axes both represent the
  constants without both being periodic, such as `Free() ⊗ Free()` or `Periodic() ⊗ Free()`. A
  caller that picks another route for such a basis can now ask first, instead of catching the
  `ArgumentError`, which another failure of the constructor would also raise. The constructors
  of `PoissonSolverSpline` and of `HelmholtzSolverSpline` with `α == 0` check the same
  predicate, so the condition is stated once. It is declared `public`, not exported: call it as
  `PoissonSolvers.issolvable`.

## [0.10.1] — 2026-12-13

### New Features

- **`rhs` and `update!` are declared `public`.** Both are documented accessors of `Potential`:
  `rhs(p)` returns its stored right-hand side buffer and `update!(p, rhs)` re-solves it in place.
  They are not exported, so call them qualified, as `PoissonSolvers.rhs` and
  `PoissonSolvers.update!`. The declaration makes them part of the supported API:
  `Base.ispublic` reports them, and a downstream package that calls them no longer reaches into
  internals.

### Fixed

- **`solve`, `solve!`, `Potential` and `update!` accept any callable right-hand side.** The
  function path required a `Base.Callable`, a `Function` or a type, so a callable struct such as
  `struct Wave; k::Float64; end; (w::Wave)(x) = sin(w.k * x)` raised a `MethodError`. It is now
  sampled or assembled like a function, in 1D and 2D, and gives the same result as the equivalent
  closure. Discrete right-hand sides go to the same methods as before. An array the solver does not
  take, such as a matrix on a 1D solver or a 3D array on a 2D solver, still raises the
  `MethodError` of the call as written, `no method matching solve(...)` or `solve!(...)`. An
  argument that is neither an array nor callable, such as a number, still raises a `MethodError`;
  it now says that the object is not callable rather than that `solve` has no method for it.

### Changed

- **`HelmholtzSolverSpline` checks `α` and `β` in one step**: the sign on the values as given,
  finiteness and "not both zero" in the basis's element type. A non-negative
  value that rounds to zero in that type now counts as zero instead of being refused: on a
  `Float32` basis, `α = 1e-46` builds the same solver as `α = 0`. Values that are not finite, are
  negative, overflow the element type, or are both zero are refused as before, with the one
  message `HelmholtzSolverSpline requires finite non-negative α and β in T, not both zero`. A
  negative zero is kept as given rather than replaced by `+0`; the solves are the same.
- **The package imports the names it uses from FFTW, LinearAlgebra and SimpleSplines by name.**
  No exported name changes. A qualified access such as `PoissonSolvers.Periodic` or
  `PoissonSolvers.norm`, which reached a name of a dependency that this package never used and
  never exported, no longer resolves; take the name from its own package.

## [0.10.0] — 2026-12-13

### Breaking Changes

- **`solve` and `solve!` refuse a right-hand side of another element type** (known issue K8).
  Every solver takes a discrete right-hand side of its own element type `T = eltype(solver)` and
  raises `ArgumentError: the solver has element type T, but the right-hand side has S; convert it
  to T` for any other element type `S`. `Potential(basis, rhs)` and `update!` solve through
  `solve!` and refuse it the same way. Before, the rule depended on the solver:
  - `PoissonSolverFFT` raised a `MethodError` from inside FFTW for every other element type.
  - The other solvers, in 1D and 2D, solved a wider right-hand side, such as `Float64` or
    `BigFloat` on a `Float32` solver, in the solver's precision and returned it in the wider type,
    as if it were accurate to that type. A narrower right-hand side, such as `Float32` on a
    `Float64` solver, was solved and returned in the narrower type.
  - An integer right-hand side raised an `InexactError` midway.
  - A complex right-hand side raised an `InexactError`, except on the 1D Dirichlet spline solvers,
    which solved it, and the 1D `HelmholtzSolverSpline` on a non-uniform periodic mesh, which
    solved one of type `Complex{T}`. These are refused now too; solve the real and the imaginary
    part separately.

  Convert the right-hand side first, for example with `T.(rhs)`. A function right-hand side is
  unchanged: its values are converted to `T`.
- **`solve!` refuses a result of another element type.** The result array of `solve!` has the
  solver's element type `T` too; any other raises `ArgumentError: the solver has element type T,
  but the result has S; allocate it with element type T`, before anything is written into it.
  Before, `PoissonSolverFFT` raised a `MethodError` for every other result type and an integer
  result raised an `InexactError`, while the other solvers wrote the solution into the result
  converted: narrowed into a result of lower precision, such as `Float32` or `ComplexF32` on a
  `Float64` solver, and at the solver's precision into any other. `solve` and `update!` are
  unchanged: `solve` allocates the result in the element type of the right-hand side, which is `T`
  now, and the coefficients of a `Potential`, which `update!` writes into, have element type `T`.

## [0.9.2] — 2026-12-13

### Fixed

- **A grid solution evaluates at its nearest grid point across the periodic seam.** A solution on
  an `FFTWBasis` or a `FiniteDifferenceBasis` (`PoissonSolverFFT`, `PoissonSolverMatrixFree`)
  returned the value of the last grid point for a point whose periodic image lies in the last
  half cell, where the nearest grid point is the first one, through its image at the right end.
  That is the last half cell itself and each periodic copy of it, such as the half cell left of
  the domain. On `FFTWBasis((0.0, 1.0), 4)` with values `[10, 20, 30, 40]`, `s(0.9)` and
  `s(-0.05)` gave `40` and now give `10`. Points elsewhere evaluate as before, and a point at the
  midpoint of two grid points still takes the left one. The derivative `s(x, 1)` did not change.
- **A `Float32` uniform periodic spline solver builds at a fine resolution** (known issue K2).
  `PoissonSolverSpline` on a `PeriodicBasisSpline` at `Float32` was refused as "singular beyond
  the constants" from n = 512 at order 2 and from n = 1024 at order 4, because SimpleSplines'
  circulant inverse treated an eigenvalue below `n eps(T)` of the largest as zero. SimpleSplines
  0.6.2 assembles a uniform periodic basis exactly circulant and lowers that cutoff to
  `2 log₂(2n) eps(T)`, so these solvers build, and so do orders 3 to 5 at n = 2048. The solver is
  still refused at order 2 from n = 2048 and at orders 3 to 5 at n = 4096: there the smallest
  nonconstant eigenvalue is under SimpleSplines' cutoff, so in `Float32` it cannot be told from
  zero.

### Changed

- **The `SimpleSplines` floor is 0.6.2** (`[compat]` was `"0.4, 0.5, 0.6"`), for the entry above.

## [0.9.1] — 2026-12-04

### Changed

- **Compat-only bump:** Widen `SimpleSplines` `[compat]` to `"0.4, 0.5, 0.6"` (no behavioural or
  interface change; all `PoissonSolvers` spline solvers already dispatch on `AbstractBSplineBasis`
  and `TensorProductBasis`).

## [0.9.0] — 2026-12-01

### Breaking Changes

- **A periodic 1D spline solve on a non-uniform mesh deflates the constants with the mass.**
  `PoissonSolverSpline` and `HelmholtzSolverSpline` with `α == 0` on a `PeriodicBSplineBasis`
  over a non-uniform mesh now remove the mean of ``\rho`` from the right-hand side and return the
  solution with ``\int u \, dx = 0``. Before, SimpleSplines' `kernel = :project` removed the plain
  mean of the load-vector coefficients and returned coefficients with zero sum; on a non-uniform
  mesh that is neither the mean density nor a solution with zero integral. The 1D result now
  agrees with the 2D solver, whose eigendecomposition deflates with the mass. How much a solution
  changes depends on ``\rho``. Where ``\int \rho \, dx = 0``, the two deflations differ only by a
  constant, so the derivative of the solution does not change. Where the mean of ``\rho`` is not
  zero, the derivative changes as well: on 32 graded cells of degree 2 or 3,
  ``\rho(x) = 3 \sin(2\pi x / L) + \cos(4\pi x / L) + 0.7`` on a period ``L`` changes the
  solution by 2.6 % of its maximum, and ``\cos(2\pi x / L) + 0.7`` by 14 %. On a uniform mesh the
  two deflations are the same, and a solution changes only in its last bits. A uniform periodic
  `solve!` still allocates nothing.

- **`PoissonSolverSpline` and `HelmholtzSolverSpline` are one type each for every dimension.**
  They are `PoissonSolverSpline{DT, N, QT, OP}` and `HelmholtzSolverSpline{DT, N, QT, OP}`, with
  the element type first and the dimension `N` second, and both hold the fields `quadrature` and
  `operator`; `HelmholtzSolverSpline` also holds `α` and `β`. The basis sets `N`: a 1D B-spline
  basis gives `N = 1`, a `TensorProductBasis{T, 2}` gives `N = 2`. In 0.8.0,
  `PoissonSolverSpline(bx ⊗ by)` returned the separate internal type `PoissonSolverSpline2D`,
  which was not a `PoissonSolverSpline`. That type is removed, and `PoissonSolverSpline(bx ⊗ by)`
  returns a `PoissonSolverSpline{T, 2, …}`. The internal aliases `HelmholtzSolverSpline1D` and
  `HelmholtzSolverSpline2D` are removed too; none of these four names was exported. The 1D field
  `stiffness` of `PoissonSolverSpline` is now `operator`, and `HelmholtzSolverSpline{DT, QT, OP}`
  of 0.8.0 gains `N` as its second parameter. `PoissonSolverSpline{DT}` and
  `HelmholtzSolverSpline{DT}` keep their meaning, a match on the element type, so a bound such as
  `PT <: PoissonSolverSpline{T}` still works. But `PoissonSolverSpline` and
  `PoissonSolverSpline{T}` now also match the 2D solver, so a method or an `isa` check written for
  the 1D solver also accepts a 2D one. Restrict it with `PoissonSolverSpline{T, 1}` or
  `PoissonSolverSpline{<:Any, 1}`. Code that names the later parameters must insert `N`:
  `PoissonSolverSpline{DT, QT, MT}` becomes `PoissonSolverSpline{DT, 1, QT, OP}`. The old spelling
  raises no error: `QT` in second place is read as `N`, and the type matches no solver. For a 1D
  solver `p` with quadrature type `QT`, `p isa PoissonSolverSpline{Float64, QT}` is `false`, and so
  is `p isa HelmholtzSolverSpline{Float64, QT}` for a Helmholtz solver, while
  `p isa PoissonSolverSpline{Float64, 1, QT}` is `true`. The constructors, the solves and their
  results do not change.

- **The operator of a periodic 1D solver is no longer a bare SimpleSplines `MassOperator`.** On
  every periodic 1D basis, uniform or not, the `operator` field of `PoissonSolverSpline` holds the
  internal wrapper `PoissonSolvers.MassWeightedDeflation` around the `MassOperator`. In 0.8.0 the
  field, then called `stiffness`, held the `MassOperator` itself, and the parameter was bound by
  `MT <: MassOperator{DT}`; the parameter `OP` has no bound now. The `operator` field of a 1D
  `HelmholtzSolverSpline` with `α == 0` on a non-uniform periodic basis holds the same wrapper. A
  uniform periodic `HelmholtzSolverSpline` keeps its FFT operator, and with `α > 0` on a
  non-uniform periodic basis, and on a Dirichlet basis, the operator is the bare `MassOperator`.
  Code that reads the field as a `MassOperator`, or dispatches on a `MassOperator` parameter, must
  unwrap the operator or accept the wrapper.

- **The methods of the removed internal types are removed with them.** `basis`, `length`, `size`,
  `solve!` and `solve` have no methods of `PoissonSolverSpline2D`, of the 0.8.0 Helmholtz aliases
  or of the 0.8.0 `PoissonSolverSpline` signature. Each call that those methods served reaches a
  method of the unified types, with the same result. Only code that adds a method to, or
  `invoke`s, one of the old signatures must change.

### Changed

- **The README describes every backend.** It named only the 1D spectral and B-spline solvers.
  It now names the matrix-free solver, the 2D tensor-product B-spline solver and
  `HelmholtzSolverSpline` too. This closes K9 of `KNOWN_ISSUES.md`. No code changes.

## [0.8.0] — 2026-12-01

### Breaking Changes

- **SimpleSplines 0.2 and 0.3 are no longer supported** (`SimpleSplines = "0.4, 0.5"`, from
  `"0.2, 0.3, 0.4, 0.5"`), because 2D solves require `TensorProductQuadrature` and `contract`.
  An environment that pins SimpleSplines below 0.4 cannot install this version. The Julia floor
  stays at `1.12`.

- **The 1D call methods of `Potential` are restricted to a vector coefficient type.** `p(x)`,
  `p(x, d)`, `p(xs)` and `p(xs, d)` are now methods of
  `Potential{PT, ST, <:AbstractVector}`, because the third type parameter widens from
  `<: AbstractVector` to `<: AbstractArray`. Every `Potential` of 0.7 has a vector there, so a
  call on a 1D potential behaves as before. Code that names the old signatures, for example to
  add or `invoke` a method, must name the new ones.

### New Features

- **2D tensor-product B-spline Poisson solver.** `PoissonSolverSpline` and `PoissonSolver` now
  accept a 2D `SimpleSplines.TensorProductBasis{T, 2}`, inverting
  ``\mathbb{K} = \mathrm{kron}(M_2, K_1) + \mathrm{kron}(K_2, M_1)`` directly by 2D `rfft` when
  both axes are uniform periodic and by 1D generalised eigendecomposition otherwise. Both
  `AbstractMatrix` buffers of `size(basis)` and flat column-major (axis-1-fastest)
  `AbstractVector` buffers of length `nbasis(basis)` are accepted with zero allocations and
  aliasing safety (`out === rhs`). Periodic × periodic bases deflate the constant mode `(1, 1)`;
  singular non-periodic combinations where both axes reproduce constants throw `ArgumentError`.

- **1D and 2D B-spline Helmholtz solver `HelmholtzSolverSpline(basis, α, β)`.** Exported solver
  for ``(\alpha \mathbb{M} + \beta \mathbb{K}) \hat{u} = r`` on 1D `AbstractBSplineBasis` and
  2D `TensorProductBasis{T, 2}` for finite non-negative `α` and `β` not both zero. When `α > 0`,
  all boundary conditions (`Periodic`, `Dirichlet`, `Free`, `Neumann`, and all 2D combinations)
  are accepted without constant-mode deflation; when `α == 0`, the same singularity and
  periodic-deflation rules as `PoissonSolverSpline` apply.

- **2D `Potential` support.** `Potential` widens its coefficient storage to `CT <: AbstractArray`
  so 2D `TensorProductBasis` potentials store `Matrix{T}` coefficients shared with
  `SimpleSplines.Spline(basis, coeffs)` and support zero-allocation in-place `update!` from
  matrices or flat vectors, plus callable evaluation `p(x, y)`, `p((x, y))`,
  `p(x, y, (dx, dy))`, and `p((x, y), (dx, dy))` with zero method ambiguities against 1D
  `p(x, d)`.

## [0.7.1] — 2026-11-25

### Changed

- **SimpleSplines 0.5 is supported alongside 0.2, 0.3 and 0.4.** Compat only:
  `SimpleSplines = "0.2, 0.3, 0.4, 0.5"`. No name or method of PoissonSolvers changes.
  SimpleSplines 0.5 throws an `ArgumentError` for a mesh that 0.4 built silently and wrong: an
  overflowing domain length, or breakpoints that are not finite and strictly increasing. It also
  fixes the derivatives of a periodic basis at the seam for `ForwardDiff.Dual` arguments, and the
  double count just below the right end of the domain in a periodic evaluation. A periodic spline
  solution reaches the `ForwardDiff.Dual` fix through the `Spline` it is. Its evaluation does not
  reach the double count, which was in the evaluation of one basis function at a time.

## [0.7.0] — 2026-11-14

### Breaking Changes

- **Julia 1.12 is the floor** (`[compat] julia = "1.12"`, from 1.10). A breaking change under
  this package's pre-1.0 convention: a caller on Julia 1.10 or 1.11 can no longer install this
  version. No code in `src/` or `test/` branched on the Julia version, so no workaround is
  deleted. The `Float32` accuracy bound in `test/matrixfree.jl` is re-measured on 1.12.7 and
  stays at `4.4e-6`; its entry below gives the figures.

### Changed

- CI uploads coverage from the `Julia 1 - ubuntu-latest` job instead of `Julia min`, and a test
  job saves the Julia cache only when it succeeds.
- The test suite follows the layout of the other JuliaGNI packages. `test/runtests.jl` holds one
  `core` group of `@safetestset` lines. Each test file mirrors the source file it tests:
  `test/poisson_fft.jl`, `test/poisson_spline.jl`, `test/matrixfree.jl` and `test/potential.jl`.
  The Aqua checks are in `test/quality/aqua.jl`. The FFTA test of 0.6.1 is
  `test/integration/ffta.jl` and runs last in `core`, so that no other file runs beside it.
- The test dependencies are in `test/Project.toml`. Aqua, SafeTestsets and Test move there from
  `[extras]` and `[targets]` of `Project.toml`, with their bounds. LinearAlgebra and SimpleSplines
  are listed there too, with no `[compat]` entry: both are dependencies of the package, and
  `Project.toml` bounds them. Random is a new test dependency: the three test files that draw
  random numbers seed the RNG.
- `test/quality/jet.jl` runs JET's `report_opt` on the functions that the tests assert with
  `@allocated`: `solve!` of the FFT, spline and matrix-free solvers, and the `Potential` functor
  at `Float64` and `Float32`. It is in the `core` group, after the Aqua checks, and runs only
  where JET works on the running Julia. JET is a new test dependency, bounded to
  `JET = "0.10, 0.11, 0.12, 0.13"` in `test/Project.toml`. JET 0.10.0 is the first release
  for Julia 1.12, and the tests pass with it at the lower bounds of every other dependency.
- The FFTW lower bound rises from 1.0.0 to 1.3.1: `FFTW = "1.3.1"`. FFTW 1.0.0 to 1.3.0 never
  installed together with SimpleSplines. Those versions bound AbstractFFTs to 0.3–0.5, and every
  SimpleSplines version needs a ContinuumArrays release that requires AbstractFFTs 1. FFTW 1.3.1
  is the first version that accepts AbstractFFTs 1. The upper bound is unchanged, so this changes
  nothing for an install that resolved before.
- The Aqua lower bound in `test/Project.toml` rises from 0.8.0 to 0.8.14: `Aqua = "0.8.14"`.
  Before 0.8.14, the piracy check reads `Core.TypeName.mt` or `Core.GlobalMethods`, and Julia
  1.12 has neither: `Aqua.test_all` stops with a `FieldError`. Aqua 0.8.14 reads
  `Core.methodtable`. At 0.8.0, the ambiguity check also fails on Julia 1.12; at 0.8.14, all
  11 Aqua checks pass.
- The one `Float32` accuracy bound in `test/matrixfree.jl` is `4.4e-6`, tightened from `1e-3`:
  2.6 times the measured `Float32` error of that grid (n = 256, fourth order), which is 1.6735e-6
  on Julia 1.12.7 on `aarch64`. It is above the `Float64` truncation error on the same grid
  (2.1e-8).
- `test/verification/tight_solves.jl` is new and runs in the `core` group. Unlike the files above, it
  mirrors no source file. It bounds the normwise backward error of the discrete equation,
  `‖b − Aφ‖∞ / (‖A‖∞‖φ‖∞ + ‖b‖∞)`, evaluated in `widen(T)`, by `16·eps(T)`. It covers the FFT,
  matrix-free (orders 2 and 4), and periodic and Dirichlet spline (orders 2 to 5) backends, in
  `Float32` and `Float64`, at three scales of the right-hand side, with the right-hand side given as
  a vector and as a view. It also checks the element-type conversion on each backend.
- `test/quality/jet.jl` also gets `report_opt` lines for the `Float32` and the unit-stride-view
  right-hand sides that `tight_solves.jl` solves.
- The `Float32` periodic spline known issue, K2 in `KNOWN_ISSUES.md`, is narrowed: a `Float32`
  periodic spline builds at n = 256 for orders 2 to 5, and is still rejected at n = 512 (order 2)
  and n = 1024 (order 4). K2 stays in the file, as an upstream issue.
- More methods of `Potential` and of the grid solution are asserted allocation-free and
  type-stable, in `Float32` and `Float64`: `update!(p, rhs)` with a right-hand side vector on an
  `FFTWBasis`, a `FiniteDifferenceBasis`, and a periodic and a Dirichlet spline basis; `p(x, 1)`
  and `derivative(p, 1)(x)` on an `FFTWBasis`; an `FFTWDerivative` at a point; and `p(x)` on a
  `FiniteDifferenceBasis`. On a spline basis, `p(x)`, `p(x, 1)` and `derivative(p, 1)(x)` are
  asserted type-stable only: the SimpleSplines `Spline` they evaluate allocates per call (K1).
  Each assertion of zero bytes, those of `solve!` and of `p(x)` on an `FFTWBasis` at `Float64`
  included, reads through a function barrier after a warm call, beside a control that shows the
  barrier sees an allocation. Each is skipped under coverage instrumentation only, so CI, which
  forces `--check-bounds=yes`, runs it: every asserted call reads 0 bytes with and without that
  flag on Julia 1.12.7 and 1.13.3. No source file changes.

### Bug Fixes

- **`solve!` checks its lengths on every backend.** A wrong-length right-hand side or result throws
  the same `DimensionMismatch` everywhere, naming the solver's length and the two it was given.
  The FFT backend let FFTW raise a wrong-plan `ArgumentError`; the spline and matrix-free backends
  already threw the `DimensionMismatch`.

- **A solve of a function reduces its samples to the solver's element type.** Each backend's
  `discretise` hook, the one `solve!` and `solve` path that every backend shares, converts the
  samples of a function right-hand side to the solver's element type, whatever the function
  returns. A `Float32` solve of a function whose values are `Float64` no longer throws a
  `MethodError` on the FFT backend or on a periodic spline, and no longer returns a `Float64`
  coefficient vector on the matrix-free and Dirichlet spline backends. On every backend,
  `eltype(solve(p, f)) === eltype(p)`, and `solve(p, f)` equals the solve of the same samples
  converted to `eltype(p)` by the caller. `Base.eltype` is defined for a `PoissonSolver` and returns
  its element type; the `discretise` docstring states the contract.

- **A preallocated function solve no longer dispatches at run time.** `solve!(φ, p, f)` now
  specialises on `f`. Its right-hand side was declared `Base.Callable` rather than as a type
  parameter. Julia's specialisation heuristic does not specialise a method on an argument declared
  with such a type when the method only passes it on to another function without calling it. So the
  method was not specialised on `f`, and every call paid a runtime dispatch of `discretise` before
  the solve began. The right-hand side is now a type parameter, `rhs::F where {F <: Base.Callable}`,
  which forces the specialisation, so the reduction of `f` is compiled into the call that asked for
  it: a preallocated function solve allocates only the samples.

- **The matrix-free solver's `Float32` accuracy no longer depends on bounds checking.** Its two
  reductions now sum with a compensated (Neumaier) sum, `_sum`, instead of `sum`, and `solve!`
  projects the constant mode out of the solution it returns, using the same sum, just before its one
  `return`. Before, the same n = 256 solve gave an error of 9.2580e-5 on Julia 1.10.12 and 1.4241e-4
  on 1.13.1 under `--check-bounds=yes`, against 2.15e-6 without the flag, so the same call returned
  a different `Float32` answer depending on how Julia was started. The error is now the same whether
  or not the run forces bounds checking. The `Float64` solution changes in its last bits; its n = 256
  error stays at 2.053e-8.

## [0.6.2] — 2026-11-02

A compat release of 0.6.1, released from the branch `release-0.6`.

### Changed

- **SimpleSplines 0.4 is supported alongside 0.2 and 0.3.** Compat only:
  `SimpleSplines = "0.2, 0.3, 0.4"`. No name or method of PoissonSolvers changes. The breaking
  changes of SimpleSplines 0.4 reach a caller only through the `Spline` that a solution is: a
  `Float64` solution evaluated at a `Float32` point returns a `Float32` there.

## [0.6.1] — 2026-11-02

A patch release of 0.6.0 with one fix, released from the branch `release-0.6`. The changes that
`main` has made since 0.6.0, the Julia 1.12 floor among them, are not in it.

### Bug Fixes

- **`PoissonSolverFFT` builds beside FFTA.** It raised `MethodError: … plan_rfft … is ambiguous`
  whenever FFTA 0.3.2 or later was loaded beside FFTW, and with it `Potential` on an `FFTWBasis`.
  FFTA comes in with Makie, so every environment that plots with CairoMakie hit it. FFTA adds
  `plan_rfft` and `plan_brfft` methods for any real or complex array that are neither more nor
  less specific than FFTW's. The solver now calls FFTW's `plan_rfft` method by `invoke`, and takes
  the inverse plan from the forward one with `inv`, which FFTW implements for its own plans. The
  plans have the same flags as before. A periodic spline solver still fails beside FFTA with
  SimpleSplines 0.3.4; the fix for that is in SimpleSplines.

## [0.6.0] — 2026-09-23

### Breaking Changes

- **None for a caller of 0.5.** Every name and method of 0.5.0 behaves as before. The release is
  a minor bump because it adds a public solver backend and widens the SimpleSplines bound.

### New Features

- **SimpleSplines 0.3 is supported alongside 0.2.** Compat only: `SimpleSplines = "0.2, 0.3"`,
  with no code change. This lets a package that needs SimpleSplines 0.3 resolve together with
  PoissonSolvers.

- **Matrix-free solver backend `PoissonSolverMatrixFree`, selected by
  `FiniteDifferenceBasis(domain, ngrid; order = 2 | 4)`.** The solver solves
  `(-Δ + R)ϕ = (1 - R)ρ` by conjugate gradients on a uniform periodic grid,
  where `R` projects onto the constant nullspace and the periodic Laplacian is
  the central difference stencil of the given order, 2 or 4. The solver holds
  iteration buffers as fields, so `solve!` from a vector allocates zero bytes;
  given a function, it allocates the vector it samples first. Returns the
  mean-free solution, the same as `PoissonSolverFFT`. The iteration stops once
  the residual norm falls to `reltol` times that of `(1 - R)ρ`, and throws
  `ErrorException` if `maxiter` iterations do not reach it; `solve!` throws
  `DimensionMismatch` on a vector of the wrong length. `FiniteDifferenceBasis`
  and `PoissonSolverMatrixFree` are exported.

- **The fourth-order stencil differs from the ReducedBasisMethods copy it
  derives from** (`ReducedBasisMethods/src/gridbased/poisson.jl`). That copy
  uses (5, −32, 54, −32, 5)/12h², which is second order (measured error on
  sin(2πx): 1.97, 0.503, 0.127, 0.0317 at n = 16, 32, 64, 128); PoissonSolvers
  uses the fourth-order (−1, 16, −30, 16, −1)/12h².

## [0.5.0] — 2026-09-14

### Breaking Changes

- **`PoissonSolverSpline` no longer regularises the periodic stiffness matrix by a rank-one
  shift.** Constants lie in the kernel of the periodic stiffness matrix, so it is singular. The
  solver now asks `SimpleSplines` for the deflated solve directly, with
  `mass_operator(stiffness_matrix(q), b; kernel = :project)`, which needs `SimpleSplines 0.2`.
  The answers are unchanged: the deflated solve reproduces the shifted one to round-off and
  still returns the mean-free solution. What changes is the cost and the condition number.

  The rank-one shift was a scalar added to every entry, which made a banded assembly
  structurally full. At degree 4 on 2048 cells the shifted matrix alone measured
  **67 125 416 B**, and a whole `PoissonSolverSpline` **72 551 536 B**. The same solver now
  measures **5 426 160 B**, thirteen times smaller, and what it holds is the sparse assembly:
  18 432 stored entries rather than 4 194 304. Construction was O(N²) in both time and storage
  where the assembly itself is O(N).

  The shift also chose a scale it had no basis for: `inv(N)` is an absolute constant while the
  spectrum of the stiffness matrix scales with the mesh. On a domain of length 2π·10⁻³ that
  raised the condition number of the shifted matrix by a factor of 98 over the mean-free
  spectrum. The deflation works on the mean-free subspace itself and has no such scale. This
  is the same choice `PoissonSolverFFT` already makes, where the `k = 0` factor is zero rather
  than `1/k²`.

  The claims above are established by `scripts/verify_kernel_projection.jl`, which is new on
  this branch and checks the deflation against the shift on both representations.

  This resolves the *Open Issues* entry **A periodic spline solver stores an ``n \times n``
  matrix**, filed upstream as
  [SimpleSplines.jl#10](https://github.com/JuliaDEC/SimpleSplines.jl/issues/10). The entry is
  dropped from that section below.

- **`PoissonSolvers.regularise` and `PoissonSolvers.meanfree!` are removed.** Both were internal
  and unexported.

- **`solve!` checks the lengths it was given**, and says how many degrees of freedom the solver
  has when they disagree. The shift's broadcast used to raise that `DimensionMismatch` as a side
  effect, so one corner changes: a result vector of the wrong length, with a right-hand side of
  the right one, used to reach the planned transforms as `ArgumentError: FFTW plan applied to
  wrong-size output`. It is a `DimensionMismatch` now, like every other mismatch.

- **`SimpleSplines` moves from `"0.1"` to `"0.2"`**, for the `kernel` keyword.

## [0.4.0] — 2026-09-14

### New Features

- **`DirichletBasisSpline(domain, order, ncells)` is a new backend** for non-singular solves of
  ``-\phi'' = \rho`` with homogeneous Dirichlet boundaries. The basis is recombined so every basis
  function vanishes at both ends, and the boundary condition holds exactly rather than
  approximately. Measured convergence is at the order of the basis (rate 3.0 for order 3, 5.0 for
  order 5), same as the periodic solver.

- **Aqua.jl is now part of the test suite**, guarding against type piracy, undefined exports, stale
  dependencies and the other faults a behaviour-only suite cannot see. The suite grew from about
  20 assertions to 173, adding `update!`, `rhs`, in-place `solve!`, derivative evaluation, the
  zero-source `Potential` constructor, convergence rates, order-vs-degree checks, error paths, and
  type-stability and allocation gates.

### Bug Fixes

- **The undefined export `PeriodicBasisFFT` is removed.** The name was exported but never defined,
  so every use of it raised `UndefVarError` — the fault Aqua's `undefined_exports` now guards
  against. The defined name was `PeriodicBasisFFTW`, an unexported alias, and it is removed with
  it. `FFTWBasis` is the grid basis constructor, exported and documented.

- **Derivative evaluation no longer rebuilds the basis on every call.** It was reconstructing the
  entire spline basis and coefficient vector for every evaluation (from BSplineKit's `Derivative(1)
  * spline`). Now it is a stateless lookup, which is visible to downstream code because the
  evaluation happens once per particle per stage.

- **`solve!` from a vector is now allocation-free on all backends.** The spline solver was
  rebuilding an FFT factorization on every call, and the grid solver was rebuilding FFT plans and
  three temporary arrays. Transforms and factorizations are now constructed once when the solver
  is built. Measured: `solve!` and `update!` allocate 0 bytes on the periodic spline, Dirichlet
  spline and grid backends alike. Solving with a *function* still allocates the right-hand side it
  samples first — 2080 B on the periodic spline, 2832 B on the Dirichlet one and 704 B on the grid
  at the sizes measured. Fill `rhs(p)` and call `update!(p)` where that matters.

  The scratch that buys this lives in the solver, so **a solver is not reentrant**: two tasks must
  not call `solve!` on one solver, even with distinct result vectors. Give each task its own
  solver. Both solver docstrings say so. Previously every call allocated its own scratch, so this
  is a new constraint rather than one that was always there unstated.

- **`Potential(basis)` no longer forces `Float64`.** The zero right-hand side of the
  single-argument constructor was built as `zeros(ndofs(b))` whatever the basis was, and the two
  backends failed differently. On a `Float32` grid basis it reached the transform as a
  `Vector{Float64}` and threw a `MethodError` from `mul!`. On a `Float32` spline basis it
  constructed without complaint and computed the whole potential at `Float64` — the quieter fault
  and the worse one, since nothing said the requested precision had been discarded. The right-hand
  side now follows `eltype(basis)`, and `Base.eltype` is defined on `FFTWBasis` — it fell back to
  `Any` before, while the SimpleSplines bases already answered it.

- **The regularising shift keeps the element type of the stiffness matrix.** Written as
  `inv(size(S, 1))` the shift was a `Float64` scalar, so it promoted a `Float32` matrix and with it
  the mass operator, which then missed the `MassOperator{DT}` bound on the solver field. No caller
  can reach this today, because a `Float32` periodic basis fails earlier — see `## Open Issues` —
  but the arithmetic is now right whatever the precision.

- **The grid solver's constant mode no longer divides by zero.** The k = 0 Fourier coefficient was
  computed by dividing by zero and then overwritten; the symbol now carries an exact zero there.

- **`FastGaussQuadrature` was a declared dependency that no code used**, and is removed. Aqua's
  `stale_deps` did not catch it and could not have: it was also a transitive dependency of
  BSplineKit, so it was present in the loaded closure and looked used. Dropping BSplineKit is what
  makes it visible.

### Breaking Changes

- **The B-spline backend now uses SimpleSplines.jl instead of BSplineKit.jl**, and the associated
  dependencies are gone from `[deps]`: BSplineKit, ToeplitzMatrices, SparseArrays and
  FastGaussQuadrature. SimpleSplines 0.1 is added. The Julia floor remains 1.10.

- **Spline solvers are renamed** to describe the method rather than the library: `PeriodicBasisBSplineKit`
  → `PeriodicBasisSpline`, and `PoissonSolverBSplineKit` → `PoissonSolverSpline`. Grid solvers are
  unchanged.

- **The derivative API matches SimpleSplines' spelling.** `p(x, Derivative(1))` becomes `p(x, 1)`,
  and `derivative(p, d)` returns a callable for broadcasting. The re-exported `BSplineKit.Derivative`
  is gone. PoissonSolvers now re-exports `basis`, `coefficients` and `derivative` from SimpleSplines,
  so a caller with `using PoissonSolvers` reaches them the same way they would reach a
  `SimpleSplines.Spline`.

- **`Potential` now has three fields** (`potential`, `solver`, `rhs`) instead of five. Access the
  basis and coefficients through the functions `basis(p)` and `coefficients(p)` rather than the
  struct fields `p.basis` and `p.coefficients`, matching SimpleSplines' idiom. Both were already
  stored inside the solution, so this is renaming access rather than adding storage.

- **`Potential`'s first type parameter is now the solution type, not the basis type.** A method
  dispatching on `Potential{<:SomeBasis}` no longer matches, and because it simply stops being
  called rather than erroring, it fails silently. Dispatch on the solution or on `Potential`
  itself instead.

- **`evalsolution` is removed.** Build a `Spline(basis, coeffs)` from the components or use the
  `Potential` functor.

- **A non-periodic basis without a boundary condition now fails loudly.** The branch that took one
  left two struct fields undefined and could not have worked. `PoissonSolverSpline` now checks the
  basis during construction and raises an `ArgumentError` naming the cause: a basis that represents
  the constants — the clamped basis, a Neumann recombination — has a singular stiffness matrix,
  because ``-\phi'' = \rho`` does not determine a constant. Only the periodic basis, whose constant
  mode the solver shifts out, and the Dirichlet basis, which has none, are accepted.

- **Minimum Julia is now 1.10**, raised from the declared 1.8. 1.10 is the LTS and the floor
  across the whole tree; 1.8 was declared but never tested and would not resolve against the
  current dependency versions. CI now derives its lower matrix entry from this field, so a
  declared floor that nobody tests is no longer possible.
