# PoissonSolvers

[![Stable](https://img.shields.io/badge/docs-stable-blue.svg)](https://JuliaPlasma.github.io/PoissonSolvers.jl/stable/)
[![Latest](https://img.shields.io/badge/docs-latest-blue.svg)](https://JuliaPlasma.github.io/PoissonSolvers.jl/latest/)
[![Build Status](https://github.com/JuliaPlasma/PoissonSolvers.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/JuliaPlasma/PoissonSolvers.jl/actions/workflows/CI.yml?query=branch%3Amain)
[![Coverage](https://codecov.io/gh/JuliaPlasma/PoissonSolvers.jl/branch/main/graph/badge.svg)](https://codecov.io/gh/JuliaPlasma/PoissonSolvers.jl)

`PoissonSolvers.jl` solves the Poisson equation $-\Delta \phi = \rho$ in 1D and 2D and the
screened Poisson (Helmholtz) equation $(\alpha - \beta \Delta) u = f$ using B-spline Galerkin
([SimpleSplines.jl](https://github.com/JuliaDEC/SimpleSplines.jl)), 1D periodic FFT spectral, and
1D periodic matrix-free finite-difference backends. It provides a unified solver interface
(`PoissonSolver`, `solve`, `solve!`) and a stateful callable `Potential` wrapper for in-place
re-solves and derivative evaluation.

## Installation

`PoissonSolvers.jl` requires Julia 1.12 or later. Install it from the Julia REPL (include
`SimpleSplines` as well when constructing B-spline bases directly, as in the 2D and Helmholtz
examples below):

```julia
using Pkg
Pkg.add(["PoissonSolvers", "SimpleSplines"])
```

## Solvers and Backends

| Solver | Basis | Dim. | Boundary conditions | Method & evaluation |
|:-------|:------|:-----|:--------------------|:--------------------|
| `PoissonSolverFFT` | `FFTWBasis` | 1D | Periodic (uniform grid) | Spectral FFT; nearest-grid-point evaluation (`d = 0`), first-order difference over the containing cell (`d = 1`) |
| `PoissonSolverMatrixFree` | `FiniteDifferenceBasis` | 1D | Periodic (uniform grid) | 2nd/4th-order central-difference CG (`order = 2` or `4`); nearest-grid-point evaluation (`d = 0`), first-order difference over the containing cell (`d = 1`) |
| `PoissonSolverSpline` | `PeriodicBasisSpline`, `DirichletBasisSpline`, `SimpleSplines` 1D `AbstractBSplineBasis` or 2D `TensorProductBasis` | 1D, 2D | 1D: periodic or Dirichlet (`issolvable`); 2D: periodic on both axes or Dirichlet on at least one | B-spline Galerkin (1D FFT/banded/cyclic banded; 2D `rfft` or 1D generalised eigendecomposition); continuous evaluation and derivatives |
| `HelmholtzSolverSpline` | `SimpleSplines` 1D `AbstractBSplineBasis` or 2D `TensorProductBasis` | 1D, 2D | `Periodic()`, `Dirichlet()`, `Free()`, `Neumann()` for $\alpha > 0$; `issolvable` rules for $\alpha = 0$ | B-spline Galerkin for $(\alpha - \beta \Delta) u = f$ with $\alpha, \beta \ge 0$ not both zero |

- **Solver interface**: `PoissonSolver(b)` selects the Poisson solver for basis `b`. `solve(solver, rhs)`
  and `solve!(coeffs, solver, rhs)` accept either a discrete array (a vector in 1D; a matrix of
  `size(b)` or a flat column-major vector of length `nbasis(b)` in 2D) or a callable right-hand
  side. `HelmholtzSolverSpline` subtypes `PoissonSolver` and uses `solve` and `solve!` directly
  (whereas `Potential` constructs `PoissonSolver(b)`). `PoissonSolvers` extends `basis`,
  `coefficients`, and `derivative` from `SimpleSplines` on its own solver and solution types.
- **Stateful `Potential` wrapper**: `Potential` pairs a `PoissonSolver` with a shared-coefficient
  solution and a scratch right-hand side buffer (`PoissonSolvers.rhs(ϕ)`), so a changing source is
  re-solved in place through `PoissonSolvers.update!`. In-place solves (`solve!`,
  `PoissonSolvers.update!`) from a preallocated `Float32` or `Float64` array allocate nothing on
  every backend and basis; `solve` allocates a result array, and solving from a callable allocates
  the sampled right-hand side first. `PoissonSolvers.rhs(ϕ)`
  holds grid-point samples at `b.xgrid[1:(end - 1)]` for `FFTWBasis` and `FiniteDifferenceBasis`,
  and a Galerkin load array ($\int \rho \, B_i \, dx$ in 1D, or the 2D tensor-product load matrix
  of `size(b)` in 2D) for B-spline bases.
- **Public non-exported symbols**: `PoissonSolvers.update!`, `PoissonSolvers.rhs`,
  `PoissonSolvers.issolvable` (checks B-spline basis admissibility for `PoissonSolverSpline`), and
  `PoissonSolvers.SplineOperator2DEigen` (concrete 2D generalised-eigendecomposition stiffness
  inverse). `update!` is deliberately not exported because the name is a common generic.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="https://juliagni.github.io/GeometricFigures.jl/animations/poisson/poisson_solvers_dark.png">
  <source media="(prefers-color-scheme: light)" srcset="https://juliagni.github.io/GeometricFigures.jl/animations/poisson/poisson_solvers_light.png">
  <img alt="2D Periodic-by-Dirichlet B-spline Galerkin Poisson potential and electric field arrows alongside 1D convergence comparing second- and fourth-order finite differences, quadratic and quartic B-splines, and the FFT spectral solver." src="https://juliagni.github.io/GeometricFigures.jl/animations/poisson/poisson_solvers_light.png" width="100%">
</picture>

Reproduce this figure from the repository root:

```sh
julia --startup-file=no --project=scripts -e 'using Pkg; Pkg.instantiate()'
julia --startup-file=no --project=scripts scripts/readme_figures.jl --results-dir results
```

## Quick Start

### 1D Potential

```julia
using PoissonSolvers

ρ(x) = 4π^2 * sin(2π * x)

b = PeriodicBasisSpline((0.0, 1.0), 5, 32)   # order k = 5 (degree 4) on 32 cells
ϕ = Potential(b, ρ)

ϕ(0.25)       # potential ϕ(0.25)
ϕ(0.25, 1)    # first derivative ϕ'(0.25)

# Re-solve in place for a new callable source (allocates the sampled load vector)
PoissonSolvers.update!(ϕ, x -> 16π^2 * sin(4π * x))

# Fill the stored buffer of a grid potential and re-solve with zero allocations
g = FFTWBasis((0.0, 1.0), 64)
ϕg = Potential(g)
PoissonSolvers.rhs(ϕg) .= ρ.(g.xgrid[1:(end - 1)])
PoissonSolvers.update!(ϕg)
```

Use `DirichletBasisSpline` for homogeneous Dirichlet boundaries and `FiniteDifferenceBasis` for
the matrix-free conjugate-gradient solver.

### 2D Tensor-Product B-Spline Solver

```julia
using PoissonSolvers
using SimpleSplines

bx = BSplineBasis(UniformMesh(16, (0.0, 2.0)), 3, Periodic())
by = BSplineBasis(UniformMesh(16, (0.0, 1.0)), 3, Dirichlet())
B = bx ⊗ by

ϕ = Potential(B, (x, y) -> 2π^2 * sin(π * x) * sin(π * y))
ϕ(0.5, 0.5)              # evaluates ϕ(0.5, 0.5)
ϕ((0.5, 0.5), (1, 0))    # evaluates ∂x ϕ(0.5, 0.5)
```

### Screened Poisson (Helmholtz) Solver

```julia
using PoissonSolvers
using SimpleSplines

b = BSplineBasis(UniformMesh(32, (0.0, 1.0)), 3, Neumann())
solver = HelmholtzSolverSpline(b, 1.0, 0.04)

coeffs = solve(solver, x -> (1.0 + 0.04 * π^2) * cos(π * x))
u = Spline(basis(solver), coeffs)
u(0.25)

# In-place re-solve into the existing coefficient buffer
solve!(coeffs, solver, x -> (1.0 + 0.04 * 4π^2) * cos(2π * x))
u(0.25)
```

## Documentation

Full documentation, including the Overview and Library reference, is hosted online:

- [Stable documentation](https://JuliaPlasma.github.io/PoissonSolvers.jl/stable/)
- [Latest documentation](https://JuliaPlasma.github.io/PoissonSolvers.jl/latest/)

## License

`PoissonSolvers.jl` is licensed under the MIT License. See [LICENSE.md](LICENSE.md) for details.

## Contributing

Contributions are welcome. See [CONTRIBUTING.md](CONTRIBUTING.md) for git hooks.
