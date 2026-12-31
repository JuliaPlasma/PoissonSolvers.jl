# PoissonSolvers

[![Stable](https://img.shields.io/badge/docs-stable-blue.svg)](https://JuliaPlasma.github.io/PoissonSolvers.jl/stable/)
[![Latest](https://img.shields.io/badge/docs-latest-blue.svg)](https://JuliaPlasma.github.io/PoissonSolvers.jl/latest/)
[![Build Status](https://github.com/JuliaPlasma/PoissonSolvers.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/JuliaPlasma/PoissonSolvers.jl/actions/workflows/CI.yml?query=branch%3Amain)
[![Coverage](https://codecov.io/gh/JuliaPlasma/PoissonSolvers.jl/branch/main/graph/badge.svg)](https://codecov.io/gh/JuliaPlasma/PoissonSolvers.jl)

Solvers for the Poisson equation `-Δϕ = ρ` in one and two dimensions, with these backends:

- **a spectral solver** on a uniform periodic 1D grid, which diagonalises the Laplacian by FFT and
  evaluates the solution at the nearest grid point;
- **a matrix-free solver** on the same grid, which applies a central difference stencil of order 2
  or 4 by conjugate gradients;
- **a B-spline Galerkin solver** on the bases of
  [SimpleSplines](https://github.com/JuliaDEC/SimpleSplines.jl), of any order, which converges at
  the order of the basis and evaluates wherever it is asked. In 1D it takes a periodic or a
  homogeneous-Dirichlet basis; in 2D a tensor-product basis `bx ⊗ by`, periodic on both axes or
  Dirichlet on at least one.

`HelmholtzSolverSpline` solves the screened Poisson (Helmholtz) problem `(α - βΔ)u = f` on the same
1D and 2D B-spline bases, and with `α > 0` on every boundary condition, `Free()` and `Neumann()`
included.

A `Potential` pairs a solution with the solver that produced it, so a changing source is re-solved
in place. A solve from a preallocated array allocates nothing, on every backend and basis except a
periodic 1D B-spline basis on a non-uniform mesh. A solve from a function allocates the right-hand
side it samples first.

```julia
using PoissonSolvers

ρ(x) = 4π^2 * sin(2π * x)

b = PeriodicBasisSpline((0.0, 1.0), 5, 32)   # order k = 5, i.e. degree 4, on 32 cells
ϕ = Potential(b, ρ)

ϕ(0.25)         # the potential
ϕ(0.25, 1)      # its first derivative

PoissonSolvers.update!(ϕ, ρ)   # re-solve for a new source, sampling ρ into a fresh vector

PoissonSolvers.rhs(ϕ) .= …     # or fill the buffer the potential already holds,
PoissonSolvers.update!(ϕ)      # and re-solve with no allocation at all
```

`update!` is deliberately not exported: the name is a common generic, and a caller that has
another one in scope should not have to disambiguate.

Use `DirichletBasisSpline` where the problem is not periodic, `FFTWBasis` for the spectral grid
solver, and `FiniteDifferenceBasis` for the matrix-free one. The documentation shows the 2D and
Helmholtz solvers.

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

## Contributing

Contributions are welcome. See [CONTRIBUTING.md](CONTRIBUTING.md) for git hooks.
