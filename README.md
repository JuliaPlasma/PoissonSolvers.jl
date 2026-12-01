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


## Development

### Git hooks

Two hooks live in `.githooks`. They are **not active in a fresh clone** — `core.hooksPath` is local
configuration and does not travel with a push — so enable them once per clone:

```sh
git config core.hooksPath .githooks
```

**`pre-commit`** acts on **staged `.jl` files only**, and exits immediately when a commit stages
none, so a documentation- or workflow-only commit is not slowed down by it:

- **JuliaFormatter `--check`**, honouring this repository's own `.JuliaFormatter.toml` — **blocks**
  the commit. Formatting is mechanical and always fixable.
- **`fatou lint`**, when `fatou` is installed — **advisory only**, and deliberately so: its
  `unused-import` rule does not follow `include`, so it flags the load-bearing imports of every
  module file.
- **`using <Package>`**, which catches a syntax error or a broken `include` — **blocks**.

**`pre-push`** runs the full test suite with `--check-bounds=auto`, but **only when pushing to
`main` or `master`**; a topic branch is left to CI. It prints nothing for **10–30 minutes**, which
looks exactly like a network hang and is not one. If you do interrupt it, check for an orphaned
Julia process that the killed hook left behind.

Either hook can be bypassed for a single command with `--no-verify`, for a change you know it does
not apply to:

```sh
git commit --no-verify
git push --no-verify
```

The hooks are generated from one shared copy and are byte-identical across the related
repositories, so edit them there rather than here — a local edit is silently undone by the next
install.
