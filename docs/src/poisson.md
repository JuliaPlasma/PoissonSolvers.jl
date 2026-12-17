```@meta
CurrentModule = PoissonSolvers
```

# Poisson Solvers

Solve
```math
- \Delta \phi = f
```
in one dimension (with a spectral or matrix-free finite-difference solver on a uniform periodic
grid, or with a B-spline Galerkin solver), or in two dimensions on a tensor-product B-spline
basis, as well as the 1D and 2D screened Poisson / Helmholtz problem
``(\alpha - \beta \Delta) u = f`` via [`HelmholtzSolverSpline`](@ref). A [`Potential`](@ref)
pairs the solution with the solver that produced it, so that it can be re-solved in place as the
source changes.

Evaluate a 1D potential with `p(x)` and its `d`-th derivative with `p(x, d)`. Evaluate a 2D
potential with `p(x, y)` or `p((x, y))`, and partial derivatives with `p(x, y, (dx, dy))` or
`p((x, y), (dx, dy))`.

```@example 1
using Plots
using PoissonSolvers

sol(x) = sin(2π * x)
der(x) = 2π * cos(2π * x)
rhs(x) = 4π^2 * sin(2π * x)

domain = (0.0, 1.0)

x = LinRange(domain[begin], domain[end], 200)
```

## FFT Solver

The grid solver is spectral in the coefficients, but evaluates at the nearest grid point, so the
plotted curve is a staircase of width `Δx`.

```@example 1
b = FFTWBasis(domain, 64)
p = Potential(b, rhs)
```

```@example 1
plot(xlabel = "x", ylabel = "ϕ(x)")
plot!(x, p.(x); xlims = domain, label = "Solution")
plot!(x, sol.(x); xlims = domain, label = "Reference")
```

## Matrix-Free Solver

The matrix-free solver uses the same grid, and applies a central difference stencil of order 2 or
4 by conjugate gradients rather than a transform. Its solution evaluates like the FFT solver's.

```@example 1
b = FiniteDifferenceBasis(domain, 64; order = 4)
p = Potential(b, rhs)
```

```@example 1
plot(xlabel = "x", ylabel = "ϕ(x)")
plot!(x, p.(x); xlims = domain, label = "Solution")
plot!(x, sol.(x); xlims = domain, label = "Reference")
```

## Periodic B-Spline Solver

A spline of order ``k`` converges at order ``k``, and evaluates wherever it is asked.

```@example 1
b = PeriodicBasisSpline(domain, 5, 32)
p = Potential(b, rhs)
```

```@example 1
plot(xlabel = "x", ylabel = "ϕ(x)")
plot!(x, p.(x); xlims = domain, label = "Solution")
plot!(x, sol.(x); xlims = domain, label = "Reference")
```

```@example 1
plot(xlabel = "x", ylabel = "ϕ'(x)")
plot!(x, p.(x, 1); xlims = domain, label = "Derivative")
plot!(x, der.(x); xlims = domain, label = "Reference")
```

## Dirichlet B-Spline Solver

A periodic basis needs a periodic problem. For a source that does not repeat, use a basis
recombined to vanish at both ends, which solves the same equation with ``\phi(a) = \phi(b) = 0``.

```@example 1
dsol(x) = sin(π * x)
drhs(x) = π^2 * sin(π * x)

b = DirichletBasisSpline(domain, 5, 32)
p = Potential(b, drhs)
```

```@example 1
plot(xlabel = "x", ylabel = "ϕ(x)")
plot!(x, p.(x); xlims = domain, label = "Solution")
plot!(x, dsol.(x); xlims = domain, label = "Reference")
```

The boundary condition is built into the basis rather than imposed on the solution, so it holds
exactly:

```@example 1
p(domain[begin]), p(domain[end])
```

## 2D Tensor-Product B-Spline Solver

Pass a 2D `SimpleSplines.TensorProductBasis{T, 2}` to [`PoissonSolverSpline`](@ref) or
[`Potential`](@ref) to solve ``-\Delta \phi = \rho`` in two dimensions. When both axes are uniform
periodic of element type `Float32` or `Float64`, the discrete stiffness system is inverted directly
by 2D `rfft`; on all other combinations (Dirichlet, mixed periodic–Dirichlet, Neumann–Dirichlet,
graded meshes, or another element type), it is inverted by 1D generalised eigendecomposition along
each axis. That path needs `LinearAlgebra.eigen` for the element type: a `BigFloat` basis raises a
`MethodError`, and a `Float16` basis gets its eigenbasis computed in `Float32` and rounded (K11 in
the package's `KNOWN_ISSUES.md`).

Both `AbstractMatrix` buffers of `size(basis)` and flat column-major (axis-1-fastest)
`AbstractVector` buffers of length `nbasis(basis)` are accepted by [`solve!`](@ref) and
[`update!`](@ref) with zero allocations on preallocated arrays.

```julia
using PoissonSolvers
using SimpleSplines

bx = BSplineBasis(UniformMesh(16, (0.0, 2.0)), 3, Periodic())
by = BSplineBasis(UniformMesh(16, (0.0, 1.0)), 3, Dirichlet())
B = bx ⊗ by

p = Potential(B, (x, y) -> (π^2 + π^2) * sin(π * x) * sin(π * y))
p(0.5, 0.5)              # evaluates ϕ(0.5, 0.5)
p((0.5, 0.5), (1, 0))    # evaluates ∂x ϕ(0.5, 0.5)
```

## Helmholtz B-Spline Solver

[`HelmholtzSolverSpline`](@ref) solves ``(\alpha \mathbb{M} + \beta \mathbb{K}) \hat{u} = r`` on
1D `AbstractBSplineBasis` and 2D `TensorProductBasis{T, 2}` bases for finite non-negative `α` and
`β` not both zero. When `β > 0`, the stiffness term needs an ``H^1``-conforming basis, so a basis
with degree 0 on any axis is rejected; with `β == 0` it is accepted. When `α > 0`, the operator is
strictly positive definite and accepts all boundary conditions (`Periodic()`, `Dirichlet()`,
`Free()`, and `Neumann()`) without constant-mode deflation; when `α == 0`, the same singularity
and periodic-deflation rules as [`PoissonSolverSpline`](@ref) apply.

```@example 1
h = HelmholtzSolverSpline(PeriodicBasisSpline(domain, 5, 32), 1.0, 0.04)
u = solve(h, x -> (1.0 + 0.04 * 4π^2) * sin(2π * x))
PoissonSolvers.PoissonSolution(basis(h), u)(0.25)
```
