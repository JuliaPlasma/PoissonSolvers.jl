function _validate_helmholtz_params(::Type{DT}, α::Real, β::Real) where {DT}
    α_dt, β_dt = DT(α), DT(β)
    (α >= 0 && β >= 0 && isfinite(α_dt) && isfinite(β_dt) && (α_dt > 0 || β_dt > 0)) ||
        throw(ArgumentError("HelmholtzSolverSpline requires finite non-negative α and β in " *
                            "$DT, not both zero; got α = $α, β = $β"))
    return α_dt, β_dt
end

# 1D uniform periodic operator, inverted by rfft. The stiffness factor of the constant mode is
# set to its exact value, zero, so with `α > 0` that mode keeps the eigenvalue
# `α * mhat[1] > 0` however small `α / β` is; SimpleSplines' circulant inverse treats an
# eigenvalue below its relative cutoff as zero and would reject it. With `α == 0` the constant
# mode is the kernel and is deflated, which is the projection `kernel = :project` makes.
# Holds transform and real-space scratch buffers, so solves are allocation-free and not reentrant.
struct SplineOperator1DFFT{DT, PT, IT}
    plan::PT
    iplan::IT
    inv_eig::Vector{DT}
    buf::Vector{Complex{DT}}
    work::Vector{DT}
end

function _build_helmholtz_operator_1d_fft(q::SplineQuadrature{DT}, α::DT, β::DT) where {DT}
    n = nbasis(basis(q))
    flags = FFTW.ESTIMATE | FFTW.UNALIGNED
    # `invoke` and `inv(plan)` as in `_build_spline_operator_2d`, for the same reason.
    plan = invoke(
        plan_rfft, Tuple{StridedArray{DT}, Any}, Vector{DT}(undef, n), (1,); flags)
    iplan = inv(plan)
    mhat = real.(plan * Vector{DT}(mass_matrix(q)[:, 1]))
    khat = real.(plan * Vector{DT}(stiffness_matrix(q)[:, 1]))
    khat[1] = zero(DT)
    inv_eig = inv.(α .* mhat .+ β .* khat)
    iszero(α) && (inv_eig[1] = zero(DT))
    buf = Vector{Complex{DT}}(undef, length(inv_eig))
    work = Vector{DT}(undef, n)
    return SplineOperator1DFFT{DT, typeof(plan), typeof(iplan)}(
        plan, iplan, inv_eig, buf, work)
end

function _apply_operator_1d!(out::AbstractVector, op::SplineOperator1DFFT{DT},
        rhs::AbstractVector) where {DT}
    rhs_vec = rhs isa Vector{DT} ? rhs : copyto!(op.work, rhs)
    mul!(op.buf, op.plan, rhs_vec)
    op.buf .*= op.inv_eig
    if out isa Vector{DT}
        mul!(out, op.iplan, op.buf)
    else
        mul!(op.work, op.iplan, op.buf)
        copyto!(out, op.work)
    end
    return out
end

@doc raw"""
    HelmholtzSolverSpline{DT, N, QT, OP}

A B-spline Galerkin solver for the screened Poisson / Helmholtz equation with element type `DT`,
in `N` dimensions. It has the layout of [`PoissonSolverSpline`](@ref), the quadrature `QT` and
the operator `OP`, and also holds `α` and `β`. Build it from a basis, which sets `N`.
"""
struct HelmholtzSolverSpline{
    DT, N, QT <: Union{SplineQuadrature{DT}, TensorProductQuadrature{DT, N}}, OP} <:
       PoissonSolver{DT}
    quadrature::QT
    operator::OP
    α::DT
    β::DT

    # As for `PoissonSolverSpline`: no default outer constructor, and a 1D quadrature only with
    # `N = 1`.
    function HelmholtzSolverSpline{DT, N, QT, OP}(
            quadrature, operator, α, β) where {DT, N, QT, OP}
        QT <: TensorProductQuadrature || N == 1 ||
            throw(ArgumentError("a SplineQuadrature makes a 1D solver; got N = $N"))
        return new{DT, N, QT, OP}(quadrature, operator, α, β)
    end
end

@doc raw"""
    HelmholtzSolverSpline(basis::AbstractBSplineBasis, α, β)

A 1D B-spline Galerkin solver for the screened Poisson / Helmholtz equation

```math
(\alpha \mathbb{M} + \beta \mathbb{K}) \hat{u} = r
```

on `basis`, with `α` and `β` converted to `eltype(basis)`.

`α` and `β` must be finite, non-negative, and not both zero in that type; a value that rounds to
zero there counts as zero. When `β > 0`, the stiffness term needs an ``H^1``-conforming basis, so a
basis of degree 0 (order 1) is rejected with an `ArgumentError`; with `β == 0` the solver is the
``L^2`` projection scaled by `1 / α` and accepts it. When `α > 0`, the operator is strictly
positive definite, so every boundary condition (`Periodic()`, `Dirichlet()`, `Free()`,
`Neumann()`) is accepted without constant-mode deflation. When `α == 0`, the same singularity and
periodic-deflation rules as [`PoissonSolverSpline`](@ref) apply.

A uniform periodic basis is inverted by `rfft`, with the constant mode's stiffness factor set to
zero, so a small `α / β > 0` keeps its positive constant mode. Every other basis goes through the
factorisation `SimpleSplines` chooses for it. [`solve!`](@ref) allocates zero bytes on
preallocated vectors for uniform periodic and bounded bases. Because the solver holds internal
scratch buffers, it is not reentrant across tasks: give each task its own solver.
"""
function HelmholtzSolverSpline(b::AbstractBSplineBasis{DT}, α::Real, β::Real) where {DT}
    α_dt, β_dt = _validate_helmholtz_params(DT, α, β)
    iszero(β_dt) || _isconforming(b) || _throw_degree_zero()
    if iszero(α_dt)
        checkbasis(b)
        kernel = kernelmode(b)
    else
        kernel = :reject
    end
    q = SplineQuadrature(b)
    if _is_uniform_periodic(b)
        op_fft = _build_helmholtz_operator_1d_fft(q, α_dt, β_dt)
        return HelmholtzSolverSpline{DT, 1, typeof(q), typeof(op_fft)}(q, op_fft, α_dt, β_dt)
    end
    A = if iszero(α_dt)
        β_dt * stiffness_matrix(q)
    elseif iszero(β_dt)
        α_dt * mass_matrix(q)
    else
        α_dt * mass_matrix(q) + β_dt * stiffness_matrix(q)
    end
    op = _operator_1d(A, b, q, kernel)
    return HelmholtzSolverSpline{DT, 1, typeof(q), typeof(op)}(q, op, α_dt, β_dt)
end

@doc raw"""
    HelmholtzSolverSpline(basis::TensorProductBasis{DT, 2}, α, β)

A 2D tensor-product B-spline Galerkin solver for the screened Poisson / Helmholtz equation
``(\alpha \mathbb{M} + \beta \mathbb{K}) \hat{u} = r`` on `basis`, with `α` and `β` converted
to `DT`.

`α` and `β` must be finite, non-negative, and not both zero in `DT`; a value that rounds to zero
there counts as zero. When `β > 0`, a basis with degree 0 on either axis is rejected with an
`ArgumentError`, since it is not ``H^1``-conforming; with `β == 0` it is accepted. When `α > 0`,
every combination of boundary conditions is accepted without constant-mode deflation. When
`α == 0`, the same singularity and periodic-deflation rules as the 2D
[`PoissonSolverSpline`](@ref) apply.

When both axes are uniform periodic, the operator is inverted by 2D `rfft`; every other
combination goes through 1D generalised eigendecomposition along each axis. [`solve!`](@ref)
accepts both `AbstractMatrix` buffers of `size(basis)` and flat column-major `AbstractVector`
buffers of length `nbasis(basis)`, and allocates zero bytes on preallocated arrays. Because the
solver holds internal scratch buffers, it is not reentrant across tasks: give each task its own
solver. A function right-hand side is called as `f(x, y)` when that method exists, `f((x, y))`
otherwise.
"""
function HelmholtzSolverSpline(b::TensorProductBasis{DT, 2}, α::Real, β::Real) where {DT}
    α_dt, β_dt = _validate_helmholtz_params(DT, α, β)
    iszero(β_dt) || _isconforming(b) || _throw_degree_zero()
    deflate = iszero(α_dt) ? _checkbasis2d(b) : false
    q = TensorProductQuadrature(b)
    op = _build_spline_operator_2d(q, α_dt, β_dt, deflate)
    return HelmholtzSolverSpline{DT, 2, typeof(q), typeof(op)}(q, op, α_dt, β_dt)
end
