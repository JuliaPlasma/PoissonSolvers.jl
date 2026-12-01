function _validate_helmholtz_params(::Type{DT}, α::Real, β::Real) where {DT}
    (isfinite(α) && isfinite(β) && α >= 0 && β >= 0) || throw(ArgumentError(
        "HelmholtzSolverSpline requires finite non-negative α and β; got α = $α, β = $β"))
    α_dt = DT(α)
    β_dt = DT(β)
    (isfinite(α_dt) && isfinite(β_dt) && (α_dt > zero(DT) || β_dt > zero(DT))) ||
        throw(ArgumentError(
            "HelmholtzSolverSpline requires finite α and β in $DT not both zero; " *
            "got α = $α_dt, β = $β_dt"))
    ((!iszero(α) && iszero(α_dt)) || (!iszero(β) && iszero(β_dt))) &&
        throw(ArgumentError(
            "HelmholtzSolverSpline parameter underflowed to zero in $DT; " *
            "got α = $α, β = $β"))
    return iszero(α_dt) ? zero(DT) : α_dt, iszero(β_dt) ? zero(DT) : β_dt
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

function _apply_operator_1d!(out::AbstractVector, op::MassOperator, rhs::AbstractVector)
    return mass_solve!(out, op, rhs)
end

@doc raw"""
    HelmholtzSolverSpline(basis, α, β)

A 1D or 2D B-spline Galerkin solver for the screened Poisson / Helmholtz equation

```math
(\alpha \mathbb{M} + \beta \mathbb{K}) \hat{u} = r
```

on a 1D `AbstractBSplineBasis` or a 2D `TensorProductBasis{T, 2}`, with `α` and `β` converted to
`eltype(basis)`.

`α` and `β` must be finite, non-negative, and not both zero. When `α > 0`, the operator is
strictly positive definite, so every boundary condition (`Periodic()`, `Dirichlet()`, `Free()`,
`Neumann()`, and all 2D combinations) is accepted without constant-mode deflation. When `α == 0`,
the same singularity and periodic-deflation rules as [`PoissonSolverSpline`](@ref) apply.

A 1D uniform periodic basis is inverted by `rfft`, with the constant mode's stiffness factor set
to zero, so a small `α / β > 0` keeps its positive constant mode. Every other 1D basis goes
through the factorisation `SimpleSplines` chooses for it. In 2D, uniform periodic bases are
inverted by 2D `rfft` and all other combinations by 1D generalised eigendecomposition along each
axis. [`solve!`](@ref) accepts both `AbstractMatrix` buffers of `size(basis)` and flat
column-major `AbstractVector` buffers of length `nbasis(basis)`,
and allocates zero bytes on preallocated arrays for all 2D bases and for 1D uniform periodic and
bounded bases. Because the solver holds internal scratch buffers, it is not reentrant across
tasks: give each task its own solver. A 2D function right-hand side is called as for the 2D
[`PoissonSolverSpline`](@ref): `f(x, y)` when that method exists, `f((x, y))` otherwise.
"""
struct HelmholtzSolverSpline{DT, QT, OP} <: PoissonSolver{DT}
    quadrature::QT
    operator::OP
    α::DT
    β::DT

    function HelmholtzSolverSpline(b::AbstractBSplineBasis{DT}, α::Real, β::Real) where {DT}
        α_dt, β_dt = _validate_helmholtz_params(DT, α, β)
        if iszero(α_dt)
            checkbasis(b)
            kernel = kernelmode(b)
        else
            kernel = :reject
        end
        q = SplineQuadrature(b)
        if _is_uniform_periodic(b)
            op_fft = _build_helmholtz_operator_1d_fft(q, α_dt, β_dt)
            return new{DT, typeof(q), typeof(op_fft)}(q, op_fft, α_dt, β_dt)
        end
        A = if iszero(α_dt)
            β_dt * stiffness_matrix(q)
        elseif iszero(β_dt)
            α_dt * mass_matrix(q)
        else
            α_dt * mass_matrix(q) + β_dt * stiffness_matrix(q)
        end
        op = mass_operator(A, b; kernel)
        return new{DT, typeof(q), typeof(op)}(q, op, α_dt, β_dt)
    end

    function HelmholtzSolverSpline(b::TensorProductBasis{DT, 2}, α::Real, β::Real) where {DT}
        α_dt, β_dt = _validate_helmholtz_params(DT, α, β)
        deflate = iszero(α_dt) ? _checkbasis2d(b) : false
        q = TensorProductQuadrature(b)
        op = _build_spline_operator_2d(q, α_dt, β_dt, deflate)
        return new{DT, typeof(q), typeof(op)}(q, op, α_dt, β_dt)
    end
end

const HelmholtzSolverSpline1D{DT} = HelmholtzSolverSpline{DT, <:SplineQuadrature{DT}}
const HelmholtzSolverSpline2D{DT} = HelmholtzSolverSpline{
    DT, <:TensorProductQuadrature{DT, 2}}
const _SplineSolver2D{DT} = Union{
    PoissonSolverSpline2D{DT}, HelmholtzSolverSpline2D{DT}}

basis(p::HelmholtzSolverSpline) = basis(p.quadrature)
Base.length(p::HelmholtzSolverSpline) = nbasis(basis(p.quadrature))

function loadvector(p::HelmholtzSolverSpline1D, f)
    q = p.quadrature
    return basis_values(q, 0) * (quadrature_weights(q) .* f.(quadrature_nodes(q)))
end

discretise(p::HelmholtzSolverSpline1D{DT}, f) where {DT} = loadvector(p, x -> DT(f(x)))

function solve!(result::AbstractVector, p::HelmholtzSolverSpline1D, rhs::AbstractVector)
    checklengths(result, p, rhs)
    _apply_operator_1d!(result, p.operator, rhs)
    return result
end

Base.size(p::_SplineSolver2D) = size(basis(p.quadrature))
function Base.size(p::_SplineSolver2D, d::Integer)
    d < 1 && throw(BoundsError(size(p), d))
    return d <= 2 ? size(p)[d] : 1
end

loadvector(p::_SplineSolver2D, f::F) where {F} = _loadvector_2d(p.quadrature, f)
discretise(p::_SplineSolver2D, f::F) where {F} = _discretise_2d(p.quadrature, f)

function solve!(result::AbstractVecOrMat, p::_SplineSolver2D, rhs::AbstractVecOrMat)
    return _solve_2d!(result, size(p), p.operator, rhs)
end

function solve!(coeffs::AbstractMatrix, p::_SplineSolver2D,
        rhs::F) where {F <: Base.Callable}
    return solve!(coeffs, p, discretise(p, rhs))
end

solve(p::_SplineSolver2D, rhs::AbstractMatrix) = solve!(similar(rhs), p, rhs)
