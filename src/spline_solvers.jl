# The methods that `PoissonSolverSpline` and `HelmholtzSolverSpline` share. Both hold a
# quadrature and an operator, and every method below reads only those two, so it is written once
# for both solvers: once for every dimension, or once per dimension `N` where the two differ.
# The alias takes `N` first, so that `SplineSolver{1}` names the 1D solvers of every element type.
const SplineSolver{N, DT} = Union{PoissonSolverSpline{DT, N}, HelmholtzSolverSpline{DT, N}}

basis(p::SplineSolver) = basis(p.quadrature)
Base.length(p::SplineSolver) = nbasis(basis(p.quadrature))

"""
    loadvector(p::PoissonSolverSpline{<:Any, 1}, f)
    loadvector(p::HelmholtzSolverSpline{<:Any, 1}, f)

The Galerkin load vector ``\\int f \\phi_i \\, dx`` of the function `f`.

This is not `SimpleSplines.l2_projection`, which solves with the mass matrix as well. A Poisson
right-hand side is the load vector itself.

It returns a fresh vector, so [`solve!`](@ref) on a function allocates one per call. Build the
load vector once and solve with that where the allocation matters.

It does not convert the values of `f`: a `Float64`-valued `f` on a `Float32` solver gives a
`Float64` load vector, which [`solve!`](@ref) refuses. [`discretise`](@ref) converts them first.
"""
function loadvector(p::SplineSolver{1}, f)
    q = p.quadrature
    basis_values(q, 0) * (quadrature_weights(q) .* f.(quadrature_nodes(q)))
end

# Convert each sample to the solver's element type. Capturing the type parameter `DT` keeps
# the conversion closure inferable when `loadvector` specialises on it.
discretise(p::SplineSolver{1, DT}, f) where {DT} = loadvector(p, x -> DT(f(x)))

function solve!(result::AbstractVector, p::SplineSolver{1}, rhs::AbstractVector)
    checklengths(result, p, rhs)
    checkeltype(result, p, rhs)
    _apply_operator_1d!(result, p.operator, rhs)
    return result
end

Base.size(p::SplineSolver{2}) = size(basis(p.quadrature))
function Base.size(p::SplineSolver{2}, d::Integer)
    d < 1 && throw(BoundsError(size(p), d))
    return d <= 2 ? size(p)[d] : 1
end

loadvector(p::SplineSolver{2}, f::F) where {F} = _loadvector_2d(p.quadrature, f)
discretise(p::SplineSolver{2}, f::F) where {F} = _discretise_2d(p.quadrature, f)

function solve!(result::AbstractVecOrMat, p::SplineSolver{2}, rhs::AbstractVecOrMat)
    checkeltype(result, p, rhs)
    return _solve_2d!(result, size(p), p.operator, rhs)
end

function solve!(coeffs::AbstractMatrix, p::SplineSolver{2},
        rhs::F) where {F <: Base.Callable}
    return solve!(coeffs, p, discretise(p, rhs))
end

solve(p::SplineSolver{2}, rhs::AbstractMatrix) = solve!(similar(rhs), p, rhs)
