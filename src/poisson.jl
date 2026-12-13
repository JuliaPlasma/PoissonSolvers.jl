abstract type PoissonSolver{dType} end

Base.eltype(::Type{<:PoissonSolver{DT}}) where {DT} = DT

"""
    PoissonSolver(basis)

The solver this `basis` selects for ``-\\Delta \\phi = \\rho``.
"""
function PoissonSolver end

"""
    PoissonSolution(basis, coefficients)

A callable solution built from `basis` and `coefficients`, so that `sol(x)` evaluates it.

The result **shares** `coefficients` rather than copying it, which is what lets
[`update!`](@ref) re-solve in place.
"""
function PoissonSolution end

"""
    ndofs(basis)

The number of degrees of freedom of `basis`.

The backends spell this differently — `nbasis` for a spline basis, `length` for a grid — and
[`Potential`](@ref) should not have to know which one it holds.
"""
function ndofs end

"""
    solve!(coefficients, solver, rhs)
    solve(solver, rhs)

Solve ``-\\Delta \\phi = \\rho`` for the coefficients of ``\\phi``.

`rhs` is either the discrete right-hand side or a callable — a function, or a callable struct —
which each backend reduces to one.

A discrete `rhs` and the `coefficients` of `solve!` have the solver's element type
`T = eltype(solver)`; any other element type raises an `ArgumentError`. Convert the right-hand
side first, for example with `T.(rhs)`. A function may return values of any real type: they are
converted to `T`.
"""
function solve! end

@doc (@doc solve!) function solve end

"""
    discretise(solver, f)

The discrete right-hand side of the function `f` on `solver`'s basis: for a grid, the samples the
solver takes; for a spline, the Galerkin load vector.

The samples are of the solver's own element type, whatever `f` returns, so that a `Float32` solve
of a `Float64`-valued `f` stays `Float32`.
"""
function discretise end

# Each 1D backend's `solve!` calls this first; the 2D one checks shapes instead. Without it a wrong
# length fails deeper — in a plan, a factorisation or a broadcast — or, in the Dirichlet spline, a
# short right-hand side is read without complaint and answered as if it fit. Naming the three
# lengths says what disagrees.
function checklengths(result, p::PoissonSolver, rhs)
    length(result) == length(rhs) == length(p) || throw(DimensionMismatch(
        "the solver has $(length(p)) degrees of freedom, but the right-hand side has " *
        "$(length(rhs)) and the result $(length(result))"))
    return nothing
end

# Every backend's `solve!` calls this before it writes. A right-hand side of another element type
# is refused: a wider one would be solved in the solver's precision and returned in its own type
# as if it were exact, an integer one would fail to convert midway, and so would a complex one on
# most solvers. The result is held to the same rule, so that the solution is neither narrowed nor
# widened.
function checkeltype(result, p::PoissonSolver, rhs)
    T, S, R = eltype(p), eltype(rhs), eltype(result)
    S === T || throw(ArgumentError(
        "the solver has element type $T, but the right-hand side has $S; convert it to $T"))
    R === T || throw(ArgumentError(
        "the solver has element type $T, but the result has $R; allocate it with element type $T"))
    return nothing
end

# A right-hand side that is not an array is a callable: a function, or any other object with a
# call method, such as a callable struct. An array that no backend takes raises the `MethodError`
# of the call as written. The backends' array methods are more specific in every argument, so they
# take precedence without an ambiguity.
function solve!(coeffs::AbstractArray, p::PoissonSolver, rhs::F) where {F}
    solve!(coeffs, p, discretise(p, rhs))
end
function solve!(coeffs::AbstractArray, p::PoissonSolver, rhs::AbstractArray)
    throw(MethodError(solve!, (coeffs, p, rhs)))
end
solve(p::PoissonSolver, rhs::AbstractVector) = solve!(similar(rhs), p, rhs)
solve(p::PoissonSolver, rhs::AbstractArray) = throw(MethodError(solve, (p, rhs)))
solve(p::PoissonSolver, rhs::F) where {F} = solve(p, discretise(p, rhs))
