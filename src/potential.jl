@doc raw"""
    Potential(basis)
    Potential(basis, rhs)

The solution of ``-\Delta \phi = \rho`` on `basis`, kept together with the solver that produced it
so that it can be re-solved in place as `rhs` changes.

Callable: in 1D, `p(x)` evaluates ``\phi`` and `p(x, d)` its `d`-th derivative; in 2D,
`p(x, y)` and `p((x, y))` evaluate ``\phi``, while `p(x, y, (dx, dy))` and
`p((x, y), (dx, dy))` evaluate partial derivatives. `basis(p)` and `coefficients(p)` reach the
basis and the coefficient array; both live inside the solution rather than being stored a second
time.

`update!(p, rhs)` overwrites the coefficients in place. That is visible through `p` itself because
the solution **shares** its coefficient array rather than copying it — the contract every backend
here keeps, and what makes a re-solve from a preallocated array free of allocation.
"""
struct Potential{PT, ST <: PoissonSolver, CT <: AbstractArray}
    potential::PT
    solver::ST
    rhs::CT

    function Potential(b, init_rhs)
        solver = PoissonSolver(b)
        coeffs = _potential_coeffs(b, solver, init_rhs)
        potential = PoissonSolution(b, coeffs)
        new{typeof(potential), typeof(solver), typeof(coeffs)}(potential, solver, zero(coeffs))
    end
end

_zero_rhs(b) = zeros(eltype(b), ndofs(b))
_potential_coeffs(b, solver, init_rhs) = solve(solver, init_rhs)

Potential(b) = Potential(b, _zero_rhs(b))

basis(p::Potential) = basis(p.potential)
coefficients(p::Potential) = coefficients(p.potential)

(p::Potential{PT, ST, <:AbstractVector})(x::Number) where {PT, ST} = p.potential(x)
function (p::Potential{PT, ST, <:AbstractVector})(x::Number, d::Integer) where {PT, ST}
    p.potential(x, d)
end
(p::Potential{PT, ST, <:AbstractVector})(x::AbstractArray) where {PT, ST} = p.potential.(x)
function (p::Potential{PT, ST, <:AbstractVector})(x::AbstractArray, d::Integer) where {
        PT, ST}
    derivative(p, d).(x)
end

function (p::Potential{PT, ST, <:AbstractMatrix})(x::Real, y::Real) where {PT, ST}
    p.potential(promote(x, y))
end
function (p::Potential{PT, ST, <:AbstractMatrix})(pt::NTuple{2, Real}) where {PT, ST}
    p.potential(promote(pt[1], pt[2]))
end
function (p::Potential{PT, ST, <:AbstractMatrix})(
        x::Real, y::Real, d::NTuple{2, Integer}) where {PT, ST}
    p.potential(promote(x, y), (Int(d[1]), Int(d[2])))
end
function (p::Potential{PT, ST, <:AbstractMatrix})(
        pt::NTuple{2, Real}, d::NTuple{2, Integer}) where {PT, ST}
    p.potential(promote(pt[1], pt[2]), (Int(d[1]), Int(d[2])))
end

derivative(p::Potential, d = 1) = derivative(p.potential, d)
function derivative(p::Potential{PT, ST, <:AbstractMatrix},
        d::NTuple{2, Integer}) where {PT, ST <: PoissonSolver}
    derivative(p.potential, (Int(d[1]), Int(d[2])))
end

"""
    rhs(p::Potential)

The stored right-hand side buffer of `p`, which [`update!`](@ref) solves with by default.

It is a scratch array for the caller to fill, and starts out zero: the right-hand side given to
the constructor is solved with, not stored here. So `update!(p)` on a freshly built `p` solves
for a zero source.
"""
rhs(p::Potential) = p.rhs

"""
    update!(p::Potential, rhs = rhs(p))

Re-solve `p` for the right-hand side `rhs`, in place, and return `p`.

`rhs` is either a discrete array (vector in 1D; matrix or flat column-major vector in 2D) or a
function, as for [`solve!`](@ref). The new coefficients are written into the array the solution
already holds, so the result is visible through `p` without anything being rebuilt.

With an array — the stored [`rhs`](@ref) buffer in particular — nothing is allocated. A function
allocates on every call: it is sampled and assembled into a fresh load array first.
"""
function update!(p::Potential, rhs = p.rhs)
    solve!(coefficients(p), p.solver, rhs)
    return p
end
