@doc raw"""
    PeriodicBasisSpline(domain, order, ncells)

A periodic B-spline basis of the given `order` on `ncells` uniform cells of `domain`.

`order` is ``k = p + 1``, so `order = 2` is the piecewise-linear basis. Note that
`SimpleSplines` constructors take the degree ``p`` instead.
"""
function PeriodicBasisSpline(domain, order, ncells)
    PeriodicBSplineBasis(UniformMesh(ncells, domain), order - 1)
end

@doc raw"""
    DirichletBasisSpline(domain, order, ncells)

A B-spline basis of the given `order` on `ncells` uniform cells of `domain`, recombined so that
every basis function vanishes at both ends. It spans the solutions of ``-\phi'' = \rho`` with
homogeneous Dirichlet boundaries, and has two degrees of freedom fewer than the clamped basis.

`order` is ``k = p + 1``, as for [`PeriodicBasisSpline`](@ref).
"""
function DirichletBasisSpline(domain, order, ncells)
    BSplineBasis(UniformMesh(ncells, domain), order - 1, Dirichlet())
end

# Constants lie in the kernel of the periodic stiffness matrix, so it is singular. `:project`
# asks SimpleSplines for a solution in the complement of the constants, which is what the
# equation determines: -φ'' = ρ says nothing whatever about the constants. `PoissonSolverFFT`
# makes the same choice, where the k = 0 factor is zero rather than 1/k². A Dirichlet basis has
# no constant in its span, so its stiffness matrix is invertible and there is nothing to deflate.
kernelmode(::PeriodicBSplineBasis) = :project
kernelmode(::AbstractBSplineBasis) = :reject

# SimpleSplines' `:project` deflates in the coefficients: it subtracts the plain mean of the
# right-hand side and makes the coefficients of the result sum to zero. On a non-uniform mesh
# that is neither the mean density nor a mean-free solution. This wrapper deflates with the
# mass: with `w = M𝟙`, the integrals of the basis functions, it subtracts the load of the mean
# density, `r - (Σr / Σw) w`, and shifts the result so that `∫u = wᵀu = 0`. That is the
# deflation of the M-orthonormal eigenvectors of the 2D solver, so 1D and 2D agree. On a uniform
# mesh `w` is constant and the two deflations coincide. `buf` keeps the caller's right-hand side
# intact, and makes the solver not reentrant.
struct MassWeightedDeflation{DT, OP <: MassOperator{DT}}
    operator::OP
    w::Vector{DT}
    wsum::DT
    buf::Vector{DT}
end

function MassWeightedDeflation(operator::MassOperator{DT}, q::SplineQuadrature{DT}) where {DT}
    w = mass_matrix(q) * ones(DT, nbasis(basis(q)))
    return MassWeightedDeflation{DT, typeof(operator)}(operator, w, sum(w), similar(w))
end

# The 1D operator of a Galerkin matrix `A` that has the constants in its kernel exactly when
# `kernel === :project`. Only a periodic basis reaches `:project`, so every other basis takes the
# bare operator by dispatch, and its constructor infers.
function _operator_1d(A::AbstractMatrix, b::PeriodicBSplineBasis, q::SplineQuadrature, kernel)
    op = mass_operator(A, b; kernel)
    return kernel === :project ? MassWeightedDeflation(op, q) : op
end

function _operator_1d(A::AbstractMatrix, b::AbstractBSplineBasis, ::SplineQuadrature, kernel)
    return mass_operator(A, b; kernel)
end

function _apply_operator_1d!(out::AbstractVector, op::MassOperator, rhs::AbstractVector)
    return mass_solve!(out, op, rhs)
end

function _apply_operator_1d!(out::AbstractVector, d::MassWeightedDeflation{DT},
        rhs::AbstractVector) where {DT}
    s = sum(rhs) / d.wsum
    d.buf .= rhs .- s .* d.w
    mass_solve!(out, d.operator, d.buf)
    out .-= dot(d.w, out) / d.wsum
    return out
end

"""
    issolvable(basis::AbstractBSplineBasis)
    issolvable(basis::TensorProductBasis{DT, 2})

Return whether the B-spline basis `basis` is accepted by [`PoissonSolverSpline`](@ref); it has no
methods for other bases.

`issolvable(basis)` is `true` when the basis is ``H^1``-conforming and ``-\\Delta \\phi = \\rho``
determines the solution on it once a periodic constant mode is deflated. It is the condition the
constructor checks: `PoissonSolverSpline(basis)` raises its degree-0 or its singular-stiffness
`ArgumentError` exactly when `issolvable(basis)` is `false`. It applies equally to
[`HelmholtzSolverSpline`](@ref) with `α == 0`; with `α > 0` that solver does not check it. On a
2D basis, `PoissonSolvers.SplineOperator2DEigen(basis)` raises the same errors on the same
condition.

The stiffness form needs an ``H^1``-conforming basis, so every axis must have degree ``p ≥ 1``
(`order ≥ 2`). A basis of degree 0 is rejected, in 2D also when only one axis has degree 0.

On a basis of degree ``p ≥ 1``, the kernel of the stiffness matrix holds the constants the basis
represents, which is what `polynomial_reproduction(basis) ≥ 0` reports. Such a periodic basis is
accepted, since the solver deflates its constant mode. In 1D any other basis that represents the
constants, such as a clamped basis or a Neumann recombination, is not. In 2D a tensor product of
such bases is accepted when both axes are periodic, or when at least one axis does not represent
the constants, such as a Dirichlet axis.
"""
function issolvable(b::AbstractBSplineBasis)
    return _isconforming(b) && polynomial_reproduction(b) < 0
end

issolvable(b::PeriodicBSplineBasis) = _isconforming(b)

# Whether every axis of `b` has degree ≥ 1, that is, whether `b` is H¹-conforming. `degree` of a
# tensor-product basis is the tuple of its axes' degrees.
_isconforming(b) = all(≥(1), degree(b))

@noinline function _throw_degree_zero()
    throw(ArgumentError(
        "a basis of degree 0 (order 1) is not H¹-conforming, which the stiffness form " *
        "needs. Use degree p ≥ 1 (order ≥ 2) on every axis."))
end

# The error names the cause. Without it, the basis and round-off decide what the factorisation
# further down does with a singular stiffness matrix: on some bases its Cholesky completes and
# `solve!` returns a meaningless result with no error; on others it breaks down and is reported
# against the mass matrix and the quadrature, neither of which is what went wrong.
function checkbasis(b::AbstractBSplineBasis)
    _isconforming(b) || _throw_degree_zero()
    issolvable(b) || throw(ArgumentError(
        "the stiffness matrix of this basis is singular: the basis represents the constants, " *
        "which -φ'' = ρ leaves undetermined. Use PeriodicBasisSpline for a periodic problem, " *
        "or DirichletBasisSpline for one with homogeneous Dirichlet boundaries."))
    return nothing
end

@doc raw"""
    PoissonSolverSpline{DT, N, QT, OP}

A B-spline Galerkin solver for ``-\Delta \phi = \rho`` with element type `DT`, in `N` dimensions.
It holds the quadrature `QT` of its basis and the operator `OP` that inverts the stiffness
matrix. Build it from a basis, which sets `N`: a 1D B-spline basis gives `N = 1`, and a
`TensorProductBasis{DT, 2}` gives `N = 2`. A method that dispatches on `PoissonSolverSpline` or
`PoissonSolverSpline{DT}` takes every dimension; `PoissonSolverSpline{<:Any, 2}` takes only the
2D solver.
"""
struct PoissonSolverSpline{
    DT, N, QT <: Union{SplineQuadrature{DT}, TensorProductQuadrature{DT, N}}, OP} <:
       PoissonSolver{DT}
    quadrature::QT
    operator::OP

    # This replaces the default outer constructor, whose `N` is unbound for a `SplineQuadrature`.
    # The bound on `QT` rejects a quadrature of another `DT`, or a tensor product of another `N`;
    # the check rejects a 1D quadrature with `N ≠ 1`.
    function PoissonSolverSpline{DT, N, QT, OP}(quadrature, operator) where {DT, N, QT, OP}
        QT <: TensorProductQuadrature || N == 1 ||
            throw(ArgumentError("a SplineQuadrature makes a 1D solver; got N = $N"))
        return new{DT, N, QT, OP}(quadrature, operator)
    end
end

@doc raw"""
    PoissonSolverSpline(basis::AbstractBSplineBasis)

A 1D B-spline Galerkin solver for ``-\phi'' = \rho`` on `basis`.

The stiffness matrix is factorised once, through the representation `SimpleSplines` chooses for
the basis: an FFT for a periodic uniform basis in `Float32` or `Float64`, a banded Cholesky for a
Dirichlet one. Both make [`solve!`](@ref) allocation-free when it is given a coefficient vector.
A periodic basis on a non-uniform mesh goes through a sparse Cholesky factorisation, whose solve
allocates. Given a function, [`solve!`](@ref) allocates the load vector it samples first — see
[`loadvector`](@ref).

A periodic stiffness matrix is singular, since ``-\phi'' = \rho`` determines the solution only up
to a constant. The solver deflates that constant with the mass: it removes the mean of ``\rho``
from the right-hand side and returns the solution with ``\int \phi \, dx = 0``, on uniform and
non-uniform meshes alike, as the 2D solver does. What the operator holds is the assembly itself,
which is ``O(N)`` sparse.

A periodic solver holds scratch of its own: the buffer of the deflation, and on a uniform mesh the
transform scratch that keeps the solve allocation-free. So a periodic solver is not reentrant: two
tasks must not call [`solve!`](@ref) on one of them, even with distinct result vectors. The
Dirichlet factorisation carries no scratch and does not share this. Give each task its own solver
rather than depending on which one it has.

The constructor rejects a basis for which [`issolvable`](@ref) is `false`: a basis of degree 0,
which is not ``H^1``-conforming, or a basis that represents the constants without being periodic,
which leaves the stiffness matrix singular.
"""
function PoissonSolverSpline(b::AbstractBSplineBasis{DT}) where {DT}
    checkbasis(b)
    q = SplineQuadrature(b)
    S = _operator_1d(stiffness_matrix(q), b, q, kernelmode(b))
    return PoissonSolverSpline{DT, 1, typeof(q), typeof(S)}(q, S)
end

PoissonSolver(b::AbstractBSplineBasis) = PoissonSolverSpline(b)
PoissonSolution(b::AbstractBSplineBasis, coeffs::AbstractVector) = Spline(b, coeffs)

ndofs(b::AbstractBSplineBasis) = nbasis(b)
