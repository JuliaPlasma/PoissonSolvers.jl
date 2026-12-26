# Whether a basis takes the spectral path: periodic on a uniform mesh, and of an element type that
# `SpectralOperator` transforms, Float32 or Float64. Any other basis takes the factorisation path.
function _is_uniform_periodic(b::PeriodicBSplineBasis)
    return eltype(b) <: Union{Float32, Float64} && mesh(b) isa UniformMesh
end
_is_uniform_periodic(::AbstractBSplineBasis) = false

# The real part of the discrete Fourier transform of the first column `c` of a circulant matrix,
# at the modes `m = 0, …, length(c) ÷ 2`: `Σⱼ c[j] cos(2π m (j - 1) / n)`. For a symmetric
# column these are the eigenvalues of the matrix, in the frequency order of `rfft`. Only the
# nonzero entries of the band contribute, so the cost is O(n p) for a basis of degree p.
function _circulant_half_spectrum(c::AbstractVector{DT}) where {DT}
    n = length(c)
    ĉ = zeros(DT, n ÷ 2 + 1)
    for j in eachindex(c)
        iszero(c[j]) && continue
        for m in eachindex(ĉ)
            ĉ[m] += c[j] * cospi(DT(2 * mod((m - 1) * (j - 1), n)) / DT(n))
        end
    end
    return ĉ
end

# Return whether the constant mode `(1, 1)` must be deflated for a pure stiffness problem
# (`α == 0`), and reject an axis of degree 0 and singular non-periodic combinations where both 1D
# bases represent constants.
function _checkbasis2d(b::TensorProductBasis{DT, 2}) where {DT}
    _isconforming(b) || _throw_degree_zero()
    issolvable(b) || throw(ArgumentError(
        "the 2D stiffness matrix of this basis is singular: both axes represent the " *
        "constants without both being periodic, which -Δφ = ρ leaves undetermined. " *
        "Use periodic bases on both axes, or a Dirichlet boundary condition on at least one axis."))
    return all(bi -> bi isa PeriodicBSplineBasis, bases(b))
end

function issolvable(b::TensorProductBasis{DT, 2}) where {DT}
    _isconforming(b) || return false
    b1, b2 = bases(b)
    b1 isa PeriodicBSplineBasis && b2 isa PeriodicBSplineBasis && return true
    return polynomial_reproduction(b1) < 0 || polynomial_reproduction(b2) < 0
end

@noinline function _throw_matrix_size_mismatch(got, expected, name)
    throw(DimensionMismatch(
        "2D solver expects $name of size $expected, got $got"))
end

@noinline function _throw_vector_length_mismatch(got, expected, sz, name)
    throw(DimensionMismatch(
        "2D solver expects flat $name of length $expected (for size $sz), got $got"))
end

function _checkshape2d(arr::AbstractMatrix, sz::Tuple{Int, Int}, name::AbstractString)
    Base.require_one_based_indexing(arr)
    size(arr) == sz || _throw_matrix_size_mismatch(size(arr), sz, name)
    return nothing
end

function _checkshape2d(arr::AbstractVector, sz::Tuple{Int, Int}, name::AbstractString)
    Base.require_one_based_indexing(arr)
    n = sz[1] * sz[2]
    length(arr) == n || _throw_vector_length_mismatch(length(arr), n, sz, name)
    return nothing
end

@doc raw"""
    SplineOperator2DEigen(b::TensorProductBasis{T, 2}; eigtype::Type{<:AbstractFloat} = T)

The inverse of the 2D B-spline stiffness operator of ``-\Delta \phi = \rho`` on `b`, by 1D
generalised eigendecomposition along each axis: a solver of the Galerkin system
``\mathbb{K} \hat{u} = r`` with ``\mathbb{K} = M_2 \otimes K_1 + K_2 \otimes M_1`` under
column-major flattening.

It checks `b` as [`PoissonSolverSpline`](@ref) does and raises the same `ArgumentError` for a
basis of degree 0 on either axis and for a singular basis; [`issolvable`](@ref) reports both
conditions. When both axes are periodic, the constant mode is deflated: the right-hand side loses
the load of its mean density and the solution is mean-free.

Its type is `SplineOperator2DEigen{T}` for every mesh and boundary condition, a uniform periodic
basis included, where `PoissonSolverSpline` takes the 2D `rfft` path instead; so a concrete field
of this type holds the operator of any basis of element type `T`.

The mass and stiffness matrices of both axes are assembled in `T` and converted to `eigtype` for
the two generalised eigendecompositions; the operator stores the eigenvectors rounded to `T`, so
they carry the accuracy of `eigtype` up to that rounding. The default `eigtype = T` computes the
eigendecomposition in `T`, which needs `LinearAlgebra.eigen` for that type: a `Float16` basis gets
its eigenbasis computed in `Float32` and rounded, and a `BigFloat` basis raises a `MethodError`. A
`BigFloat` basis needs an `eigtype` that LAPACK supports, such as `Float64`. A narrower
`eigtype`, such as `Float32` for a `Float64` basis, is accepted, and a solve then has a backward
error of the order of `eps(eigtype)`. An `eigtype` other than `T` needs the matrices and the
generalised eigenvalues, which scale as ``1/L^2`` on a domain of length ``L``, to lie in the range
of `eigtype`: otherwise the constructor raises a `PosDefException`, or the operator loses accuracy
or holds non-finite values.

[`solve!`](@ref)`(out, op, rhs)` accepts `AbstractMatrix` buffers of `size(op)` and flat
column-major (axis-1-fastest) `AbstractVector` buffers of length `prod(size(op))`, supports
aliased `out === rhs`, returns `out`, and allocates zero bytes on preallocated `Float32` and
`Float64` `Matrix` and `Vector` buffers. It checks the element types and the shapes before it
writes, with the messages of `PoissonSolverSpline`. A callable right-hand side has no method:
the operator holds no quadrature to sample it. The operator holds two scratch matrices, so
it is not reentrant across tasks: give each task its own operator. It works on host memory only.
"""
struct SplineOperator2DEigen{DT}
    V1::Matrix{DT}
    V2::Matrix{DT}
    inv_eig::Matrix{DT}
    W1::Matrix{DT}
    W2::Matrix{DT}
end

function SplineOperator2DEigen(b::TensorProductBasis{DT, 2};
        eigtype::Type{<:AbstractFloat} = DT) where {DT}
    deflate = _checkbasis2d(b)
    q = TensorProductQuadrature(b)
    return _build_eigen_operator_2d(q, zero(DT), one(DT), deflate, eigtype)
end

Base.eltype(::Type{<:SplineOperator2DEigen{DT}}) where {DT} = DT
Base.size(op::SplineOperator2DEigen) = (size(op.V1, 1), size(op.V2, 1))

function _build_spline_operator_2d(
        q::TensorProductQuadrature{DT, 2}, α::DT, β::DT, deflate::Bool) where {DT}
    b = basis(q)
    b1, b2 = bases(b)
    q1, q2 = quadratures(q)
    n1, n2 = size(b)

    # Both axes uniform periodic: a `SpectralOperator` on the half spectrum of the first axis.
    if _is_uniform_periodic(b1) && _is_uniform_periodic(b2)
        m1hat = _circulant_half_spectrum(Vector{DT}(mass_matrix(q1)[:, 1]))
        k1hat = _circulant_half_spectrum(Vector{DT}(stiffness_matrix(q1)[:, 1]))
        k1hat[1] = zero(DT)

        m2r = _circulant_half_spectrum(Vector{DT}(mass_matrix(q2)[:, 1]))
        k2r = _circulant_half_spectrum(Vector{DT}(stiffness_matrix(q2)[:, 1]))
        k2r[1] = zero(DT)

        nh1 = n1 ÷ 2 + 1
        nh2 = n2 ÷ 2 + 1
        m2hat = Vector{DT}(undef, n2)
        k2hat = Vector{DT}(undef, n2)
        for j in 1:n2
            idx = j <= nh2 ? j : n2 - j + 2
            m2hat[j] = m2r[idx]
            k2hat[j] = k2r[idx]
        end

        # Under column-major flattening `vec(U)`, M = kron(M2, M1) and
        # K = kron(M2, K1) + kron(K2, M1), so mode (i, j) carries
        # α * m1hat[i] * m2hat[j] + β * (k1hat[i] * m2hat[j] + m1hat[i] * k2hat[j]).
        inv_eig = Matrix{DT}(undef, nh1, n2)
        for j in 1:n2, i in 1:nh1

            if deflate && i == 1 && j == 1
                inv_eig[1, 1] = zero(DT)
            else
                λ = α * m1hat[i] * m2hat[j] +
                    β * (k1hat[i] * m2hat[j] + m1hat[i] * k2hat[j])
                inv_eig[i, j] = inv(λ)
            end
        end

        return SpectralOperator(inv_eig, (n1, n2))
    else
        return _build_eigen_operator_2d(q, α, β, deflate)
    end
end

# The operator `α M + β K` of any 2D basis, inverted mode by mode in the generalised eigenbases of
# the two axes, with mode (1, 1) set to zero when `deflate`. The matrices are assembled in `DT` and
# decomposed in `ET`; the eigenvectors are stored as `DT`, and the eigenvalues keep the type that
# `eigen` returns.
function _build_eigen_operator_2d(q::TensorProductQuadrature{DT, 2}, α::DT, β::DT,
        deflate::Bool, ::Type{ET} = DT) where {DT, ET}
    b1, b2 = bases(basis(q))
    q1, q2 = quadratures(q)
    n1, n2 = size(basis(q))

    M1 = Matrix{DT}(mass_matrix(q1))
    K1 = Matrix{DT}(stiffness_matrix(q1))
    M2 = Matrix{DT}(mass_matrix(q2))
    K2 = Matrix{DT}(stiffness_matrix(q2))

    F1 = eigen(Symmetric(convert(Matrix{ET}, K1)), Symmetric(convert(Matrix{ET}, M1)))
    F2 = eigen(Symmetric(convert(Matrix{ET}, K2)), Symmetric(convert(Matrix{ET}, M2)))

    λ1 = F1.values
    λ2 = F2.values
    # Pin the zero eigenvalue on any axis that reproduces constants so round-off (e.g.
    # tiny negative values in Float32 graded periodic solves) does not corrupt mode 1.
    if polynomial_reproduction(b1) >= 0
        λ1[1] = zero(DT)
    end
    if polynomial_reproduction(b2) >= 0
        λ2[1] = zero(DT)
    end

    inv_eig = Matrix{DT}(undef, n1, n2)
    for j in 1:n2, i in 1:n1

        if deflate && i == 1 && j == 1
            inv_eig[1, 1] = zero(DT)
        else
            inv_eig[i, j] = inv(α + β * (λ1[i] + λ2[j]))
        end
    end

    W1 = Matrix{DT}(undef, n1, n2)
    W2 = Matrix{DT}(undef, n1, n2)
    return SplineOperator2DEigen{DT}(F1.vectors, F2.vectors, inv_eig, W1, W2)
end

function _apply_operator_2d!(out::AbstractVecOrMat, op::SpectralOperator,
        rhs::AbstractVecOrMat)
    return mul!(out, op, rhs)
end

function _apply_operator_2d!(out::AbstractVecOrMat, op::SplineOperator2DEigen{DT},
        rhs::AbstractVecOrMat) where {DT}
    rhs_mat = rhs isa Matrix{DT} ? rhs : copyto!(op.W2, rhs)
    mul!(op.W1, transpose(op.V1), rhs_mat)
    mul!(op.W2, op.W1, op.V2)
    op.W2 .*= op.inv_eig
    mul!(op.W1, op.V1, op.W2)
    if out isa Matrix{DT}
        mul!(out, op.W1, transpose(op.V2))
    else
        mul!(op.W2, op.W1, transpose(op.V2))
        copyto!(out, op.W2)
    end
    return out
end

# The load vector of `f`, each value passed through `cast`: `identity` for `loadvector`, the
# element type for `discretise`. `f` is called as `f(x, y)` when it has a method for two arguments
# of the element type, and as `f((x, y))` otherwise. Inference decides `applicable` from the type
# of `f`, so the compiled method holds one branch only.
function _loadvector_2d(q::TensorProductQuadrature{DT, 2}, f::F, cast::C) where {DT, F, C}
    samples = if applicable(f, zero(DT), zero(DT))
        quadrature_sample(q, pt -> cast(f(pt[1], pt[2])))
    else
        quadrature_sample(q, pt -> cast(f(pt)))
    end
    return contract(q, samples)
end

function _solve_2d!(result::AbstractVecOrMat, sz::Tuple{Int, Int}, op,
        rhs::AbstractVecOrMat)
    _checkshape2d(result, sz, "result")
    _checkshape2d(rhs, sz, "right-hand side")
    return _apply_operator_2d!(result, op, rhs)
end

function solve!(out::AbstractVecOrMat, op::SplineOperator2DEigen, rhs::AbstractVecOrMat)
    checkeltype(out, op, rhs)
    return _solve_2d!(out, size(op), op, rhs)
end

@doc raw"""
    PoissonSolverSpline(b::TensorProductBasis{DT, 2})

A 2D tensor-product B-spline Galerkin solver for ``-\Delta \phi = \rho`` on `b`.

When both axes are uniform periodic (`PeriodicBSplineBasis` on `UniformMesh`) of element type
`Float32` or `Float64`, the stiffness operator is inverted directly by 2D `rfft` in
``O(N \log N)`` time. Otherwise it is inverted by 1D generalised eigendecomposition along each
axis in ``O(N^{3/2})`` time, which needs `LinearAlgebra.eigen` for the element type: a `BigFloat`
basis raises a `MethodError`, and a `Float16` basis gets its eigenbasis computed in `Float32` and
rounded.

[`solve!`](@ref) accepts both `AbstractMatrix` buffers of `size(b)` and flat column-major
(axis-1-fastest) `AbstractVector` buffers of length `nbasis(b)`, supports aliased `out === rhs`,
and allocates zero bytes on preallocated `Float32` and `Float64` arrays. Because the solver holds
internal scratch buffers, it is not reentrant across tasks: give each task its own solver.

A function right-hand side `f` is called as `f(x, y)` when it has a method for two arguments of
the element type, and as `f((x, y))` otherwise. A function with both methods, such as
`LinearAlgebra.norm`, is therefore called as `f(x, y)`.

When both axes are periodic, the constant mode is deflated so the returned solution is
mean-free. Any other combination where both axes represent constants (such as `Free() ⊗ Free()`,
`Neumann() ⊗ Neumann()`, or `Periodic() ⊗ Free()`) has a singular stiffness matrix and is
rejected with an `ArgumentError`. A basis with degree 0 on either axis is rejected too, since it is
not ``H^1``-conforming; [`issolvable`](@ref) reports both conditions.
"""
function PoissonSolverSpline(b::TensorProductBasis{DT, 2}) where {DT}
    deflate = _checkbasis2d(b)
    q = TensorProductQuadrature(b)
    op = _build_spline_operator_2d(q, zero(DT), one(DT), deflate)
    return PoissonSolverSpline{DT, 2, typeof(q), typeof(op)}(q, op)
end

PoissonSolver(b::TensorProductBasis{DT, 2}) where {DT} = PoissonSolverSpline(b)
PoissonSolution(b::TensorProductBasis{<:Any, 2}, coeffs::AbstractMatrix) = Spline(b, coeffs)

ndofs(b::TensorProductBasis) = nbasis(b)
_zero_rhs(b::TensorProductBasis{DT, 2}) where {DT} = zeros(DT, size(b))
function _potential_coeffs(b::TensorProductBasis{DT, 2}, solver,
        init_rhs::AbstractVecOrMat) where {DT}
    coeffs = Matrix{DT}(undef, size(b))
    solve!(coeffs, solver, init_rhs)
    return coeffs
end
