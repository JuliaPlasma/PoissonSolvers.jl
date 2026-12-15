_is_uniform_periodic(b::PeriodicBSplineBasis) = mesh(b) isa UniformMesh
_is_uniform_periodic(::AbstractBSplineBasis) = false

# Return whether the constant mode `(1, 1)` must be deflated for a pure stiffness problem
# (`α == 0`), and reject an axis of degree 0 and singular non-periodic combinations where both 1D
# bases represent constants.
function _checkbasis2d(b::TensorProductBasis{DT, 2}) where {DT}
    if !issolvable(b)
        all(bi -> degree(bi) ≥ 1, bases(b)) || _throw_degree_zero()
        throw(ArgumentError(
            "the 2D stiffness matrix of this basis is singular: both axes represent the " *
            "constants without both being periodic, which -Δφ = ρ leaves undetermined. " *
            "Use periodic bases on both axes, or a Dirichlet boundary condition on at least " *
            "one axis."))
    end
    return all(bi -> bi isa PeriodicBSplineBasis, bases(b))
end

function issolvable(b::TensorProductBasis{DT, 2}) where {DT}
    b1, b2 = bases(b)
    degree(b1) ≥ 1 && degree(b2) ≥ 1 || return false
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

# 2D uniform periodic B-spline operator inverted by 2D rfft.
# Holds transform and real-space scratch buffers, so solves are allocation-free and not reentrant.
struct SplineOperator2DFFT{DT, PT, IT}
    plan::PT
    iplan::IT
    inv_eig::Matrix{DT}
    buf::Matrix{Complex{DT}}
    work::Matrix{DT}
end

# 2D general B-spline operator inverted by 1D generalised eigendecomposition along each axis.
# Holds two scratch matrices, so solves are allocation-free and not reentrant.
struct SplineOperator2DEigen{DT}
    V1::Matrix{DT}
    V2::Matrix{DT}
    inv_eig::Matrix{DT}
    W1::Matrix{DT}
    W2::Matrix{DT}
end

function _build_spline_operator_2d(
        q::TensorProductQuadrature{DT, 2}, α::DT, β::DT, deflate::Bool) where {DT}
    b = basis(q)
    b1, b2 = bases(b)
    q1, q2 = quadratures(q)
    n1, n2 = size(b)

    if _is_uniform_periodic(b1) && _is_uniform_periodic(b2)
        flags = FFTW.ESTIMATE | FFTW.UNALIGNED
        # Call FFTW's `plan_rfft` through `invoke` and build the inverse with `inv(plan)` so
        # loading `FFTA` beside `FFTW` does not introduce method ambiguities.
        plan = invoke(plan_rfft, Tuple{StridedArray{DT}, Any},
            Matrix{DT}(undef, n1, n2), (1, 2); flags)
        iplan = inv(plan)

        m1 = Vector{DT}(mass_matrix(q1)[:, 1])
        k1 = Vector{DT}(stiffness_matrix(q1)[:, 1])
        m2 = Vector{DT}(mass_matrix(q2)[:, 1])
        k2 = Vector{DT}(stiffness_matrix(q2)[:, 1])

        p1 = invoke(
            plan_rfft, Tuple{StridedArray{DT}, Any}, Vector{DT}(undef, n1), (1,); flags)
        p2 = invoke(
            plan_rfft, Tuple{StridedArray{DT}, Any}, Vector{DT}(undef, n2), (1,); flags)

        m1hat = real.(p1 * m1)
        k1hat = real.(p1 * k1)
        k1hat[1] = zero(DT)

        m2r = real.(p2 * m2)
        k2r = real.(p2 * k2)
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

        buf = Matrix{Complex{DT}}(undef, nh1, n2)
        work = Matrix{DT}(undef, n1, n2)
        return SplineOperator2DFFT{DT, typeof(plan), typeof(iplan)}(
            plan, iplan, inv_eig, buf, work)
    else
        M1 = Matrix{DT}(mass_matrix(q1))
        K1 = Matrix{DT}(stiffness_matrix(q1))
        M2 = Matrix{DT}(mass_matrix(q2))
        K2 = Matrix{DT}(stiffness_matrix(q2))

        F1 = eigen(Symmetric(K1), Symmetric(M1))
        F2 = eigen(Symmetric(K2), Symmetric(M2))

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
end

function _apply_operator_2d!(out::AbstractVecOrMat, op::SplineOperator2DFFT{DT},
        rhs::AbstractVecOrMat) where {DT}
    rhs_mat = rhs isa Matrix{DT} ? rhs : copyto!(op.work, rhs)
    mul!(op.buf, op.plan, rhs_mat)
    op.buf .*= op.inv_eig
    if out isa Matrix{DT}
        mul!(out, op.iplan, op.buf)
    else
        mul!(op.work, op.iplan, op.buf)
        copyto!(out, op.work)
    end
    return out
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

@doc raw"""
    PoissonSolverSpline(b::TensorProductBasis{DT, 2})

A 2D tensor-product B-spline Galerkin solver for ``-\Delta \phi = \rho`` on `b`.

When both axes are uniform periodic (`PeriodicBSplineBasis` on `UniformMesh`), the stiffness
operator is inverted directly by 2D `rfft` in ``O(N \log N)`` time. Otherwise it is inverted
by 1D generalised eigendecomposition along each axis in ``O(N^{3/2})`` time.

[`solve!`](@ref) accepts both `AbstractMatrix` buffers of `size(b)` and flat column-major
(axis-1-fastest) `AbstractVector` buffers of length `nbasis(b)`, supports aliased `out === rhs`,
and allocates zero bytes on preallocated arrays. Because the solver holds internal scratch
buffers, it is not reentrant across tasks: give each task its own solver.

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
