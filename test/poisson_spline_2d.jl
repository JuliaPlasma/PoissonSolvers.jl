using LinearAlgebra
using PoissonSolvers
using PoissonSolvers: SplineOperator2DEigen, discretise, loadvector, ndofs, rhs, update!
using Random
using SimpleSplines
using Test

Random.seed!(2026)

# Concrete-argument function barriers for zero-allocation checks, after one warm-up call.
allocations(f::F, a::A) where {F, A} = (f(a); @allocated f(a))
allocations(f::F, a::A, b::B) where {F, A, B} = (f(a, b); @allocated f(a, b))
allocations(f::F, a::A, b::B, c::C) where {F, A, B, C} = (f(a, b, c); @allocated f(a, b, c))

# Skipped where a run instruments coverage.
measured() = Base.JLOptions().code_coverage == 0

# Normwise backward error of A * u = b evaluated in widened precision.
function backward_error(A::AbstractMatrix{W}, b::AbstractVector{W},
        u::AbstractVector{W}) where {W}
    denom = opnorm(A, Inf) * norm(u, Inf) + norm(b, Inf)
    return iszero(denom) ? norm(b - A * u, Inf) : norm(b - A * u, Inf) / denom
end

function kronecker_operators(Q::TensorProductQuadrature{T, 2}, ::Type{W}) where {T, W}
    q1, q2 = quadratures(Q)
    M1 = W.(Matrix(mass_matrix(q1)))
    M2 = W.(Matrix(mass_matrix(q2)))
    K1 = W.(Matrix(stiffness_matrix(q1)))
    K2 = W.(Matrix(stiffness_matrix(q2)))
    return kron(M2, M1), kron(M2, K1) + kron(K2, M1)
end

function periodic_integral(Q::TensorProductQuadrature{T, 2}, U::AbstractMatrix{T}) where {T}
    q1, q2 = quadratures(Q)
    M1 = Matrix(mass_matrix(q1))
    M2 = Matrix(mass_matrix(q2))
    return sum(M1 * U * transpose(M2))
end

# Project a 2D periodic RHS onto the range of K (orthogonal to constants in l2 for the Galerkin
# residual: c is orthogonal to K*u, and M*1 has constant-mode mass L1*L2).
function project_periodic_rhs(Q::TensorProductQuadrature{T, 2}, R::AbstractMatrix,
        ::Type{W}) where {T, W}
    q1, q2 = quadratures(Q)
    M1 = W.(Matrix(mass_matrix(q1)))
    M2 = W.(Matrix(mass_matrix(q2)))
    n1, n2 = size(R)
    m_ones = vec((M1 * ones(W, n1)) * transpose(M2 * ones(W, n2)))
    r = W.(vec(R))
    # Constant vector 1 is the null vector of K; subtract (1' r / 1' m_ones) * m_ones.
    return r .- (sum(r) / sum(m_ones)) .* m_ones
end

@testset "2D uniform periodic Poisson ($T)" for T in (Float64, Float32)
    W = widen(T)
    Lx, Ly = T(2.3), T(3.1)
    bx = BSplineBasis(UniformMesh(10, (zero(T), Lx)), 2, Periodic())
    by = BSplineBasis(UniformMesh(14, (zero(T), Ly)), 3, Periodic())
    B = bx ⊗ by
    Q = TensorProductQuadrature(B)

    p = PoissonSolverSpline(B)
    @test p isa PoissonSolver{T}
    @test typeof(PoissonSolver(B)) === typeof(p)
    @test eltype(p) === T
    @test basis(p) === B
    @test size(p) == size(B) == (10, 14)
    @test size(p, 1) == 10 && size(p, 2) == 14 && size(p, 3) == 1
    @test_throws r"^BoundsError: attempt to access" size(p, 0)
    @test length(p) == nbasis(B) == 140
    @test ndofs(B) == nbasis(B)

    _, K = kronecker_operators(Q, W)

    # Smooth non-separable periodic solution with distinct x and y frequencies and domain lengths.
    kx = T(2) * T(π) / Lx
    ky = T(2) * T(π) / Ly
    u_exact(x, y) = sin(kx * x) * cos(ky * y) + T(0.5) * cos(2 * kx * x) * sin(ky * y)
    f_exact(x, y) = (kx^2 + ky^2) * sin(kx * x) * cos(ky * y) +
                    T(0.5) * (4 * kx^2 + ky^2) * cos(2 * kx * x) * sin(ky * y)

    R = loadvector(p, f_exact)
    @test eltype(R) === T
    @test size(R) == size(B)
    R_tup = loadvector(p, pt -> f_exact(pt[1], pt[2]))
    @test eltype(R_tup) === T
    @test size(R_tup) == size(B)
    @test isapprox(R_tup, R; rtol = 8 * eps(T))

    U = solve(p, R)
    @test eltype(U) === T
    @test size(U) == size(B)

    # Backward error against sparse/Kronecker direct reference.
    r_proj = project_periodic_rhs(Q, R, W)
    @test backward_error(K, r_proj, W.(vec(U))) <= 100 * eps(T)

    # Mean-free gauge: integral and coefficient mean vanish on uniform periodic mesh.
    @test abs(periodic_integral(Q, U)) <= 100 * eps(T) * norm(U, Inf) * Lx * Ly
    @test abs(sum(U)) / length(U) <= 100 * eps(T) * norm(U, Inf)

    # Constant-load invariance: dropping the [1, 1] zeroing explodes on a constant RHS.
    U_shifted = solve(p, R .+ T(3.7))
    @test all(isfinite, U_shifted)
    @test norm(U_shifted - U, Inf) <= 64 * eps(T) * max(one(T), norm(U, Inf))

    # Pure constant load must solve to zero.
    U_const = solve(p, fill(T(2.5), size(B)))
    @test all(isfinite, U_const)
    @test norm(U_const, Inf) <= 64 * eps(T)

    # Smooth solution accuracy on a non-square domain (sensitive to axis-eigenvalue swaps).
    s = Spline(B, U)
    pts = [(Lx * T(i) / 7, Ly * T(j) / 9) for i in 1:6, j in 1:8]
    err = maximum(pt -> abs(s(pt) - u_exact(pt[1], pt[2])), pts)
    @test err < T(2e-2)

    # Scale invariance across wide range of magnitudes.
    for scale in (T(1e-6), one(T), T(1e6))
        R_s = scale .* R
        U_s = solve(p, R_s)
        @test eltype(U_s) === T
        @test backward_error(K, project_periodic_rhs(Q, R_s, W), W.(vec(U_s))) <=
              100 * eps(T)
    end

    # Odd grid sizes on both axes (exercises odd-length axis-2 real-symmetric FFT unfolding).
    B_odd = BSplineBasis(UniformMesh(9, (zero(T), Lx)), 2, Periodic()) ⊗
            BSplineBasis(UniformMesh(13, (zero(T), Ly)), 3, Periodic())
    Q_odd = TensorProductQuadrature(B_odd)
    p_odd = PoissonSolverSpline(B_odd)
    _, K_odd = kronecker_operators(Q_odd, W)
    R_odd = randn(T, size(B_odd))
    U_odd = solve(p_odd, R_odd)
    @test eltype(U_odd) === T
    @test backward_error(K_odd, project_periodic_rhs(Q_odd, R_odd, W), W.(vec(U_odd))) <=
          100 * eps(T)

    # Function RHS: both 2-arg f(x, y) and 1-arg f((x, y)), including cross-precision return type.
    f_tuple(pt) = f_exact(pt[1], pt[2])
    f_other(x, y) = T === Float32 ? Float64(f_exact(x, y)) : Float32(f_exact(x, y))
    U_f2 = solve(p, f_exact)
    U_f1 = solve(p, f_tuple)
    U_fo = solve(p, f_other)
    @test eltype(U_f2) === T && eltype(U_f1) === T && eltype(U_fo) === T
    @test isapprox(U_f2, U; rtol = 8 * eps(T))
    @test isapprox(U_f1, U; rtol = 8 * eps(T))
    # Widening Float32 samples is exact; narrowing Float64 samples rounds them to Float32.
    @test isapprox(U_fo, U; rtol = T === Float32 ? 8 * eps(T) : 1e-5)
end

@testset "2D graded periodic Poisson ($T)" for T in (Float64, Float32)
    W = widen(T)
    Lx, Ly = T(1.9), T(2.7)
    # Graded x Graded and Uniform x Graded both select the 1D eigendecomposition path.
    for (mx, my) in ((GradedMesh(10, (zero(T), Lx)), GradedMesh(12, (zero(T), Ly))),
        (UniformMesh(10, (zero(T), Lx)), GradedMesh(12, (zero(T), Ly))))
        bx = BSplineBasis(mx, 2, Periodic())
        by = BSplineBasis(my, 3, Periodic())
        B = bx ⊗ by
        Q = TensorProductQuadrature(B)
        p = PoissonSolverSpline(B)
        @test eltype(p) === T

        _, K = kronecker_operators(Q, W)
        R = randn(T, size(B))
        U = solve(p, R)
        @test eltype(U) === T
        @test all(isfinite, U)

        r_proj = project_periodic_rhs(Q, R, W)
        @test backward_error(K, r_proj, W.(vec(U))) <= 100 * eps(T)

        # Mean-free L2 integral on graded periodic mesh (eigen path).
        @test abs(periodic_integral(Q, U)) <= 100 * eps(T) * norm(U, Inf) * Lx * Ly

        # Adding a constant function load (M1*1)*(M2*1)' leaves solution unchanged.
        q1, q2 = quadratures(Q)
        M1 = Matrix(mass_matrix(q1))
        M2 = Matrix(mass_matrix(q2))
        R_const = (M1 * ones(T, size(B, 1))) * transpose(M2 * ones(T, size(B, 2)))
        U_const = solve(p, R_const)
        @test all(isfinite, U_const)
        @test norm(U_const, Inf) <= 100 * eps(T)
        U_shifted = solve(p, R .+ T(3.1) .* R_const)
        @test norm(U_shifted - U, Inf) <= 100 * eps(T) * max(one(T), norm(U, Inf))
    end
end

@testset "2D Dirichlet Poisson, asymmetric polynomial and convergence ($T)" for T in (Float64, Float32)
    W = widen(T)

    # Exact Kronecker reference across degrees p in 1:4 on non-square domain.
    for deg in 1:4
        bx = BSplineBasis(UniformMesh(8, (zero(T), T(1.3))), deg, Dirichlet())
        by = BSplineBasis(UniformMesh(10, (zero(T), T(2.1))), deg, Dirichlet())
        B = bx ⊗ by
        Q = TensorProductQuadrature(B)
        p = PoissonSolverSpline(B)
        @test eltype(p) === T

        _, K = kronecker_operators(Q, W)
        R = randn(T, size(B))
        U = solve(p, R)
        @test eltype(U) === T
        @test backward_error(K, W.(vec(R)), W.(vec(U))) <= 100 * eps(T)

        # Boundary condition holds identically on all four edges.
        s = Spline(B, U)
        @test s((zero(T), T(0.5))) == zero(T)
        @test s((T(1.3), T(0.5))) == zero(T)
        @test s((T(0.4), zero(T))) == zero(T)
        @test s((T(0.4), T(2.1))) == zero(T)
    end

    # Degree-3 asymmetric Dirichlet polynomial u(x, y) = x(1-x)y^2(1-y) on [0, 1]^2.
    u_poly(x, y) = x * (one(x) - x) * y^2 * (one(y) - y)
    f_poly(x, y) = 2 * y^2 * (one(y) - y) + x * (one(x) - x) * (6 * y - 2)
    bx3 = BSplineBasis(UniformMesh(7, (zero(T), one(T))), 3, Dirichlet())
    by3 = BSplineBasis(UniformMesh(9, (zero(T), one(T))), 3, Dirichlet())
    B3 = bx3 ⊗ by3
    p3 = PoissonSolverSpline(B3)
    U3 = solve(p3, f_poly)
    @test eltype(U3) === T
    s3 = Spline(B3, U3)
    xs = range(T(0.1), T(0.9); length = 7)
    ys = range(T(0.1), T(0.9); length = 9)
    max_err = maximum(abs(s3((x, y)) - u_poly(x, y)) for x in xs, y in ys)
    @test max_err <= 100 * eps(T)

    # Must-fail control: transposed evaluation grid fails by > 1e-2.
    max_err_transposed = maximum(abs(s3((y, x)) - u_poly(x, y)) for x in xs, y in ys)
    @test max_err_transposed > T(1e-2)

    # Convergence order >= p + 1 - 0.3 for p in 1:4 on periodic and Dirichlet smooth solutions.
    # For Float32 p=4, h^5 reaches Float32 round-off before n=32, so check Float32 on coarser
    # meshes where truncation error dominates round-off.
    u_per(x, y) = sin(T(2) * T(π) * x) * cos(T(2) * T(π) * y)
    f_per(x, y) = T(8) * T(π)^2 * sin(T(2) * T(π) * x) * cos(T(2) * T(π) * y)
    u_dir(x, y) = sin(T(π) * x) * sin(T(2) * T(π) * y)
    f_dir(x, y) = T(5) * T(π)^2 * sin(T(π) * x) * sin(T(2) * T(π) * y)
    eval_pts = [(T(i) / 13, T(j) / 13) for i in 1:12, j in 1:12]

    for (bc, u_ex, f_ex) in ((Periodic(), u_per, f_per), (Dirichlet(), u_dir, f_dir))
        for deg in 1:4
            ns = if T === Float32 && deg == 4
                bc isa Periodic ? (6, 12) : (4, 8)
            elseif T === Float32 && deg == 3
                (6, 12)
            else
                (8, 16)
            end
            errs = map(ns) do n
                b = BSplineBasis(UniformMesh(n, (zero(T), one(T))), deg, bc)
                B = b ⊗ b
                s = Spline(B, solve(PoissonSolverSpline(B), f_ex))
                maximum(pt -> abs(s(pt) - u_ex(pt[1], pt[2])), eval_pts)
            end
            rate = log2(errs[1] / errs[2])
            @test rate >= deg + 1 - 0.3
        end
    end
end

@testset "2D mixed boundary conditions ($T)" for T in (Float64, Float32)
    W = widen(T)
    Lx, Ly = T(1.7), T(2.3)
    m1 = UniformMesh(8, (zero(T), Lx))
    m2 = UniformMesh(10, (zero(T), Ly))

    combos = (
        ("Periodic x Dirichlet", Periodic(), Dirichlet()),
        ("Dirichlet x Periodic", Dirichlet(), Periodic()),
        ("Dirichlet x Neumann", Dirichlet(), Neumann()),
        ("Neumann x Dirichlet", Neumann(), Dirichlet()),
        ("Free x Dirichlet", Free(), Dirichlet())
    )

    for (label, bc1, bc2) in combos
        @testset "$label" begin
            B = BSplineBasis(m1, 2, bc1) ⊗ BSplineBasis(m2, 3, bc2)
            Q = TensorProductQuadrature(B)
            p = PoissonSolverSpline(B)
            @test eltype(p) === T

            _, K = kronecker_operators(Q, W)
            R = randn(T, size(B))
            U = solve(p, R)
            @test eltype(U) === T
            @test backward_error(K, W.(vec(R)), W.(vec(U))) <= 100 * eps(T)

            # Non-singular: adding a constant load changes the answer.
            U_shift = solve(p, R .+ one(T))
            @test norm(U_shift - U, Inf) > T(1e-3)
        end
    end
end

@testset "2D buffer shapes, views, aliasing and NaN ($T)" for T in (Float64, Float32)
    B_fft = BSplineBasis(UniformMesh(8, (zero(T), T(1.7))), 2, Periodic()) ⊗
            BSplineBasis(UniformMesh(12, (zero(T), T(2.3))), 3, Periodic())
    B_eig = BSplineBasis(UniformMesh(8, (zero(T), T(1.7))), 2, Dirichlet()) ⊗
            BSplineBasis(UniformMesh(12, (zero(T), T(2.3))), 3, Dirichlet())

    for (label, B) in (("FFT", B_fft), ("Eigen", B_eig))
        @testset "$label" begin
            p = PoissonSolverSpline(B)
            n1, n2 = size(B)
            N = nbasis(B)
            R_mat = randn(T, n1, n2)
            R_vec = vec(copy(R_mat))

            U_ref = solve(p, R_mat)
            @test U_ref isa Matrix{T}

            # Flat vector solve and solve!.
            u_vec = solve(p, R_vec)
            @test u_vec isa Vector{T}
            @test isapprox(u_vec, vec(U_ref); rtol = 8 * eps(T))

            u_out = fill(T(7), N)
            @test solve!(u_out, p, R_vec) === u_out
            @test isapprox(u_out, vec(U_ref); rtol = 8 * eps(T))

            # Contiguous offset SubArray vector views for both out and rhs.
            big_in = fill(T(99), N + 5)
            big_out = fill(T(77), N + 5)
            v_in = view(big_in, 3:(N + 2))
            v_out = view(big_out, 4:(N + 3))
            copyto!(v_in, R_vec)
            @test solve!(v_out, p, v_in) === v_out
            @test isapprox(v_out, vec(U_ref); rtol = 8 * eps(T))

            # 2D offset SubArray matrix views.
            M_big_in = fill(T(99), n1 + 2, n2 + 2)
            M_big_out = fill(T(77), n1 + 2, n2 + 2)
            M_in = view(M_big_in, 2:(n1 + 1), 2:(n2 + 1))
            M_out = view(M_big_out, 2:(n1 + 1), 2:(n2 + 1))
            copyto!(M_in, R_mat)
            @test solve!(M_out, p, M_in) === M_out
            @test isapprox(M_out, U_ref; rtol = 8 * eps(T))

            # Mixed matrix/vector out and rhs.
            U_from_vec = Matrix{T}(undef, n1, n2)
            @test solve!(U_from_vec, p, R_vec) === U_from_vec
            @test isapprox(U_from_vec, U_ref; rtol = 8 * eps(T))

            u_from_mat = Vector{T}(undef, N)
            @test solve!(u_from_mat, p, R_mat) === u_from_mat
            @test isapprox(u_from_mat, vec(U_ref); rtol = 8 * eps(T))

            # Aliased out === rhs for matrix, vector, and offset view.
            A_mat = copy(R_mat)
            @test solve!(A_mat, p, A_mat) === A_mat
            @test isapprox(A_mat, U_ref; rtol = 8 * eps(T))

            A_vec = copy(R_vec)
            @test solve!(A_vec, p, A_vec) === A_vec
            @test isapprox(A_vec, vec(U_ref); rtol = 8 * eps(T))

            copyto!(v_in, R_vec)
            @test solve!(v_in, p, v_in) === v_in
            @test isapprox(v_in, vec(U_ref); rtol = 8 * eps(T))

            # NaN propagation without throwing.
            R_nan = copy(R_mat)
            R_nan[2, 3] = T(NaN)
            U_nan = solve(p, R_nan)
            @test eltype(U_nan) === T
            @test any(isnan, U_nan)
        end
    end
end

@testset "issolvable on 2D bases ($T)" for T in (Float64, Float32)
    m1 = UniformMesh(8, (zero(T), one(T)))
    m2 = UniformMesh(10, (zero(T), one(T)))

    # Expected values from the mathematics, not from the predicate: the 2D stiffness kernel is
    # the product of the axes' constants, deflated only when both axes are periodic.
    combos = (
        (Periodic(), Periodic(), true),
        (Dirichlet(), Dirichlet(), true),
        (Dirichlet(), Free(), true),
        (Neumann(), Dirichlet(), true),
        (Periodic(), Dirichlet(), true),
        (Free(), Free(), false),
        (Neumann(), Neumann(), false),
        (Periodic(), Free(), false),
        (Neumann(), Periodic(), false)
    )
    for (bc1, bc2, accepted) in combos
        B = BSplineBasis(m1, 2, bc1) ⊗ BSplineBasis(m2, 2, bc2)
        @test PoissonSolvers.issolvable(B) === accepted
        if accepted
            @test PoissonSolverSpline(B) isa PoissonSolverSpline{T, 2}
        else
            @test_throws r"^ArgumentError: the 2D stiffness matrix of this basis is singular" PoissonSolverSpline(B)
        end
    end

    # Degree 1 on both axes is the lowest degree accepted.
    for bc in (Periodic(), Dirichlet())
        B = BSplineBasis(m1, 1, bc) ⊗ BSplineBasis(m2, 1, bc)
        @test PoissonSolvers.issolvable(B) === true
        @test PoissonSolverSpline(B) isa PoissonSolverSpline{T, 2}
    end

    # Degree 0 on either axis is not H¹-conforming, so it is rejected, also beside an axis of
    # degree 2 that would make the product solvable. A product that also has a singular
    # stiffness matrix, `Free() ⊗ Free()`, gets the degree-0 error. Helmholtz with α == 0 checks
    # the same condition.
    for (p1, bc1, p2, bc2) in ((0, Periodic(), 0, Periodic()),
        (0, Periodic(), 2, Dirichlet()),
        (2, Dirichlet(), 0, Dirichlet()),
        (0, Free(), 2, Free()))
        B = BSplineBasis(m1, p1, bc1) ⊗ BSplineBasis(m2, p2, bc2)
        @test PoissonSolvers.issolvable(B) === false
        @test_throws r"^ArgumentError: a basis of degree 0 \(order 1\) is not H¹-conforming" PoissonSolverSpline(B)
        @test_throws r"^ArgumentError: a basis of degree 0 \(order 1\) is not H¹-conforming" HelmholtzSolverSpline(
            B, zero(T), one(T))
    end
end

@testset "2D Poisson rejected inputs ($T)" for T in (Float64, Float32)
    m1 = UniformMesh(8, (zero(T), one(T)))
    m2 = UniformMesh(10, (zero(T), one(T)))

    # Singular non-periodic 2D bases.
    singular_combos = (
        (Free(), Free()),
        (Neumann(), Neumann()),
        (Periodic(), Free()),
        (Free(), Periodic()),
        (Periodic(), Neumann()),
        (Neumann(), Periodic()),
        (Free(), Neumann())
    )
    for (bc1, bc2) in singular_combos
        B = BSplineBasis(m1, 2, bc1) ⊗ BSplineBasis(m2, 2, bc2)
        @test_throws r"^ArgumentError: .*singular" PoissonSolverSpline(B)
    end

    # DimensionMismatch guards on both FFT and Eigen paths.
    B_fft = BSplineBasis(m1, 2, Periodic()) ⊗ BSplineBasis(m2, 2, Periodic())
    B_eig = BSplineBasis(m1, 2, Dirichlet()) ⊗ BSplineBasis(m2, 2, Dirichlet())
    for B in (B_fft, B_eig)
        p = PoissonSolverSpline(B)
        n1, n2 = size(B)
        N = nbasis(B)
        good_mat = zeros(T, n1, n2)
        good_vec = zeros(T, N)

        # Wrong matrix extents, including transposed (n2, n1) where n1 != n2.
        for bad_sz in ((n1 + 1, n2), (n1, n2 + 1), (n2, n1))
            @test_throws r"^DimensionMismatch: 2D solver expects" solve!(
                zeros(T, bad_sz), p, good_mat)
            out_untouched = fill(T(42), n1, n2)
            @test_throws r"^DimensionMismatch: 2D solver expects" solve!(
                out_untouched, p, zeros(T, bad_sz))
            @test all(==(T(42)), out_untouched)
        end

        # Wrong flat-vector lengths and wrong-length views.
        for bad_n in (N - 1, N + 1)
            @test_throws r"^DimensionMismatch: 2D solver expects" solve!(
                zeros(T, bad_n), p, good_vec)
            out_untouched = fill(T(42), N)
            @test_throws r"^DimensionMismatch: 2D solver expects" solve!(
                out_untouched, p, zeros(T, bad_n))
            @test all(==(T(42)), out_untouched)
        end

        long = zeros(T, N + 5)
        @test_throws r"^DimensionMismatch: 2D solver expects" solve!(
            good_vec, p, view(long, 2:N))
        @test_throws r"^DimensionMismatch: 2D solver expects" solve!(
            view(long, 2:N), p, good_vec)

        # Non-1-based offset arrays rejected for both matrix and vector buffers.
        off_mat = view(zeros(T, n1 + 2, n2 + 2),
            Base.IdentityUnitRange(2:(n1 + 1)), Base.IdentityUnitRange(2:(n2 + 1)))
        off_vec = view(zeros(T, N + 2), Base.IdentityUnitRange(2:(N + 1)))
        @test_throws r"^ArgumentError: offset arrays are not supported" solve!(
            off_mat, p, good_mat)
        @test_throws r"^ArgumentError: offset arrays are not supported" solve!(
            good_mat, p, off_mat)
        @test_throws r"^ArgumentError: offset arrays are not supported" solve!(
            off_vec, p, good_vec)
        @test_throws r"^ArgumentError: offset arrays are not supported" solve!(
            good_vec, p, off_vec)
    end
end

@testset "1D and 2D HelmholtzSolverSpline ($T)" for T in (Float64, Float32)
    W = widen(T)

    # 1D Helmholtz across all BCs, degrees 1:3, and parameter regimes.
    @testset "1D" begin
        for deg in 1:3
            m_u = UniformMesh(16, (zero(T), T(1.7)))
            m_g = GradedMesh(16, (zero(T), T(1.7)))
            bases_1d = (
                ("Periodic uniform", BSplineBasis(m_u, deg, Periodic()), true),
                ("Periodic graded", BSplineBasis(m_g, deg, Periodic()), true),
                ("Dirichlet", BSplineBasis(m_u, deg, Dirichlet()), false),
                ("Free", BSplineBasis(m_u, deg, Free()), false),
                ("Neumann", BSplineBasis(m_u, deg, Neumann()), false)
            )
            for (name, b, is_per) in bases_1d
                q = SplineQuadrature(b)
                M = W.(Matrix(mass_matrix(q)))
                K = W.(Matrix(stiffness_matrix(q)))
                n = nbasis(b)
                r = randn(T, n)

                for (α, β) in ((1.0, 0.04), (1.0, 0.0), (2.5, 0.0), (0.0, 1.0), (0.0, 2.5),
                    (2.5, 0.3))
                    if iszero(α) && !is_per && polynomial_reproduction(b) >= 0
                        @test_throws r"^ArgumentError: the stiffness matrix of this basis is singular:" HelmholtzSolverSpline(
                            b, α, β)
                        continue
                    end
                    h = HelmholtzSolverSpline(b, α, β)
                    @test h isa PoissonSolver{T}
                    @test eltype(h) === T
                    @test basis(h) === b
                    @test length(h) == n

                    u = solve(h, r)
                    @test eltype(u) === T

                    A = W(T(α)) * M + W(T(β)) * K
                    rhs_w = W.(r)
                    if iszero(α) && is_per
                        # The periodic deflation removes the load of the mean density,
                        # `(Σr / Σw) w` with `w = M𝟙`; on a uniform mesh `w` is constant.
                        w = M * ones(W, n)
                        rhs_w = rhs_w .- (sum(rhs_w) / sum(w)) .* w
                    end
                    @test backward_error(A, rhs_w, W.(u)) <= 100 * eps(T)

                    # Limit case (0, 1) matches PoissonSolverSpline.
                    if iszero(α) && β == 1.0
                        u_p = solve(PoissonSolverSpline(b), r)
                        @test isapprox(u, u_p; rtol = 16 * eps(T))
                    end

                    # Limit case (1, 0) matches mass_solve!.
                    if α == 1.0 && iszero(β)
                        mop = mass_operator(mass_matrix(q), b; kernel = :reject)
                        u_m = similar(r)
                        mass_solve!(u_m, mop, r)
                        @test isapprox(u, u_m; rtol = 16 * eps(T))
                    end
                end

                # Constant mode exactness when α > 0.
                if polynomial_reproduction(b) >= 0
                    h_pos = HelmholtzSolverSpline(b, T(1.5), T(0.04))
                    r_const = T(1.5) .* (mass_matrix(q) * ones(T, n))
                    u_const = solve(h_pos, r_const)
                    @test norm(u_const .- one(T), Inf) <= 100 * eps(T)
                end

                # Callable RHS in 1D Helmholtz, including cross-precision return type.
                h_c = HelmholtzSolverSpline(b, 1.0, 0.04)
                f1(x) = sin(2 * T(π) * x / T(1.7)) + T(0.5)
                f1_other(x) = T === Float32 ? Float64(f1(x)) : Float32(f1(x))
                u_f = solve(h_c, f1)
                @test eltype(u_f) === T
                @test isapprox(u_f, solve(h_c, loadvector(h_c, f1)); rtol = 8 * eps(T))
                r_fo = discretise(h_c, f1_other)
                u_fo = solve(h_c, f1_other)
                @test eltype(r_fo) === T
                @test eltype(u_fo) === T
                @test isapprox(u_fo, u_f; rtol = T === Float32 ? 8 * eps(T) : 1e-5)
            end
        end

        # A small α / β on a uniform periodic basis keeps its positive constant mode.
        for (n, deg) in ((16, 2), (17, 3))
            b = BSplineBasis(UniformMesh(n, (zero(T), one(T))), deg, Periodic())
            q = SplineQuadrature(b)
            α = T === Float32 ? 1.0f-4 : 1.0e-12
            h = HelmholtzSolverSpline(b, α, one(T))
            A = W(T(α)) * W.(Matrix(mass_matrix(q))) + W.(Matrix(stiffness_matrix(q)))
            r = randn(T, n)
            @test backward_error(A, W.(r), W.(solve(h, r))) <= 100 * eps(T)
            u_const = solve(h, T(α) .* (mass_matrix(q) * ones(T, n)))
            @test norm(u_const .- one(T), Inf) <= 100 * eps(T)
        end
    end

    # 2D Helmholtz across uniform periodic, graded periodic, Dirichlet, mixed, and Free x Neumann.
    @testset "2D" begin
        Lx, Ly = T(1.7), T(2.3)
        for deg in 1:3
            m1_u = UniformMesh(10, (zero(T), Lx))
            m2_u = UniformMesh(14, (zero(T), Ly))
            m1_g = GradedMesh(10, (zero(T), Lx))
            m2_g = GradedMesh(14, (zero(T), Ly))
            bases_2d = (
                ("Uniform Periodic",
                    BSplineBasis(m1_u, deg, Periodic()) ⊗
                    BSplineBasis(m2_u, deg, Periodic()),
                    true),
                ("Graded Periodic",
                    BSplineBasis(m1_g, deg, Periodic()) ⊗
                    BSplineBasis(m2_g, deg, Periodic()),
                    true),
                ("Dirichlet",
                    BSplineBasis(m1_u, deg, Dirichlet()) ⊗
                    BSplineBasis(m2_u, deg, Dirichlet()),
                    false),
                ("Periodic x Dirichlet",
                    BSplineBasis(m1_u, deg, Periodic()) ⊗
                    BSplineBasis(m2_u, deg, Dirichlet()),
                    false),
                ("Free x Neumann",
                    BSplineBasis(m1_u, deg, Free()) ⊗ BSplineBasis(m2_u, deg, Neumann()),
                    false)
            )
            for (name, B, is_per_per) in bases_2d
                Q = TensorProductQuadrature(B)
                M, K = kronecker_operators(Q, W)
                R = randn(T, size(B))

                for (α, β) in ((1.0, 0.04), (1.0, 0.0), (2.5, 0.0), (0.0, 1.0), (0.0, 2.5),
                    (2.5, 0.3))
                    b1, b2 = bases(B)
                    if iszero(α) && !is_per_per &&
                       polynomial_reproduction(b1) >= 0 && polynomial_reproduction(b2) >= 0
                        @test_throws r"^ArgumentError: the 2D stiffness matrix of this basis is singular:" HelmholtzSolverSpline(
                            B, α, β)
                        continue
                    end

                    h = HelmholtzSolverSpline(B, α, β)
                    @test h isa PoissonSolver{T}
                    @test eltype(h) === T
                    @test basis(h) === B
                    @test size(h) == size(B)
                    @test size(h, 1) == size(B, 1) && size(h, 2) == size(B, 2) &&
                          size(h, 3) == 1
                    @test_throws r"^BoundsError: attempt to access" size(h, 0)
                    @test length(h) == nbasis(B)

                    U = solve(h, R)
                    @test eltype(U) === T
                    @test size(U) == size(B)

                    A = W(T(α)) * M + W(T(β)) * K
                    rhs_w = iszero(α) && is_per_per ? project_periodic_rhs(Q, R, W) :
                            W.(vec(R))
                    @test backward_error(A, rhs_w, W.(vec(U))) <= 100 * eps(T)

                    # Flat vector solve agrees with matrix solve.
                    u_v = solve(h, vec(copy(R)))
                    @test eltype(u_v) === T
                    @test isapprox(u_v, vec(U); rtol = 8 * eps(T))

                    # Limit (0, 1) matches PoissonSolverSpline.
                    if iszero(α) && β == 1.0
                        U_p = solve(PoissonSolverSpline(B), R)
                        @test isapprox(U, U_p; rtol = 16 * eps(T))
                    end

                    # Limit (1, 0) matches mass solve.
                    if α == 1.0 && iszero(β)
                        u_m = similar(vec(R))
                        mass_solve!(u_m, mass_operator(Q), vec(R))
                        @test isapprox(vec(U), u_m; rtol = 16 * eps(T))
                    end
                end

                # Constant mode exactness when α > 0 in 2D on both FFT and Eigen paths.
                # Also check small α / β = 1e-3 so any unpinned Float32 graded-mesh round-off in
                # λ1[1] or λ2[1] causes a large error on mode (1, 1).
                b1, b2 = bases(B)
                if polynomial_reproduction(b1) >= 0 && polynomial_reproduction(b2) >= 0
                    q1, q2 = quadratures(Q)
                    M_ones = (Matrix(mass_matrix(q1)) * ones(T, size(B, 1))) *
                             transpose(Matrix(mass_matrix(q2)) * ones(T, size(B, 2)))
                    for (α_c, β_c, tol) in (
                        (T(1.5), T(0.04), 100 * eps(T)),
                        (T(1e-3), one(T), 500 * eps(T))
                    )
                        h_pos = HelmholtzSolverSpline(B, α_c, β_c)
                        U_const = solve(h_pos, α_c .* M_ones)
                        @test norm(U_const .- one(T), Inf) <= tol
                    end
                end
            end
        end

        # Callable RHS in 2D Helmholtz (both 2-arg and 1-arg, for solve and loadvector).
        B = BSplineBasis(UniformMesh(10, (zero(T), Lx)), 2, Periodic()) ⊗
            BSplineBasis(UniformMesh(12, (zero(T), Ly)), 2, Periodic())
        h = HelmholtzSolverSpline(B, 1.0, 0.04)
        f2(x, y) = sin(2 * T(π) * x / Lx) * cos(2 * T(π) * y / Ly) + one(T)
        f1(pt) = f2(pt[1], pt[2])
        R2 = loadvector(h, f2)
        R1 = loadvector(h, f1)
        @test eltype(R2) === T && eltype(R1) === T
        @test size(R2) == size(B) && size(R1) == size(B)
        @test isapprox(R1, R2; rtol = 8 * eps(T))
        U2 = solve(h, f2)
        U1 = solve(h, f1)
        @test eltype(U2) === T && eltype(U1) === T
        @test isapprox(U2, U1; rtol = 8 * eps(T))
        @test isapprox(U2, solve(h, R2); rtol = 8 * eps(T))
        @test isapprox(U1, solve(h, R1); rtol = 8 * eps(T))
    end

    # Parameter guards and rejected inputs.
    @testset "rejected parameters and dimensions" begin
        b1 = BSplineBasis(UniformMesh(10, (zero(T), one(T))), 2, Periodic())
        B2 = b1 ⊗ BSplineBasis(UniformMesh(12, (zero(T), one(T))), 2, Periodic())
        for b in (b1, B2)
            for (α, β) in ((-1.0, 1.0), (1.0, -0.1), (0.0, 0.0),
                (NaN, 1.0), (1.0, NaN), (Inf, 1.0), (1.0, Inf), (-Inf, 1.0))
                @test_throws r"^ArgumentError: HelmholtzSolverSpline" HelmholtzSolverSpline(b, α, β)
            end
        end
        if T === Float32
            # The check is made in the solver's element type: a Float64 value that overflows to
            # Inf32 is rejected.
            for b in (b1, B2)
                @test_throws r"^ArgumentError: HelmholtzSolverSpline requires finite non-negative α and β in Float32, not both zero; got α = 1\.0e40, β = 1\.0$" HelmholtzSolverSpline(
                    b, 1e40, 1.0)
            end
        end
        # A negative value is refused even where it rounds to zero in the solver's element type.
        tiny = T === Float32 ? 1e-46 : big(10.0)^-400
        for b in (b1, B2)
            @test_throws r"^ArgumentError: HelmholtzSolverSpline requires finite non-negative" HelmholtzSolverSpline(
                b, -tiny, 1.0)
            @test_throws r"^ArgumentError: HelmholtzSolverSpline requires finite non-negative" HelmholtzSolverSpline(
                b, 1.0, -tiny)
        end
        # Signed negative zero is zero and accepted when the other parameter is positive.
        @test iszero(HelmholtzSolverSpline(b1, -zero(T), one(T)).α)
        @test iszero(HelmholtzSolverSpline(B2, one(T), -zero(T)).β)

        # Singular α == 0 on Free x Free.
        bf = BSplineBasis(UniformMesh(8, (zero(T), one(T))), 2, Free())
        @test_throws r"^ArgumentError: the stiffness matrix of this basis is singular:" HelmholtzSolverSpline(
            bf, 0.0, 1.0)
        @test_throws r"^ArgumentError: the 2D stiffness matrix of this basis is singular:" HelmholtzSolverSpline(
            bf ⊗ bf, 0.0, 1.0)

        # The stiffness term needs an H¹-conforming basis, so with β > 0 a basis of degree 0 is
        # rejected also when α > 0. With β == 0 the solver is the L² projection and accepts it.
        m8 = UniformMesh(8, (zero(T), one(T)))
        m10 = UniformMesh(10, (zero(T), one(T)))
        for (b, N) in ((BSplineBasis(m8, 0, Periodic()), 1),
            (BSplineBasis(m8, 0, Dirichlet()), 1),
            (BSplineBasis(m8, 0, Periodic()) ⊗ BSplineBasis(m10, 2, Dirichlet()), 2),
            (BSplineBasis(m10, 2, Dirichlet()) ⊗ BSplineBasis(m8, 0, Dirichlet()), 2))
            @test_throws r"^ArgumentError: a basis of degree 0 \(order 1\) is not H¹-conforming" HelmholtzSolverSpline(
                b, one(T), one(T))
            @test HelmholtzSolverSpline(b, one(T), zero(T)) isa HelmholtzSolverSpline{T, N}
        end

        # DimensionMismatch on 1D and 2D Helmholtz solve!.
        h1 = HelmholtzSolverSpline(b1, 1.0, 0.04)
        @test_throws r"^DimensionMismatch: the solver has .* degrees of freedom" solve!(
            zeros(T, 3), h1, zeros(T, length(h1)))
        @test_throws r"^DimensionMismatch: the solver has .* degrees of freedom" solve!(
            zeros(T, length(h1)), h1, zeros(T, 3))

        h2 = HelmholtzSolverSpline(B2, 1.0, 0.04)
        @test_throws r"^DimensionMismatch: 2D solver expects" solve!(
            zeros(T, size(B2, 2), size(B2, 1)), h2, zeros(T, size(B2)))
        @test_throws r"^DimensionMismatch: 2D solver expects" solve!(
            zeros(T, nbasis(B2) - 1), h2, zeros(T, nbasis(B2)))
    end
end

# FFTW transforms only Float32 and Float64, so a uniform periodic basis of another element type
# takes the factorisation path, SimpleSplines' unpivoted cyclic banded LU. The backward error is
# evaluated with 512-bit BigFloat arithmetic, twice the default precision of BigFloat. The
# bound, first order in the solver's unit roundoff `u = eps(T) / 2`: the LU of an m × m matrix
# solves with `|ΔA| ≤ 3m u |L||U|`, and `‖|L||U|‖∞ = g ‖A‖∞` with the growth `g` of the exact
# factors (1.63 for the Poisson minor, 2.35 for `M + K`); rounding the solution adds `u`. The
# Poisson solve adds, for a mean-free `r` as here, `(2n + 2p + 3) u` for the mass-weighted
# mean removal, `2(n + 2) u` for SimpleSplines' projection of the right-hand side, `2u` for the
# two shifts of the solution by a constant, and `3κ u` because the rounded `K` has `𝟙` in its
# kernel only up to `‖K𝟙‖∞ = κ u ‖K‖∞` (κ = 0.94 in Float16, 1.5 in BigFloat). At n = 16 the
# bounds are 57 eps(T) (Helmholtz) and 78 to 79 eps(T) (Poisson); measured are 0.54 and 0.68
# eps(Float16), 0.46 and 2.05 eps(BigFloat). The solution of the other operator must fail the
# same bound, and does in BigFloat by a factor of more than 1e149. In Float16 it passes, at 2.9
# eps(Float16): `M` is O(h²) against `K` in the norm, so no rounding bound of this check
# separates the two operators in Float16.
@testset "1D uniform periodic spline solvers in $T take the factorisation path" for T in (
    Float16, BigFloat)
    n, p = 16, 3
    b = PeriodicBSplineBasis(UniformMesh(n, (zero(T), one(T))), p)
    q = SplineQuadrature(b)
    r = T.(sin.(2π .* (1:n) ./ n))
    u_T = eps(T) / 2
    solvers = (("Poisson", PoissonSolverSpline(b), 0, 1),
        ("Helmholtz", HelmholtzSolverSpline(b, 1, 1), 1, 1))
    solutions = [solve(s, r) for (_, s, _, _) in solvers]
    for (i, (name, solver, α, β)) in enumerate(solvers)
        @testset "$name" begin
            u = solutions[i]
            @test eltype(u) === T
            setprecision(BigFloat, 512) do
                M = BigFloat.(Matrix(mass_matrix(q)))
                K = BigFloat.(Matrix(stiffness_matrix(q)))
                A = α * M + β * K
                rhs_w = BigFloat.(r)
                function growth(B)
                    F = lu(B, NoPivot())
                    return opnorm(abs.(F.L) * abs.(F.U), Inf) / opnorm(B, Inf)
                end
                if iszero(α)
                    # The periodic deflation removes the load of the mean density.
                    w = M * ones(BigFloat, n)
                    rhs_w = rhs_w .- (sum(rhs_w) / sum(w)) .* w
                    κ = norm(K * ones(BigFloat, n), Inf) / (u_T * opnorm(K, Inf))
                    tol = (3(n - 1) * growth(A[2:end, 2:end]) + 1 + (2n + 2p + 3) +
                           2(n + 2) + 2 + 3κ) * u_T
                else
                    tol = (3n * growth(A) + 1) * u_T
                end
                @test backward_error(A, rhs_w, BigFloat.(u)) < tol
                if T === BigFloat
                    @test backward_error(A, rhs_w, BigFloat.(solutions[3 - i])) >= tol
                end
            end
        end
    end
end

# The eigenvalues of a symmetric circulant band `c[1] = a`, `c[2] = c[n] = b`,
# `c[3] = c[n - 1] = d` are `a + 2b cos(2πm/n) + 2d cos(4πm/n)`. The reference is formed in
# BigFloat from the rounded entries. The phase is reduced modulo `n` before it is divided by `n`
# in `T`: without the reduction, the quotient of the entries near `j = n` is close to `n` at
# `n = 1000`, and its rounding moves an eigenvalue by about 140 units of the bound's
# `eps(T) (|a| + 2|b| + 2|d|)`, against about 1 with it. A power of two as `n` divides exactly
# and would hide that rounding. The bound, with `u = eps(T) / 2` and `S = |a| + 2|b| + 2|d|`:
# the quotient `x < 2` rounds by at most `2u`, which moves `cospi(x)` by at most `2πu`; `cospi`
# rounds by `u`, each product by `u |cⱼ|`, and the four additions of the five terms by `4u S`.
# In all `(6 + 2π) u S ≈ 6.2 eps(T) S`, below the asserted `8 eps(T) S`.
@testset "circulant half spectrum in $T, n = $n" for T in (Float64, Float32),
    n in (17, 1000)

    a, b, d = T(2.5), T(-0.75), T(0.125)
    c = zeros(T, n)
    c[1] = a
    c[2] = c[n] = b
    c[3] = c[n - 1] = d
    ĉ = PoissonSolvers._circulant_half_spectrum(c)
    @test ĉ isa Vector{T}
    @test length(ĉ) == n ÷ 2 + 1
    ref = [big(a) + 2 * big(b) * cospi(big(2m) / n) + 2 * big(d) * cospi(big(4m) / n)
           for m in 0:(n ÷ 2)]
    @test maximum(abs.(big.(ĉ) .- ref)) <= 8 * eps(T) * (abs(a) + 2 * abs(b) + 2 * abs(d))
end

@testset "2D Potential ($T)" for T in (Float64, Float32)
    Lx, Ly = one(T), one(T)
    B_per = BSplineBasis(UniformMesh(12, (zero(T), Lx)), 3, Periodic()) ⊗
            BSplineBasis(UniformMesh(14, (zero(T), Ly)), 3, Periodic())
    B_dir = BSplineBasis(UniformMesh(12, (zero(T), Lx)), 3, Dirichlet()) ⊗
            BSplineBasis(UniformMesh(14, (zero(T), Ly)), 3, Dirichlet())

    u_per(x, y) = sin(2 * T(π) * x) * cos(2 * T(π) * y)
    ux_per(x, y) = 2 * T(π) * cos(2 * T(π) * x) * cos(2 * T(π) * y)
    uy_per(x, y) = -2 * T(π) * sin(2 * T(π) * x) * sin(2 * T(π) * y)
    uxy_per(x, y) = -4 * T(π)^2 * cos(2 * T(π) * x) * sin(2 * T(π) * y)
    f_per(x, y) = 8 * T(π)^2 * sin(2 * T(π) * x) * cos(2 * T(π) * y)

    u_dir(x, y) = sin(T(π) * x) * sin(2 * T(π) * y)
    ux_dir(x, y) = T(π) * cos(T(π) * x) * sin(2 * T(π) * y)
    uy_dir(x, y) = 2 * T(π) * sin(T(π) * x) * cos(2 * T(π) * y)
    uxy_dir(x, y) = 2 * T(π)^2 * cos(T(π) * x) * cos(2 * T(π) * y)
    f_dir(x, y) = 5 * T(π)^2 * sin(T(π) * x) * sin(2 * T(π) * y)

    for (label, B, u, ux, uy, uxy, f) in (
        ("Periodic", B_per, u_per, ux_per, uy_per, uxy_per, f_per),
        ("Dirichlet", B_dir, u_dir, ux_dir, uy_dir, uxy_dir, f_dir)
    )
        @testset "$label" begin
            # Default zero constructor.
            p0 = Potential(B)
            @test basis(p0) === B
            @test coefficients(p0) isa Matrix{T}
            @test rhs(p0) isa Matrix{T}
            @test size(coefficients(p0)) == size(B)
            @test size(rhs(p0)) == size(B)
            @test all(iszero, coefficients(p0))
            @test all(iszero, rhs(p0))
            @test p0(T(0.3), T(0.4)) == zero(T)
            @test p0((T(0.3), T(0.4))) == zero(T)

            # Construction from 2-arg callable, 1-arg tuple callable, Matrix RHS, and flat Vector RHS.
            p = Potential(B, f)
            p_tup = Potential(B, pt -> f(pt[1], pt[2]))
            R = discretise(p.solver, f)
            p_mat = Potential(B, R)
            p_vec = Potential(B, vec(copy(R)))

            for pot in (p, p_tup, p_mat, p_vec)
                @test coefficients(pot) isa Matrix{T}
                @test rhs(pot) isa Matrix{T}
                @test isapprox(coefficients(pot), coefficients(p); rtol = 8 * eps(T))
            end

            # Point and mixed-derivative evaluation, type stability.
            x0, y0 = T(0.31), T(0.67)
            @test @inferred(p(x0, y0)) isa T
            @test @inferred(p((x0, y0))) isa T
            @test @inferred(p(x0, y0, (1, 0))) isa T
            @test @inferred(p((x0, y0), (1, 0))) isa T
            @test @inferred(p(x0, y0, (0, 1))) isa T
            @test @inferred(p(x0, y0, (1, 1))) isa T

            @test p(x0, y0) == p((x0, y0))
            @test p(x0, y0, (1, 0)) == p((x0, y0), (1, 0))
            @test p(x0, y0, (0, 1)) == p((x0, y0), (0, 1))
            @test p(x0, y0, (1, 0)) == derivative(p, 1)((x0, y0))
            @test p(x0, y0, (0, 1)) == derivative(p, 2)((x0, y0))

            # Mixed coordinate types and non-Int derivative tuples.
            @test @inferred(p(0, y0)) === p(zero(T), y0)
            @test @inferred(p(x0, 0)) === p(x0, zero(T))
            @test @inferred(p((0, y0))) === p(zero(T), y0)
            @test @inferred(p((x0, 0))) === p(x0, zero(T))
            @test @inferred(p(0, 0)) === p(zero(T), zero(T))
            @test @inferred(p(x0, y0, (Int32(1), Int32(0)))) === p(x0, y0, (1, 0))
            @test @inferred(p((x0, y0), (Int32(0), Int32(1)))) === p(x0, y0, (0, 1))
            @test @inferred(p(0, y0, (Int32(1), Int64(0)))) === p(zero(T), y0, (1, 0))
            @test @inferred(p((0, y0), (Int32(1), Int64(0)))) === p(zero(T), y0, (1, 0))
            @test isapprox(
                derivative(p, (Int32(1), Int32(0)))((x0, y0)), p(x0, y0, (1, 0));
                rtol = 8 * eps(T))
            @test isapprox(
                derivative(p, (Int32(0), Int64(1)))((x0, y0)), p(x0, y0, (0, 1));
                rtol = 8 * eps(T))

            @test isapprox(p(x0, y0), u(x0, y0); atol = T(1e-3))
            @test isapprox(p(x0, y0, (1, 0)), ux(x0, y0); atol = T(1e-2))
            @test isapprox(p(x0, y0, (0, 1)), uy(x0, y0); atol = T(1e-2))
            @test isapprox(p(x0, y0, (1, 1)), uxy(x0, y0); atol = T(5e-2))

            # In-place update! and PoissonSolution share the coefficients matrix.
            c_shared = copy(coefficients(p))
            sol_shared = PoissonSolvers.PoissonSolution(B, c_shared)
            @test coefficients(sol_shared) === c_shared
            @test isapprox(sol_shared((x0, y0)), u(x0, y0); atol = T(1e-3))
            fill!(c_shared, zero(T))
            @test sol_shared((x0, y0)) == zero(T)

            c_ref = coefficients(p)
            @test update!(p, zero(R)) === p
            @test coefficients(p) === c_ref
            @test all(iszero, c_ref)
            @test p(x0, y0) == zero(T)

            # Update with flat vector RHS writes through to p(x, y).
            @test update!(p, vec(copy(R))) === p
            @test coefficients(p) === c_ref
            @test isapprox(p(x0, y0), u(x0, y0); atol = T(1e-3))

            # Update with matrix RHS.
            @test update!(p, T(2) .* R) === p
            @test coefficients(p) === c_ref
            @test isapprox(p(x0, y0), T(2) * u(x0, y0); atol = T(2e-3))

            # Update with callable RHS.
            @test update!(p, f) === p
            @test coefficients(p) === c_ref
            @test isapprox(p(x0, y0), u(x0, y0); atol = T(1e-3))

            # Default update!(p) solves from stored zero rhs(p).
            @test update!(p) === p
            @test coefficients(p) === c_ref
            @test all(iszero, coefficients(p))
            @test p(x0, y0) == zero(T)

            # Default update!(p) solves from a nonzero stored rhs(p), not from the last argument.
            copyto!(rhs(p), R)
            @test update!(p, T(2) .* R) === p
            @test update!(p) === p
            @test coefficients(p) === c_ref
            @test isapprox(coefficients(p), coefficients(p_mat); rtol = 8 * eps(T))
            @test isapprox(p(x0, y0), u(x0, y0); atol = T(1e-3))
        end
    end

    # Disjointness with 1D Potential(b)(x::Number, d::Integer).
    p1d = Potential(PeriodicBasisSpline((zero(T), one(T)), 4, 16),
        x -> 4 * T(π)^2 * sin(2 * T(π) * x))
    @test @inferred(p1d(T(0.25), 1)) isa T
    @test isapprox(p1d(T(0.25), 1), 2 * T(π) * cos(2 * T(π) * T(0.25)); atol = T(2e-2))
end

@testset "type stability and zero allocations ($T)" for T in (Float64, Float32)
    B_fft = BSplineBasis(UniformMesh(10, (zero(T), one(T))), 3, Periodic()) ⊗
            BSplineBasis(UniformMesh(12, (zero(T), T(1.5))), 2, Periodic())
    B_eig = BSplineBasis(UniformMesh(10, (zero(T), one(T))), 3, Dirichlet()) ⊗
            BSplineBasis(UniformMesh(12, (zero(T), T(1.5))), 2, Dirichlet())

    # 2D PoissonSolverSpline (FFT and Eigen) and 2D HelmholtzSolverSpline (FFT and Eigen).
    for B in (B_fft, B_eig)
        for solver in (PoissonSolverSpline(B), HelmholtzSolverSpline(B, T(1.0), T(0.04)))
            R_mat = randn(T, size(B))
            U_mat = similar(R_mat)
            R_vec = vec(copy(R_mat))
            U_vec = similar(R_vec)
            N = nbasis(B)
            buf = randn(T, N + 4)
            v_in = view(buf, 2:(N + 1))
            v_out = view(similar(buf), 3:(N + 2))
            n1, n2 = size(B)
            S_in = view(randn(T, 2n1, n2), 1:2:(2n1), :)
            S_out = view(zeros(T, 2n1, n2), 1:2:(2n1), :)
            # Column blocks: contiguous views, strided like a matrix of `size(B)`.
            C_in = view(T.(randn(n1, n2 + 2)), :, 2:(n2 + 1))
            C_out = view(zeros(T, n1, n2 + 2), :, 2:(n2 + 1))

            @test @inferred(solve!(U_mat, solver, R_mat)) isa Matrix{T}
            @test @inferred(solve!(U_vec, solver, R_vec)) isa Vector{T}
            @test @inferred(solve!(v_out, solver, v_in)) === v_out
            @test @inferred(solve!(U_mat, solver, U_mat)) === U_mat
            @test @inferred(solve!(S_out, solver, S_in)) === S_out
            @test isapprox(S_out, solve(solver, copy(S_in)); rtol = 8 * eps(T))
            @test @inferred(solve!(C_out, solver, C_in)) === C_out
            @test isapprox(C_out, solve(solver, copy(C_in)); rtol = 8 * eps(T))

            if measured()
                @test allocations(solve!, C_out, solver, C_in) == 0
                @test allocations(solve!, U_mat, solver, R_mat) == 0
                @test allocations(solve!, U_vec, solver, R_vec) == 0
                @test allocations(solve!, v_out, solver, v_in) == 0
                @test allocations(solve!, U_mat, solver, U_mat) == 0
                @test allocations(solve!, S_out, solver, S_in) == 0
            end
            @test allocations((u, s, r) -> similar(r), U_mat, solver, R_mat) > 0
        end

        # 2D Potential update! with matrix, flat vector, and stored rhs.
        pot = Potential(B)
        R_mat = randn(T, size(B))
        R_vec = vec(copy(R_mat))
        @test @inferred(update!(pot, R_mat)) === pot
        @test @inferred(update!(pot, R_vec)) === pot
        @test @inferred(update!(pot)) === pot

        if measured()
            @test allocations(update!, pot, R_mat) == 0
            @test allocations(update!, pot, R_vec) == 0
            @test allocations(update!, pot) == 0
        end
        @test allocations((p, r) -> similar(r), pot, R_mat) > 0
    end

    # 1D HelmholtzSolverSpline on uniform periodic (CirculantMass) and bounded (BandedMass).
    m = UniformMesh(16, (zero(T), one(T)))
    for b in (BSplineBasis(m, 3, Periodic()), BSplineBasis(m, 3, Dirichlet()),
        BSplineBasis(m, 3, Free()), BSplineBasis(m, 3, Neumann()))
        h = HelmholtzSolverSpline(b, T(1.0), T(0.04))
        n = length(h)
        r = T.(randn(n))
        u = similar(r)
        # Contiguous views into longer vectors.
        r_view = view(T.(randn(n + 2)), 2:(n + 1))
        u_view = view(zeros(T, n + 2), 2:(n + 1))
        @test @inferred(solve!(u, h, r)) isa Vector{T}
        @test @inferred(solve!(u_view, h, r_view)) === u_view
        @test isapprox(u_view, solve(h, copy(r_view)); rtol = 8 * eps(T))
        if measured()
            @test allocations(solve!, u, h, r) == 0
            @test allocations(solve!, u_view, h, r_view) == 0
        end
        @test allocations((u, s, r) -> similar(r), u, h, r) > 0
    end
end

# Five bases of the public operator, over 8 × 12-cell meshes so that the two axes differ in
# length: 8 × 12 functions periodic ⊗ periodic, 8 × 13 with a Dirichlet second axis.
function operator_bases(T)
    d1 = (zero(T), T(1.7))
    d2 = (zero(T), T(2.3))
    return (
        "uniform Dirichlet" =>
            BSplineBasis(UniformMesh(8, d1), 2, Dirichlet()) ⊗
            BSplineBasis(UniformMesh(12, d2), 3, Dirichlet()),
        "graded Dirichlet" =>
            BSplineBasis(GradedMesh(8, d1), 2, Dirichlet()) ⊗
            BSplineBasis(GradedMesh(12, d2), 3, Dirichlet()),
        "uniform periodic" =>
            BSplineBasis(UniformMesh(8, d1), 2, Periodic()) ⊗
            BSplineBasis(UniformMesh(12, d2), 3, Periodic()),
        "graded periodic" =>
            BSplineBasis(GradedMesh(8, d1), 2, Periodic()) ⊗
            BSplineBasis(GradedMesh(12, d2), 3, Periodic()),
        "uniform periodic x Dirichlet" =>
            BSplineBasis(UniformMesh(8, d1), 2, Periodic()) ⊗
            BSplineBasis(UniformMesh(12, d2), 3, Dirichlet()))
end

# A fixed, non-symmetric right-hand side in Float64, rounded on assignment by the caller.
function operator_data(n1, n2)
    [sin(1.3 * i + 0.7 * j^2) + cos(0.37 * i * j) for i in 1:n1, j in 1:n2]
end

errmsg(f) =
    try
        f()
        "no error"
    catch e
        sprint(showerror, e)
    end

@testset "public SplineOperator2DEigen: public, documented, no Helmholtz parameters" begin
    @test Base.ispublic(PoissonSolvers, :SplineOperator2DEigen)
    @test !Base.isexported(PoissonSolvers, :SplineOperator2DEigen)
    @test Base.Docs.hasdoc(PoissonSolvers, :SplineOperator2DEigen)
    @test hasmethod(SplineOperator2DEigen, Tuple{TensorProductBasis{Float64, 2}})
    @test !hasmethod(SplineOperator2DEigen,
        Tuple{TensorProductBasis{Float64, 2}, Float64, Float64})
    doc = string(@doc PoissonSolvers.SplineOperator2DEigen)
    for word in ("SplineOperator2DEigen(b::TensorProductBasis", "solve!", "reentrant",
        "Float16", "BigFloat", "MethodError", "deflat")
        @test occursin(word, doc)
    end
end

@testset "public SplineOperator2DEigen ($T)" for T in (Float64, Float32)
    W = T === Float64 ? BigFloat : Float64
    S = T === Float64 ? Float32 : Float64
    for (label, B) in operator_bases(T)
        op = SplineOperator2DEigen(B)
        p = PoissonSolverSpline(B)
        n1, n2 = size(B)
        N = n1 * n2
        R = T.(operator_data(n1, n2))
        periodic = all(b -> b isa PeriodicBSplineBasis, bases(B))

        # Always the eigen operator, inferred, whatever the mesh; a uniform periodic basis too,
        # where PoissonSolverSpline takes the spectral path.
        @test typeof(op) === SplineOperator2DEigen{T}
        @test isconcretetype(typeof(op))
        @test Base.return_types(SplineOperator2DEigen, (typeof(B),)) ==
              Any[SplineOperator2DEigen{T}]
        @test @inferred(SplineOperator2DEigen(B)) isa SplineOperator2DEigen{T}
        @test eltype(op) === T
        @test eltype(typeof(op)) === T
        @test size(op) === size(B)

        # The same operator as PoissonSolverSpline's eigen path, bit for bit.
        if p.operator isa SplineOperator2DEigen
            @test op.V1 == p.operator.V1
            @test op.V2 == p.operator.V2
            @test isequal(op.inv_eig, p.operator.inv_eig)
            @test isequal(solve!(similar(R), op, R), solve(p, R))
        end

        # Deflation exactly when both axes are periodic.
        @test iszero(op.inv_eig[1, 1]) == periodic
        @test all(isfinite, op.inv_eig)

        # The Galerkin system K u = r, with the load of the mean density removed when periodic,
        # by its normwise backward error in wider precision.
        U = solve!(Matrix{T}(undef, n1, n2), op, R)
        Q = TensorProductQuadrature(B)
        M, K = kronecker_operators(Q, W)
        r = periodic ? project_periodic_rhs(Q, R, W) : W.(vec(R))
        u = W.(vec(U))
        @test backward_error(K, r, u) <= 64 * eps(T)
        if periodic
            @test abs(sum(M * u)) <= 64 * eps(T) * sum(abs, M * abs.(u))
        end

        # Buffers: Matrix and flat Vector in every combination, and aliased.
        @test solve!(Matrix{T}(undef, n1, n2), op, vec(copy(R))) == U
        @test solve!(Vector{T}(undef, N), op, R) == vec(U)
        v = Vector{T}(undef, N)
        @test solve!(v, op, vec(copy(R))) === v
        @test v == vec(U)
        A = copy(R)
        @test solve!(A, op, A) === A
        @test A == U
        a = vec(copy(R))
        @test solve!(a, op, a) === a
        @test a == vec(U)

        # Zero, NaN and Inf right-hand sides.
        @test all(iszero, solve!(fill(T(7), n1, n2), op, zeros(T, n1, n2)))
        Rn = copy(R)
        Rn[2, 3] = T(NaN)
        @test any(isnan, solve!(similar(R), op, Rn))
        Ri = copy(R)
        Ri[2, 3] = T(Inf)
        @test !all(isfinite, solve!(similar(R), op, Ri))

        # Linear in the right-hand side, and finite for subnormal entries.
        for s in (T(3.7e8), T(3.7e-8))
            @test isapprox(solve!(similar(R), op, s .* R), s .* U; rtol = 8 * eps(T))
        end
        @test all(isfinite, solve!(similar(R), op, (floatmin(T) / 3) .* R))

        # Wrong shapes: PoissonSolverSpline's messages, the result untouched.
        offset = view(zeros(T, N + 2), Base.IdentityUnitRange(2:(N + 1)))
        for (out, rhs) in ((zeros(T, n1 + 1, n2), R),
            (fill(T(42), n1, n2), zeros(T, n2, n1)),
            (zeros(T, N - 1), vec(R)),
            (fill(T(42), N), zeros(T, N + 1)),
            (zeros(T, n1, n2), offset))
            keep = copy(out)
            msg = errmsg(() -> solve!(out, op, rhs))
            @test startswith(msg, "DimensionMismatch: 2D solver expects") ||
                  startswith(msg, "ArgumentError: offset arrays are not supported")
            @test msg == errmsg(() -> solve!(copy(keep), p, rhs))
            @test isequal(out, keep)
        end

        # Wrong element types: PoissonSolverSpline's messages, the result untouched.
        for (out, rhs) in ((fill(T(42), n1, n2), S.(R)), (fill(S(42), n1, n2), R),
            (fill(T(42), n1, n2), round.(Int, R)), (fill(T(42), n1, n2), complex.(R)),
            (fill(T(42), n1, n2), Matrix{Any}(R)), (fill(T(42), n1, n2), Matrix{Real}(R)),
            (fill(T(42), n1, n2), R .> 0), (Matrix{Any}(fill(T(42), n1, n2)), R))
            keep = copy(out)
            msg = errmsg(() -> solve!(out, op, rhs))
            @test startswith(msg, "ArgumentError: the solver has element type $T, but the")
            @test msg == errmsg(() -> solve!(copy(keep), p, rhs))
            @test isequal(out, keep)
        end
        @test_throws "the solver has element type $T, but the right-hand side has $S; " *
                     "convert it to $T" solve!(zeros(T, n1, n2), op, S.(R))

        # A callable right-hand side has no method.
        @test_throws r"^MethodError: no method matching solve!\(" solve!(
            similar(R), op, (x, y) -> x * y)

        # Zero allocations on preallocated buffers.
        if measured()
            r = vec(copy(R))
            @test allocations(solve!, similar(R), op, R) == 0
            @test allocations(solve!, similar(r), op, r) == 0
            @test allocations(solve!, similar(R), op, r) == 0
            @test allocations(solve!, similar(r), op, R) == 0
            @test allocations(solve!, copy(R), op, R) == 0
            @test allocations(solve!, R, op, R) == 0
        end
    end

    # Rejected bases: PoissonSolverSpline's messages.
    m1 = UniformMesh(8, (zero(T), one(T)))
    m2 = UniformMesh(10, (zero(T), one(T)))
    for (p1, bc1, p2, bc2) in ((0, Periodic(), 0, Periodic()),
        (0, Periodic(), 2, Dirichlet()),
        (2, Dirichlet(), 0, Dirichlet()),
        (0, Free(), 2, Free()),
        (2, Free(), 2, Free()),
        (2, Neumann(), 2, Neumann()),
        (2, Periodic(), 2, Free()),
        (2, Free(), 2, Periodic()))
        B = BSplineBasis(m1, p1, bc1) ⊗ BSplineBasis(m2, p2, bc2)
        msg = errmsg(() -> SplineOperator2DEigen(B))
        @test startswith(msg, "ArgumentError: ")
        @test msg == errmsg(() -> PoissonSolverSpline(B))
    end
end

@testset "public SplineOperator2DEigen: Float16, BigFloat, Rational and the smallest bases" begin
    for bc in (Periodic(), Dirichlet())
        b = BSplineBasis(UniformMesh(8, (zero(Float16), one(Float16))), 2, bc)
        B = b ⊗ b
        op = SplineOperator2DEigen(B)
        @test typeof(op) === SplineOperator2DEigen{Float16}
        R = Float16.(operator_data(size(B)...))
        U = solve!(zeros(Float16, size(B)), op, R)
        @test all(isfinite, U)
        # PoissonSolverSpline takes the eigen path in Float16 on every basis.
        @test isequal(U, solve(PoissonSolverSpline(B), R))

        bb = BSplineBasis(UniformMesh(8, (zero(BigFloat), one(BigFloat))), 2, bc)
        err = try
            SplineOperator2DEigen(bb ⊗ bb)
            nothing
        catch e
            e
        end
        @test err isa MethodError && err.f === LinearAlgebra.eigen!
    end

    br = BSplineBasis(UniformMesh(4, (0 // 1, 1 // 1)), 2, Dirichlet())
    # The default `eigtype` of a `Rational{Int}` basis is no `AbstractFloat`, so no method of the
    # keyword body matches. Its name and the printed argument types differ between Julia versions,
    # so the test reads the default from the error's arguments.
    err = try
        SplineOperator2DEigen(br ⊗ br)
        nothing
    catch e
        e
    end
    @test err isa MethodError && first(err.args) === Rational{Int}
    bi = BSplineBasis(UniformMesh(4, (0, 1)), 2, Dirichlet())
    @test typeof(SplineOperator2DEigen(bi ⊗ bi)) === SplineOperator2DEigen{Float64}

    # One function: u = r / K[1, 1].
    b1 = BSplineBasis(UniformMesh(2, (0.0, 1.0)), 1, Dirichlet())
    op = SplineOperator2DEigen(b1 ⊗ b1)
    @test size(op) == (1, 1)
    _, K = kronecker_operators(TensorProductQuadrature(b1 ⊗ b1), Float64)
    @test isapprox(solve!(zeros(1, 1), op, ones(1, 1))[1], 1 / K[1, 1]; rtol = 8 * eps())
    # Two periodic functions per axis: the constant load is deflated and solves to zero.
    bp = BSplineBasis(UniformMesh(2, (0.0, 1.0)), 1, Periodic())
    op = SplineOperator2DEigen(bp ⊗ bp)
    @test size(op) == (2, 2)
    @test norm(solve!(zeros(2, 2), op, ones(2, 2)), Inf) <= 8 * eps()
end

# Small graded bases for the `eigtype` keyword: 5 × 7 Dirichlet or 6 × 5 periodic functions.
function eigtype_basis(T, L = 1; periodic = false)
    bc = periodic ? Periodic() : Dirichlet()
    return BSplineBasis(GradedMesh(6, (zero(T), T(L))), 2, bc) ⊗
           BSplineBasis(GradedMesh(5, (zero(T), T(L))), 3, bc)
end

# The eigenvectors of the generalised eigenproblems of both axes computed in `E` from the
# matrices assembled in the basis's element type, rounded to that type.
function eigenvectors_in(B::TensorProductBasis{T, 2}, ::Type{E}) where {T, E}
    q1, q2 = quadratures(TensorProductQuadrature(B))
    return map((q1, q2)) do q
        K = Matrix{E}(Matrix{T}(stiffness_matrix(q)))
        M = Matrix{E}(Matrix{T}(mass_matrix(q)))
        Matrix{T}(eigen(Symmetric(K), Symmetric(M)).vectors)
    end
end

# The mode inverses of a Dirichlet basis from the eigenvalues in the type that `eigen` returns
# for `E`, inverted in that type and rounded to the basis's type, as the bit-identical default
# requires. No axis reproduces constants, so no eigenvalue is pinned.
function mode_inverses_in(B::TensorProductBasis{T, 2}, ::Type{E}) where {T, E}
    q1, q2 = quadratures(TensorProductQuadrature(B))
    λ1, λ2 = map((q1, q2)) do q
        K = Matrix{E}(Matrix{T}(stiffness_matrix(q)))
        M = Matrix{E}(Matrix{T}(mass_matrix(q)))
        eigen(Symmetric(K), Symmetric(M)).values
    end
    return Matrix{T}([inv(zero(T) + one(T) * (a + b)) for a in λ1, b in λ2])
end

# The normwise backward error of a solve of the Galerkin system, evaluated in `W`.
function eigtype_backward_error(B, op, R, ::Type{W}) where {W}
    U = solve!(similar(R), op, R)
    _, K = kronecker_operators(TensorProductQuadrature(B), W)
    return Float64(backward_error(K, W.(vec(R)), W.(vec(U))))
end

@testset "public SplineOperator2DEigen: the eigtype keyword" begin
    @test occursin("eigtype", string(@doc PoissonSolvers.SplineOperator2DEigen))
    @test :eigtype in Base.kwarg_decl(only(methods(SplineOperator2DEigen,
        (TensorProductBasis,))))

    @testset "the default eigtype is the element type ($T)" for T in (Float16, Float32, Float64)
        B = eigtype_basis(T)
        op = SplineOperator2DEigen(B)
        @test typeof(op) === SplineOperator2DEigen{T}
        V1, V2 = eigenvectors_in(B, T)
        @test op.V1 == V1 && op.V2 == V2
        @test isequal(op.inv_eig, mode_inverses_in(B, T))
        kw = SplineOperator2DEigen(B; eigtype = T)
        @test kw.V1 == op.V1 && kw.V2 == op.V2 && isequal(kw.inv_eig, op.inv_eig)
    end

    @testset "a wider eigtype: Float32 with Float64 factors" begin
        B = eigtype_basis(Float32)
        op = SplineOperator2DEigen(B; eigtype = Float64)
        @test typeof(op) === SplineOperator2DEigen{Float32}
        V1, V2 = eigenvectors_in(B, Float64)
        @test op.V1 == V1 && op.V2 == V2
        @test isequal(op.inv_eig, mode_inverses_in(B, Float64))
        @test op.V1 != SplineOperator2DEigen(B).V1
        R = Float32.(operator_data(size(B)...))
        @test eigtype_backward_error(B, op, R, Float64) <= 8 * eps(Float32)
    end

    @testset "a narrower eigtype: Float64 with Float32 factors" begin
        B = eigtype_basis(Float64)
        op = SplineOperator2DEigen(B; eigtype = Float32)
        @test typeof(op) === SplineOperator2DEigen{Float64}
        V1, V2 = eigenvectors_in(B, Float32)
        @test op.V1 == V1 && op.V2 == V2
        R = operator_data(size(B)...)
        @test 8 * eps(Float64) < eigtype_backward_error(B, op, R, BigFloat) <=
              8 * eps(Float32)
    end

    @testset "Float16 with Float64 factors" begin
        B = eigtype_basis(Float16)
        op = SplineOperator2DEigen(B; eigtype = Float64)
        @test typeof(op) === SplineOperator2DEigen{Float16}
        V1, V2 = eigenvectors_in(B, Float64)
        @test op.V1 == V1 && op.V2 == V2
        @test all(isfinite, solve!(zeros(Float16, size(B)), op,
            Float16.(operator_data(size(B)...))))
    end

    @testset "BigFloat with Float64 factors: precision $prec, scale $L, periodic $per" for prec in (
            128, 256),
        L in (3e-8, 3e8), per in (false, true)
        setprecision(BigFloat, prec) do
            B = eigtype_basis(BigFloat, L; periodic = per)
            op = SplineOperator2DEigen(B; eigtype = Float64)
            @test typeof(op) === SplineOperator2DEigen{BigFloat}
            @test all(x -> precision(x) == prec, op.V1)
            @test iszero(op.inv_eig[1, 1]) == per
            R = BigFloat.(operator_data(size(B)...))
            if per
                R = reshape(project_periodic_rhs(TensorProductQuadrature(B), R, BigFloat),
                    size(R))
            end
            @test eigtype_backward_error(B, op, R, BigFloat) <= 8 * eps(Float64)
        end
    end

    @testset "an eigtype without LAPACK raises the MethodError of eigen!" begin
        for build in (() -> SplineOperator2DEigen(eigtype_basis(BigFloat)),
            () -> SplineOperator2DEigen(eigtype_basis(BigFloat); eigtype = BigFloat),
            () -> SplineOperator2DEigen(eigtype_basis(Float64); eigtype = BigFloat),
            () -> SplineOperator2DEigen(eigtype_basis(Float64); eigtype = AbstractFloat))
            err = try
                build()
                nothing
            catch e
                e
            end
            @test err isa MethodError && err.f === LinearAlgebra.eigen!
        end
    end

    @testset "an eigtype that is not an AbstractFloat type is a TypeError" begin
        B = eigtype_basis(Float64)
        @test_throws r"^TypeError: in keyword argument eigtype, expected Type\{<:AbstractFloat\}, got Type\{Int64\}$" SplineOperator2DEigen(
            B; eigtype = Int)
        @test_throws r"^TypeError: in keyword argument eigtype, expected Type\{<:AbstractFloat\}, got Type\{Rational\{Int64\}\}$" SplineOperator2DEigen(
            B; eigtype = Rational{Int})
        @test_throws r"^TypeError: in keyword argument eigtype, expected Type\{<:AbstractFloat\}, got a value of type Float64$" SplineOperator2DEigen(
            B; eigtype = 1.0)
    end

    @testset "a BigFloat mesh outside the range of eigtype" begin
        B = eigtype_basis(BigFloat, big"1e400")
        op = SplineOperator2DEigen(B; eigtype = Float64)
        @test !all(isfinite, solve!(zeros(BigFloat, size(B)), op, ones(BigFloat, size(B))))
        # The case of "factorization" differs between Julia 1.13 and 1.14.
        @test_throws r"^PosDefException: matrix is not positive definite; [Ff]actorization failed\.$" SplineOperator2DEigen(
            eigtype_basis(BigFloat, big"1e-400"); eigtype = Float64)
    end

    @testset "the solvers keep the eigendecomposition in the element type ($T)" for T in (
        Float16, Float32, Float64)
        B = eigtype_basis(T)
        @test PoissonSolverSpline(B).operator.V1 == SplineOperator2DEigen(B).V1
        @test HelmholtzSolverSpline(B, one(T), one(T)).operator.V2 ==
              SplineOperator2DEigen(B).V2
    end
end
