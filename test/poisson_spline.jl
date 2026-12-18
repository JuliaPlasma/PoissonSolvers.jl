using LinearAlgebra
using PoissonSolvers
using Random
using SimpleSplines
using Test

Random.seed!(1234)

# The spline solvers are verified by convergence rather than by a single tolerance. A B-spline
# Galerkin discretisation of order k converges at order k, so the observed rate is what says the
# assembly, the boundary treatment and the mass solve are all right; one small number at one
# resolution would pass just as happily with a subtly wrong load vector.
const XT = range(0, 1, 201)

"""Maximum error of the solver on `basis` against the exact solution `u`, right-hand side `f`."""
function solution_error(basis, f, u)
    s = Spline(basis, solve(PoissonSolverSpline(basis), f))
    maximum(abs, s.(XT) .- u.(XT))
end

function convergence_rates(mkbasis, order, f, u)
    errs = [solution_error(mkbasis((0.0, 1.0), order, n), f, u) for n in (8, 16, 32, 64)]
    [log2(errs[i] / errs[i + 1]) for i in 1:(length(errs) - 1)]
end

@testset "periodic solver" begin
    f(x) = 4π^2 * sin(2π * x)
    u(x) = sin(2π * x)

    for order in (3, 5)
        @test all(≥(order - 0.5), convergence_rates(PeriodicBasisSpline, order, f, u))
    end

    basis = PeriodicBasisSpline((0.0, 1.0), 5, 32)
    solver = PoissonSolverSpline(basis)

    @test PoissonSolver(basis) isa PoissonSolverSpline
    @test length(solver) == nbasis(basis) == 32
    @test PoissonSolvers.basis(solver) === basis

    # The solution of a periodic Poisson problem is fixed only up to a constant, and this solver
    # picks the mean-free one. Nothing else in the suite pins that choice.
    φ = solve(solver, f)
    @test sum(φ) / length(φ) ≈ 0 atol=1e-12

    @test solve!(similar(φ), solver, f) ≈ φ
    @test solve!(similar(φ), solver, PoissonSolvers.loadvector(solver, f)) ≈ φ

    # A right-hand side with a constant part has that part discarded, not diffused into the
    # answer: adding one changes nothing.
    ρ = PoissonSolvers.loadvector(solver, f)
    @test solve(solver, ρ .+ 1.0) ≈ φ
end

@testset "a graded periodic mesh deflates with the mass" begin
    # On a non-uniform mesh the integrals of the basis functions, w = M𝟙, differ, so a deflation
    # in the coefficients and one with the mass give different solutions. The reference is the
    # bordered system [K w; wᵀ 0][u; λ] = [r; 0] in BigFloat: K u = r - λw with ∫u = wᵀu = 0,
    # which is the mass-weighted deflation by definition and shares no code with the solver.
    for T in (Float64, Float32), deg in (2, 3)

        b = BSplineBasis(GradedMesh(32, (zero(T), T(1.3))), deg, Periodic())
        q = SplineQuadrature(b)
        M = BigFloat.(Matrix(mass_matrix(q)))
        K = BigFloat.(Matrix(stiffness_matrix(q)))
        n = nbasis(b)
        w = M * ones(BigFloat, n)

        ρ(x) = 3 * sin(2T(π) * x / T(1.3)) + cos(4T(π) * x / T(1.3)) + T(0.7)
        p = PoissonSolverSpline(b)
        r = PoissonSolvers.loadvector(p, ρ)
        uref = ([K w; transpose(w) 0] \ [BigFloat.(r); 0])[1:n]

        # The error bound is the condition of K on the complement of the constants times the
        # rounding of the solve. κ is the spread of the generalised spectrum of (K, M) above its
        # zero, about 300 here, which exceeds that condition (43 and 31 for degrees 2 and 3), so
        # the bound errs high. The coefficient-space deflation misses the reference by 2.6 % of
        # its maximum here, far above the bound in both precisions.
        λ = eigvals(Symmetric(Float64.(K)), Symmetric(Float64.(M)))
        κ = λ[end] / λ[2]
        tol = 10 * κ * eps(T)
        h = HelmholtzSolverSpline(b, 0, 1)
        for u in (solve(p, r), solve(h, r))
            @test norm(u - uref, Inf) ≤ tol * norm(uref, Inf)
            # The solution has zero integral, not zero coefficient sum.
            @test abs(dot(w, u)) ≤ tol * sum(w) * norm(uref, Inf)
        end

        # The load of a constant density is the constant times w, and it changes nothing.
        @test norm(solve(p, r .+ T(2.5) .* T.(w)) - solve(p, r), Inf) ≤
              tol * norm(uref, Inf)

        # The deflation works on a copy, so the caller's right-hand side is left intact.
        r0 = copy(r)
        solve!(similar(r), p, r)
        @test r == r0

        # An aliased solve reads the right-hand side before it writes the result.
        ua = copy(r)
        @test isapprox(solve!(ua, p, ua), solve(p, r); rtol = 8 * eps(T))

        # Only a periodic basis takes the deflation, so the constructor infers on both kinds.
        bd = BSplineBasis(GradedMesh(32, (zero(T), T(1.3))), deg, Dirichlet())
        @test @inferred(PoissonSolverSpline(b)) isa PoissonSolverSpline
        @test @inferred(PoissonSolverSpline(bd)) isa PoissonSolverSpline
    end
end

@testset "a Float32 uniform periodic solver at a fine resolution" begin
    # At these sizes the smallest nonconstant eigenvalue of K lies below n eps(Float32) of the
    # largest, and above the circulant inverse's cutoff of 2 log₂(2n) eps(Float32). The reference
    # is the bordered system [K w; wᵀ 0][u; λ] = [r; 0] of the solver's own Float32 matrices,
    # solved in Float64; its own error, κ eps(Float64), is far below the bound.
    for (order, n) in ((2, 512), (4, 1024))
        b = PeriodicBasisSpline((0.0f0, 1.0f0), order, n)
        p = PoissonSolverSpline(b)
        q = SplineQuadrature(b)
        M = Float64.(Matrix(mass_matrix(q)))
        K = Float64.(Matrix(stiffness_matrix(q)))
        w = M * ones(n)

        ρ(x) = 3 * sin(2.0f0π * x) + cos(6.0f0π * x)
        r = PoissonSolvers.loadvector(p, ρ)
        uref = ([K w; transpose(w) 0] \ [Float64.(r); 0])[1:n]

        # As above: the condition of K on the complement of the constants times the rounding.
        λ = eigvals(Symmetric(K), Symmetric(M))
        κ = λ[end] / λ[2]
        u = solve(p, r)
        @test eltype(u) == Float32
        @test norm(u - uref, Inf) ≤ 10 * κ * eps(Float32) * norm(uref, Inf)
    end
end

@testset "a second domain" begin
    # -φ" = sin on (-2π, 2π), which is the same equation with a different period, and catches a
    # solver that silently assumes the unit interval.
    basis = PeriodicBasisSpline((-2π, 2π), 5, 32)
    s = Spline(basis, solve(PoissonSolverSpline(basis), sin))
    xs = range(-2π, 2π, 201)
    @test maximum(abs, s.(xs) .- sin.(xs)) < 1e-3
end

@testset "Dirichlet solver" begin
    f(x) = π^2 * sin(π * x)
    u(x) = sin(π * x)

    for order in (3, 5)
        @test all(≥(order - 0.5), convergence_rates(DirichletBasisSpline, order, f, u))
    end

    basis = DirichletBasisSpline((0.0, 1.0), 5, 32)
    solver = PoissonSolverSpline(basis)
    s = Spline(basis, solve(solver, f))

    # Recombination is what enforces the boundary condition, so it holds exactly rather than
    # approximately — every basis function vanishes at both ends.
    @test s(0.0) == 0.0
    @test s(1.0) == 0.0

    # Two degrees of freedom fewer than the clamped basis of the same order and mesh.
    @test nbasis(basis) == nbasis(BSplineBasis(UniformMesh(32, (0.0, 1.0)), 4)) - 2

    # The stiffness matrix is non-singular here, so no mean is removed: a constant added to the
    # right-hand side does change the answer, unlike the periodic case above.
    ρ = PoissonSolvers.loadvector(solver, f)
    @test !isapprox(solve(solver, ρ .+ 1.0), solve(solver, ρ))
end

@testset "order and degree" begin
    # `order` is k = p + 1 at this package's boundary, while SimpleSplines takes the degree p.
    # An off-by-one here would still converge, just at the wrong rate, so pin it directly.
    for order in (2, 3, 5)
        @test degree(PeriodicBasisSpline((0.0, 1.0), order, 16)) == order - 1
        @test SimpleSplines.order(PeriodicBasisSpline((0.0, 1.0), order, 16)) == order
    end
end

# The reading is taken through a barrier whose arguments have concrete types, after a warm call,
# so that it measures the call itself rather than its compilation or a dynamic dispatch around it.
allocations(f::F, a::A, b::B, c::C) where {F, A, B, C} = (f(a, b, c); @allocated f(a, b, c))

@testset "type stability and allocations" begin
    # The docstring promises an allocation-free `solve!` on both backends, so both are measured.
    # The two reach different factorisations, and only the periodic one carries scratch.
    for mkbasis in (PeriodicBasisSpline, DirichletBasisSpline)
        basis = mkbasis((0.0, 1.0), 5, 32)
        solver = PoissonSolverSpline(basis)
        ρ = rand(length(solver))
        φ = similar(ρ)
        @test @inferred(solve!(φ, solver, ρ)) isa Vector{Float64}

        # Skipped where a run instruments coverage.
        if Base.JLOptions().code_coverage == 0
            @test allocations(solve!, φ, solver, ρ) == 0
        end

        # The control: the barrier sees an allocation where there is one.
        @test allocations((φ, solver, ρ) -> similar(ρ), φ, solver, ρ) > 0
    end
end

@testset "rejected input" begin
    solver = PoissonSolverSpline(PeriodicBasisSpline((0.0, 1.0), 5, 32))
    @test_throws r"^DimensionMismatch: the solver has 32 degrees of freedom, but the right-hand side has 32 and the result 8$" solve!(
        zeros(8), solver, rand(32))

    # The two backends fail differently without the length check, so both are pinned. A periodic
    # solve reaches planned transforms, which reject a wrong length themselves; a Dirichlet one
    # reaches a banded factorisation, which reads a short right-hand side without complaint and
    # returns an answer for it. The check is all that stands between a caller and that.
    dirichlet = PoissonSolverSpline(DirichletBasisSpline((0.0, 1.0), 5, 32))
    n = length(dirichlet)
    @test_throws Regex("^DimensionMismatch: the solver has $n degrees of freedom, but the " *
                       "right-hand side has 8 and the result $n\$") solve!(
        zeros(n), dirichlet, rand(8))
    @test_throws Regex("^DimensionMismatch: the solver has $n degrees of freedom, but the " *
                       "right-hand side has $n and the result 8\$") solve!(
        zeros(8), dirichlet, rand(n))

    # A contiguous view at an offset reaches the same check as a plain vector.
    long = zeros(40)
    @test_throws r"^DimensionMismatch: the solver has 32 degrees of freedom, but the right-hand side has 31 and the result 32$" solve!(
        zeros(32), solver, view(long, 2:32))
    @test_throws r"^DimensionMismatch: the solver has 32 degrees of freedom, but the right-hand side has 32 and the result 31$" solve!(
        view(long, 2:32), solver, rand(32))

    # A periodic basis of degree p needs more than p cells for the wrap to be well defined. The
    # message names the degree, so an order passed on as the degree fails here too.
    @test_throws r"^ArgumentError: a periodic B-spline basis of degree 4 needs more than 4 cells, got n = 3" PeriodicBasisSpline(
        (0.0, 1.0), 5, 3)

    # A basis that represents the constants has a singular stiffness matrix, and the solver says
    # so itself. Without the check, round-off decides what the factorisation does: on these two
    # bases the banded Cholesky completes, and `solve!` returns entries of order 1e15 to 1e16
    # with no error; on others it breaks down, and SimpleSplines reports it against the mass
    # matrix.
    mesh = UniformMesh(32, (0.0, 1.0))
    @test_throws r"^ArgumentError: the stiffness matrix of this basis is singular: the basis represents the constants" PoissonSolverSpline(
        BSplineBasis(mesh, 4))
    @test_throws r"^ArgumentError: the stiffness matrix of this basis is singular: the basis represents the constants" PoissonSolverSpline(
        BSplineBasis(mesh, 4, Neumann()))
end

@testset "issolvable on 1D bases" begin
    @test Base.ispublic(PoissonSolvers, :issolvable)
    # A periodic basis is accepted because its constant mode is deflated; a Dirichlet basis
    # represents no constant; a clamped and a Neumann basis represent the constants.
    mesh = UniformMesh(32, (0.0, 1.0))
    for (b, accepted) in ((PeriodicBasisSpline((0.0, 1.0), 4, 32), true),
        (BSplineBasis(mesh, 4, Dirichlet()), true),
        (BSplineBasis(mesh, 4), false),
        (BSplineBasis(mesh, 4, Neumann()), false))
        @test PoissonSolvers.issolvable(b) === accepted
        if accepted
            @test PoissonSolverSpline(b) isa PoissonSolverSpline{Float64, 1}
        else
            @test_throws r"^ArgumentError: the stiffness matrix of this basis is singular" PoissonSolverSpline(b)
        end
    end

    # A basis of degree 0 (order 1) is not H¹-conforming, so the stiffness form has nothing to
    # act on; it is rejected whether or not it represents the constants, and a clamped basis,
    # which fails both conditions, gets the degree-0 error. Degree 1 (order 2) is accepted.
    # Helmholtz with α == 0 checks the same condition.
    for T in (Float64, Float32)
        for b in (PeriodicBasisSpline((zero(T), one(T)), 2, 16),
            DirichletBasisSpline((zero(T), one(T)), 2, 16))
            @test PoissonSolvers.issolvable(b) === true
            @test PoissonSolverSpline(b) isa PoissonSolverSpline{T, 1}
        end
        for b in (PeriodicBasisSpline((zero(T), one(T)), 1, 16),
            DirichletBasisSpline((zero(T), one(T)), 1, 16),
            BSplineBasis(UniformMesh(16, (zero(T), one(T))), 0))
            @test PoissonSolvers.issolvable(b) === false
            @test_throws r"^ArgumentError: a basis of degree 0 \(order 1\) is not H¹-conforming" PoissonSolverSpline(b)
            @test_throws r"^ArgumentError: a basis of degree 0 \(order 1\) is not H¹-conforming" HelmholtzSolverSpline(
                b, zero(T), one(T))
        end
    end
end

@testset "the stiffness matrix reaches the operator unmodified" begin
    # The singularity is deflated in the solve, so the assembly is what the operator is handed
    # and what it keeps. The alternative cure — a shift by the rank-one mean projector 𝟙𝟙ᵀ/n —
    # is a scalar added to every entry, so it makes a banded assembly structurally full and it
    # promotes a narrower element type to the scalar's own.
    b = PeriodicBasisSpline((0.0, 1.0), 4, 32)
    solver = PoissonSolverSpline(b)
    S = stiffness_matrix(SplineQuadrature(b))

    stored = count(!iszero, Matrix(SimpleSplines.mass_matrix(solver.operator.operator)))
    @test stored == count(!iszero, Matrix(S))
    @test stored < nbasis(b)^2 ÷ 4
    @test eltype(solver.operator.operator) == Float64

    # and the deflation is what makes that possible: the solution is still the mean-free one
    @test sum(solve(solver, randn(nbasis(b)))) ≈ 0 atol = 1e-12
end

@testset "the function path reduces to the load vector" begin
    # The function path reduces `f` through the shared hook, which is the Galerkin load vector the
    # vector path uses; the two are therefore `==`.
    f(x) = 4π^2 * sin(2π * x) + 0.3 * cos(6π * x)
    for basis in (PeriodicBasisSpline((0.0, 1.0), 5, 32), DirichletBasisSpline((0.0, 1.0), 5, 32))
        solver = PoissonSolverSpline(basis)
        lv = PoissonSolvers.loadvector(solver, f)

        @test solve(solver, f) == solve!(similar(lv), solver, lv)
        @test solve!(similar(lv), solver, f) == solve!(similar(lv), solver, lv)

        # A contiguous view at an offset is a valid right-hand side too. The periodic deflation
        # sums the right-hand side, and the order of that sum may differ between a view and a
        # `Vector`, so the two solves agree to a few ulp in norm rather than bitwise.
        wider = zeros(length(lv) + 1)
        wider[2:end] .= lv
        @test isapprox(solve!(similar(lv), solver, view(wider, 2:length(wider))),
            solve!(similar(lv), solver, lv); rtol = 8 * eps(Float64))
    end
end

@testset "inference on both right-hand side kinds" begin
    function probe(mkbasis)
        basis = mkbasis((0.0, 1.0), 5, 32)
        solver = PoissonSolverSpline(basis)
        ρ = rand(length(solver))
        f = x -> 4π^2 * sin(2π * x)
        (@inferred(solve!(similar(ρ), solver, ρ)),
            @inferred(solve!(similar(ρ), solver, f)),
            @inferred(solve(solver, ρ)), @inferred(solve(solver, f)))
    end
    for mkbasis in (PeriodicBasisSpline, DirichletBasisSpline)
        a, b, c, d = probe(mkbasis)
        @test a isa Vector{Float64} && b isa Vector{Float64}
        @test c isa Vector{Float64} && d isa Vector{Float64}
    end
end
