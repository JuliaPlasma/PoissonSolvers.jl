using PoissonSolvers
using SimpleSplines
using Test

# Both spline solvers are one type for every dimension, and the basis sets the dimension `N`.
# The shared methods dispatch on `N`, so each test below builds a solver of each kind in 1D and
# in 2D and checks that it lands on the right methods.
@testset "one type per solver, the dimension from the basis ($T)" for T in (Float64, Float32)
    bx = BSplineBasis(UniformMesh(12, (zero(T), T(2))), 3, Periodic())
    by = BSplineBasis(GradedMesh(10, (zero(T), T(1))), 2, Dirichlet())
    b2 = bx ⊗ by

    solvers = (
        (PoissonSolverSpline(bx), PoissonSolverSpline, 1, bx),
        (PoissonSolverSpline(b2), PoissonSolverSpline, 2, b2),
        (HelmholtzSolverSpline(bx, 1.5, 0.2), HelmholtzSolverSpline, 1, bx),
        (HelmholtzSolverSpline(b2, 1.5, 0.2), HelmholtzSolverSpline, 2, b2)
    )
    for (p, S, N, b) in solvers
        @test p isa S
        @test p isa S{T}
        @test !(p isa S{T == Float64 ? Float32 : Float64})
        @test p isa S{T, N}
        @test !(p isa S{<:Any, 3 - N})
        @test p isa PoissonSolver{T}
        @test eltype(p) === T
        @test basis(p) === b
        @test length(p) == nbasis(b)
    end

    # `PoissonSolver` picks the same solver type for either dimension.
    @test PoissonSolver(bx) isa PoissonSolverSpline{T, 1}
    @test PoissonSolver(b2) isa PoissonSolverSpline{T, 2}

    # The constructors infer on a uniform periodic, a uniform Dirichlet and a 2D basis.
    bd = BSplineBasis(UniformMesh(12, (zero(T), T(2))), 3, Dirichlet())
    for b in (bx, bd, b2)
        @test @inferred(PoissonSolverSpline(b)) isa PoissonSolverSpline{T}
        @test @inferred(HelmholtzSolverSpline(b, 1.5, 0.2)) isa HelmholtzSolverSpline{T}
    end

    # The 2D solver has a size and the 1D solver has none: `size` is a method of `N = 2` only.
    @test size(PoissonSolverSpline(b2)) == size(b2)
    @test size(HelmholtzSolverSpline(b2, 1.5, 0.2)) == size(b2)
    @test !hasmethod(size, Tuple{typeof(PoissonSolverSpline(bx))})
    @test hasmethod(size, Tuple{typeof(PoissonSolverSpline(b2))})

    # Each dimension solves through its own methods: a vector in 1D, a matrix in 2D.
    p1 = PoissonSolverSpline(bx)
    @test solve(p1, x -> sin(T(π) * x)) isa Vector{T}
    p2 = PoissonSolverSpline(b2)
    @test solve!(zeros(T, size(b2)), p2, (x, y) -> sin(T(π) * x) * sin(T(π) * y)) isa
          Matrix{T}
end
