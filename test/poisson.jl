using PoissonSolvers
using PoissonSolvers: update!
using SimpleSplines
using Test

# A callable struct, which is not a `Function`: a right-hand side need only be callable.
struct Wave{T}
    k::T
end
(w::Wave)(x) = sin(w.k * x) + x
(w::Wave)(x, y) = sin(w.k * x) * cos(w.k * y) + x

@testset "a callable struct is a right-hand side ($T)" for T in (Float64, Float32)
    n = 16
    b = BSplineBasis(UniformMesh(n, (zero(T), one(T))), 3, Periodic())
    bd = BSplineBasis(UniformMesh(n, (zero(T), one(T))), 3, Dirichlet())
    bases = (FFTWBasis((zero(T), one(T)), n), FiniteDifferenceBasis((zero(T), one(T)), n),
        b, bd, b ⊗ b, b ⊗ bd)
    solvers = (map(PoissonSolver, bases)..., HelmholtzSolverSpline(b, 1, 1),
        HelmholtzSolverSpline(bd, 1, 1), HelmholtzSolverSpline(b ⊗ bd, 1, 1))

    w = Wave(2π)
    @test !(w isa Function)
    for p in solvers
        # The same values through a closure, which was accepted before.
        f = p isa PoissonSolvers.SplineSolver{2} ? (x, y) -> w(x, y) : x -> w(x)
        u = solve(p, f)
        @test solve(p, w) == u
        @test solve!(similar(u), p, w) == u
    end

    # `Potential` and `update!` solve through `solve` and `solve!`, in 1D and in 2D.
    for b in (bases[1], bases[3], bases[5])
        p = Potential(b, w)
        @test coefficients(p) == solve(PoissonSolver(b), w)
        fill!(coefficients(p), 0)
        update!(p, w)
        @test coefficients(p) == solve(PoissonSolver(b), w)
    end
end
