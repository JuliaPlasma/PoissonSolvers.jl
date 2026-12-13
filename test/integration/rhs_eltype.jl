using PoissonSolvers
using SimpleSplines
using Test

# Every solver takes a right-hand side of its own element type and refuses any other: a wider one
# would be solved in the solver's precision and returned in the wider type as if it were exact,
# an integer one would fail to convert midway, and so would a complex one on most solvers.
function solvers(T)
    n = 16
    b = BSplineBasis(UniformMesh(n, zero(T) .. one(T)), 3, Periodic())
    bd = BSplineBasis(UniformMesh(n, zero(T) .. one(T)), 3, Dirichlet())
    bg = BSplineBasis(GradedMesh(n, (zero(T), one(T))), 3, Periodic())
    return [
        "FFT" => PoissonSolverFFT(FFTWBasis((zero(T), one(T)), n)),
        "matrix-free" =>
            PoissonSolverMatrixFree(FiniteDifferenceBasis((zero(T), one(T)), n)),
        "uniform periodic spline" => PoissonSolverSpline(b),
        "Dirichlet spline" => PoissonSolverSpline(bd),
        "graded periodic spline" => PoissonSolverSpline(bg),
        "uniform periodic Helmholtz" => HelmholtzSolverSpline(b, 1, 1),
        "Dirichlet Helmholtz" => HelmholtzSolverSpline(bd, 1, 1),
        "graded periodic Helmholtz" => HelmholtzSolverSpline(bg, 1, 1),
        "2D uniform periodic spline" => PoissonSolverSpline(b ⊗ b),
        "2D mixed Helmholtz" => HelmholtzSolverSpline(b ⊗ bd, 1, 1)
    ]
end

# The real part is a sine and the imaginary part is the reversed sine, so neither part is zero.
function rhs(p, S)
    v = sin.(1:length(p))
    v = S <: Integer ? round.(3 .* v) : S <: Complex ? complex.(v, reverse(v)) : v
    return S.(reshape(v, p isa PoissonSolvers.SplineSolver{2} ? size(p) : (length(p),)))
end

function message(T, S)
    Regex("^ArgumentError: the solver has element type \\Q$T\\E, but the " *
          "right-hand side has \\Q$S\\E; convert it to \\Q$T\\E\$")
end

@testset "a right-hand side of another element type is refused ($T)" for T in (Float64, Float32)
    W = T == Float64 ? Float32 : Float64
    for (name, p) in solvers(T)
        @testset "$name" begin
            @test eltype(solve(p, rhs(p, T))) == T
            for S in (W, BigFloat, Int, Complex{T}, Complex{W})
                r = rhs(p, S)
                @test_throws message(T, S) solve(p, r)
                @test_throws message(T, S) solve!(similar(r, T), p, r)
            end
        end
    end
end

function result_message(T, S)
    Regex("^ArgumentError: the solver has element type \\Q$T\\E, but the result has " *
          "\\Q$S\\E; allocate it with element type \\Q$T\\E\$")
end

# The result buffer is held to the same rule: a narrower one would receive the solution narrowed,
# a wider one would receive it at the solver's precision, and an integer one would fail midway.
@testset "a result of another element type is refused ($T)" for T in (Float64, Float32)
    W = T == Float64 ? Float32 : Float64
    for (name, p) in solvers(T)
        @testset "$name" begin
            r = rhs(p, T)
            @test eltype(solve!(similar(r), p, r)) == T
            for S in (W, BigFloat, Int, Complex{T}, Complex{W})
                u = similar(r, S)
                fill!(u, zero(S))
                @test_throws result_message(T, S) solve!(u, p, r)
                # The refusal comes before the solve, so the buffer is left as it was.
                @test all(iszero, u)
            end
        end
    end
end
