using PoissonSolvers
using FFTA: FFTA
using Random
using SimpleSplines
using Test

Random.seed!(1234)

# FFTA, loaded here as Makie loads it, adds `plan_rfft` and `plan_brfft` methods that make the
# plain FFTW calls ambiguous. This file runs last in `core`, so that no other file runs beside
# FFTA.
@testset "the FFT solver builds and solves beside FFTA" begin
    for DT in (Float32, Float64), n in (63, 64)

        basis = FFTWBasis((DT(0), DT(1)), n)
        solver = PoissonSolverFFT(basis)
        @test solver isa PoissonSolverFFT{DT}
        xs = basis.xgrid[1:(end - 1)]
        φ = solve(solver, DT(4π^2) .* sinpi.(2 .* xs))
        @test eltype(φ) === DT
        @test φ ≈ sinpi.(2 .* xs) rtol = 64 * eps(DT)
    end
end

@testset "2D periodic spline solvers build and solve beside FFTA" begin
    for DT in (Float32, Float64)
        bx = BSplineBasis(UniformMesh(7, (DT(0), DT(1))), 2, Periodic())
        by = BSplineBasis(UniformMesh(8, (DT(0), DT(1))), 3, Periodic())
        B = bx ⊗ by

        p = PoissonSolverSpline(B)
        h = HelmholtzSolverSpline(B, DT(1.5), DT(0.04))
        @test eltype(p) === DT
        @test eltype(h) === DT

        f(x, y) = DT(8) * DT(π)^2 * sinpi(2 * x) * cospi(2 * y)
        u_p = solve(p, f)
        @test eltype(u_p) === DT
        @test size(u_p) == size(B)
        s = Spline(B, u_p)
        @test isapprox(s((DT(0.25), DT(0.5))), -one(DT); atol = DT(2e-2))

        u_h = solve(h, (x, y) -> DT(1.5))
        @test eltype(u_h) === DT
        @test isapprox(u_h, ones(DT, size(B)); atol = 100 * eps(DT))
    end
end

@testset "the 1D uniform periodic Helmholtz spline solver builds and solves beside FFTA" begin
    for DT in (Float32, Float64)
        b = BSplineBasis(UniformMesh(7, (DT(0), DT(1))), 2, Periodic())
        h = HelmholtzSolverSpline(b, DT(1.5), DT(0.04))
        @test eltype(h) === DT
        u = solve(h, x -> DT(1.5))
        @test eltype(u) === DT
        @test isapprox(u, ones(DT, length(h)); atol = 100 * eps(DT))
    end
end
