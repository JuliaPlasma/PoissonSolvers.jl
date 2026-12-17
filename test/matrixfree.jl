using PoissonSolvers
using PoissonSolvers: _apply_L!, _apply_Δₓ!, _apply_Δₓ₄!, _sum
using LinearAlgebra
using Random
using SimpleSplines: SpectralOperator
using Test

Random.seed!(1234)

source(x) = 4π^2 * sin(2π * x)
exact(x) = sin(2π * x)

# A smooth source with every Fourier mode present, so that no test passes because the grid
# happens to resolve a single mode exactly.
smooth(x) = exp(sin(2π * x)) + cos(4π * x)

gridpoints(b) = b.xgrid[1:(end - 1)]

# The observed orders of convergence of `errors`, each on a grid twice as fine as the last.
rates(errors) = [log2(errors[i] / errors[i + 1]) for i in 1:(length(errors) - 1)]

@testset "construction" begin
    for order in (2, 4)
        b = FiniteDifferenceBasis((0.0, 1.0), 64; order)
        solver = PoissonSolver(b)

        @test solver isa PoissonSolverMatrixFree
        @test basis(solver) === b
        @test length(solver) == length(b) == 64
        @test b.order == order
    end
    @test FiniteDifferenceBasis((0.0, 1.0), 64).order == 2
    @test_throws ArgumentError FiniteDifferenceBasis((0.0, 1.0), 64; order = 3)
    g = FFTWBasis((0.0, 1.0), 64)
    @test_throws ArgumentError FiniteDifferenceBasis(g.domain, g.xgrid, g.Δx, 3)
end

@testset "stencil order" begin
    # The stencils on their own, before any solve: each approximates φ'' to its nominal order.
    for (apply!, order) in ((_apply_Δₓ!, 2), (_apply_Δₓ₄!, 4))
        errors = map((16, 32, 64, 128)) do n
            b = FiniteDifferenceBasis((0.0, 1.0), n)
            y = similar(gridpoints(b))
            apply!(y, exact.(gridpoints(b)), b.Δx)
            maximum(abs, y .+ source.(gridpoints(b)))
        end
        @test all(r -> abs(r - order) < 0.1, rates(errors))
    end

    # The solver composes `-Δ + R` from the separate stencil and projection. This writes the
    # fourth-order operator out in one formula, with the mean of `x` as `R x`.
    solver = PoissonSolver(FiniteDifferenceBasis((0.0, 1.0), 64; order = 4))
    x = randn(64)
    n, h = length(x), solver.basis.Δx
    reference = [(x[mod1(i + 2, n)] - 16 * x[mod1(i + 1, n)] + 30 * x[i] -
                  16 * x[mod1(i - 1, n)] + x[mod1(i - 2, n)]) / (12 * h^2) + sum(x) / n
                 for i in 1:n]
    @test reference ≈ _apply_L!(similar(x), x, solver)
end

@testset "refinement sweep" begin
    for order in (2, 4)
        errors = map((16, 32, 64, 128)) do n
            b = FiniteDifferenceBasis((0.0, 1.0), n; order)
            maximum(abs, solve(PoissonSolver(b), source) .- exact.(gridpoints(b)))
        end
        @test all(r -> abs(r - order) < 0.1, rates(errors))
    end
end

@testset "the conjugate gradients solve the discrete system" begin
    # Independent of the discretisation error: the solver inverts its own operator, on a
    # mean-free vector with no smoothness at all, to round-off.
    for order in (2, 4), n in (64, 1024)

        solver = PoissonSolver(FiniteDifferenceBasis((0.0, 1.0), n; order))
        φ = randn(n)
        φ .-= sum(φ) / n
        ρ = _apply_L!(similar(φ), φ, solver)
        @test solve(solver, ρ) ≈ φ rtol=1e-10
    end
end

@testset "Float32 accuracy" begin
    # `reltol` bounds the residual, not the error, so this checks the error against the analytic
    # solution. exp(sin(2πx)) has every Fourier mode, so conjugate gradients cannot finish in a few
    # steps on a few eigenvectors, and the solver returns its mean-free part.
    #
    # The measured `Float32` error of this grid, n = 256 at order 4, is 1.6735e-6 on Julia 1.12.7 on
    # `aarch64`, with bounds checking enabled and disabled alike. The bound 4.4e-6 is 2.6 times that,
    # and is above the `Float64` truncation error `C h^4` of 2.1e-8 on the same grid. `x86_64` is
    # not measured here. Compensated summation and the mean-free projection keep it valid with
    # bounds checking either enabled or disabled, so the bound needs no guard.
    potential(x) = exp(sin(2π * x))
    density(x) = 4π^2 * exp(sin(2π * x)) * (sin(2π * x) - cos(2π * x)^2)
    b = FiniteDifferenceBasis(Float32.((0.0, 1.0)), 256; order = 4)
    x = Float64.(gridpoints(b))
    reference = potential.(x) .- sum(potential.(x)) / length(x)
    φ = solve(PoissonSolver(b), Float32.(density.(x)))

    @test eltype(φ) == Float32
    @test norm(φ .- reference) / norm(reference) ≤ 4.4e-6
end

@testset "the same periodic problem as the FFT backend" begin
    # `smooth` has period 1, so each domain spans a whole number of periods.
    for domain in ((0.0, 1.0), (-1.0, 1.0))
        fd = PoissonSolver(FiniteDifferenceBasis(domain, 256; order = 4))
        fft = PoissonSolver(FFTWBasis(domain, 256))

        @test maximum(abs, solve(fd, smooth) .- solve(fft, smooth)) ≤ sqrt(eps())
    end
end

@testset "the nullspace projection matches the kernel deflation" begin
    b = FiniteDifferenceBasis((0.0, 1.0), 64; order = 4)
    fft = PoissonSolverFFT(FFTWBasis((0.0, 1.0), 64))
    spline = PoissonSolver(PeriodicBasisSpline((0.0, 1.0), 5, 32))
    ρ = smooth.(gridpoints(b))

    # `1 - R`, with `R` the projection onto the constants, is exactly what the FFT backend does
    # to the right-hand side, where the factor of the k = 0 mode is zero.
    σ = ones(length(b) ÷ 2 + 1)
    σ[1] = 0
    deflated = similar(ρ)
    mul!(deflated, SpectralOperator(σ, (length(b),)), ρ)
    @test ρ .- sum(ρ) / length(ρ) ≈ deflated rtol=1e-14

    # Every backend drops a constant in the source rather than failing on it, and returns the
    # mean-free solution.
    for solver in (PoissonSolver(b), fft, spline)
        @test solve(solver, x -> 1 + smooth(x)) ≈ solve(solver, smooth) rtol=1e-12
        @test maximum(abs, solve(solver, x -> 1.0)) ≤ 1e-12
    end
    @test sum(solve(PoissonSolver(b), smooth)) / length(b) ≈ 0 atol=1e-14
end

@testset "a wrong length is a DimensionMismatch" begin
    solver = PoissonSolver(FiniteDifferenceBasis((0.0, 1.0), 64))
    @test_throws DimensionMismatch solve!(zeros(64), solver, zeros(63))
    @test_throws DimensionMismatch solve!(zeros(63), solver, zeros(64))

    # Both element types, and a contiguous view at an offset, reach the same check.
    for T in (Float64, Float32)
        solvert = PoissonSolver(FiniteDifferenceBasis(T.((0.0, 1.0)), 64))
        @test_throws DimensionMismatch solve!(zeros(T, 64), solvert, zeros(T, 63))
        @test_throws DimensionMismatch solve!(zeros(T, 63), solvert, zeros(T, 64))

        long = zeros(T, 65)
        @test_throws DimensionMismatch solve!(zeros(T, 64), solvert, view(long, 2:64))
        @test_throws DimensionMismatch solve!(view(long, 2:64), solvert, zeros(T, 64))
    end
end

@testset "non-convergence throws" begin
    b = FiniteDifferenceBasis((0.0, 1.0), 64)
    @test_throws ErrorException solve(PoissonSolverMatrixFree(b; maxiter = 2), smooth)
end

# The reading is taken through a barrier whose arguments have concrete types, after a warm call,
# so that it measures the call itself rather than its compilation or a dynamic dispatch around it.
allocations(f::F, a::A, b::B, c::C) where {F, A, B, C} = (f(a, b, c); @allocated f(a, b, c))

@testset "type stability and allocations" begin
    for order in (2, 4)
        b = FiniteDifferenceBasis((0.0, 1.0), 64; order)
        solver = PoissonSolverMatrixFree(b)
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

@testset "the compensated sum" begin
    # The projection of the mean-free solution is only as good as the sum it uses: `sum` reaches
    # Base's `@simd` loop, whose `@inbounds` a run that forces `--check-bounds=yes` ignores, so the
    # summation order — and with it the `Float32` accuracy of the solve — moves with the run.
    # Neumaier keeps the 254 ones the 1e8 swallows, in either mode, from a vector and from a view.
    x = [1.0f8; fill(1.0f0, 254); -1.0f8]
    @test _sum(x) == 254

    wider = zeros(Float32, length(x) + 2)
    wider[2:(end - 1)] .= x
    @test _sum(view(wider, 2:(length(x) + 1))) == 254
end

@testset "the function path reduces to the sampled vector path" begin
    # The function path samples the grid points the vector path uses, so the two are `==`, at
    # both stencil orders and both element types.
    for T in (Float64, Float32)
        for order in (2, 4)
            basis = FiniteDifferenceBasis(T.((0.0, 1.0)), 64; order)
            solver = PoissonSolverMatrixFree(basis)
            f = x -> T(4π^2 * sin(2π * x) + 0.3 * cos(6π * x))
            rhs = f.(basis.xgrid[1:(end - 1)])

            @test solve(solver, f) == solve!(similar(rhs), solver, rhs)
            @test solve!(similar(rhs), solver, f) == solve!(similar(rhs), solver, rhs)

            # A contiguous view at an offset is a valid right-hand side too.
            wider = zeros(T, 65)
            wider[2:65] .= rhs
            @test solve!(similar(rhs), solver, view(wider, 2:65)) ==
                  solve!(similar(rhs), solver, rhs)
        end
    end
end

@testset "inference on both right-hand side kinds" begin
    function probe(::Type{T}, order) where {T}
        basis = FiniteDifferenceBasis(T.((0.0, 1.0)), 64; order)
        solver = PoissonSolverMatrixFree(basis)
        ρ = rand(T, length(solver))
        f = x -> T(4π^2 * sin(2π * x))
        (@inferred(solve!(similar(ρ), solver, ρ)),
            @inferred(solve!(similar(ρ), solver, f)),
            @inferred(solve(solver, ρ)), @inferred(solve(solver, f)))
    end
    for T in (Float64, Float32)
        for order in (2, 4)
            a, b, c, d = probe(T, order)
            @test a isa Vector{T} && b isa Vector{T}
            @test c isa Vector{T} && d isa Vector{T}
        end
    end
end
