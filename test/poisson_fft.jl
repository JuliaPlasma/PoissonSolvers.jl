using LinearAlgebra: mul!, norm
using PoissonSolvers
using PoissonSolvers: nearest_index, nearest_indices
using Random
using SimpleSplines
using Test

include("helpers/allocations.jl")

Random.seed!(1234)

@testset "spectral solve" begin
    # The transform diagonalises the periodic Laplacian exactly, so a single sine is reproduced
    # to round-off rather than to a discretisation error. Anything much larger means the symbol
    # or the normalisation is wrong.
    for (domain, f, u) in (((0.0, 1.0), x -> 4π^2 * sin(2π * x), x -> sin(2π * x)),
        ((-2π, 2π), sin, sin))
        basis = FFTWBasis(domain, 64)
        solver = PoissonSolverFFT(basis)
        xs = basis.xgrid[1:(end - 1)]

        @test PoissonSolver(basis) isa PoissonSolverFFT
        @test length(solver) == length(basis) == 64

        φ = solve(solver, f)
        @test φ ≈ u.(xs)
        @test solve(solver, f.(xs)) ≈ φ
        @test solve!(similar(φ), solver, f) ≈ φ

        # The constant mode is not determined by the equation, and this solver drops it.
        @test sum(φ) / length(φ) ≈ 0 atol=1e-12

        # A source with a nonzero mean: the constant has the factor zero, so it leaves the
        # solution unchanged and mean-free. The bounds, first order in eps(): a transform of
        # length n rounds by at most about 3.4 log2(n) eps() ‖x‖₂ (the radix-2 bound), and the
        # symbol is at most (L/2π)². The inverse transform of a spectrum whose m = 0 entry is
        # exactly zero has a mean of at most 3.4 log2(n) eps() max|φ₁|, and the pairwise sum
        # of the test adds 0.5 log2(n) eps() max|φ₁|. φ₁ - φ is the rounding of two solves,
        # (L/2π)² (6.8 log2(n) + 0.5) eps() (‖f‖₂ + ‖1 + f‖₂), plus the rounding of 1 + f,
        # which the zero factor of the constant does not remove: (L/2π)² eps()/2 ‖1 + f‖₂.
        # Measured: the means are 1.8e-17 and 3.0e-18 against 5.3e-15, and ‖φ₁ - φ‖₂ is
        # 9.5e-19 and 3.5e-16 against 1.2e-13 and 6.6e-13. A mutant with the factor (L/2π)² at
        # m = 0 must fail both bounds: its means are 0.025 and 4, its differences 0.20 and 32.
        n, L = length(xs), domain[end] - domain[begin]
        mean_bound(ψ₁) = 4 * log2(n) * eps() * maximum(abs, ψ₁)
        diff_bound = 8 * log2(n) * eps() * (L / 2π)^2 * (norm(f.(xs)) + norm(1 .+ f.(xs)))
        φ₁ = solve(solver, x -> 1 + f(x))
        @test norm(φ₁ - φ) <= diff_bound
        @test abs(sum(φ₁) / n) <= mean_bound(φ₁)

        σ = [m == 0 ? (L / 2π)^2 : (L / (2π * m))^2 for m in 0:(n ÷ 2)]
        mutant = SpectralOperator(σ, (n,))
        ψ = mul!(similar(φ), mutant, f.(xs))
        ψ₁ = mul!(similar(φ), mutant, 1 .+ f.(xs))
        @test norm(ψ₁ - ψ) > diff_bound
        @test abs(sum(ψ₁) / n) > mean_bound(ψ₁)
    end
end

@testset "grid indexing" begin
    for domain in ((0.0, 1.0), (-2π, 2π))
        basis = FFTWBasis(domain, 64)

        @test nearest_index(basis, domain[begin]) == 1
        @test nearest_index(basis, domain[end]) == 1

        for x in range(domain[begin], domain[end], 17)[1:(end - 1)]
            i, j = nearest_indices(basis, x)
            @test basis.xgrid[i] ≤ x
            @test basis.xgrid[j] ≥ x
        end
    end
end

@testset "the nearest grid point is found across the seam" begin
    # The reference is the grid point at the smallest periodic distance. A point whose periodic
    # image lies in the last half cell is nearest to the image of the first grid point at `b`.
    rng = Xoshiro(20261212)
    for T in (Float64, Float32), domain in ((0.0, 1.0), (-2π, 2π)), n in (4, 64)
        a, b = T.(domain)
        L = b - a
        grid = FFTWBasis((a, b), n)
        fd = FiniteDifferenceBasis((a, b), n)
        xs = grid.xgrid[1:n]
        for x in T.(a .- L .+ 3L .* rand(rng, 200))
            i = argmin([abs(mod(x - xi + L / 2, L) - L / 2) for xi in xs])
            @test nearest_index(grid, x) == i
            @test nearest_index(fd, x) == i
        end
    end

    # A Float32 coordinate millions of periods out still finds its nearest point. From 2^21 on,
    # `x / Δx` is an integer above 2^23, where subtracting 1/2 before rounding is not exact.
    grid = FFTWBasis((0.0f0, 1.0f0), 4)
    xs = big.(grid.xgrid[1:4])
    for x in Float32.(2.0^21 .* (1 .+ 7 .* rand(rng, 200)))
        i = argmin([abs(mod(big(x) - xi + 1 // 2, 1) - 1 // 2) for xi in xs])
        @test nearest_index(grid, x) == i
    end

    # A point at the midpoint of two grid points takes the left one, across the seam too.
    grid = FFTWBasis((0.0, 1.0), 4)
    @test nearest_index.(Ref(grid), [0.125, 0.375, 0.625, 0.875, -0.125, 1.125]) ==
          [1, 2, 3, 4, 4, 1]

    s = PoissonSolvers.PoissonSolution(FFTWBasis((0.0, 1.0), 4), [10.0, 20.0, 30.0, 40.0])
    @test s.([0.8, 0.9, 0.99, -0.05, 1.05]) == [40.0, 10.0, 10.0, 10.0, 10.0]
end

@testset "evaluation and derivative" begin
    basis = FFTWBasis((0.0, 1.0), 64)
    potential = Potential(basis, x -> 4π^2 * sin(2π * x))
    solution = potential.potential

    @test solution(0.25) == potential(0.25)
    @test solution(0.25, 0) == solution(0.25)

    # The derivative is the difference quotient of the two coefficients bracketing `x`. That is
    # the contract, and it is exact, so it is what gets pinned. No convergence rate is asserted
    # for it: the quotient approximates φ' at the midpoint of the cell holding `x` rather than at
    # `x` itself, so refining the grid moves the sample points around inside their cells and the
    # observed rate is not clean first order.
    c = coefficients(solution)
    for x in (0.23, 0.5, 0.77)
        i, j = nearest_indices(basis, x)
        @test solution(x, 1) == (c[j] - c[i]) / basis.Δx
    end

    # It is still a derivative: on a fine grid it tracks the analytic one to within the O(Δx)
    # such a scheme can offer.
    fine = Potential(FFTWBasis((0.0, 1.0), 256), x -> 4π^2 * sin(2π * x))
    @test maximum(abs, fine.(0.1:0.1:0.9, 1) .- 2π .* cos.(2π .* (0.1:0.1:0.9))) < 0.1

    @test derivative(solution).(0.1:0.1:0.9) == potential.(0.1:0.1:0.9, 1)
    @test_throws ArgumentError solution(0.25, 2)
end

@testset "min_allocated" begin
    buf = zeros(Float64, 32)
    alloc_on_first(c, b) = (c[] += 1; c[] == 1 ? Vector{Float64}(undef, 32) : b)
    alloc_on_second(c, b) = (c[] += 1; c[] == 2 ? Vector{Float64}(undef, 32) : b)
    alloc_until(c, k, b) = (c[] += 1; c[] <= k ? Vector{Float64}(undef, 32) : b)
    alloc_tiered(c) = (
        c[] += 1; c[] == 2 ? Vector{Float64}(undef, 256) : Vector{Float64}(undef, 8))
    count_kw(c, b; alloc = false, n = 0) = (
        c[] += n; alloc ? Vector{Float64}(undef, 32) : b)

    # Positive control: detects real allocations.
    @test min_allocated(collect, 1:16) > 0

    # Warm-up exclusion: an allocation on the first call is excluded from measured readings.
    c = Ref(0)
    if Base.JLOptions().code_coverage == 0
        @test min_allocated(1, alloc_on_first, c, buf) == 0
    else
        min_allocated(1, alloc_on_first, c, buf)
    end
    @test c[] == 2

    # Spike rejection and explicit `n`: call 2 spikes; n = 1 catches it, n = 2 rejects it.
    c = Ref(0)
    @test min_allocated(1, alloc_on_second, c, buf) > 0
    @test c[] == 2

    c = Ref(0)
    if Base.JLOptions().code_coverage == 0
        @test min_allocated(2, alloc_on_second, c, buf) == 0
    else
        min_allocated(2, alloc_on_second, c, buf)
    end
    @test c[] == 3

    # Spike rejection with a non-zero baseline (independent of coverage mode).
    @test min_allocated(2, alloc_tiered, Ref(0)) < min_allocated(1, alloc_tiered, Ref(0))

    # Default n = 5 readings after warm-up (6 total calls); spikes on calls 2..5 are rejected.
    c = Ref(0)
    if Base.JLOptions().code_coverage == 0
        @test min_allocated(alloc_until, c, 5, buf) == 0
    else
        min_allocated(alloc_until, c, 5, buf)
    end
    @test c[] == 6

    # Keyword forwarding, including a keyword named `n` without colliding with positional `n`.
    c = Ref(0)
    @test min_allocated(count_kw, c, buf; alloc = true, n = 7) > 0
    @test c[] == 42

    c = Ref(0)
    if Base.JLOptions().code_coverage == 0
        @test min_allocated(2, count_kw, c, buf; alloc = false, n = 3) == 0
    else
        min_allocated(2, count_kw, c, buf; alloc = false, n = 3)
    end
    @test c[] == 9
end

@testset "type stability and allocations" begin
    basis = FFTWBasis((0.0, 1.0), 64)
    solver = PoissonSolverFFT(basis)
    ρ = rand(length(solver))
    φ = similar(ρ)
    potential = Potential(basis, ρ)
    @test @inferred(solve!(φ, solver, ρ)) isa Vector{Float64}
    @test @inferred(potential(0.3)) isa Float64

    # Skipped where a run instruments coverage.
    if Base.JLOptions().code_coverage == 0
        @test min_allocated(solve!, φ, solver, ρ) == 0
        @test min_allocated(potential, 0.3) == 0
    end

    # The controls: the barrier sees an allocation where there is one.
    @test min_allocated((φ, solver, ρ) -> similar(ρ), φ, solver, ρ) > 0
    @test min_allocated(x -> similar(ρ), 0.3) > 0
end

@testset "a solve into views allocates nothing, $T" for T in (Float64, Float32)
    solver = PoissonSolverFFT(FFTWBasis(T.((0.0, 1.0)), 64))
    n = length(solver)
    ρ = view(T.(randn(n + 2)), 2:(n + 1))
    φ = view(zeros(T, n + 2), 2:(n + 1))
    @test @inferred(solve!(φ, solver, ρ)) === φ
    @test isapprox(φ, solve(solver, copy(ρ)); rtol = 8 * eps(T))

    # Views with a stride of 2, which the operator copies through its scratch.
    ρ₂ = view(T.(randn(2n)), 1:2:(2n))
    φ₂ = view(zeros(T, 2n), 1:2:(2n))
    @test @inferred(solve!(φ₂, solver, ρ₂)) === φ₂
    @test isapprox(φ₂, solve(solver, copy(ρ₂)); rtol = 8 * eps(T))

    # Skipped where a run instruments coverage.
    if Base.JLOptions().code_coverage == 0
        @test min_allocated(solve!, φ, solver, ρ) == 0
        @test min_allocated(solve!, φ₂, solver, ρ₂) == 0
    end
end

@testset "the derivative is inferred and allocates nothing, $T" for T in (Float64, Float32)
    basis = FFTWBasis(T.((0.0, 1.0)), 64)
    ds = derivative(Potential(basis, rand(T, length(basis))).potential, 1)
    x = T(0.3)
    @test @inferred(ds(x)) isa T

    if Base.JLOptions().code_coverage == 0
        @test min_allocated(ds, x) == 0
    end
    @test min_allocated(x -> similar(basis.xgrid), x) > 0
end

@testset "a wrong length is a DimensionMismatch" begin
    # Every backend checks the three lengths before it solves, so a wrong one is a
    # DimensionMismatch naming the three counts.
    for T in (Float64, Float32)
        solver = PoissonSolverFFT(FFTWBasis(T.((0.0, 1.0)), 64))

        @test_throws DimensionMismatch solve!(zeros(T, 64), solver, zeros(T, 63))
        @test_throws DimensionMismatch solve!(zeros(T, 63), solver, zeros(T, 64))

        # The three lengths are distinct here, so the message pins which length is which.
        err = try
            solve!(zeros(T, 62), solver, zeros(T, 63))
        catch e
            e
        end
        @test err isa DimensionMismatch
        @test err.msg ==
              "the solver has 64 degrees of freedom, but the right-hand side has 63 and the result 62"

        # A zero-length result and an equal-but-wrong result disagree with the solver too. A check
        # that compared only the result with the right-hand side would accept both.
        @test_throws DimensionMismatch solve!(zeros(T, 0), solver, zeros(T, 0))
        @test_throws DimensionMismatch solve!(zeros(T, 63), solver, zeros(T, 63))

        # The plans of the solver's SimpleSplines operator are UNALIGNED so that they accept a
        # contiguous view at an offset; a wrong-length view must reach the length check rather
        # than FFTW.
        long = zeros(T, 65)
        @test_throws DimensionMismatch solve!(zeros(T, 64), solver, view(long, 2:64))
        @test_throws DimensionMismatch solve!(view(long, 2:64), solver, zeros(T, 64))
    end
end

@testset "the function path reduces to the sampled vector path" begin
    # The function path reduces `f` through the shared hook, which for a grid samples the grid
    # points the vector path uses; the two are therefore `==`.
    for T in (Float64, Float32)
        basis = FFTWBasis(T.((0.0, 1.0)), 64)
        solver = PoissonSolverFFT(basis)
        f = x -> T(4π^2 * sin(2π * x) + 0.3 * cos(6π * x))
        rhs = f.(basis.xgrid[1:(end - 1)])

        @test solve(solver, f) == solve!(similar(rhs), solver, rhs)
        @test solve!(similar(rhs), solver, f) == solve!(similar(rhs), solver, rhs)

        # A contiguous view at an offset is a valid right-hand side too, because the plans accept
        # one.
        wider = zeros(T, 65)
        wider[2:65] .= rhs
        @test solve!(similar(rhs), solver, view(wider, 2:65)) ==
              solve!(similar(rhs), solver, rhs)
    end
end

@testset "inference on both right-hand side kinds" begin
    function probe(::Type{T}) where {T}
        basis = FFTWBasis(T.((0.0, 1.0)), 64)
        solver = PoissonSolverFFT(basis)
        ρ = rand(T, length(solver))
        f = x -> T(4π^2 * sin(2π * x))
        (@inferred(solve!(similar(ρ), solver, ρ)),
            @inferred(solve!(similar(ρ), solver, f)),
            @inferred(solve(solver, ρ)), @inferred(solve(solver, f)))
    end
    for T in (Float64, Float32)
        a, b, c, d = probe(T)
        @test a isa Vector{T} && b isa Vector{T}
        @test c isa Vector{T} && d isa Vector{T}
    end
end
