using JET
using PoissonSolvers
using PoissonSolvers: update!
using SimpleSplines
using Test

# Static optimisation analysis of two hot paths that the tests assert with `@allocated`, `solve!`
# and the one-argument `Potential` functor, at the concrete argument types those tests pass. A
# runtime dispatch on one of these paths is what the allocation tests measure only indirectly.
#
# Each further element type that a test outside `test/quality/` passes directly to the same
# method gets one line too, and so does each view at an offset it solves with: `Float32` for the
# `Potential` functor (test/potential.jl), and `Float32` and the unit-stride view for `solve!`
# (test/verification/tight_solves.jl). Another backend or another basis at the same element type
# needs no line. An element type that reaches a method only through another function gets none:
# the `Float32` solves of `solve` (test/matrixfree.jl) and of the `Potential` constructor
# (test/potential.jl) reach `solve!` that way.

if isdefined(JET, :JET_AVAILABLE) ? JET.JET_AVAILABLE :
   (isdefined(JET, :JET_LOADABLE) ? JET.JET_LOADABLE : true)
    m = (PoissonSolvers,)

    # test/poisson_fft.jl: solve! and the Potential functor on a grid basis
    fft = FFTWBasis((0.0, 1.0), 64)
    @test isempty(JET.get_reports(JET.report_opt(solve!,
        (Vector{Float64}, typeof(PoissonSolverFFT(fft)), Vector{Float64}); target_modules = m)))
    @test isempty(JET.get_reports(JET.report_opt(Potential(fft), (Float64,); target_modules = m)))

    # test/potential.jl: the Potential functor on a Float32 grid basis
    fft32 = FFTWBasis(Float32.((0.0, 1.0)), 64)
    @test isempty(JET.get_reports(JET.report_opt(Potential(fft32), (Float32,);
        target_modules = m)))

    # test/poisson_spline.jl: solve! on a periodic and a Dirichlet spline basis, which reach
    # different factorisations
    for b in (PeriodicBasisSpline((0.0, 1.0), 5, 32), DirichletBasisSpline((0.0, 1.0), 5, 32))
        @test isempty(JET.get_reports(JET.report_opt(solve!,
            (Vector{Float64}, typeof(PoissonSolverSpline(b)), Vector{Float64});
            target_modules = m)))
    end

    # test/matrixfree.jl: solve! of the matrix-free solver; the stencil order is a field, so
    # orders 2 and 4 give the same argument types
    grid = FiniteDifferenceBasis((0.0, 1.0), 64; order = 4)
    @test isempty(JET.get_reports(JET.report_opt(solve!,
        (Vector{Float64}, typeof(PoissonSolverMatrixFree(grid)), Vector{Float64});
        target_modules = m)))

    # test/verification/tight_solves.jl: solve! of each backend at both element types, with a
    # vector right-hand side, with the unit-stride view at an offset that the same file solves
    # with, and with that view as the result of a function right-hand side. The function returns
    # the other element type, as there. The periodic and the Dirichlet spline reach different
    # factorisations.
    other(x::Float32) = 2.0 * x
    other(x::Float64) = Float32(2.0 * x)
    for T in (Float32, Float64)
        domain = T.((0.0, 1.0))
        V = typeof(view(zeros(T, 66), 2:65))
        for p in (PoissonSolverFFT(FFTWBasis(domain, 64)),
                PoissonSolverSpline(PeriodicBasisSpline(domain, 5, 32)),
                PoissonSolverSpline(DirichletBasisSpline(domain, 5, 32)),
                PoissonSolverMatrixFree(FiniteDifferenceBasis(domain, 64; order = 4))),
            types in ((Vector{T}, typeof(p), Vector{T}), (Vector{T}, typeof(p), V),
                (V, typeof(p), typeof(other)))

            @test isempty(JET.get_reports(JET.report_opt(solve!, types; target_modules = m)))
        end
    end

    # test/poisson_spline_2d.jl: 2D PoissonSolverSpline (FFT and Eigen), 1D and 2D
    # HelmholtzSolverSpline, SplineOperator2DEigen, and 2D Potential update! at both element
    # types.
    for T in (Float32, Float64)
        domain = T.((0.0, 1.0))
        b1_p = BSplineBasis(UniformMesh(10, domain), 2, Periodic())
        b1_d = BSplineBasis(UniformMesh(10, domain), 2, Dirichlet())
        b2_p = BSplineBasis(UniformMesh(12, domain), 3, Periodic())
        b2_d = BSplineBasis(UniformMesh(12, domain), 3, Dirichlet())

        for h1 in (HelmholtzSolverSpline(b1_p, T(1.0), T(0.04)),
            HelmholtzSolverSpline(b1_d, T(1.0), T(0.04)))
            @test isempty(JET.get_reports(JET.report_opt(solve!,
                (Vector{T}, typeof(h1), Vector{T}); target_modules = m)))
        end

        for B in (b1_p ⊗ b2_p, b1_d ⊗ b2_d)
            N = nbasis(B)
            V2 = typeof(view(zeros(T, N + 4), 2:(N + 1)))
            n1, n2 = size(B)
            S2 = typeof(view(zeros(T, 2n1, n2), 1:2:(2n1), :))
            for p2 in (PoissonSolverSpline(B), HelmholtzSolverSpline(B, T(1.0), T(0.04))),
                types in ((Matrix{T}, typeof(p2), Matrix{T}),
                    (Vector{T}, typeof(p2), Vector{T}),
                    (Matrix{T}, typeof(p2), Vector{T}),
                    (V2, typeof(p2), V2),
                    (S2, typeof(p2), S2))

                @test isempty(JET.get_reports(JET.report_opt(solve!, types; target_modules = m)))
            end

            # The public eigen operator, which a uniform periodic basis also builds.
            op = PoissonSolvers.SplineOperator2DEigen(B)
            for types in ((Matrix{T}, typeof(op), Matrix{T}),
                (Vector{T}, typeof(op), Vector{T}),
                (Matrix{T}, typeof(op), Vector{T}))
                @test isempty(JET.get_reports(JET.report_opt(solve!, types; target_modules = m)))
            end

            pot2 = Potential(B)
            for types in ((typeof(pot2), Matrix{T}), (typeof(pot2), Vector{T}), (typeof(pot2),))
                @test isempty(JET.get_reports(JET.report_opt(update!, types; target_modules = m)))
            end
        end
    end
else
    @test_skip "JET does not work on Julia $VERSION"  # aviatesk/JET.jl#681
end
