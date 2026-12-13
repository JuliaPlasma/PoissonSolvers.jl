module PoissonSolvers

# Extended on this package's own solution and solver types, so that a caller who has `using
# PoissonSolvers` can reach a solution the same way they would reach a `SimpleSplines.Spline`.
import SimpleSplines: basis, coefficients, derivative

export basis, coefficients, derivative

include("poisson.jl")

export PoissonSolver
export solve!, solve

include("potential.jl")

export Potential
public rhs, update!

include("poisson_fft.jl")

export FFTWBasis
export PoissonSolverFFT

include("poisson_spline.jl")

export PeriodicBasisSpline, DirichletBasisSpline
export PoissonSolverSpline

include("poisson_spline_2d.jl")
include("helmholtz_spline.jl")
include("spline_solvers.jl")

export HelmholtzSolverSpline

include("matrixfree.jl")

export FiniteDifferenceBasis
export PoissonSolverMatrixFree

end
