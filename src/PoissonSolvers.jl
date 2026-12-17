module PoissonSolvers

using LinearAlgebra: LinearAlgebra, Symmetric, dot, eigen, mul!
using SimpleSplines: SimpleSplines, AbstractBSplineBasis, BSplineBasis, Dirichlet,
                     MassOperator, PeriodicBSplineBasis, SpectralOperator, Spline,
                     SplineQuadrature,
                     TensorProductBasis, TensorProductQuadrature, UniformMesh, bases,
                     basis_values, contract, degree, mass_matrix, mass_operator,
                     mass_solve!, mesh, nbasis, polynomial_reproduction, quadrature_nodes,
                     quadrature_sample, quadrature_weights, quadratures, stiffness_matrix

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
public issolvable

include("poisson_spline_2d.jl")
include("helmholtz_spline.jl")
include("spline_solvers.jl")

export HelmholtzSolverSpline
public SplineOperator2DEigen

include("matrixfree.jl")

export FiniteDifferenceBasis
export PoissonSolverMatrixFree

end
