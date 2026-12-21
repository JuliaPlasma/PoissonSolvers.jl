using SafeTestsets

const GROUPS = isempty(ARGS) ? ["core", "slow"] : ARGS

if "core" in GROUPS
    @safetestset "Aqua" include("quality/aqua.jl")
    @safetestset "ExplicitImports" include("quality/explicit_imports.jl")
    @safetestset "JET" include("quality/jet.jl")
    @safetestset "Right-hand sides" include("poisson.jl")
    @safetestset "FFT Solvers" include("poisson_fft.jl")
    @safetestset "Spline Solvers" include("poisson_spline.jl")
    @safetestset "2D Spline and Helmholtz Solvers" include("poisson_spline_2d.jl")
    @safetestset "Spline Solver Types" include("spline_solvers.jl")
    @safetestset "Matrix-Free Solvers" include("matrixfree.jl")
    @safetestset "Tight Float32 solves" include("verification/tight_solves.jl")
    @safetestset "Potential" include("potential.jl")
    @safetestset "Right-hand side element types" include("integration/rhs_eltype.jl")
    @safetestset "FFT Solvers beside FFTA" include("integration/ffta.jl")
end
