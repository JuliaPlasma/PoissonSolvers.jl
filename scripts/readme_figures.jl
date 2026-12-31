# Generate dark and light static PNG figures for the PoissonSolvers.jl README:
#   2D B-spline Galerkin Poisson potential & electric field (-∇ϕ) + 1D backend convergence
#   (FFT spectral, cubic/quartic B-spline Galerkin, and 2nd/4th-order matrix-free FD).
#
# Run from the repository root using the scripts environment:
#
#   julia --startup-file=no --project=scripts -e 'using Pkg; Pkg.instantiate()'
#   julia --startup-file=no --project=scripts scripts/readme_figures.jl --results-dir results

using CairoMakie
using CairoMakie: RGBf, RGBAf
using PoissonSolvers
using SimpleSplines

struct ThemeSpec
    name::String
    bg::RGBf
    panel_bg::RGBf
    border::RGBf
    grid::RGBAf
    text::RGBf
    subtext::RGBf
    arrow_color::RGBAf
    cmap::Symbol
    c_fft::RGBf
    c_spl5::RGBf
    c_spl3::RGBf
    c_fd4::RGBf
    c_fd2::RGBf
end

const DARK_THEME = ThemeSpec(
    "dark",
    RGBf(0.051, 0.067, 0.090),        # #0D1117 GitHub Dark
    RGBf(0.075, 0.098, 0.133),        # #131922 elevated slate
    RGBf(0.165, 0.208, 0.275),        # #2A3546 card border
    RGBAf(1.0, 1.0, 1.0, 0.065),
    RGBf(0.902, 0.929, 0.953),        # #E6EDF3 primary text
    RGBf(0.580, 0.635, 0.714),        # #94A2B6 muted text
    RGBAf(0.95, 0.97, 1.0, 0.72),
    :vik,
    RGBf(0.204, 0.827, 0.600),        # emerald (FFT)
    RGBf(0.220, 0.741, 0.973),        # sky cyan (Spline k=5)
    RGBf(0.655, 0.545, 0.980),        # violet (Spline k=3)
    RGBf(0.984, 0.573, 0.235),        # coral (FD order 4)
    RGBf(0.973, 0.443, 0.443)         # rose (FD order 2)
)

const LIGHT_THEME = ThemeSpec(
    "light",
    RGBf(1.0, 1.0, 1.0),              # #FFFFFF GitHub Light
    RGBf(0.973, 0.980, 0.988),        # #F8FAFC slate-50
    RGBf(0.847, 0.878, 0.914),        # #D8E0E9 card border
    RGBAf(0.05, 0.10, 0.20, 0.065),
    RGBf(0.059, 0.090, 0.165),        # #0F172A slate text
    RGBf(0.329, 0.392, 0.482),        # #54647B muted text
    RGBAf(0.08, 0.14, 0.24, 0.72),
    :vik,
    RGBf(0.020, 0.588, 0.412),        # emerald (FFT)
    RGBf(0.008, 0.518, 0.780),        # ocean blue (Spline k=5)
    RGBf(0.486, 0.227, 0.929),        # violet (Spline k=3)
    RGBf(0.918, 0.345, 0.047),        # vermilion (FD order 4)
    RGBf(0.863, 0.149, 0.149)         # crimson (FD order 2)
)

function style_axis!(ax::Axis, th::ThemeSpec)
    ax.backgroundcolor = th.panel_bg
    ax.xgridcolor = th.grid
    ax.ygridcolor = th.grid
    ax.xminorgridvisible = false
    ax.yminorgridvisible = false
    ax.topspinecolor = th.border
    ax.bottomspinecolor = th.border
    ax.leftspinecolor = th.border
    ax.rightspinecolor = th.border
    ax.spinewidth = 1.0
    ax.xlabelcolor = th.subtext
    ax.ylabelcolor = th.subtext
    ax.xticklabelcolor = th.subtext
    ax.yticklabelcolor = th.subtext
    ax.xtickcolor = th.border
    ax.ytickcolor = th.border
    ax.titlecolor = th.text
    ax.xlabelsize = 12.5
    ax.ylabelsize = 12.5
    ax.xticklabelsize = 10.5
    ax.yticklabelsize = 10.5
    ax.titlesize = 12.5
    ax.titlegap = 6
    return ax
end

function compute_poisson_data()
    # 2D B-spline Galerkin Poisson solve: periodic in x ∈ [0, 2], Dirichlet in y ∈ [0, 1]
    bx = BSplineBasis(UniformMesh(24, (0.0, 2.0)), 3, Periodic())
    by = BSplineBasis(UniformMesh(16, (0.0, 1.0)), 3, Dirichlet())
    B = bx ⊗ by
    ρ2d(x, y) = 2π^2 * sin(π * x) * sin(π * y) + 5π^2 * cos(2π * x) * sin(π * y)
    ϕ2d = Potential(B, ρ2d)

    xs = collect(range(0.0, 2.0; length = 121))
    ys = collect(range(0.0, 1.0; length = 61))
    Z = [ϕ2d(x, y) for x in xs, y in ys]

    ax_q = collect(range(0.12, 1.88; length = 15))
    ay_q = collect(range(0.10, 0.90; length = 9))
    Ex = [-ϕ2d((x, y), (1, 0)) for x in ax_q, y in ay_q]
    Ey = [-ϕ2d((x, y), (0, 1)) for x in ax_q, y in ay_q]

    # 1D periodic convergence across backends
    ρ1d(x) = (2π)^2 * sin(2π * x) + (4π)^2 * 0.5 * cos(4π * x)
    ϕ1d_ex(x) = sin(2π * x) + 0.5 * cos(4π * x)
    Ns = [8, 16, 32, 64, 128]
    err_fft = Float64[]
    err_spl5 = Float64[]
    err_spl3 = Float64[]
    err_fd4 = Float64[]
    err_fd2 = Float64[]

    xprobe = collect(range(0.0, 1.0; length = 503))[1:(end - 1)]
    for N in Ns
        # FFT
        g = FFTWBasis((0.0, 1.0), N)
        ϕg = Potential(g, ρ1d)
        xg = g.xgrid[1:(end - 1)]
        push!(err_fft, max(maximum(abs(ϕg(x) - ϕ1d_ex(x)) for x in xg), 1e-16))

        # Spline k=5 (degree 4) and k=3 (degree 2)
        b5 = PeriodicBasisSpline((0.0, 1.0), 5, N)
        ϕ5 = Potential(b5, ρ1d)
        push!(err_spl5, max(maximum(abs(ϕ5(x) - ϕ1d_ex(x)) for x in xprobe), 1e-16))

        b3 = PeriodicBasisSpline((0.0, 1.0), 3, N)
        ϕ3 = Potential(b3, ρ1d)
        push!(err_spl3, max(maximum(abs(ϕ3(x) - ϕ1d_ex(x)) for x in xprobe), 1e-16))

        # Matrix-free FD (4th and 2nd order)
        fd4 = FiniteDifferenceBasis((0.0, 1.0), N; order = 4)
        ϕ4 = Potential(fd4, ρ1d)
        xf4 = fd4.xgrid[1:(end - 1)]
        push!(err_fd4, max(maximum(abs(ϕ4(x) - ϕ1d_ex(x)) for x in xf4), 1e-16))

        fd2 = FiniteDifferenceBasis((0.0, 1.0), N; order = 2)
        ϕ2 = Potential(fd2, ρ1d)
        xf2 = fd2.xgrid[1:(end - 1)]
        push!(err_fd2, max(maximum(abs(ϕ2(x) - ϕ1d_ex(x)) for x in xf2), 1e-16))
    end

    return (;
        xs, ys, Z, ax_q, ay_q, Ex, Ey, Ns, err_fft, err_spl5, err_spl3, err_fd4, err_fd2)
end

function render_poisson(data, th::ThemeSpec, outdir::String)
    fig = Figure(size = (960, 460), backgroundcolor = th.bg,
        figure_padding = (14, 18, 12, 14))

    header = fig[1, 1:2] = GridLayout(; halign = :left)
    Label(
        header[1, 1], "PoissonSolvers.jl — 2D B-Spline Galerkin & 1D Backend Convergence";
        fontsize = 16.0, font = :bold, color = th.text, halign = :left, tellwidth = false)
    Label(header[2, 1],
        "−Δϕ = ρ  •  tensor-product B-spline potential with electric field −∇ϕ  &  1D periodic backend errors";
        fontsize = 11.5, color = th.subtext, halign = :left, tellwidth = false)
    rowgap!(header, 1, 2)

    ax_2d = Axis(fig[2, 1];
        title = "2D Potential ϕ(x, y) & Electric Field −∇ϕ  (Periodic × Dirichlet)",
        xlabel = L"x", ylabel = L"y",
        aspect = DataAspect(),
        limits = ((0.0, 2.0), (0.0, 1.0)),
        xticks = [0.0, 0.5, 1.0, 1.5, 2.0],
        yticks = [0.0, 0.25, 0.5, 0.75, 1.0]
    )
    style_axis!(ax_2d, th)

    vmax = maximum(abs, data.Z)
    hm = heatmap!(ax_2d, data.xs, data.ys, data.Z;
        colormap = th.cmap, colorrange = (-vmax, vmax))
    contour!(ax_2d, data.xs, data.ys, data.Z;
        levels = 9, color = RGBAf(th.text.r, th.text.g, th.text.b, 0.30), linewidth = 0.8)
    arrows2d!(ax_2d, data.ax_q, data.ay_q, data.Ex, data.Ey;
        lengthscale = 0.015, color = th.arrow_color, shaftwidth = 1.2, tipwidth = 5.5,
        tiplength = 6.5)
    Colorbar(fig[3, 1], hm; vertical = false, flipaxis = false,
        label = L"\phi(x, y)", labelcolor = th.subtext, ticklabelcolor = th.subtext,
        tickcolor = th.border, spinewidth = 0.8, height = 12)

    ax_1d = Axis(fig[2:3, 2];
        title = "1D Periodic Solver Convergence  (L∞ Error)",
        xlabel = "Grid / Cells N", ylabel = L"\|\phi_h - \phi\|_\infty",
        xscale = log2, yscale = log10,
        limits = ((6.5, 160.0), (1e-16, 1.0)),
        xticks = data.Ns,
        yticks = ([1e-15, 1e-12, 1e-9, 1e-6, 1e-3, 1.0],
            [L"10^{-15}", L"10^{-12}", L"10^{-9}", L"10^{-6}", L"10^{-3}", L"10^{0}"])
    )
    style_axis!(ax_1d, th)

    series = [
        (data.err_fd2, th.c_fd2, "FD order 2 (CG)"),
        (data.err_fd4, th.c_fd4, "FD order 4 (CG)"),
        (data.err_spl3, th.c_spl3, "Spline (k = 3)"),
        (data.err_spl5, th.c_spl5, "Spline (k = 5)"),
        (data.err_fft, th.c_fft, "FFT spectral")
    ]
    for (vals, col, lbl) in series
        lines!(ax_1d, data.Ns, vals; color = col, linewidth = 2.1, label = lbl)
        scatter!(ax_1d, data.Ns, vals; color = col, markersize = 7.0,
            strokecolor = th.bg, strokewidth = 0.8)
    end
    axislegend(ax_1d; position = :lb, framevisible = false, labelcolor = th.text,
        labelsize = 10.5, padding = (4, 4, 2, 2), margin = (8, 8, 28, 8))

    colsize!(fig.layout, 1, Relative(0.54))
    colsize!(fig.layout, 2, Relative(0.46))
    rowsize!(fig.layout, 1, Auto())
    rowgap!(fig.layout, 1, 10)
    rowgap!(fig.layout, 2, 6)
    colgap!(fig.layout, 1, 16)

    out_png = joinpath(outdir, "poisson_solvers_$(th.name).png")
    save(out_png, fig; px_per_unit = 1.5)
    return out_png
end

function parse_args(args::Vector{String})
    results_dir = joinpath(pwd(), "results")
    i = 1
    while i <= length(args)
        arg = args[i]
        if arg == "--results-dir"
            i < length(args) || error("--results-dir requires a path argument")
            val = args[i + 1]
            (isempty(val) || startswith(val, "-")) &&
                error("--results-dir requires a path argument")
            results_dir = val
            i += 2
        elseif startswith(arg, "--results-dir=")
            val = String(split(arg, "="; limit = 2)[2])
            isempty(val) && error("--results-dir requires a path argument")
            results_dir = val
            i += 1
        else
            error("unknown argument: $arg")
        end
    end
    return (; results_dir)
end

function main(args::Vector{String} = ARGS)
    opts = parse_args(args)
    mkpath(opts.results_dir)
    data = compute_poisson_data()
    outputs = String[]
    for th in (DARK_THEME, LIGHT_THEME)
        push!(outputs, render_poisson(data, th, opts.results_dir))
    end
    return outputs
end

if abspath(PROGRAM_FILE) == @__FILE__
    for path in main()
        println("Wrote ", path, " (", round(filesize(path) / 1024; digits = 1), " KiB)")
    end
end
