# Draws the figures in docs/figures/ from results/, and records which results each one shows.

using CairoMakie
using Printf
using SHA
using ShockCatch: DGSEM, Burgers, SineWave, coordinates, exact_solution, interpolation_matrix, shock_time
using TOML

const ROOT = dirname(@__DIR__)
const FIGURES = joinpath(ROOT, "docs", "figures")
const INK, MUTED, GRID = colorant"#191919", colorant"#666666", colorant"#e4e4e4"
# One hue from light to dark, since the degree is an ordered quantity.
const DEGREE_COLOURS = [colorant"#84b9f3", colorant"#519ced", colorant"#257de0", colorant"#1b64be", colorant"#0e3d7e"]
const NUMERICAL, CONTROL = colorant"#257de0", colorant"#f47230"

set_theme!(Theme(fontsize = 14, textcolor = INK, backgroundcolor = :white,
                 Axis = (xgridcolor = GRID, ygridcolor = GRID, topspinevisible = false, rightspinevisible = false,
                         leftspinecolor = MUTED, bottomspinecolor = MUTED, xtickcolor = MUTED, ytickcolor = MUTED,
                         xticklabelcolor = MUTED, yticklabelcolor = MUTED, titlealign = :left, titlefont = :bold)))

results(name) = TOML.parsefile(joinpath(ROOT, "results", name))["series"]

function draw(figure, name, source)
    save(joinpath(FIGURES, name), figure; px_per_unit = 2)
    return name => Dict("results" => source, "sha256" => bytes2hex(open(sha256, joinpath(ROOT, "results", source))))
end

function convergence_figure()
    source = "burgers_convergence.toml"
    series = filter(s -> s["study"] == "matched step", results(source))
    figure = Figure(size = (1080, 440))
    panels = [(2.0, "2 + sin x, no sonic point"), (0.0, "sin x, sonic points on faces"), (0.3, "0.3 + sin x, sonic points in elements")]
    axes = map(enumerate(panels)) do (column, (mean, title))
        axis = Axis(figure[1, column]; title, xscale = log2, yscale = log10, xlabel = "elements",
                    ylabel = column == 1 ? "largest error" : "", xticks = [16, 32, 64, 128, 256],
                    xtickformat = values -> string.(round.(Int, values)),
                    yticks = LogTicks(-12:2:0), yticklabelsvisible = column == 1)
        for s in sort(filter(s -> s["mean"] == mean, series); by = s -> s["p"])
            p, n, e = s["p"], s["elements"], s["max_error"]
            lines!(axis, n, e; color = DEGREE_COLOURS[p], linewidth = 2)
            scatter!(axis, n, e; color = DEGREE_COLOURS[p], markersize = 10, strokecolor = :white, strokewidth = 2)
            text!(axis, n[end], e[end]; text = @sprintf("p = %d: %.2f", p, log2(e[end-1] / e[end])), color = INK,
                  fontsize = 12, align = (:left, :center), offset = (8, 0))
        end
        xlims!(axis, 13, 900)
        axis
    end
    linkyaxes!(axes...)
    Label(figure[0, 1:3], "Error at half the shock time, with the order measured between the two finest meshes";
          halign = :left, color = MUTED)
    return draw(figure, "burgers_convergence.png", source)
end

function unstabilised_figure()
    source = "burgers_profiles.toml"
    series = results(source)
    find(mean, form) = only(s for s in series if (s["mean"], s["volume_form"]) == (mean, form))
    p, n = series[1]["p"], series[1]["elements"]
    dg = DGSEM(Burgers(), p, n)
    fine = range(-1, 1, 21)
    to_fine, x = interpolation_matrix(dg.basis, fine), coordinates(dg, fine)
    figure = Figure(size = (1080, 720))

    function profile!(position, mean, form, colour, title; ylabel = "")
        s = find(mean, form)
        axis = Axis(position; title, ylabel, xlabel = "x", xticks = ([0, pi, 2pi], ["0", "π", "2π"]))
        wave = SineWave(mean, 1)
        exact_x = range(0, 2pi, 2001)
        u = to_fine * reshape(s["profile"], p + 1, n)
        # A gap between the elements shows the jumps instead of joining them with a line.
        broken(M) = vec([M; fill(NaN, 1, n)])
        lines!(axis, broken(x), broken(u); color = colour, linewidth = 2, label = "numerical")
        lines!(axis, exact_x, exact_solution.(Ref(wave), exact_x, s["profile_time"]); color = INK, linewidth = 1.2, label = "exact")
        xlims!(axis, 0, 2pi)
        return axis
    end
    time = @sprintf("%.2f", find(2.0, "weak")["profile_time"])
    a = profile!(figure[1, 1], 2.0, "weak", NUMERICAL, "2 + sin x, weak form"; ylabel = "u")
    b = profile!(figure[1, 2], 0.3, "weak", NUMERICAL, "0.3 + sin x, weak form")
    c = profile!(figure[1, 3], 0.3, "split", CONTROL, "0.3 + sin x, split form")
    linkyaxes!(b, c)
    axislegend(a; position = :lt, framevisible = false)
    axislegend(c; position = :rt, framevisible = false)

    energy = Axis(figure[2, 1:3]; title = "Energy of 0.3 + sin x, relative to the start", xlabel = "time in shock times",
                  ylabel = "energy", yscale = log10, yticks = LogTicks(0:4))
    vlines!(energy, [1.0]; color = MUTED, linewidth = 1.5, linestyle = :dash)
    text!(energy, 1.0, 1e3; text = "shock forms", color = MUTED, fontsize = 12, offset = (6, 0), align = (:left, :center))
    for (form, colour) in (("weak", NUMERICAL), ("split", CONTROL))
        s = find(0.3, form)
        lines!(energy, s["times"], s["energy"]; color = colour, linewidth = 2, label = "$form form")
    end
    xlims!(energy, 0, 3)
    axislegend(energy; position = :rt, framevisible = false)
    rowsize!(figure.layout, 2, Relative(0.36))
    Label(figure[0, 1:3], "No shock capturing, p = $p, $n elements. Top row: solution at $time shock times"; halign = :left, color = MUTED)
    return draw(figure, "burgers_unstabilised.png", source)
end

sources = Dict([convergence_figure(), unstabilised_figure()])
open(io -> TOML.print(io, sources; sorted = true), joinpath(FIGURES, "sources.toml"), "w")
