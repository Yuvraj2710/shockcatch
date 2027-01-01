# Draws the figures in docs/figures/ from results/, and records which results each one shows.

using Base64: base64decode
using CairoMakie
using Printf
using SHA
using ShockCatch: DGSEM, Burgers, SineWave, coordinates, exact_solution, interpolation_matrix, shock_time
using TOML

const ROOT = dirname(@__DIR__)
include("shock_measures.jl")
include("euler_cases.jl")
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

function shock_capturing_figure()
    source = "burgers_shock_capturing_profiles.toml"
    file = TOML.parsefile(joinpath(ROOT, "results", source))
    series, time = file["series"], file["settings"]["time_in_shock_times"]
    methods = [("none", "No shock capturing"), ("limiter", "Slope limiter"), ("viscosity", "Artificial viscosity"), ("blending", "Subcell blending")]
    p, n = series[1]["p"], series[1]["elements"]
    dg = DGSEM(Burgers(), p, n)
    fine = range(-1, 1, 41)
    to_fine, x, h = interpolation_matrix(dg.basis, fine), coordinates(dg, fine), 2pi / n
    figure = Figure(size = (1080, 860))
    # A gap between the elements shows the jumps instead of joining them with a line.
    broken(M) = vec([M; fill(NaN, 1, n)])

    function panel(row, column, mean, name; kind)
        s = only(s for s in series if (s["mean"], s["method"]) == (mean, name))
        wave = SineWave(mean, 1)
        shock = pi + mean * time
        # Distance to the shock in elements, on the periodic mesh.
        distance = (mod.(x .- shock .+ pi, 2pi) .- pi) ./ h
        # Elements that straddle the far end of the domain would draw a line across the panel.
        for e in 1:n
            maximum(distance[:, e]) - minimum(distance[:, e]) > 2 && (distance[:, e] .= NaN)
        end
        title = row == 1 ? last(methods[column]) : ""
        axis = kind == :solution ?
            Axis(figure[row, column]; title, ylabel = column == 1 ? "u, $(mean == 2 ? "2" : "0.3") + sin x" : "", yticklabelsvisible = column == 1) :
            Axis(figure[row, column]; yscale = log10, yticks = LogTicks(-8:2:0), xticks = -10:5:10, xlabel = "distance from the shock in elements",
                 ylabel = column == 1 ? "error, 2 + sin x" : "", yticklabelsvisible = column == 1)
        vlines!(axis, -15:15; color = GRID, linewidth = 1)
        if isempty(s["profile"])
            text!(axis, 0, mean; text = @sprintf("blew up at %.2f\nshock times", s["blow_up_time"]), align = (:center, :center), color = MUTED)
        else
            u = to_fine * reshape(s["profile"], p + 1, n)
            if kind == :solution
                lines!(axis, broken(distance), broken(u); color = NUMERICAL, linewidth = 2, label = "numerical")
            else
                error = max.(abs.(u .- exact_solution.(Ref(wave), x, time)), 1e-9)
                lines!(axis, broken(distance), broken(error); color = NUMERICAL, linewidth = 1.5)
            end
        end
        if kind == :solution
            offsets = [range(-4, -1e-6, 200); range(1e-6, 4, 200)]
            lines!(axis, offsets, exact_solution.(Ref(wave), shock .+ h .* offsets, time); color = INK, linewidth = 1.2, label = "exact")
            xlims!(axis, -4, 4)
            ylims!(axis, mean - 1.6, mean + 1.6)
        else
            xlims!(axis, -15, 15)
            ylims!(axis, 1e-9, 3)
        end
        axis.xgridvisible = false
        return axis
    end
    for (column, (name, _)) in enumerate(methods)
        top = panel(1, column, 2.0, name; kind = :solution)
        panel(2, column, 0.3, name; kind = :solution)
        panel(3, column, 2.0, name; kind = :error)
        column == 1 && axislegend(top; position = :rt, framevisible = false)
    end
    Label(figure[0, 1:4], "Burgers' equation at $time shock times, p = $p, $n elements. Vertical lines are one element apart";
          halign = :left, color = MUTED)
    return draw(figure, "burgers_shock_capturing.png", source)
end

function euler_figure()
    source = "euler_profiles.toml"
    series = results(source)
    reference = TOML.parsefile(joinpath(ROOT, "results", "shu_osher_reference.toml"))["settings"]["density"]
    methods = [("none", "No shock capturing"), ("limiter", "Slope limiter"), ("viscosity", "Artificial viscosity"), ("blending", "Subcell blending")]
    # Row, case, part of the domain that is shown, limits of the density
    rows = [("Sod", SOD, (0.2, 0.95), (0.05, 1.1)), ("Lax", LAX, (0.15, 0.85), (0.1, 1.6)),
            ("Shu-Osher", with_reference(SHU_OSHER, reference), (-3.2, 3.0), (0.5, 5.2)), ("Shu-Osher, detail", with_reference(SHU_OSHER, reference), (0.4, 2.5), (2.9, 4.9))]
    figure = Figure(size = (1080, 1040))
    for (row, (label, case, (left, right), limits)) in enumerate(rows), (column, (name, title)) in enumerate(methods)
        s = only(s for s in series if (s["case"], s["method"]) == (case.name, name))
        p, n = s["p"], s["elements"]
        dg = DGSEM(GAS, p, n; case.domain, case.boundary)
        fine = range(-1, 1, 21)
        x, values = coordinates(dg, fine), interpolation_matrix(dg.basis, fine) * reshape(s["profile"], p + 1, n)
        axis = Axis(figure[row, column]; title = row == 1 ? title : "", ylabel = column == 1 ? "density, $label" : "",
                    xlabel = row == length(rows) ? "x" : "", xticks = WilkinsonTicks(4), yticklabelsvisible = column == 1)
        exact_x = range(left, right, 1500)
        lines!(axis, exact_x, case.exact.(exact_x, case.end_time); color = INK, linewidth = 1.2, label = "exact or reference")
        # A gap between the elements shows the jumps instead of joining them with a line.
        broken(M) = vec([M; fill(NaN, 1, n)])
        lines!(axis, broken(x), broken(values); color = NUMERICAL, linewidth = 1.8, label = "numerical")
        xlims!(axis, left, right)
        ylims!(axis, limits...)
        row == 1 && column == 1 && axislegend(axis; position = :rt, framevisible = false)
    end
    elements(name) = only(unique(s["elements"] for s in series if s["case"] == name))
    Label(figure[0, 1:4], "Density at the end time, p = $(series[1]["p"]), HLLC flux, positivity limiter on. $(elements("Sod")) elements for Sod and Lax, $(elements("Shu-Osher")) for Shu-Osher";
          halign = :left, color = MUTED)
    return draw(figure, "euler_shock_capturing.png", source)
end

function double_mach_figure()
    source = "double_mach_pictures.toml"
    file = TOML.parsefile(joinpath(ROOT, "results", source))
    series, (low, high) = file["series"], file["settings"]["density_scale"]
    runs = TOML.parsefile(joinpath(ROOT, "results", "double_mach.toml"))["series"]
    methods = [("none", "No shock capturing"), ("limiter", "Slope limiter"), ("viscosity", "Artificial viscosity"), ("blending", "Subcell blending")]
    shown = first(s for s in series if s["method"] != "reference")
    p, n = shown["p"], shown["elements_per_unit"]
    # One hue from light to dark, as the density is an ordered quantity.
    colormap, colorrange = [colorant"#f2f7fd"; DEGREE_COLOURS; colorant"#06182f"], (1.4, 22)

    figure = Figure(size = (1080, 1340))
    function picture!(position, s; options...)
        bytes = reshape(base64decode(s["bytes"]), s["size"]...)
        edges(key, count) = range(s[key]..., count + 1)
        axis = Axis(position; aspect = DataAspect(), xgridvisible = false, ygridvisible = false, options...)
        map = heatmap!(axis, edges("x", size(bytes, 1)), edges("y", size(bytes, 2)), low .+ (high - low) .* bytes ./ 255; colormap, colorrange)
        return axis, map
    end
    whole, close = sort(filter(s -> s["method"] == "reference", series); by = s -> first(s["x"]))
    axis, map = picture!(figure[1, 1:2], whole; title = "Reference: subcell blending, Rusanov flux, p = $(whole["p"]), $(whole["elements_per_unit"]) elements per unit length", xlabel = "x", ylabel = "y")
    (left, right), (bottom, top) = close["x"], close["y"]
    poly!(axis, Rect(left, bottom, right - left, top - bottom); color = :transparent, strokecolor = CONTROL, strokewidth = 1.5)
    Colorbar(figure[1, 3], map; label = "density", width = 12, ticklabelcolor = MUTED)
    for (row, (name, title)) in enumerate(methods), (column, (flux, flux_name)) in enumerate((("hllc", "HLLC"), ("rusanov", "Rusanov")))
        options = (; title = "$title, $flux_name", xlabel = row == length(methods) ? "x" : "", ylabel = column == 1 ? "y" : "", yticklabelsvisible = column == 1)
        found = filter(s -> (s["method"], s["flux"]) == (name, flux), series)
        if isempty(found)
            run = only(r for r in runs if (r["method"], r["flux"], r["p"], r["elements_per_unit"], r["positivity_limiter"]) == (name, flux, p, n, true))
            axis = Axis(figure[row+1, column]; aspect = DataAspect(), xgridvisible = false, ygridvisible = false, options...)
            limits!(axis, left, right, bottom, top)
            reason = run["collapsed"] ? "the time step collapsed" : "negative density or pressure"
            text!(axis, (left + right) / 2, (bottom + top) / 2; text = @sprintf("ended at t = %.3f:\n%s", run["end_time"], reason), align = (:center, :center), color = MUTED)
        else
            picture!(figure[row+1, column], only(found); options...)
        end
    end
    Label(figure[0, 1:3], "Double Mach reflection at t = 0.2. Below the reference: the framed part with p = $p and $n elements per unit length, positivity limiter on";
          halign = :left, color = MUTED)
    return draw(figure, "double_mach_reflection.png", source)
end

sources = Dict([convergence_figure(), unstabilised_figure(), shock_capturing_figure(), euler_figure(), double_mach_figure()])
open(io -> TOML.print(io, sources; sorted = true), joinpath(FIGURES, "sources.toml"), "w")
