# Generated parts of README.md that draw on more than one study. Included by tables.jl.

# The one-dimensional runs are quoted for HLLC, p = 4 and the finest mesh, the double Mach reflection for
# p = 3 and its finest mesh.
const FINEST_MACH = (3, 48)

function overview_parts(root)
    runs = euler_runs(root)
    shocked(m) = filter(r -> r.case != "density wave" && r.method == m && !r.limited, runs)
    failures(m) = "$(count(r -> r.failed, shocked(m))) of $(length(shocked(m)))"
    fine(case, m, n = 2SHOWN_ELEMENTS[case]) = only(r for r in runs if r.limited && (r.case, r.method, r.flux, r.p, r.n) == (case, m, "hllc", 4, n))

    burgers = read_series(root, "burgers_shock_capturing.toml")
    times(m) = [t for s in burgers if s["method"] == m for t in s["blow_up_time"]]
    blown(m) = "$(count(isfinite, times(m))) of $(length(times(m)))"

    # As in the page on Burgers' equation: 2 + sin x with p = 4 on 64 elements
    function burgers_error(m)
        s = only(s for s in burgers if (s["mean"], s["method"], s["p"]) == (2.0, m, 4))
        return s["l1_error"][findfirst(==(64), s["elements"])]
    end

    mach = filter(s -> s["positivity_limiter"], read_series(root, "double_mach.toml")[2:end])
    mach_runs(m) = filter(s -> s["method"] == m, mach)
    finished(m) = count(s -> s["finished"], mach_runs(m))
    mach_error(m, flux) = only(s["l1_error"] for s in mach_runs(m) if (s["flux"], s["p"], s["elements_per_unit"]) == (flux, FINEST_MACH...))
    mach_cell(m, flux) = (e = mach_error(m, flux); isnan(e) ? "failed" : two_digits(e))

    weak = read_series(root, "euler_weak_shocks.toml")
    weak_overshoot(m) = only(s["overshoot"] for s in weak if (s["pressure_ratio"], s["method"]) == (1.1, m))

    # Largest factor by which a method raises the error of a smooth solution, for p >= 2
    wave_error(r, m) = only(q.error for q in runs if q.case == r.case && q.method == m && (q.flux, q.p, q.n, q.limited) == (r.flux, r.p, r.n, r.limited))
    vortex = filter(s -> s["study"] == "convergence" && s["speed"] == 1 && s["flux"] == "hllc" && s["p"] >= 2, read_series(root, "vortex_convergence.toml"))
    vortex_error(m, p) = only(s["mean_error"] for s in vortex if (s["method"], s["p"]) == (m, p))
    smooth(m) = max(maximum(r.error / wave_error(r, "none") for r in runs if r.case == "density wave" && r.method == m && r.p >= 2),
                    maximum(maximum(vortex_error(m, p) ./ vortex_error("none", p)) for p in 2:5))
    smooth_cell(m) = (x = smooth(m); x < 9.95 ? @sprintf("%.1f", x) : @sprintf("%.0f", x))

    line_cost(m) = only(s["nanoseconds_per_step_and_dof"] for s in read_series(root, "euler_cost.toml")
                        if (s["case"], s["method"], s["flux"], s["p"], s["positivity_limiter"]) == ("Sod", m, "hllc", 4, true))
    plane_cost(m) = only(s["nanoseconds_per_step_and_dof"] for s in read_series(root, "euler2d_cost.toml")
                         if (s["case"], s["method"], s["flux"]) == ("double Mach reflection", m, "hllc"))
    relative(cost, m) = @sprintf("%.1f", cost(m) / cost("none"))

    row(name, cell) = [name; cell.(METHODS)]
    rows = [row("Burgers: runs that blow up", blown),
            row("1D Euler with shocks: runs that fail without the positivity limiter", failures),
            row("double Mach reflection: runs that finish", m -> "$(finished(m)) of $(length(mach_runs(m)))"),
            row("Burgers: L1 error", m -> scientific(burgers_error(m))),
            (row("$case: L1 error", m -> scientific(fine(case, m).error)) for case in SHOCKED_CASES)...,
            row("double Mach reflection, HLLC: L1 error", m -> mach_cell(m, "hllc")),
            row("double Mach reflection, Rusanov: L1 error", m -> mach_cell(m, "rusanov")),
            row("weak shock, pressure ratio 1.1: overshoot", m -> percent(weak_overshoot(m))),
            row("smooth solutions: largest factor on the error", smooth_cell),
            row("time per step in 1D, relative to none", m -> relative(line_cost, m)),
            row("time per step in 2D, relative to none", m -> relative(plane_cost, m))]

    # The findings in the README
    methods = METHODS[2:end]
    claim(all(finished(m) == length(mach_runs(m)) && !any(r -> r.failed, shocked(m)) && !any(isfinite, times(m)) for m in ("limiter", "blending")),
          "slope limiter and blending finish every run")
    claim(all(fine(case, "viscosity").error < fine(case, "blending").error < fine(case, "limiter").error for case in SHOCKED_CASES) &&
          mach_error("viscosity", "rusanov") < mach_error("blending", "rusanov") < mach_error("limiter", "rusanov"),
          "the viscosity has the smallest error, then the blending, then the slope limiter")
    claim(argmin(burgers_error, methods) == "blending" && argmin(burgers_error, METHODS) == "none", "for Burgers' equation the blending has the smallest error of the three methods")
    claim(mach_error("blending", "hllc") > mach_error("limiter", "hllc") > mach_error("viscosity", "hllc"), "with HLLC in two dimensions the blending has the largest error")
    claim(weak_overshoot("limiter") < 0.01 && all(weak_overshoot(m) > 0.9weak_overshoot("none") for m in ("viscosity", "blending")), "only the slope limiter sees a weak shock")
    claim(argmax(line_cost, methods) in ("viscosity", "blending") && argmin(line_cost, methods) == "limiter" && argmin(plane_cost, methods) == "limiter" &&
          argmax(plane_cost, methods) == "viscosity", "the slope limiter is the cheapest method and the viscosity the most expensive in two dimensions")
    claim(fine("Shu-Osher", "limiter").error > 3fine("Shu-Osher", "blending").error, "the slope limiter loses the waves of Shu-Osher")
    claim(argmin(m -> fine("Shu-Osher", m).error, METHODS) == "none" && argmax(m -> fine("Sod", m).error, METHODS) == "none", "the plain scheme is best for Shu-Osher and worst for Sod")
    claim(smooth("limiter") < 1.01 && smooth("viscosity") < 3 && smooth("blending") > 100, "the blending can spoil smooth solutions for p >= 2, the viscosity does so much less and the slope limiter never")

    # Orders on smooth solutions without vanishing wave speeds, in the largest error for one dimension
    # and the root of the mean square error for two
    last_order(errors, i) = log2(errors[i-1] / errors[i])
    burgers_smooth(p) = only(s["max_error"] for s in read_series(root, "burgers_convergence.toml") if (s["study"], s["mean"], s["p"]) == ("matched step", 2.0, p))
    wave = filter(s -> (s["amplitude"], s["method"], s["flux"], s["positivity_limiter"]) == (0.5, "none", "hllc", false), read_series(root, "euler_convergence.toml"))
    wave_smooth(p) = only(s["max_error"] for s in wave if s["p"] == p)
    plane_smooth(p) = only(s["mean_error"] for s in read_series(root, "vortex_convergence.toml")
                           if s["study"] == "convergence" && (s["method"], s["flux"], s["speed"], s["p"]) == ("none", "hllc", 3, p))
    # The density wave reaches rounding level on its finest mesh for p = 5.
    found(p) = [last_order(burgers_smooth(p), length(burgers_smooth(p))), last_order(wave_smooth(p), length(wave_smooth(p)) - 1), last_order(plane_smooth(p), length(plane_smooth(p)))]
    claim(all(abs(order - (p + 1)) < 0.1 for p in 1:5 for order in found(p)), "the order is p + 1 on smooth solutions")
    agreement(name) = maximum(s["difference"] for s in read_series(root, name) if s["study"] in ("derivative", "run"))
    return Dict(
        "overview" => markdown_table([""; names_of(METHODS)], rows),
        "overview orders" => markdown_table(["p"; "p + 1"; "Burgers, 2 + sin x"; "1D Euler, density wave"; "2D Euler, vortex"], [["$p"; "$(p + 1)"; two_digits.(found(p))] for p in 1:5]),
        "overview agreement" => at_most(max(agreement("trixi_comparison.toml"), agreement("trixi_comparison_2d.toml"))),
        "overview runs" => string(length(times("none")) * length(METHODS) + length(runs) + length(read_series(root, "double_mach.toml")) - 1),
    )
end
