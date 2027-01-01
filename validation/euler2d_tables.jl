# Generated parts of docs/euler2d.md. Included by tables.jl.

const FLUX_ORDER = ("hllc", "rusanov")
# Degree and mesh at which single numbers for the double Mach reflection are quoted. The reference is
# four times finer than this mesh.
const MACH_SHOWN = (3, 24)

function vortex_parts(root)
    series = read_series(root, "vortex_convergence.toml")
    find(method, flux, speed, p) = only(s for s in series if s["study"] == "convergence" && (s["method"], s["flux"], s["speed"], s["p"]) == (method, flux, speed, p))
    last_order(s, key = "mean_error") = last(orders(s[key]))
    shown = [(flux, speed) for speed in (3, 1) for flux in FLUX_ORDER]
    order_rows = [["$p"; "$(p + 1)"; [two_digits(last_order(find("none", flux, speed, p))) for (flux, speed) in shown]] for p in 1:5]
    claim(all(last_order(find("none", "hllc", 3, p)) > p + 0.9 for p in 1:5), "without vanishing wave speeds the order is p + 1 with HLLC")
    claim(all(p + 0.1 < last_order(find("none", flux, 1, p)) < p + 0.9 for flux in FLUX_ORDER for p in 2:4), "with the usual speed the order lies between p and p + 1 for p = 2 to 4")
    claim(all(last_order(find("none", "rusanov", 3, p)) < p + 0.9 for p in (2, 4)), "with the Rusanov flux the order stays below p + 1 for p = 2 and 4 even without vanishing wave speeds")
    plain(p) = find("none", "hllc", 1, p)["mean_error"]
    ratio(m, p, i) = find(m, "hllc", 1, p)["mean_error"][i] / plain(p)[i]
    meshes = find("none", "hllc", 1, 3)["elements"]
    claim(all(abs(ratio("limiter", p, i) - 1) <= (p == 1 ? 1e-4 : 0) for p in 1:5 for i in eachindex(plain(p))), "the slope limiter leaves the vortex unchanged for p >= 2 and changes its error by less than 0.01% for p = 1")
    claim(all(abs(ratio(m, p, i) - 1) < 1e-3 for m in ("viscosity", "blending") for p in 4:5 for i in eachindex(plain(p))), "no method changes the vortex for p = 4 and 5")
    claim(maximum(ratio("blending", p, i) for p in 1:3 for i in 1:3) > 10 && maximum(ratio("viscosity", p, i) for p in 1:3 for i in 1:3) < 1.2, "the blending spoils the vortex on coarse meshes and the viscosity hardly does")
    ratio_cell(m, p, i) = i > length(plain(p)) ? "" : (x = ratio(m, p, i); x < 9.95 ? @sprintf("%.2f", x) : @sprintf("%.0f", x))
    ratio_rows = [["$p, $(METHOD_NAMES[m])"; [ratio_cell(m, p, i) for i in eachindex(meshes)]] for p in 1:5 for m in METHODS[2:end]]
    period = filter(s -> s["study"] == "one period", series)
    claim(all(s["finished"] for s in period), "every run over one period finishes")
    final(m) = only(s["mean_error"] for s in period if s["method"] == m)
    claim(final("blending") > 10final("none") && abs(final("limiter") / final("none") - 1) < 1e-6 && abs(final("viscosity") / final("none") - 1) < 1e-6, "only the blending changes the vortex over one period")
    period_rows = [[METHOD_NAMES[s["method"]], scientific(s["mean_error"]), scientific(s["max_error"]), at_most(s["relative_drift"])] for s in period]
    return Dict(
        "vortex order" => markdown_table(["p"; "p + 1"; ["speed $speed, $(FLUX_NAMES[flux])" for (flux, speed) in shown]], order_rows),
        "vortex ratios" => markdown_table(["p, method"; ["$n by $n" for n in meshes]], ratio_rows),
        "vortex period" => markdown_table(["method", "mean error", "largest error", "relative drift, at most"], period_rows),
        "vortex period ratio" => @sprintf("%.0f", final("blending") / final("none")),
        "vortex period steps" => string(maximum(s["steps"] for s in period)),
    )
end

function double_mach_parts(root)
    data = TOML.parsefile(joinpath(root, "results", "double_mach.toml"))
    reference, runs = data["series"][1], data["series"][2:end]
    pick(; limited = true, conditions...) = filter(s -> s["positivity_limiter"] == limited && all(s[String(k)] == v for (k, v) in conditions), runs)
    meshes = sort(unique((s["p"], s["elements_per_unit"]) for s in runs))
    one(method, flux, (p, n)) = only(pick(; method, flux, p, elements_per_unit = n))
    claim(!any(s["finished"] for s in pick(; limited = false)), "no run finishes without the positivity limiter")
    claim(all(s["finished"] for m in ("limiter", "blending") for s in pick(; method = m)), "slope limiter and blending always finish with the positivity limiter")
    early = pick(; limited = false)
    claim(all(s["steps"] == 0 for s in early), "without the positivity limiter every run ends in the first step")
    claim(all(s["steps"] <= 1 for s in pick(; method = "viscosity") if !s["finished"]), "the viscosity fails in the first or second step")
    claim(!any(one("none", flux, (3, 48))["finished"] for flux in FLUX_ORDER), "the plain scheme fails with both fluxes on the finest mesh")
    claim(all(s["l1_error"] < one(m, s["flux"], (s["p"], s["elements_per_unit"]))["l1_error"] for s in pick(; method = "viscosity") if s["finished"] for m in ("limiter", "blending")),
          "where the viscosity finishes, its error is the smallest of the three methods")
    by_degree(flux, n) = [one("limiter", flux, (p, n))["l1_error"] for p in 2:4]
    limiter_change = maximum(maximum(e) / minimum(e) - 1 for flux in FLUX_ORDER for n in (12, 24) for e in (by_degree(flux, n),))
    bent, straight = [s["front_at_wall"] for s in pick(; method = "blending", flux = "hllc")], [s["front_at_wall"] for s in pick(; method = "blending", flux = "rusanov")]
    others = [s["front_at_wall"] for m in ("limiter", "viscosity") for s in pick(; method = m) if s["finished"]]
    claim(minimum(bent) > max(maximum(straight), maximum(others)), "only the blending with HLLC pushes the front at the wall ahead")
    claim(one("blending", "hllc", (3, 48))["front_at_wall"] > one("blending", "hllc", (3, 12))["front_at_wall"], "the bend does not go away with refinement")

    why(s) = s["finished"] ? "finished" : @sprintf("%s at t = %.3f", s["collapsed"] ? "step collapsed" : "negative", s["end_time"])
    outcome_rows = [["p = $p, $n"; [why(one(m, flux, (p, n))) for m in ("none", "viscosity") for flux in FLUX_ORDER]] for (p, n) in meshes]
    cost = read_series(root, "euler2d_cost.toml")
    timing(case, m, flux, p) = only(s for s in cost if (s["case"], s["method"], s["flux"], s["p"]) == (case, m, flux, p))
    nanoseconds(m, flux) = @sprintf("%.0f", timing("double Mach reflection", m, flux, 3)["nanoseconds_per_step_and_dof"])
    number(x, format) = isnan(x) ? "" : format(x)
    matrix = [[m == METHODS[1] ? FLUX_NAMES[flux] : "", METHOD_NAMES[m], "$(count(s -> s["finished"], pick(; method = m, flux))) of $(length(meshes))",
               number(one(m, flux, MACH_SHOWN)["l1_error"], two_digits), number(one(m, flux, MACH_SHOWN)["overshoot"], tenth_percent),
               number(one(m, flux, MACH_SHOWN)["front_at_wall"], two_digits), nanoseconds(m, flux)] for flux in FLUX_ORDER for m in METHODS]

    error_rows = [["p = $p, $n"; [(s = one(m, flux, (p, n)); s["finished"] ? two_digits(s["l1_error"]) : "failed") for flux in FLUX_ORDER for m in METHODS]] for (p, n) in meshes]
    front_rows = [["p = $p, $n"; [(s = one(m, flux, (p, n)); s["finished"] ? two_digits(s["front_at_wall"]) : "failed") for flux in FLUX_ORDER for m in METHODS]] for (p, n) in meshes]
    header = ["mesh"; ["$(METHOD_NAMES[m]), $(FLUX_NAMES[flux])" for flux in FLUX_ORDER for m in METHODS]]
    corrected(m) = [s["corrections"] / (3 * s["steps"] * prod(data["settings"]["domain"]) * s["elements_per_unit"]^2) for s in pick(; method = m) if s["finished"]]

    vortex_cost = [["$p"; [@sprintf("%.0f", timing("vortex", m, "hllc", p)["nanoseconds_per_step_and_dof"]) for m in METHODS]] for p in 1:4]
    noise = maximum(s["median_seconds"] / s["fastest_seconds"] for s in cost) - 1
    return Dict(
        "double Mach matrix" => markdown_table(["flux", "method", "runs that finish", "L1 error", "overshoot", "front at the wall", "ns per step and unknown"], matrix),
        "double Mach outcomes" => markdown_table(["mesh"; ["$(METHOD_NAMES[m]), $(FLUX_NAMES[flux])" for m in ("none", "viscosity") for flux in FLUX_ORDER]], outcome_rows),
        "double Mach errors" => markdown_table(header, error_rows),
        "double Mach fronts" => markdown_table(header, front_rows),
        "double Mach shown mesh" => "p = $(MACH_SHOWN[1]) and $(MACH_SHOWN[2]) elements per unit length",
        "double Mach runs" => string(length(early)),
        "limiter change with degree" => at_most(100limiter_change) * "%",
        "bent fronts" => spread(bent, two_digits), "straight fronts" => spread(straight, two_digits), "other fronts" => spread(others, two_digits),
        "double Mach reference" => "p = $(reference["p"]) and $(reference["elements_per_unit"]) elements per unit length",
        "double Mach reference front" => two_digits(reference["front_at_wall"]),
        "corrected share, limiter" => spread(corrected("limiter"), tenth_percent),
        "corrected share, blending" => at_most(100maximum(corrected("blending"))) * "%",
        "vortex cost" => markdown_table(["p"; names_of(METHODS)], vortex_cost),
        "plane timing noise" => "$(ceil(Int, 100noise))%",
        "plane timing processor" => TOML.parsefile(joinpath(root, "results", "euler2d_cost.toml"))["environment"]["processor"],
    )
end

function shock_position_parts(root)
    series = read_series(root, "euler_shock_position.toml")
    positions = length(read_settings(root, "euler_shock_position.toml")["positions"])
    find(case, m, flux, p) = only(s for s in series if (s["case"], s["method"], s["flux"], s["p"]) == (case, m, flux, p))
    failed(arguments...) = find(arguments...)["failed_positions"]
    strong = "Mach 10 shock"
    claim(all(isempty(failed(case, m, flux, p)) for (case, m) in ((strong, "none"), (strong, "limiter"), (strong, "blending"), ("Sod", "viscosity"), ("Lax", "viscosity"))
              for flux in FLUX_ORDER for p in 1:5), "of the methods only the viscosity depends on the position, and only for the strongest shock")
    claim(all(find(strong, "viscosity", flux, p)["latest_failure"] == 0 for flux in FLUX_ORDER for p in 1:5), "the viscosity fails in the first step")
    claim(all(!(0.0 in failed(strong, "viscosity", flux, p)) for flux in FLUX_ORDER for p in 1:5), "the viscosity does not fail if the jump lies on a face")
    where_(list) = isempty(list) ? "none" : @sprintf("%d, from %.2f to %.2f", length(list), extrema(list)...)
    rows = [["$p"; [where_(failed(strong, "viscosity", flux, p)) for flux in FLUX_ORDER]] for p in 1:5]
    return Dict("shock position" => markdown_table(["p"; [FLUX_NAMES[flux] for flux in FLUX_ORDER]], rows), "shock positions" => string(positions))
end

function plane_check_parts(root)
    series = read_series(root, "trixi_comparison_2d.toml")
    of(study) = filter(s -> s["study"] == study, series)
    worst(study) = at_most(maximum(s["difference"] for s in of(study)))
    return Dict("plane trixi derivative" => worst("derivative"), "plane trixi viscous" => worst("viscous terms"), "plane trixi runs" => worst("run"),
                "plane trixi derivative count" => string(length(of("derivative"))), "plane trixi run count" => string(length(of("run"))),
                "plane trixi most steps" => string(maximum(s["steps"] for s in of("run"))))
end

plane_parts(root) = merge(vortex_parts(root), double_mach_parts(root), shock_position_parts(root), plane_check_parts(root))
