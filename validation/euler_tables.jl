# Generated parts of docs/euler.md. Included by tables.jl.

const EULER_CASES = ["density wave", "Sod", "Lax", "Shu-Osher"]
const SHOCKED_CASES = EULER_CASES[2:end]
const FLUX_NAMES = Dict("hllc" => "HLLC", "rusanov" => "Rusanov")
# Degree and mesh at which single numbers are quoted. The mesh is the second finest of each case.
const SHOWN_DEGREE = 4
const SHOWN_ELEMENTS = Dict("density wave" => 32, "Sod" => 100, "Lax" => 100, "Shu-Osher" => 200)

scientific(x) = @sprintf("%.1e", x)
# Without the minus sign of a negative number that is rounded to zero
unsigned_zero(text) = text == "-0.00" ? "0.00" : text
names_of(methods) = [METHOD_NAMES[m] for m in methods]

function euler_runs(root)
    return [(; case = s["case"], method = s["method"], flux = s["flux"], p = s["p"], limited = s["positivity_limiter"], n,
               failed = s["inadmissible"][i] || s["blew_up"][i], blew_up = s["blew_up"][i], steps = s["steps"][i], corrections = s["corrections"][i],
               error = s["l1_error"][i], overshoot = s["overshoot"][i], variation = s["excess_variation"][i])
            for s in read_series(root, "euler_comparison.toml") for (i, n) in enumerate(s["elements"])]
end

function euler_matrix_parts(root)
    runs = euler_runs(root)
    pick(; conditions...) = filter(r -> all(getproperty(r, k) == v for (k, v) in conditions), runs)
    shown(case, method; p = SHOWN_DEGREE, flux = "hllc", n = SHOWN_ELEMENTS[case]) = only(pick(; case, method, p, flux, n, limited = true))
    cost = read_series(root, "euler_cost.toml")
    timing(case, method, p; flux = "hllc", limited = true) =
        only(s for s in cost if (s["case"], s["method"], s["p"], s["flux"], s["positivity_limiter"]) == (case, method, p, flux, limited))
    nanoseconds(arguments...; options...) = timing(arguments...; options...)["nanoseconds_per_step_and_dof"]

    failures(case, method, limited; conditions...) = count(r -> r.failed, pick(; case, method, limited, conditions...))
    total(case, method) = length(pick(; case, method, limited = false))
    worst(case, method) = maximum(r.overshoot for r in pick(; case, method, limited = true) if r.p > 1 && !r.failed)
    matrix = [[m == METHODS[1] ? case : "", METHOD_NAMES[m], "$(failures(case, m, false)) of $(total(case, m))", scientific(shown(case, m).error),
               tenth_percent(worst(case, m)), unsigned_zero(two_digits(shown(case, m).variation)), @sprintf("%.0f", nanoseconds(case, m, SHOWN_DEGREE))]
              for case in EULER_CASES for m in METHODS]

    shocked(method, limited) = filter(r -> r.case != "density wave" && r.method == method && r.limited == limited, runs)
    claim(!any(r -> r.blew_up, runs), "runs fail only through a negative density or pressure")
    claim(!any(r -> r.failed, pick(; case = "density wave")), "no run of the density wave fails")
    claim(!any(r -> r.failed, [shocked("limiter", false); shocked("blending", false)]), "slope limiter and blending never need the positivity limiter")
    claim(all(r.corrections == 0 for m in ("limiter", "blending") for r in shocked(m, true)), "the positivity limiter never acts on slope limiter and blending")
    unprotected = filter(r -> r.failed, shocked("viscosity", false))
    protected_failures = filter(r -> r.failed && r.limited, runs)
    claim([(r.case, r.method, r.flux, r.p, r.n) for r in protected_failures] == [("Lax", "none", "rusanov", 5, 200)], "one run fails with the positivity limiter")

    failure_rows = [[METHOD_NAMES[m]; ["$(failures(case, m, false; flux)) of $(length(pick(; case, method = m, limited = false, flux)))" for case in SHOCKED_CASES for flux in ("hllc", "rusanov")]] for m in METHODS]
    error_rows(case) = [["$p"; [(r = shown(case, m; p, n = 2SHOWN_ELEMENTS[case]); r.failed ? "failed" : scientific(r.error)) for m in METHODS]] for p in 1:5]
    variation_rows = [["$p"; [two_digits(shown("Sod", m; p).variation) for m in METHODS]] for p in 1:5]

    # Where both fluxes finish, for the three methods
    flux_ratio(case, m) = geometric_mean([shown(case, m; p, n, flux = "rusanov").error / shown(case, m; p, n).error
                                          for p in 2:5 for n in (SHOWN_ELEMENTS[case], 2SHOWN_ELEMENTS[case])])
    flux_rows = [[METHOD_NAMES[m]; [two_digits(flux_ratio(case, m)) for case in SHOCKED_CASES]] for m in METHODS[2:end]]

    both = [(a, only(pick(; r..., limited = true))) for m in ("limiter", "blending", "viscosity") for a in shocked(m, false) if !a.failed
            for r in ((; a.case, a.method, a.flux, a.p, a.n),)]
    change = maximum(abs(b.error / a.error - 1) for (a, b) in both)
    extra_steps(m, p) = timing("Sod", m, p)["steps"] / timing("Sod", m, p; limited = false)["steps"]
    extra_time(m, p) = nanoseconds("Sod", m, p) / nanoseconds("Sod", m, p; limited = false)

    coarse(m, p, n) = shown("density wave", m; p, n).error / shown("density wave", "none"; p, n).error
    finished(case, m) = pick(; case, method = m, limited = true)
    twin(r, m) = only(pick(; r.case, method = m, r.flux, r.p, r.n, r.limited))
    finest = [r for case in SHOCKED_CASES for m in ("viscosity", "blending") for r in finished(case, m) if r.p >= 3 && r.n == 2SHOWN_ELEMENTS[case]]
    claim(all(r.error < twin(r, "limiter").error for r in finest), "on the finest meshes viscosity and blending have smaller errors than the slope limiter for p >= 3")
    pairs = [(r.error, twin(r, "blending").error) for case in SHOCKED_CASES for r in finished(case, "viscosity") if r.p >= 2]
    plain_wins = [(twin(r, "none").error < r.error) for m in METHODS[2:end] for r in finished("Shu-Osher", m)]
    claim(all(shown("Shu-Osher", "none"; p, n = 400).error < minimum(shown("Shu-Osher", m; p, n = 400).error for m in METHODS[2:end]) for p in 2:4),
          "for Shu-Osher on 400 elements the plain scheme has the smallest error for p = 2 to 4")
    sod(m, flux, p, n) = only(pick(; case = "Sod", method = m, flux, p, n, limited = true)).error
    claim(all(sod(m, flux, p, 200) < 0.35sod(m, flux, p, 50) for m in METHODS[2:end] for flux in ("hllc", "rusanov") for p in 1:5), "for Sod the error of the three methods falls with the mesh")
    claim(all(r.failed for r in pick(; case = "Sod", method = "none", limited = false) if r.p >= 2), "without the positivity limiter the plain scheme never finishes Sod for p >= 2")
    wave_ratios = Dict((p, n) => coarse("blending", p, n) for p in 2:5 for n in (8, 16, 32, 64))
    claim(argmax(wave_ratios)[1] == 2 && all(v < 2 for ((p, n), v) in wave_ratios if p > 2 || n == 64), "the blending spoils the density wave for p = 2 on up to 32 elements")
    burgers = read_series(root, "burgers_cost.toml")
    burgers_cost(m, p) = only(s["nanoseconds_per_step_and_dof"] for s in burgers if (s["method"], s["p"]) == (m, p))
    claim(all(nanoseconds("Sod", m, p) / nanoseconds("Sod", "none", p) < burgers_cost(m, p) / burgers_cost("none", p) for m in ("viscosity", "blending") for p in 1:5),
          "relative to the plain scheme viscosity and blending cost less than for Burgers' equation")

    relative(m, p) = nanoseconds("Sod", m, p) / nanoseconds("Sod", "none", p)
    cost_rows = [["$p"; @sprintf("%.0f", nanoseconds("Sod", "none", p)); [@sprintf("%.0f (%.1f)", nanoseconds("Sod", m, p), relative(m, p)) for m in METHODS[2:end]]] for p in 1:5]
    step_rows = [["$p"; ["$(timing("Sod", m, p)["steps"])" for m in METHODS]] for p in 1:5]
    saving = [1 - nanoseconds("Sod", m, p; flux = "rusanov") / nanoseconds("Sod", m, p) for m in METHODS for p in 1:5]
    noise = maximum(s["median_seconds"] / s["fastest_seconds"] for s in cost) - 1
    return Dict(
        "euler matrix" => markdown_table(["case", "method", "negative density or pressure", "L1 error", "overshoot", "excess variation", "ns per step and unknown"], matrix),
        "euler failures" => markdown_table(["method"; ["$case, $(FLUX_NAMES[flux])" for case in SHOCKED_CASES for flux in ("hllc", "rusanov")]], failure_rows),
        "euler plain failures" => "$(count(r -> r.failed, shocked("none", false))) of the $(length(shocked("none", false)))",
        "euler viscosity failures" => "$(length(unprotected)) of the $(length(shocked("viscosity", false)))",
        "euler viscosity failure steps" => "$(maximum(r.steps for r in unprotected) + 1)",
        "euler viscosity corrections" => "$(maximum(r.corrections for r in shocked("viscosity", true)))",
        "euler plain overshoot" => percent(maximum(r.overshoot for r in shocked("none", true) if !r.failed)),
        "Sod errors" => markdown_table(["p"; names_of(METHODS)], error_rows("Sod")),
        "Lax errors" => markdown_table(["p"; names_of(METHODS)], error_rows("Lax")),
        "Shu-Osher errors" => markdown_table(["p"; names_of(METHODS)], error_rows("Shu-Osher")),
        "Sod variation" => markdown_table(["p"; names_of(METHODS)], variation_rows),
        "viscosity better than blending" => "$(count(a < b for (a, b) in pairs)) of $(length(pairs))",
        "plain better for Shu-Osher" => "$(count(plain_wins)) of $(length(plain_wins))",
        "flux ratio" => markdown_table(["method"; SHOCKED_CASES], flux_rows),
        "positivity error change" => at_most(100change) * "%",
        "positivity extra steps" => spread([extra_steps(m, p) for m in ("limiter", "blending") for p in 2:5], two_digits),
        "positivity extra time" => spread([extra_time(m, p) - 1 for m in ("limiter", "blending") for p in 1:5], percent),
        "euler cost" => markdown_table(["p"; names_of(METHODS)], cost_rows),
        "euler steps" => markdown_table(["p"; names_of(METHODS)], step_rows),
        "rusanov saving" => spread(saving, percent),
        "euler timing noise" => "$(ceil(Int, 100noise))%",
        "euler timing processor" => TOML.parsefile(joinpath(root, "results", "euler_cost.toml"))["environment"]["processor"],
        "blending on coarse wave" => @sprintf("%.0f", maximum(coarse("blending", p, n) for p in 2:5 for n in (8, 16, 32, 64))),
    )
end

function euler_convergence_parts(root)
    series = read_series(root, "euler_convergence.toml")
    find(amplitude, method, flux, p, limited) = only(s for s in series if (s["amplitude"], s["method"], s["flux"], s["p"], s["positivity_limiter"]) == (amplitude, method, flux, p, limited))
    elements = series[1]["elements"]
    # The finest mesh is at rounding level for p = 5, so the order is taken between the two before it.
    pair = length(elements) - 2
    claim(all(s["max_error"][pair+1] > 1e-12 for s in series), "the order is measured above the rounding level")
    order(arguments...) = two_digits(find(arguments...)["order"][pair])
    order_rows = [["$p"; "$(p + 1)"; [order(0.5, m, flux, p, false) for flux in ("hllc", "rusanov") for m in METHODS]] for p in 1:5]
    claim(all(s["order"][pair] > s["p"] + 0.9 for s in series if s["amplitude"] == 0.5), "every method keeps the order p + 1")
    vacuum(p, limited) = find(0.99, "none", "hllc", p, limited)
    outcome(s, i) = s["failed"][i] ? "failed" : scientific(s["max_error"][i])
    with_limiter(s, i) = s["corrections"][i] > 0 ? "$(outcome(s, i)) ($(s["corrections"][i]))" : outcome(s, i)
    vacuum_rows = [["$p, $name"; [cell(vacuum(p, limited), i) for i in 1:4]] for p in 1:3 for (name, limited, cell) in (("without", false, outcome), ("with", true, with_limiter))]
    claim(!any(any(vacuum(p, true)["failed"]) for p in 1:5), "the wave near a vacuum always finishes with the positivity limiter")
    claim(all(!any(vacuum(p, false)["failed"]) && all(iszero, vacuum(p, true)["corrections"]) for p in 3:5), "near a vacuum the positivity limiter is not needed for p = 3 to 5")
    return Dict(
        "euler order" => markdown_table(["p"; "p + 1"; ["$(METHOD_NAMES[m]), $(FLUX_NAMES[flux])" for flux in ("hllc", "rusanov") for m in METHODS]], order_rows),
        "euler order meshes" => "$(elements[pair]) and $(elements[pair+1])",
        "near vacuum" => markdown_table(["p, positivity limiter"; ["$n elements" for n in elements[1:4]]], vacuum_rows),
    )
end

function euler_check_parts(root)
    trixi = TOML.parsefile(joinpath(root, "results", "trixi_comparison.toml"))
    of(study) = filter(s -> s["study"] == study, trixi["series"])
    worst(study) = at_most(maximum(s["difference"] for s in of(study)))
    reference = read_series(root, "shu_osher_reference.toml")
    distance(x) = @sprintf("%.3f", x)
    other_code = only(of("reference"))
    reference_rows = [[["$(METHOD_NAMES[s["method"]]), p = $(s["p"]), $(s["elements"]) elements", distance(s["l1_distance_to_reference"])] for s in reference[2:end]];
                      [["Trixi.jl, subcell blending with the split form, p = $(other_code["p"]), $(other_code["elements"]) elements", distance(other_code["l1_distance_to_reference"])]]]
    runs = of("run")
    smallest = minimum(r.error for r in euler_runs(root) if r.case == "Shu-Osher" && r.limited && !r.failed)
    half_mesh = only(s["l1_distance_to_reference"] for s in reference if (s["method"], s["elements"]) == ("blending", 3200))

    weak = read_series(root, "euler_weak_shocks.toml")
    ratios = sort(unique(s["pressure_ratio"] for s in weak))
    at(ratio, m) = only(s for s in weak if (s["pressure_ratio"], s["method"]) == (ratio, m))
    weak_rows = [[@sprintf("%g", r); percent(at(r, "none")["density_jump"]); [percent(at(r, m)["overshoot"]) for m in METHODS]] for r in ratios]
    claim(all(at(r, m)["l1_error"] == at(r, "none")["l1_error"] for r in (1.01, 1.03) for m in ("viscosity", "blending")), "both sensors miss the two weakest shocks completely")

    jumps = read_series(root, "euler_standing_jump.toml")
    jump(method, flux, p, n) = only(s for s in jumps if (s["method"], s["flux"], s["p"], s["elements"]) == (method, flux, p, n))
    finest = [jump("none", flux, p, 200) for flux in ("hllc", "rusanov") for p in 2:5]
    claim(all(s["flux_difference"] < 0.01 && s["right"]["entropy"] < 0.9s["left"]["entropy"] && s["left"]["mach"] < 1 < s["right"]["mach"] for s in finest),
          "for Sod the plain scheme ends with a standing expansion shock for p >= 2 and both fluxes")
    claim(all(s["l1_error"] > 0.7jump("none", s["flux"], s["p"], 100)["l1_error"] for s in finest), "the error of the plain scheme for Sod does not fall with the mesh")
    jump_rows = [["$p"; [distance(jump("none", "hllc", p, n)["l1_error"]) for n in (50, 100, 200)];
                  [(s = jump("none", "hllc", p, 200); @sprintf("%.2f to %.2f", s["left"][key], s["right"][key])) for key in ("density", "mach", "entropy")]] for p in 1:5]

    failure = read_series(root, "euler_positivity_failure.toml")
    claim([s["inadmissible_means"] > 0 for s in failure] == [false, true] && failure[1]["step_over_allowed"] < 1.001, "the failed run violates the condition in the second stage only")

    constants = read_series(root, "euler_limiter_constant.toml")
    scan = filter(s -> s["method"] == "limiter", read_series(root, "euler_tuning.toml"))
    best = argmin(s -> last(s["l1_error"]), constants)["tvb_constant"]
    claim(all(!s["admissible"] for s in scan if s["parameters"]["tvb_constant"] >= 50) && best >= 50, "the best constants for Shu-Osher fail the rule on the tuning problems")
    constant_rows = [[@sprintf("%g", s["tvb_constant"]); [distance(e) for e in s["l1_error"]]; "$(sum(s["corrections"]))"] for s in constants]
    return Dict(
        "trixi version" => trixi["settings"]["trixi_version"],
        "trixi derivative" => worst("derivative"), "trixi viscous" => worst("viscous terms"), "trixi runs" => worst("run"),
        "trixi run count" => string(length(runs)), "trixi derivative count" => string(length(of("derivative"))),
        "trixi most steps" => string(maximum(s["steps"] for s in runs)),
        "reference distances" => markdown_table(["run", "L1 distance to the reference"], reference_rows),
        "reference elements" => string(reference[1]["elements"]),
        "reference uncertainty" => distance(half_mesh),
        "smallest Shu-Osher error" => distance(smallest),
        "standing jump" => markdown_table(["p"; ["L1 error, $n elements" for n in (50, 100, 200)]; "density"; "Mach number"; "pressure / density^γ"], jump_rows),
        "standing jump flux" => at_most(100maximum(s["flux_difference"] for s in finest if s["flux"] == "hllc")) * "%",
        "failed speeds" => @sprintf("%.0f to %.0f", failure[1]["largest_speed"], failure[2]["largest_speed"]),
        "weak shocks" => markdown_table(["pressure ratio"; "jump of the density"; names_of(METHODS)], weak_rows),
        "limiter constant" => markdown_table(["M"; ["L1 error, $n elements" for n in constants[1]["elements"]]; "corrections for positivity"], constant_rows),
    )
end

function euler_tuning_parts(root)
    settings, series = read_settings(root, "euler_tuning.toml"), read_series(root, "euler_tuning.toml")
    chosen = settings["chosen"]
    of(m) = filter(s -> s["method"] == m, series)
    at(m, key, value) = only(s for s in of(m) if s["parameters"] == merge(chosen[m], Dict(key => value)))
    number(m, key) = @sprintf("%g", chosen[m][key])
    claim(minimum(s["failed_without_positivity_limiter"] for s in of("viscosity")) > 0, "every setting of the viscosity fails somewhere without the positivity limiter")
    gas = 0.4
    function state(u)
        density, velocity = u[1], u[2] / u[1]
        return @sprintf("(%g, %g, %g)", density, round(velocity; digits = 6) + 0.0, round(gas * (u[3] - u[2]^2 / 2u[1]); digits = 6))
    end
    rows = [[s["name"], state(s["left"]), state(s["right"]), @sprintf("%g", s["width"]), @sprintf("%g", s["end_time"])] for s in settings["riemann_problems"]]
    near = [at("limiter", "tvb_constant", M)["score"] / at("limiter", "tvb_constant", 2.0)["score"] - 1 for M in (5.0, 10.0, 20.0)]
    return Dict(
        "euler tuning problems" => markdown_table(["problem", "left", "right", "width", "end time"], rows),
        "euler chosen M" => number("limiter", "tvb_constant"),
        "euler chosen strength" => number("viscosity", "strength"), "euler chosen offset" => number("viscosity", "offset"),
        "euler chosen half width" => number("viscosity", "half_width"), "euler chosen share" => number("blending", "largest_share"),
        "euler tuning runs" => string(settings["runs_per_candidate"]),
        "euler tuning overshoot" => percent(settings["allowed_overshoot"]),
        "euler tuning candidates" => join(["$(length(of(m))) for the $(METHOD_NAMES[m])" for m in METHODS[2:end]], ", "),
        "euler tuning viscosity failures" => "$(only(s for s in of("viscosity") if s["parameters"] == chosen["viscosity"])["failed_without_positivity_limiter"])",
        "euler fewest viscosity failures" => "$(minimum(s["failed_without_positivity_limiter"] for s in of("viscosity")))",
        "euler tuning plain failures" => "$(only(of("none"))["failed_without_positivity_limiter"])",
        "limiter constants nearly tied" => at_most(100maximum(near)) * "%",
        "euler published share overshoot" => tenth_percent(at("blending", "largest_share", 0.5)["largest_overshoot"]),
    )
end

euler_parts(root) = merge(euler_matrix_parts(root), euler_convergence_parts(root), euler_check_parts(root), euler_tuning_parts(root))
