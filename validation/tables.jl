# Fills the generated parts of the documentation from results/. A generated part stands between
# <!-- generated: name --> and <!-- end -->, as a table or as a number within a sentence.
#
# Uses the standard library only, because the tests run it to compare the text with the results.

using Printf
using TOML

const DOCUMENTS = ["README.md", "docs/burgers.md", "docs/shock_capturing.md", "docs/euler.md", "docs/euler2d.md", "docs/limitations.md"]

read_settings(root, name) = TOML.parsefile(joinpath(root, "results", name))["settings"]
read_series(root, name) = TOML.parsefile(joinpath(root, "results", name))["series"]

state_name(mean) = mean == 0 ? "sin x" : @sprintf("%g + sin x", mean)
orders(errors) = log2.(errors[1:end-1] ./ errors[2:end])
spread(values, format) = (lo = format(minimum(values)); hi = format(maximum(values)); lo == hi ? lo : "$lo to $hi")
percent(x) = @sprintf("%.0f%%", 100x)
# One digit, never rounded down, for numbers introduced with "at most".
at_most(x) = (unit = 10.0^floor(log10(x)); @sprintf("%g", ceil(x / unit) * unit))

function markdown_table(header, rows)
    line(cells) = "| " * join(cells, " | ") * " |"
    return join([line(header); line(fill("---", length(header))); line.(rows)], "\n")
end

function convergence_parts(root)
    series = read_series(root, "burgers_convergence.toml")
    find(study, mean, p) = only(s for s in series if (s["study"], s["mean"], s["p"]) == (study, mean, p))
    degrees = 1:5
    elements = find("matched step", 2.0, 1)["elements"]
    errors = [[["$p"]; [@sprintf("%.2e", e) for e in find("matched step", 2.0, p)["max_error"]]] for p in degrees]
    last_order(study, mean, p, field = "max_error") = @sprintf("%.2f", last(orders(find(study, mean, p)[field])))
    away = "max_error_away_from_sonic_points"
    order_rows = [["$p"; "$(p + 1)"; last_order("matched step", 2.0, p);
                   [last_order("matched step", m, p, f) for m in (0.0, 0.3) for f in ("max_error", away)]] for p in degrees]
    order_header = ["p"; "p + 1"; state_name(2.0); [state_name(m) * part for m in (0.0, 0.3) for part in ("", ", away from sonic points")]]
    time_rows = [["$p"; last_order("matched step", 2.0, p); last_order("fixed CFL", 2.0, p)] for p in 2:5]
    halved = maximum(maximum(s["change_when_step_halved"]) for s in series if s["study"] == "matched step")
    return Dict(
        "convergence errors" => markdown_table(["p"; ["$n elements" for n in elements]], errors),
        "convergence orders" => markdown_table(order_header, order_rows),
        "time error orders" => markdown_table(["p", "step falling like h^((p+1)/3)", "fixed CFL number"], time_rows),
        "finest meshes" => "$(elements[end-1]) to $(elements[end])",
        "step halving" => at_most(100halved) * "%",
    )
end

function time_step_parts(root)
    series = read_series(root, "burgers_time_step.toml")
    finest = series[1]["elements"][end]
    rows = [["$(s["p"])", @sprintf("%.4f", s["linear_limit"]), @sprintf("%.2f", s["linear_limit"] * (2s["p"] + 1)),
             @sprintf("%.2f", s["burgers_limit"][end] / s["linear_limit"])] for s in series]
    return Dict("time step" => markdown_table(["p", "stable a Δt / h", "times 2p + 1", "Burgers, $finest elements, relative to the limit"], rows))
end

function unstabilised_parts(root)
    series = read_series(root, "burgers_unstabilised.toml")
    find(mean, form, p, c) = only(s for s in series if (s["mean"], s["volume_form"], s["p"], s["fraction_of_limit"]) == (mean, form, p, c))
    large, small = 0.5, 0.125
    function blow_up_cell(s)
        times = filter(isfinite, s["blow_up_time"])
        isempty(times) && return "no"
        return "$(length(times)) of $(length(s["elements"])), $(spread(times, t -> @sprintf("%.2f", t)))"
    end
    function overshoot_cell(s)
        finished = filter(!isnan, s["overshoot"])
        return isempty(finished) ? "none finished" : spread(finished, percent)
    end
    cases = [(m, f) for m in (2.0, 0.0, 0.3) for f in ("weak", "split")]
    header = ["p"; ["$(state_name(m)), $f" for (m, f) in cases]]
    table(cell) = markdown_table(header, [["$p"; [cell(find(m, f, p, large)) for (m, f) in cases]] for p in 1:7])

    pairs = [(find(m, f, p, large), find(m, f, p, small)) for (m, f) in cases for p in 1:7]
    all(isfinite.(a["blow_up_time"]) == isfinite.(b["blow_up_time"]) for (a, b) in pairs) ||
        error("the smaller step changes which runs blow up, and the text says that it does not")
    shift = maximum(abs(x - y) / y for (a, b) in pairs for (x, y) in zip(a["blow_up_time"], b["blow_up_time"]) if isfinite(x))
    drift = maximum(maximum(filter(!isnan, s["relative_drift"]); init = 0.0) for s in series)
    steps = maximum(n for s in series for (n, t) in zip(s["steps"], s["blow_up_time"]) if t == Inf)
    gain(form, c) = maximum(maximum(filter(!isnan, find(m, form, p, c)["energy_growth"]); init = 0.0) for m in (2.0, 0.0, 0.3) for p in 1:7) - 1
    gain("split", small) < 1e-13 || error("the split form gains energy with the smaller step, and the text says that it does not")

    both = [(x, y) for m in (2.0, 0.0, 0.3) for p in 1:7
            for (x, y) in zip(find(m, "weak", p, large)["overshoot"], find(m, "split", p, large)["overshoot"]) if !isnan(x) && !isnan(y)]
    # The case where symmetry hides the oscillations, and the same case without the symmetry.
    odd_mesh = findfirst(==(33), series[1]["elements"])
    centred = maximum(find(0.0, "weak", p, large)["overshoot"][odd_mesh] for p in (3, 5, 7))
    all(isfinite(find(0.3, "weak", p, large)["blow_up_time"][odd_mesh]) for p in (3, 5, 7)) ||
        error("the text says that these cases blow up for 0.3 + sin x")
    return Dict(
        "blow-up" => table(blow_up_cell),
        "overshoot" => table(overshoot_cell),
        "blow-up shift" => at_most(100shift) * "%",
        "meshes" => join(series[1]["elements"], ", ", " and "),
        "drift" => at_most(drift),
        "most steps" => string(steps),
        "energy gain, weak" => at_most(max(gain("weak", large), gain("weak", small))),
        "energy gain, split" => at_most(gain("split", large)),
        "split overshoots more" => "$(count(y > x for (x, y) in both)) of the $(length(both))",
        "centred overshoot" => at_most(100centred) * "%",
    )
end

const METHODS = ["none", "limiter", "viscosity", "blending"]
const METHOD_NAMES = Dict("none" => "none", "limiter" => "slope limiter", "viscosity" => "artificial viscosity", "blending" => "subcell blending")

two_digits(x) = @sprintf("%.2f", x)
tenth_percent(x) = @sprintf("%.1f%%", 100x)
geometric_mean(x) = exp(sum(log, x) / length(x))

# Stops the build if the data no longer supports a sentence in the text.
claim(holds, sentence) = holds || error("the results contradict the text: $sentence")

function shock_capturing_parts(root)
    series = read_series(root, "burgers_shock_capturing.toml")
    header = ["p"; [METHOD_NAMES[m] for m in METHODS]]
    find(mean, method, p) = only(s for s in series if (s["mean"], s["method"], s["p"]) == (mean, method, p))
    means, degrees, elements = (2.0, 0.0, 0.3), 1:7, series[1]["elements"]
    runs = [(; mean, method, p, n, blown = isfinite(s["blow_up_time"][i]), overshoot = s["overshoot"][i],
               error = s["l1_error"][i], width = s["shock_width"][i], drift = s["relative_drift"][i])
            for mean in means for method in METHODS for p in degrees for s in (find(mean, method, p),) for (i, n) in enumerate(elements)]
    of(method) = filter(r -> r.method == method, runs)
    blown(method) = filter(r -> r.blown, of(method))
    worst(selection) = any(r -> r.blown, selection) ? "blow-up" : percent(maximum(r.overshoot for r in selection))

    claim(isempty(blown("limiter")) && isempty(blown("blending")), "limiter and blending never blow up")
    claim([(r.mean, r.p, r.n) for r in blown("viscosity")] == [(0.0, 4, 33), (0.0, 6, 33)], "viscosity blows up for sin x on 33 elements with p = 4 and 6")
    earlier = [(s["mean"], s["p"], n) for s in read_series(root, "burgers_unstabilised.toml")
               if s["volume_form"] == "weak" && s["fraction_of_limit"] == 0.5 for (n, t) in zip(s["elements"], s["blow_up_time"]) if isfinite(t)]
    claim(Set(earlier) == Set((r.mean, r.p, r.n) for r in blown("none")), "the runs without shock capturing are those of the earlier page")

    plain = Dict((r.mean, r.p, r.n) => r.error for r in of("none") if !r.blown)
    worse(m) = count(r -> haskey(plain, (r.mean, r.p, r.n)) && !(r.error < plain[(r.mean, r.p, r.n)]), of(m))
    # An odd solution around the centre of the element with the shock, see failure_parts.
    unseen = filter(r -> r.mean == 0 && r.n == 33 && iseven(r.p), of("viscosity"))
    claim(length(unseen) == 3 && count(r -> r.blown, unseen) == 2, "the viscosity misses the shock in three runs, and two of them blow up")
    claim(all(worse(m) > length(plain) / 2 for m in ("limiter", "viscosity")) && worse("blending") < length(plain) / 2,
          "the plain scheme usually has a smaller error than the limiter and the viscosity, but not than the blending")

    blow_up_rows = [[METHOD_NAMES[m]; ["$(count(r -> r.blown && r.mean == mean, of(m))) of $(count(r -> r.mean == mean, of(m)))" for mean in means]] for m in METHODS]
    overshoot_rows = [["$p"; [worst(filter(r -> r.p == p, of(m))) for m in METHODS]] for p in degrees]
    mesh_rows = [["$n"; [worst(filter(r -> r.n == n && r.p > 1, of(m))) for m in METHODS]] for n in sort(elements)]
    fine(r) = r.mean == 2 && r.n >= 32
    width_rows = [["$p"; [spread([r.width for r in of(m) if fine(r) && r.p == p], two_digits) for m in METHODS]] for p in degrees]
    error_at(m, p, n) = only(r.error for r in of(m) if r.mean == 2 && r.p == p && r.n == n)
    error_rows = [["$p"; [@sprintf("%.3f", error_at(m, p, 64)) for m in METHODS]] for p in degrees]
    limited = [error_at("limiter", p, 64) for p in 2:7]
    claim(maximum(limited) / minimum(limited) < 1.03, "the error of the limiter does not depend on the degree")

    cost = read_series(root, "burgers_cost.toml")
    timing(m, p) = only(s for s in cost if (s["method"], s["p"]) == (m, p))
    per_step(m, p) = timing(m, p)["nanoseconds_per_step_and_dof"] / timing("none", p)["nanoseconds_per_step_and_dof"]
    step_ratio(m, p) = timing(m, p)["steps"] / timing("none", p)["steps"]
    cost_rows = [["$p"; @sprintf("%.0f", timing("none", p)["nanoseconds_per_step_and_dof"]);
                  [@sprintf("%.1f × %.2f = %.1f", per_step(m, p), step_ratio(m, p), per_step(m, p) * step_ratio(m, p)) for m in METHODS[2:end]]] for p in degrees]
    noise = maximum(s["median_seconds"] / s["fastest_seconds"] for s in cost) - 1

    p = 4
    summary_rows = [[METHOD_NAMES[m], "$(length(blown(m))) of $(length(of(m)))",
                     percent(maximum(r.overshoot for r in of(m) if !r.blown && r.p > 1 && r.n >= 32)),
                     spread([r.width for r in of(m) if fine(r) && r.p == p], two_digits),
                     two_digits(geometric_mean([error_at(m, p, n) / error_at("none", p, n) for n in elements])),
                     @sprintf("%.1f", per_step(m, p) * step_ratio(m, p))] for m in METHODS]
    return Dict(
        "capturing summary" => markdown_table(["method", "runs that blew up", "largest overshoot", "shock width in elements", "L1 error", "run time"], summary_rows),
        "capturing blow-ups" => markdown_table(["method"; [state_name(m) for m in means]], blow_up_rows),
        "capturing overshoot" => markdown_table(header, overshoot_rows),
        "capturing overshoot by mesh" => markdown_table(["elements"; header[2:end]], mesh_rows),
        "capturing width" => markdown_table(header, width_rows),
        "capturing error" => markdown_table(header, error_rows),
        "plain finished" => "$(length(plain)) of the $(length(of("none")))",
        "limiter worse than none" => "$(worse("limiter"))",
        "viscosity worse than none" => "$(worse("viscosity"))",
        "blending worse than none" => "$(worse("blending"))",
        "capturing cost" => markdown_table(["p"; "none, ns per step and unknown"; [METHOD_NAMES[m] for m in METHODS[2:end]]], cost_rows),
        "timing noise" => at_most(100noise) * "%",
        "timing processor" => TOML.parsefile(joinpath(root, "results", "burgers_cost.toml"))["environment"]["processor"],
        "viscosity overshoot" => percent(maximum(r.overshoot for r in of("viscosity") if r.p > 1 && !r.blown && !(r in unseen))),
        "figure blow-up" => two_digits(find(0.3, "none", 4)["blow_up_time"][findfirst(==(32), elements)]),
        "limiter on 33 elements" => percent(maximum(r.overshoot for r in of("limiter") if r.mean == 0 && r.n == 33 && r.p in (5, 7))),
        "capturing drift" => at_most(maximum(r.drift for r in runs if !r.blown)),
    )
end

function order_parts(root)
    series = read_series(root, "burgers_shock_capturing_order.toml")
    find(m, p) = only(s for s in series if (s["method"], s["p"]) == (m, p))
    header = ["p"; "p + 1"; [METHOD_NAMES[m] for m in METHODS]]
    last_orders(field, degrees) = markdown_table(header, [["$p"; "$(p + 1)"; [two_digits(last(find(m, p)[field])) for m in METHODS]] for p in degrees])
    on(n) = findfirst(==(n), series[1]["elements"])
    ratio(m, p, n) = find(m, p)["error_before"][on(n)] / find("none", p)["error_before"][on(n)]
    coarse = [["$(METHOD_NAMES[m]), p = $p"; [@sprintf("%.1f", ratio(m, p, n)) for n in (16, 32, 64, 128)]] for m in METHODS[2:end] for p in 1:2]
    claim(all(ratio(m, p, n) < 1.05 for m in METHODS for p in 3:5 for n in (16, 32, 64, 128)), "from p = 3 on no method adds more than 5% to the error before the shock")
    after = [find(m, 4)["error_after"] for m in METHODS]
    return Dict(
        "order before" => last_orders("order_before", 1:5),
        "order after" => last_orders("order_after", 1:4),
        "coarse error ratio" => markdown_table(["method"; ["$n elements" for n in (16, 32, 64, 128)]], coarse),
        "away error p5" => at_most(maximum(last(find(m, 5)["error_after"]) for m in METHODS)),
        "away error coarse" => spread([e[on(32)] for e in after], x -> @sprintf("%.0e", x)),
        "away error finer" => spread([e[on(64)] for e in after], x -> @sprintf("%.0e", x)),
    )
end

function failure_parts(root)
    symmetry = read_series(root, "burgers_shock_capturing_symmetry.toml")
    find(m, p, shift) = only(s for s in symmetry if (s["method"], s["p"], s["shift"]) == (m, p, shift))
    outcome(s) = isfinite(s["blow_up_time"]) ? "blow-up at $(two_digits(s["blow_up_time"]))" : tenth_percent(s["overshoot"])
    symmetry_rows = [["$p"; @sprintf("%.0f", find("viscosity", p, 0.0)["share_highest"]);
                      [outcome(find(m, p, shift)) for (m, shift) in (("none", 0.0), ("viscosity", 0.0), ("viscosity", 0.25), ("blending", 0.0))]] for p in 2:7]
    claim(all(find("viscosity", p, 0.0)["share_highest"] < -25 for p in (2, 4, 6)), "the highest mode vanishes for even p")
    claim(all(isinf(find("viscosity", p, 0.25)["blow_up_time"]) && find("viscosity", p, 0.25)["overshoot"] < 0.005 for p in 2:7), "a shifted mesh cures the viscosity")

    stress = read_series(root, "burgers_shock_capturing_stress.toml")
    pick(m, mean, amplitude) = only(s for s in stress if (s["method"], s["mean"], s["amplitude"]) == (m, mean, amplitude))
    cells(mean, amplitude) = [tenth_percent(only(pick(m, mean, amplitude)["overshoot"])) for m in METHODS]
    claim(all(isinf(only(s["blow_up_time"])) for s in stress), "no stress run blows up")
    claim(all(isapprox(pick("viscosity", 50.0, 1.0)[key], pick("none", 50.0, 1.0)[key]; rtol = 1e-3) for key in ("overshoot", "l1_error", "steps")),
          "for 50 + sin x the viscosity changes nothing")
    claim(pick("limiter", 0.02, 0.01)["overshoot"] == pick("none", 0.02, 0.01)["overshoot"], "the limiter never acts at amplitude 0.01")
    return Dict(
        "symmetric case" => markdown_table(["p", "log10 share of the highest mode", "none", "artificial viscosity", "artificial viscosity, shifted mesh", "subcell blending"], symmetry_rows),
        "large mean" => markdown_table(["state"; [METHOD_NAMES[m] for m in METHODS]], [[state_name(mean); cells(mean, 1.0)] for mean in (2.0, 5.0, 10.0, 20.0, 50.0)]),
        "amplitude" => markdown_table(["amplitude"; [METHOD_NAMES[m] for m in METHODS]], [[@sprintf("%g", a); cells(2a, a)] for a in (0.01, 0.1, 1.0, 10.0)]),
    )
end

function tuning_parts(root)
    settings, series = read_settings(root, "burgers_tuning.toml"), read_series(root, "burgers_tuning.toml")
    chosen = settings["chosen"]
    of(m) = filter(s -> s["method"] == m, series)
    at(m; changes...) = only(s for s in of(m) if s["parameters"] == merge(chosen[m], Dict(String(k) => v for (k, v) in changes)))
    claim(chosen["viscosity"]["half_width"] == minimum(s["parameters"]["half_width"] for s in of("viscosity")), "the half width is the smallest one scanned")
    claim(!at("blending"; largest_share = 0.5)["admissible"], "the published bound of 0.5 is not admissible")
    factor(x) = x == 1 ? "" : @sprintf("%g ", x)
    state(s) = @sprintf("%g + %ssin x + %ssin(2x%s)", s["mean"], factor(s["first"]), factor(s["second"]), s["phase"] == 0 ? "" : @sprintf(" + %g", s["phase"]))
    number(m, key) = @sprintf("%g", chosen[m][key])
    return Dict(
        "chosen M" => number("limiter", "tvb_constant"),
        "chosen strength" => number("viscosity", "strength"), "chosen offset" => number("viscosity", "offset"), "chosen half width" => number("viscosity", "half_width"),
        "chosen share" => number("blending", "largest_share"),
        "tuning states" => join([state(s) for s in settings["states"]], ", ", " and "),
        "tuning candidates" => join(["$(length(of(m))) for the $(METHOD_NAMES[m])" for m in METHODS[2:end]], ", "),
        "tuning runs" => string(settings["runs_per_candidate"]),
        "tuning overshoot" => percent(settings["allowed_overshoot"]),
        "tuning blow-ups" => string(only(of("none"))["blown_up"]),
        "wider half width" => at_most(100 * (at("viscosity"; half_width = 0.5)["score"] / at("viscosity")["score"] - 1)) * "%",
        "published share overshoot" => @sprintf("%.2f%%", 100at("blending"; largest_share = 0.5)["largest_overshoot"]),
    )
end

include("euler_tables.jl")
include("euler2d_tables.jl")
include("overview_tables.jl")

generated_parts(root) = merge(convergence_parts(root), time_step_parts(root), unstabilised_parts(root),
                              shock_capturing_parts(root), order_parts(root), failure_parts(root), tuning_parts(root), euler_parts(root), plane_parts(root), overview_parts(root))

function fill_in(text, parts)
    return replace(text, r"<!-- generated: (.*?) -->.*?<!-- end -->"s => function (match)
        name = Base.match(r"<!-- generated: (.*?) -->", match)[1]
        part = parts[name]
        gap = startswith(part, "|") ? "\n" : ""
        return "<!-- generated: $name -->$gap$part$gap<!-- end -->"
    end)
end

if abspath(PROGRAM_FILE) == @__FILE__
    root = dirname(@__DIR__)
    for document in joinpath.(root, DOCUMENTS)
        write(document, fill_in(read(document, String), generated_parts(root)))
        println("filled in ", relpath(document, root))
    end
end
