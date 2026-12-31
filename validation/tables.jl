# Fills the generated parts of the documentation from results/. A generated part stands between
# <!-- generated: name --> and <!-- end -->, as a table or as a number within a sentence.
#
# Uses the standard library only, because the tests run it to compare the text with the results.

using Printf
using TOML

const DOCUMENTS = ["README.md", "docs/burgers.md", "docs/limitations.md"]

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

generated_parts(root) = merge(convergence_parts(root), time_step_parts(root), unstabilised_parts(root))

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
