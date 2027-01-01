# Chooses the parameters of the shock-capturing methods on three initial states that do not appear in
# the comparison. Every method gets one set of parameters for all degrees and meshes.

include("record.jl")
include("shock_measures.jl")
using ShockCatch: SinePair, l1_error, overshoot

const STATES = [SinePair(1.5, 1, 0.5, 1.0), SinePair(0.2, 1, 0.5, 2.5), SinePair(-0.6, 0.6, 0.8, 0.0)]
const DEGREES = 2:5
const ELEMENTS = [24, 48]
const TIMES = [0.5; 1.25:0.25:3]  # in units of the shock time, the first one before the shock
const LARGEST_OVERSHOOT = 0.05

candidates = [
    [("limiter", Dict("tvb_constant" => M)) for M in (0.0, 0.5, 1.0, 2.0, 3.0, 4.0, 5.0, 7.0, 10.0, 20.0, 50.0, 100.0)];
    vec([("viscosity", Dict("strength" => c, "offset" => o, "half_width" => k))
         for c in (0.25, 0.35, 0.5, 0.7, 1.0, 1.4, 2.0), o in (-3.0, -2.5, -2.0, -1.5, -1.0, -0.5, 0.0), k in (0.5, 1.0, 2.0)]);
    [("blending", Dict("largest_share" => a)) for a in 0.2:0.1:1.0]
]

cases = [(state, p, n) for state in STATES for p in DEGREES for n in ELEMENTS]
references = Dict(zip(cases, map_threads(c -> reference(c..., TIMES), cases)))

function tuning_run(method, case)
    samples, exact = references[case]
    errors, overshoots = Float64[], Float64[]
    outcome = visit(case[1], method, case[2], case[3], TIMES) do i, u, dg
        values = samples(u)
        push!(errors, l1_error(values, exact[i], samples))
        push!(overshoots, overshoot(values, extrema(exact[i])...))
    end
    return (; outcome.blow_up_time, outcome.steps, errors, overshoot = maximum(overshoots; init = 0.0))
end

geometric_mean(x) = exp(sum(log, x) / length(x))

function series((name, parameters))
    runs = [tuning_run(method_from(name, parameters), case) for case in cases]
    blown_up = count(r -> isfinite(r.blow_up_time), runs)
    worst = blown_up > 0 ? Inf : maximum(r.overshoot for r in runs)
    # The mean over the times of each part first, so that the one time before the shock weighs as
    # much as it would with a single time after it.
    smooth = blown_up > 0 ? Inf : geometric_mean([r.errors[1] for r in runs])
    shocked = blown_up > 0 ? Inf : geometric_mean([geometric_mean(r.errors[2:end]) for r in runs])
    return Dict("method" => name, "parameters" => parameters, "blown_up" => blown_up,
                "largest_overshoot" => worst, "error_before_shock" => smooth, "error_after_shock" => shocked,
                "score" => sqrt(smooth * shocked), "steps" => sum(r.steps for r in runs),
                "admissible" => blown_up == 0 && worst <= LARGEST_OVERSHOOT)
end

table = map_threads(series, [("none", Dict{String,Float64}()); candidates])
chosen = Dict{String,Any}()
for name in ("limiter", "viscosity", "blending")
    admissible = filter(s -> s["method"] == name && s["admissible"], table)
    isempty(admissible) && error("no admissible parameters for $name")
    chosen[name] = argmin(s -> s["score"], admissible)["parameters"]
end

settings = Dict(
    "states" => [Dict("mean" => s.mean, "first" => s.first, "second" => s.second, "phase" => s.phase) for s in STATES],
    "degrees" => collect(DEGREES), "elements" => ELEMENTS, "times_in_shock_times" => TIMES,
    "fraction_of_limit" => FRACTION, "growth_limit" => GROWTH_LIMIT, "allowed_overshoot" => LARGEST_OVERSHOOT,
    "volume_form" => "weak", "runs_per_candidate" => length(cases),
    "overshoot" => "largest excess over the range of the exact solution at the same time, as a fraction of that range, 50 points per element",
    "error" => "integral of |u - exact|, geometric mean over the runs",
    "rule" => "no blow-up, overshoot within the allowed value in every run, then the lowest geometric mean of the errors before and after the shock",
    "chosen" => chosen)
write_result(@__FILE__, "burgers_tuning.toml", settings, table)
foreach(println, chosen)
