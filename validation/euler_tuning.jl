# Chooses the parameters of the shock-capturing methods for the Euler equations, on problems that do
# not appear in the comparison. Every method gets one set of parameters for all degrees and meshes.
#
# The positivity limiter is on, because without it no setting of the viscosity survives the first steps
# of the strong shock. How many runs fail without it is recorded for every candidate.

include("record.jl")
include("shock_measures.jl")
include("euler_cases.jl")

# The widths differ because the constant of the slope limiter has the unit of a second derivative. A
# single width would tune it to one length, while the cases of the comparison have several.
const SHOCKED = [
    riemann_case("rarefaction and shock", (1.2, 0.3, 2.0), (0.4, -0.2, 0.3); end_time = 0.12),
    riemann_case("shock and rarefaction", (0.6, -0.4, 0.8), (1.5, 0.5, 2.5); end_time = 0.2, width = 2.0),
    riemann_case("two shocks", (0.7, 1.0, 1.0), (1.0, -0.8, 0.6); end_time = 0.2),
    riemann_case("strong shock", (2.0, 1.5, 6.0), (0.8, -0.3, 0.4); end_time = 0.4, width = 4.0)]
two_waves(x) = 1.5 + 0.4sin(x) + 0.3sin(3x + 1)
const SMOOTH = Case("two density waves", (0.0, 2pi), 2.0, x -> conservative(GAS, two_waves(x), 0.7, 1.5), (x, t) -> two_waves(x - 0.7t), Periodic())
const DEGREES = 2:5
const SHOCKED_ELEMENTS = [49, 96]  # the jump lies inside an element and on a face
const SMOOTH_ELEMENTS = [24, 48]
const LARGEST_OVERSHOOT = 0.05

candidates = [
    [("limiter", Dict("tvb_constant" => M)) for M in (0.0, 1.0, 2.0, 5.0, 10.0, 20.0, 50.0, 100.0, 200.0, 500.0, 1000.0)];
    vec([("viscosity", Dict("strength" => c, "offset" => o, "half_width" => k))
         for c in (0.1, 0.15, 0.25, 0.35, 0.5, 0.7, 1.0, 1.4), o in -5.0:0.5:0.0, k in (0.25, 0.5, 1.0, 2.0)]);
    [("blending", Dict("largest_share" => a)) for a in 0.2:0.1:1.0]
]

smooth_cases = [(SMOOTH, p, n) for p in DEGREES for n in SMOOTH_ELEMENTS]
shocked_cases = [(case, p, n) for case in SHOCKED for p in DEGREES for n in SHOCKED_ELEMENTS]
cases = [smooth_cases; shocked_cases]
references = Dict(zip(cases, map_threads(c -> exact_density(c...), cases)))
geometric_mean(x) = exp(sum(log, x) / length(x))
short(x) = round(x; sigdigits = 6)

function series((name, parameters))
    runs(selection, positivity) = [run_case(c[1], method_from(name, parameters), c[2], c[3], references[c]; positivity = positivity()) for c in selection]
    failures(runs) = count(r -> r.blew_up || r.inadmissible, runs)
    smooth, shocked = runs(smooth_cases, PositivityLimiter), runs(shocked_cases, PositivityLimiter)
    failed = failures([smooth; shocked])
    unless_failed(x) = failed > 0 ? Inf : x
    worst = unless_failed(maximum(r.overshoot for r in [smooth; shocked]))
    smooth_error, shocked_error = geometric_mean([r.error for r in smooth]), geometric_mean([r.error for r in shocked])
    return Dict("method" => name, "parameters" => parameters, "failed" => failed,
                "failed_without_positivity_limiter" => failures(runs(cases, NoPositivity)),
                "corrections" => sum(r.corrections for r in [smooth; shocked]), "largest_overshoot" => short(worst),
                "error_smooth" => short(unless_failed(smooth_error)), "error_shocked" => short(unless_failed(shocked_error)),
                "largest_excess_variation" => short(unless_failed(maximum(r.excess_variation for r in shocked))),
                "score" => unless_failed(sqrt(smooth_error * shocked_error)), "steps" => sum(r.steps for r in [smooth; shocked]),
                "admissible" => failed == 0 && worst <= LARGEST_OVERSHOOT)
end

table = map_threads(series, [("none", Dict{String,Float64}()); candidates])
chosen = Dict{String,Any}()
for name in ("limiter", "viscosity", "blending")
    admissible = filter(s -> s["method"] == name && s["admissible"], table)
    isempty(admissible) && error("no admissible parameters for $name")
    chosen[name] = argmin(s -> s["score"], admissible)["parameters"]
end

settings = Dict(
    "riemann_problems" => [Dict("name" => c.name, "left" => collect(c.initial.left), "right" => collect(c.initial.right),
                                "width" => c.domain[2], "end_time" => c.end_time) for c in SHOCKED],
    "smooth_state" => "density 1.5 + 0.4 sin(x) + 0.3 sin(3x + 1), velocity 0.7, pressure 1.5 on [0, 2 pi], end time 2",
    "states" => "left and right are density, momentum and energy",
    "degrees" => collect(DEGREES), "elements" => SHOCKED_ELEMENTS, "elements_smooth" => SMOOTH_ELEMENTS,
    "flux" => "hllc", "positivity_limiter" => true, "volume_form" => "weak",
    "fraction_of_limit" => FRACTION, "growth_limit" => GROWTH_LIMIT, "allowed_overshoot" => LARGEST_OVERSHOOT,
    "runs_per_candidate" => length(cases),
    "overshoot" => "largest excess of the density over the range of the exact solution, as a fraction of that range, 50 points per element",
    "error" => "integral of |density - exact|, geometric mean over the runs",
    "excess_variation" => "total variation of the density minus that of the exact solution, over the range of the exact solution",
    "rule" => "every run finishes, overshoot within the allowed value in every run, then the lowest geometric mean of the errors of the smooth and the shocked runs",
    "chosen" => chosen)
write_result(@__FILE__, "euler_tuning.toml", settings, table)
foreach(println, chosen)
