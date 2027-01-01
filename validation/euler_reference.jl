# Reference for the Shu-Osher problem, which has no exact solution: a very fine run of this same code.
# Other runs show how far it can be trusted. trixi_comparison.jl adds one of another code.

include("record.jl")
include("shock_measures.jl")
include("euler_cases.jl")

const CHOSEN = TOML.parsefile(joinpath(ROOT, "results", "euler_tuning.toml"))["settings"]["chosen"]
const POINTS = 8000
const RUNS = [("blending", 3, 6400), ("blending", 3, 3200), ("blending", 3, 1600), ("viscosity", 3, 3200), ("limiter", 2, 3200)]

"Density at the midpoints of `POINTS` equal intervals."
function fine_density((name, p, n))
    dg = DGSEM(GAS, p, n; SHU_OSHER.domain, SHU_OSHER.boundary, numerical_flux = hllc,
               capturing = method_from(name, CHOSEN[name]), positivity = PositivityLimiter())
    u = initial_state(SHU_OSHER, dg)
    run = advance_adaptively!(u, dg, SHU_OSHER.end_time; fraction = FRACTION)
    run.blew_up || run.inadmissible ? error("the run with $name on $n elements failed") : nothing
    return density_at(density.(u), dg, midpoints(SHU_OSHER.domain, POINTS)), run.steps
end

results = map_threads(fine_density, RUNS)
reference_values = first(results[1])
spacing = (SHU_OSHER.domain[2] - SHU_OSHER.domain[1]) / POINTS
series = [Dict("method" => name, "p" => p, "elements" => n, "steps" => steps,
               "l1_distance_to_reference" => spacing * sum(abs, values - reference_values))
          for ((name, p, n), (values, steps)) in zip(RUNS, results)]
write_result(@__FILE__, "shu_osher_reference.toml",
             Dict("case" => SHU_OSHER.name, "domain" => collect(SHU_OSHER.domain), "end_time" => SHU_OSHER.end_time, "flux" => "hllc",
                  "positivity_limiter" => true, "fraction_of_limit" => FRACTION, "parameters" => CHOSEN,
                  "reference" => "the first run of the series, a run of this code and not an exact solution",
                  "density" => round.(reference_values; sigdigits = 6),
                  "density_points" => "midpoints of $POINTS equal intervals"), series)
foreach(s -> println(s["method"], " ", s["p"], " ", s["elements"], "  ", s["l1_distance_to_reference"]), series)
