# Run time of the shock-capturing methods on the Euler equations. The positivity limiter is on, since
# not every run of the comparison gets to its end without it.

include("record.jl")
include("shock_measures.jl")
include("euler_cases.jl")
include("timing.jl")

const CHOSEN = TOML.parsefile(joinpath(ROOT, "results", "euler_tuning.toml"))["settings"]["chosen"]
const METHODS = ["none", "limiter", "viscosity", "blending"]
const FLUXES = Dict("hllc" => hllc, "rusanov" => local_lax_friedrichs)
const DEGREES = 1:5
const REPETITIONS = 15

cases = [[(case, n, name, "hllc", p, true) for (case, n) in ((density_wave(0.5), 32), (SOD, 100), (LAX, 100), (SHU_OSHER, 100)) for p in DEGREES for name in METHODS];
         # What the other flux and the positivity limiter change, on one case
         [(SOD, 100, name, "rusanov", p, true) for p in DEGREES for name in METHODS];
         [(SOD, 100, name, "hllc", p, false) for p in DEGREES for name in ("limiter", "blending")]]
timings = time_cases(cases, REPETITIONS) do (case, n, name, flux, p, limited)
    dg = DGSEM(GAS, p, n; case.domain, case.boundary, numerical_flux = FLUXES[flux], capturing = method_from(name, get(CHOSEN, name, nothing)),
               positivity = limited ? PositivityLimiter() : NoPositivity())
    return initial_state(case, dg), dg, case.end_time
end
series = [merge(Dict("case" => case.name, "elements" => n, "method" => name, "flux" => flux, "p" => p, "positivity_limiter" => limited), timing)
          for ((case, n, name, flux, p, limited), timing) in zip(cases, timings)]
write_result(@__FILE__, "euler_cost.toml",
             Dict("fraction_of_limit" => FRACTION, "volume_form" => "weak", "parameters" => CHOSEN, "repetitions" => REPETITIONS,
                  "seconds" => "whole run without setup and compilation",
                  "nanoseconds_per_step_and_dof" => "degrees of freedom are the nodes times the three variables"), series)
foreach(s -> println(rpad(s["case"], 13), rpad(s["method"], 10), rpad(s["flux"], 8), s["p"], " ", s["positivity_limiter"], "  ", s["steps"], "  ", round(s["nanoseconds_per_step_and_dof"]; digits = 1), " ns  median/fastest ", round(s["median_seconds"] / s["fastest_seconds"]; digits = 2)), series)
