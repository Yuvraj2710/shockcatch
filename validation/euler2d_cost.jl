# Run time of the shock-capturing methods in two dimensions, with the positivity limiter. The double Mach
# reflection ends early, because the plain scheme with HLLC does not get to the usual end time.

include("record.jl")
include("shock_measures.jl")
include("double_mach.jl")
include("timing.jl")
using ShockCatch: Vortex
using ShockCatch: exact_solution as exact_state

const CHOSEN = TOML.parsefile(joinpath(ROOT, "results", "euler_tuning.toml"))["settings"]["chosen"]
const METHODS = ["none", "limiter", "viscosity", "blending"]
const FLUXES = Dict("hllc" => hllc, "rusanov" => local_lax_friedrichs)
const REPETITIONS = 5
const DURATIONS = Dict("vortex" => 0.5, "double Mach reflection" => 0.1)
method(name) = method_from(name, get(CHOSEN, name, nothing))

function setup((case, name, flux, p, n))
    case == "double Mach reflection" && return (reverse(double_mach(method(name), p, n; flux = FLUXES[flux]))..., DURATIONS[case])
    vortex = Vortex()
    dg = DGSEM2D(GAS2D, p, (n, n); corner = (-10, -10), size = vortex.length / n, numerical_flux = FLUXES[flux], capturing = method(name),
                 positivity = PositivityLimiter())
    return [exact_state(vortex, GAS2D, x, y, 0.0) for (x, y) in coordinates(dg)], dg, DURATIONS[case]
end

cases = [[("vortex", name, "hllc", p, 40) for p in 1:4 for name in METHODS];
         [("double Mach reflection", name, flux, 3, 12) for flux in ("hllc", "rusanov") for name in METHODS]]
timings = time_cases(setup, cases, REPETITIONS)
series = [merge(Dict("case" => case, "method" => name, "flux" => flux, "p" => p, "elements" => n), timing) for ((case, name, flux, p, n), timing) in zip(cases, timings)]
write_result(@__FILE__, "euler2d_cost.toml",
             Dict("fraction_of_limit" => FRACTION, "parameters" => CHOSEN, "positivity_limiter" => true, "repetitions" => REPETITIONS, "durations" => DURATIONS,
                  "elements" => "per direction for the vortex, on a length of one for the double Mach reflection", "seconds" => "whole run without setup and compilation",
                  "nanoseconds_per_step_and_dof" => "degrees of freedom are the nodes times the four variables"), series)
foreach(s -> println(rpad(s["case"], 23), rpad(s["method"], 10), rpad(s["flux"], 8), s["p"], "  ", s["steps"], "  ", round(s["nanoseconds_per_step_and_dof"]; digits = 1), " ns  median/fastest ", round(s["median_seconds"] / s["fastest_seconds"]; digits = 2)), series)
