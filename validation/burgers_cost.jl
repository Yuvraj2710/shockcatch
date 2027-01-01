# Run time of the shock-capturing methods on Burgers' equation.

include("record.jl")
include("shock_measures.jl")
include("timing.jl")
using ShockCatch: SineWave

const CHOSEN = TOML.parsefile(joinpath(ROOT, "results", "burgers_tuning.toml"))["settings"]["chosen"]
const METHODS = ["none", "limiter", "viscosity", "blending"]
const DEGREES = 1:7
const ELEMENTS = 64
const TIME = 2.0  # in units of the shock time
const REPETITIONS = 30

# This state does not blow up without shock capturing, so that there is a run to compare with.
wave = SineWave(2, 1)
cases = [(name, p) for p in DEGREES for name in METHODS]
timings = time_cases(cases, REPETITIONS) do (name, p)
    dg = DGSEM(Burgers(), p, ELEMENTS; capturing = method_from(name, get(CHOSEN, name, Dict{String,Any}())))
    return wave.(coordinates(dg)), dg, TIME * shock_time(wave)
end
series = [merge(Dict("method" => name, "p" => p), timing) for ((name, p), timing) in zip(cases, timings)]
write_result(@__FILE__, "burgers_cost.toml",
             Dict("mean" => 2.0, "amplitude" => 1.0, "elements" => ELEMENTS, "end_time_in_shock_times" => TIME,
                  "fraction_of_limit" => FRACTION, "volume_form" => "weak", "parameters" => CHOSEN, "repetitions" => REPETITIONS,
                  "seconds" => "whole run without setup and compilation"), series)
foreach(s -> println(rpad(s["method"], 10), s["p"], "  ", s["steps"], "  ", round(s["nanoseconds_per_step_and_dof"]; digits = 1), " ns  median/fastest ", round(s["median_seconds"] / s["fastest_seconds"]; digits = 2)), series)
