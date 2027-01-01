# Run time of the shock-capturing methods on Burgers' equation. Runs on one thread. The methods take
# turns and the fastest of many repetitions counts, because other load on the machine only adds time.

include("record.jl")
include("shock_measures.jl")
using ShockCatch: SSPRK3, SineWave, limit!, rhs!, step!, step_limit

const CHOSEN = TOML.parsefile(joinpath(ROOT, "results", "burgers_tuning.toml"))["settings"]["chosen"]
const METHODS = ["none", "limiter", "viscosity", "blending"]
const DEGREES = 1:7
const ELEMENTS = 64
const TIME = 2.0  # in units of the shock time
const REPETITIONS = 30

# The loop of advance_adaptively! without its setup, which computes the stable step once per run.
function timed_run(u, dg, duration)
    method, limit = SSPRK3(u), step_limit(dg)
    f!(du, v) = rhs!(du, v, dg)
    limiter!(v) = limit!(v, dg)
    t, steps = 0.0, 0
    start = time_ns()
    limiter!(u)
    while t < duration
        dt = min(FRACTION * limit(u), duration - t)
        step!(u, method, f!, dt, limiter!)
        t = dt < duration - t ? t + dt : duration
        steps += 1
    end
    return (time_ns() - start) / 1e9, steps
end

# This state does not blow up without shock capturing, so that there is a run to compare with.
wave = SineWave(2, 1)
cases = [(name, p) for p in DEGREES for name in METHODS]
seconds = Dict(case => Float64[] for case in cases)
steps = Dict{Tuple{String,Int},Int}()
for repetition in 0:REPETITIONS, (name, p) in cases
    dg = DGSEM(Burgers(), p, ELEMENTS; capturing = method_from(name, get(CHOSEN, name, Dict{String,Any}())))
    elapsed, steps[(name, p)] = timed_run(wave.(coordinates(dg)), dg, TIME * shock_time(wave))
    # The first round includes compilation.
    repetition > 0 && push!(seconds[(name, p)], elapsed)
end

middle(x) = sort(x)[(length(x)+1)÷2]
series = [Dict("method" => name, "p" => p, "steps" => steps[(name, p)], "fastest_seconds" => minimum(seconds[(name, p)]),
               "median_seconds" => middle(seconds[(name, p)]),
               "nanoseconds_per_step_and_dof" => 1e9 * minimum(seconds[(name, p)]) / (steps[(name, p)] * ELEMENTS * (p + 1)))
          for (name, p) in cases]
write_result(@__FILE__, "burgers_cost.toml",
             Dict("mean" => 2.0, "amplitude" => 1.0, "elements" => ELEMENTS, "end_time_in_shock_times" => TIME,
                  "fraction_of_limit" => FRACTION, "volume_form" => "weak", "parameters" => CHOSEN, "repetitions" => REPETITIONS,
                  "seconds" => "whole run without setup and compilation"), series)
foreach(s -> println(rpad(s["method"], 10), s["p"], "  ", s["steps"], "  ", round(s["nanoseconds_per_step_and_dof"]; digits = 1), " ns  median/fastest ", round(s["median_seconds"] / s["fastest_seconds"]; digits = 2)), series)
