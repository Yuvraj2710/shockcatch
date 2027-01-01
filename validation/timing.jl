# Measures run times, shared by the scripts for both equations. Runs on one thread. The cases take
# turns and the fastest of many repetitions counts, because other load on the machine only adds time.

using ShockCatch: SSPRK3, limit!, rhs!, step!, step_limit

# The loop of advance_adaptively! without its setup, which computes the stable step once per run, and
# without the checks that end a failed run.
function timed_run(u, dg, duration)
    method, limit = SSPRK3(u), step_limit(dg)
    f!(du, v, t) = rhs!(du, v, dg, t)
    limiter!(v, t) = limit!(v, dg, t)
    t, steps = 0.0, 0
    start = time_ns()
    limiter!(u, 0.0)
    while t < duration
        dt = min(FRACTION * limit(u), duration - t)
        step!(u, method, f!, t, dt, limiter!)
        t = dt < duration - t ? t + dt : duration
        steps += 1
    end
    return (time_ns() - start) / 1e9, steps
end

middle(x) = sort(x)[(length(x)+1)÷2]

"Time `setup(case)`, which returns the initial state, the discretisation and the duration, for every case."
function time_cases(setup, cases, repetitions)
    seconds = [Float64[] for _ in cases]
    steps, unknowns = zeros(Int, length(cases)), zeros(Int, length(cases))
    for repetition in 0:repetitions, (i, case) in enumerate(cases)
        u, dg, duration = setup(case)
        elapsed, steps[i] = timed_run(u, dg, duration)
        all(state -> all(isfinite, state), u) || error("the timed run of $case failed")
        unknowns[i] = length(u) * length(first(u))
        # The first round includes compilation.
        repetition > 0 && push!(seconds[i], elapsed)
    end
    return [Dict{String,Any}("steps" => steps[i], "fastest_seconds" => minimum(seconds[i]), "median_seconds" => middle(seconds[i]),
                             "nanoseconds_per_step_and_dof" => 1e9 * minimum(seconds[i]) / (steps[i] * unknowns[i])) for i in eachindex(cases)]
end
