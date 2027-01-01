# Runs with shock capturing and the measures taken from them, shared by the tuning and the comparison.

using ShockCatch: Burgers, DGSEM, ModalViscosity, NoCapturing, Samples, SlopeLimiter, SubcellBlending,
                  advance_adaptively!, coordinates, element_size, exact_solution, shock_time

const FRACTION = 0.5        # of the largest stable step
const GROWTH_LIMIT = 100.0  # a run counts as blown up once max|u| exceeds this many times its start

method_from(name, parameters) =
    name == "none" ? NoCapturing() :
    name == "limiter" ? SlopeLimiter(parameters["tvb_constant"]) :
    name == "viscosity" ? ModalViscosity(parameters["strength"], parameters["offset"], parameters["half_width"]) :
    name == "blending" ? SubcellBlending(parameters["largest_share"]) : error("unknown method $name")

"Exact solution at the sample points for each of the times, which are in units of the shock time."
function reference(state, p, n, times)
    samples = Samples(DGSEM(Burgers(), p, n))
    return samples, [[exact_solution(state, x, t * shock_time(state)) for x in samples.x] for t in times]
end

"""
Advance to each of the times and call `measure(i, u, dg)` there. Returns the time of blow-up in
units of the shock time, or Inf, and the number of steps.
"""
function visit(measure, state, method, p, n, times; fraction = FRACTION)
    dg = DGSEM(Burgers(), p, n; capturing = method)
    u = state.(coordinates(dg))
    reached, steps = 0.0, 0
    for (i, time) in enumerate(times)
        run = advance_adaptively!(u, dg, (time - reached) * shock_time(state); fraction, growth_limit = GROWTH_LIMIT)
        steps += run.steps
        run.blew_up && return (; blow_up_time = reached + run.time / shock_time(state), steps)
        reached = time
        measure(i, u, dg)
    end
    return (; blow_up_time = Inf, steps)
end
