"""
    SSPRK3(u)

Storage for the three-stage, third-order strong-stability-preserving Runge-Kutta method.
"""
struct SSPRK3{A}
    stage::A
    rate::A
end

SSPRK3(u) = SSPRK3(similar(u), similar(u))

"""
    step!(u, method, f!, t, dt, limit! = (u, t) -> u, accept = Returns(true))

Advance `u` by one step of size `dt` from time `t` for u' = f(u, t), where `f!(du, u, t)` fills `du`.
`limit!(u, t)` is applied to the result of every stage, with the time that the stage stands for. If
`accept` rejects such a result, the step is abandoned and the return value is false.
"""
function step!(u, method::SSPRK3, f!, t, dt, limit! = (u, t) -> u, accept = Returns(true))
    (; stage, rate) = method
    f!(rate, u, t)
    @. stage = u + dt * rate
    limit!(stage, t + dt)
    accept(stage) || return false
    f!(rate, stage, t + dt)
    @. stage = u + (stage + dt * rate - u) / 4
    limit!(stage, t + dt / 2)
    accept(stage) || return false
    f!(rate, stage, t + dt / 2)
    # Written as an increment because the usual weights 1/3 and 2/3 do not add up to one in floating
    # point, which would shift the mean of u in the same direction at every step.
    @. u = u + 2 * (stage + dt * rate - u) / 3
    limit!(u, t + dt)
    return accept(u)
end

"""
    advance!(u, dg, duration; steps)

Advance the solution by `duration` in a given number of equal steps.
"""
function advance!(u, dg, duration; steps)
    method, dt = SSPRK3(u), duration / steps
    f!(du, v, t) = rhs!(du, v, dg, t)
    limiter!(v, t) = limit!(v, dg, t)
    limiter!(u, 0.0)
    for k in 1:steps
        step!(u, method, f!, (k - 1) * dt, dt, limiter!)
    end
    return u
end

"""
    advance_adaptively!(u, dg, duration; fraction, growth_limit, smallest_step, observe)

Advance the solution with the step recomputed from the current solution, as `fraction` of the linear
stability limit. The run stops early once max|u| exceeds `growth_limit` times its initial
value or stops being finite, or once a node of any stage has no admissible state, such as a negative
pressure. It also stops once the step falls below `smallest_step` times the first one, because a run
whose step collapses would never end. `observe(u, t)` is called after every step.

Returns the time reached, the number of steps, whether the run blew up, whether it ended with a state
that is not admissible and whether its step collapsed.
"""
function advance_adaptively!(u, dg, duration; fraction, growth_limit = 100, smallest_step = 0, observe = Returns(nothing))
    method = SSPRK3(u)
    f!(du, v, t) = rhs!(du, v, dg, t)
    limiter!(v, t) = limit!(v, dg, t)
    limit = step_limit(dg)
    accept(v) = all(state -> is_admissible(dg.equation, state), v)
    bound = growth_limit * magnitude(u)
    limiter!(u, 0.0)
    # The slope limiter itself can leave a state without a positive pressure.
    accept(u) || return (; time = 0.0, steps = 0, blew_up = false, inadmissible = true, collapsed = false)
    t, steps = 0.0, 0
    first_step = fraction * limit(u)
    while t < duration
        remaining = duration - t
        dt = fraction * limit(u)
        dt < smallest_step * first_step && return (; time = t, steps, blew_up = false, inadmissible = false, collapsed = true)
        step!(u, method, f!, t, min(dt, remaining), limiter!, accept) ||
            return (; time = t, steps, blew_up = false, inadmissible = true, collapsed = false)
        t = dt < remaining ? t + dt : float(duration)
        steps += 1
        # Written so that NaN counts as blow-up.
        magnitude(u) <= bound || return (; time = t, steps, blew_up = true, inadmissible = false, collapsed = false)
        observe(u, t)
    end
    return (; time = t, steps, blew_up = false, inadmissible = false, collapsed = false)
end

# Largest absolute value of any component.
magnitude(u) = maximum(state -> maximum(abs, state), u)
