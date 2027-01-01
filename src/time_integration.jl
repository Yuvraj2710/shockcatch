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
    step!(u, method, f!, dt, limit! = identity, accept = Returns(true))

Advance `u` by one step of size `dt` for u' = f(u), where `f!(du, u)` fills `du`. `limit!` is applied
to the result of every stage. If `accept` rejects such a result, the step is abandoned and the
return value is false.
"""
function step!(u, method::SSPRK3, f!, dt, limit! = identity, accept = Returns(true))
    (; stage, rate) = method
    f!(rate, u)
    @. stage = u + dt * rate
    limit!(stage)
    accept(stage) || return false
    f!(rate, stage)
    @. stage = u + (stage + dt * rate - u) / 4
    limit!(stage)
    accept(stage) || return false
    f!(rate, stage)
    # Written as an increment because the usual weights 1/3 and 2/3 do not add up to one in floating
    # point, which would shift the mean of u in the same direction at every step.
    @. u = u + 2 * (stage + dt * rate - u) / 3
    limit!(u)
    return accept(u)
end

"""
    advance!(u, dg, duration; steps)

Advance the solution by `duration` in a given number of equal steps.
"""
function advance!(u, dg::DGSEM, duration; steps)
    method = SSPRK3(u)
    f!(du, v) = rhs!(du, v, dg)
    limiter!(v) = limit!(v, dg)
    limiter!(u)
    for _ in 1:steps
        step!(u, method, f!, duration / steps, limiter!)
    end
    return u
end

"""
    advance_adaptively!(u, dg, duration; fraction, growth_limit, observe)

Advance the solution with the step recomputed from the current solution, as `fraction` of the linear
stability limit. The run stops early once max|u| exceeds `growth_limit` times its initial
value or stops being finite, or once a node of any stage has no admissible state, such as a negative
pressure. `observe(u, t)` is called after every step.

Returns the time reached, the number of steps, whether the run blew up and whether it ended with a
state that is not admissible.
"""
function advance_adaptively!(u, dg::DGSEM, duration; fraction, growth_limit = 100, observe = Returns(nothing))
    method = SSPRK3(u)
    f!(du, v) = rhs!(du, v, dg)
    limiter!(v) = limit!(v, dg)
    limit = step_limit(dg)
    accept(v) = all(state -> is_admissible(dg.equation, state), v)
    bound = growth_limit * magnitude(u)
    limiter!(u)
    # The slope limiter itself can leave a state without a positive pressure.
    accept(u) || return (; time = 0.0, steps = 0, blew_up = false, inadmissible = true)
    t, steps = 0.0, 0
    while t < duration
        remaining = duration - t
        dt = fraction * limit(u)
        step!(u, method, f!, min(dt, remaining), limiter!, accept) ||
            return (; time = t, steps, blew_up = false, inadmissible = true)
        t = dt < remaining ? t + dt : float(duration)
        steps += 1
        # Written so that NaN counts as blow-up.
        magnitude(u) <= bound || return (; time = t, steps, blew_up = true, inadmissible = false)
        observe(u, t)
    end
    return (; time = t, steps, blew_up = false, inadmissible = false)
end

# Largest absolute value of any component.
magnitude(u) = maximum(state -> maximum(abs, state), u)
