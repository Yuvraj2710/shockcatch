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
    step!(u, method, f!, dt)

Advance `u` by one step of size `dt` for u' = f(u), where `f!(du, u)` fills `du`.
"""
function step!(u, method::SSPRK3, f!, dt)
    (; stage, rate) = method
    f!(rate, u)
    @. stage = u + dt * rate
    f!(rate, stage)
    @. stage = u + (stage + dt * rate - u) / 4
    f!(rate, stage)
    # Written as an increment because the usual weights 1/3 and 2/3 do not add up to one in floating
    # point, which would shift the mean of u in the same direction at every step.
    @. u = u + 2 * (stage + dt * rate - u) / 3
    return u
end

"""
    advance!(u, dg, duration; steps)

Advance the solution by `duration` in a given number of equal steps.
"""
function advance!(u, dg::DGSEM, duration; steps)
    method = SSPRK3(u)
    f!(du, v) = rhs!(du, v, dg)
    for _ in 1:steps
        step!(u, method, f!, duration / steps)
    end
    return u
end

"""
    advance_adaptively!(u, dg, duration; fraction, growth_limit, observe)

Advance the solution with the step recomputed from the current largest wave speed, as `fraction` of
the linear stability limit. The run stops early once max|u| exceeds `growth_limit` times its initial
value or stops being finite. `observe(u, t)` is called after every step.

Returns the time reached, the number of steps and whether the run blew up.
"""
function advance_adaptively!(u, dg::DGSEM, duration; fraction, growth_limit = 100, observe = Returns(nothing))
    method = SSPRK3(u)
    f!(du, v) = rhs!(du, v, dg)
    reference_step = fraction * stable_step(dg.basis) * element_size(dg)
    bound = growth_limit * maximum(abs, u)
    t, steps = 0.0, 0
    while t < duration
        remaining = duration - t
        dt = reference_step / maximum(v -> max_speed(dg.equation, v), u)
        step!(u, method, f!, min(dt, remaining))
        t = dt < remaining ? t + dt : float(duration)
        steps += 1
        # Written so that NaN counts as blow-up.
        maximum(abs, u) <= bound || return (; time = t, steps, blew_up = true)
        observe(u, t)
    end
    return (; time = t, steps, blew_up = false)
end
