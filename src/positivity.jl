"No positivity limiter."
struct NoPositivity end

"""
    PositivityLimiter(threshold = 1e-13)

Limiter of Zhang and Shu. Where the density or the pressure at a node falls below the threshold, the
polynomial is pulled towards the element mean just far enough. `corrections` counts the elements
changed so far, over all stages.

The mean itself has to be admissible. That is guaranteed for a forward Euler step from admissible
nodal values with the local Lax-Friedrichs flux, if a * dt / h is at most half the first weight.
"""
mutable struct PositivityLimiter
    const threshold::Float64
    corrections::Int
end

PositivityLimiter(threshold = 1e-13) = PositivityLimiter(threshold, 0)

keep_positive!(u, dg, ::NoPositivity) = u

function keep_positive!(u, dg, limiter::PositivityLimiter)
    for e in axes(u, 2)
        keep_element_positive!(view(u, :, e), dg.basis.weights, 2, dg.equation, limiter)
    end
    return u
end

# `weights` holds the quadrature weights of the nodal values and `total` their sum.
function keep_element_positive!(values, weights, total, equation, limiter)
    (; threshold) = limiter
    acceptable(v) = density(v) >= threshold && pressure(equation, v) >= threshold
    all(acceptable, values) && return values
    mean = sum(weights[i] * values[i] for i in eachindex(weights, values)) / total
    # Nothing can be done for such an element. The run is stopped by its admissibility check.
    acceptable(mean) || return values
    limiter.corrections += 1

    lowest = minimum(density, values)
    if lowest < threshold
        factor = (density(mean) - threshold) / (density(mean) - lowest)
        for i in eachindex(values)
            values[i] = setindex(values[i], density(mean) + factor * (density(values[i]) - density(mean)), 1)
        end
    end
    factor = minimum(v -> fraction_with_pressure(equation, mean, v, threshold), values)
    if factor < 1
        for i in eachindex(values)
            values[i] = mean + factor * (values[i] - mean)
        end
    end
    return values
end

# Largest part of the way from `mean` to `u` on which the pressure stays above the threshold. The
# pressure times the density is a quadratic function along the way.
function fraction_with_pressure(equation, mean, u, threshold)
    pressure(equation, u) >= threshold && return 1.0
    change = u - mean
    smallest = threshold / (equation.gamma - 1)
    excess(w) = (energy(w) - smallest) * density(w) - momentum_squared(w) / 2
    # The root is taken from below, so that rounding cannot leave the pressure negative.
    lower, upper = 0.0, 1.0
    for _ in 1:60
        middle = (lower + upper) / 2
        excess(mean + middle * change) >= 0 ? (lower = middle) : (upper = middle)
    end
    return lower
end
