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
    (; equation) = dg
    (; weights) = dg.basis
    (; threshold) = limiter
    @inbounds for e in axes(u, 2)
        all(i -> density(u[i, e]) >= threshold && pressure(equation, u[i, e]) >= threshold, axes(u, 1)) && continue
        mean = sum(weights[i] * u[i, e] for i in eachindex(weights)) / 2
        # Nothing can be done for such an element. The run is stopped by its admissibility check.
        density(mean) >= threshold && pressure(equation, mean) >= threshold || continue
        limiter.corrections += 1

        lowest = minimum(density(u[i, e]) for i in axes(u, 1))
        if lowest < threshold
            factor = (density(mean) - threshold) / (density(mean) - lowest)
            for i in axes(u, 1)
                u[i, e] = SVector(density(mean) + factor * (density(u[i, e]) - density(mean)), u[i, e][2], u[i, e][3])
            end
        end
        factor = minimum(fraction_with_pressure(equation, mean, u[i, e], threshold) for i in axes(u, 1))
        if factor < 1
            for i in axes(u, 1)
                u[i, e] = mean + factor * (u[i, e] - mean)
            end
        end
    end
    return u
end

# Largest part of the way from `mean` to `u` on which the pressure stays above the threshold. The
# pressure times the density is a quadratic function along the way.
function fraction_with_pressure(equation, mean, u, threshold)
    pressure(equation, u) >= threshold && return 1.0
    change = u - mean
    energy = threshold / (equation.gamma - 1)
    excess(w) = (w[3] - energy) * w[1] - w[2]^2 / 2
    # The root is taken from below, so that rounding cannot leave the pressure negative.
    lower, upper = 0.0, 1.0
    for _ in 1:60
        middle = (lower + upper) / 2
        excess(mean + middle * change) >= 0 ? (lower = middle) : (upper = middle)
    end
    return lower
end
