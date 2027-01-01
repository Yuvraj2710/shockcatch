"Integral of the nodal values over the domain, by the quadrature of the scheme."
integral(u, dg::DGSEM) = element_size(dg) / 2 * sum(dg.basis.weights' * u)

"""
    max_error(u, dg, exact; region)

Largest difference between the numerical solution and `exact(x)`, over the points with `region(x)`.
It is taken on a fine set of points in each element, because the error at the nodes alone can be
smaller than between them.
"""
function max_error(u, dg::DGSEM, exact; region = Returns(true), points = 6 * length(dg.basis.nodes) + 1)
    s = range(-1, 1, points)
    x = coordinates(dg, s)
    difference = interpolation_matrix(dg.basis, s) * u - exact.(x)
    return maximum(abs, difference[region.(x)])
end

"""
    Samples(dg, points = 50)

Evenly spaced points in every element, at their positions `x[point, element]`, for measures that
have to see what happens between the nodes.
"""
struct Samples
    x::Matrix{Float64}
    interpolation::Matrix{Float64}
    spacing::Float64
end

function Samples(dg::DGSEM, points = 50)
    # Midpoints of equal intervals, so that plain sums are integrals and no point lies on a face.
    s = (2 .* (1:points) .- 1) ./ points .- 1
    return Samples(coordinates(dg, s), interpolation_matrix(dg.basis, s), element_size(dg) / points)
end

(samples::Samples)(u) = samples.interpolation * u

"Integral of |values - exact| over the domain."
l1_error(values, exact, samples::Samples) = samples.spacing * sum(abs(v - e) for (v, e) in zip(values, exact))

"Largest excess of `values` over the interval from `low` to `high`, as a fraction of its length."
overshoot(values, low, high) = max(maximum(values) - high, low - minimum(values), 0) / (high - low)

"""
    affected_width(values, exact, samples, shock, tolerance)

Distance between the outermost points on either side of `shock` at which the error exceeds
`tolerance`. The domain is periodic and the shock counts as its centre.
"""
function affected_width(values, exact, samples::Samples, shock, tolerance)
    period = samples.spacing * length(samples.x)
    left, right = 0.0, 0.0
    for (v, e, x) in zip(values, exact, samples.x)
        abs(v - e) > tolerance || continue
        distance = mod(x - shock + period / 2, period) - period / 2
        left, right = min(left, distance), max(right, distance)
    end
    return right - left
end
