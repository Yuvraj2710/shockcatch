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
