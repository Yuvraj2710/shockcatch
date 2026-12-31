"""
    LobattoBasis(p)

Lagrange basis of degree `p` on the Legendre-Gauss-Lobatto nodes of [-1, 1], with the quadrature
weights and the derivative matrix `derivative[i, j] = l_j'(x_i)`.
"""
struct LobattoBasis
    nodes::Vector{Float64}
    weights::Vector{Float64}
    derivative::Matrix{Float64}
end

function LobattoBasis(p::Integer)
    p >= 1 || throw(ArgumentError("the Lobatto nodes include both ends, so p must be at least 1"))
    nodes = [lobatto_node(p, -cospi(k / p)) for k in 0:p]
    weights = [2 / (p * (p + 1) * legendre_pair(p, x)[2]^2) for x in nodes]
    return LobattoBasis(nodes, weights, derivative_matrix(nodes))
end

degree(basis::LobattoBasis) = length(basis.nodes) - 1

# Legendre polynomials P_{p-1}(x) and P_p(x).
function legendre_pair(p, x)
    previous, current = one(x), x
    for k in 2:p
        previous, current = current, ((2k - 1) * x * current - (k - 1) * previous) / k
    end
    return previous, current
end

# Newton iteration for a root of (1 - x^2) P_p'(x). Running out of iterations is an error: a scheme
# on slightly wrong nodes still converges, only at a lower order, so the mistake would go unnoticed.
function lobatto_node(p, x)
    for _ in 1:50
        previous, current = legendre_pair(p, x)
        correction = (x * current - previous) / ((p + 1) * current)
        x -= correction
        abs(correction) <= 4eps() && return x
    end
    error("Newton iteration for the Lobatto nodes of degree $p did not converge")
end

barycentric_weights(nodes) =
    [1 / prod(nodes[j] - nodes[k] for k in eachindex(nodes) if k != j) for j in eachindex(nodes)]

function derivative_matrix(nodes)
    b = barycentric_weights(nodes)
    D = [i == j ? 0.0 : b[j] / b[i] / (nodes[i] - nodes[j]) for i in eachindex(nodes), j in eachindex(nodes)]
    # The diagonal follows from the row sums, so that constants have derivative zero to round-off
    # and a constant state stays constant.
    for i in axes(D, 1)
        D[i, i] = -sum(D[i, :])
    end
    return D
end

"""
    interpolation_matrix(basis, points)

Matrix that maps nodal values to the values of the polynomial at `points` in [-1, 1].
"""
function interpolation_matrix(basis::LobattoBasis, points)
    b = barycentric_weights(basis.nodes)
    M = zeros(length(points), length(b))
    for (r, s) in enumerate(points)
        hit = findfirst(==(s), basis.nodes)
        if hit === nothing
            terms = b ./ (s .- basis.nodes)
            M[r, :] = terms ./ sum(terms)
        else
            M[r, hit] = 1
        end
    end
    return M
end
