"""
    DGSEM2D(equation, p, (nx, ny); corner, size, boundaries, numerical_flux, capturing, positivity)

The scheme of `DGSEM` in weak form on a mesh of square elements with sides of length `size`, starting at
`corner`. Solutions are arrays `u[i, j, ex, ey]` of states, on the tensor product of the nodes.
`boundaries` holds one entry for each direction, either `Periodic()` or a pair of conditions for the
lower and the upper end.
"""
struct DGSEM2D{N,E,B,F,T,C,W,P,L}
    equation::E
    basis::LobattoBasis
    elements::NTuple{2,Int}
    corner::NTuple{2,Float64}
    size::Float64
    boundaries::B
    numerical_flux::F
    weak_derivative::SMatrix{N,N,Float64,L}
    face_fluxes::NTuple{2,Array{T,3}}   # [j, ex, ey] is the flux through the lower face of the element
    capturing::C
    work::W
    positivity::P
end

function DGSEM2D(equation, p, elements; corner = (0.0, 0.0), size, boundaries = (Periodic(), Periodic()),
                 numerical_flux = local_lax_friedrichs, capturing = NoCapturing(), positivity = NoPositivity())
    basis, N, T = LobattoBasis(p), p + 1, state_type(equation)
    nx, ny = elements
    faces = (zeros(T, N, nx + 1, ny), zeros(T, N, nx, ny + 1))
    K = SMatrix{N,N}(weak_derivative(basis))
    work = workspace(capturing, equation, basis, elements)
    return DGSEM2D{N,typeof(equation),typeof(boundaries),typeof(numerical_flux),T,typeof(capturing),typeof(work),typeof(positivity),N^2}(
        equation, basis, elements, Float64.(corner), size, boundaries, numerical_flux, K, faces, capturing, work, positivity)
end

element_size(dg::DGSEM2D) = dg.size

"Physical coordinates (x, y) of the tensor product of the reference points `s` in every element."
function coordinates(dg::DGSEM2D, s = dg.basis.nodes)
    place(d, e, r) = dg.corner[d] + dg.size * (e - 1 + (1 + r) / 2)
    return [(place(1, ex, a), place(2, ey, b)) for a in s, b in s, ex in 1:dg.elements[1], ey in 1:dg.elements[2]]
end

# The sweeps in both directions share their code. Index i counts nodes along the direction and j
# across it, and k is the number of the element along it.
@inline node(::Val{1}, i, j, ex, ey) = CartesianIndex(i, j, ex, ey)
@inline node(::Val{2}, i, j, ex, ey) = CartesianIndex(j, i, ex, ey)
@inline moved(::Val{1}, k, ex, ey) = (k, ey)
@inline moved(::Val{2}, k, ex, ey) = (ex, k)
@inline upper_face(::Val{1}, j, ex, ey) = CartesianIndex(j, ex + 1, ey)
@inline upper_face(::Val{2}, j, ex, ey) = CartesianIndex(j, ex, ey + 1)

# Point number j on the lower face of an element. It is moved towards the middle of the face by a
# negligible distance, so that data with a jump at an element corner are seen from the correct side.
@inline function face_point(dg, direction::Val{D}, j, ex, ey) where {D}
    r = (1 - 1e-12) * dg.basis.nodes[j]
    across = dg.corner[3-D] + dg.size * ((ex, ey)[3-D] - 1 + (1 + r) / 2)
    along = dg.corner[D] + dg.size * ((ex, ey)[D] - 1)
    return D == 1 ? (along, across) : (across, along)
end

"""
Turned values of `v` on the lower and upper side of the lower face of element (ex, ey), which may be one
beyond the last. `outer(boundary, inside, x)` gives the value outside the domain.
"""
@inline function sides(v, dg, direction::Val{D}, j, ex, ey, outer::F) where {D,F}
    k, last_element, last_node = (ex, ey)[D], dg.elements[D], size(v, 1)
    value(i, k) = @inbounds turn(direction, v[node(direction, i, j, moved(direction, k, ex, ey)...)])
    1 < k <= last_element && return value(last_node, k - 1), value(1, k)
    dg.boundaries[D] isa Periodic && return value(last_node, last_element), value(1, 1)
    x = face_point(dg, direction, j, ex, ey)
    if k == 1
        inside = value(1, 1)
        return outer(dg.boundaries[D][1], inside, x), inside
    end
    inside = value(last_node, last_element)
    return inside, outer(dg.boundaries[D][2], inside, x)
end

function rhs!(du, u, dg::DGSEM2D, t)
    fill!(du, zero(eltype(du)))
    for direction in (Val(1), Val(2))
        face_fluxes!(u, dg, t, direction)
        add_plain_terms!(du, u, dg, direction)
    end
    return capture!(du, u, dg, dg.capturing)
end

function face_fluxes!(u, dg, t, direction::Val{D}) where {D}
    faces = dg.face_fluxes[D]
    outer(boundary, inside, x) = outer_state(boundary, inside, x, t, direction)
    @inbounds for ey in axes(faces, 3), ex in axes(faces, 2), j in axes(faces, 1)
        lower, upper = sides(u, dg, direction, j, ex, ey, outer)
        faces[j, ex, ey] = dg.numerical_flux(dg.equation, lower, upper)
    end
end

# Adds the volume and face terms of one direction.
function add_plain_terms!(du, u, dg::DGSEM2D{N}, direction::Val{D}) where {N,D}
    (; equation) = dg
    faces, scale = dg.face_fluxes[D], 2 / dg.size
    K, face_scale = scale * dg.weak_derivative, scale / dg.basis.weights[1]
    @inbounds for ey in axes(u, 4), ex in axes(u, 3), j in 1:N
        for m in 1:N
            f = turn(direction, flux(equation, turn(direction, u[node(direction, m, j, ex, ey)])))
            for i in 1:N
                du[node(direction, i, j, ex, ey)] += K[i, m] * f
            end
        end
        du[node(direction, 1, j, ex, ey)] += face_scale * turn(direction, faces[j, ex, ey])
        du[node(direction, N, j, ex, ey)] -= face_scale * turn(direction, faces[upper_face(direction, j, ex, ey)])
    end
    return du
end

function keep_positive!(u, dg::DGSEM2D, limiter::PositivityLimiter)
    weights = dg.basis.weights * dg.basis.weights'
    for ey in axes(u, 4), ex in axes(u, 3)
        keep_element_positive!(view(u, :, :, ex, ey), weights, 4, dg.equation, limiter)
    end
    return u
end

"Integral of the nodal values over the domain, by the quadrature of the scheme."
function integral(u, dg::DGSEM2D)
    w = dg.basis.weights
    return (dg.size / 2)^2 * sum(w[i] * w[j] * u[i, j, ex, ey] for i in axes(u, 1), j in axes(u, 2), ex in axes(u, 3), ey in axes(u, 4))
end

"Nodal values in every element interpolated to the tensor product of the points `s` in [-1, 1]."
function interpolate(values, dg::DGSEM2D, s)
    M = interpolation_matrix(dg.basis, s)
    result = zeros(eltype(values), length(s), length(s), dg.elements...)
    for ey in axes(values, 4), ex in axes(values, 3)
        result[:, :, ex, ey] = M * view(values, :, :, ex, ey) * M'
    end
    return result
end
