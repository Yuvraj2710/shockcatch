# The shock-capturing methods in two dimensions. What does not depend on the dimension, such as the
# sensors once the energy of the modes is known, is shared with the methods in one dimension.

workspace(::SlopeLimiter, equation, basis, elements::NTuple{2,Int}) = (; means = zeros(state_type(equation), elements))
workspace(::ModalViscosity, equation, basis, elements::NTuple{2,Int}) =
    (; to_modes = modal_matrix(basis), sensed = zeros(length(basis.nodes), length(basis.nodes)), viscosity = zeros(elements),
       gradient = zeros(state_type(equation), length(basis.nodes), length(basis.nodes), elements...))
workspace(::SubcellBlending, equation, basis, elements::NTuple{2,Int}) =
    (; to_modes = modal_matrix(basis), sensed = zeros(length(basis.nodes), length(basis.nodes)), share = zeros(elements), smoothed = zeros(elements))

limit!(u, dg::DGSEM2D, t) = keep_positive!(limit_slopes!(u, dg, dg.capturing, t), dg, dg.positivity)
limit_slopes!(u, dg, capturing, t) = u

# Slope limiter. In two dimensions Cockburn and Shu look at the linear part of the solution only. If
# one of its slopes has to be limited, all higher parts are dropped.
function limit_slopes!(u, dg::DGSEM2D, limiter::SlopeLimiter, t)
    (; nodes, weights) = dg.basis
    (; means) = dg.work
    threshold = limiter.tvb_constant * dg.size^2
    slope_norm = 2 * sum(w * x^2 for (w, x) in zip(weights, nodes))
    elements = CartesianIndices(means)
    for e in elements
        means[e] = sum(weights[i] * weights[j] * u[i, j, e] for j in eachindex(nodes), i in eachindex(nodes)) / 4
    end
    for e in elements
        mean = means[e]
        # Such an element has a node that is not admissible either, and the run is stopped for it.
        is_admissible(dg.equation, mean) || continue
        slopes = (sum(weights[i] * weights[j] * nodes[i] * u[i, j, e] for j in eachindex(nodes), i in eachindex(nodes)) / slope_norm,
                  sum(weights[i] * weights[j] * nodes[j] * u[i, j, e] for j in eachindex(nodes), i in eachindex(nodes)) / slope_norm)
        x = limited_slope(slopes[1], means, dg, e, t, threshold, Val(1))
        y = limited_slope(slopes[2], means, dg, e, t, threshold, Val(2))
        x === slopes[1] && y === slopes[2] && continue
        for j in eachindex(nodes), i in eachindex(nodes)
            u[i, j, e] = mean + x * nodes[i] + y * nodes[j]
        end
    end
    return u
end

# Limits the characteristic variables. Returns the slope itself if none of them changes.
function limited_slope(slope, means, dg, e, t, threshold, direction)
    limited(a, b, c) = abs(a) <= threshold ? a : minmod(a, b, c)
    mean = turn(direction, means[e])
    to, back = characteristics(dg.equation, mean)
    below, above = neighbouring_means(means, dg, e, t, direction)
    variables = to * turn(direction, slope)
    result = map(limited, variables, to * (mean - below), to * (above - mean))
    return result == variables ? slope : turn(direction, back * result)
end

# Turned means of the elements on both sides. Outside the domain it is the outer state at the centre
# of the element that would be there.
function neighbouring_means(means, dg, e, t, direction::Val{D}) where {D}
    k, last_element, boundary = e[D], dg.elements[D], dg.boundaries[D]
    value(k) = turn(direction, means[moved(direction, k, e[1], e[2])...])
    boundary isa Periodic && return value(mod1(k - 1, last_element)), value(mod1(k + 1, last_element))
    centre(k) = dg.corner .+ dg.size .* (moved(direction, k, e[1], e[2]) .- 0.5)
    below = k > 1 ? value(k - 1) : outer_state(boundary[1], value(k), centre(0), t, direction)
    above = k < last_element ? value(k + 1) : outer_state(boundary[2], value(k), centre(k + 1), t, direction)
    return below, above
end

# Energy of the Legendre modes whose higher degree in the two directions is the highest, the second
# highest, and lower than both.
function modal_energies(to_modes, sensed)
    modes = size(to_modes, 1)
    below, second, highest = 0.0, 0.0, 0.0
    @inbounds for l in 1:modes, k in 1:modes
        coefficient = 0.0
        for j in 1:modes
            inner = 0.0
            for i in 1:modes
                inner += to_modes[k, i] * sensed[i, j]
            end
            coefficient += to_modes[l, j] * inner
        end
        degree = max(k, l)
        if degree == modes
            highest += coefficient^2
        elseif degree == modes - 1
            second += coefficient^2
        else
            below += coefficient^2
        end
    end
    return below, second, highest
end

function sense!(sensed, u, dg, method, e)
    @inbounds for j in axes(u, 2), i in axes(u, 1)
        sensed[i, j] = sensor_variable(method, dg.equation, u[i, j, e])
    end
    return modal_energies(dg.work.to_modes, sensed)
end

# Artificial viscosity

function element_viscosity!(viscosity, u, dg::DGSEM2D, method::ModalViscosity)
    viscosity_of = viscosity_from_energy(method, size(u, 1) - 1, dg.size)
    for e in CartesianIndices(viscosity)
        below, second, highest = sense!(dg.work.sensed, u, dg, method, e)
        speed = 0.0
        @inbounds for j in axes(u, 2), i in axes(u, 1)
            speed = max(speed, max_speed_any_direction(dg.equation, u[i, j, e]))
        end
        viscosity[e] = viscosity_of(highest, below + second + highest, speed)
    end
    return viscosity
end

function capture!(du, u, dg::DGSEM2D, method::ModalViscosity)
    (; viscosity, gradient) = dg.work
    element_viscosity!(viscosity, u, dg, method)
    all(iszero, viscosity) && return du
    for direction in (Val(1), Val(2))
        add_diffusion!(du, u, gradient, viscosity, dg, direction)
    end
    return du
end

# Adds the derivative of viscosity times derivative in one direction.
function add_diffusion!(du, u, gradient, viscosity, dg, direction::Val{D}) where {D}
    viscous(e) = viscosity[e] > 0
    # The viscous flux of an element also acts on both neighbours. All others can be skipped.
    function affected(e)
        k, last_element = e[D], dg.elements[D]
        at(k) = viscosity[moved(direction, k, e[1], e[2])...]
        periodic = dg.boundaries[D] isa Periodic
        return viscous(e) || (k > 1 || periodic) && at(mod1(k - 1, last_element)) > 0 ||
               (k < last_element || periodic) && at(mod1(k + 1, last_element)) > 0
    end
    fill!(gradient, zero(eltype(gradient)))
    add_derivative!(gradient, u, dg, direction, viscous, (boundary, inside, x) -> outer_value(boundary, inside, x, direction))
    for e in CartesianIndices(viscosity), j in axes(u, 2), i in axes(u, 1)
        gradient[i, j, e] *= viscosity[e]
    end
    return add_derivative!(du, gradient, dg, direction, affected, (boundary, inside, x) -> outer_viscous_flux(boundary, inside, x, direction))
end

# Adds the derivative of v in one direction in the selected elements, with the mean of both sides as
# the value at a face.
function add_derivative!(dv, v, dg::DGSEM2D{N}, direction::Val, selected::S, outer::F) where {N,S,F}
    D, scale = dg.basis.derivative, 2 / dg.size
    face_scale = scale / (2 * dg.basis.weights[1])
    @inbounds for e in CartesianIndices(dg.elements)
        selected(e) || continue
        ex, ey = Tuple(e)
        for j in 1:N
            for m in 1:N
                value = scale * v[node(direction, m, j, ex, ey)]
                for i in 1:N
                    dv[node(direction, i, j, ex, ey)] += D[i, m] * value
                end
            end
            # Half the jump is the difference between the mean and the value inside.
            below, above = sides(v, dg, direction, j, ex, ey, outer)
            dv[node(direction, 1, j, ex, ey)] += face_scale * turn(direction, above - below)
            _, ex_above, ey_above = Tuple(upper_face(direction, j, ex, ey))
            below, above = sides(v, dg, direction, j, ex_above, ey_above, outer)
            dv[node(direction, N, j, ex, ey)] += face_scale * turn(direction, above - below)
        end
    end
    return dv
end

# Subcell blending

function capture!(du, u, dg::DGSEM2D, method::SubcellBlending)
    share = blending_shares!(dg, u, method)
    all(iszero, share) && return du
    return blend!(du, u, dg, share)
end

function blending_shares!(dg::DGSEM2D, u, method::SubcellBlending)
    (; sensed, share, smoothed) = dg.work
    share_of = share_from_energy(method, size(u, 1))
    for e in CartesianIndices(share)
        share[e] = share_of(sense!(sensed, u, dg, method, e)...)
    end
    for e in CartesianIndices(share)
        smoothed[e] = max(share[e], half_of_neighbours(share, dg, e, Val(1)), half_of_neighbours(share, dg, e, Val(2)))
    end
    return smoothed
end

function half_of_neighbours(share, dg, e, direction::Val{D}) where {D}
    k, last_element = e[D], dg.elements[D]
    at(k) = share[moved(direction, k, e[1], e[2])...]
    periodic = dg.boundaries[D] isa Periodic
    below = k > 1 || periodic ? at(mod1(k - 1, last_element)) : 0.0
    above = k < last_element || periodic ? at(mod1(k + 1, last_element)) : 0.0
    return max(below, above) / 2
end

# Replaces the given share of du in each element by the finite volume scheme. Expects the face fluxes
# of u in dg, which both schemes use, so that the blend stays conservative.
function blend!(du, u, dg::DGSEM2D, share)
    for e in CartesianIndices(share)
        share[e] == 0 && continue
        for j in axes(u, 2), i in axes(u, 1)
            du[i, j, e] *= 1 - share[e]
        end
        for direction in (Val(1), Val(2))
            add_low_order!(du, u, dg, direction, e, share[e])
        end
    end
    return du
end

function add_low_order!(du, u, dg::DGSEM2D{N}, direction::Val{D}, e, share) where {N,D}
    (; equation, numerical_flux) = dg
    weights, faces, scale = dg.basis.weights, dg.face_fluxes[D], 2 / dg.size
    ex, ey = Tuple(e)
    @inbounds for j in 1:N
        state(i) = turn(direction, u[node(direction, i, j, ex, ey)])
        lower = faces[j, ex, ey]
        for i in 1:N
            upper = i == N ? faces[upper_face(direction, j, ex, ey)] : numerical_flux(equation, state(i), state(i + 1))
            du[node(direction, i, j, ex, ey)] -= share * scale / weights[i] * turn(direction, upper - lower)
            lower = upper
        end
    end
end
