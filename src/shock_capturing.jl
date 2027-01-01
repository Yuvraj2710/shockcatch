# Shock-capturing methods. Each one either replaces the solution after a Runge-Kutta stage
# (`limit!`) or changes the time derivative (`capture!`).

"The plain scheme."
struct NoCapturing end

"""
    SlopeLimiter(tvb_constant)

Generalised slope limiter of Cockburn and Shu. In an element that violates the minmod condition the
polynomial is replaced by a straight line with a limited slope. Face values that differ from the
element mean by no more than `tvb_constant * h^2` are left alone, and zero gives the TVD limiter.
"""
struct SlopeLimiter
    tvb_constant::Float64
end

"""
    ModalViscosity(strength, offset, half_width)

Artificial viscosity of Persson and Peraire, constant in each element and switched on by the share
S of the highest Legendre mode in the energy. With p the degree, h the element size and a the largest
wave speed in the element, the viscosity rises smoothly from zero to `strength * a * h / p` while
log10(S) goes from s0 - half_width to s0 + half_width, where s0 = -4 log10(p) + offset.
"""
struct ModalViscosity
    strength::Float64
    offset::Float64
    half_width::Float64
end

"""
    SubcellBlending(largest = 0.5)

Blending with a first-order finite volume scheme on the subcells around the nodes, by Hennemann,
Rueda-Ramirez, Hindenlang and Gassner. `largest` bounds the share of the low-order scheme.
"""
struct SubcellBlending
    largest::Float64
end

SubcellBlending() = SubcellBlending(0.5)

workspace(::NoCapturing, basis, elements) = nothing
workspace(::SlopeLimiter, basis, elements) = (; means = zeros(elements))
workspace(::ModalViscosity, basis, elements) =
    (; to_modes = modal_matrix(basis), viscosity = zeros(elements), faces = zeros(elements),
       gradient = zeros(length(basis.nodes), elements))
workspace(::SubcellBlending, basis, elements) =
    (; to_modes = modal_matrix(basis), share = zeros(elements), smoothed = zeros(elements))

limit!(u, dg) = limit!(u, dg, dg.capturing)
limit!(u, dg, capturing) = u
capture!(du, u, dg, capturing) = du

# Slope limiter

minmod(a, b, c) = sign(a) == sign(b) == sign(c) ? sign(a) * min(abs(a), abs(b), abs(c)) : zero(a)

function limit!(u, dg, limiter::SlopeLimiter)
    (; nodes, weights) = dg.basis
    (; means) = dg.work
    threshold = limiter.tvb_constant * element_size(dg)^2
    elements, last_node = dg.elements, length(nodes)
    limited(a, b, c) = abs(a) <= threshold ? a : minmod(a, b, c)
    slope_norm = sum(w * x^2 for (w, x) in zip(weights, nodes))
    @inbounds for e in 1:elements
        means[e] = sum(weights[i] * u[i, e] for i in eachindex(weights)) / 2
    end
    @inbounds for e in 1:elements
        mean = means[e]
        backward = mean - means[e == 1 ? elements : e - 1]
        forward = means[e == elements ? 1 : e + 1] - mean
        right, left = u[last_node, e] - mean, mean - u[1, e]
        limited(right, backward, forward) == right && limited(left, backward, forward) == left && continue
        slope = sum(weights[i] * nodes[i] * u[i, e] for i in eachindex(weights)) / slope_norm
        slope = limited(slope, backward, forward)
        for i in eachindex(nodes)
            u[i, e] = mean + slope * nodes[i]
        end
    end
    return u
end

# Sensors based on the decay of the Legendre modes

# Matrix from nodal values to the coefficients of the orthonormal Legendre polynomials.
function modal_matrix(basis)
    p = length(basis.nodes) - 1
    values = [sqrt(k + 1 / 2) * (k == 0 ? 1.0 : legendre_pair(k, x)[2]) for x in basis.nodes, k in 0:p]
    return inv(values)
end

# Squared modal coefficient number k (from 1) of element e.
@inline function modal_energy(to_modes, u, k, e)
    coefficient = 0.0
    @inbounds for i in axes(u, 1)
        coefficient += to_modes[k, i] * u[i, e]
    end
    return coefficient^2
end

# Artificial viscosity

function element_viscosity!(viscosity, u, dg, method::ModalViscosity)
    (; to_modes) = dg.work
    modes = size(u, 1)
    p = modes - 1
    centre = -4 * log10(p) + method.offset
    for e in axes(u, 2)
        total, highest, speed = 0.0, 0.0, 0.0
        for k in 1:modes
            highest = modal_energy(to_modes, u, k, e)
            total += highest
            speed = max(speed, max_speed(dg.equation, u[k, e]))
        end
        full = method.strength * speed * element_size(dg) / p
        # A solution that vanishes, or has no highest mode, gives log10(0) = -Inf or 0 / 0.
        sensor = highest > 0 ? log10(highest / total) : -Inf
        viscosity[e] = if sensor < centre - method.half_width
            0.0
        elseif sensor > centre + method.half_width
            full
        else
            full / 2 * (1 + sinpi((sensor - centre) / (2 * method.half_width)))
        end
    end
    return viscosity
end

function capture!(du, u, dg, method::ModalViscosity)
    (; viscosity, gradient) = dg.work
    element_viscosity!(viscosity, u, dg, method)
    all(iszero, viscosity) && return du
    elements = dg.elements
    viscous(e) = viscosity[e] > 0
    # The viscous flux of an element also acts on both neighbours. All others can be skipped.
    affected(e) = viscous(e) || viscous(e == 1 ? elements : e - 1) || viscous(e == elements ? 1 : e + 1)
    fill!(gradient, 0)
    add_derivative!(gradient, u, dg, viscous)
    for e in axes(u, 2), i in axes(u, 1)
        gradient[i, e] *= viscosity[e]
    end
    return add_derivative!(du, gradient, dg, affected)
end

# Adds the derivative of v in the selected elements, with the mean of both sides as the value at a
# face. Applied twice this is the first method of Bassi and Rebay. It treats left and right alike and
# never adds energy.
function add_derivative!(dv, v, dg, selected = Returns(true))
    D, weights, faces = dg.basis.derivative, dg.basis.weights, dg.work.faces
    elements, last_node = size(v, 2), size(v, 1)
    scale = 2 / element_size(dg)
    @inbounds for e in 1:elements
        faces[e] = (v[last_node, e == 1 ? elements : e - 1] + v[1, e]) / 2
    end
    @inbounds for e in 1:elements
        selected(e) || continue
        for j in axes(v, 1), i in axes(v, 1)
            dv[i, e] += scale * D[i, j] * v[j, e]
        end
        dv[1, e] -= scale * (faces[e] - v[1, e]) / weights[1]
        dv[last_node, e] += scale * (faces[e == elements ? 1 : e + 1] - v[last_node, e]) / weights[end]
    end
    return dv
end

# Subcell blending. The constants are those of equations (42) to (48) in the paper.

const SMALLEST_SHARE = 0.001

function blending_shares!(dg, u, method::SubcellBlending)
    (; to_modes, share, smoothed) = dg.work
    modes, elements = size(u)
    threshold = 0.5 * 10^(-1.8 * modes^(1 / 4))
    sharpness = log((1 - 0.0001) / 0.0001)
    ratio(part, total) = total > 0 ? part / total : 0.0
    for e in 1:elements
        below = 0.0
        for k in 1:modes-2
            below += modal_energy(to_modes, u, k, e)
        end
        second, highest = modal_energy(to_modes, u, modes - 1, e), modal_energy(to_modes, u, modes, e)
        sensor = ratio(highest, below + second + highest)
        # The second highest mode is included because modes of one parity can vanish by symmetry. For
        # p = 1 it is the mean, whose share is always one and says nothing about smoothness.
        modes > 2 && (sensor = max(sensor, ratio(second, below + second)))
        value = 1 / (1 + exp(-sharpness / threshold * (sensor - threshold)))
        value = value < SMALLEST_SHARE ? 0.0 : value > 1 - SMALLEST_SHARE ? 1.0 : value
        share[e] = min(value, method.largest)
    end
    for e in 1:elements
        smoothed[e] = max(share[e], share[e == 1 ? elements : e - 1] / 2, share[e == elements ? 1 : e + 1] / 2)
    end
    return smoothed
end

function capture!(du, u, dg, method::SubcellBlending)
    share = blending_shares!(dg, u, method)
    all(iszero, share) && return du
    return blend!(du, u, dg, share)
end

# Replaces the given share of du in each element by the finite volume scheme. Expects the face fluxes
# of u in dg, which both schemes use, so that the blend stays conservative.
function blend!(du, u, dg, share)
    (; equation, numerical_flux, face_flux, elements) = dg
    weights = dg.basis.weights
    last_node = size(u, 1)
    scale = 2 / element_size(dg)
    @inbounds for e in 1:elements
        share[e] == 0 && continue
        left = face_flux[e]
        for i in 1:last_node
            right = i == last_node ? face_flux[e == elements ? 1 : e + 1] : numerical_flux(equation, u[i, e], u[i+1, e])
            low_order = -scale * (right - left) / weights[i]
            du[i, e] = (1 - share[e]) * du[i, e] + share[e] * low_order
            left = right
        end
    end
    return du
end
