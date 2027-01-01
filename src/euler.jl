"""
    Euler(gamma = 1.4)
    Euler2D(gamma = 1.4)

Compressible Euler equations of an ideal gas in one and two dimensions. A state holds the density,
the components of the momentum and the total energy, each per volume.

Fluxes are those in the first direction. The second direction uses them on a state whose momentum
components are exchanged, see `turn`.
"""
struct Euler{Dimensions}
    gamma::Float64
end

const Euler2D = Euler{2}

Euler(gamma = 1.4) = Euler{1}(gamma)
Euler2D() = Euler2D(1.4)

state_type(::Euler{1}) = SVector{3,Float64}
state_type(::Euler{2}) = SVector{4,Float64}

"Conservative state for a given density, velocity and pressure."
conservative(equation::Euler{1}, density, velocity, pressure) =
    SVector(density, density * velocity, pressure / (equation.gamma - 1) + density * velocity^2 / 2)
conservative(equation::Euler{2}, density, v1, v2, pressure) =
    SVector(density, density * v1, density * v2, pressure / (equation.gamma - 1) + density * (v1^2 + v2^2) / 2)

density(u) = u[1]
energy(u) = u[end]
"Component of the velocity in the direction of the flux."
velocity(u) = u[2] / u[1]
"Components of the velocity across the direction of the flux."
transverse_velocity(u::SVector{3}) = SVector{0,Float64}()
transverse_velocity(u::SVector{4}) = SVector(u[3] / u[1])
momentum_squared(u::SVector{3}) = u[2]^2
momentum_squared(u::SVector{4}) = u[2]^2 + u[3]^2
pressure(equation::Euler, u) = (equation.gamma - 1) * (energy(u) - momentum_squared(u) / (2 * u[1]))
sound_speed(equation::Euler, u) = sqrt(equation.gamma * pressure(equation, u) / density(u))

is_admissible(equation::Euler, u) = density(u) > 0 && pressure(equation, u) > 0

function flux(equation::Euler, u)
    v, p = velocity(u), pressure(equation, u)
    return SVector(u[2], u[2] * v + p, (u[2] * transverse_velocity(u))..., (energy(u) + p) * v)
end

max_speed(equation::Euler, u) = abs(velocity(u)) + sound_speed(equation, u)

max_speed_any_direction(equation::Euler{2}, u) = sqrt(momentum_squared(u)) / density(u) + sound_speed(equation, u)
speed_sum(equation::Euler{2}, u) = (abs(u[2]) + abs(u[3])) / density(u) + 2 * sound_speed(equation, u)

"""
    turn(Val(direction), u)

State with the momentum in the given direction in the second place. Turning twice changes nothing.
"""
turn(::Val{1}, u) = u
turn(::Val{2}, u::SVector{4}) = SVector(u[1], u[3], u[2], u[4])

"""
    hllc(equation, left, right)

Flux of Toro, Spruce and Speares, which assumes two outer waves and a contact between them. The speeds
of the outer waves are bounded with the Roe average, by Einfeldt and by Batten et al., which keeps
density and pressure positive in the first-order scheme.
"""
function hllc(equation::Euler, left, right)
    (; gamma) = equation
    v_left, v_right = velocity(left), velocity(right)
    p_left, p_right = pressure(equation, left), pressure(equation, right)
    c_left, c_right = sound_speed(equation, left), sound_speed(equation, right)

    root_left, root_right = sqrt(density(left)), sqrt(density(right))
    average(a, b) = (root_left * a + root_right * b) / (root_left + root_right)
    v_roe = average(v_left, v_right)
    transverse_roe = map(average, transverse_velocity(left), transverse_velocity(right))
    enthalpy = average((energy(left) + p_left) / density(left), (energy(right) + p_right) / density(right))
    c_roe = sqrt((gamma - 1) * (enthalpy - (v_roe^2 + sum(abs2, transverse_roe)) / 2))
    slowest, fastest = min(v_left - c_left, v_roe - c_roe), max(v_right + c_right, v_roe + c_roe)

    slowest >= 0 && return flux(equation, left)
    fastest <= 0 && return flux(equation, right)
    # Mass flux through the outer waves, in the frame of each wave.
    mass_left, mass_right = density(left) * (slowest - v_left), density(right) * (fastest - v_right)
    contact = (p_right - p_left + v_left * mass_left - v_right * mass_right) / (mass_left - mass_right)
    contact >= 0 && return behind_outer_wave(equation, left, v_left, p_left, mass_left, slowest, contact)
    return behind_outer_wave(equation, right, v_right, p_right, mass_right, fastest, contact)
end

# Flux between an outer wave and the contact, from the jump condition across the outer wave.
function behind_outer_wave(equation, u, v, p, mass, outer, contact)
    factor = mass / (outer - contact)
    specific_energy = energy(u) / density(u) + (contact - v) * (contact + p / mass)
    return flux(equation, u) + outer * (SVector(factor, factor * contact, (factor * transverse_velocity(u))..., factor * specific_energy) - u)
end

"""
    characteristics(equation, u)

Matrices that transform to the characteristic variables of the flux Jacobian at `u` and back. The
eigenvectors have a density component of one, so that the variables have the unit of a density.
"""
function characteristics(equation::Euler{1}, u)
    v, c = velocity(u), sound_speed(equation, u)
    enthalpy = (energy(u) + pressure(equation, u)) / density(u)
    b = (equation.gamma - 1) / c^2
    back = @SMatrix [1 1 1; v-c v v+c; enthalpy-v*c v^2/2 enthalpy+v*c]
    to = @SMatrix [(b*v^2/2+v/c)/2 -(b*v+1/c)/2 b/2
                   1-b*v^2/2 b*v -b
                   (b*v^2/2-v/c)/2 -(b*v-1/c)/2 b/2]
    return to, back
end

# The same in two dimensions, where the third variable carries the transverse velocity w.
function characteristics(equation::Euler{2}, u)
    v, w, c = velocity(u), u[3] / u[1], sound_speed(equation, u)
    enthalpy = (energy(u) + pressure(equation, u)) / density(u)
    b = (equation.gamma - 1) / c^2
    q = b * (v^2 + w^2) / 2
    back = @SMatrix [1 1 0 1; v-c v 0 v+c; w w 1 w; enthalpy-v*c (v^2+w^2)/2 w enthalpy+v*c]
    to = @SMatrix [(q+v/c)/2 -(b*v+1/c)/2 -b*w/2 b/2
                   1-q b*v b*w -b
                   -w 0 1 0
                   (q-v/c)/2 -(b*v-1/c)/2 -b*w/2 b/2]
    return to, back
end
