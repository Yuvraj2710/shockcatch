"""
    Euler(gamma = 1.4)

One-dimensional compressible Euler equations of an ideal gas. A state holds the density, the
momentum and the total energy, each per volume.
"""
struct Euler
    gamma::Float64
end

Euler() = Euler(1.4)

state_type(::Euler) = SVector{3,Float64}

"Conservative state for a given density, velocity and pressure."
conservative(equation::Euler, density, velocity, pressure) =
    SVector(density, density * velocity, pressure / (equation.gamma - 1) + density * velocity^2 / 2)

density(u) = u[1]
velocity(u) = u[2] / u[1]
pressure(equation::Euler, u) = (equation.gamma - 1) * (u[3] - u[2]^2 / (2 * u[1]))
sound_speed(equation::Euler, u) = sqrt(equation.gamma * pressure(equation, u) / density(u))

is_admissible(equation::Euler, u) = density(u) > 0 && pressure(equation, u) > 0

function flux(equation::Euler, u)
    v, p = velocity(u), pressure(equation, u)
    return SVector(u[2], u[2] * v + p, (u[3] + p) * v)
end

max_speed(equation::Euler, u) = abs(velocity(u)) + sound_speed(equation, u)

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
    enthalpy = average((left[3] + p_left) / density(left), (right[3] + p_right) / density(right))
    c_roe = sqrt((gamma - 1) * (enthalpy - v_roe^2 / 2))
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
    energy = u[3] / density(u) + (contact - v) * (contact + p / mass)
    return flux(equation, u) + outer * (SVector(factor, factor * contact, factor * energy) - u)
end

"""
    characteristics(equation, u)

Matrices that transform to the characteristic variables of the flux Jacobian at `u` and back. The
eigenvectors have a density component of one, so that the variables have the unit of a density.
"""
function characteristics(equation::Euler, u)
    v, c = velocity(u), sound_speed(equation, u)
    enthalpy = (u[3] + pressure(equation, u)) / density(u)
    b = (equation.gamma - 1) / c^2
    back = @SMatrix [1 1 1; v-c v v+c; enthalpy-v*c v^2/2 enthalpy+v*c]
    to = @SMatrix [(b*v^2/2+v/c)/2 -(b*v+1/c)/2 b/2
                   1-b*v^2/2 b*v -b
                   (b*v^2/2-v/c)/2 -(b*v-1/c)/2 b/2]
    return to, back
end
