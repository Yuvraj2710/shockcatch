"""
    Vortex(; strength = 5, speed = 1, length = 20)

Isentropic vortex of Shu in a square domain with sides of the given length, carried along the diagonal
with the velocity (speed, speed). Far away density, pressure and temperature are one. The solution is
exact on the whole plane. In a periodic domain it is exact up to the perturbation that is left at the
edge, which falls like exp(-r^2 / 2) with the distance r.

With the usual speed of one there are lines on which a wave speed vanishes. With a speed above about
two there are none.
"""
struct Vortex
    strength::Float64
    speed::Float64
    length::Float64
end

Vortex(; strength = 5, speed = 1, length = 20) = Vortex(strength, speed, length)

"Density, both velocities and pressure of the vortex at time t. Its centre starts at the origin."
function primitive_solution(vortex::Vortex, equation::Euler2D, x, y, t)
    (; gamma) = equation
    (; speed) = vortex
    # Position relative to the nearest periodic image of the centre.
    nearest(s) = mod(s - speed * t + vortex.length / 2, vortex.length) - vortex.length / 2
    x, y = nearest(x), nearest(y)
    swirl = vortex.strength / 2pi * exp((1 - x^2 - y^2) / 2)
    temperature = 1 - (gamma - 1) / (2 * gamma) * swirl^2
    return temperature^(1 / (gamma - 1)), speed - swirl * y, speed + swirl * x, temperature^(gamma / (gamma - 1))
end

exact_solution(vortex::Vortex, equation::Euler2D, x, y, t) = conservative(equation, primitive_solution(vortex, equation, x, y, t)...)
