# What the scheme needs to know about an equation. These are the answers for a scalar one.
state_type(equation) = Float64
is_admissible(equation, u) = true
characteristics(equation, u) = (1.0, 1.0)
# The sum of the largest wave speeds in all directions limits the time step.
speed_sum(equation, u) = max_speed(equation, u)

"Burgers' equation, u_t + (u^2 / 2)_x = 0."
struct Burgers end

flux(::Burgers, u) = u^2 / 2
max_speed(::Burgers, u) = abs(u)

"Linear advection, u_t + speed * u_x = 0. It is Burgers' equation linearised about a constant."
struct Advection
    speed::Float64
end

flux(equation::Advection, u) = equation.speed * u
max_speed(equation::Advection, u) = abs(equation.speed)

"""
    local_lax_friedrichs(equation, left, right)

Local Lax-Friedrichs (Rusanov) flux. Its dissipation vanishes where the wave speeds on both sides
do, which for Burgers' equation is at a sonic point, u = 0.
"""
function local_lax_friedrichs(equation, left, right)
    speed = max(max_speed(equation, left), max_speed(equation, right))
    return (flux(equation, left) + flux(equation, right)) / 2 - speed * (right - left) / 2
end

"Arithmetic mean of the two fluxes. In `FluxDifferencing` it gives the standard strong form."
central_flux(equation, a, b) = (flux(equation, a) + flux(equation, b)) / 2

"""
    energy_conserving_flux(Burgers(), a, b)

Two-point flux with (b - a) * flux = (b^3 - a^3) / 6, for which the volume terms neither create nor
destroy the discrete energy, the integral of u^2 / 2. In `FluxDifferencing` it gives the split form.
"""
energy_conserving_flux(::Burgers, a, b) = (a^2 + a * b + b^2) / 6
