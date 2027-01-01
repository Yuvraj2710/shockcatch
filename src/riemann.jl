"""
    RiemannProblem(equation, left, right, position)

Two constant states that meet at `position` at time zero. Solved exactly by finding the pressure
between the two outer waves, as described for example by Toro, Riemann Solvers and Numerical Methods
for Fluid Dynamics, chapter 4. States that would leave a vacuum are rejected.
"""
struct RiemannProblem
    equation::Euler
    left::SVector{3,Float64}
    right::SVector{3,Float64}
    position::Float64
    star_pressure::Float64
    star_velocity::Float64
end

function RiemannProblem(equation::Euler, left, right, position = 0.0)
    c_left, c_right = sound_speed(equation, left), sound_speed(equation, right)
    opening = velocity(right) - velocity(left)
    opening < 2 * (c_left + c_right) / (equation.gamma - 1) || throw(ArgumentError("these states leave a vacuum"))
    excess(p) = velocity_change(equation, left, p) + velocity_change(equation, right, p) + opening
    upper = max(pressure(equation, left), pressure(equation, right))
    while excess(upper) <= 0
        upper *= 2
    end
    p = bisect(excess, 0.0, upper)
    v = (velocity(left) + velocity(right) + velocity_change(equation, right, p) - velocity_change(equation, left, p)) / 2
    return RiemannProblem(equation, left, right, position, p, v)
end

(problem::RiemannProblem)(x) = x <= problem.position ? problem.left : problem.right

# Change of the velocity across the outer wave next to `u` if the pressure behind it is p: from the
# jump conditions for a shock, from constant entropy for a rarefaction.
function velocity_change(equation, u, p)
    (; gamma) = equation
    p_outer, c = pressure(equation, u), sound_speed(equation, u)
    p > p_outer && return (p - p_outer) * sqrt(2 / density(u) / ((gamma + 1) * p + (gamma - 1) * p_outer))
    return 2c / (gamma - 1) * ((p / p_outer)^((gamma - 1) / (2gamma)) - 1)
end

"Conservative state at position x and time t > 0."
function exact_solution(problem::RiemannProblem, x, t)
    (; equation, star_pressure, star_velocity) = problem
    speed = (x - problem.position) / t
    speed <= star_velocity && return left_of_contact(equation, problem.left, star_pressure, star_velocity, speed)
    # The right side is a left side seen in a mirror.
    mirror(u) = SVector(u[1], -u[2], u[3])
    return mirror(left_of_contact(equation, mirror(problem.right), star_pressure, -star_velocity, -speed))
end

# Solution at x / t = speed, which is at most the speed v of the contact. p is the pressure there.
function left_of_contact(equation, u, p, v, speed)
    (; gamma) = equation
    rho, v_outer, p_outer, c = density(u), velocity(u), pressure(equation, u), sound_speed(equation, u)
    ratio = p / p_outer
    if ratio > 1
        shock = v_outer - c * sqrt(((gamma + 1) * ratio + gamma - 1) / (2gamma))
        speed <= shock && return u
        return conservative(equation, rho * ((gamma + 1) * ratio + gamma - 1) / ((gamma - 1) * ratio + gamma + 1), v, p)
    end
    speed <= v_outer - c && return u
    c_star = c * ratio^((gamma - 1) / (2gamma))
    speed >= v - c_star && return conservative(equation, rho * ratio^(1 / gamma), v, p)
    # Inside the rarefaction, where speed = v - c and v + 2c / (gamma - 1) is constant.
    c_inside = (2c + (gamma - 1) * (v_outer - speed)) / (gamma + 1)
    return conservative(equation, rho * (c_inside / c)^(2 / (gamma - 1)), speed + c_inside, p_outer * (c_inside / c)^(2gamma / (gamma - 1)))
end
