# Largest stable steps of SSP-RK3, from the eigenvalues of the linear problems. On an infinite
# uniform mesh the operator splits into one small matrix per phase shift between neighbouring
# elements, so the eigenvalues are cheap and accurate. All matrices are for elements of size one.

"""
    stable_step(basis; low_order_share = 0)

Largest stable a * dt / h for linear advection with speed a and the upwind flux on elements of size
h. Burgers' equation linearised about a constant state is the same problem. `low_order_share` is the
constant share of the finite volume scheme of `SubcellBlending`.
"""
stable_step(basis::LobattoBasis; low_order_share = 0) =
    largest_stable_scale(advection_spectrum(basis; low_order_share))

"""
    stable_viscous_step(basis)

Largest stable ε * dt / h^2 for diffusion with a constant viscosity ε, as added by `ModalViscosity`.
"""
stable_viscous_step(basis::LobattoBasis) = largest_stable_scale(diffusion_spectrum(basis))

function largest_stable_scale(eigenvalues)
    stable(step) = all(z -> amplification(step * z) <= 1 + 1e-10, eigenvalues)
    lower, upper = 0.0, 2.0
    while upper - lower > 1e-8
        middle = (lower + upper) / 2
        stable(middle) ? (lower = middle) : (upper = middle)
    end
    return lower
end

# Modulus of the stability function of any three-stage, third-order Runge-Kutta method.
amplification(z) = abs(1 + z + z^2 / 2 + z^3 / 6)

# Conjugate phases have conjugate eigenvalues, so half the circle is enough.
spectrum(operator, phases) = reduce(vcat, [eigvals(operator(phase)) for phase in range(0, pi, phases)])

function advection_spectrum(basis::LobattoBasis; low_order_share = 0, phases = 360)
    w = basis.weights
    inflow = 2 / w[1]
    high_order = -2 * basis.derivative
    high_order[1, 1] -= inflow
    low_order = [i == j ? -2 / w[i] : i == j + 1 ? 2 / w[i] : 0.0 for i in eachindex(w), j in eachindex(w)]
    interior = complex((1 - low_order_share) * high_order + low_order_share * low_order)
    return spectrum(phases) do phase
        A = copy(interior)
        A[1, end] += inflow * cis(-phase)
        A
    end
end

function diffusion_spectrum(basis::LobattoBasis; phases = 360)
    w = basis.weights
    return spectrum(phases) do phase
        G = complex(2 * basis.derivative)
        G[1, 1] += 1 / w[1]
        G[1, end] -= cis(-phase) / w[1]
        G[end, end] -= 1 / w[end]
        G[end, 1] += cis(phase) / w[end]
        G * G
    end
end

"""
    step_limit(dg)

Function that returns an estimate of the largest stable step for a solution `u` of `dg`.

In two dimensions each eigenvalue is the sum of one for each direction. The limits of one dimension hold
for the sum of both wave speeds, and for twice the viscosity.
"""
step_limit(dg) = positive_step_limit(dg, step_limit(dg, dg.capturing), dg.positivity)

positive_step_limit(dg, limit, ::NoPositivity) = limit

# Half the returned step satisfies the condition under which the element means stay admissible.
function positive_step_limit(dg, limit, ::PositivityLimiter)
    bound = dg.basis.weights[1] * element_size(dg)
    return u -> min(limit(u), bound / largest_speed(u, dg))
end

directions(dg) = 1
directions(dg::DGSEM2D) = 2
largest_speed(u, dg) = maximum(v -> speed_sum(dg.equation, v), u)

function step_limit(dg, ::NoCapturing)
    limit = stable_step(dg.basis) * element_size(dg)
    return u -> limit / largest_speed(u, dg)
end

# The limiter keeps the total variation of the means from growing if dt / h times the sum of the two
# Lipschitz constants of the flux is at most 1 / 2. With the local Lax-Friedrichs flux each constant
# can reach a, so a * dt / h <= 1 / 4 is enough. Half the returned step satisfies it for every p.
function step_limit(dg, ::SlopeLimiter)
    limit = min(stable_step(dg.basis), 1 / 2) * element_size(dg)
    return u -> limit / largest_speed(u, dg)
end

function step_limit(dg, method::SubcellBlending)
    shares = range(0, method.largest, 11)
    limit = minimum(share -> stable_step(dg.basis; low_order_share = share), shares) * element_size(dg)
    return u -> limit / largest_speed(u, dg)
end

# The reciprocal limits are added. The viscosity is that of `u`, and can grow within the step.
function step_limit(dg, method::ModalViscosity)
    h = element_size(dg)
    advective, viscous = stable_step(dg.basis) * h, stable_viscous_step(dg.basis) * h^2
    viscosity = zeros(dg.elements)
    return function (u)
        element_viscosity!(viscosity, u, dg, method)
        return 1 / (largest_speed(u, dg) / advective + directions(dg) * maximum(viscosity) / viscous)
    end
end
