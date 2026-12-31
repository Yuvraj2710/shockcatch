"""
    stable_step(basis)

Largest stable a * dt / h of SSP-RK3 for linear advection with speed a and the upwind flux on
elements of size h. Burgers' equation linearised about a constant state is the same problem.

On an infinite uniform mesh the operator splits into one small matrix per phase shift between
neighbouring elements, so the eigenvalues are cheap and accurate.
"""
function stable_step(basis::LobattoBasis)
    eigenvalues = advection_spectrum(basis)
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

function advection_spectrum(basis::LobattoBasis; phases = 360)
    inflow = 2 / basis.weights[1]
    interior = complex(-2 * basis.derivative)
    interior[1, 1] -= inflow
    spectrum = ComplexF64[]
    # Conjugate phases have conjugate eigenvalues, so half the circle is enough.
    for phase in range(0, pi, phases)
        A = copy(interior)
        A[1, end] += inflow * cis(-phase)
        append!(spectrum, eigvals(A))
    end
    return spectrum
end
