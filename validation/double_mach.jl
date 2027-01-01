# Double Mach reflection: a shock of Mach 10 runs over a wall at an angle of 60 degrees.
#
# P. Woodward and P. Colella, J. Comput. Phys. 54, 115-173, 1984. States, boundaries and the domain
# of height 2 as in S. Hennemann et al., arXiv:2008.12044, section 7.4. The usual height of 1 lets a
# disturbance from the upper boundary reach the region of interest, see F. Kemm, arXiv:1404.6510.

using ShockCatch: DGSEM2D, Euler2D, Joined, PositivityLimiter, NoPositivity, Prescribed, Wall, advance_adaptively!, conservative,
                  coordinates, density, flux, hllc, interpolate, local_lax_friedrichs, max_speed_any_direction, pressure

const GAS2D = Euler2D()
const WALL_START = 1 / 6
const MACH_END_TIME = 0.2
const DOMAIN = (4, 2)
const AHEAD = conservative(GAS2D, 1.4, 0.0, 0.0, 1.0)
const BEHIND = conservative(GAS2D, 8.0, 8.25 * cospi(1 / 6), -8.25 * sinpi(1 / 6), 116.5)

# The published states are checked against the jump conditions of a shock that moves with speed 10
# along its normal, for a speed of sound of 1 ahead of it.
let along_normal(density, speed, pressure) = conservative(GAS2D, density, speed, 0.0, pressure)
    left, right = along_normal(8.0, 8.25, 116.5), along_normal(1.4, 0.0, 1.0)
    flux(GAS2D, left) - flux(GAS2D, right) ≈ 10 * (left - right) || error("the states do not belong to a shock of Mach 10")
end

shock_position(y, t) = WALL_START + (y + 20t) / sqrt(3)
"The shock without the wall. The solution agrees with it where the reflected waves have not arrived."
incident_shock(x, y, t) = x < shock_position(y, t) ? BEHIND : AHEAD

const MACH_BOUNDARIES = ((Prescribed(incident_shock), Prescribed(incident_shock)),
                         (Joined(WALL_START, Prescribed(incident_shock), Wall()), Prescribed(incident_shock)))

"Scheme with `n` elements on a length of one, and the initial state."
function double_mach(method, p, n; flux = hllc, positivity = PositivityLimiter())
    dg = DGSEM2D(GAS2D, p, DOMAIN .* n; size = 1 / n, boundaries = MACH_BOUNDARIES, numerical_flux = flux, capturing = method, positivity)
    return dg, [incident_shock(x, y, 0.0) for (x, y) in coordinates(dg)]
end

# Region shown in the literature. The errors are measured there.
const WINDOW = (3, 1)
# Above this height the reflected waves have not arrived at the end time, so the exact solution is known.
const UNDISTURBED_ABOVE = 0.7
# All runs are compared on the same points, this many on a length of one in each direction.
const SAMPLES_PER_UNIT = 192

"Density at evenly spaced points, as a matrix with the indices of x and y."
function sampled_density(u, dg)
    m, remainder = divrem(SAMPLES_PER_UNIT, round(Int, 1 / dg.size))
    remainder == 0 || error("the sample points do not match the elements")
    values = interpolate(density.(u), dg, [(2i - 1) / m - 1 for i in 1:m])
    return reshape(permutedims(values, (1, 3, 2, 4)), m * dg.elements[1], m * dg.elements[2])
end

sample_position(i) = (i - 0.5) / SAMPLES_PER_UNIT
window_range(from, to) = round(Int, from * SAMPLES_PER_UNIT)+1:round(Int, to * SAMPLES_PER_UNIT)

"Integral of the difference to the reference over the window."
window_error(rho, reference) =
    sum(abs(rho[i, j] - reference[i, j]) for i in window_range(0, WINDOW[1]), j in window_range(0, WINDOW[2])) / SAMPLES_PER_UNIT^2

"Largest excess over the range of the exact solution around the incident shock, as a fraction of that range."
function incident_overshoot(rho)
    low, high = density(AHEAD), density(BEHIND)
    values = view(rho, window_range(0, WINDOW[1]), window_range(UNDISTURBED_ABOVE, WINDOW[2]))
    return max(maximum(values) - high, low - minimum(values), 0) / (high - low)
end

"Where the front of the shock meets the wall: the last point of the lowest row with twice the density ahead."
front_at_wall(rho) = sample_position(findlast(>(2 * density(AHEAD)), view(rho, :, 1)))
