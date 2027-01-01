# Test cases for the Euler equations and the measures taken from a run. States are given as density, velocity and pressure, gamma is 1.4.
#
# Sod: G. A. Sod, J. Comput. Phys. 27(1), 1-31, 1978. Data and end time as in Q. Chen, Z. Sun and
#   Y. Xing, arXiv:2307.06471, example 4.7.
# Lax: P. D. Lax, Comm. Pure Appl. Math. 7(1), 159-193, 1954. Data and end time as in the review of
#   troubled-cell indicators, arXiv:2309.11973, test problem 3.
# Shu-Osher: C.-W. Shu and S. Osher, J. Comput. Phys. 83(1), 32-78, 1989, example 8. Data as in
#   arXiv:2307.06471, example 4.9.

using ShockCatch: DGSEM, Euler, FixedStates, NoPositivity, Periodic, PositivityLimiter, RiemannProblem, Samples,
                  advance!, advance_adaptively!, conservative, coordinates, density, element_size, exact_solution, hllc,
                  interpolation_matrix, l1_error, local_lax_friedrichs, overshoot

const GAS = Euler()

struct Case{I,E,B}
    name::String
    domain::Tuple{Float64,Float64}
    end_time::Float64
    initial::I
    exact::E       # density as a function of position and time, or nothing
    boundary::B
end

"Jump in the middle of the domain from 0 to `width`. The run has to end before a wave reaches the ends."
function riemann_case(name, left, right; end_time, width = 1.0)
    problem = RiemannProblem(GAS, conservative(GAS, left...), conservative(GAS, right...), width / 2)
    exact_solution(problem, 0.0, end_time) == problem.left && exact_solution(problem, width, end_time) == problem.right ||
        error("the waves of $name reach the ends of the domain")
    return Case(name, (0.0, width), end_time, problem, (x, t) -> density(exact_solution(problem, x, t)),
                FixedStates(problem.left, problem.right))
end

density_wave(amplitude) =
    Case("density wave", (0.0, 2pi), 2.0, x -> conservative(GAS, 1 + amplitude * sin(x), 1.0, 1.0),
         (x, t) -> 1 + amplitude * sin(x - t), Periodic())

const SOD = riemann_case("Sod", (1.0, 0.0, 1.0), (0.125, 0.0, 0.1); end_time = 0.2)
const LAX = riemann_case("Lax", (0.445, 0.698, 3.528), (0.5, 0.0, 0.571); end_time = 0.1)

shu_osher_start(x) = x < -4 ? conservative(GAS, 3.857143, 2.629369, 10.333333) : conservative(GAS, 1 + 0.2sin(5x), 0.0, 1.0)
# The gas behind the shock moves faster than sound, so nothing reaches the left end. On the right the
# initial state is at rest until the shock arrives, which is after the end time.
const SHU_OSHER = Case("Shu-Osher", (-5.0, 5.0), 1.8, shu_osher_start, nothing, FixedStates(shu_osher_start(-5.0), shu_osher_start(5.0)))

"""
Initial nodal values. The points are moved towards the element centre by a negligible distance, so that
a jump on a face is seen from the correct side by both of its elements.
"""
function initial_state(case, dg)
    x = coordinates(dg)
    return [case.initial(x[i, e] - 1e-12 * element_size(dg) * dg.basis.nodes[i]) for i in axes(x, 1), e in axes(x, 2)]
end

midpoints((first, last), count) = [first + (last - first) * (i - 0.5) / count for i in 1:count]

"Values of the numerical solution at the points x, each taken from the element that contains it."
function density_at(rho, dg, x)
    h = element_size(dg)
    return map(x) do point
        position = (point - dg.domain[1]) / h
        e = clamp(ceil(Int, position), 1, dg.elements)
        only(interpolation_matrix(dg.basis, [2 * (position - e) + 1]) * rho[:, e])
    end
end

"Shu-Osher case with linear interpolation in the stored reference as its solution at the end time."
function with_reference(case, values)
    spacing = (case.domain[2] - case.domain[1]) / length(values)
    function reference(x, t)
        t == case.end_time || error("the reference is only known at the end time")
        position = (x - case.domain[1]) / spacing + 0.5
        i = clamp(floor(Int, position), 1, length(values) - 1)
        share = clamp(position - i, 0, 1)
        return (1 - share) * values[i] + share * values[i+1]
    end
    return Case(case.name, case.domain, case.end_time, case.initial, reference, case.boundary)
end

variation(values) = sum(abs(b - a) for (a, b) in zip(values, Iterators.drop(values, 1)))

"Density of the exact solution at the sample points, which are the same for all methods."
exact_density(case, p, n) = (samples = Samples(DGSEM(GAS, p, n; case.domain, case.boundary)); (samples, case.exact.(samples.x, case.end_time)))

"""
Run a case to its end and compare the density with `exact` at the sample points. The errors are NaN if
the run ended early.
"""
function run_case(case, method, p, n, (samples, exact); flux = hllc, positivity = NoPositivity(), fraction = FRACTION)
    dg = DGSEM(GAS, p, n; case.domain, case.boundary, numerical_flux = flux, capturing = method, positivity)
    u = initial_state(case, dg)
    run = advance_adaptively!(u, dg, case.end_time; fraction, growth_limit = GROWTH_LIMIT)
    finished = !run.blew_up && !run.inadmissible
    values = samples(density.(u))
    low, high = extrema(exact)
    return (; run.blew_up, run.inadmissible, run.steps, end_time = run.time, u,
              corrections = positivity isa NoPositivity ? 0 : positivity.corrections,
              error = finished ? l1_error(values, exact, samples) : NaN,
              overshoot = finished ? overshoot(values, low, high) : NaN,
              # Oscillations between the extremes of the solution do not count as overshoot, but add variation.
              excess_variation = finished ? (variation(values) - variation(exact)) / (high - low) : NaN)
end
