# Errors for the isentropic vortex in two dimensions.
#
# C.-W. Shu, in Advanced Numerical Approximation of Nonlinear Hyperbolic Equations, Lecture Notes in
# Mathematics 1697, 325-432, 1998. Definition as in arXiv:2504.06889, section 4, with a moving centre.

include("record.jl")
include("shock_measures.jl")
using ShockCatch: DGSEM2D, Euler2D, Periodic, Prescribed, Vortex, density, hllc, integral, interpolate, local_lax_friedrichs, primitive_solution
using ShockCatch: exact_solution as exact_state

const GAS2D = Euler2D()
const CHOSEN = TOML.parsefile(joinpath(ROOT, "results", "euler_tuning.toml"))["settings"]["chosen"]
const FLUXES = Dict("hllc" => hllc, "rusanov" => local_lax_friedrichs)
const END_TIME = 0.5
const SIDE = 10.0
const POINTS = 9   # per direction in each element, where the error is taken
method(name) = method_from(name, get(CHOSEN, name, nothing))

start(vortex, dg) = [exact_state(vortex, GAS2D, x, y, 0.0) for (x, y) in coordinates(dg)]

# Mean and largest error of the density. The mean is the root of the mean square.
function density_errors(u, dg, vortex, time)
    s = range(-1, 1, POINTS)
    exact = [primitive_solution(vortex, GAS2D, x, y, time)[1] for (x, y) in coordinates(dg, s)]
    difference = interpolate(density.(u), dg, s) - exact
    return sqrt(sum(abs2, difference) / length(difference)), maximum(abs, difference)
end

# The step falls faster than h where that is needed to keep the error in time below the one in space.
step_fraction(p, n) = 0.3 * (20 / n)^max(0, (p + 1) / 3 - 1)

function errors((name, flux, speed, p, n))
    vortex = Vortex(; speed)
    exact = Prescribed((x, y, t) -> exact_state(vortex, GAS2D, x, y, t))
    dg = DGSEM2D(GAS2D, p, (n, n); corner = (-SIDE / 2, -SIDE / 2), size = SIDE / n, numerical_flux = FLUXES[flux],
                 capturing = method(name), boundaries = ((exact, exact), (exact, exact)))
    u = start(vortex, dg)
    run = advance_adaptively!(u, dg, END_TIME; fraction = step_fraction(p, n))
    run.blew_up || run.inadmissible ? error("the run with $name, $flux, p = $p on $n elements failed") : nothing
    return density_errors(u, dg, vortex, END_TIME)
end

# One period in the periodic domain of Shu, for the conservation and for the error after a long time.
function period_series(name)
    vortex, p, n = Vortex(), 3, 40
    dg = DGSEM2D(GAS2D, p, (n, n); corner = (-10, -10), size = vortex.length / n, numerical_flux = hllc, capturing = method(name))
    u = start(vortex, dg)
    before = integral(u, dg)
    run = advance_adaptively!(u, dg, vortex.length / vortex.speed; fraction = FRACTION)
    mean, largest = density_errors(u, dg, vortex, run.time)
    return Dict("study" => "one period", "method" => name, "flux" => "hllc", "speed" => vortex.speed, "p" => p, "elements" => n, "steps" => run.steps,
                "finished" => !run.blew_up && !run.inadmissible, "mean_error" => mean, "max_error" => largest,
                "relative_drift" => maximum(abs.(integral(u, dg) - before) ./ before))
end

meshes(p) = p <= 3 ? [20, 40, 80, 160] : [20, 40, 80]
families = [[("none", flux, speed, p) for flux in ("hllc", "rusanov") for speed in (1, 3) for p in 1:5];
            [(name, "hllc", 1, p) for name in ("limiter", "viscosity", "blending") for p in 1:5]]
runs = [(family..., n) for family in families for n in meshes(last(family))]
# The long runs first, so that no thread is left with one at the end.
order = sortperm(runs; by = r -> -(r[4] + 1)^3 * r[5]^3 * (r[5] / 20)^max(0, (r[4] + 1) / 3 - 1))
measured = Dict(zip(runs[order], map_threads(errors, runs[order])))
series = map(families) do family
    name, flux, speed, p = family
    found = [measured[(family..., n)] for n in meshes(p)]
    return Dict("study" => "convergence", "method" => name, "flux" => flux, "speed" => speed, "p" => p, "elements" => meshes(p),
                "mean_error" => first.(found), "max_error" => last.(found))
end
settings = Dict("end_time" => END_TIME, "domain" => "square with sides of $SIDE around the start of the vortex, exact solution as the state outside. For one period the periodic square with sides of 20",
                "strength" => Vortex().strength, "parameters" => CHOSEN, "step_fraction" => "0.3 * (20 / n)^((p + 1) / 3 - 1), at most 0.3, of the largest stable step",
                "mean_error" => "root of the mean square error of the density, on $POINTS by $POINTS points per element", "max_error" => "largest error at the same points",
                "elements" => "per direction")
write_result(@__FILE__, "vortex_convergence.toml", settings, [series; map_threads(period_series, ["none", "limiter", "viscosity", "blending"])])
for s in series
    e = s["mean_error"]
    println(rpad(s["method"], 10), rpad(s["flux"], 8), s["speed"], " p=", s["p"], "  ", round.(e; sigdigits = 3), "  orders ", round.(log2.(e[1:end-1] ./ e[2:end]); digits = 2))
end
