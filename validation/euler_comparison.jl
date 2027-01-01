# Compares the shock-capturing methods on the Euler equations, with the parameters chosen by
# euler_tuning.jl. None of the cases was used there.

include("record.jl")
include("shock_measures.jl")
include("euler_cases.jl")
using ShockCatch: flux, pressure, sound_speed, velocity, velocity_change

const CHOSEN = TOML.parsefile(joinpath(ROOT, "results", "euler_tuning.toml"))["settings"]["chosen"]
const METHODS = ["none", "limiter", "viscosity", "blending"]
const FLUXES = Dict("hllc" => hllc, "rusanov" => local_lax_friedrichs)
const REFERENCE = TOML.parsefile(joinpath(ROOT, "results", "shu_osher_reference.toml"))["settings"]["density"]
# With an even number of elements the jumps lie on faces, with an odd one inside an element.
const CASES = [(density_wave(0.5), [8, 16, 32, 64]), (SOD, [50, 51, 100, 200]), (LAX, [50, 51, 100, 200]),
               (with_reference(SHU_OSHER, REFERENCE), [100, 101, 200, 400])]
const COMMON = Dict("fraction_of_limit" => FRACTION, "growth_limit" => GROWTH_LIMIT, "volume_form" => "weak", "parameters" => CHOSEN)
method(name) = method_from(name, get(CHOSEN, name, nothing))
short(x) = round(x; sigdigits = 5)

function comparison_series((case, elements, name, flux, p, limited))
    runs = [run_case(case, method(name), p, n, references[(case.name, p, n)]; flux = FLUXES[flux],
                     positivity = limited ? PositivityLimiter() : NoPositivity()) for n in elements]
    column(key) = [getproperty(r, key) for r in runs]
    return Dict("case" => case.name, "method" => name, "flux" => flux, "p" => p, "positivity_limiter" => limited, "elements" => elements,
                "blew_up" => column(:blew_up), "inadmissible" => column(:inadmissible), "end_time" => short.(column(:end_time)),
                "steps" => column(:steps), "corrections" => column(:corrections), "l1_error" => short.(column(:error)),
                "overshoot" => short.(column(:overshoot)), "excess_variation" => short.(column(:excess_variation)))
end

definitions = Dict(
    "l1_error" => "integral of |density - exact| at the end time",
    "overshoot" => "largest excess of the density over the range of the exact solution, as a fraction of that range, 50 points per element",
    "excess_variation" => "total variation of the density minus that of the exact solution, over the range of the exact solution",
    "inadmissible" => "the run ended early because a node had a negative density or pressure",
    "corrections" => "elements changed by the positivity limiter, over all stages",
    "exact" => "exact solution, except for Shu-Osher, where it is the fine run in shu_osher_reference.toml")

degrees = 1:5
keys_needed = [(case, p, n) for (case, elements) in CASES for p in degrees for n in elements]
references = Dict(zip([(c.name, p, n) for (c, p, n) in keys_needed], map_threads(k -> exact_density(k...), keys_needed)))
runs = [(case, elements, name, flux, p, limited) for (case, elements) in reverse(CASES) for p in reverse(degrees)
        for name in METHODS for flux in ("hllc", "rusanov") for limited in (false, true)]
write_result(@__FILE__, "euler_comparison.toml", merge(COMMON, definitions), reverse(map_threads(comparison_series, runs)))

# A single shock that gets weaker. The density on both sides then differs little from its mean, which
# is where the modal sensors lost the shock for Burgers' equation.

function single_shock(ratio)
    gamma = GAS.gamma
    outer = (1.0, 0.0, 1.0)
    # Jump conditions for a shock that moves to the right into gas at rest.
    behind = (((gamma + 1) * ratio + gamma - 1) / ((gamma - 1) * ratio + gamma + 1), velocity_change(GAS, conservative(GAS, outer...), ratio), ratio)
    speed = behind[1] * behind[2] / (behind[1] - 1)
    return riemann_case("single shock", behind, outer; end_time = 0.35 / speed)
end

function weak_shock_series((ratio, name))
    case, p, n = single_shock(ratio), 4, 100
    run = run_case(case, method(name), p, n, exact_density(case, p, n); positivity = PositivityLimiter())
    return Dict("pressure_ratio" => ratio, "method" => name, "density_jump" => case.initial.left[1] - 1, "l1_error" => run.error,
                "overshoot" => run.overshoot, "excess_variation" => run.excess_variation, "corrections" => run.corrections)
end
write_result(@__FILE__, "euler_weak_shocks.toml",
             merge(COMMON, definitions, Dict("flux" => "hllc", "p" => 4, "elements" => 100, "positivity_limiter" => true,
                                             "right_state" => "density 1, velocity 0, pressure 1")),
             map_threads(weak_shock_series, [(ratio, name) for ratio in (1.01, 1.03, 1.1, 1.3, 2.0, 4.0, 10.0) for name in METHODS]))

# Solutions in full for the figure

function profile((case, name, n))
    p = 4
    run = run_case(case, method(name), p, n, references[(case.name, p, n)]; positivity = PositivityLimiter())
    return Dict("case" => case.name, "method" => name, "p" => p, "elements" => n, "corrections" => run.corrections,
                "profile" => round.(vec(density.(run.u)); sigdigits = 6))
end
write_result(@__FILE__, "euler_profiles.toml",
             merge(COMMON, Dict("flux" => "hllc", "positivity_limiter" => true, "profile" => "density at the nodes, element by element, at the end time")),
             map_threads(profile, [(case, name, elements[end-1]) for (case, elements) in CASES[2:end] for name in METHODS]))

# How much the result of the slope limiter depends on its constant. Run after the parameters were
# fixed, and not used to change them.

function constant_series(M)
    case, p, elements = last(CASES)[1], 3, [200, 400]
    runs = [run_case(case, SlopeLimiter(M), p, n, references[(case.name, p, n)]; positivity = PositivityLimiter()) for n in elements]
    return Dict("tvb_constant" => M, "elements" => elements, "l1_error" => [r.error for r in runs], "overshoot" => [r.overshoot for r in runs],
                "excess_variation" => [r.excess_variation for r in runs], "corrections" => [r.corrections for r in runs])
end
write_result(@__FILE__, "euler_limiter_constant.toml",
             merge(COMMON, definitions, Dict("case" => SHU_OSHER.name, "p" => 3, "flux" => "hllc", "positivity_limiter" => true)),
             map_threads(constant_series, [0.0, 2.0, 5.0, 10.0, 20.0, 50.0, 100.0, 200.0, 500.0]))

# For Sod the plain scheme settles on a jump at the position of the initial one. These are the means of
# an element on either side of it, close enough to lie before the next wave.

function standing_jump_series((name, flux_name, p, n))
    run = run_case(SOD, method(name), p, n, references[(SOD.name, p, n)]; flux = FLUXES[flux_name], positivity = PositivityLimiter())
    weights = DGSEM(GAS, p, n).basis.weights
    mean_at(x) = (e = ceil(Int, x * n); sum(weights[i] * run.u[i, e] for i in eachindex(weights)) / 2)
    left, right = mean_at(0.475), mean_at(0.535)
    through = flux(GAS, left)
    side(u) = Dict("density" => density(u), "velocity" => velocity(u), "pressure" => pressure(GAS, u),
                   "mach" => velocity(u) / sound_speed(GAS, u), "entropy" => pressure(GAS, u) / density(u)^GAS.gamma)
    return Dict("method" => name, "flux" => flux_name, "p" => p, "elements" => n, "l1_error" => run.error, "left" => side(left), "right" => side(right),
                "flux_difference" => maximum(abs, flux(GAS, right) - through) / maximum(abs, through))
end
write_result(@__FILE__, "euler_standing_jump.toml",
             merge(COMMON, Dict("case" => SOD.name, "positivity_limiter" => true, "positions" => [0.475, 0.535],
                                "entropy" => "pressure over density^gamma, constant along the path of the gas except in a shock, where it grows",
                                "flux_difference" => "largest component of the difference of the fluxes on both sides, over the largest component on the left")),
             map_threads(standing_jump_series, [(name, flux_name, p, n) for name in ("none", "blending") for flux_name in ("hllc", "rusanov") for p in 1:5 for n in (50, 100, 200)]))
