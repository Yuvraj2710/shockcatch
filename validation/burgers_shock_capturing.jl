# Compares the shock-capturing methods on Burgers' equation, with the parameters chosen by
# burgers_tuning.jl. None of the initial states was used there.

include("record.jl")
include("shock_measures.jl")
using ShockCatch: SineWave, affected_width, integral, l1_error, max_error, modal_matrix, overshoot

const CHOSEN = TOML.parsefile(joinpath(ROOT, "results", "burgers_tuning.toml"))["settings"]["chosen"]
const METHODS = ["none", "limiter", "viscosity", "blending"]
parameters(name) = get(CHOSEN, name, Dict{String,Any}())
method(name) = method_from(name, parameters(name))

mean_of(x) = sum(x) / length(x)
shock_position(wave, time) = pi + wave.mean * time * shock_time(wave)

"Values of the exact solution on the left and right side of the shock."
function shock_sides(wave, time)
    x, t = shock_position(wave, time), time * shock_time(wave)
    return exact_solution(wave, x - 1e-9, t), exact_solution(wave, x + 1e-9, t)
end

const COMMON = Dict("fraction_of_limit" => FRACTION, "growth_limit" => GROWTH_LIMIT, "volume_form" => "weak", "parameters" => CHOSEN)

# Past the shock

const TIMES = 1.25:0.25:3  # in units of the shock time
const ELEMENTS = [16, 32, 33, 64, 128]

function past_shock(wave, name, p, n)
    samples, exact = reference(wave, p, n, TIMES)
    start = wave.(coordinates(DGSEM(Burgers(), p, n)))
    errors, overshoots, widths, disturbed = Float64[], Float64[], Float64[], Float64[]
    drift = NaN
    outcome = visit(wave, method(name), p, n, TIMES) do i, u, dg
        values = samples(u)
        left, right = shock_sides(wave, TIMES[i])
        h, shock = element_size(dg), shock_position(wave, TIMES[i])
        push!(errors, l1_error(values, exact[i], samples))
        push!(overshoots, overshoot(values, extrema(exact[i])...))
        push!(widths, affected_width(values, exact[i], samples, shock, 0.1 * (left - right)) / h)
        push!(disturbed, affected_width(values, exact[i], samples, shock, 0.01 * (left - right)) / h)
        drift = abs(integral(u, dg) - integral(start, dg)) / integral(abs.(start), dg)
    end
    finished = isinf(outcome.blow_up_time)
    return (; outcome.blow_up_time, outcome.steps, drift, error = finished ? mean_of(errors) : NaN,
              overshoot = finished ? maximum(overshoots) : NaN, width = finished ? mean_of(widths) : NaN,
              disturbed = finished ? mean_of(disturbed) : NaN)
end

function past_shock_series((mean, amplitude, name, p, elements))
    runs = [past_shock(SineWave(mean, amplitude), name, p, n) for n in elements]
    column(key) = [getproperty(r, key) for r in runs]
    return Dict("mean" => mean, "amplitude" => amplitude, "method" => name, "p" => p, "elements" => elements,
                "blow_up_time" => column(:blow_up_time), "l1_error" => column(:error), "overshoot" => column(:overshoot),
                "shock_width" => column(:width), "disturbed_width" => column(:disturbed),
                "relative_drift" => column(:drift), "steps" => column(:steps))
end

definitions = Dict(
    "times_in_shock_times" => collect(TIMES),
    "blow_up_time" => "in shock times, inf if the run reached the end",
    "l1_error" => "integral of |u - exact|, mean over the times",
    "overshoot" => "largest excess over the range of the exact solution at the same time, as a fraction of that range, largest over the times, 50 points per element",
    "shock_width" => "distance in elements between the outermost points with an error above 10 percent of the jump, mean over the times",
    "disturbed_width" => "the same for 1 percent of the jump",
    "relative_drift" => "change of the integral of u over the initial integral of |u|")

cases = [(mean, 1.0, name, p, ELEMENTS) for mean in (2.0, 0.0, 0.3) for name in METHODS for p in 1:7]
write_result(@__FILE__, "burgers_shock_capturing.toml", merge(COMMON, definitions), map_threads(past_shock_series, cases))

# Order of accuracy

const ORDER_TIMES = [0.5, 1.5]
const ORDER_ELEMENTS = [16, 32, 64, 128, 256]
const DISTANCE = 0.5

function order_errors(name, p, n)
    wave = SineWave(2, 1)
    errors = Float64[]
    # The step shrinks fast enough for the time error to fall at the rate of the space error.
    fraction = FRACTION * (ORDER_ELEMENTS[1] / n)^max(0, (p + 1) / 3 - 1)
    visit(wave, method(name), p, n, ORDER_TIMES; fraction) do i, u, dg
        time = ORDER_TIMES[i]
        from_shock(x) = abs(mod(x - shock_position(wave, time) + pi, 2pi) - pi)
        region = time < 1 ? Returns(true) : x -> from_shock(x) > DISTANCE
        push!(errors, max_error(u, dg, x -> exact_solution(wave, x, time * shock_time(wave)); region))
    end
    return errors
end

function order_series((name, p))
    errors = [order_errors(name, p, n) for n in ORDER_ELEMENTS]
    before, after = first.(errors), last.(errors)
    orders(e) = [log2(e[i] / e[i+1]) for i in 1:length(e)-1]
    return Dict("method" => name, "p" => p, "elements" => ORDER_ELEMENTS, "error_before" => before, "error_after" => after,
                "order_before" => orders(before), "order_after" => orders(after))
end

write_result(@__FILE__, "burgers_shock_capturing_order.toml",
             merge(COMMON, Dict("mean" => 2.0, "amplitude" => 1.0, "times_in_shock_times" => ORDER_TIMES,
                                "distance_from_shock" => DISTANCE,
                                "fraction_of_limit" => "$FRACTION on 16 elements, then shrinking so that dt ~ h^max(1, (p + 1) / 3)",
                                "error_before" => "largest error in the whole domain at the first time",
                                "error_after" => "largest error farther than distance_from_shock from the shock at the second time")),
             map_threads(order_series, [(name, p) for p in 1:5 for name in METHODS]))

# Where the assumptions of a method stop holding. The modal sensors compare with the energy of the
# whole solution, mean included, and the constant of the limiter has the unit of a second derivative.

stress = [[(mean, 1.0, name, 4, [32]) for mean in (2.0, 5.0, 10.0, 20.0, 50.0) for name in METHODS];
          [(2 * amplitude, amplitude, name, 4, [32]) for amplitude in (0.01, 0.1, 10.0) for name in METHODS]]
write_result(@__FILE__, "burgers_shock_capturing_stress.toml", merge(COMMON, definitions), map_threads(past_shock_series, stress))

# The shock of sin(x) rests at pi. On 33 elements that is the centre of an element, where the
# solution is odd, so every other Legendre mode vanishes. A shifted mesh has no such symmetry.

function symmetry_series((name, p, shift))
    wave, n, times = SineWave(0, 1), 33, [1.1, 3.0]
    samples, exact = reference(wave, p, n, times; shift)
    shares, overshoots = Float64[], Float64[]
    outcome = visit(wave, method(name), p, n, times; shift) do i, u, dg
        push!(overshoots, overshoot(samples(u), extrema(exact[i])...))
        i == 1 || return
        x = coordinates(dg)
        element = findfirst(e -> x[1, e] < pi < x[end, e], 1:n)
        energies = (modal_matrix(dg.basis) * u[:, element]) .^ 2
        append!(shares, log10.(energies[end-1:end] ./ sum(energies)))
    end
    return Dict("method" => name, "p" => p, "shift" => shift, "blow_up_time" => outcome.blow_up_time,
                "share_second_highest" => shares[1], "share_highest" => shares[2],
                "overshoot" => length(overshoots) == 2 ? maximum(overshoots) : NaN)
end
write_result(@__FILE__, "burgers_shock_capturing_symmetry.toml",
             merge(COMMON, Dict("mean" => 0.0, "amplitude" => 1.0, "elements" => 33, "times_in_shock_times" => [1.1, 3.0],
                                "shift" => "of the mesh, in elements",
                                "share_highest" => "log10 of the share of the highest Legendre mode in the energy of the element with the shock, at the first time",
                                "share_second_highest" => "the same for the second highest mode",
                                "overshoot" => definitions["overshoot"])),
             map_threads(symmetry_series, [(name, p, shift) for name in METHODS for shift in (0.0, 0.25) for p in 2:7]))

# One state in full for the figure

const PROFILE_TIME = 1.5
function profile((mean, name))
    wave, p, n = SineWave(mean, 1), 4, 32
    nodal = Float64[]
    outcome = visit((i, u, dg) -> append!(nodal, u), wave, method(name), p, n, [PROFILE_TIME])
    return Dict("mean" => mean, "amplitude" => 1.0, "method" => name, "p" => p, "elements" => n,
                "blow_up_time" => outcome.blow_up_time, "profile" => round.(nodal; sigdigits = 7))
end
write_result(@__FILE__, "burgers_shock_capturing_profiles.toml",
             merge(COMMON, Dict("time_in_shock_times" => PROFILE_TIME, "profile" => "nodal values, element by element")),
             map_threads(profile, [(mean, name) for mean in (2.0, 0.3) for name in METHODS]))
