# Error against the exact solution at half the shock time, for three initial states that differ only
# in their mean, and once more with a fixed CFL number to show the time error.

include("record.jl")
using ShockCatch: Burgers, DGSEM, SineWave, advance!, coordinates, element_size, exact_solution,
                  max_error, shock_time, stable_step

const ELEMENTS = [16, 32, 64, 128, 256]
const TIME = 0.5            # in units of the shock time
const START_FRACTION = 0.25 # of the stable step, on the coarsest mesh
const FIXED_FRACTION = 0.5
const DISTANCE = 0.5        # from a sonic point, for the error away from them

# Points with u = 0. They rest, because the characteristics through them have speed zero.
function sonic_points(wave)
    abs(wave.mean) < wave.amplitude || return Float64[]
    offset = asin(wave.mean / wave.amplitude)
    return [-offset, pi + offset, 2pi - offset]
end

# The step falls like h^((p + 1) / 3), so that the third-order time error falls as fast as the
# error in space. For p = 1 that would exceed the stable step, hence at least like h.
matched_step(limit, p, n) = START_FRACTION * limit * (ELEMENTS[1] / n)^max(1, (p + 1) / 3)
fixed_step(limit, p, n) = FIXED_FRACTION * limit * ELEMENTS[1] / n

function final_error(wave, p, n, step_rule; refine = 1)
    dg = DGSEM(Burgers(), p, n)
    duration = TIME * shock_time(wave)
    coarsest_size = element_size(dg) * n / ELEMENTS[1]
    dt = step_rule(stable_step(dg.basis), p, n) * coarsest_size / (abs(wave.mean) + wave.amplitude)
    steps = refine * ceil(Int, duration / dt)
    u = advance!(wave.(coordinates(dg)), dg, duration; steps)
    exact(x) = exact_solution(wave, x, duration)
    away(x) = all(point -> abs(x - point) > DISTANCE, sonic_points(wave))
    return (; value = max_error(u, dg, exact), away = max_error(u, dg, exact; region = away), steps)
end

function series((study, mean, p))
    wave = SineWave(mean, 1)
    rule = study == "fixed CFL" ? fixed_step : matched_step
    runs = [final_error(wave, p, n, rule) for n in ELEMENTS]
    result = Dict{String,Any}("study" => study, "mean" => mean, "amplitude" => 1.0, "p" => p,
                              "elements" => ELEMENTS, "max_error" => getfield.(runs, :value),
                              "max_error_away_from_sonic_points" => getfield.(runs, :away), "steps" => getfield.(runs, :steps))
    if study == "matched step"
        halved = [final_error(wave, p, n, rule; refine = 2).value for n in ELEMENTS]
        result["change_when_step_halved"] = abs.(halved ./ result["max_error"] .- 1)
    end
    return result
end

cases = [[("matched step", mean, p) for mean in (2.0, 0.0, 0.3) for p in 1:5]; [("fixed CFL", 2.0, p) for p in 2:5]]
write_result(@__FILE__, "burgers_convergence.toml",
             Dict("time_in_shock_times" => TIME, "first_step_fraction_of_limit" => START_FRACTION,
                  "fixed_fraction_of_limit" => FIXED_FRACTION, "volume_form" => "weak",
                  "distance_from_sonic_points" => DISTANCE,
                  "error_points_per_element" => "6 (p + 1) + 1, equally spaced"),
             map_threads(series, cases))
