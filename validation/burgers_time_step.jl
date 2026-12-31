# Largest stable step from the eigenvalues of the linearised operator, and the largest step that
# short runs of Burgers' equation tolerate.

include("record.jl")
using ShockCatch: Burgers, DGSEM, LobattoBasis, SineWave, advance!, coordinates, element_size,
                  exact_solution, max_error, shock_time, stable_step

const ELEMENTS = [128, 256]
const TIME = 0.5          # in units of the shock time
const BOUND = 1.0         # on the error, equal to the amplitude of the wave
const WAVE = SineWave(2, 1)
const TOP_SPEED = 3.0

# This asks for stability and not for accuracy. For p >= 4 the time error dominates well below the
# stable step, which the runs with a fixed CFL number in burgers_convergence.jl show.
function tolerated_step(p, n)
    dg = DGSEM(Burgers(), p, n)
    duration = TIME * shock_time(WAVE)
    error_with(steps) = max_error(advance!(WAVE.(coordinates(dg)), dg, duration; steps), dg,
                                  x -> exact_solution(WAVE, x, duration))
    number(steps) = TOP_SPEED * duration / steps / element_size(dg)
    steps_at(fraction) = ceil(Int, TOP_SPEED * duration / (fraction * stable_step(dg.basis) * element_size(dg)))
    good, bad = steps_at(0.5), steps_at(3)
    error_with(good) <= BOUND && !(error_with(bad) <= BOUND) || error("the limit is not between the two starting steps")
    while good - bad > 1
        middle = (good + bad) ÷ 2
        # Written so that NaN counts as unstable.
        error_with(middle) <= BOUND ? (good = middle) : (bad = middle)
    end
    return number(good)
end

function series(p)
    return Dict("p" => p, "linear_limit" => stable_step(LobattoBasis(p)), "elements" => ELEMENTS,
                "burgers_limit" => [tolerated_step(p, n) for n in ELEMENTS])
end

write_result(@__FILE__, "burgers_time_step.toml",
             Dict("time_in_shock_times" => TIME, "stable_if_max_error_below" => BOUND,
                  "mean" => WAVE.mean, "amplitude" => WAVE.amplitude, "volume_form" => "weak",
                  "definition" => "largest wave speed times step over element size"),
             map_threads(series, 1:7))
