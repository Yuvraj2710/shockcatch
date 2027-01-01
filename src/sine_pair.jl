"""
    SinePair(mean, first, second, phase)

Initial state `mean + first * sin(x) + second * sin(2x + phase)` for Burgers' equation on [0, 2pi).
It has no symmetry, and its shocks form at different times and may merge.
"""
struct SinePair
    mean::Float64
    first::Float64
    second::Float64
    phase::Float64
end

(pair::SinePair)(x) = pair.mean + pair.first * sin(x) + pair.second * sin(2x + pair.phase)

slope(pair::SinePair, x) = pair.first * cos(x) + 2 * pair.second * cos(2x + pair.phase)
potential(pair::SinePair, x) =
    pair.mean * x - pair.first * cos(x) - pair.second / 2 * cos(2x + pair.phase)

"Time at which the characteristics first cross, to about six digits."
shock_time(pair::SinePair) = -1 / minimum(x -> slope(pair, x), range(0, 2pi, 10_001))

"""
    exact_solution(pair, x, t)

Entropy solution at any time t > 0. Among the characteristics that reach (x, t), the one starting at
the y that minimises `potential(y) + (x - y)^2 / (2t)` carries the solution (Hopf 1950, Lax 1957).
"""
function exact_solution(pair::SinePair, x, t)
    residual(y) = y + t * pair(y) - x
    spread = t * (abs(pair.first) + abs(pair.second))
    # Every minimum is an upward zero of the residual. Two zeros closer than the spacing can be
    # missed, but such a pair is never the lowest minimum unless a neighbouring one is just as good.
    starts = range(x - t * pair.mean - 1.01 * spread, x - t * pair.mean + 1.01 * spread, 400)
    foot, lowest = NaN, Inf
    for (left, right) in zip(starts, Iterators.drop(starts, 1))
        residual(left) <= 0 < residual(right) || continue
        y = bisect(residual, left, right)
        value = potential(pair, y) + (x - y)^2 / (2t)
        value < lowest && ((foot, lowest) = (y, value))
    end
    return pair(foot)
end

# Zero of f to the last digit, for f(lower) <= 0 < f(upper).
function bisect(f, lower, upper)
    while true
        middle = (lower + upper) / 2
        lower < middle < upper || return middle
        f(middle) <= 0 ? (lower = middle) : (upper = middle)
    end
end
