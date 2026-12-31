"""
    SineWave(mean, amplitude)

Initial state `mean + amplitude * sin(x)` for Burgers' equation on [0, 2pi). In the frame moving
with the mean it is odd about x = pi, so the shock forms there and never leaves.
"""
struct SineWave
    mean::Float64
    amplitude::Float64
end

(wave::SineWave)(x) = wave.mean + wave.amplitude * sin(x)

"Time at which the characteristics first cross."
shock_time(wave::SineWave) = 1 / wave.amplitude

"""
    exact_solution(wave, x, t)

Entropy solution at any time, by following the characteristic through (x, t) back to its foot.
"""
function exact_solution(wave::SineWave, x, t)
    # Position in the moving frame, folded onto [0, pi] with the odd symmetry.
    y = mod(x - wave.mean * t, 2pi)
    y <= pi || return wave.mean - wave.amplitude * sin(characteristic_foot(2pi - y, wave.amplitude * t))
    return wave.mean + wave.amplitude * sin(characteristic_foot(y, wave.amplitude * t))
end

# Solve s + tau * sin(s) = y for y in [0, pi]. After the shock has formed there are up to three
# roots, and the one that has not yet run into the shock is the smallest. It lies on the first
# increasing branch, which ends where 1 + tau * cos(s) = 0.
function characteristic_foot(y, tau)
    lower, upper = 0.0, tau <= 1 ? float(pi) : acos(-1 / tau)
    s = min(y, upper)
    for _ in 1:200
        residual = s + tau * sin(s) - y
        residual > 0 ? (upper = s) : (lower = s)
        candidate = s - residual / (1 + tau * cos(s))
        # Newton's method leaves the bracket near the end of the branch, where the slope vanishes.
        lower <= candidate <= upper || (candidate = (lower + upper) / 2)
        abs(candidate - s) <= eps(s) && return candidate
        s = candidate
    end
    return s
end
