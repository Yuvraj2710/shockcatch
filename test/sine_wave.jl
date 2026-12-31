using ShockCatch: SineWave, exact_solution, shock_time

# Independent of the solver under test: bisection in 256-bit arithmetic, in the original frame.
function solution_by_bisection(wave, x, t)
    X, T, m, a = BigFloat(x), BigFloat(t), BigFloat(wave.mean), BigFloat(wave.amplitude)
    lower, upper = X - T * (m + a) - 1, X - T * (m - a) + 1
    for _ in 1:200
        s = (lower + upper) / 2
        s + T * (m + a * sin(s)) > X ? (upper = s) : (lower = s)
    end
    return m + a * sin((lower + upper) / 2)
end

@testset "Exact solution before the shock" begin
    for wave in (SineWave(2, 1), SineWave(0, 1), SineWave(0.3, 1), SineWave(-1, 0.5)), c in (0.0, 0.25, 0.5, 0.9)
        t = c * shock_time(wave)
        error = maximum(abs(exact_solution(wave, x, t) - solution_by_bisection(wave, x, t)) for x in range(0, 2pi, 401))
        # Rounding in x is amplified by the steepening of the wave.
        @test error < 20 * eps() / (1 - c)
    end
end

@testset "Exact solution after the shock" begin
    wave = SineWave(0.3, 1)
    jump_side(t) = exact_solution(wave, pi + 0.3t - 1e-12, t) - 0.3
    for t in (1.5, 3.0, 10.0)
        # Characteristics run into the shock from both sides.
        @test jump_side(t) > 0
        @test exact_solution(wave, pi + 0.3t + 1e-12, t) - 0.3 ≈ -jump_side(t) atol = 1e-9
    end
    # At the shock itself a second root, s = pi, would return the mean.
    @test exact_solution(SineWave(0, 1), float(pi), 3.0) ≈ jump_side(3.0) atol = 1e-9
    # Conservation on the half period left of the shock: what enters at the shock, where the moving
    # frame sees the flux v^2 / 2, is missing from the integral. The two are computed separately.
    midpoints(a, b, n) = range(a, b, 2n + 1)[2:2:end]
    left_half(t) = pi / 20000 * sum(y -> exact_solution(wave, y + 0.3t, t) - 0.3, midpoints(0, pi, 20000))
    lost(a, b) = (b - a) / 20000 * sum(t -> jump_side(t)^2 / 2, midpoints(a, b, 20000))
    @test left_half(1.5) - left_half(3.0) ≈ lost(1.5, 3.0) atol = 1e-6
end
