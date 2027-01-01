using ShockCatch: SinePair, SineWave, exact_solution, shock_time

@testset "Same solution as by characteristics, mean $mean, t = $t" for (mean, t) in ((2, 0.5), (0.3, 1.5), (0, 3), (-0.7, 4))
    # Without its second mode this is the sine wave, which is solved by a different formula.
    wave, pair = SineWave(mean, 1), SinePair(mean, 1, 0, 0.4)
    @test maximum(x -> abs(exact_solution(wave, x, t) - exact_solution(pair, x, t)), range(0, 2pi, 1001)) < 1e-13
end

@testset "Shock time" begin
    @test shock_time(SinePair(0.5, 2, 0, 1)) ≈ 1 / 2 rtol = 1e-6
    @test shock_time(SinePair(0.5, 0, 2, 1)) ≈ 1 / 4 rtol = 1e-6
end

@testset "Two different modes" begin
    pair = SinePair(0.4, 1, 0.5, 2.5)
    t = 3 * shock_time(pair)
    x = range(0, 2pi, 20_001)[1:end-1]
    u = [exact_solution(pair, x, t) for x in x]
    # The mean is conserved, and across an admissible shock the solution jumps down and never up.
    @test sum(u) / length(u) ≈ 0.4 atol = 1e-4
    @test maximum(diff(u)) < 1e-3
    @test minimum(diff(u)) < -0.5
    # Away from the shocks it is constant along the characteristics.
    @test all(abs(pair(x - u * t) - u) < 1e-12 for (x, u) in zip(x, u))
end
