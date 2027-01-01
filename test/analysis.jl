using ShockCatch: Burgers, DGSEM, Samples, affected_width, coordinates, l1_error, overshoot

@testset "Samples" begin
    dg = DGSEM(Burgers(), 4, 8)
    samples = Samples(dg)
    @test samples(sin.(coordinates(dg))) ≈ sin.(samples.x) atol = 1e-4
    @test samples.spacing * length(samples.x) ≈ 2pi
    @test l1_error(sin.(samples.x), zero(samples.x), samples) ≈ 4 rtol = 1e-4
end

@testset "Overshoot" begin
    @test overshoot([0.0, 1.0], 0, 2) == 0
    @test overshoot([-0.5, 1.0], 0, 2) == 0.25
    @test overshoot([-0.1, 3.0], 0, 2) == 0.5
end

@testset "Width around a shock at $shock" for shock in (3.0, 0.05)
    samples = Samples(DGSEM(Burgers(), 2, 20), 100)
    # Distance to the shock on the periodic domain.
    distance(x) = mod(x - shock + pi, 2pi) - pi
    exact = [distance(x) < 0 ? 1.0 : -1.0 for x in samples.x]
    ramp = [clamp(-distance(x) / 0.4, -1, 1) for x in samples.x]
    @test affected_width(exact, exact, samples, shock, 0.1) == 0
    # The ramp is 0.8 wide and its error falls from 1 to 0 on either side.
    @test affected_width(ramp, exact, samples, shock, 0.2) ≈ 0.8 * (1 - 0.2) atol = 2 * samples.spacing
end
