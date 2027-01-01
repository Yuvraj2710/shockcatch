using Random
using ShockCatch: Advection, DGSEM, LobattoBasis, SSPRK3, advance!, advection_spectrum, amplification,
                  stable_step, step!

@testset "SSP-RK3 order" begin
    # The logistic equation is nonlinear, so all four conditions for third order matter.
    solution(t) = 1 / (1 + 4 * exp(-t))
    function final_error(steps)
        u = [solution(0.0)]
        method = SSPRK3(u)
        for _ in 1:steps
            step!(u, method, (du, v) -> (@. du = v * (1 - v)), 2 / steps)
        end
        return abs(u[1] - solution(2.0))
    end
    @test log2(final_error(160) / final_error(320)) ≈ 3 atol = 0.02
end

@testset "Every stage is limited" begin
    # Without the limit the stages would reach 1, 0.5 and 1.
    seen = Float64[]
    f!(du, u) = (append!(seen, u); du .= 1)
    limit!(u) = u .= min.(u, 0.3)
    u = step!([0.0], SSPRK3([0.0]), f!, 1.0, limit!)
    @test seen == [0, 0.3, 0.3]
    @test u == [0.3]
end

@testset "Stable step, p = $p" for p in 1:7
    basis = LobattoBasis(p)
    limit = stable_step(basis)

    # The bisection assumes that every smaller step is stable as well.
    spectrum = advection_spectrum(basis)
    @test all(c -> all(z -> amplification(c * limit * z) <= 1 + 1e-10, spectrum), 0.01:0.01:1)

    # A long run on a finite mesh has to agree with the eigenvalues.
    elements, steps = 24, 4000
    dg = DGSEM(Advection(1.0), p, elements; domain = (0.0, 24.0))
    start = 2 .* rand(Xoshiro(p), p + 1, elements) .- 1
    growth(factor) = maximum(abs, advance!(copy(start), dg, factor * limit * steps; steps)) / maximum(abs, start)
    @test growth(0.99) < 2
    @test !(growth(1.01) < 1e3)
end
