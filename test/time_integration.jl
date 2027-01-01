using Random
using ShockCatch: Advection, Burgers, DGSEM, LobattoBasis, SSPRK3, advance!, advance_adaptively!, advection_spectrum, amplification,
                  stable_step, step!

@testset "SSP-RK3 order" begin
    # The logistic equation is nonlinear, so all four conditions for third order matter.
    solution(t) = 1 / (1 + 4 * exp(-t))
    function final_error(steps)
        u = [solution(0.0)]
        method = SSPRK3(u)
        for _ in 1:steps
            step!(u, method, (du, v, t) -> (@. du = v * (1 - v)), 0.0, 2 / steps)
        end
        return abs(u[1] - solution(2.0))
    end
    @test log2(final_error(160) / final_error(320)) ≈ 3 atol = 0.02
end

@testset "Every stage is limited" begin
    # Without the limit the stages would reach 1, 0.5 and 1.
    seen = Float64[]
    f!(du, u, t) = (append!(seen, u); du .= 1)
    limit!(u, t) = u .= min.(u, 0.3)
    u = [0.0]
    @test step!(u, SSPRK3(u), f!, 0.0, 1.0, limit!)
    @test seen == [0, 0.3, 0.3]
    @test u == [0.3]
end

@testset "Every stage knows its time" begin
    # u' = 3 t^2 is integrated exactly only with the right times, as the quadrature is Simpson's rule.
    u, limited_at = [0.125], Float64[]
    step!(u, SSPRK3(u), (du, v, t) -> du .= 3t^2, 0.5, 1.0, (v, t) -> push!(limited_at, t))
    @test u ≈ [1.5^3] rtol = 1e-15
    @test limited_at == [1.5, 1.0, 1.5]
end

@testset "A rejected stage ends the step" begin
    f!(du, u, t) = du .= 1
    calls = Ref(0)
    reject_at(n) = u -> (calls[] += 1; calls[] < n)
    for n in 1:3
        calls[] = 0
        @test !step!([0.0], SSPRK3([0.0]), f!, 0.0, 1.0, (u, t) -> u, reject_at(n))
        @test calls[] == n
    end
    calls[] = 0
    @test step!([0.0], SSPRK3([0.0]), f!, 0.0, 1.0, (u, t) -> u, reject_at(4))
end

@testset "A run with a collapsing step ends" begin
    # One value is made ten times larger after every step, so that its wave speed shrinks the step.
    dg = DGSEM(Burgers(), 2, 8)
    grow(u, t) = u[2, 3] *= 10
    run = advance_adaptively!(fill(1.0, 3, 8), dg, 1.0; fraction = 0.1, growth_limit = Inf, smallest_step = 1e-3, observe = grow)
    @test run.collapsed && !run.blew_up && !run.inadmissible
    @test 2 <= run.steps <= 4 && 0 < run.time < 1
    @test !advance_adaptively!(fill(1.0, 3, 8), dg, 1.0; fraction = 0.1, smallest_step = 1e-3).collapsed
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
