using Random
using ShockCatch: DGSEM, Euler, ModalViscosity, NoCapturing, NoPositivity, PositivityLimiter, SSPRK3, SlopeLimiter,
                  SubcellBlending, advance_adaptively!, conservative, coordinates, density,
                  element_size, hllc, integral, is_admissible, limit!, local_lax_friedrichs, max_error, max_speed, pressure, rhs!,
                  step_limit
using StaticArrays

const IDEAL = Euler()
element_mean(u, dg, e) = sum(dg.basis.weights .* u[:, e]) / 2

# Random nodal values, some of them without a positive density or pressure, around an admissible mean.
function rough_state(rng, dg)
    p, n = length(dg.basis.nodes) - 1, dg.elements
    u = Matrix{SVector{3,Float64}}(undef, p + 1, n)
    for e in 1:n
        mean = conservative(IDEAL, 10.0^(-3rand(rng)), 2randn(rng), 10.0^(-3rand(rng)))
        v = [mean + 2 .* randn(rng, SVector{3,Float64}) .* mean for _ in 1:p+1]
        u[:, e] = v .+ (mean - sum(dg.basis.weights .* v) / 2,)
    end
    return u
end

@testset "Positivity limiter, p = $p" for p in 1:6
    rng = Xoshiro(p)
    dg = DGSEM(IDEAL, p, 30; positivity = PositivityLimiter())
    u = rough_state(rng, dg)
    v = limit!(copy(u), dg)
    bad(u, e) = !all(state -> density(state) >= 1e-13 && pressure(IDEAL, state) >= 1e-13, u[:, e])
    changed = [e for e in 1:30 if bad(u, e)]
    @test 0 < length(changed) && dg.positivity.corrections == length(changed)
    @test all(state -> is_admissible(IDEAL, state), v)
    for e in 1:30
        @test element_mean(v, dg, e) ≈ element_mean(u, dg, e)
        # Elements without a violation are not touched at all.
        (e in changed) || @test v[:, e] == u[:, e]
    end
    # No more than needed: somewhere in each changed element the limit is just met. Rounding in the
    # pressure is relative to the energy, which is far larger.
    for e in changed
        energy = maximum(state -> state[3], v[:, e])
        @test minimum(density, v[:, e]) < 1e-12 || minimum(state -> pressure(IDEAL, state), v[:, e]) < 1e-12 + 1e-10 * energy
    end
end

@testset "Means stay admissible with $(nameof(numerical_flux)), p = $p" for numerical_flux in (local_lax_friedrichs, hllc), p in 1:6
    # The theorem of Zhang and Shu, for a forward Euler step from arbitrary admissible nodal values.
    rng = Xoshiro(20 + p)
    dg = DGSEM(IDEAL, p, 30; numerical_flux, positivity = PositivityLimiter())
    for _ in 1:50
        u = limit!(rough_state(rng, dg), dg)
        share = numerical_flux === hllc ? 1 / 4 : 1 / 2
        dt = share * dg.basis.weights[1] * element_size(dg) / maximum(state -> max_speed(IDEAL, state), u)
        after = u + dt * rhs!(similar(u), u, dg)
        @test all(e -> is_admissible(IDEAL, element_mean(after, dg, e)), 1:30)
    end
end

@testset "Order is kept close to a vacuum, p = $p" for p in 2:4
    # Density wave with a minimum of 0.01, a one-dimensional form of the accuracy test of Zhang and Shu.
    wave(x) = 1 + 0.99sin(x)
    function result(n, positivity)
        dg = DGSEM(IDEAL, p, n; positivity)
        u = [conservative(IDEAL, wave(x), 1.0, 1.0) for x in coordinates(dg)]
        run = advance_adaptively!(u, dg, 0.5; fraction = 0.25 * (16 / n)^max(0, (p + 1) / 3 - 1))
        return run, max_error(density.(u), dg, x -> wave(x - 0.5))
    end
    (first_run, coarse), (second_run, fine) = result(32, PositivityLimiter()), result(64, PositivityLimiter())
    @test !first_run.inadmissible && !second_run.inadmissible
    @test log2(coarse / fine) > p + 0.5
end

@testset "An initial state without a positive pressure is reported" begin
    dg = DGSEM(IDEAL, 3, 10)
    u = [conservative(IDEAL, 1.0, 0.0, 1.0) for _ in coordinates(dg)]
    u[2, 4] = conservative(IDEAL, 1.0, 0.0, -0.1)
    run = advance_adaptively!(u, dg, 1.0; fraction = 0.5)
    @test run.inadmissible && !run.blew_up && run.time == 0 && run.steps == 0
end

@testset "A mean without a positive pressure is reported and not limited" begin
    # The slope limiter needs the speed of sound of the mean, which does not exist here.
    dg = DGSEM(IDEAL, 3, 10; capturing = SlopeLimiter(0.0))
    u = [conservative(IDEAL, 1.0, 0.0, 1.0) for _ in coordinates(dg)]
    u[:, 4] .= (conservative(IDEAL, 1.0, 0.0, -0.1),)
    run = advance_adaptively!(u, dg, 1.0; fraction = 0.5)
    @test run.inadmissible && run.steps == 0
end

@testset "Half the step limit satisfies the theorem, p = $p" for p in 1:6
    for capturing in (NoCapturing(), SlopeLimiter(1.0), ModalViscosity(0.5, -2, 0.5), SubcellBlending(0.5))
        dg(positivity) = DGSEM(IDEAL, p, 20; capturing, positivity)
        u = [conservative(IDEAL, 1 + 0.5sin(x), 1.0, 1.0) for x in coordinates(dg(NoPositivity()))]
        speed = maximum(state -> max_speed(IDEAL, state), u)
        plain, limited = step_limit(dg(NoPositivity()))(u), step_limit(dg(PositivityLimiter()))(u)
        @test limited ≈ min(plain, dg(NoPositivity()).basis.weights[1] * 2pi / 20 / speed)
    end
end
