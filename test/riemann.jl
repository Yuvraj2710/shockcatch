using Random
using ShockCatch: Euler, RiemannProblem, conservative, density, exact_solution, flux, pressure, sound_speed, velocity
using StaticArrays

const AIR = Euler()
primitive(u) = (density(u), velocity(u), pressure(AIR, u))
state(rng) = conservative(AIR, 0.1 + 2rand(rng), randn(rng), 0.1 + 2rand(rng))

@testset "Random Riemann problems" begin
    rng = Xoshiro(1)
    shocks = rarefactions = 0
    for _ in 1:300
        left, right = state(rng), state(rng)
        problem = RiemannProblem(AIR, left, right, 0.3)
        p, v = problem.star_pressure, problem.star_velocity
        at(speed) = exact_solution(problem, 0.3 + 0.5speed, 0.5)

        # Across the contact only the density may jump.
        a, b = at(v - 1e-9), at(v + 1e-9)
        @test velocity(a) ≈ velocity(b) ≈ v
        @test pressure(AIR, a) ≈ pressure(AIR, b) ≈ p

        for (outer, star, side) in ((left, a, -1), (right, b, 1))
            rho, v_outer, p_outer = primitive(outer)
            c, c_star = sound_speed(AIR, outer), sound_speed(AIR, star)
            if p > p_outer
                shocks += 1
                # The jump conditions of all three equations give the same speed, and the solution
                # changes there and nowhere else.
                speed = (density(star) * v - rho * v_outer) / (density(star) - rho)
                @test flux(AIR, star) - flux(AIR, outer) ≈ speed * (star - outer) rtol = 1e-8 atol = 1e-8
                @test at(speed + 1e-7side) ≈ outer
                @test at(speed - 1e-7side) ≈ star
                # Faster than sound in front and slower behind, so the shock compresses.
                @test side * (speed - v_outer) > c && side * (speed - v) < c_star
            else
                rarefactions += 1
                head, tail = v_outer + side * c, v + side * c_star
                @test side * (head - tail) >= 0
                @test at(head + 1e-9side) ≈ outer
                @test at(tail - 1e-9side) ≈ star
                for speed in range(tail, head, 7)
                    u = at(speed)
                    @test velocity(u) + side * sound_speed(AIR, u) ≈ speed atol = 1e-10
                    @test velocity(u) - side * 5 * sound_speed(AIR, u) ≈ v_outer - side * 5c atol = 1e-9
                    @test pressure(AIR, u) / density(u)^1.4 ≈ p_outer / rho^1.4 rtol = 1e-9
                end
            end
        end
    end
    @test shocks > 100 && rarefactions > 100
end

@testset "Conservation over a box" begin
    # Uses the solution in all regions at once, and none of the formulas it is made from.
    rng = Xoshiro(2)
    for _ in 1:20
        left, right = state(rng), state(rng)
        problem = RiemannProblem(AIR, left, right)
        half, t, n = 6.0, 0.7, 200_000
        x = (2 .* (1:n) .- 1 .- n) ./ n .* half
        total = sum(x -> exact_solution(problem, x, t), x) * 2half / n
        @test total ≈ half * (left + right) + t * (flux(AIR, left) - flux(AIR, right)) rtol = 1e-3 atol = 1e-3
    end
end

@testset "Symmetries" begin
    rng = Xoshiro(3)
    mirror(u) = SVector(u[1], -u[2], u[3])
    for _ in 1:50
        left, right = state(rng), state(rng)
        problem, image = RiemannProblem(AIR, left, right), RiemannProblem(AIR, mirror(right), mirror(left))
        boosted(u) = conservative(AIR, density(u), velocity(u) + 0.8, pressure(AIR, u))
        moving = RiemannProblem(AIR, boosted(left), boosted(right))
        for x in range(-3, 3, 41)
            u = exact_solution(problem, x, 0.5)
            @test exact_solution(image, -x - 1e-9, 0.5) ≈ mirror(u) rtol = 1e-6
            @test exact_solution(moving, x + 0.4, 0.5) ≈ boosted(u) rtol = 1e-6
        end
    end
end

@testset "Special cases" begin
    u = conservative(AIR, 1.0, 0.3, 2.0)
    same = RiemannProblem(AIR, u, u)
    @test all(x -> exact_solution(same, x, 1.0) ≈ u, range(-4, 4, 50))
    # Two streams that separate too fast for the gas to fill the gap.
    @test_throws ArgumentError RiemannProblem(AIR, conservative(AIR, 1.0, -6.0, 1.0), conservative(AIR, 1.0, 6.0, 1.0))
end
