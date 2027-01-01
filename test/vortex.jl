isdefined(@__MODULE__, :calm_field) || include("plane.jl")
using ShockCatch: DGSEM2D, Prescribed, Vortex, advance_adaptively!, coordinates, density, exact_solution, hllc, interpolate,
                  local_lax_friedrichs, primitive_solution

@testset "Vortex" begin
    vortex = Vortex()
    for r in 0.3:0.3:4, angle in 0:0.5:6
        x, y = r .* (cos(angle), sin(angle))
        rho, v1, v2, p = primitive_solution(vortex, PLANE, x, y, 0.0)
        # Relative to the moving centre the gas turns, and the pressure balances its rotation.
        around, outwards = -(v1 - 1) * sin(angle) + (v2 - 1) * cos(angle), (v1 - 1) * cos(angle) + (v2 - 1) * sin(angle)
        slope(f) = (f(r + 1e-5) - f(r - 1e-5)) / 2e-5
        @test outwards ≈ 0 atol = 1e-14
        @test slope(s -> primitive_solution(vortex, PLANE, s * cos(angle), s * sin(angle), 0.0)[4]) ≈ rho * around^2 / r atol = 1e-8
        @test p ≈ rho^1.4
        @test all(primitive_solution(vortex, PLANE, x + 0.7, y + 0.7, 0.7) .≈ (rho, v1, v2, p))
    end
    edge = exact_solution(vortex, PLANE, 10.0, 0.0, 0.0)
    @test edge ≈ conservative(PLANE, 1.0, 1.0, 1.0, 1.0) rtol = 1e-15
end

@testset "Convergence of the vortex with $(nameof(numerical_flux)), p = $p" for numerical_flux in (local_lax_friedrichs, hllc), p in 1:4
    # Supersonic in both directions, since the order drops where a wave speed vanishes. Only a part of the
    # domain is computed, with the exact solution outside, so that wrong times at the boundary show.
    vortex = Vortex(speed = 3)
    exact = Prescribed((x, y, t) -> exact_solution(vortex, PLANE, x, y, t))
    function final_error(n)
        dg = DGSEM2D(PLANE, p, (n, n); corner = (-2.0, -2.0), size = 4 / n, numerical_flux, boundaries = ((exact, exact), (exact, exact)))
        u = [exact_solution(vortex, PLANE, x, y, 0.0) for (x, y) in coordinates(dg)]
        run = advance_adaptively!(u, dg, 0.5; fraction = 0.3 * (8 / n)^max(0, (p + 1) / 3 - 1))
        @test !run.blew_up && !run.inadmissible
        points = range(-1, 1, 9)
        exact_density = [primitive_solution(vortex, PLANE, x, y, 0.5)[1] for (x, y) in coordinates(dg, points)]
        return norm(interpolate(density.(u), dg, points) - exact_density) / n
    end
    coarse = p < 3 ? 16 : 8
    @test log2(final_error(coarse) / final_error(2coarse)) > p + (numerical_flux === hllc ? 0.8 : 0.5)
end
