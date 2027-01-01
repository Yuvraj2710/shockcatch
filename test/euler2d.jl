isdefined(@__MODULE__, :calm_field) || include("plane.jl")
using ShockCatch: DGSEM, DGSEM2D, FixedStates, Joined, Periodic, PositivityLimiter, Prescribed, Wall, advance!, characteristics,
                  coordinates, density, flux, hllc, integral, is_admissible, limit!, local_lax_friedrichs, max_speed,
                  max_speed_any_direction, pressure, rhs!, sound_speed, speed_sum, step_limit, velocity

@testset "States and flux in two dimensions" begin
    u = conservative(PLANE, 2.0, 3.0, -1.0, 0.7)
    @test [density(u), velocity(u), velocity(swap(u)), pressure(PLANE, u)] ≈ [2, 3, -1, 0.7]
    work = 1.4 * 0.7 / 0.4 + 2 * (9 + 1) / 2
    @test flux(PLANE, u) ≈ [6, 18.7, -6, 3work]
    # The flux in the second direction, written out.
    @test swap(flux(PLANE, swap(u))) ≈ [-2, -6, 2.7, -work]
    c = sqrt(1.4 * 0.7 / 2)
    @test max_speed(PLANE, u) ≈ 3 + c
    @test max_speed_any_direction(PLANE, u) ≈ sqrt(10) + c
    @test speed_sum(PLANE, u) ≈ 4 + 2c
    @test !is_admissible(PLANE, SVector(1.0, 2.0, 2.0, 3.9)) && is_admissible(PLANE, SVector(1.0, 2.0, 2.0, 4.1))
end

@testset "Characteristic variables in two dimensions" begin
    rng = Xoshiro(1)
    for _ in 1:50
        u = wild_state(rng)
        to, back = characteristics(PLANE, u)
        v, c = velocity(u), sound_speed(PLANE, u)
        @test to * back ≈ I atol = 1e-11
        for (k, speed) in enumerate((v - c, v, v, v + c))
            d = 1e-5
            @test (flux(PLANE, u + d * back[:, k]) - flux(PLANE, u - d * back[:, k])) / 2d ≈ speed * back[:, k] rtol = 1e-6 atol = 1e-6
        end
    end
end

@testset "Numerical flux $(nameof(numerical_flux)) in two dimensions" for numerical_flux in (local_lax_friedrichs, hllc)
    rng = Xoshiro(2)
    along(u) = SVector(u[1], u[2], u[4])
    for _ in 1:100
        a, b, c = wild_state(rng), wild_state(rng), wild_state(rng)
        @test numerical_flux(PLANE, a, a) ≈ flux(PLANE, a)
        @test mirror(numerical_flux(PLANE, mirror(b), mirror(a))) ≈ -numerical_flux(PLANE, a, b)
        # First-order scheme, one direction.
        step = 0.25 / maximum(u -> max_speed(PLANE, u), (a, b, c))
        @test is_admissible(PLANE, b - step * (numerical_flux(PLANE, b, c) - numerical_flux(PLANE, a, b)))

        # Without transverse velocity it is the flux of one dimension. In a frame that moves across the
        # face with -w, mass and normal momentum are the same and the rest follows from them.
        rest(u) = conservative(PLANE, density(u), velocity(u), 0.0, pressure(PLANE, u))
        slid(u, w) = conservative(PLANE, density(u), velocity(u), w, pressure(PLANE, u))
        f, w = numerical_flux(PLANE, rest(a), rest(b)), randn(rng)
        @test along(f) ≈ numerical_flux(LINE, along(rest(a)), along(rest(b)))
        @test f[3] == 0
        @test numerical_flux(PLANE, slid(a, w), slid(b, w)) ≈ SVector(f[1], f[2], w * f[1], f[4] + w^2 / 2 * f[1])
    end
end

@testset "HLLC keeps a slip line" begin
    rng = Xoshiro(3)
    for _ in 1:50
        v, p = 2randn(rng), 0.1 + rand(rng)
        left, right = conservative(PLANE, 0.1 + rand(rng), v, randn(rng), p), conservative(PLANE, 0.1 + rand(rng), v, randn(rng), p)
        @test hllc(PLANE, left, right) ≈ flux(PLANE, v > 0 ? left : right)
    end
end

@testset "Plane operator with $(nameof(typeof(method))), p = $p" for method in PLANE_METHODS, p in (1, 2, 4)
    rng, elements, N = Xoshiro(4), (4, 3), p + 1
    west, east, south, north = (wild_state(rng) for _ in 1:4)
    # Prescribed states that change along the boundary and in time, a wall, and a mixture.
    moving(u) = (x, y, t) -> conservative(PLANE, density(u) * (1 + 0.1x + 0.2y + 0.3t), 0.1, 0.2, pressure(PLANE, u))
    walls = ((Prescribed(moving(west)), Wall()), (Joined(0.8, Prescribed(moving(south)), Wall()), Prescribed(moving(north))))
    swapped(b::Prescribed) = Prescribed((x, y, t) -> swap(b.state(y, x, t)))
    swapped(b::Wall) = b
    swapped(b::Joined) = Joined(b.position, swapped(b.before), swapped(b.after))
    for numerical_flux in (local_lax_friedrichs, hllc)
        scheme(size_in_elements, boundaries; corner = (0.0, 0.0)) =
            DGSEM2D(PLANE, p, size_in_elements; size = 0.4, corner, boundaries, numerical_flux, capturing = method)
        periodic, bounded = scheme(elements, (Periodic(), Periodic())), scheme(elements, walls)
        turned = scheme(reverse(elements), map(pair -> swapped.(pair), reverse(walls)))

        still = fill(west, N, N, elements...)
        outside = Prescribed((x, y, t) -> west)
        for dg in (periodic, scheme(elements, ((outside, outside), (outside, outside))))
            @test limit!(copy(still), dg, 0.0) ≈ still
            @test largest_norm(limited_rhs(still, dg)) < 1e-9
        end

        for _ in 1:5
            u = calm_field(rng, N, elements)
            rate = limited_rhs(u, periodic)
            @test norm(integral(rate, periodic)) < 1e-12 * integral(norm.(rate), periodic)
            # Nothing depends on which direction is called the first.
            @test limited_rhs(transposed(u), scheme(reverse(elements), (Periodic(), Periodic()))) ≈ transposed(rate) rtol = 1e-10
            @test limited_rhs(transposed(u), turned, 0.7) ≈ transposed(limited_rhs(u, bounded, 0.7)) rtol = 1e-10
            @test limited_rhs(reflected(u), periodic) ≈ reflected(rate) rtol = 1e-10

            # Mass and energy only change through the boundaries, and not at a wall.
            v = limit!(copy(u), bounded, 0.7)
            w, x = bounded.basis.weights, coordinates(bounded)
            change = zero(west)
            for ey in 1:elements[2], j in 1:N
                change += 0.2w[j] * numerical_flux(PLANE, moving(west)(x[1, j, 1, ey]..., 0.7), v[1, j, 1, ey])
            end
            for ex in 1:elements[1], i in 1:N
                change -= 0.2w[i] * swap(numerical_flux(PLANE, swap(v[i, N, ex, end]), swap(moving(north)(x[i, N, ex, end]..., 0.7))))
                ex <= 2 && (change += 0.2w[i] * swap(numerical_flux(PLANE, swap(moving(south)(x[i, 1, ex, 1]..., 0.7)), swap(v[i, 1, ex, 1]))))
            end
            total = integral(rhs!(similar(v), v, bounded, 0.7), bounded)
            @test total[[1, 4]] ≈ change[[1, 4]] rtol = 1e-10

            # A wall acts like the mirrored solution behind it.
            half = scheme(elements, ((Wall(), Wall()), (Wall(), Wall())))
            double = scheme((2 * elements[1], elements[2]), ((Wall(), Wall()), (Wall(), Wall())))
            both = cat(reflected(u), u; dims = 3)
            @test limited_rhs(both, double)[:, :, elements[1]+1:end, :] ≈ limited_rhs(u, half) rtol = 1e-10
        end
    end
end

@testset "Solutions of one dimension, $(nameof(typeof(method))), p = $p" for (method, p) in
        # The limiter looks at the linear part only in two dimensions, so it is the same for p = 1 only.
        filter(((method, p),) -> !(method isa SlopeLimiter) || p == 1, [(m, p) for m in PLANE_METHODS for p in (1, 2, 4)])
    rng, n, N = Xoshiro(5), 8, p + 1
    a, b = conservative(LINE, 1.0, 0.1, 1.2), conservative(LINE, 0.9, 0.3, 1.0)
    lift(u) = SVector(u[1], u[2], 0.0, u[3])
    line = DGSEM(LINE, p, n; domain = (0.0, 2.0), capturing = method, numerical_flux = hllc, boundary = FixedStates(a, b), positivity = PositivityLimiter())
    ends = (Prescribed((x, y, t) -> lift(a)), Prescribed((x, y, t) -> lift(b)))
    plane = DGSEM2D(PLANE, p, (n, 2); size = 2 / n, capturing = method, numerical_flux = hllc, boundaries = (ends, Periodic()), positivity = PositivityLimiter())
    u = [conservative(LINE, 1 + 0.5rand(rng), 0.2rand(rng), 1 + 0.5rand(rng)) for _ in 1:N, _ in 1:n]
    v = [lift(u[i, ex]) for i in 1:N, _ in 1:N, ex in 1:n, _ in 1:2]
    steps = 40
    duration = 0.25 * step_limit(plane)(v) * steps
    advance!(u, line, duration; steps)
    advance!(v, plane, duration; steps)
    @test v ≈ [lift(u[i, ex]) for i in 1:N, _ in 1:N, ex in 1:n, _ in 1:2] rtol = 1e-10
end
