using LinearAlgebra
using Random
using ShockCatch: DGSEM, Euler, FixedStates, FluxDifferencing, ModalViscosity, NoCapturing, SlopeLimiter, SubcellBlending,
                  advance_adaptively!, central_flux, characteristics, conservative, coordinates, density, element_size, flux,
                  hllc, integral, is_admissible, limit!, local_lax_friedrichs, max_error, max_speed, pressure, rhs!,
                  sound_speed, stable_step, velocity
using StaticArrays

const GAS = Euler()
random_state(rng) = conservative(GAS, 0.1 + 2rand(rng), 3randn(rng), 0.1 + 2rand(rng))
mirrored(u) = SVector(u[1], -u[2], u[3])
# Same flow seen from a frame that moves with -v.
boosted(u, v) = conservative(GAS, density(u), velocity(u) + v, pressure(GAS, u))

@testset "States and flux" begin
    u = conservative(GAS, 2.0, 3.0, 0.7)
    @test [density(u), velocity(u), pressure(GAS, u)] ≈ [2, 3, 0.7]
    # Mass, momentum and energy flux written out: rho v, rho v^2 + p, v (rho v^2 / 2 + gamma p / (gamma - 1)).
    @test flux(GAS, u) ≈ [6, 18.7, 3 * (9 + 1.4 * 0.7 / 0.4)]
    @test is_admissible(GAS, u)
    @test !is_admissible(GAS, SVector(-1.0, 0.0, 1.0))
    @test !is_admissible(GAS, SVector(1.0, 2.0, 1.9))
    @test !is_admissible(GAS, SVector(NaN, 0.0, 1.0))
end

@testset "Characteristic variables" begin
    rng = Xoshiro(1)
    for _ in 1:50
        u = random_state(rng)
        to, back = characteristics(GAS, u)
        v, c = velocity(u), sound_speed(GAS, u)
        @test to * back ≈ I atol = 1e-11
        # The derivative of the flux along each eigenvector is that vector times its wave speed.
        for (k, speed) in enumerate((v - c, v, v + c))
            d = 1e-5
            @test (flux(GAS, u + d * back[:, k]) - flux(GAS, u - d * back[:, k])) / 2d ≈ speed * back[:, k] rtol = 1e-6 atol = 1e-6
        end
        @test max_speed(GAS, u) ≈ maximum(abs, (v - c, v + c))
    end
end

@testset "Numerical flux $(nameof(numerical_flux))" for numerical_flux in (local_lax_friedrichs, hllc)
    rng = Xoshiro(2)
    for _ in 1:100
        a, b = random_state(rng), random_state(rng)
        @test numerical_flux(GAS, a, a) ≈ flux(GAS, a)
        @test mirrored(numerical_flux(GAS, mirrored(b), mirrored(a))) ≈ -numerical_flux(GAS, a, b)
        # One step of the first-order scheme keeps the middle cell admissible.
        c = random_state(rng)
        step = 0.5 / maximum(u -> max_speed(GAS, u), (a, b, c)) / 2
        @test is_admissible(GAS, b - step * (numerical_flux(GAS, b, c) - numerical_flux(GAS, a, b)))
    end
end

@testset "HLLC is exact for single waves" begin
    rng = Xoshiro(3)
    for _ in 1:100
        # A contact that moves with velocity v transports the state behind it.
        v, p = 2randn(rng), 0.1 + rand(rng)
        left, right = conservative(GAS, 0.1 + rand(rng), v, p), conservative(GAS, 0.1 + 2rand(rng), v, p)
        @test hllc(GAS, left, right) ≈ flux(GAS, v > 0 ? left : right)
        @test !(local_lax_friedrichs(GAS, left, right) ≈ flux(GAS, v > 0 ? left : right))

        # A shock at rest, with the density and pressure ratio for the Mach number in front.
        mach, rho, p = 1.1 + 4rand(rng), 0.1 + rand(rng), 0.1 + rand(rng)
        front = conservative(GAS, rho, mach * sqrt(1.4p / rho), p)
        ratio = 2.4mach^2 / (0.4mach^2 + 2)
        behind = conservative(GAS, rho * ratio, velocity(front) / ratio, p * (2.8mach^2 - 0.4) / 2.4)
        @test flux(GAS, front) ≈ flux(GAS, behind)
        @test hllc(GAS, front, behind) ≈ flux(GAS, front)
        @test hllc(GAS, mirrored(behind), mirrored(front)) ≈ flux(GAS, mirrored(front))
        # The same two states the other way round would be an expansion shock, which must break up.
        @test !(hllc(GAS, behind, front) ≈ flux(GAS, front))

        # Supersonic flow does not feel what is downstream.
        fast, other = boosted(front, 50.0), boosted(behind, 50.0)
        @test hllc(GAS, fast, other) ≈ flux(GAS, fast)
        @test hllc(GAS, mirrored(other), mirrored(fast)) ≈ flux(GAS, mirrored(fast))
    end
end

const EULER_METHODS = (NoCapturing(), SlopeLimiter(0.5), ModalViscosity(1, -2, 1), SubcellBlending(0.5))

@testset "Operator with $(nameof(typeof(method))), p = $p" for method in EULER_METHODS, p in 1:5
    rng = Xoshiro(4)
    n = 8
    ends = FixedStates(random_state(rng), random_state(rng))
    for numerical_flux in (local_lax_friedrichs, hllc)
        periodic = DGSEM(GAS, p, n; capturing = method, numerical_flux)
        fixed = DGSEM(GAS, p, n; capturing = method, numerical_flux, boundary = ends)
        swapped = DGSEM(GAS, p, n; capturing = method, numerical_flux, boundary = FixedStates(mirrored(ends.right), mirrored(ends.left)))
        derivative(u, dg) = (v = limit!(copy(u), dg); rhs!(similar(v), v, dg))

        constant = fill(ends.left, p + 1, n)
        still = DGSEM(GAS, p, n; capturing = method, numerical_flux, boundary = FixedStates(ends.left, ends.left))
        for dg in (periodic, still)
            @test limit!(copy(constant), dg) ≈ constant
            @test maximum(norm, derivative(constant, dg)) < 1e-9
        end

        for _ in 1:10
            # Small steps between nodes, since a limited state has to stay admissible here.
            u = [conservative(GAS, 1 + 0.2rand(rng), 0.5 + 0.2rand(rng), 1 + 0.2rand(rng)) for _ in 1:p+1, _ in 1:n]
            scale = integral(norm.(derivative(u, periodic)), periodic)
            @test norm(integral(derivative(u, periodic), periodic)) < 1e-12 * scale
            # With fixed ends the integral changes by the fluxes through them.
            v = limit!(copy(u), fixed)
            through = numerical_flux(GAS, ends.left, v[1, 1]) - numerical_flux(GAS, v[end, end], ends.right)
            @test integral(derivative(u, fixed), fixed) ≈ through rtol = 1e-10
            # The mirrored state has the mirrored derivative, so left and right are treated alike.
            image(w) = mirrored.(reverse(w))
            @test derivative(image(u), periodic) ≈ image(derivative(u, periodic)) rtol = 1e-10
            @test derivative(image(u), swapped) ≈ image(derivative(u, fixed)) rtol = 1e-10
        end
    end
end

@testset "Weak and strong form agree, p = $p" for p in 1:5
    rng = Xoshiro(5)
    weak, strong = DGSEM(GAS, p, 6), DGSEM(GAS, p, 6; volume_form = FluxDifferencing(central_flux))
    u = [random_state(rng) for _ in 1:p+1, _ in 1:6]
    @test rhs!(similar(u), u, weak) ≈ rhs!(similar(u), u, strong) rtol = 1e-12
end

@testset "Convergence of a density wave with $(nameof(numerical_flux)), p = $p" for numerical_flux in (local_lax_friedrichs, hllc), p in 1:4
    wave(x, t) = 1 + 0.5sin(x - t)
    function final_error(n)
        dg = DGSEM(GAS, p, n; numerical_flux)
        u = [conservative(GAS, wave(x, 0), 1.0, 1.0) for x in coordinates(dg)]
        run = advance_adaptively!(u, dg, 1.0; fraction = 0.25 * (16 / n)^max(0, (p + 1) / 3 - 1))
        @test !run.blew_up && !run.inadmissible
        return max_error(density.(u), dg, x -> wave(x, 1))
    end
    @test log2(final_error(32) / final_error(64)) > p + 0.6
end

@testset "No allocations with $(nameof(typeof(method)))" for method in EULER_METHODS
    rng = Xoshiro(6)
    dg = DGSEM(GAS, 3, 8; capturing = method, numerical_flux = hllc)
    u = [conservative(GAS, 1 + 0.2rand(rng), 0.5, 1 + 0.2rand(rng)) for _ in 1:4, _ in 1:8]
    du = similar(u)
    evaluate() = (limit!(u, dg); rhs!(du, u, dg); nothing)
    evaluate()
    @test (@allocated evaluate()) == 0
end

@testset "The limiter treats each characteristic variable on its own, p = $p" for p in 2:5
    m = conservative(GAS, 1.0, 0.4, 0.8)
    _, back = characteristics(GAS, m)
    left_wave, right_wave = back[:, 1], back[:, 3]
    dg = DGSEM(GAS, p, 3; capturing = SlopeLimiter(0.0))
    x = dg.basis.nodes
    # The means differ along the first eigenvector only. The first variable passes the criterion, with a
    # curved profile that a limited element would lose. The third oscillates and has to be removed.
    kept(s) = 0.03s + 0.01 * (3s^2 - 1) / 2
    u = hcat(fill(m - 0.1left_wave, p + 1), [m + kept(s) * left_wave + 0.05s * right_wave for s in x], fill(m + 0.1left_wave, p + 1))
    limit!(u, dg)
    @test u[:, 2] ≈ [m + kept(s) * left_wave for s in x] rtol = 1e-12
end

@testset "The limiter sees the states beyond fixed ends" begin
    line(x) = conservative(GAS, 2 - 0.1x, 0.3, 1.0)
    h = 2pi / 6
    dg = DGSEM(GAS, 3, 6; capturing = SlopeLimiter(0.0), boundary = FixedStates(line(-h / 2), line(2pi + h / 2)))
    u = line.(coordinates(dg))
    @test limit!(copy(u), dg) ≈ u rtol = 1e-13
    turned = DGSEM(GAS, 3, 6; capturing = SlopeLimiter(0.0), boundary = FixedStates(line(2pi + h / 2), line(-h / 2)))
    @test !(limit!(copy(u), turned) ≈ u)
end

@testset "Variables of the sensors" begin
    rough(x) = x < 3 ? 1.0 : 2.0
    acts(method, state) = (dg = DGSEM(GAS, 4, 9; capturing = method); u = state.(coordinates(dg));
                           !(rhs!(similar(u), u, dg) ≈ rhs!(similar(u), u, DGSEM(GAS, 4, 9))))
    viscosity, blending = ModalViscosity(0.5, -2, 0.5), SubcellBlending(0.5)
    density_jump(x) = conservative(GAS, rough(x), 0.0, 1.0)
    pressure_jump(x) = conservative(GAS, 1.0, 0.0, rough(x))
    velocity_jump(x) = conservative(GAS, 1.0, rough(x), 1.0)
    opposite_jumps(x) = conservative(GAS, rough(x), 0.0, 1 / rough(x))
    @test [acts(viscosity, s) for s in (density_jump, pressure_jump, velocity_jump, opposite_jumps)] == [true, false, false, true]
    @test [acts(blending, s) for s in (density_jump, pressure_jump, velocity_jump, opposite_jumps)] == [true, true, false, false]
end
