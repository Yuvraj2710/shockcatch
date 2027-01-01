using LinearAlgebra
using Random
using ShockCatch: Advection, Burgers, DGSEM, FluxDifferencing, LobattoBasis, ModalViscosity, NoCapturing, SSPRK3, SinePair, SineWave,
                  SlopeLimiter, SubcellBlending, WeakForm, add_derivative!, advance!, advance_adaptively!,
                  blend!, blending_shares!, coordinates, element_size, element_viscosity!, energy_conserving_flux, integral,
                  legendre_pair, limit!, modal_matrix, rhs!, shock_time, stable_step, stable_viscous_step, step!,
                  step_limit

const METHODS = (SlopeLimiter(3), ModalViscosity(1, -2, 1), SubcellBlending(0.5))

derivative(u, dg) = rhs!(similar(u), u, dg)
element_means(u, dg) = vec(dg.basis.weights' * u) ./ 2
total_variation(means) = sum(abs, means - circshift(means, 1))

@testset "$(nameof(typeof(method))), p = $p" for method in METHODS, p in 1:6
    @testset "Constant state" begin
        dg = DGSEM(Burgers(), p, 8; capturing = method)
        u = fill(1.7, p + 1, 8)
        @test limit!(copy(u), dg) == u
        @test maximum(abs, derivative(u, dg)) < 1e-11
    end

    @testset "Conservation past the shock, $(nameof(typeof(form)))" for form in (WeakForm(), FluxDifferencing(energy_conserving_flux))
        state = SinePair(0.2, 1, 0.5, 2.5)
        dg = DGSEM(Burgers(), p, 32; capturing = method, volume_form = form)
        u = state.(coordinates(dg))
        before, scale = integral(u, dg), integral(abs.(u), dg)
        run = advance_adaptively!(u, dg, 3 * shock_time(state); fraction = 0.5)
        @test !run.blew_up
        @test maximum(abs, u) < 2
        @test abs(integral(u, dg) - before) < 100 * eps() * scale
    end

    @testset "Scaling" begin
        # If u(x, t) solves Burgers' equation, so does c * u(x, c * t). The limiter compares u with
        # its constant, which therefore has to be scaled along.
        scaled = method isa SlopeLimiter ? SlopeLimiter(8 * method.tvb_constant) : method
        dg, dg_scaled = DGSEM(Burgers(), p, 12; capturing = method), DGSEM(Burgers(), p, 12; capturing = scaled)
        u = randn(Xoshiro(1), p + 1, 12)
        @test limit!(8 * u, dg_scaled) ≈ 8 * limit!(copy(u), dg)
        @test derivative(8 * u, dg_scaled) ≈ 64 * derivative(u, dg)
        @test step_limit(dg_scaled)(8 * u) ≈ step_limit(dg)(u) / 8
    end

    @testset "No allocations" begin
        dg = DGSEM(Burgers(), p, 12; capturing = method)
        u = randn(Xoshiro(1), p + 1, 12)
        du = similar(u)
        evaluate() = (limit!(u, dg); rhs!(du, u, dg); nothing)
        evaluate()
        @test (@allocated evaluate()) == 0
    end
end

@testset "Smooth and resolved, $(nameof(typeof(method))), p = $p" for method in METHODS, p in 3:6
    # No method may touch such a solution, so the result is the same to the last digit.
    wave = SineWave(2, 1)
    plain, captured = DGSEM(Burgers(), p, 64), DGSEM(Burgers(), p, 64; capturing = method)
    u, v = wave.(coordinates(plain)), wave.(coordinates(plain))
    duration, steps = shock_time(wave) / 4, 400
    @test advance!(u, plain, duration; steps) == advance!(v, captured, duration; steps)
end

@testset "Slope limiter" begin
    @testset "Means are kept and their variation does not grow, p = $p" for p in 1:6
        # Holds for a forward Euler step from a limited state if a * dt / h <= 1 / 4.
        rng = Xoshiro(2)
        dg = DGSEM(Burgers(), p, 20; capturing = SlopeLimiter(0))
        for _ in 1:200
            v = 3 * randn(rng) .+ randn(rng, p + 1, 20) .+ 2 .* randn(rng, 1, 20)
            u = limit!(copy(v), dg)
            @test element_means(u, dg) ≈ element_means(v, dg)
            dt = element_size(dg) / 4 / maximum(abs, u)
            after = u + dt * derivative(u, dg)
            @test total_variation(element_means(after, dg)) <= total_variation(element_means(u, dg)) * (1 + 1e-12)
        end
    end

    @testset "Result is limited, p = $p" for p in 1:6
        dg = DGSEM(Burgers(), p, 20; capturing = SlopeLimiter(0))
        u = limit!(randn(Xoshiro(3), p + 1, 20), dg)
        means = element_means(u, dg)
        for e in 1:20
            low, high = extrema(means[mod1.(e-1:e+1, 20)])
            @test low - 1e-12 <= minimum(u[[1, end], e]) && maximum(u[[1, end], e]) <= high + 1e-12
        end
        @test limit!(copy(u), dg) ≈ u
    end

    @testset "Threshold, p = $p" for p in 1:4
        # A lone slope between equal means is removed if its face values differ from the mean by more
        # than the constant times h^2.
        dg = DGSEM(Burgers(), p, 10; capturing = SlopeLimiter(2))
        function slope_kept(size)
            u = ones(p + 1, 10)
            u[:, 4] .+= size * 2 * element_size(dg)^2 .* dg.basis.nodes
            return limit!(copy(u), dg) == u
        end
        @test slope_kept(0.99)
        @test !slope_kept(1.01)
    end

    @testset "Oscillation between unchanged face values, p = $p" for p in 3:5
        # The published criterion looks at the face values only, so it does not see this one.
        dg = DGSEM(Burgers(), p, 10; capturing = SlopeLimiter(0))
        bump = [x * (1 - x^2) for x in dg.basis.nodes]
        u = repeat(Float64.(1:10)', p + 1) .+ 0.2 .* dg.basis.nodes .+ 5 .* bump
        interior = limit!(copy(u), dg)[:, 2:9]
        @test interior == u[:, 2:9]
        @test maximum(interior[:, 4]) > 6
    end

    @testset "Every stage is limited, p = $p" for p in 1:3
        dg = DGSEM(Burgers(), p, 20; capturing = SlopeLimiter(0))
        start = randn(Xoshiro(8), p + 1, 20)
        limited = limit!(copy(start), dg)
        @test limited != start
        @test advance!(copy(start), dg, 1e-3; steps = 0) == limited
        v = copy(start)
        advance_adaptively!(v, dg, 0; fraction = 0.5)
        @test v == limited
        for u in (advance!(copy(start), dg, 1e-3; steps = 1), (advance_adaptively!(v, dg, 1e-3; fraction = 0.5); v))
            @test limit!(copy(u), dg) ≈ u rtol = 1e-14
        end
    end

    @testset "Smooth extremum, p = $p" for p in 2:5
        # The constant bounds |u''| at the extrema. With it the limiter leaves a resolved extremum
        # alone, without it the element is flattened.
        u(dg) = sin.(coordinates(dg))
        kept, flattened = DGSEM(Burgers(), p, 40; capturing = SlopeLimiter(1)), DGSEM(Burgers(), p, 40; capturing = SlopeLimiter(0))
        @test limit!(u(kept), kept) == u(kept)
        @test limit!(u(flattened), flattened) != u(flattened)
    end
end

@testset "Modal matrix, p = $p" for p in 1:7
    basis = LobattoBasis(p)
    to_modes = modal_matrix(basis)
    # Coefficients of P_p, whose squared norm is 2 / (2p + 1).
    @test to_modes * [legendre_pair(p, x)[2] for x in basis.nodes] ≈ [zeros(p); sqrt(2 / (2p + 1))] atol = 1e-13
    @test to_modes * ones(p + 1) ≈ [sqrt(2); zeros(p)] atol = 1e-13
end

@testset "Artificial viscosity" begin
    @testset "Sensor, p = $p" for p in 1:6
        method = ModalViscosity(0.7, -1, 0.5)
        dg = DGSEM(Burgers(), p, 3; capturing = method)
        nodes = dg.basis.nodes
        centre = -4 * log10(p) - 1
        # One plus a multiple of P_p, chosen for a given log10 of the energy share of the last mode.
        function state(sensor)
            share = 10.0^sensor
            return 1 .+ sqrt(share / (1 - share) * (2p + 1)) .* [legendre_pair(p, x)[2] for x in nodes]
        end
        u = hcat(state(centre - 0.51), state(centre + 0.25), state(centre + 0.51))
        viscosity = element_viscosity!(zeros(3), u, dg, method)
        full = [0.7 * maximum(abs, u[:, e]) * element_size(dg) / p for e in 1:3]
        # Half way up from the centre the ramp has reached (1 + sin(pi / 4)) / 2.
        @test viscosity ≈ [0, full[2] * (1 + sqrt(1 / 2)) / 2, full[3]] atol = 1e-12
    end

    @testset "Second derivative, p = $p" for p in 2:5
        function second_derivative_error(n)
            dg = DGSEM(Burgers(), p, n; capturing = ModalViscosity(1, 0, 1))
            first, second = zeros(p + 1, n), zeros(p + 1, n)
            add_derivative!(first, sin.(coordinates(dg)), dg)
            add_derivative!(second, first, dg)
            return maximum(abs, second + sin.(coordinates(dg)))
        end
        # Two derivatives of a polynomial of degree p leave order p - 1.
        @test log2(second_derivative_error(32) / second_derivative_error(64)) > p - 1.2
    end

    @testset "One viscous element, p = $p" for p in 2:5
        # The scheme skips elements without viscosity. That must not change the derivative of ε u_x.
        dg = DGSEM(Burgers(), p, 8; capturing = ModalViscosity(1, -2, 1))
        plain = DGSEM(Burgers(), p, 8)
        for rough in (1, 4, 8)
            u = 2 .+ 0.01 .* sin.(coordinates(dg))
            u[:, rough] .+= randn(Xoshiro(11), p + 1)
            viscosity = element_viscosity!(zeros(8), u, dg, dg.capturing)
            @test findall(>(0), viscosity) == [rough]
            gradient = add_derivative!(zeros(p + 1, 8), u, dg)
            expected = add_derivative!(zeros(p + 1, 8), gradient .* viscosity', dg)
            @test derivative(u, dg) - derivative(u, plain) ≈ expected rtol = 1e-10
            @test count(>(1e-10), vec(maximum(abs, expected; dims = 1))) == 3
        end
    end

    @testset "Never adds energy, p = $p" for p in 1:6
        rng = Xoshiro(4)
        dg = DGSEM(Burgers(), p, 10; capturing = ModalViscosity(1, -2, 1))
        plain = DGSEM(Burgers(), p, 10)
        for _ in 1:20
            u = randn(rng, p + 1, 10)
            viscous = derivative(u, dg) - derivative(u, plain)
            @test maximum(abs, viscous) > 0
            @test integral(u .* viscous, dg) < 0
        end
    end

    @testset "Largest stable viscous step, p = $p" for p in 1:6
        # Heat equation with unit viscosity, from a state that contains all modes.
        function growth(fraction)
            dg = DGSEM(Burgers(), p, 24; capturing = ModalViscosity(1, 0, 1))
            buffer = zeros(p + 1, 24)
            function heat!(du, u, t)
                add_derivative!(fill!(buffer, 0), u, dg)
                add_derivative!(fill!(du, 0), buffer, dg)
            end
            u = randn(Xoshiro(5), p + 1, 24)
            start = norm(u)
            method, dt = SSPRK3(u), fraction * stable_viscous_step(dg.basis) * element_size(dg)^2
            foreach(_ -> step!(u, method, heat!, 0.0, dt), 1:2000)
            return norm(u) / start
        end
        @test growth(0.99) < 1.5
        @test growth(1.02) > 100
    end
end

@testset "Subcell blending" begin
    @testset "Shares, p = $p" for p in 2:6
        dg = DGSEM(Burgers(), p, 8; capturing = SubcellBlending(1))
        u = ones(p + 1, 8)
        last_mode = [legendre_pair(p, x)[2] for x in dg.basis.nodes]
        # At the threshold the share is one half, and a neighbour gets half of that.
        threshold = 0.5 * 10^(-1.8 * (p + 1)^0.25)
        u[:, 3] .+= sqrt(threshold / (1 - threshold) * (2p + 1)) .* last_mode
        @test blending_shares!(dg, u, dg.capturing) ≈ [0, 1 / 4, 1 / 2, 1 / 4, 0, 0, 0, 0] atol = 1e-10
        # A large share is cut off at the chosen bound, and the second highest mode counts as well.
        previous_mode = [legendre_pair(p, x)[1] for x in dg.basis.nodes]
        u[:, 3] .= 1 .+ 3 .* previous_mode
        @test blending_shares!(dg, u, SubcellBlending(0.7))[3] == 0.7
    end

    @testset "Smooth solution with p = 1" begin
        # The second highest mode is the mean here. Counting it would blend everywhere.
        dg = DGSEM(Burgers(), 1, 64; capturing = SubcellBlending(1))
        @test all(iszero, blending_shares!(dg, 2 .+ sin.(coordinates(dg)), dg.capturing))
    end

    @testset "Full share is a monotone finite volume scheme, p = $p" for p in 2:6
        rng = Xoshiro(6)
        dg = DGSEM(Burgers(), p, 12; capturing = SubcellBlending(1))
        for _ in 1:50
            u = randn(rng, p + 1, 12)
            # Elements that keep a part of the high-order scheme need not obey the bound.
            shares = copy(blending_shares!(dg, u, dg.capturing))
            dt = dg.basis.weights[1] / 2 * element_size(dg) / (2 * maximum(abs, u))
            after = u + dt * derivative(u, dg)
            @test count(==(1), shares) > 0
            for e in findall(==(1), shares)
                neighbourhood = [u[end, mod1(e - 1, 12)]; u[:, e]; u[1, mod1(e + 1, 12)]]
                @test minimum(neighbourhood) - 1e-12 <= minimum(after[:, e])
                @test maximum(after[:, e]) <= maximum(neighbourhood) + 1e-12
            end
        end
    end

    @testset "No share, same scheme" begin
        u = randn(Xoshiro(7), 5, 10)
        @test derivative(u, DGSEM(Burgers(), 4, 10; capturing = SubcellBlending(0))) == derivative(u, DGSEM(Burgers(), 4, 10))
    end

    @testset "Largest stable step, p = $p, share $share" for p in 1:6, share in (0.25, 1)
        # A long run with the same share everywhere has to agree with the eigenvalues.
        dg = DGSEM(Advection(1.0), p, 24)
        f!(du, u, t) = blend!(rhs!(du, u, dg), u, dg, fill(share, 24))
        function growth(fraction)
            u = randn(Xoshiro(9), p + 1, 24)
            start = norm(u)
            method, dt = SSPRK3(u), fraction * stable_step(dg.basis; low_order_share = share) * element_size(dg)
            foreach(_ -> step!(u, method, f!, 0.0, dt), 1:2000)
            return norm(u) / start
        end
        @test growth(0.99) < 2
        @test growth(1.03) > 100
    end
end

@testset "Step limit, p = $p" for p in 1:6
    u = randn(Xoshiro(10), p + 1, 16)
    limit(method) = step_limit(DGSEM(Burgers(), p, 16; capturing = method))(u)
    basis, h, speed = LobattoBasis(p), 2pi / 16, maximum(abs, u)
    advective = stable_step(basis) * h / speed
    @test limit(NoCapturing()) ≈ advective
    # Half the limit is the largest step for which the limiter is known to work.
    @test limit(SlopeLimiter(1)) ≈ min(advective, h / speed / 2)
    @test limit(SubcellBlending(0.6)) <= stable_step(basis; low_order_share = 0.6) * h / speed
    @test limit(SubcellBlending(0.6)) > advective / 2
    method = ModalViscosity(0.8, -9, 1)
    viscous = stable_viscous_step(basis) * h^2 / (0.8 * speed * h / p)
    @test limit(method) ≈ 1 / (1 / advective + 1 / viscous)
end
