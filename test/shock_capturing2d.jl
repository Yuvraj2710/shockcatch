isdefined(@__MODULE__, :calm_field) || include("plane.jl")
using ShockCatch: DGSEM2D, LobattoBasis, PositivityLimiter, Prescribed, SSPRK3, Wall, add_derivative!, advance!, advection_spectrum,
                  amplification, coordinates, density, hllc, is_admissible, legendre_pair, limit!, local_lax_friedrichs, max_speed,
                  max_speed_any_direction, modal_energies, modal_matrix, rhs!, speed_sum, stable_step, stable_viscous_step, step!, step_limit

@testset "Energy of the modes, p = $p" for p in 1:5
    # A product of two Legendre polynomials has all its energy in one mode.
    basis = LobattoBasis(p)
    legendre(k, x) = k == 0 ? 1.0 : legendre_pair(k, x)[2]
    for k in 0:p, l in 0:p
        values = [legendre(k, x) * legendre(l, y) for x in basis.nodes, y in basis.nodes]
        energy = 4 / ((2k + 1) * (2l + 1))
        degree = max(k, l)
        @test collect(modal_energies(modal_matrix(basis), values)) ≈ energy .* [degree < p - 1, degree == p - 1, degree == p] atol = 1e-13
    end
end

@testset "Slope limiter in two dimensions, p = $p" for p in 1:5
    N, outside = p + 1, Prescribed((x, y, t) -> conservative(PLANE, 2 + 0.1x - 0.2y, 0.3, 0.2, 1.0))
    scheme(M) = DGSEM2D(PLANE, p, (4, 4); size = 0.5, capturing = SlopeLimiter(M), boundaries = ((outside, outside), (outside, outside)))
    dg = scheme(0.0)
    u = [outside.state(x, y, 0.0) for (x, y) in coordinates(dg)]
    @test limit!(copy(u), dg, 0.0) ≈ u rtol = 1e-13

    # Means with an extremum in one element. It loses its slopes and everything above them.
    nodes = dg.basis.nodes
    bump = [0.3 + 0.1a + (p > 1 ? 0.1 * (3b^2 - 1) / 2 : 0.0) for a in nodes, b in nodes]
    v = copy(u)
    v[:, :, 2, 3] .+= [SVector(b, 0.0, 0.0, 0.0) for b in bump]
    mean(w) = sum(dg.basis.weights * dg.basis.weights' .* w) / 4
    limited = limit!(copy(v), dg, 0.0)
    @test limited[:, :, 2, 3] ≈ fill(mean(v[:, :, 2, 3]), N, N)
    @test all(mean(limited[:, :, e]) ≈ mean(v[:, :, e]) for e in CartesianIndices((4, 4)))
    # A large enough constant leaves the same values alone.
    @test limit!(copy(v), scheme(10.0), 0.0) == v

    # A slope of the wrong sign in one direction is removed without an effect on the other direction.
    # Only the density changes across the domain, so the limited variable is the density.
    still(rho) = conservative(PLANE, rho, 0.0, 0.0, 1.0)
    linear(x, y, t) = still(2 + 0.1x - 0.2y)
    far = Prescribed(linear)
    dg = DGSEM2D(PLANE, p, (4, 4); size = 0.5, capturing = SlopeLimiter(0.0), boundaries = ((far, far), (far, far)))
    w = [linear(x, y, 0.0) for (x, y) in coordinates(dg)]
    centre = density(linear(0.75, 1.25, 0.0))
    w[:, :, 2, 3] = [still(centre - 0.3a - 0.05b) for a in nodes, b in nodes]
    limit!(w, dg, 0.0)
    @test w[:, :, 2, 3] ≈ [still(centre - 0.05b) for a in nodes, b in nodes] rtol = 1e-13
end

@testset "Positivity in two dimensions, p = $p" for p in 1:5
    rng, N, elements = Xoshiro(6), p + 1, (6, 5)
    weights = LobattoBasis(p).weights * LobattoBasis(p).weights'
    function rough_field()
        u = Array{SVector{4,Float64}}(undef, N, N, elements...)
        for e in CartesianIndices(elements)
            mean = conservative(PLANE, 10.0^(-3rand(rng)), 2randn(rng), 2randn(rng), 10.0^(-3rand(rng)))
            v = [mean + 2 .* randn(rng, SVector{4,Float64}) .* mean for _ in 1:N, _ in 1:N]
            u[:, :, e] = v .+ (mean - sum(weights .* v) / 4,)
        end
        return u
    end
    element_mean(u, e) = sum(weights .* u[:, :, e]) / 4
    for numerical_flux in (local_lax_friedrichs, hllc), _ in 1:10
        dg = DGSEM2D(PLANE, p, elements; size = 0.2, numerical_flux, positivity = PositivityLimiter())
        u = rough_field()
        v = limit!(copy(u), dg, 0.0)
        @test all(w -> is_admissible(PLANE, w), v)
        @test all(e -> element_mean(v, e) ≈ element_mean(u, e), CartesianIndices(elements))
        @test 0 < dg.positivity.corrections <= prod(elements)
        # Zhang and Shu: the sum of both wave speeds takes the place of the single one.
        share = numerical_flux === hllc ? 1 / 4 : 1 / 2
        speeds = maximum(w -> max_speed(PLANE, w), v) + maximum(w -> max_speed(PLANE, swap(w)), v)
        after = v + share * dg.basis.weights[1] * dg.size / speeds * rhs!(similar(v), v, dg, 0.0)
        @test all(e -> is_admissible(PLANE, element_mean(after, e)), CartesianIndices(elements))
    end
end

@testset "Stable step in two dimensions, p = $p" for p in 1:5
    basis = LobattoBasis(p)
    # Every eigenvalue is a weighted mean of two from one dimension. Their stability does not imply
    # that of the mean, because the region of stability is not convex.
    spectrum = stable_step(basis) * advection_spectrum(basis; phases = 90)
    @test all(amplification(s * a + (1 - s) * b) <= 1 + 1e-10 for a in spectrum, b in spectrum, s in 0:0.1:0.5)

    # Small waves on a fast uniform flow are carried along almost unchanged, which is linear advection.
    function growth(fraction)
        rng, flow = Xoshiro(p), conservative(PLANE, 1.0, 100.0, 100.0, 1.0)
        dg = DGSEM2D(PLANE, p, (8, 8); size = 1.0, numerical_flux = hllc)
        u = [flow + 1e-9 * randn(rng) * SVector(1.0, 100.0, 100.0, 1e4) for _ in 1:p+1, _ in 1:p+1, _ in 1:8, _ in 1:8]
        steps = 1500
        start = maximum(w -> abs(density(w) - 1), u)
        duration = fraction * step_limit(dg)(u) * 10
        for _ in 1:steps÷10
            advance!(u, dg, duration; steps = 10)
            # Further growth would only end in a negative pressure.
            maximum(w -> abs(density(w) - 1), u) > 1e4 * start && break
        end
        return maximum(w -> abs(density(w) - 1), u) / start
    end
    @test growth(0.99) < 2
    @test !(growth(1.05) < 1e3)

    # Diffusion with a constant viscosity of one in both directions.
    function diffusion_growth(fraction)
        dg = DGSEM2D(PLANE, p, (8, 8); size = 0.5)
        buffer = zeros(SVector{4,Float64}, p + 1, p + 1, 8, 8)
        outer(boundary, inside, x) = inside
        function heat!(du, u, t)
            fill!(du, zero(eltype(du)))
            for direction in (Val(1), Val(2))
                add_derivative!(fill!(buffer, zero(eltype(du))), u, dg, direction, Returns(true), outer)
                add_derivative!(du, buffer, dg, direction, Returns(true), outer)
            end
        end
        u = randn(Xoshiro(7), SVector{4,Float64}, p + 1, p + 1, 8, 8)
        start = norm(u)
        method, dt = SSPRK3(u), fraction * stable_viscous_step(basis) / 2 * 0.5^2
        foreach(_ -> step!(u, method, heat!, 0.0, dt), 1:1500)
        return norm(u) / start
    end
    @test diffusion_growth(0.99) < 1.5
    @test diffusion_growth(1.02) > 100
end

@testset "Time step with viscosity in two dimensions" begin
    # Everywhere the full viscosity of strength * speed * h / p, from a jump in every element.
    p, h, strength = 3, 0.5, 0.7
    dg = DGSEM2D(PLANE, p, (4, 4); size = h, capturing = ModalViscosity(strength, -2, 1))
    u = [conservative(PLANE, x < 0 ? 1.0 : 2.0, 0.3, 0.4, 1.0) for x in dg.basis.nodes, _ in 1:p+1, _ in 1:4, _ in 1:4]
    speed = maximum(w -> max_speed_any_direction(PLANE, w), u)
    advective = maximum(w -> speed_sum(PLANE, w), u) / (stable_step(dg.basis) * h)
    viscous = 2 * strength * speed * h / p / (stable_viscous_step(dg.basis) * h^2)
    @test step_limit(dg)(u) ≈ 1 / (advective + viscous)
end

@testset "No allocations in two dimensions, $(nameof(typeof(method)))" for method in PLANE_METHODS
    rng = Xoshiro(8)
    wall = (Wall(), Wall())
    dg = DGSEM2D(PLANE, 3, (4, 4); size = 0.5, capturing = method, numerical_flux = hllc, boundaries = (wall, wall))
    u = calm_field(rng, 4, (4, 4))
    du = similar(u)
    evaluate() = (limit!(u, dg, 0.0); rhs!(du, u, dg, 0.0); nothing)
    evaluate()
    @test (@allocated evaluate()) == 0
end
