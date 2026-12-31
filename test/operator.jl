using Random
using ShockCatch: Advection, Burgers, DGSEM, FluxDifferencing, WeakForm, central_flux, coordinates,
                  energy_conserving_flux, flux, integral, local_lax_friedrichs, rhs!

const FORMS = (WeakForm(), FluxDifferencing(central_flux), FluxDifferencing(energy_conserving_flux))

@testset "Fluxes" begin
    rng = Xoshiro(1)
    for _ in 1:100
        a, b = 4 .* rand(rng, 2) .- 2
        for f in (local_lax_friedrichs, central_flux, energy_conserving_flux)
            @test f(Burgers(), a, a) ≈ flux(Burgers(), a) atol = 1e-15
        end
        @test energy_conserving_flux(Burgers(), a, b) ≈ energy_conserving_flux(Burgers(), b, a) atol = 1e-15
        @test (b - a) * energy_conserving_flux(Burgers(), a, b) ≈ (b^3 - a^3) / 6 atol = 1e-14
        # Upwinding is what local Lax-Friedrichs reduces to for a linear flux.
        @test local_lax_friedrichs(Advection(2.0), a, b) ≈ 2a atol = 1e-14
    end
end

@testset "Spatial operator, p = $p" for p in 1:7
    rng = Xoshiro(p)
    elements = 9
    for form in FORMS
        dg = DGSEM(Burgers(), p, elements; volume_form = form)
        du = zeros(p + 1, elements)
        @test maximum(abs, rhs!(du, fill(1.7, p + 1, elements), dg)) < 1e-11

        # Whatever leaves one element enters its neighbour, for any state.
        for _ in 1:20
            rhs!(du, 2 .* rand(rng, p + 1, elements) .- 1, dg)
            @test abs(integral(du, dg)) < 1e-13 * integral(abs.(du), dg)
        end
    end

    # Two separate implementations that are algebraically identical on Lobatto nodes only.
    weak = DGSEM(Burgers(), p, elements)
    strong = DGSEM(Burgers(), p, elements; volume_form = FluxDifferencing(central_flux))
    for _ in 1:20
        u = 2 .* rand(rng, p + 1, elements) .- 1
        a, b = rhs!(similar(u), u, weak), rhs!(similar(u), u, strong)
        @test maximum(abs, a - b) < 1e-13 * maximum(abs, a)
    end
end

# The exact solution never gains energy. Whether the scheme can decides if a run past the shock is
# able to grow without bound.
@testset "Energy production, p = $p" for p in 1:7
    rng = Xoshiro(100 + p)
    elements = 9
    production(dg, u) = integral(u .* rhs!(similar(u), u, dg), dg)
    split = DGSEM(Burgers(), p, elements; volume_form = FluxDifferencing(energy_conserving_flux))
    weak = DGSEM(Burgers(), p, elements)

    states = [2 .* rand(rng, p + 1, elements) .- 1 for _ in 1:200]
    @test all(u -> production(split, u) < 0, states)

    # Without jumps the numerical flux dissipates nothing and only the volume terms are left.
    for u in states, e in 1:elements
        u[end, e] = u[1, mod1(e + 1, elements)]
    end
    @test all(u -> abs(production(split, u)) < 1e-12, states)
    @test any(u -> production(weak, u) > 1e-3, states)
end
