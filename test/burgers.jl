using ShockCatch: Burgers, DGSEM, FluxDifferencing, SineWave, WeakForm, advance!, advance_adaptively!,
                  coordinates, element_size, energy_conserving_flux, exact_solution, integral,
                  max_error, shock_time, stable_step

@testset "Convergence, p = $p" for p in 1:5
    # Without a sonic point. Where u = 0 the numerical flux loses its dissipation and the order drops.
    wave = SineWave(2, 1)
    duration = shock_time(wave) / 2
    function final_error(elements; refine = 1)
        dg = DGSEM(Burgers(), p, elements)
        # The step shrinks fast enough for the time error to fall at the rate of the space error.
        coarsest = stable_step(dg.basis) / 4 * (2pi / 16) / 3
        dt = coarsest * (16 / elements)^max(1, (p + 1) / 3)
        u = advance!(wave.(coordinates(dg)), dg, duration; steps = refine * ceil(Int, duration / dt))
        return max_error(u, dg, x -> exact_solution(wave, x, duration))
    end
    coarse, fine = final_error(64), final_error(128)
    @test log2(coarse / fine) > p + 0.6
    @test final_error(128; refine = 2) ≈ fine rtol = 0.05
end

@testset "Conservation, p = $p" for p in 1:5, form in (WeakForm(), FluxDifferencing(energy_conserving_flux))
    wave = SineWave(2, 1)
    dg = DGSEM(Burgers(), p, 32; volume_form = form)
    u = wave.(coordinates(dg))
    before = integral(u, dg)
    # Half the shock time first, then well past it. Rounding errors that favoured one sign would add
    # up over the steps and exceed this bound.
    for duration in (0.5, 2.5)
        run = advance_adaptively!(u, dg, duration; fraction = 0.05)
        @test !run.blew_up
        @test abs(integral(u, dg) - before) < 100 * eps() * before
    end
end
