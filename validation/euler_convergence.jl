# Order of convergence for a density wave, a smooth exact solution of the Euler equations: density
# 1 + A sin(x - t) with velocity and pressure 1.

include("record.jl")
include("shock_measures.jl")
include("euler_cases.jl")
using ShockCatch: max_error

const CHOSEN = TOML.parsefile(joinpath(ROOT, "results", "euler_tuning.toml"))["settings"]["chosen"]
const ELEMENTS = [8, 16, 32, 64, 128]
const FLUXES = Dict("hllc" => hllc, "rusanov" => local_lax_friedrichs)

function convergence_series((amplitude, name, flux, p, limited))
    case = density_wave(amplitude)
    runs = map(ELEMENTS) do n
        dg = DGSEM(GAS, p, n; case.domain, case.boundary)
        positivity = limited ? PositivityLimiter() : NoPositivity()
        # The step shrinks fast enough for the time error to fall at the rate of the space error.
        fraction = FRACTION * (ELEMENTS[1] / n)^max(0, (p + 1) / 3 - 1)
        run = run_case(case, method_from(name, get(CHOSEN, name, nothing)), p, n, exact_density(case, p, n);
                       flux = FLUXES[flux], positivity, fraction)
        failed = run.blew_up || run.inadmissible
        return (; failed, run.corrections, run.steps, run.end_time,
                  error = failed ? NaN : max_error(density.(run.u), dg, x -> case.exact(x, case.end_time)))
    end
    errors = [r.error for r in runs]
    return Dict("amplitude" => amplitude, "method" => name, "flux" => flux, "p" => p, "positivity_limiter" => limited,
                "elements" => ELEMENTS, "max_error" => errors, "order" => log2.(errors[1:end-1] ./ errors[2:end]),
                "failed" => [r.failed for r in runs], "end_time" => [r.end_time for r in runs],
                "corrections" => [r.corrections for r in runs], "steps" => [r.steps for r in runs])
end

cases = [[(0.5, name, flux, p, false) for name in ("none", "limiter", "viscosity", "blending") for flux in ("hllc", "rusanov") for p in 1:5];
         # Close to a vacuum, so that the positivity limiter has something to do on coarse meshes.
         [(0.99, "none", "hllc", p, limited) for p in 1:5 for limited in (false, true)]]
write_result(@__FILE__, "euler_convergence.toml",
             Dict("case" => "density 1 + A sin(x - t), velocity 1, pressure 1 on [0, 2 pi]", "end_time" => density_wave(0.5).end_time,
                  "parameters" => CHOSEN, "volume_form" => "weak",
                  "fraction_of_limit" => "$FRACTION on $(ELEMENTS[1]) elements, then shrinking so that dt ~ h^max(1, (p + 1) / 3)",
                  "max_error" => "largest error of the density in the whole domain",
                  "corrections" => "elements changed by the positivity limiter, over all stages"),
             map_threads(convergence_series, cases))
