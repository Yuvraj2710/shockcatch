# Burgers' equation carried past the shock without any shock capturing: which runs blow up, how
# large the oscillations get, and whether the step size or the volume terms are responsible.

include("record.jl")
using ShockCatch: Burgers, DGSEM, FluxDifferencing, SineWave, WeakForm, advance_adaptively!, coordinates,
                  energy_conserving_flux, integral, shock_time

const ELEMENTS = [16, 32, 33, 64, 128]
const TIME = 3.0            # in units of the shock time
const FRACTIONS = [0.5, 0.125]
const GROWTH_LIMIT = 100.0  # a run counts as blown up once max|u| exceeds this many times its start
const FORMS = Dict("weak" => WeakForm(), "split" => FluxDifferencing(energy_conserving_flux))

energy(u, dg) = integral(u .^ 2 ./ 2, dg)

function run_past_shock(mean, form, p, n, fraction; keep = false, profile_time = Inf)
    wave = SineWave(mean, 1)
    dg = DGSEM(Burgers(), p, n; volume_form = FORMS[form])
    u = wave.(coordinates(dg))
    start_integral, start_energy = integral(u, dg), energy(u, dg)
    overshoot, peak_energy = 0.0, start_energy
    times, energies, profile, profile_at = Float64[], Float64[], Float64[], NaN
    function observe(u, t)
        # The exact solution never leaves the range of the initial state.
        overshoot = max(overshoot, maximum(u) - (mean + 1), (mean - 1) - minimum(u))
        peak_energy = max(peak_energy, energy(u, dg))
        if keep
            push!(times, t)
            push!(energies, energy(u, dg) / start_energy)
            isnan(profile_at) && t >= profile_time && (profile_at = t; profile = vec(copy(u)))
        end
    end
    outcome = advance_adaptively!(u, dg, TIME * shock_time(wave); fraction, growth_limit = GROWTH_LIMIT, observe)
    # The scale makes the drift comparable for the state whose integral is zero.
    scale = integral(abs.(wave.(coordinates(dg))), dg)
    summary = (blow_up_time = outcome.blew_up ? outcome.time : Inf,
               overshoot = outcome.blew_up ? NaN : overshoot / 2,
               energy_growth = outcome.blew_up ? NaN : peak_energy / start_energy,
               drift = outcome.blew_up ? NaN : abs(integral(u, dg) - start_integral) / scale,
               steps = outcome.steps)
    return keep ? (; summary, times, energies, profile, profile_at) : summary
end

function series((mean, form, p, fraction))
    runs = [run_past_shock(mean, form, p, n, fraction) for n in ELEMENTS]
    column(name) = [getproperty(r, name) for r in runs]
    return Dict("mean" => mean, "amplitude" => 1.0, "volume_form" => form, "p" => p,
                "fraction_of_limit" => fraction, "elements" => ELEMENTS,
                "blow_up_time" => column(:blow_up_time), "overshoot" => column(:overshoot),
                "energy_growth" => column(:energy_growth), "relative_drift" => column(:drift), "steps" => column(:steps))
end

settings = Dict("end_time_in_shock_times" => TIME, "growth_limit" => GROWTH_LIMIT,
                "blow_up_time" => "in shock times, inf if the run reached the end",
                "overshoot" => "largest excess at the nodes over the initial range, as a fraction of that range",
                "energy_growth" => "largest integral of u^2 / 2 over its initial value",
                "relative_drift" => "change of the integral of u over the initial integral of |u|")
cases = [(mean, form, p, c) for mean in (2.0, 0.0, 0.3) for form in ("weak", "split") for p in 1:7 for c in FRACTIONS]
write_result(@__FILE__, "burgers_unstabilised.toml", settings, map_threads(series, cases))

# Two cases in full for the figure.
const PROFILE_TIME = 1.5
function history((mean, form))
    p, n = 4, 32
    r = run_past_shock(mean, form, p, n, FRACTIONS[1]; keep = true, profile_time = PROFILE_TIME)
    # The energy changes slowly compared to the step, so a few hundred points draw the same curve.
    kept = unique([1:max(1, length(r.times) ÷ 200):length(r.times); length(r.times)])
    return Dict("mean" => mean, "amplitude" => 1.0, "volume_form" => form, "p" => p, "elements" => n,
                "times" => round.(r.times[kept]; sigdigits = 7), "energy" => round.(r.energies[kept]; sigdigits = 7),
                "profile_time" => r.profile_at, "profile" => round.(r.profile; sigdigits = 7),
                "blow_up_time" => r.summary.blow_up_time)
end
write_result(@__FILE__, "burgers_profiles.toml",
             Dict("end_time_in_shock_times" => TIME, "fraction_of_limit" => FRACTIONS[1], "growth_limit" => GROWTH_LIMIT,
                  "profile" => "nodal values, element by element", "energy" => "integral of u^2 / 2 over its initial value"),
             map_threads(history, [(2.0, "weak"), (0.3, "weak"), (0.3, "split")]))
