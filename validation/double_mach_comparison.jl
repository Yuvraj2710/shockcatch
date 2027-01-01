# Compares the shock-capturing methods for the double Mach reflection, with the parameters that
# euler_tuning.jl chose in one dimension. There is no exact solution for the region of interest. The
# reference is a fine run of this same code.
#
# Takes about an hour on four threads, most of it for the reference.

include("record.jl")
include("shock_measures.jl")
include("double_mach.jl")
using Base64: base64encode

const CHOSEN = TOML.parsefile(joinpath(ROOT, "results", "euler_tuning.toml"))["settings"]["chosen"]
const METHODS = ["none", "limiter", "viscosity", "blending"]
const FLUXES = Dict("hllc" => hllc, "rusanov" => local_lax_friedrichs)
const MESHES = [(2, 12), (2, 24), (3, 12), (3, 24), (3, 48), (4, 12), (4, 24)]
const REFERENCE = ("blending", "rusanov", 3, 96, true)
const SMALLEST_STEP = 1e-3
const SHOWN = (3, 48)
method(name) = method_from(name, get(CHOSEN, name, nothing))
short(x) = round(x; sigdigits = 5)

function run_double_mach((name, flux, p, n, limited))
    positivity = limited ? PositivityLimiter() : NoPositivity()
    dg, u = double_mach(method(name), p, n; flux = FLUXES[flux], positivity)
    run = advance_adaptively!(u, dg, MACH_END_TIME; fraction = FRACTION, growth_limit = GROWTH_LIMIT, smallest_step = SMALLEST_STEP)
    finished = !run.blew_up && !run.inadmissible && !run.collapsed
    println(join((name, flux, p, n, limited, finished, run.time, run.steps), " "))
    flush(stdout)
    return (; run..., finished, corrections = limited ? positivity.corrections : 0, rho = finished ? sampled_density(u, dg) : nothing)
end

cases = [(name, flux, p, n, limited) for limited in (true, false) for (p, n) in MESHES for flux in ("hllc", "rusanov") for name in METHODS]
# The long runs first, so that no thread is left with one at the end.
order = [REFERENCE; sort(cases; by = ((name, flux, p, n, limited),) -> -n^3 * (p + 1)^4 * (limited ? 1 : 1e-6))]
outcome = Dict{Any,Any}()
waiting, guard = Channel{Any}(length(order)), ReentrantLock()
foreach(case -> put!(waiting, case), order)
close(waiting)
@sync for _ in 1:Threads.nthreads()
    Threads.@spawn for case in waiting
        result = run_double_mach(case)
        lock(() -> outcome[case] = result, guard)
    end
end
fine = outcome[REFERENCE].rho

function summary(case)
    name, flux, p, n, limited = case
    r = outcome[case]
    return Dict("method" => name, "flux" => flux, "p" => p, "elements_per_unit" => n, "positivity_limiter" => limited, "finished" => r.finished,
                "inadmissible" => r.inadmissible, "collapsed" => r.collapsed, "blew_up" => r.blew_up, "end_time" => short(r.time),
                "steps" => r.steps, "corrections" => r.corrections,
                "l1_error" => r.finished ? short(window_error(r.rho, fine)) : NaN,
                "overshoot" => r.finished ? short(incident_overshoot(r.rho)) : NaN,
                "front_at_wall" => r.finished ? short(front_at_wall(r.rho)) : NaN)
end
common = Dict("fraction_of_limit" => FRACTION, "parameters" => CHOSEN, "volume_form" => "weak", "end_time" => MACH_END_TIME, "domain" => collect(DOMAIN),
              "reference" => "method $(REFERENCE[1]), flux $(REFERENCE[2]), p = $(REFERENCE[3]), $(REFERENCE[4]) elements per unit, a run of this code")
write_result(@__FILE__, "double_mach.toml",
             merge(common, Dict("l1_error" => "integral of the difference of the density to the reference over the window, on $SAMPLES_PER_UNIT points per unit",
                                "window" => collect(WINDOW), "growth_limit" => GROWTH_LIMIT,
                                "overshoot" => "largest excess of the density over the exact range $(density(AHEAD)) to $(density(BEHIND)) around the incident shock, above y = $UNDISTURBED_ABOVE, as a fraction of that range",
                                "front_at_wall" => "largest x in the lowest row of points with more than twice the density ahead of the shock",
                                "collapsed" => "the run was ended because its step fell below $SMALLEST_STEP of the first one",
                                "inadmissible" => "the run ended early because a node had a negative density or pressure")),
             [summary(case) for case in [REFERENCE; cases]])

# Pictures for the figure, with one byte per point

const SCALE = (1.0, 23.0)
function picture(rho, (left, right), (bottom, top), every)
    values = view(rho, window_range(left, right)[1:every:end], window_range(bottom, top)[1:every:end])
    bytes = [round(UInt8, 255 * clamp((v - SCALE[1]) / (SCALE[2] - SCALE[1]), 0, 1)) for v in values]
    return Dict("x" => [left, right], "y" => [bottom, top], "size" => collect(size(bytes)), "bytes" => base64encode(vec(bytes)))
end
detail(rho) = picture(rho, (2, 3.125), (0, 0.5), 1)
shown = [(name, flux, SHOWN..., true) for name in METHODS for flux in ("hllc", "rusanov")]
pictures = [[merge(detail(outcome[c].rho), Dict("method" => c[1], "flux" => c[2], "p" => c[3], "elements_per_unit" => c[4])) for c in shown if outcome[c].finished];
            [merge(f(fine), Dict("method" => "reference", "flux" => REFERENCE[2], "p" => REFERENCE[3], "elements_per_unit" => REFERENCE[4]))
             for f in (detail, rho -> picture(rho, (0, 3.25), (0, 1), 2))]]
write_result(@__FILE__, "double_mach_pictures.toml",
             merge(common, Dict("density_scale" => collect(SCALE), "bytes" => "density at evenly spaced points, x running fastest, 0 to 255 for the scale, coded in base64")), pictures)
