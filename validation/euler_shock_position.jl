# Does it matter where in an element the initial jump lies? The comparison in euler_comparison.jl puts it
# on a face or in the middle of an element. In two dimensions an oblique shock takes every position.

include("record.jl")
include("shock_measures.jl")
include("euler_cases.jl")

const CHOSEN = TOML.parsefile(joinpath(ROOT, "results", "euler_tuning.toml"))["settings"]["chosen"]
const FLUXES = Dict("hllc" => hllc, "rusanov" => local_lax_friedrichs)
const ELEMENTS = 50
const POSITIONS = (0:19) / 20
# The shock of the double Mach reflection, seen along its normal.
const MACH_10 = riemann_case("Mach 10 shock", (8.0, 8.25, 116.5), (1.4, 0.0, 1.0); end_time = 0.04)
method(name) = method_from(name, get(CHOSEN, name, nothing))

"The same case on a mesh moved to the left, so that the jump lies at the given fraction of an element."
function moved_case(case, position)
    shift = position * (case.domain[2] - case.domain[1]) / ELEMENTS
    return Case(case.name, case.domain .- shift, case.end_time, case.initial, case.exact, case.boundary)
end

function position_series((case, name, flux, p))
    runs = map(POSITIONS) do position
        moved = moved_case(case, position)
        run_case(moved, method(name), p, ELEMENTS, exact_density(moved, p, ELEMENTS); flux = FLUXES[flux], positivity = PositivityLimiter())
    end
    failed = [r.inadmissible || r.blew_up for r in runs]
    errors = [r.error for r in runs]
    return Dict("case" => case.name, "method" => name, "flux" => flux, "p" => p, "failed_positions" => collect(POSITIONS[failed]),
                "latest_failure" => maximum((r.end_time for r in runs[failed]); init = 0.0), "l1_error" => round.(errors; sigdigits = 4),
                "corrections" => [r.corrections for r in runs])
end

cases = [(case, name, flux, p) for case in (MACH_10, SOD, LAX) for name in ("none", "limiter", "viscosity", "blending") for flux in ("hllc", "rusanov") for p in 1:5]
series = map_threads(position_series, cases)
write_result(@__FILE__, "euler_shock_position.toml",
             Dict("elements" => ELEMENTS, "positions" => collect(POSITIONS), "fraction_of_limit" => FRACTION, "parameters" => CHOSEN, "positivity_limiter" => true,
                  "position" => "distance of the initial jump from the face to its left, as a fraction of the element",
                  "failed_positions" => "positions for which the run ended with a negative density or pressure in spite of the positivity limiter",
                  "l1_error" => "integral of |density - exact| at the end time, in the order of the positions"), series)
for s in series
    isempty(s["failed_positions"]) || println(rpad(s["case"], 15), rpad(s["method"], 10), rpad(s["flux"], 8), s["p"], "  ", length(s["failed_positions"]), " ", s["failed_positions"], " latest ", s["latest_failure"])
end
