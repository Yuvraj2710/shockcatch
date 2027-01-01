# The one run of the comparison that ends with a negative density or pressure although the positivity
# limiter is on. Repeats its last step stage by stage, to see which condition is violated.

include("record.jl")
include("shock_measures.jl")
include("euler_cases.jl")
using ShockCatch: is_admissible, limit!, max_speed, rhs!, step_limit

const DEGREE, ELEMENTS = 5, 200
dg = DGSEM(GAS, DEGREE, ELEMENTS; LAX.domain, LAX.boundary, numerical_flux = local_lax_friedrichs, positivity = PositivityLimiter())
u = initial_state(LAX, dg)
run = advance_adaptively!(u, dg, LAX.end_time; fraction = FRACTION, growth_limit = GROWTH_LIMIT)
run.inadmissible || error("this run was expected to fail")

weights = dg.basis.weights
largest(v) = maximum(state -> max_speed(GAS, state), v)
bad_means(v) = count(e -> !is_admissible(GAS, sum(weights[i] * v[i, e] for i in eachindex(weights)) / 2), axes(v, 2))
dt = FRACTION * step_limit(dg)(u)
# The theorem covers a forward Euler step with dt * speed / h up to half the first weight.
allowed = weights[1] / 2 * element_size(dg)
first_stage = u + dt * rhs!(similar(u), u, dg)
first_bad = bad_means(first_stage)
limit!(first_stage, dg)
second_stage = u + (first_stage + dt * rhs!(similar(u), first_stage, dg) - u) / 4
series = [Dict("stage" => 1, "largest_speed" => largest(u), "step_over_allowed" => dt * largest(u) / allowed, "inadmissible_means" => first_bad),
          Dict("stage" => 2, "largest_speed" => largest(first_stage), "step_over_allowed" => dt * largest(first_stage) / allowed,
               "inadmissible_means" => bad_means(second_stage))]
write_result(@__FILE__, "euler_positivity_failure.toml",
             Dict("case" => LAX.name, "method" => "none", "flux" => "rusanov", "p" => DEGREE, "elements" => ELEMENTS, "end_time" => run.time, "steps" => run.steps,
                  "largest_speed" => "of the state at the start of the stage",
                  "step_over_allowed" => "time step over the largest one covered by the theorem for that speed",
                  "inadmissible_means" => "elements whose mean has a negative density or pressure after the stage"), series)
foreach(println, series)
