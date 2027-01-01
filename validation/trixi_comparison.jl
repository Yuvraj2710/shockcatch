# Compares this code with Trixi.jl, which was written independently and is used nowhere else. Trixi
# has no counterpart of the slope limiter and of the modal sensor of the viscosity. They are compared
# only through the parts they share: the scheme itself, the fluxes and the viscous terms.

include("record.jl")
include("shock_measures.jl")
include("euler_cases.jl")
using LinearAlgebra: norm
using Random: Xoshiro
using ShockCatch: add_derivative!, rhs!
using StaticArrays
import Trixi

const CHOSEN = TOML.parsefile(joinpath(ROOT, "results", "euler_tuning.toml"))["settings"]["chosen"]
const SHARE = CHOSEN["blending"]["largest_share"]
const FLUXES = Dict("hllc" => (hllc, Trixi.flux_hllc), "rusanov" => (local_lax_friedrichs, Trixi.flux_lax_friedrichs))
const CASES = [density_wave(0.5), SOD, LAX, SHU_OSHER]
const SEED = 20270101
const EQUATIONS = Trixi.CompressibleEulerEquations1D(GAS.gamma)

to_trixi(u) = collect(reinterpret(Float64, vec(u)))
from_trixi(v, p) = reshape(collect(reinterpret(SVector{3,Float64}, v)), p + 1, :)
relative_difference(u, reference) = norm(u - reference) / norm(reference)

# The smoothing of the blending needs the tree mesh, so the number of elements is a power of two.
trixi_mesh(case, n) = Trixi.TreeMesh(case.domain...; initial_refinement_level = Int(log2(n)), periodicity = case.boundary isa Periodic)

function trixi_problem(case, p, n, flux; share = 0.0, volume_flux = Trixi.flux_central, end_time = case.end_time)
    basis = Trixi.LobattoLegendreBasis(p)
    volume = if share == 0
        Trixi.VolumeIntegralWeakForm()
    else
        indicator = Trixi.IndicatorHennemannGassner(EQUATIONS, basis; alpha_max = share, alpha_min = 0.001, alpha_smooth = true,
                                                    variable = Trixi.density_pressure)
        Trixi.VolumeIntegralShockCapturingHG(indicator; volume_flux_dg = volume_flux, volume_flux_fv = flux)
    end
    outside(state) = Trixi.BoundaryConditionDirichlet((x, t, equations) -> state)
    boundary_conditions = case.boundary isa Periodic ? Trixi.boundary_condition_periodic :
                          (x_neg = outside(case.boundary.left), x_pos = outside(case.boundary.right))
    semi = Trixi.SemidiscretizationHyperbolic(trixi_mesh(case, n), EQUATIONS, (x, t, equations) -> SVector{3}(case.initial(x[1])),
                                              Trixi.DGSEM(basis, flux, volume); boundary_conditions)
    return Trixi.semidiscretize(semi, (0.0, end_time))
end

discretise(case, p, n, flux, share) =
    DGSEM(GAS, p, n; case.domain, case.boundary, numerical_flux = flux, capturing = share == 0 ? NoCapturing() : SubcellBlending(share))

# Time derivative of the same states

function derivative_series((case, flux, share, p))
    n, rng = 16, Xoshiro(SEED)
    mine, theirs = FLUXES[flux]
    dg, problem = discretise(case, p, n, mine, share), trixi_problem(case, p, n, theirs; share)
    states = [[initial_state(case, dg)]; [[conservative(GAS, 0.5 + rand(rng), randn(rng), 0.5 + rand(rng)) for _ in 1:p+1, _ in 1:n] for _ in 1:10]]
    differences = map(states) do u
        dv = similar(to_trixi(u))
        problem.f(dv, to_trixi(u), problem.p, 0.0)
        relative_difference(rhs!(similar(u), u, dg), from_trixi(dv, p))
    end
    return Dict("study" => "derivative", "case" => case.name, "flux" => flux, "largest_share" => share, "p" => p, "elements" => n,
                "difference" => maximum(differences))
end

# Viscous terms with a constant viscosity. Both codes use the first method of Bassi and Rebay.
function viscous_series(p)
    case, n, viscosity, rng = density_wave(0.5), 16, 0.3, Xoshiro(SEED)
    mine, theirs = FLUXES["hllc"]
    semi = Trixi.SemidiscretizationHyperbolicParabolic(trixi_mesh(case, n), (EQUATIONS, Trixi.LaplaceDiffusion1D(viscosity, EQUATIONS)),
        (x, t, equations) -> SVector{3}(case.initial(x[1])), Trixi.DGSEM(Trixi.LobattoLegendreBasis(p), theirs);
        boundary_conditions = (Trixi.boundary_condition_periodic, Trixi.boundary_condition_periodic))
    problem = Trixi.semidiscretize(semi, (0.0, 1.0))
    dg = DGSEM(GAS, p, n; case.domain, case.boundary, numerical_flux = mine, capturing = ModalViscosity(1.0, 0.0, 1.0))
    differences = map(1:10) do _
        u = [conservative(GAS, 0.5 + rand(rng), randn(rng), 0.5 + rand(rng)) for _ in 1:p+1, _ in 1:n]
        dv = similar(to_trixi(u))
        problem.f.f1(dv, to_trixi(u), problem.p, 0.0)
        gradient = viscosity * add_derivative!(zero(u), u, dg)
        relative_difference(add_derivative!(zero(u), gradient, dg), from_trixi(dv, p))
    end
    return Dict("study" => "viscous terms", "p" => p, "elements" => n, "viscosity" => viscosity, "difference" => maximum(differences))
end

# Whole runs with the same fixed step, each code with its own time integration

function run_series((case, flux, share, p, n))
    mine, theirs = FLUXES[flux]
    dg = discretise(case, p, n, mine, share)
    u = initial_state(case, dg)
    # The adaptive run only tells how many steps are needed.
    needed = advance_adaptively!(copy(u), dg, case.end_time; fraction = FRACTION)
    needed.inadmissible || needed.blew_up ? error("the run of $(case.name) for the comparison failed") : nothing
    steps = ceil(Int, 1.2 * needed.steps)
    problem = trixi_problem(case, p, n, theirs; share)
    # The same start for both, since the two codes take the value at a jump from different sides.
    problem.u0 .= to_trixi(u)
    solution = Trixi.solve(problem, Trixi.SimpleSSPRK33(); dt = case.end_time / steps, adaptive = false, save_everystep = false)
    solution.t[end] ≈ case.end_time || error("Trixi stopped at $(solution.t[end])")
    advance!(u, dg, case.end_time; steps)
    return Dict("study" => "run", "case" => case.name, "flux" => flux, "largest_share" => share, "p" => p, "elements" => n, "steps" => steps,
                "difference" => relative_difference(u, from_trixi(solution.u[end], p)))
end

# Reference for Shu-Osher, against a different scheme: Trixi with an entropy-stable split form

function reference_series((p, n))
    stored = TOML.parsefile(joinpath(ROOT, "results", "shu_osher_reference.toml"))["settings"]["density"]
    problem = trixi_problem(SHU_OSHER, p, n, Trixi.flux_hllc; share = 0.5, volume_flux = Trixi.flux_ranocha)
    dg = discretise(SHU_OSHER, p, n, hllc, 0.0)
    problem.u0 .= to_trixi(initial_state(SHU_OSHER, dg))
    steps = ceil(Int, 1.2 * advance_adaptively!(initial_state(SHU_OSHER, dg), discretise(SHU_OSHER, p, n, hllc, SHARE), SHU_OSHER.end_time; fraction = FRACTION).steps)
    solution = Trixi.solve(problem, Trixi.SimpleSSPRK33(); dt = SHU_OSHER.end_time / steps, adaptive = false, save_everystep = false)
    values = density_at(density.(from_trixi(solution.u[end], p)), dg, midpoints(SHU_OSHER.domain, length(stored)))
    spacing = (SHU_OSHER.domain[2] - SHU_OSHER.domain[1]) / length(stored)
    return Dict("study" => "reference", "case" => SHU_OSHER.name, "p" => p, "elements" => n, "steps" => steps, "largest_share" => 0.5,
                "volume_flux" => "flux_ranocha", "l1_distance_to_reference" => spacing * sum(abs, values - stored))
end

derivatives = [(case, flux, share, p) for case in CASES for flux in ("hllc", "rusanov") for share in (0.0, SHARE) for p in 1:5
               # For p = 1 Trixi applies the sensor to the mean as well, which always gives the full share.
               if share == 0 || p > 1]
whole_runs = [[(CASES[1], flux, 0.0, p, 16) for flux in ("hllc", "rusanov") for p in 1:5];
              [(case, flux, SHARE, p, case === SHU_OSHER ? 128 : 64) for case in CASES for flux in ("hllc", "rusanov") for p in 2:5]]
# One after the other, because Trixi uses the threads itself.
series = [derivative_series.(derivatives); viscous_series.(1:5); run_series.(whole_runs); reference_series((3, 2048))]
settings = Dict("random_states" => "density and pressure between 0.5 and 1.5, velocity normally distributed, 10 per entry",
                "difference" => "norm of the difference over the norm of the result of Trixi.jl, over all conservative variables. For derivatives the largest over the states",
                "trixi_version" => string(pkgversion(Trixi)))
write_result(@__FILE__, "trixi_comparison.toml", settings, series; seed = SEED)
for study in ("derivative", "viscous terms", "run")
    println(study, ": ", count(s -> s["study"] == study, series), " entries, largest difference ", maximum(s["difference"] for s in series if s["study"] == study))
end
println(last(series))
