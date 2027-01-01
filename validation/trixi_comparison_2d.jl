# Compares the scheme in two dimensions with Trixi.jl, like trixi_comparison.jl in one. Trixi has no
# counterpart of the slope limiter and of the modal sensor of the viscosity. Its positivity limiter acts at
# another point of each stage and scales all variables where this code scales only the density. The double
# Mach reflection does not run without one, so there the time derivative of Trixi is used in the time loop
# of this code, with the positivity limiter of this code.

include("record.jl")
include("shock_measures.jl")
include("double_mach.jl")
using LinearAlgebra: norm
using Random: Xoshiro
using ShockCatch: SSPRK3, Vortex, add_derivative!, advance!, limit!, mirror, rhs!, step!, turn
using ShockCatch: exact_solution as exact_state
using StaticArrays
import Trixi

const CHOSEN = TOML.parsefile(joinpath(ROOT, "results", "euler_tuning.toml"))["settings"]["chosen"]
const SHARE = CHOSEN["blending"]["largest_share"]
const FLUXES = Dict("hllc" => (hllc, Trixi.flux_hllc), "rusanov" => (local_lax_friedrichs, Trixi.flux_lax_friedrichs))
const SEED = 20270101
const EQUATIONS = Trixi.CompressibleEulerEquations2D(GAS2D.gamma)
const VORTEX = Vortex()

relative_difference(u, reference) = norm(u - reference) / norm(reference)
random_field(rng, dg) = [conservative(GAS2D, 0.5 + rand(rng), randn(rng), randn(rng), 0.5 + rand(rng)) for _ in coordinates(dg)]

# Trixi numbers its elements along a curve. Their places in the arrays of this code follow from their centres.
function element_places(semi, dg)
    _, _, _, cache = Trixi.mesh_equations_solver_cache(semi)
    x = cache.elements.node_coordinates
    return map(axes(x, 4)) do e
        centre = (sum(extrema(view(x, 1, :, :, e))) / 2, sum(extrema(view(x, 2, :, :, e))) / 2)
        CartesianIndex(ceil.(Int, (centre .- dg.corner) ./ dg.size))
    end
end
to_trixi(u, places) = collect(reinterpret(Float64, vec(stack(view(u, :, :, e) for e in places))))
function from_trixi!(u, v, places)
    values = reshape(reinterpret(SVector{4,Float64}, v), size(u, 1), size(u, 2), :)
    for (k, e) in enumerate(places)
        u[:, :, e] = view(values, :, :, k)
    end
    return u
end

function trixi_solver(p, flux, share)
    basis = Trixi.LobattoLegendreBasis(p)
    share == 0 && return Trixi.DGSEM(basis, flux, Trixi.VolumeIntegralWeakForm())
    indicator = Trixi.IndicatorHennemannGassner(EQUATIONS, basis; alpha_max = share, alpha_min = 0.001, alpha_smooth = true, variable = Trixi.density_pressure)
    return Trixi.DGSEM(basis, flux, Trixi.VolumeIntegralShockCapturingHG(indicator; volume_flux_dg = Trixi.flux_central, volume_flux_fv = flux))
end

capturing(share) = share == 0 ? NoCapturing() : SubcellBlending(share)
start_vortex(x, t, equations) = exact_state(VORTEX, GAS2D, x[1], x[2], 0.0)

"The vortex in both codes, on n by n elements with n a power of two."
function vortex_pair(p, n, flux, share)
    mine, theirs = FLUXES[flux]
    dg = DGSEM2D(GAS2D, p, (n, n); corner = (-10, -10), size = 20 / n, numerical_flux = mine, capturing = capturing(share))
    mesh = Trixi.TreeMesh((-10.0, -10.0), (10.0, 10.0); initial_refinement_level = Int(log2(n)), periodicity = true)
    semi = Trixi.SemidiscretizationHyperbolic(mesh, EQUATIONS, start_vortex, trixi_solver(p, theirs, share); boundary_conditions = Trixi.boundary_condition_periodic)
    return dg, semi
end

# Boundaries of the double Mach reflection, written for Trixi. Its normal vectors point outwards and
# the wall is at the bottom.
prescribed(u, normal, x, t, flux, equations) = flux(u, incident_shock(x[1], x[2], t), normal, equations)
wall_behind_start(u, normal, x, t, flux, equations) =
    flux(u, x[1] < WALL_START ? incident_shock(x[1], x[2], t) : turn(Val(2), mirror(turn(Val(2), u))), normal, equations)

"The double Mach reflection in both codes. The wall has to begin inside an element, where no node is ambiguous."
function mach_pair(p, n, flux, share)
    mine, theirs = FLUXES[flux]
    isinteger(n * WALL_START) && error("the wall begins at an element corner")
    dg, u = double_mach(capturing(share), p, n; flux = mine)
    mesh = Trixi.P4estMesh(DOMAIN .* n; polydeg = 1, coordinates_min = (0.0, 0.0), coordinates_max = Float64.(DOMAIN), periodicity = false)
    conditions = (; x_neg = prescribed, x_pos = prescribed, y_neg = wall_behind_start, y_pos = prescribed)
    semi = Trixi.SemidiscretizationHyperbolic(mesh, EQUATIONS, (x, t, equations) -> incident_shock(x[1], x[2], t), trixi_solver(p, theirs, share);
                                              boundary_conditions = conditions)
    return dg, semi, u
end

# Time derivative of the same states

function derivative_difference((dg, semi), states, t)
    problem, places = Trixi.semidiscretize(semi, (0.0, 1.0)), element_places(semi, dg)
    return maximum(states) do u
        v = to_trixi(u, places)
        dv = similar(v)
        problem.f(dv, v, problem.p, t)
        relative_difference(rhs!(similar(u), u, dg, t), from_trixi!(similar(u), dv, places))
    end
end

function derivative_series((case, flux, share, p))
    rng = Xoshiro(SEED)
    pair = case == "vortex" ? vortex_pair(p, 8, flux, share) : mach_pair(p, 4, flux, share)
    dg = first(pair)
    states = [random_field(rng, dg) for _ in 1:10]
    difference = derivative_difference(pair[1:2], states, case == "vortex" ? 0.0 : 0.07)
    return Dict("study" => "derivative", "case" => case, "flux" => flux, "largest_share" => share, "p" => p, "elements" => collect(dg.elements), "difference" => difference)
end

# Viscous terms with a constant viscosity, by the first method of Bassi and Rebay in both codes

function viscous_series(p)
    n, viscosity, rng = 8, 0.3, Xoshiro(SEED)
    mine, theirs = FLUXES["hllc"]
    dg, plain = vortex_pair(p, n, "hllc", 0.0)
    semi = Trixi.SemidiscretizationHyperbolicParabolic(plain.mesh, (EQUATIONS, Trixi.LaplaceDiffusion2D(viscosity, EQUATIONS)), start_vortex, trixi_solver(p, theirs, 0.0);
                                                       boundary_conditions = (Trixi.boundary_condition_periodic, Trixi.boundary_condition_periodic))
    problem, places = Trixi.semidiscretize(semi, (0.0, 1.0)), element_places(plain, dg)
    outer(boundary, inside, x) = inside
    differences = map(1:10) do _
        u = random_field(rng, dg)
        v = to_trixi(u, places)
        dv = similar(v)
        problem.f.f1(dv, v, problem.p, 0.0)
        diffusion = zero(u)
        for direction in (Val(1), Val(2))
            gradient = viscosity * add_derivative!(zero(u), u, dg, direction, Returns(true), outer)
            add_derivative!(diffusion, gradient, dg, direction, Returns(true), outer)
        end
        relative_difference(diffusion, from_trixi!(similar(u), dv, places))
    end
    return Dict("study" => "viscous terms", "p" => p, "elements" => [n, n], "viscosity" => viscosity, "difference" => maximum(differences))
end

# Whole runs with the same fixed step

fixed_steps(dg, u, end_time) = ceil(Int, 1.2 * advance_adaptively!(copy(u), dg, end_time; fraction = FRACTION).steps)

run_entry(case, flux, share, p, dg, steps, u, theirs) =
    Dict("study" => "run", "case" => case, "flux" => flux, "largest_share" => share, "p" => p, "elements" => collect(dg.elements),
         "steps" => steps, "difference" => relative_difference(u, theirs))

"The vortex, with the time integration of each code."
function vortex_series((flux, share, p))
    end_time = 2.0
    dg, semi = vortex_pair(p, 16, flux, share)
    u, places = [exact_state(VORTEX, GAS2D, x, y, 0.0) for (x, y) in coordinates(dg)], element_places(semi, dg)
    steps = fixed_steps(dg, u, end_time)
    problem = Trixi.semidiscretize(semi, (0.0, end_time))
    problem.u0 .= to_trixi(u, places)
    solution = Trixi.solve(problem, Trixi.SimpleSSPRK33(); dt = end_time / steps, adaptive = false, save_everystep = false)
    solution.t[end] ≈ end_time || error("Trixi stopped at $(solution.t[end])")
    advance!(u, dg, end_time; steps)
    return run_entry("vortex", flux, share, p, dg, steps, u, from_trixi!(similar(u), solution.u[end], places))
end

"The double Mach reflection, with the time derivative of each code in the same time loop."
function mach_series((flux, share, p))
    dg, semi, u = mach_pair(p, 8, flux, share)
    steps, places = fixed_steps(dg, u, MACH_END_TIME), element_places(semi, dg)
    problem = Trixi.semidiscretize(semi, (0.0, MACH_END_TIME))
    derivative = similar(problem.u0)
    function their_rhs!(du, v, t)
        problem.f(derivative, to_trixi(v, places), problem.p, t)
        from_trixi!(du, derivative, places)
    end
    other, integrator, dt = limit!(copy(u), dg, 0.0), SSPRK3(u), MACH_END_TIME / steps
    for k in 1:steps
        step!(other, integrator, their_rhs!, (k - 1) * dt, dt, (v, t) -> limit!(v, dg, t))
    end
    dg.positivity.corrections = 0
    advance!(u, dg, MACH_END_TIME; steps)
    return merge(run_entry("double Mach reflection", flux, share, p, dg, steps, u, other), Dict("corrections" => dg.positivity.corrections))
end

derivatives = [(case, flux, share, p) for case in ("vortex", "double Mach reflection") for flux in ("hllc", "rusanov") for share in (0.0, SHARE) for p in 1:5
               # For p = 1 Trixi applies the sensor to the mean as well, which always gives the full share.
               if share == 0 || p > 1]
# One after the other, because Trixi uses the threads itself.
series = [derivative_series.(derivatives); viscous_series.(1:5);
          vortex_series.([(flux, share, p) for flux in ("hllc", "rusanov") for share in (0.0, SHARE) for p in 2:4]);
          mach_series.([(flux, SHARE, p) for flux in ("hllc", "rusanov") for p in 2:4])]
settings = Dict("random_states" => "density and pressure between 0.5 and 1.5, both velocities normally distributed, 10 per entry",
                "difference" => "norm of the difference over the norm of the result of Trixi.jl, over all conservative variables. For derivatives the largest over the states",
                "trixi_version" => string(pkgversion(Trixi)))
write_result(@__FILE__, "trixi_comparison_2d.toml", settings, series; seed = SEED)
for study in ("derivative", "viscous terms", "run")
    println(study, ": ", count(s -> s["study"] == study, series), " entries, largest difference ", maximum(s["difference"] for s in series if s["study"] == study))
end
foreach(s -> s["study"] == "run" && println(s["case"], " ", s["flux"], " ", s["largest_share"], " p=", s["p"], " steps ", s["steps"], " diff ", s["difference"]), series)
