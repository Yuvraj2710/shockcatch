# Limitations

This page lists what the study does not show.

## The main points

- **The ranking belongs to these implementations.** There is one variant of each method, one set of parameters per equation, and the weak volume form throughout. Another sensor, limiter or volume form could change the order.
- **There are few cases.** Three shocked problems in one dimension and one in two, all with an ideal gas on uniform meshes.
- **Two cases have no exact solution.** Shu-Osher and the double Mach reflection are measured against finer runs of this same code. An error shared by all runs would not show.
- **Two parts have no independent check.** The slope limiter and the sensor of the viscosity do not exist in Trixi.jl. They are checked by the tests of this repository only.
- **The parameters were not chosen for strong shocks.** They come from one-dimensional problems with much weaker shocks than the double Mach reflection. That the viscosity fails there says something about these parameters as well as about the method.
- **Costs are those of this code.** Run times depend on the implementation and were measured on one type of processor.

The sections below give the details for each part of the study.

## Burgers' equation without shock capturing

- Only one space dimension, uniform meshes, periodic boundaries and one family of initial states, a constant plus a sine.
- Only the local Lax-Friedrichs flux. Another numerical flux may change which runs blow up.
- Runs end at three shock times. A run that finished could still fail later, except that the energy of the split form cannot grow, apart from errors in time.
- The weak form can gain a small amount of energy even in runs that finish, by a fraction of at most <!-- generated: energy gain, weak -->3e-07<!-- end --> here. No attempt was made to predict from this which runs blow up.
- The split form is the only control. Integrating the volume terms with more points would be another way to avoid the same instability and was not tried.
- The overshoot is measured at the nodes and against the initial range. It is a lower bound for the overshoot between the nodes and against the exact solution at the same time.
- The exact solution loses accuracy close to the time when the shock forms, because the characteristics nearly meet. All convergence results are taken at half that time.

## Shock capturing on Burgers' equation

- The comparison uses the same family of initial states, in which a single shock forms and decays. Merging shocks appear only in the tuning.
- All methods run with the weak volume form and the local Lax-Friedrichs flux. The blending was published with an entropy-stable split form, and its guarantees do not carry over to the version tested here.
- The result depends on the rule for choosing the parameters. A stricter or looser bound on the overshoot would have given other parameters, and with them another balance of overshoot, width and error.
- The parameters were chosen for p = 2 to 5. Results for p = 1, 6 and 7 use them outside that range.
- There is one variant of each method. Other sensors, such as one that leaves out the mean, and other limiters that keep more than a straight line exist and were not tried.
- The failures at a large mean and at other amplitudes are shown for p = 4 on 32 elements only.
- Shock width and overshoot depend on their definitions. The width is the region with an error above 10% of the jump, so it can be smaller than one element.
- Run times are those of this implementation on one processor type. The code avoids needless work but is not tuned for speed. The time to find the stable step once per run is not included.
- A scalar equation has no positivity to preserve and only one wave. The [Euler equations](euler.md) add both, and the ranking of the methods changes in part.

## Shock capturing on the Euler equations

- An ideal gas with γ = 1.4, uniform meshes, four cases. No case has a wall, strong rarefactions towards a vacuum, or interacting shocks. The strongest shock has a Mach number of 3, that of Shu-Osher. One of Mach 10 makes the viscosity [fail at the start](euler2d.md#why-the-viscosity-fails-at-the-start).
- Shu-Osher is compared with a fine run of this same code. An error shared by all runs of this code would not show in that comparison. A fine run of Trixi.jl with a different volume form limits this risk but uses the same type of scheme.
- The cross-check with Trixi.jl does not cover the slope limiter and the sensor of the viscosity, which Trixi does not have.
- The weak volume form is used, as for Burgers' equation. Entropy-stable split forms are the usual choice for the blending and were not compared.
- The constant of the slope limiter is poorly determined by the tuning, and the result for Shu-Osher depends strongly on it.
- The parameters were chosen with HLLC for p = 2 to 5. Results with Rusanov and for p = 1 use them outside that range.
- All error measures are taken from the density. Velocity and pressure were not evaluated separately.
- The overshoot misses oscillations inside the range of the solution. The excess variation sees them, but it also falls when waves are smeared, so the two effects can cancel.
- The positivity limiter has no guarantee when the wave speed grows within a step, and for HLLC the step used is twice the one covered by the argument for the Rusanov flux. One run fails for the first reason, none for the second.
- Run times are for the one-dimensional code on one processor type. Those for two dimensions are on [their own page](euler2d.md#cost).

## The Euler equations in two dimensions

- Square elements on a rectangle, two cases. Curved boundaries, other element shapes and local refinement are not part of the code.
- The double Mach reflection is compared with a run of this same code with the blending and the Rusanov flux. That run is only twice as fine as the finest mesh of the comparison, so the errors on that mesh are too small. An error shared by all runs, or a preference for the method used in the reference, would not show. In one dimension a fine run of Trixi.jl limited this risk. That was not repeated here.
- Trixi.jl confirms the time derivative and whole runs on coarse meshes, but not the slope limiter and the sensor of the viscosity, and its own positivity limiter was not compared.
- The parameters come from one dimension and from shocks that are much weaker. Other values may do better, and a larger viscosity ahead of the shock could avoid the failures at the start. Neither was tried.
- The slope limiter sees only the linear part of the solution in each element, and it drops all higher parts when it acts. Limiters that keep more exist and were not tried.
- The argument for positivity covers the Rusanov flux without viscosity. Runs with the viscosity have no such guarantee, and some of them fail.
- The overshoot is measured only around the incident shock, where the exact solution is known. Oscillations behind the reflected shocks enter the error but are not listed separately.
- The bend of the Mach stem is described by one number, the front at the wall. It does not disappear with HLLC up to 48 elements per unit length. Finer meshes were not run.
- The vortex was run to t = 0.5 for the order, and over one period on one mesh only.
