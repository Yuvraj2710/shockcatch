# Shock capturing on the Euler equations

This page compares the three methods of [the Burgers study](shock_capturing.md) on the one-dimensional Euler equations of an ideal gas with γ = 1.4. The scheme is the same: weak volume form on Legendre-Gauss-Lobatto nodes, three-stage Runge-Kutta method, half the stable time step. The unknowns are density, momentum and energy. There are two numerical fluxes, Rusanov (local Lax-Friedrichs) and HLLC [1, 2, 3], and a positivity limiter [4].

All tables, figures and measured numbers on this page are generated from the files in `results/`.

## Summary

<!-- generated: euler matrix -->
| case | method | negative density or pressure | L1 error | overshoot | excess variation | ns per step and unknown |
| --- | --- | --- | --- | --- | --- | --- |
| density wave | none | 0 of 40 | 1.6e-08 | 0.1% | 0.00 | 26 |
|  | slope limiter | 0 of 40 | 1.6e-08 | 0.1% | 0.00 | 33 |
|  | artificial viscosity | 0 of 40 | 1.6e-08 | 0.1% | 0.00 | 36 |
|  | subcell blending | 0 of 40 | 1.6e-08 | 0.7% | 0.00 | 36 |
| Sod | none | 37 of 40 | 4.8e-02 | 8.5% | 2.53 | 27 |
|  | slope limiter | 0 of 40 | 3.4e-03 | 0.1% | 0.02 | 35 |
|  | artificial viscosity | 17 of 40 | 1.8e-03 | 0.9% | 0.10 | 39 |
|  | subcell blending | 0 of 40 | 2.0e-03 | 0.1% | 0.11 | 39 |
| Lax | none | 25 of 40 | 9.4e-03 | 159.9% | 5.28 | 26 |
|  | slope limiter | 0 of 40 | 1.2e-02 | 0.2% | 0.08 | 35 |
|  | artificial viscosity | 0 of 40 | 6.2e-03 | 6.7% | 0.16 | 39 |
|  | subcell blending | 0 of 40 | 7.3e-03 | 1.7% | 0.18 | 39 |
| Shu-Osher | none | 32 of 40 | 1.0e-01 | 15.6% | 1.06 | 25 |
|  | slope limiter | 0 of 40 | 7.1e-01 | 0.0% | -3.22 | 34 |
|  | artificial viscosity | 5 of 40 | 1.5e-01 | 0.0% | -0.43 | 38 |
|  | subcell blending | 0 of 40 | 2.2e-01 | 0.0% | -0.66 | 36 |
<!-- end -->

The third column counts the runs without the positivity limiter that reached a negative density or pressure and were stopped. It covers both fluxes, p = 1 to 5 and four meshes. All other columns are with the positivity limiter. Error and excess variation are for HLLC with p = 4 on 32 elements for the density wave, 100 for Sod and Lax, and 200 for Shu-Osher. The overshoot is the largest over both fluxes, all meshes and p ≥ 2. Run times are on coarser meshes for some cases, see [Cost](#cost).

- The slope limiter and the blending never reached a negative density or pressure. The positivity limiter did not change a single element in their runs.
- The viscosity fails in <!-- generated: euler viscosity failures -->22 of the 120<!-- end --> runs with a shock, always within the first <!-- generated: euler viscosity failure steps -->8<!-- end --> steps. With the positivity limiter it finishes all of them.
- The plain scheme fails in <!-- generated: euler plain failures -->94 of the 120<!-- end --> runs with a shock. The positivity limiter lets all but one of them finish, but with large oscillations, and for Sod with a wrong solution. It is no substitute for shock capturing.
- On the finest meshes the viscosity and the blending have smaller errors than the slope limiter for p ≥ 3. The difference is largest for Shu-Osher, where the limiter removes most of the waves behind the shock.
- Of these two, the viscosity has the smaller error in <!-- generated: viscosity better than blending -->86 of 96<!-- end --> runs with a shock and p ≥ 2. For Burgers' equation it was the blending.
- The smallest error is no proof of a good solution. For Shu-Osher it often belongs to the plain scheme with the positivity limiter, see [Accuracy](#accuracy).
- All three methods leave the order of the smooth wave at p + 1, but the blending damages it on coarse meshes with p = 2.

## Cases

| case | initial state (density, velocity, pressure) | domain | end time | compared with |
| --- | --- | --- | --- | --- |
| density wave | (1 + 0.5 sin x, 1, 1) | 0 to 2π, periodic | 2 | exact solution |
| Sod [5] | (1, 0, 1) left and (0.125, 0, 0.1) right of 0.5 | 0 to 1 | 0.2 | exact solution |
| Lax [6] | (0.445, 0.698, 3.528) left and (0.5, 0, 0.571) right of 0.5 | 0 to 1 | 0.1 | exact solution |
| Shu-Osher [7] | (3.857143, 2.629369, 10.333333) left and (1 + 0.2 sin 5x, 0, 1) right of -4 | -5 to 5 | 1.8 | very fine run of this code |

Data and end times of the last three are as given in [8, 9]. The exact solutions of Sod and Lax come from a Riemann solver written for this study. Its tests check the jump conditions, the constant entropy and Riemann invariant across rarefactions, and the symmetry between left and right, for random states.

**Shu-Osher has no exact solution.** The reference is a run of this same code with the blending, p = 3 and <!-- generated: reference elements -->6400<!-- end --> elements. Its distance to other fine runs shows how far it can be trusted:

<!-- generated: reference distances -->
| run | L1 distance to the reference |
| --- | --- |
| subcell blending, p = 3, 3200 elements | 0.010 |
| subcell blending, p = 3, 1600 elements | 0.027 |
| artificial viscosity, p = 3, 3200 elements | 0.005 |
| slope limiter, p = 2, 3200 elements | 0.014 |
| Trixi.jl, subcell blending with the split form, p = 3, 2048 elements | 0.021 |
<!-- end -->

The two coarser runs with the blending fit an error that is proportional to the mesh size. That would leave an error of about <!-- generated: reference uncertainty -->0.010<!-- end --> in the reference itself. The smallest error in the comparison is <!-- generated: smallest Shu-Osher error -->0.047<!-- end -->, so the differences between the best runs for this case are uncertain in the first digit.

## Cross-check against Trixi.jl

[Trixi.jl](https://github.com/trixi-framework/Trixi.jl) is an independent code with the same kind of scheme. Version <!-- generated: trixi version -->0.18.16<!-- end --> was used, pinned in `validation/Manifest.toml`. The relative differences are at most:

- <!-- generated: trixi derivative -->2e-13<!-- end --> between time derivatives of the same states, for all four cases, both fluxes, with and without blending, in <!-- generated: trixi derivative count -->72<!-- end --> combinations.
- <!-- generated: trixi viscous -->8e-16<!-- end --> between the viscous terms with a constant viscosity.
- <!-- generated: trixi runs -->5e-13<!-- end --> between the solutions at the end of <!-- generated: trixi run count -->42<!-- end --> whole runs of up to <!-- generated: trixi most steps -->3077<!-- end --> steps, in which each code used its own time integration. They cover all four cases and both fluxes with the blending, and the density wave also with the plain scheme.

Trixi has neither this slope limiter nor the modal sensor of the viscosity, so these two parts are checked by the tests of this repository only. For p = 1 the blending differs on purpose, because the sensor of Trixi then always asks for the full share.

## What changes for a system

- **Slope limiter.** It works on the characteristic variables at the mean of each element, as Cockburn and Shu describe for systems [10]. The eigenvectors are scaled to a density of one, so M bounds a second derivative of the density.
- **Artificial viscosity.** The sensor looks at the density, and the same viscosity acts on all three equations, as in the paper [11].
- **Subcell blending.** The sensor looks at the product of density and pressure, as in the paper [12].
- **Positivity limiter.** Where density or pressure at a node falls below 1e-13, the polynomial is pulled towards the mean of the element. This needs an admissible mean. For the Rusanov flux that is guaranteed if the step is small enough for the wave speed in every stage. The code adapts the step to the speed at its start only.

## Choice of parameters

The parameters for Burgers' equation were not reused. They were chosen again with the same rule, on four Riemann problems and one smooth state that do not appear in the comparison:

<!-- generated: euler tuning problems -->
| problem | left | right | width | end time |
| --- | --- | --- | --- | --- |
| rarefaction and shock | (1.2, 0.3, 2) | (0.4, -0.2, 0.3) | 1 | 0.12 |
| shock and rarefaction | (0.6, -0.4, 0.8) | (1.5, 0.5, 2.5) | 2 | 0.2 |
| two shocks | (0.7, 1, 1) | (1, -0.8, 0.6) | 1 | 0.2 |
| strong shock | (2, 1.5, 6) | (0.8, -0.3, 0.4) | 4 | 0.4 |
<!-- end -->

The smooth state is a density wave, 1.5 + 0.4 sin x + 0.3 sin(3x + 1), with velocity 0.7 and pressure 1.5. The widths differ because M has a unit. With p = 2 to 5 and two meshes each this gives <!-- generated: euler tuning runs -->40<!-- end --> runs per candidate, all with HLLC. The rule asks for an overshoot of at most <!-- generated: euler tuning overshoot -->5%<!-- end --> in each run, and then for the smallest geometric mean of the errors of the smooth and the shocked runs. The scan covered <!-- generated: euler tuning candidates -->11 for the slope limiter, 352 for the artificial viscosity, 9 for the subcell blending<!-- end -->.

One thing had to change. The first attempt asked for runs without a negative density or pressure and without the positivity limiter. No setting of the viscosity achieved that. Even the best ones failed in <!-- generated: euler fewest viscosity failures -->2<!-- end --> of these runs. All methods were therefore tuned with the positivity limiter. This was decided before the comparison was run.

- Slope limiter: M = <!-- generated: euler chosen M -->2<!-- end -->. The choice is weak. The scores for M = 5, 10 and 20 are at most <!-- generated: limiter constants nearly tied -->0.5%<!-- end --> worse.
- Artificial viscosity: strength <!-- generated: euler chosen strength -->0.35<!-- end -->, offset <!-- generated: euler chosen offset -->-2<!-- end -->, half width <!-- generated: euler chosen half width -->0.5<!-- end -->.
- Subcell blending: a largest share of <!-- generated: euler chosen share -->0.7<!-- end -->. The published value of 0.5 has an overshoot of <!-- generated: euler published share overshoot -->6.5%<!-- end --> in one run.

## Solutions

![Density for Sod, Lax and Shu-Osher with the plain scheme and the three methods](figures/euler_shock_capturing.png)

The plain scheme only gets this far because of the positivity limiter.

## Smooth solution

Order of the largest error of the density between <!-- generated: euler order meshes -->32 and 64<!-- end --> elements, without the positivity limiter:

<!-- generated: euler order -->
| p | p + 1 | none, HLLC | slope limiter, HLLC | artificial viscosity, HLLC | subcell blending, HLLC | none, Rusanov | slope limiter, Rusanov | artificial viscosity, Rusanov | subcell blending, Rusanov |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 1 | 2 | 2.00 | 2.00 | 2.00 | 2.00 | 2.00 | 2.00 | 2.00 | 1.99 |
| 2 | 3 | 2.98 | 2.98 | 2.98 | 5.95 | 2.95 | 2.95 | 2.95 | 6.23 |
| 3 | 4 | 3.99 | 3.99 | 3.99 | 3.99 | 4.01 | 4.01 | 4.01 | 4.01 |
| 4 | 5 | 4.99 | 4.99 | 4.99 | 4.99 | 4.95 | 4.95 | 4.95 | 4.95 |
| 5 | 6 | 6.06 | 6.06 | 6.05 | 6.04 | 5.92 | 5.92 | 5.94 | 6.06 |
<!-- end -->

On coarse meshes the sensor of the blending takes the wave for a shock. Its L1 error is up to <!-- generated: blending on coarse wave -->201<!-- end --> times that of the plain scheme, for p = 2. On 64 elements the sensor no longer reacts, and the error drops to that of the plain scheme. This explains the high orders for p = 2 in the table.

Close to a vacuum the positivity limiter has to act on a smooth solution. For the density 1 + 0.99 sin x, a one-dimensional form of the accuracy test of Zhang and Shu [4], this is the largest error of the plain scheme with HLLC. The number of corrected elements over all stages is in brackets:

<!-- generated: near vacuum -->
| p, positivity limiter | 8 elements | 16 elements | 32 elements | 64 elements |
| --- | --- | --- | --- | --- |
| 1, without | failed | failed | 1.6e-02 | 4.0e-03 |
| 1, with | 2.3e-01 (8) | 7.0e-02 (20) | 1.6e-02 | 4.0e-03 |
| 2, without | failed | 2.3e-03 | 3.0e-04 | 3.9e-05 |
| 2, with | 9.6e-02 (121) | 2.3e-03 | 3.0e-04 | 3.9e-05 |
| 3, without | 1.1e-03 | 6.4e-05 | 4.1e-06 | 2.6e-07 |
| 3, with | 1.1e-03 | 6.4e-05 | 4.1e-06 | 2.6e-07 |
<!-- end -->

Where the limiter does not act, it changes only the time step. For p = 3 to 5 it is never needed here.

## Robustness

Runs that reached a negative density or pressure without the positivity limiter:

<!-- generated: euler failures -->
| method | Sod, HLLC | Sod, Rusanov | Lax, HLLC | Lax, Rusanov | Shu-Osher, HLLC | Shu-Osher, Rusanov |
| --- | --- | --- | --- | --- | --- | --- |
| none | 20 of 20 | 17 of 20 | 13 of 20 | 12 of 20 | 16 of 20 | 16 of 20 |
| slope limiter | 0 of 20 | 0 of 20 | 0 of 20 | 0 of 20 | 0 of 20 | 0 of 20 |
| artificial viscosity | 7 of 20 | 10 of 20 | 0 of 20 | 0 of 20 | 2 of 20 | 3 of 20 |
| subcell blending | 0 of 20 | 0 of 20 | 0 of 20 | 0 of 20 | 0 of 20 | 0 of 20 |
<!-- end -->

**The viscosity fails at the start.** At first the jump is not a resolved shock but a discontinuity in the data. The viscosity needs time to spread it, and the first stages already undershoot. The positivity limiter solves this with at most <!-- generated: euler viscosity corrections -->3<!-- end --> corrected elements per run.

That holds for the cases on this page. It does not hold for every shock. For a shock of Mach 10 the viscosity fails in the first step in spite of the positivity limiter, if the jump lies at certain positions within its element. This was found with [the double Mach reflection](euler2d.md#why-the-viscosity-fails-at-the-start), where the cause is explained.

**The positivity limiter does not remove oscillations.** With it the plain scheme finishes all runs but one, and its overshoot reaches <!-- generated: euler plain overshoot -->160%<!-- end -->.

**The plain scheme converges to a wrong solution for Sod.** The figure shows a jump at x = 0.5 that stays where the initial one was. The fluxes on both sides agree within <!-- generated: standing jump flux -->0.0002%<!-- end --> for p ≥ 2 on 200 elements, so it satisfies the jump conditions of a shock at rest. But the gas passes from subsonic to supersonic flow there, and its entropy falls, which is the wrong direction. This is an expansion shock. Refining the mesh does not help:

<!-- generated: standing jump -->
| p | L1 error, 50 elements | L1 error, 100 elements | L1 error, 200 elements | density | Mach number | pressure / density^γ |
| --- | --- | --- | --- | --- | --- | --- |
| 1 | 0.063 | 0.069 | 0.072 | 0.68 to 0.12 | 0.40 to 7.23 | 1.00 to 0.18 |
| 2 | 0.056 | 0.054 | 0.053 | 0.64 to 0.16 | 0.46 to 3.28 | 1.00 to 0.58 |
| 3 | 0.054 | 0.052 | 0.052 | 0.64 to 0.16 | 0.47 to 3.18 | 1.00 to 0.60 |
| 4 | 0.049 | 0.048 | 0.047 | 0.63 to 0.17 | 0.48 to 2.92 | 1.00 to 0.66 |
| 5 | 0.048 | 0.047 | 0.047 | 0.63 to 0.17 | 0.48 to 2.91 | 1.00 to 0.66 |
<!-- end -->

Density, Mach number and entropy are those on the left and right of the jump on 200 elements, with HLLC. The same happens with the Rusanov flux for p ≥ 2. The weak form satisfies no discrete entropy inequality, so nothing in the plain scheme rules this out. Without the positivity limiter all runs for Sod with p ≥ 2 end early, so the limiter turns a visible failure into a plausible but wrong result. With each of the three methods the error falls with the mesh.

**The positivity limiter can fail.** The exception is Lax with the Rusanov flux, p = 5 and 200 elements. The plain scheme produces a state close to a vacuum there, and the largest wave speed grows from <!-- generated: failed speeds -->89 to 101161<!-- end --> within one step. The step was chosen for the speed at its start, so the condition of the theorem is violated in the second stage. Repeating such a step with a smaller size would cure this and is not implemented.

Where a run finishes with and without the positivity limiter, the error changes by at most <!-- generated: positivity error change -->3%<!-- end -->.

## Accuracy

L1 error of the density with HLLC and the positivity limiter, on 200 elements for Sod:

<!-- generated: Sod errors -->
| p | none | slope limiter | artificial viscosity | subcell blending |
| --- | --- | --- | --- | --- |
| 1 | 7.2e-02 | 3.0e-03 | 4.4e-03 | 4.5e-03 |
| 2 | 5.3e-02 | 1.7e-03 | 2.3e-03 | 4.0e-03 |
| 3 | 5.2e-02 | 1.7e-03 | 1.3e-03 | 1.6e-03 |
| 4 | 4.7e-02 | 1.7e-03 | 9.0e-04 | 1.0e-03 |
| 5 | 4.7e-02 | 1.7e-03 | 9.0e-04 | 8.3e-04 |
<!-- end -->

On 200 elements for Lax:

<!-- generated: Lax errors -->
| p | none | slope limiter | artificial viscosity | subcell blending |
| --- | --- | --- | --- | --- |
| 1 | 1.5e-02 | 1.0e-02 | 1.4e-02 | 1.5e-02 |
| 2 | 5.6e-03 | 6.1e-03 | 6.0e-03 | 1.5e-02 |
| 3 | 8.6e-03 | 5.9e-03 | 4.2e-03 | 5.4e-03 |
| 4 | 6.8e-03 | 5.9e-03 | 3.1e-03 | 3.8e-03 |
| 5 | 4.0e-02 | 5.9e-03 | 3.0e-03 | 3.0e-03 |
<!-- end -->

On 400 elements for Shu-Osher:

<!-- generated: Shu-Osher errors -->
| p | none | slope limiter | artificial viscosity | subcell blending |
| --- | --- | --- | --- | --- |
| 1 | 7.4e-01 | 5.6e-01 | 7.4e-01 | 7.2e-01 |
| 2 | 5.6e-02 | 3.4e-01 | 1.4e-01 | 2.4e-01 |
| 3 | 4.7e-02 | 3.3e-01 | 8.8e-02 | 1.3e-01 |
| 4 | 4.9e-02 | 3.3e-01 | 6.4e-02 | 1.0e-01 |
| 5 | 1.1e-01 | 3.3e-01 | 5.0e-02 | 7.1e-02 |
<!-- end -->

The error of the slope limiter does not improve beyond p = 2, as for Burgers' equation. The errors of the viscosity and the blending mostly keep falling.

For Shu-Osher on 400 elements the plain scheme has the smallest error for p = 2 to 4. Over all runs for this case, it is better than one of the three methods in <!-- generated: plain better for Shu-Osher -->93 of 120<!-- end --> comparisons. Its oscillations stay close to the shock, as the figure shows, while the methods also dampen the waves behind it. It only finishes because of the positivity limiter, and the same scheme gives a wrong solution for Sod.

Oscillations between the extremes of the solution do not count as overshoot. For Sod the density next to the contact and the shock lies between the two initial values, so the overshoot misses most of what happens there. The excess variation does not. It is the total variation of the density minus that of the exact solution, as a fraction of the range. For Sod on 100 elements:

<!-- generated: Sod variation -->
| p | none | slope limiter | artificial viscosity | subcell blending |
| --- | --- | --- | --- | --- |
| 1 | 1.53 | 0.12 | 0.30 | 0.19 |
| 2 | 1.62 | 0.02 | 0.07 | 0.04 |
| 3 | 2.13 | 0.02 | 0.07 | 0.05 |
| 4 | 2.53 | 0.02 | 0.10 | 0.11 |
| 5 | 3.07 | 0.02 | 0.17 | 0.17 |
<!-- end -->

For the slope limiter this stays small for every degree. The viscosity and the blending leave small oscillations, which grow with the degree from p = 3 on. A negative value, as for Shu-Osher in the summary, means that waves of the solution were lost.

### Rusanov and HLLC

L1 error with Rusanov relative to HLLC, as the geometric mean over p = 2 to 5 and two meshes:

<!-- generated: flux ratio -->
| method | Sod | Lax | Shu-Osher |
| --- | --- | --- | --- |
| slope limiter | 1.13 | 1.04 | 0.97 |
| artificial viscosity | 0.98 | 0.99 | 1.01 |
| subcell blending | 1.07 | 1.10 | 1.07 |
<!-- end -->

HLLC keeps a contact at rest sharp and Rusanov does not, but at these degrees the choice matters much less than the choice of the method. Rusanov takes <!-- generated: rusanov saving -->20% to 50%<!-- end --> less time per step.

## Cost

Nanoseconds per step and unknown for Sod on 100 elements with HLLC and the positivity limiter, and in brackets relative to the plain scheme:

<!-- generated: euler cost -->
| p | none | slope limiter | artificial viscosity | subcell blending |
| --- | --- | --- | --- | --- |
| 1 | 49 | 69 (1.4) | 67 (1.4) | 65 (1.3) |
| 2 | 35 | 49 (1.4) | 50 (1.4) | 54 (1.6) |
| 3 | 30 | 40 (1.4) | 42 (1.4) | 41 (1.4) |
| 4 | 27 | 35 (1.3) | 39 (1.5) | 39 (1.5) |
| 5 | 25 | 32 (1.3) | 39 (1.5) | 36 (1.4) |
<!-- end -->

Number of steps in the same runs:

<!-- generated: euler steps -->
| p | none | slope limiter | artificial viscosity | subcell blending |
| --- | --- | --- | --- | --- |
| 1 | 105 | 173 | 93 | 120 |
| 2 | 328 | 261 | 277 | 265 |
| 3 | 659 | 521 | 563 | 524 |
| 4 | 1092 | 869 | 942 | 875 |
| 5 | 1652 | 1303 | 1434 | 1316 |
<!-- end -->

The times are from one thread of an <!-- generated: euler timing processor -->Intel(R) Xeon(R) 6975P-C<!-- end --> in a GitHub runner, as the fastest of 15 repetitions. The median is at most <!-- generated: euler timing noise -->3%<!-- end --> slower. In the summary the density wave was timed on 32 elements and the other cases on 100. An unknown is one variable at one node.

Relative to the plain scheme, the viscosity and the blending cost less here than for Burgers' equation, probably because the fluxes take a larger part of the time. The plain scheme needs more steps for p ≥ 2, because its oscillations raise the wave speed. The condition of the positivity limiter often determines the time step, so the three methods need a similar number of steps. For the slope limiter and the blending it multiplies the steps for p ≥ 2 by <!-- generated: positivity extra steps -->1.00 to 1.80<!-- end -->, and its check adds <!-- generated: positivity extra time -->8% to 10%<!-- end --> to the time per step, which is not much more than the scatter of these timings. In these runs it never acts.

## Where the methods fail

**Weak shocks are invisible to both modal sensors.** The Burgers study found that a large mean hides a shock from them. Density and pressure always have a positive mean, so for the Euler equations this concerns every weak shock. The table shows a single shock that runs into gas at rest, with p = 4 on 100 elements, HLLC and the positivity limiter. The overshoot is relative to the jump:

<!-- generated: weak shocks -->
| pressure ratio | jump of the density | none | slope limiter | artificial viscosity | subcell blending |
| --- | --- | --- | --- | --- | --- |
| 1.01 | 1% | 12% | 2% | 12% | 12% |
| 1.03 | 2% | 17% | 1% | 17% | 17% |
| 1.1 | 7% | 16% | 0% | 16% | 15% |
| 1.3 | 21% | 15% | 0% | 8% | 7% |
| 2 | 62% | 14% | 0% | 2% | 2% |
| 4 | 150% | 162% | 0% | 2% | 1% |
| 10 | 281% | 13% | 0% | 2% | 1% |
<!-- end -->

For the two weakest shocks the viscosity and the blending change nothing at all. The slope limiter compares differences and sees them. The published sensors were kept, since the aim is to compare the methods as they are.

**The slope limiter removes fine waves.** Behind the shock of Shu-Osher the density has short waves, and the limiter cuts their extrema. This depends strongly on M. After the comparison, p = 3 was repeated with other values:

<!-- generated: limiter constant -->
| M | L1 error, 200 elements | L1 error, 400 elements | corrections for positivity |
| --- | --- | --- | --- |
| 0 | 0.725 | 0.345 | 0 |
| 2 | 0.708 | 0.332 | 0 |
| 5 | 0.679 | 0.308 | 0 |
| 10 | 0.638 | 0.272 | 0 |
| 20 | 0.566 | 0.228 | 0 |
| 50 | 0.396 | 0.173 | 0 |
| 100 | 0.257 | 0.136 | 0 |
| 200 | 0.333 | 0.121 | 0 |
| 500 | 0.293 | 0.148 | 1940 |
<!-- end -->

Much larger values than the chosen one do better here, but on the tuning problems they fail the rule. This table was not used to change M. It shows that one constant does not serve both a strong shock on a short domain and fine waves on a long one.

**The blending mistakes coarse smooth waves for shocks**, as shown above for p = 2.

## References

1. E. F. Toro, M. Spruce and W. Speares, Restoration of the contact surface in the HLL-Riemann solver, Shock Waves 4(1), 25-34, 1994. [doi:10.1007/BF01414629](https://doi.org/10.1007/BF01414629)
2. P. Batten, N. Clarke, C. Lambert and D. M. Causon, On the choice of wavespeeds for the HLLC Riemann solver, SIAM Journal on Scientific Computing 18(6), 1553-1570, 1997. [doi:10.1137/S1064827593260140](https://doi.org/10.1137/S1064827593260140)
3. B. Einfeldt, On Godunov-type methods for gas dynamics, SIAM Journal on Numerical Analysis 25(2), 294-318, 1988. [doi:10.1137/0725021](https://doi.org/10.1137/0725021)
4. X. Zhang and C.-W. Shu, On positivity-preserving high order discontinuous Galerkin schemes for compressible Euler equations on rectangular meshes, Journal of Computational Physics 229(23), 8918-8934, 2010. [doi:10.1016/j.jcp.2010.08.016](https://doi.org/10.1016/j.jcp.2010.08.016)
5. G. A. Sod, A survey of several finite difference methods for systems of nonlinear hyperbolic conservation laws, Journal of Computational Physics 27(1), 1-31, 1978. [doi:10.1016/0021-9991(78)90023-2](https://doi.org/10.1016/0021-9991(78)90023-2)
6. P. D. Lax, Weak solutions of nonlinear hyperbolic equations and their numerical computation, Communications on Pure and Applied Mathematics 7(1), 159-193, 1954. [doi:10.1002/cpa.3160070112](https://doi.org/10.1002/cpa.3160070112)
7. C.-W. Shu and S. Osher, Efficient implementation of essentially non-oscillatory shock-capturing schemes, II, Journal of Computational Physics 83(1), 32-78, 1989. [doi:10.1016/0021-9991(89)90222-2](https://doi.org/10.1016/0021-9991(89)90222-2)
8. Q. Chen, Z. Sun and Y. Xing, The Runge-Kutta discontinuous Galerkin method with compact stencils for hyperbolic conservation laws, [arXiv:2307.06471](https://arxiv.org/abs/2307.06471), 2023, examples 4.7 (Sod) and 4.9 (Shu-Osher).
9. S. R. Siva Prasad Kochi and M. Ramakrishna, A review of troubled cell indicators for discontinuous Galerkin method, [arXiv:2309.11973](https://arxiv.org/abs/2309.11973), 2023, test problem 3 (Lax).
10. B. Cockburn and C.-W. Shu, The Runge-Kutta discontinuous Galerkin method for conservation laws V. Multidimensional systems, Journal of Computational Physics 141(2), 199-224, 1998. [doi:10.1006/jcph.1998.5892](https://doi.org/10.1006/jcph.1998.5892)
11. P.-O. Persson and J. Peraire, Sub-cell shock capturing for discontinuous Galerkin methods, 44th AIAA Aerospace Sciences Meeting and Exhibit, 2006. [doi:10.2514/6.2006-112](https://doi.org/10.2514/6.2006-112)
12. S. Hennemann, A. M. Rueda-Ramírez, F. J. Hindenlang and G. J. Gassner, A provably entropy stable subcell shock capturing approach for high order split form DG for the compressible Euler equations, Journal of Computational Physics 426, 109935, 2021. [doi:10.1016/j.jcp.2020.109935](https://doi.org/10.1016/j.jcp.2020.109935)
