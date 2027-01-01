# Shock capturing on Burgers' equation

This page compares three shock-capturing methods with each other and with the plain scheme, whose failures are described in [Burgers' equation without shock capturing](burgers.md). The equation, the weak volume form, the numerical flux, the time integration and the three initial states are the same as there. The weak form is used because it blows up, so that a method has to do more than reduce an overshoot.

All tables, figures and measured numbers on this page are generated from the files in `results/`.

## Summary

<!-- generated: capturing summary -->
| method | runs that blew up | largest overshoot | shock width in elements | L1 error | run time |
| --- | --- | --- | --- | --- | --- |
| none | 27 of 105 | 54% | 0.81 to 0.92 | 1.00 | 1.0 |
| slope limiter | 0 of 105 | 10% | 1.18 to 1.27 | 2.13 | 1.1 |
| artificial viscosity | 2 of 105 | 36% | 0.87 to 0.89 | 1.62 | 3.5 |
| subcell blending | 0 of 105 | 8% | 0.52 to 0.56 | 1.04 | 2.4 |
<!-- end -->

The first column counts all runs: three states, p = 1 to 7 and five meshes from 16 to 128 elements. The overshoot is the largest among the runs that finished with p ≥ 2 and at least 32 elements. Width, error and run time are for 2 + sin x with p = 4, and the last two are relative to the plain scheme.

- No method is best in every column, and each one fails somewhere.
- Subcell blending is the most robust here, and has the thinnest shock from p = 3 on. It costs more than twice the run time.
- The slope limiter is the cheapest and never blows up. Its error near the shock does not improve with the degree.
- Artificial viscosity keeps the overshoot to at most <!-- generated: viscosity overshoot -->NaN%<!-- end --> for p ≥ 2, except in three runs in which it does not see the shock at all. Two of them blow up like the plain scheme. It is the most expensive method.
- Where the plain scheme survives, its L1 error is usually smaller than with the limiter or the viscosity. Only the blending matches it.

## Methods

**Slope limiter**, by Cockburn and Shu [1], with the modification by Shu [2] that spares smooth extrema. In each element the two face values are compared with the differences between the means of neighbouring elements. If they are too far from the mean, the polynomial is replaced by a straight line with a limited slope. Face values within M h² of the mean are left alone. It is applied to the initial state and after every Runge-Kutta stage.

**Artificial viscosity**, by Persson and Peraire [3]. The share of the highest Legendre mode in the energy of an element decides whether a viscosity of the order of h / p is added there. Two things differ from the paper. The viscous term is discretised with the first method of Bassi and Rebay [4] instead of the local discontinuous Galerkin method, because it treats left and right alike and has no extra parameter. The viscosity is also multiplied by the largest wave speed in the element, so that it has the right unit.

**Subcell blending**, by Hennemann, Rueda-Ramírez, Hindenlang and Gassner [5]. In each element the scheme is blended with a first-order finite volume scheme on the subcells around the nodes. The share of that scheme depends on the two highest Legendre modes and has an upper bound. The constants are the published ones, except for the bound. The paper blends with an entropy-stable split form, while the weak form is used here. For p = 1 only the highest mode is used, since the second highest is the mean.

The time step is half the stable limit in all runs. For the viscosity this includes the diffusive limit, and for the blending the limit of the blended scheme, both from the eigenvalues of the linear problem. For the limiter and p = 1 it is reduced further, to the step that the theory of the limiter asks for.

## Choice of parameters

Each method has one set of parameters for all degrees and meshes. They were chosen on three other initial states, <!-- generated: tuning states -->1.5 + sin x + 0.5 sin(2x + 1), 0.2 + sin x + 0.5 sin(2x + 2.5) and -0.6 + 0.6 sin x + 0.8 sin(2x)<!-- end -->, with p = 2 to 5 on 24 and 48 elements. Their exact solution comes from the minimisation formula of Hopf [6] and Lax [7]. For a single sine it agrees with the solution by characteristics to rounding.

The rule was fixed after a first scan of these three states and before any parameter was tried in the comparison: no blow-up and an overshoot of at most <!-- generated: tuning overshoot -->5%<!-- end --> in each of the <!-- generated: tuning runs -->24<!-- end --> runs, and then the smallest geometric mean of the L1 errors before and after the shock. The plain scheme blows up in <!-- generated: tuning blow-ups -->10<!-- end --> of these runs. The scan covered <!-- generated: tuning candidates -->12 for the slope limiter, 308 for the artificial viscosity, 9 for the subcell blending<!-- end -->. It gave:

- Slope limiter: M = <!-- generated: chosen M -->3<!-- end -->.
- Artificial viscosity: strength <!-- generated: chosen strength -->0.5<!-- end -->, that is, at most this number times a h / p. The threshold for the logarithm of the modal share is -4 log10(p) with an offset of <!-- generated: chosen offset -->-3<!-- end -->, and the half width of the transition is <!-- generated: chosen half width -->0.25<!-- end -->. This half width is the smallest one scanned, but it matters little: the score with 0.5 is only <!-- generated: wider half width -->2%<!-- end --> worse.
- Subcell blending: a largest share of <!-- generated: chosen share -->0.6<!-- end -->. The published value of 0.5 misses the rule narrowly, with an overshoot of <!-- generated: published share overshoot -->5.04%<!-- end --> in one run.

## Solutions

![Solutions and errors around the shock for the plain scheme and the three methods](figures/burgers_shock_capturing.png)

The plain run for 0.3 + sin x in the middle row blows up soon after, at <!-- generated: figure blow-up -->1.74<!-- end --> shock times. The bottom row shows that none of the methods spreads the error. Five elements away from the shock, the errors of all four runs are of the same size.

## Robustness

Runs that blew up before three shock times:

<!-- generated: capturing blow-ups -->
| method | 2 + sin x | sin x | 0.3 + sin x |
| --- | --- | --- | --- |
| none | 0 of 35 | 2 of 35 | 25 of 35 |
| slope limiter | 0 of 35 | 0 of 35 | 0 of 35 |
| artificial viscosity | 0 of 35 | 2 of 35 | 0 of 35 |
| subcell blending | 0 of 35 | 0 of 35 | 0 of 35 |
<!-- end -->

Largest overshoot over the three states and five meshes, measured at eight times after the shock has formed. It is the excess over the range of the exact solution at the same time, at 50 points per element, as a fraction of that range:

<!-- generated: capturing overshoot -->
| p | none | slope limiter | artificial viscosity | subcell blending |
| --- | --- | --- | --- | --- |
| 1 | 30% | 22% | 7% | 8% |
| 2 | 38% | 15% | 36% | 6% |
| 3 | blow-up | 16% | 3% | 6% |
| 4 | blow-up | 17% | blow-up | 6% |
| 5 | blow-up | 16% | 1% | 7% |
| 6 | blow-up | 16% | blow-up | 7% |
| 7 | blow-up | 16% | 1% | 8% |
<!-- end -->

The same by mesh, for p ≥ 2:

<!-- generated: capturing overshoot by mesh -->
| elements | none | slope limiter | artificial viscosity | subcell blending |
| --- | --- | --- | --- | --- |
| 16 | blow-up | 17% | 1% | 7% |
| 32 | blow-up | 2% | 1% | 6% |
| 33 | blow-up | 10% | blow-up | 6% |
| 64 | blow-up | 0% | 2% | 8% |
| 128 | blow-up | 0% | 3% | 7% |
<!-- end -->

The overshoot of the limiter on coarse meshes comes from the constant M, since M h² is then a large part of the jump. The value on 33 elements has another cause, see below.

In all runs that finished, the integral of u changed by at most <!-- generated: capturing drift -->4e-14<!-- end --> relative to the initial integral of |u|.

## Shock width

Distance between the outermost points on either side of the shock with an error above 10% of the jump, in elements. It is the mean over the eight times, and the range is that over the meshes from 32 to 128 elements, for 2 + sin x:

<!-- generated: capturing width -->
| p | none | slope limiter | artificial viscosity | subcell blending |
| --- | --- | --- | --- | --- |
| 1 | 2.70 to 2.89 | 1.42 to 1.53 | 4.43 to 5.18 | 1.94 to 2.15 |
| 2 | 1.32 to 1.51 | 1.18 to 1.27 | 2.03 to 2.05 | 1.63 to 1.72 |
| 3 | 0.94 to 1.19 | 1.18 to 1.27 | 1.31 to 1.34 | 0.79 to 0.82 |
| 4 | 0.81 to 0.92 | 1.18 to 1.27 | 0.87 to 0.89 | 0.52 to 0.56 |
| 5 | 0.73 to 0.88 | 1.19 to 1.27 | 0.66 to 0.68 | 0.36 to 0.40 |
| 6 | 0.67 to 0.84 | 1.18 to 1.27 | 0.59 to 0.62 | 0.26 to 0.29 |
| 7 | 0.55 to 0.76 | 1.18 to 1.27 | 0.49 to 0.51 | 0.21 to 0.23 |
<!-- end -->

The width in elements hardly changes with the mesh. For the viscosity and the blending it falls with the degree, so the shock is resolved inside one element for high p. The limiter reduces the elements at the shock to straight lines, and its width stays the same.

## Accuracy

L1 error on 64 elements for 2 + sin x, as the mean over the eight times:

<!-- generated: capturing error -->
| p | none | slope limiter | artificial viscosity | subcell blending |
| --- | --- | --- | --- | --- |
| 1 | 0.135 | 0.091 | 0.263 | 0.127 |
| 2 | 0.050 | 0.069 | 0.107 | 0.093 |
| 3 | 0.036 | 0.068 | 0.075 | 0.046 |
| 4 | 0.031 | 0.068 | 0.050 | 0.033 |
| 5 | 0.027 | 0.068 | 0.038 | 0.024 |
| 6 | 0.025 | 0.068 | 0.034 | 0.019 |
| 7 | 0.023 | 0.068 | 0.029 | 0.016 |
<!-- end -->

The plain scheme finishes <!-- generated: plain finished -->78 of the 105<!-- end --> of its runs. In <!-- generated: limiter worse than none -->69<!-- end --> of them its error is smaller than that of the limiter, in <!-- generated: viscosity worse than none -->73<!-- end --> smaller than that of the viscosity, and in <!-- generated: blending worse than none -->34<!-- end --> smaller than that of the blending. Its oscillations stay close to the shock, while the limiter and the viscosity smear the shock itself. The L1 error alone would therefore be a poor argument for shock capturing.

Order of the largest error between 128 and 256 elements, before the shock forms and in the whole domain:

<!-- generated: order before -->
| p | p + 1 | none | slope limiter | artificial viscosity | subcell blending |
| --- | --- | --- | --- | --- | --- |
| 1 | 2 | 1.98 | 1.98 | 1.98 | 1.98 |
| 2 | 3 | 2.93 | 2.93 | 2.93 | 2.92 |
| 3 | 4 | 3.95 | 3.95 | 3.95 | 3.95 |
| 4 | 5 | 4.94 | 4.94 | 4.94 | 4.94 |
| 5 | 6 | 5.93 | 5.93 | 5.93 | 5.93 |
<!-- end -->

The same at 1.5 shock times, at points farther than 0.5 from the shock:

<!-- generated: order after -->
| p | p + 1 | none | slope limiter | artificial viscosity | subcell blending |
| --- | --- | --- | --- | --- | --- |
| 1 | 2 | 2.08 | 2.00 | 1.93 | 2.04 |
| 2 | 3 | 3.01 | 3.01 | 3.01 | 3.01 |
| 3 | 4 | 3.95 | 3.95 | 3.95 | 3.95 |
| 4 | 5 | 4.93 | 4.93 | 4.79 | 4.72 |
<!-- end -->

All methods keep an order of about p + 1 away from the shock. Two restrictions apply. The disturbed zone is a fixed number of elements wide, so a distance of 0.5 lies inside it on coarse meshes. For p = 4 the error at these points is <!-- generated: away error coarse -->6e-05 to 5e-04<!-- end --> on 32 elements and <!-- generated: away error finer -->1e-08 to 4e-08<!-- end --> on 64. For p = 5 the error on 256 elements is at most <!-- generated: away error p5 -->2e-12<!-- end -->, too close to rounding for an order.

Before the shock forms, a method should do nothing. On coarse meshes with low p the sensors mistake a poorly resolved smooth solution for a shock. This is the error relative to the plain scheme:

<!-- generated: coarse error ratio -->
| method | 16 elements | 32 elements | 64 elements | 128 elements |
| --- | --- | --- | --- | --- |
| slope limiter, p = 1 | 1.0 | 1.0 | 1.0 | 1.0 |
| slope limiter, p = 2 | 1.0 | 1.0 | 1.0 | 1.0 |
| artificial viscosity, p = 1 | 2.6 | 3.9 | 1.3 | 1.0 |
| artificial viscosity, p = 2 | 2.2 | 1.0 | 1.0 | 1.0 |
| subcell blending, p = 1 | 1.6 | 1.1 | 1.0 | 1.0 |
| subcell blending, p = 2 | 11.5 | 19.8 | 1.1 | 1.0 |
<!-- end -->

From p = 3 on, no method adds more than 5% to this error.

## Cost

Run time for 2 + sin x on 64 elements up to two shock times, relative to the plain scheme. The first factor is the time per step and unknown, the second the number of steps:

<!-- generated: capturing cost -->
| p | none, ns per step and unknown | slope limiter | artificial viscosity | subcell blending |
| --- | --- | --- | --- | --- |
| 1 | 29 | 1.3 × 1.98 = 2.6 | 3.1 × 1.34 = 4.2 | 2.2 × 1.31 = 2.8 |
| 2 | 24 | 1.3 × 0.94 = 1.2 | 2.8 × 1.40 = 4.0 | 2.2 × 1.24 = 2.8 |
| 3 | 20 | 1.3 × 0.95 = 1.2 | 2.9 × 1.53 = 4.5 | 2.3 × 1.24 = 2.8 |
| 4 | 30 | 1.2 × 0.95 = 1.1 | 2.4 × 1.49 = 3.5 | 1.9 × 1.25 = 2.4 |
| 5 | 26 | 1.2 × 0.95 = 1.1 | 2.4 × 1.52 = 3.7 | 2.0 × 1.29 = 2.6 |
| 6 | 25 | 1.2 × 0.95 = 1.1 | 2.4 × 1.59 = 3.9 | 2.0 × 1.33 = 2.7 |
| 7 | 16 | 1.2 × 0.95 = 1.2 | 2.9 × 1.70 = 5.0 | 2.4 × 1.36 = 3.3 |
<!-- end -->

These are times of this implementation on one thread of an <!-- generated: timing processor -->AMD EPYC 7763 64-Core Processor<!-- end --> in a GitHub runner, as the fastest of 30 repetitions. The median is at most <!-- generated: timing noise -->2%<!-- end --> slower. The limiter takes fewer steps than the plain scheme for p ≥ 2, because the overshoot of the plain scheme raises the wave speed.

## Where the methods fail

**The sensor of the viscosity can be blind.** The shock of sin x rests at x = π. On 33 elements this is the centre of an element, where the solution is odd, so its even Legendre modes vanish. For even p the highest mode is one of them, and the sensor of Persson and Peraire looks at nothing else. The viscosity therefore does not see the shock for p = 2, 4 and 6. The table shows the share at 1.1 shock times, and the overshoot at 1.1 and 3 shock times or the time of blow-up:

<!-- generated: symmetric case -->
| p | log10 share of the highest mode | none | artificial viscosity | artificial viscosity, shifted mesh | subcell blending |
| --- | --- | --- | --- | --- | --- |
| 2 | -30 | 33.9% | 34.9% | 0.2% | 0.3% |
| 3 | -2 | 12.0% | 0.3% | 0.1% | 1.2% |
| 4 | -30 | blow-up at 1.20 | blow-up at 1.22 | 0.0% | 1.0% |
| 5 | -3 | 13.1% | 0.1% | 0.1% | 2.1% |
| 6 | -30 | blow-up at 1.27 | blow-up at 1.28 | 0.0% | 0.6% |
| 7 | -4 | 13.4% | 0.0% | 0.0% | 2.3% |
<!-- end -->

Moving the mesh by a quarter of an element removes the symmetry and the failure. The blending uses the two highest modes, which its authors introduced for this reason, and does not fail. An exact symmetry is rare in practice, but common in test cases.

**A large mean hides the shock from both modal sensors.** They divide by the energy of the whole solution, including its mean. Adding a constant to the initial state only adds a uniform motion to the exact solution, but it makes the share of the highest modes smaller. Overshoot for p = 4 on 32 elements:

<!-- generated: large mean -->
| state | none | slope limiter | artificial viscosity | subcell blending |
| --- | --- | --- | --- | --- |
| 2 + sin x | 32.9% | 1.1% | 0.1% | 2.3% |
| 5 + sin x | 31.5% | 1.4% | 0.4% | 11.8% |
| 10 + sin x | 19.2% | 2.4% | 2.6% | 18.6% |
| 20 + sin x | 19.1% | 3.2% | 13.3% | 19.5% |
| 50 + sin x | 18.1% | 4.7% | 18.1% | 19.2% |
<!-- end -->

The blending already loses most of its effect at 10 + sin x, and for 50 + sin x the viscosity changes nothing. The limiter depends on differences only and keeps working.

**The constant of the limiter has a unit.** M bounds a second derivative, so its value belongs to one scale of the solution. Multiplying the initial state by a constant only rescales the exact solution and the time. Overshoot for the amplitude times (2 + sin x), again for p = 4 on 32 elements:

<!-- generated: amplitude -->
| amplitude | none | slope limiter | artificial viscosity | subcell blending |
| --- | --- | --- | --- | --- |
| 0.01 | 32.9% | 32.9% | 0.1% | 2.3% |
| 0.1 | 32.9% | 26.7% | 0.1% | 2.3% |
| 1 | 32.9% | 1.1% | 0.1% | 2.3% |
| 10 | 32.9% | 0.0% | 0.1% | 2.3% |
<!-- end -->

With small amplitudes the limiter never acts. The modal sensors use ratios and do not depend on the scale.

**The limiter looks at the face values only.** For sin x on 33 elements with p = 5 and 7, the polynomial in the element with the shock oscillates inside while its face values pass the criterion. The element is left alone, and the overshoot reaches <!-- generated: limiter on 33 elements -->10%<!-- end -->. A test reproduces this.

## References

1. B. Cockburn and C.-W. Shu, TVB Runge-Kutta local projection discontinuous Galerkin finite element method for conservation laws. II. General framework, Mathematics of Computation 52(186), 411-435, 1989. [doi:10.1090/S0025-5718-1989-0983311-4](https://doi.org/10.1090/S0025-5718-1989-0983311-4)
2. C.-W. Shu, TVB uniformly high-order schemes for conservation laws, Mathematics of Computation 49(179), 105-121, 1987. [doi:10.1090/S0025-5718-1987-0890256-5](https://doi.org/10.1090/S0025-5718-1987-0890256-5)
3. P.-O. Persson and J. Peraire, Sub-cell shock capturing for discontinuous Galerkin methods, 44th AIAA Aerospace Sciences Meeting and Exhibit, 2006. [doi:10.2514/6.2006-112](https://doi.org/10.2514/6.2006-112)
4. F. Bassi and S. Rebay, A high-order accurate discontinuous finite element method for the numerical solution of the compressible Navier-Stokes equations, Journal of Computational Physics 131(2), 267-279, 1997. [doi:10.1006/jcph.1996.5572](https://doi.org/10.1006/jcph.1996.5572)
5. S. Hennemann, A. M. Rueda-Ramírez, F. J. Hindenlang and G. J. Gassner, A provably entropy stable subcell shock capturing approach for high order split form DG for the compressible Euler equations, Journal of Computational Physics 426, 109935, 2021. [doi:10.1016/j.jcp.2020.109935](https://doi.org/10.1016/j.jcp.2020.109935)
6. E. Hopf, The partial differential equation u_t + u u_x = μ u_xx, Communications on Pure and Applied Mathematics 3(3), 201-230, 1950. [doi:10.1002/cpa.3160030302](https://doi.org/10.1002/cpa.3160030302)
7. P. D. Lax, Hyperbolic systems of conservation laws II, Communications on Pure and Applied Mathematics 10(4), 537-566, 1957. [doi:10.1002/cpa.3160100406](https://doi.org/10.1002/cpa.3160100406)
