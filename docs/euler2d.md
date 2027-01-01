# The Euler equations in two dimensions

This page extends [the one-dimensional study](euler.md) to two dimensions with two cases. The isentropic vortex is smooth and measures the order of the scheme. The double Mach reflection has strong shocks and compares the shock-capturing methods.

All tables, figures and measured numbers on this page are generated from the files in `results/`.

## Summary

The double Mach reflection, with the positivity limiter:

<!-- generated: double Mach matrix -->
| flux | method | runs that finish | L1 error | overshoot | front at the wall | ns per step and unknown |
| --- | --- | --- | --- | --- | --- | --- |
| HLLC | none | 1 of 7 |  |  |  | 30 |
|  | slope limiter | 7 of 7 | 0.65 | 6.2% | 2.78 | 37 |
|  | artificial viscosity | 4 of 7 |  |  |  | 70 |
|  | subcell blending | 7 of 7 | 0.81 | 2.0% | 3.01 | 55 |
| Rusanov | none | 2 of 7 | 0.57 | 11.1% | 2.81 | 24 |
|  | slope limiter | 7 of 7 | 0.75 | 6.0% | 2.78 | 32 |
|  | artificial viscosity | 4 of 7 |  |  |  | 63 |
|  | subcell blending | 7 of 7 | 0.72 | 1.1% | 2.79 | 44 |
<!-- end -->

The third column covers p = 2 to 4 on several meshes. L1 error, overshoot and the front of the shock at the wall are for <!-- generated: double Mach shown mesh -->p = 3 and 24 elements per unit length<!-- end -->, and an empty entry means that this run failed. The error is measured against a fine run of this same code, whose front is at <!-- generated: double Mach reference front -->2.79<!-- end -->.

- Without the positivity limiter all <!-- generated: double Mach runs -->56<!-- end --> runs of the double Mach reflection end in the first step, whatever the method. In one dimension the slope limiter and the blending never needed it.
- With the positivity limiter the slope limiter and the blending finish every run.
- Where the artificial viscosity finishes, it has the smallest error of the three methods. But it can fail in the first two steps. Whether it does depends on where the initial jump lies in its element, see [below](#why-the-viscosity-fails-at-the-start).
- The blending with HLLC bends the Mach stem forward at the wall, and a finer mesh does not cure it. With the Rusanov flux this does not happen.
- For the vortex the scheme reaches the order p + 1 if no wave speed vanishes. With the usual parameters of this test some do, and the order is lower.

## Scheme

The elements are squares, and the solution is a polynomial of degree p in each direction on the tensor product of the Legendre-Gauss-Lobatto nodes. Each direction uses the one-dimensional operator. For the second direction the two momentum components are swapped, so both use the same numerical flux. Time integration and volume form are those of one dimension, and the step is again half the stable one.

- **Slope limiter.** As in the paper of Cockburn and Shu [1], the limiter looks at the linear part of the solution in both directions. If it changes one of the two slopes, all higher parts of the polynomial are dropped.
- **Sensors.** The viscosity and the blending compare the energy of the highest Legendre modes with the rest. In two dimensions a mode counts as highest if its degree is p in at least one direction.
- **Positivity limiter.** The step is limited by the sum of the wave speeds of both directions, as in the paper of Zhang and Shu [2].
- **Parameters.** All of them come from the tuning in one dimension. Nothing was tuned in two dimensions.

## Cross-check against Trixi.jl

As in one dimension, [Trixi.jl](https://github.com/trixi-framework/Trixi.jl) <!-- generated: trixi version -->0.18.16<!-- end --> serves as an independent code. The relative differences are at most:

- <!-- generated: plane trixi derivative -->5e-15<!-- end --> between time derivatives of the same states, in <!-- generated: plane trixi derivative count -->36<!-- end --> combinations of case, flux, degree and blending. They include the boundaries of the double Mach reflection.
- <!-- generated: plane trixi viscous -->8e-16<!-- end --> between the viscous terms with a constant viscosity.
- <!-- generated: plane trixi runs -->7e-15<!-- end --> between the solutions at the end of <!-- generated: plane trixi run count -->18<!-- end --> whole runs of up to <!-- generated: plane trixi most steps -->995<!-- end --> steps, with the plain scheme and the blending for the vortex and with the blending for the double Mach reflection.

For the vortex each code used its own time integration. The positivity limiter of Trixi acts at another point of each stage, and if the density is too low it scales all variables, where this code scales only the density. For the double Mach reflection both derivatives therefore ran in the time loop of this code, with its positivity limiter. The slope limiter and the sensor of the viscosity do not exist in Trixi and are checked by the tests of this repository only.

## Isentropic vortex

The vortex of Shu [3], in the form given in [4], is carried along the diagonal by a uniform flow and keeps its shape. The domain here is a square with sides of 10 around the start of the vortex, with the exact solution as the state outside, and the runs end at t = 0.5. This is the order of the plain scheme between the two finest meshes, in the root of the mean square error of the density:

<!-- generated: vortex order -->
| p | p + 1 | speed 3, HLLC | speed 3, Rusanov | speed 1, HLLC | speed 1, Rusanov |
| --- | --- | --- | --- | --- | --- |
| 1 | 2 | 1.95 | 1.98 | 1.78 | 1.99 |
| 2 | 3 | 3.00 | 2.85 | 2.53 | 2.33 |
| 3 | 4 | 4.00 | 4.03 | 3.71 | 3.77 |
| 4 | 5 | 5.01 | 4.67 | 4.50 | 4.20 |
| 5 | 6 | 5.99 | 6.32 | 5.51 | 5.79 |
<!-- end -->

In the usual test the flow has a speed of 1 in both directions. The sound speed of the surrounding gas is √1.4, about 1.18, and the vortex changes each velocity by up to 0.8. So there are lines on which one wave speed vanishes. The numerical flux has little or no dissipation there, and the order drops. With a speed of 3 no wave speed changes its sign, and HLLC gives the order p + 1. With the Rusanov flux the order is still lower for p = 2 and 4. The reason for that was not investigated. Burgers' equation shows the same effect at [sonic points](burgers.md).

The shock-capturing methods should leave a smooth solution alone. This is their mean error relative to the plain scheme, with HLLC and a speed of 1:

<!-- generated: vortex ratios -->
| p, method | 20 by 20 | 40 by 40 | 80 by 80 | 160 by 160 |
| --- | --- | --- | --- | --- |
| 1, slope limiter | 1.00 | 1.00 | 1.00 | 1.00 |
| 1, artificial viscosity | 1.07 | 1.00 | 1.00 | 1.00 |
| 1, subcell blending | 1.59 | 2.03 | 1.09 | 1.00 |
| 2, slope limiter | 1.00 | 1.00 | 1.00 | 1.00 |
| 2, artificial viscosity | 1.00 | 1.00 | 1.00 | 1.00 |
| 2, subcell blending | 11 | 30 | 53 | 1.22 |
| 3, slope limiter | 1.00 | 1.00 | 1.00 | 1.00 |
| 3, artificial viscosity | 1.00 | 1.00 | 1.00 | 1.00 |
| 3, subcell blending | 23 | 1.00 | 1.00 | 1.00 |
| 4, slope limiter | 1.00 | 1.00 | 1.00 |  |
| 4, artificial viscosity | 1.00 | 1.00 | 1.00 |  |
| 4, subcell blending | 1.00 | 1.00 | 1.00 |  |
| 5, slope limiter | 1.00 | 1.00 | 1.00 |  |
| 5, artificial viscosity | 1.00 | 1.00 | 1.00 |  |
| 5, subcell blending | 1.00 | 1.00 | 1.00 |  |
<!-- end -->

The slope limiter leaves the vortex unchanged for p ≥ 2, and for p = 1 it changes the error by less than 0.01%. The viscosity adds a visible error only on the coarsest mesh. The sensor of the blending takes the vortex for a shock on coarse meshes with p = 1 to 3, as it does for the density wave in one dimension.

After one period in a periodic square with sides of 20, with p = 3 on 40 by 40 elements and HLLC, which takes up to <!-- generated: vortex period steps -->2262<!-- end --> steps:

<!-- generated: vortex period -->
| method | mean error | largest error | relative drift, at most |
| --- | --- | --- | --- |
| none | 1.2e-04 | 2.1e-03 | 4e-13 |
| slope limiter | 1.2e-04 | 2.1e-03 | 4e-13 |
| artificial viscosity | 1.2e-04 | 2.1e-03 | 4e-13 |
| subcell blending | 2.5e-03 | 6.6e-02 | 4e-13 |
<!-- end -->

The drift is the largest relative change of the integrals of density, momentum and energy. The elements are as large as on the coarsest mesh of the table above, and the blending reacts to the vortex all the way. Its mean error is <!-- generated: vortex period ratio -->22<!-- end --> times that of the plain scheme.

## Double Mach reflection

A shock of Mach 10 runs over a wall at an angle of 60 degrees [5]. Two Mach stems form, and a jet of dense gas runs along the wall. States, boundaries and end time t = 0.2 are those in [6]. The domain is 4 long and 2 high. With the usual height of 1, a disturbance from the upper boundary reaches the region of interest [7]. Another disturbance comes from the initial jump, which is not a resolved shock. It cannot be avoided [7] and is part of all runs here.

![Density of the reference and of the four schemes with both fluxes](figures/double_mach_reflection.png)

**There is no exact solution.** The reference is a run of this same code with the blending, the Rusanov flux, <!-- generated: double Mach reference -->p = 3 and 96 elements per unit length<!-- end -->. It is only twice as fine as the finest mesh of the comparison. Errors on that mesh are therefore too small, more so for the methods that are close to the reference. The summary quotes a mesh four times coarser than the reference.

The slip line behind the triple point can roll up into small vortices that depend on the mesh and the scheme. They enter the error as well, and a difference there says little about the quality of a method.

### Robustness

With the positivity limiter, the plain scheme and the viscosity end as follows. "Negative" means a negative density or pressure. "Step collapsed" means that the stable step fell below a thousandth of its first value, because the wave speeds grew without bound:

<!-- generated: double Mach outcomes -->
| mesh | none, HLLC | none, Rusanov | artificial viscosity, HLLC | artificial viscosity, Rusanov |
| --- | --- | --- | --- | --- |
| p = 2, 12 | finished | negative at t = 0.195 | negative at t = 0.000 | negative at t = 0.000 |
| p = 2, 24 | negative at t = 0.087 | negative at t = 0.100 | negative at t = 0.000 | negative at t = 0.000 |
| p = 3, 12 | step collapsed at t = 0.158 | finished | finished | finished |
| p = 3, 24 | step collapsed at t = 0.055 | finished | negative at t = 0.000 | negative at t = 0.000 |
| p = 3, 48 | step collapsed at t = 0.028 | negative at t = 0.072 | finished | finished |
| p = 4, 12 | step collapsed at t = 0.096 | step collapsed at t = 0.140 | finished | finished |
| p = 4, 24 | step collapsed at t = 0.029 | step collapsed at t = 0.027 | finished | finished |
<!-- end -->

The slope limiter and the blending finish all runs. Unlike in one dimension they need the positivity limiter for it. Over a whole run it corrects <!-- generated: corrected share, limiter -->0.5% to 2.3%<!-- end --> of the elements per stage for the slope limiter and at most <!-- generated: corrected share, blending -->0.7%<!-- end --> for the blending.

### Why the viscosity fails at the start

The element ahead of the initial shock is constant, so it has no viscosity of its own. Its neighbour holds the jump and has a large one. The viscous flux through the common face is the mean of both sides, and it takes energy out of the element ahead. That element has very little: its pressure is less than a hundredth of that behind the shock. The mean of its pressure becomes negative, and the positivity limiter cannot repair a mean. A smaller step does not help.

The effect appears in one dimension as well. For this table the same shock ran along its normal on 50 elements, with the jump at <!-- generated: shock positions -->20<!-- end --> positions within an element. It gives the number of positions at which the viscosity failed, and where they lie as a fraction of the element:

<!-- generated: shock position -->
| p | HLLC | Rusanov |
| --- | --- | --- |
| 1 | none | none |
| 2 | 9, from 0.05 to 0.45 | 9, from 0.05 to 0.45 |
| 3 | 9, from 0.30 to 0.70 | 9, from 0.30 to 0.70 |
| 4 | 7, from 0.50 to 0.80 | 7, from 0.50 to 0.80 |
| 5 | 5, from 0.65 to 0.85 | 5, from 0.65 to 0.85 |
<!-- end -->

The other methods finish for every position, and so does the viscosity for the initial states of Sod and Lax. The jump of the double Mach reflection is inclined and crosses the elements at many positions, which makes a failure likely.

### Accuracy

L1 error of the density in the window 0 ≤ x ≤ 3, 0 ≤ y ≤ 1, relative to the reference. The first column gives the degree and the number of elements per unit length:

<!-- generated: double Mach errors -->
| mesh | none, HLLC | slope limiter, HLLC | artificial viscosity, HLLC | subcell blending, HLLC | none, Rusanov | slope limiter, Rusanov | artificial viscosity, Rusanov | subcell blending, Rusanov |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| p = 2, 12 | 0.78 | 1.30 | failed | 1.65 | failed | 1.45 | failed | 2.16 |
| p = 2, 24 | failed | 0.65 | failed | 0.98 | failed | 0.75 | failed | 1.23 |
| p = 3, 12 | failed | 1.30 | 1.03 | 1.11 | 0.94 | 1.45 | 1.01 | 1.46 |
| p = 3, 24 | failed | 0.65 | failed | 0.81 | 0.57 | 0.75 | failed | 0.72 |
| p = 3, 48 | failed | 0.31 | 0.21 | 0.66 | failed | 0.36 | 0.21 | 0.28 |
| p = 4, 12 | failed | 1.30 | 0.81 | 0.96 | failed | 1.45 | 0.79 | 1.01 |
| p = 4, 24 | failed | 0.65 | 0.36 | 0.71 | failed | 0.75 | 0.36 | 0.46 |
<!-- end -->

The viscosity has the smallest error of the three methods in every run that it finishes. The slope limiter does not profit from the degree. On the same mesh its error changes by at most <!-- generated: limiter change with degree -->0.5%<!-- end --> from p = 2 to 4, because it drops everything beyond the linear part near the shocks. With the blending the error depends on the flux, mainly through the bent Mach stem described next.

The plain scheme has small errors on some coarse meshes, as for Shu-Osher in one dimension. On the finest mesh it fails with both fluxes.

### Front at the wall

With HLLC the Mach stem can bend forward at the wall. The same defect of this flux is known from first-order schemes, as one of several numerical shock instabilities [8]. Here it appears only with the blending. The table gives the largest x that the shock has reached at the wall. For the reference it is <!-- generated: double Mach reference front -->2.79<!-- end -->:

<!-- generated: double Mach fronts -->
| mesh | none, HLLC | slope limiter, HLLC | artificial viscosity, HLLC | subcell blending, HLLC | none, Rusanov | slope limiter, Rusanov | artificial viscosity, Rusanov | subcell blending, Rusanov |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| p = 2, 12 | 2.87 | 2.80 | failed | 2.92 | failed | 2.79 | failed | 2.84 |
| p = 2, 24 | failed | 2.78 | failed | 2.93 | failed | 2.78 | failed | 2.81 |
| p = 3, 12 | failed | 2.80 | 2.80 | 2.95 | 2.78 | 2.79 | 2.79 | 2.83 |
| p = 3, 24 | failed | 2.78 | failed | 3.01 | 2.81 | 2.78 | failed | 2.79 |
| p = 3, 48 | failed | 2.77 | 2.78 | 3.02 | failed | 2.77 | 2.78 | 2.79 |
| p = 4, 12 | failed | 2.80 | 2.78 | 2.95 | failed | 2.79 | 2.78 | 2.80 |
| p = 4, 24 | failed | 2.78 | 2.78 | 3.00 | failed | 2.78 | 2.78 | 2.79 |
<!-- end -->

The blending with HLLC gives <!-- generated: bent fronts -->2.92 to 3.02<!-- end -->, and with the Rusanov flux <!-- generated: straight fronts -->2.79 to 2.84<!-- end -->. The slope limiter and the viscosity stay within <!-- generated: other fronts -->2.77 to 2.80<!-- end --> with both fluxes. The bend with HLLC is no smaller on the finest mesh than on the coarsest. This is why the reference uses the Rusanov flux.

## Cost

Nanoseconds per step and unknown for the vortex on 40 by 40 elements, with HLLC and the positivity limiter:

<!-- generated: vortex cost -->
| p | none | slope limiter | artificial viscosity | subcell blending |
| --- | --- | --- | --- | --- |
| 1 | 40 | 63 | 79 | 54 |
| 2 | 32 | 43 | 71 | 44 |
| 3 | 30 | 37 | 65 | 40 |
| 4 | 29 | 34 | 69 | 42 |
<!-- end -->

The summary has the times for the double Mach reflection with p = 3 on 12 elements per unit length up to t = 0.1. They are from one thread of an <!-- generated: plane timing processor -->Intel(R) Xeon(R) 6975P-C<!-- end --> in a GitHub runner, as the fastest of 5 repetitions. The median is at most <!-- generated: plane timing noise -->1%<!-- end --> slower.

## References

1. B. Cockburn and C.-W. Shu, The Runge-Kutta discontinuous Galerkin method for conservation laws V. Multidimensional systems, Journal of Computational Physics 141(2), 199-224, 1998. [doi:10.1006/jcph.1998.5892](https://doi.org/10.1006/jcph.1998.5892)
2. X. Zhang and C.-W. Shu, On positivity-preserving high order discontinuous Galerkin schemes for compressible Euler equations on rectangular meshes, Journal of Computational Physics 229(23), 8918-8934, 2010. [doi:10.1016/j.jcp.2010.08.016](https://doi.org/10.1016/j.jcp.2010.08.016)
3. C.-W. Shu, Essentially non-oscillatory and weighted essentially non-oscillatory schemes for hyperbolic conservation laws, in Advanced Numerical Approximation of Nonlinear Hyperbolic Equations, Lecture Notes in Mathematics 1697, 325-432, 1998. [doi:10.1007/BFb0096355](https://doi.org/10.1007/BFb0096355)
4. M. Marot-Lassauzaie and M. Bader, Mixed-precision in high-order methods: the impact of floating-point precision on the ADER-DG algorithm, [arXiv:2504.06889](https://arxiv.org/abs/2504.06889), 2025, section 4.
5. P. Woodward and P. Colella, The numerical simulation of two-dimensional fluid flow with strong shocks, Journal of Computational Physics 54(1), 115-173, 1984. [doi:10.1016/0021-9991(84)90142-6](https://doi.org/10.1016/0021-9991(84)90142-6)
6. S. Hennemann, A. M. Rueda-Ramírez, F. J. Hindenlang and G. J. Gassner, A provably entropy stable subcell shock capturing approach for high order split form DG for the compressible Euler equations, Journal of Computational Physics 426, 109935, 2021. [doi:10.1016/j.jcp.2020.109935](https://doi.org/10.1016/j.jcp.2020.109935)
7. F. Kemm, On the proper setup of the double Mach reflection as a test case for the resolution of gas dynamics codes, [arXiv:1404.6510](https://arxiv.org/abs/1404.6510), 2014.
8. S. Simon and J. C. Mandal, A simple cure for numerical shock instability in HLLC Riemann solver, [arXiv:1803.04922](https://arxiv.org/abs/1803.04922), 2018.
