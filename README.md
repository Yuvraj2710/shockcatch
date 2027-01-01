# ShockCatch

A nodal discontinuous Galerkin solver for hyperbolic conservation laws in one and two dimensions, written from scratch in Julia. Its purpose is to compare several shock-capturing methods on the same discretisation, including the cases where they fail.

## Status

Three shock-capturing methods are compared on Burgers' equation and on the Euler equations in one and two dimensions. The scheme is verified with exact solutions for all of them, and for the Euler equations also against Trixi.jl, an independent code.

- [Burgers' equation without shock capturing](docs/burgers.md): convergence, time step, conservation, and which runs blow up and why
- [Shock capturing on Burgers' equation](docs/shock_capturing.md): robustness, shock width, accuracy and cost of the methods, and where each one fails
- [Shock capturing on the Euler equations](docs/euler.md): the same comparison for a density wave, Sod, Lax and Shu-Osher, with positivity and the cross-check
- [The Euler equations in two dimensions](docs/euler2d.md): order for the isentropic vortex, and the methods on the double Mach reflection
- [Limitations](docs/limitations.md): what the study does not show

## Euler equations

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

The third column counts the runs that reached a negative density or pressure without a positivity limiter, over two numerical fluxes, p = 1 to 5 and four meshes. The other columns are with the positivity limiter. Error and excess variation, a measure of oscillations, are for the HLLC flux with p = 4. The overshoot is the largest for p ≥ 2. The reference for Shu-Osher is a very fine run of this code. The [full page](docs/euler.md) has the definitions.

![Density for Sod, Lax and Shu-Osher with the plain scheme and the three methods](docs/figures/euler_shock_capturing.png)

Time derivatives and whole runs agree with Trixi.jl <!-- generated: trixi version -->0.18.16<!-- end --> to a relative difference of <!-- generated: trixi runs -->5e-13<!-- end -->, for the parts that both codes have. The modal sensors do not see weak shocks here either, and the slope limiter loses the waves behind the shock of Shu-Osher.

## Two dimensions

The double Mach reflection, a shock of Mach 10 that runs over an inclined wall, with the parameters chosen in one dimension:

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

All runs in this table use the positivity limiter. Without it no method finishes this case. Error, overshoot and front are for <!-- generated: double Mach shown mesh -->p = 3 and 24 elements per unit length<!-- end -->, and an empty entry means that this run failed. There is no exact solution. The reference is a run of this same code with the blending and the Rusanov flux, <!-- generated: double Mach reference -->p = 3 and 96 elements per unit length<!-- end -->, whose front is at <!-- generated: double Mach reference front -->2.79<!-- end -->. In the runs that the viscosity finishes, on other meshes, it has the smallest error of the three methods. The blending with HLLC bends the Mach stem forward at the wall, which is a numerical defect. The [full page](docs/euler2d.md) explains why the viscosity fails and has all meshes.

![Density of the reference and of the four schemes with both fluxes](docs/figures/double_mach_reflection.png)

## Burgers' equation

<!-- generated: capturing summary -->
| method | runs that blew up | largest overshoot | shock width in elements | L1 error | run time |
| --- | --- | --- | --- | --- | --- |
| none | 27 of 105 | 54% | 0.81 to 0.92 | 1.00 | 1.0 |
| slope limiter | 0 of 105 | 10% | 1.18 to 1.27 | 2.13 | 1.1 |
| artificial viscosity | 2 of 105 | 36% | 0.87 to 0.89 | 1.62 | 3.4 |
| subcell blending | 0 of 105 | 8% | 0.52 to 0.56 | 1.04 | 2.5 |
<!-- end -->

The runs cover three initial states, p = 1 to 7 and five meshes from 16 to 128 elements. The overshoot is the largest among the runs that finished with p ≥ 2 and at least 32 elements. Width, error and run time are for 2 + sin x with p = 4, and the last two are relative to the plain scheme. The parameters were chosen on other initial states.

![Solutions and errors around the shock for the plain scheme and the three methods](docs/figures/burgers_shock_capturing.png)

Each method fails somewhere. The modal sensors of the viscosity and the blending miss a shock on top of a large mean, and that of the viscosity can also be blind when the solution is symmetric. The limiter needs a constant that depends on the scale of the solution, and its error near the shock does not improve with the degree.

## Convergence

Order of convergence between <!-- generated: finest meshes -->128 to 256<!-- end --> elements, in the largest error at half the time at which the shock forms:

<!-- generated: convergence orders -->
| p | p + 1 | 2 + sin x | sin x | sin x, away from sonic points | 0.3 + sin x | 0.3 + sin x, away from sonic points |
| --- | --- | --- | --- | --- | --- | --- |
| 1 | 2 | 1.98 | 1.00 | 1.96 | 1.13 | 1.91 |
| 2 | 3 | 2.92 | 2.71 | 2.87 | 2.09 | 3.08 |
| 3 | 4 | 3.95 | 2.99 | 3.89 | 3.22 | 3.92 |
| 4 | 5 | 4.94 | 4.53 | 4.89 | 4.03 | 4.92 |
| 5 | 6 | 5.94 | 4.97 | 5.88 | 5.61 | 6.19 |
<!-- end -->

The order p + 1 is reached where the wave speed does not vanish. Where it does, the numerical flux loses its dissipation, and the order drops locally.

## Reproducing the results

The tests need Julia 1.10 or later:

```
julia --project=. -e 'using Pkg; Pkg.test()'
```

Every number and figure comes from a file in [results](results/README.md), which also records the versions and hardware used. The scripts that write these files and the figures are in [validation](validation/README.md).
