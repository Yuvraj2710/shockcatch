# ShockCatch

A nodal discontinuous Galerkin solver for one-dimensional hyperbolic conservation laws, written from scratch in Julia. Its purpose is to compare several shock-capturing methods on the same discretisation, including the cases where they fail.

## Status

The scheme is verified on Burgers' equation, and three shock-capturing methods are compared on it. The Euler equations are not implemented yet.

- [Burgers' equation without shock capturing](docs/burgers.md): convergence, time step, conservation, and which runs blow up and why
- [Shock capturing on Burgers' equation](docs/shock_capturing.md): robustness, shock width, accuracy and cost of the methods, and where each one fails
- [Limitations](docs/limitations.md): what the study does not show

## Shock capturing

<!-- generated: capturing summary -->
| method | runs that blew up | largest overshoot | shock width in elements | L1 error | run time |
| --- | --- | --- | --- | --- | --- |
| none | 27 of 105 | 54% | 0.81 to 0.92 | 1.00 | 1.0 |
| slope limiter | 0 of 105 | 10% | 1.18 to 1.27 | 2.13 | 1.1 |
| artificial viscosity | 2 of 105 | 36% | 0.87 to 0.89 | 1.62 | 3.5 |
| subcell blending | 0 of 105 | 8% | 0.52 to 0.56 | 1.04 | 2.4 |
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
