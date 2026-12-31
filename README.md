# ShockCatch

A nodal discontinuous Galerkin solver for one-dimensional hyperbolic conservation laws, written from scratch in Julia. Its purpose is to compare several shock-capturing methods on the same discretisation, including the cases where they fail.

## Status

The scheme is verified on Burgers' equation, and its behaviour at shocks without any shock capturing is documented. Shock-capturing methods and the Euler equations are not implemented yet.

- [Burgers' equation without shock capturing](docs/burgers.md): convergence, time step, conservation, and which runs blow up and why
- [Limitations](docs/limitations.md): what the study does not show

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
