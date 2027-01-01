# ShockCatch

[![CI](https://github.com/Yuvraj2710/shockcatch/actions/workflows/CI.yml/badge.svg)](https://github.com/Yuvraj2710/shockcatch/actions/workflows/CI.yml)

High-order discontinuous Galerkin methods oscillate or fail at shocks, and there are several established cures. This repository compares three of them on the same discretisation, with the same rule for choosing their parameters, and reports where each one fails. The solver is a nodal DG method on Legendre-Gauss-Lobatto points, written from scratch in Julia, for Burgers' equation and the Euler equations in one and two dimensions.

The three methods are the slope limiter of Cockburn and Shu, the artificial viscosity of Persson and Peraire, and the subcell blending of Hennemann, Rueda-Ramírez, Hindenlang and Gassner.

## Results

This table sums up three comparisons with <!-- generated: overview runs -->1812<!-- end --> runs in total:

<!-- generated: overview -->
|  | none | slope limiter | artificial viscosity | subcell blending |
| --- | --- | --- | --- | --- |
| Burgers: runs that blow up | 27 of 105 | 0 of 105 | 2 of 105 | 0 of 105 |
| 1D Euler with shocks: runs that fail without the positivity limiter | 94 of 120 | 0 of 120 | 22 of 120 | 0 of 120 |
| double Mach reflection: runs that finish | 3 of 14 | 14 of 14 | 8 of 14 | 14 of 14 |
| Burgers: L1 error | 3.1e-02 | 6.8e-02 | 5.0e-02 | 3.3e-02 |
| Sod: L1 error | 4.7e-02 | 1.7e-03 | 9.0e-04 | 1.0e-03 |
| Lax: L1 error | 6.8e-03 | 5.9e-03 | 3.1e-03 | 3.8e-03 |
| Shu-Osher: L1 error | 4.9e-02 | 3.3e-01 | 6.4e-02 | 1.0e-01 |
| double Mach reflection, HLLC: L1 error | failed | 0.31 | 0.21 | 0.66 |
| double Mach reflection, Rusanov: L1 error | failed | 0.36 | 0.21 | 0.28 |
| weak shock, pressure ratio 1.1: overshoot | 16% | 0% | 16% | 15% |
| smooth solutions: largest factor on the error | 1.0 | 1.0 | 2.7 | 201 |
| time per step in 1D, relative to none | 1.0 | 1.3 | 1.5 | 1.5 |
| time per step in 2D, relative to none | 1.0 | 1.2 | 2.3 | 1.8 |
<!-- end -->

The double Mach reflection runs with a positivity limiter, and so do the runs behind the errors for the Euler equations. Errors are for p = 4 in one dimension and p = 3 in two. For Burgers' equation they belong to the state 2 + sin x on 64 elements, for the other cases to the finest mesh, and in one dimension to the HLLC flux. Shu-Osher and the double Mach reflection have no exact solution, so their error is measured against a finer run of this same code. For the double Mach reflection that run is only twice as fine, which makes the errors look too small. Smooth solutions are a density wave and the isentropic vortex, with p = 2 to 5. Time per step is for Sod with p = 4 and for the double Mach reflection with p = 3.

What follows from it:

- **No method is best throughout.** The one with the smallest errors for the Euler equations is also the one that fails most often.
- **Artificial viscosity** has the smallest error of the three methods in the Euler cases of the table, though not for Burgers' equation. In one dimension it needs the positivity limiter to get through the start of some runs. For the much stronger shock of the double Mach reflection it can fail in the first two steps even with it, and the cause is [explained](docs/euler2d.md#why-the-viscosity-fails-at-the-start).
- **Subcell blending** finishes every run, and its error at shocks is mostly the smallest or the second smallest of the three. On coarse meshes it takes smooth waves for shocks. With the HLLC flux it bends the Mach stem of the double Mach reflection forward, which is a numerical defect and does not go away on finer meshes.
- **The slope limiter** finishes every run, is the cheapest, and is the only method that sees weak shocks. But it loses fine waves behind a shock, and its error at shocks does not improve beyond p = 2.
- **A positivity limiter does not replace shock capturing.** With it alone the plain scheme finishes Sod, but [converges to a wrong solution](docs/euler.md#robustness) with an expansion shock.
- **A small error does not prove a good solution.** For Shu-Osher the plain scheme has the smallest error of all, and for Sod by far the largest.

![Density of the double Mach reflection for the reference and for the four schemes with both fluxes](docs/figures/double_mach_reflection.png)

![Density for Sod, Lax and Shu-Osher with the plain scheme and the three methods](docs/figures/euler_shock_capturing.png)

## Can the numbers be trusted?

- **Exact solutions.** On smooth solutions the plain scheme converges with order p + 1. The table gives the order between two fine meshes. It holds where no wave speed vanishes, and the pages for [Burgers](docs/burgers.md#convergence) and [the vortex](docs/euler2d.md#isentropic-vortex) show how it drops otherwise.

<!-- generated: overview orders -->
| p | p + 1 | Burgers, 2 + sin x | 1D Euler, density wave | 2D Euler, vortex |
| --- | --- | --- | --- | --- |
| 1 | 2 | 1.98 | 2.00 | 1.95 |
| 2 | 3 | 2.92 | 2.98 | 3.00 |
| 3 | 4 | 3.95 | 3.99 | 4.00 |
| 4 | 5 | 4.94 | 4.99 | 5.01 |
| 5 | 6 | 5.94 | 6.06 | 5.99 |
<!-- end -->

- **Independent code.** Time derivatives and whole runs agree with Trixi.jl <!-- generated: trixi version -->0.18.16<!-- end --> to a relative difference of <!-- generated: overview agreement -->5e-13<!-- end --> in one and two dimensions. This covers the parts that both codes have, which excludes the slope limiter and the sensor of the viscosity.
- **No tuning on the test cases.** The parameters were chosen by a fixed rule on other problems. For two dimensions they were taken from one dimension unchanged.
- **No numbers typed by hand.** The tables, figures and measured values in this file and in `docs/` are generated from the files in [results](results/README.md), which record the versions and the hardware. The tests check that they match, and the build stops if the data no longer support certain statements in the text.

The main limits are few test cases, one variant of each method, and references from this same code where no exact solution exists. [Limitations](docs/limitations.md) has the full list.

## Documents

- [Burgers' equation without shock capturing](docs/burgers.md): convergence, time step, conservation, and which runs blow up and why
- [Shock capturing on Burgers' equation](docs/shock_capturing.md): the methods, the choice of their parameters, robustness, shock width, accuracy and cost
- [Shock capturing on the Euler equations](docs/euler.md): density wave, Sod, Lax and Shu-Osher, with positivity and weak shocks
- [The Euler equations in two dimensions](docs/euler2d.md): isentropic vortex and double Mach reflection
- [Limitations](docs/limitations.md): what the study does not show

## Using the code

Julia 1.10 or later is needed. From a clone of this repository, `julia --project=. -e 'using Pkg; Pkg.instantiate()'` installs the one dependency. This example, for `julia --project=.`, runs the Sod shock tube with the blending and compares the density with the exact solution:

```julia
using ShockCatch: DGSEM, Euler, FixedStates, PositivityLimiter, RiemannProblem, SubcellBlending,
                  advance_adaptively!, conservative, coordinates, density, exact_solution, hllc

gas = Euler()
left = conservative(gas, 1.0, 0.0, 1.0)      # density, velocity, pressure
right = conservative(gas, 0.125, 0.0, 0.1)

p, elements = 4, 100
dg = DGSEM(gas, p, elements; domain = (0, 1), boundary = FixedStates(left, right), numerical_flux = hllc,
           capturing = SubcellBlending(0.7), positivity = PositivityLimiter())
u = [e <= elements / 2 ? left : right for i in 1:p+1, e in 1:elements]
outcome = advance_adaptively!(u, dg, 0.2; fraction = 0.5)   # half the largest stable step

tube = RiemannProblem(gas, left, right, 0.5)
exact = [exact_solution(tube, x, 0.2) for x in coordinates(dg)]
deviation = sum(abs, density.(u) - density.(exact)) / length(u)
println(outcome.steps, " steps, mean deviation of the density ", deviation)
```

The tests run this example too. They take a few minutes:

```
julia --project=. -e 'using Pkg; Pkg.test()'
```

[validation](validation/README.md) has the scripts that produce the results, tables and figures. They have an environment of their own, because plotting and Trixi.jl are not needed by the solver.

The code is under the [MIT licence](LICENSE).
