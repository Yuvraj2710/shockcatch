# Burgers' equation without shock capturing

This page verifies the basic scheme on smooth solutions and then shows what it does once a shock forms, with nothing added to handle it. The shock-capturing methods that follow are measured against this baseline.

All tables, figures and measured numbers on this page are generated from the files in `results/`.

## Scheme

The equation is u_t + (u²/2)_x = 0 on [0, 2π) with periodic boundaries. The discretisation is a nodal discontinuous Galerkin method of degree p on Legendre-Gauss-Lobatto nodes, which also serve as quadrature points. Elements are coupled by the local Lax-Friedrichs flux, and time is advanced with the three-stage, third-order strong-stability-preserving Runge-Kutta method of Shu and Osher [1].

The volume terms come in two forms. The weak form is the standard one and interpolates the flux u²/2 at the nodes. The split form averages the conservative and the advective derivative with weights 2/3 and 1/3, as analysed for this method by Gassner [2]. Both conserve the integral of u. They differ in the energy, the integral of u²/2, which never grows for the exact solution. The volume terms of the split form neither create nor destroy energy, while those of the weak form can create it. The split form is used here only as a control, to find out why the weak form fails.

The initial states are a constant plus sin x, and differ only in that constant:

- 2 + sin x is positive everywhere.
- sin x is zero at x = 0 and x = π, which are faces between elements if their number is even.
- 0.3 + sin x is zero at two points inside elements.

Points with u = 0 are called sonic points. They stay where they are until the shock forms, because the wave speed there is zero. The first shock forms at time 1, and times are given in units of it.

## Convergence

The reference is the exact solution, found by following characteristics. The tests compare it with an independent solver in 256-bit arithmetic. Errors are the largest over a fine set of points in each element, at half the shock time. For 2 + sin x:

<!-- generated: convergence errors -->
| p | 16 elements | 32 elements | 64 elements | 128 elements | 256 elements |
| --- | --- | --- | --- | --- | --- |
| 1 | 1.34e-01 | 4.24e-02 | 1.32e-02 | 3.58e-03 | 9.08e-04 |
| 2 | 1.61e-02 | 3.67e-03 | 5.76e-04 | 7.83e-05 | 1.03e-05 |
| 3 | 2.50e-03 | 3.32e-04 | 2.30e-05 | 1.62e-06 | 1.05e-07 |
| 4 | 3.99e-04 | 2.32e-05 | 9.48e-07 | 3.19e-08 | 1.04e-09 |
| 5 | 6.76e-05 | 2.20e-06 | 4.15e-08 | 7.56e-10 | 1.23e-11 |
<!-- end -->

The order between the two finest meshes (<!-- generated: finest meshes -->128 to 256<!-- end --> elements) is about p + 1 for this state, but not for the other two:

<!-- generated: convergence orders -->
| p | p + 1 | 2 + sin x | sin x | sin x, away from sonic points | 0.3 + sin x | 0.3 + sin x, away from sonic points |
| --- | --- | --- | --- | --- | --- | --- |
| 1 | 2 | 1.98 | 1.00 | 1.96 | 1.13 | 1.91 |
| 2 | 3 | 2.92 | 2.71 | 2.87 | 2.09 | 3.08 |
| 3 | 4 | 3.95 | 2.99 | 3.89 | 3.22 | 3.92 |
| 4 | 5 | 4.94 | 4.53 | 4.89 | 4.03 | 4.92 |
| 5 | 6 | 5.94 | 4.97 | 5.88 | 5.61 | 6.19 |
<!-- end -->

The dissipation of the local Lax-Friedrichs flux is proportional to the wave speed, so it disappears at a sonic point. That is where the order is lost. If the points within a distance of 0.5 of a sonic point are left out, the order returns to about p + 1 for both states. With sin x as the only test, this would look like an error in the code.

![Error against the number of elements for the three initial states](figures/burgers_convergence.png)

### Error in time

The Runge-Kutta method is of third order. With a step proportional to the element size, its error dominates for p = 4 and 5 on fine meshes and the measured order falls towards 3:

<!-- generated: time error orders -->
| p | step falling like h^((p+1)/3) | fixed CFL number |
| --- | --- | --- |
| 2 | 2.92 | 2.92 |
| 3 | 3.95 | 3.89 |
| 4 | 4.94 | 3.27 |
| 5 | 5.94 | 3.00 |
<!-- end -->

The convergence study above therefore reduces the step like h^((p+1)/3), or like h for p = 1. Halving that step again changes no error by more than <!-- generated: step halving -->0.9%<!-- end -->.

## Time step

The largest stable step follows from the eigenvalues of the scheme for linear advection with speed a, to which Burgers' equation reduces around a constant state. The tests confirm that a long run is stable one per cent below this limit and grows one per cent above it.

<!-- generated: time step -->
| p | stable a Δt / h | times 2p + 1 | Burgers, 256 elements, relative to the limit |
| --- | --- | --- | --- |
| 1 | 1.0625 | 3.19 | 1.20 |
| 2 | 0.4491 | 2.25 | 1.11 |
| 3 | 0.2543 | 1.78 | 1.11 |
| 4 | 0.1676 | 1.51 | 1.13 |
| 5 | 0.1203 | 1.32 | 1.13 |
| 6 | 0.0913 | 1.19 | 1.12 |
| 7 | 0.0721 | 1.08 | 1.12 |
<!-- end -->

The common estimate 1 / (2p + 1) is safe for all these degrees, but the third column shows that it is far from sharp for low p. The last column is the largest step with which a smooth solution of Burgers' equation stays bounded up to half the shock time. It is larger, since a weak instability needs time to grow and only part of the wave moves at the top speed. The eigenvalue limit is the one used in this code.

## Conservation

In every run past the shock that did not blow up, the integral of u changed by at most <!-- generated: drift -->2e-14<!-- end --> relative to the initial integral of |u|, over up to <!-- generated: most steps -->21818<!-- end --> steps. This holds for both volume forms.

## Past the shock

Each combination of initial state, volume form and degree ran to three shock times on <!-- generated: meshes -->16, 32, 33, 64 and 128<!-- end --> elements. The step was half the stable limit, computed from the current largest wave speed. A run counts as blown up once |u| exceeds 100 times its initial maximum.

Blow-ups, as the number of meshes and the range of times:

<!-- generated: blow-up -->
| p | 2 + sin x, weak | 2 + sin x, split | sin x, weak | sin x, split | 0.3 + sin x, weak | 0.3 + sin x, split |
| --- | --- | --- | --- | --- | --- | --- |
| 1 | no | no | no | no | no | no |
| 2 | no | no | no | no | no | no |
| 3 | no | no | no | no | 5 of 5, 1.31 to 2.83 | no |
| 4 | no | no | 1 of 5, 1.20 | no | 5 of 5, 1.11 to 2.22 | no |
| 5 | no | no | no | no | 5 of 5, 1.11 to 1.73 | no |
| 6 | no | no | 1 of 5, 1.27 | no | 5 of 5, 1.15 to 1.76 | no |
| 7 | no | no | no | no | 5 of 5, 1.08 to 1.25 | no |
<!-- end -->

Overshoot in the runs that finished, as the largest excess over the initial range divided by that range, which the exact solution never leaves:

<!-- generated: overshoot -->
| p | 2 + sin x, weak | 2 + sin x, split | sin x, weak | sin x, split | 0.3 + sin x, weak | 0.3 + sin x, split |
| --- | --- | --- | --- | --- | --- | --- |
| 1 | 17% to 31% | 23% to 38% | 3% to 15% | 15% to 35% | 13% to 25% | 39% to 52% |
| 2 | 39% to 40% | 49% to 51% | 8% to 36% | 11% to 36% | 32% to 38% | 61% to 69% |
| 3 | 45% to 46% | 58% | 0% to 15% | 17% to 40% | none finished | 66% to 68% |
| 4 | 50% | 66% | 7% | 9% to 47% | none finished | 70% to 80% |
| 5 | 58% to 59% | 76% to 78% | 0% to 15% | 16% to 50% | none finished | 74% to 90% |
| 6 | 68% to 70% | 93% to 94% | 7% to 13% | 32% to 52% | none finished | 70% to 74% |
| 7 | 80% to 82% | 110% to 111% | 0% to 19% | 35% to 52% | none finished | 75% to 83% |
<!-- end -->

![Solutions after the shock, and the energy of the weak and split form over time](figures/burgers_unstabilised.png)

What this shows:

- **Refining the mesh does not remove the overshoot.** Some form of shock capturing is needed whichever volume form is used.
- **The blow-up is not caused by the time step.** Repeating all runs with a quarter of the step gives blow-up in exactly the same cases, at times that differ by at most <!-- generated: blow-up shift -->3%<!-- end -->.
- **The blow-up comes from the volume terms.** The split form uses the same nodes, numerical flux and step, and none of its runs blows up. Its energy never exceeds the initial value by more than a fraction of <!-- generated: energy gain, split -->7e-11<!-- end -->, and by nothing beyond rounding with the smaller step. The energy of the weak form can turn from decay to growth, as in the figure, and the run then fails.
- **Not blowing up is not the same as being accurate.** The split form has the larger overshoot in <!-- generated: split overshoots more -->77 of the 78<!-- end --> pairs of runs that both finish.
- **The outcome depends on details of the test.** With 2 + sin x the wave speed, and with it the dissipation of the numerical flux, is never small, and even the weak form survives. With sin x the shock rests. For an even number of elements it rests on a face and the weak form survives. On 33 elements it rests in the middle of one, and p = 4 and 6 fail. For p = 3, 5 and 7 the same mesh looks almost perfect, with an overshoot of at most <!-- generated: centred overshoot -->0.3%<!-- end -->, yet these degrees blow up on it for 0.3 + sin x, where the shock moves. A single test case could have supported either conclusion.

## References

1. C.-W. Shu and S. Osher, Efficient implementation of essentially non-oscillatory shock-capturing schemes, Journal of Computational Physics 77(2), 439-471, 1988. [doi:10.1016/0021-9991(88)90177-5](https://doi.org/10.1016/0021-9991%2888%2990177-5)
2. G. J. Gassner, A skew-symmetric discontinuous Galerkin spectral element discretization and its relation to SBP-SAT finite difference methods, SIAM Journal on Scientific Computing 35(3), A1233-A1253, 2013. [doi:10.1137/120890144](https://doi.org/10.1137/120890144)
