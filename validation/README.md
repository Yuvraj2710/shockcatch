# Validation

Scripts that produce the files in `results/` and the figures and tables made from them. They take too long for continuous integration and are run by hand.

This folder has its own environment, because plotting is not a dependency of the solver. Its `Manifest.toml` is committed and was resolved with Julia 1.13, so use that version:

```
juliaup add 1.13
julia +1.13 --project=validation -e 'using Pkg; Pkg.instantiate()'
```

The scripts that measure write to `results/`:

- `burgers_convergence.jl`: errors against the exact solution before the shock forms
- `burgers_time_step.jl`: the largest stable time step
- `burgers_unstabilised.jl`: runs past the shock without shock capturing
- `burgers_tuning.jl`: parameters of the shock-capturing methods, chosen on initial states of their own
- `burgers_shock_capturing.jl`: comparison of the methods with these parameters
- `euler_tuning.jl`: the same choice for the Euler equations, on problems of its own
- `euler_convergence.jl`: errors for a smooth density wave
- `euler_reference.jl`: very fine run that serves as the reference for Shu-Osher
- `euler_comparison.jl`: comparison of the methods on the Euler equations, after the two scripts above
- `euler_positivity_failure.jl`: the one run that fails with the positivity limiter, step by step
- `trixi_comparison.jl`: cross-check against Trixi.jl, which is used only here and in the same check for two dimensions
- `vortex_convergence.jl`: errors for the isentropic vortex in two dimensions
- `double_mach_comparison.jl`: comparison of the methods on the double Mach reflection, which takes an hour or more
- `euler_shock_position.jl`: failures of the methods when the initial jump is moved within its element
- `trixi_comparison_2d.jl`: cross-check against Trixi.jl in two dimensions
- `burgers_cost.jl`, `euler_cost.jl` and `euler2d_cost.jl`: run times, measured on a GitHub runner by the workflow `timings.yml`, whose artifact is then committed

The scripts that present read from `results/` and are run afterwards:

- `tables.jl`: tables and single numbers in the text of `docs/`
- `figures.jl`: figures in `docs/figures/`

For example:

```
julia +1.13 -t auto --project=validation validation/burgers_convergence.jl
```

Commit a change to the solver or a script before measuring with it. Otherwise the result is marked as produced with uncommitted changes, and the tests reject it.
