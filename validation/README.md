# Validation

Scripts that produce the files in `results/` and the figures and tables made from them. They take too long for continuous integration and are run by hand.

This folder has its own environment, because plotting is not a dependency of the solver. Its `Manifest.toml` is committed and was resolved with Julia 1.13, so use that version:

```
juliaup add 1.13
julia +1.13 --project=validation -e 'using Pkg; Pkg.instantiate()'
```

There are no scripts yet.
