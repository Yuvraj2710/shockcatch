# Limitations

This page lists what the study does not show. It grows with the study.

## Burgers' equation without shock capturing

- Only one space dimension, uniform meshes, periodic boundaries and one family of initial states, a constant plus a sine.
- Only the local Lax-Friedrichs flux. Another numerical flux may change which runs blow up.
- Runs end at three shock times. A run that finished could still fail later, except that the energy of the split form cannot grow, apart from errors in time.
- The weak form can gain a small amount of energy even in runs that finish, by a fraction of at most <!-- generated: energy gain, weak -->3e-07<!-- end --> here. No attempt was made to predict from this which runs blow up.
- The split form is the only control. Integrating the volume terms with more points would be another way to avoid the same instability and was not tried.
- The overshoot is measured at the nodes and against the initial range. It is a lower bound for the overshoot between the nodes and against the exact solution at the same time.
- The exact solution loses accuracy close to the time when the shock forms, because the characteristics nearly meet. All convergence results are taken at half that time.
