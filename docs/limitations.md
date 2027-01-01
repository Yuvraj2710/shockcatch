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

## Shock capturing on Burgers' equation

- The comparison uses the same family of initial states, in which a single shock forms and decays. Merging shocks appear only in the tuning.
- All methods run with the weak volume form and the local Lax-Friedrichs flux. The blending was published with an entropy-stable split form, and its guarantees do not carry over to the version tested here.
- The result depends on the rule for choosing the parameters. A stricter or looser bound on the overshoot would have given other parameters, and with them another balance of overshoot, width and error.
- The parameters were chosen for p = 2 to 5. Results for p = 1, 6 and 7 use them outside that range.
- There is one variant of each method. Other sensors, such as one that leaves out the mean, and other limiters that keep more than a straight line exist and were not tried.
- The failures at a large mean and at other amplitudes are shown for p = 4 on 32 elements only.
- Shock width and overshoot depend on their definitions. The width is the region with an error above 10% of the jump, so it can be smaller than one element.
- Run times are those of this implementation on one processor type. The code avoids needless work but is not tuned for speed. The time to find the stable step once per run is not included.
- A scalar equation has no positivity to preserve and only one wave. The ranking of the methods may be different for the Euler equations.
