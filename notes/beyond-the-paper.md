# Beyond the paper: advection switched on, and the rate law re-fitted

Everything here is additional analysis, not a reproduction of the paper. It
uses parameters the paper does not: the compaction advection term switched
on, and the recrystallization rate law re-fitted by least squares against
all five measured quantities at once. None of it changes the published runs
in the repository root, which use Table 2's parameters unchanged.

## Advection, and improving the fit

The compaction advection terms evaluate to zero in the published runs,
because the finite-difference coefficients retain their final-timestep
values and `w` is reset to zero on every timestep that does not deposit a
layer (see *How faithful the translation is* in [details.md](details.md)). Switching them
on exposes a unit problem: the MATLAB
accumulates `w` as a **displacement per deposition interval**, not a
velocity. `w(end) = -1.25 * zed` is of order 9 m, which as m/yr would be
absurd for pore fluid, but divided by the interval `t_tstep * dt` = 315 kyr
gives ~3 x 10^-5 m/yr, which is a sensible compaction velocity. Used
unscaled the model goes unstable; scaled, it runs.

With advection on, the fit to the measured pore-fluid [Mg] improves:

| compaction advection | rmse [Mg] | sediment Mg/Ca peak | base [Mg] |
|---|---|---|---|
| off (the published runs) | 0.73 mM | 174 m, +34% | 37.7 mM |
| x 0.25 | **0.38 mM** | 174 m, +33% | 37.6 mM |
| x 0.5 | 0.61 | 174 m, +32% | 37.4 |
| x 1.0 | 1.63 | 174 m, +30% | 37.2 |

A quarter of the nominal compaction velocity roughly halves the misfit while
leaving everything the paper reports intact — the Mg/Ca peak stays at 174 m
and +33% against the published ~180 m and 35%, and the base concentration
stays at the measured 37.4 mM. `run('preferred', advection=True,
w_scale=0.25)` is that run. Why the optimum is a quarter rather than one is
not resolved: either the conversion from displacement to velocity is not
exactly `t_tstep * dt`, or the effective velocity is genuinely lower than
steady compaction implies.

**Re-tuning the rate law helps, but only if everything is fitted at once.**
`python/retune.py` fits the rate law, the advection scale and K_Sr/Ca, with
K_Mg/Ca held at the published 0.0024 so the fit cannot buy agreement with
the coefficient the paper's argument rests on. Five quantities are measured
at this site and all five go into the objective, each normalised by its own
observed range: pore-fluid Mg, Ca and Sr, and sediment Mg/Ca and Sr/Ca from
both published datasets, 74 points between them.

| | Mg mM | Ca mM | Sr µM | Mg/Ca | Sr/Ca | combined | Mg/Ca peak |
|---|---|---|---|---|---|---|---|
| published | 0.73 | 1.19 | 277 | 0.48 | 0.18 | 0.783 | 174 m, +34% |
| fitted to Mg alone | 0.33 | 1.53 | 349 | 0.47 | 0.18 | 0.877 | 183 m, +33% |
| fitted to the fluid alone | 0.58 | 1.55 | 27 | — | — | — | **138 m, +47%** |
| **fitted to everything** | **0.54** | 1.44 | **54** | 0.48 | **0.15** | **0.493** | **156 m, +34%** |

`run('refitted')` is the last row. **Two of its values depart from what
Table 2 of the paper states, and a reader should know which:** K_Sr/Ca is
0.0215 where Table 2 gives 0.016, a literature value from Banner & Hanson
(1990) that the paper adopted rather than fitted; and the compaction
advection runs at 0.36 of the velocity computed from the porosity profile,
a scale this work could not resolve. Everything else — the rate law and the
switched-on advection — is a re-tuning of parameters the paper itself fitted
or a restoration of a process the paper describes. K_Mg/Ca is held at the
published 0.0024 throughout and was not allowed to move.

It improves on the published run in three of the five — magnesium,
strontium and sediment Sr/Ca, cutting the strontium misfit fivefold — and
leaves the sediment Mg/Ca amplitude untouched at +34% against the paper's
35%. Two things it gives up: pore-fluid calcium gets worse, 1.19 to 1.44
mM, and the Mg/Ca peak moves from 174 to 156 m against the paper's ~180.
The combined objective falls from 0.783 to 0.493 because the strontium
gain outweighs both.

The two intermediate rows are kept in the table because they are the
instructive part. Fitting magnesium alone looks like a large improvement and
is in fact *worse* than the published model once the sediment is counted —
0.877 against 0.783. Fitting the whole pore fluid cuts the strontium misfit
tenfold and wrecks the sediment, moving the Mg/Ca peak to 138 m and
oversharpening it to +47%, because nothing in that objective was holding it.
The sediment Mg/Ca peak is a measurement, not just a sentence in the text,
and a fit that is not shown it will trade it away.

**What moves, and what it means.** Across every variant tried, lambda
collapses to zero:

| | published | fitted |
|---|---|---|
| lambda | 1.0e-09 /yr | 2.5e-13 (effectively nil) |
| beta | 9.0e-08 /yr | 1.1e-07 (1.2x) |
| gamma | 140 m | 107 m (0.77x) |
| advection scale | — | 0.36 of nominal compaction |
| K_Sr/Ca | 0.016 | 0.0215 (1.34x) |

The depth-independent background recrystallization rate is not needed once
advection is in the model. That is the clearest result of the exercise: the
paper's lambda was standing in for the transport term its own code had
switched off. Beta and gamma move modestly, so the depth-decaying part of
the rate law is real and roughly as published. K_Sr/Ca rises by a third,
which is what fixes the strontium overshoot the published run has.

**A note on measuring the misfit.** Row 0 of every profile is the unused
leading row the MATLAB leaves at the top of its column, holding zeros.
Interpolating through it turns the measurement at 4 mbsf into a 30 mM
residual by itself, enough to put the apparent rmse at 5.2 mM instead of
0.73. `retune.misfit` starts the profile at row 1.

