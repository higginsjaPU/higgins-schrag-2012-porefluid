# Details behind the README

The full record of how the model was built and checked. The README summarises it.

## What this model is

A sediment column is deposited box by box at a rate set by the age and thickness of the
section and compacted on the observed porosity–depth relation. In each box Mg, Ca and Sr
exchange between pore fluid and solid by recrystallization of calcite, following
Richter & DePaolo (1987):

```
F(z) = R(z) · M(z) · (X_solid − α · K_X · X_fluid)
R(z) = λ + β · exp(−z/γ)
```

with `R(z)` the depth-dependent recrystallization rate, `M(z)` the local solid:fluid mass
ratio, `K_X` the distribution coefficient and `α` the isotopic fractionation factor.
The upper boundary is seawater chemistry through time; the lower boundary carries a
finite flux representing the chalk-to-limestone conversion below 1100 mbsf. Transport is
by molecular diffusion; the code also carries a compaction-driven advection term, but it
evaluates to zero in the published runs (see below).

The model is run with Mg, Ca and Sr each carried as separate isotopes (²⁴Mg, ²⁵Mg, ²⁶Mg;
⁴⁰Ca, ⁴⁴Ca; ⁸⁶Sr, ⁸⁷Sr), so concentration and isotope profiles are solved together.

## Which files are the published runs, and their parameters

The working directory held 59 variants of this script. The four kept here are the family
whose parameters match Table 2 of the paper exactly; Table 2 is a complete specification
of the preferred fit, which made it possible to identify them unambiguously.

| file | Table 2 case | role in the paper |
|---|---|---|
| `PFMgCaSrcarb807_YesSW_YesXtal_14Ma_F.m` | **Preferred** | Fig. 3 thick line, Fig. 4 thick line |
| `PFMgCaSrcarb807_XtalONLY_14Ma_F.m` | recrystallization only, no change in seawater | Fig. 3 thin line |
| `PFMgCaSrcarb807_YesSW_YesXtal_14Ma_cocco_F.m` | **Coccolith** (45% of bulk) | Fig. 6 |
| `PFMgCaSrcarb807_YesSW_YesXtal_14Ma_DiffF.m` | diffusivity halved | sensitivity test |

Table 2 is a complete specification of the preferred fit, and the code
matches it exactly. Nothing is re-tuned for the default runs; the rate law,
the distribution coefficients and the fractionation factors are all the
paper's own:

| Table 2 | value | in the code |
|---|---|---|
| λ | 0.001 Myr⁻¹ | `Xtal_3 = 0.001e-6` |
| β | 0.09 Myr⁻¹ | `Xtal_1 = 0.09e-6` |
| γ | 140 m | `Xtal_2 = 140` |
| R_LB | 1.25 Myr⁻¹ | `R(end,r+1) = 1.25e-6` |
| K_Sr/Ca | 0.016 | `K_SrCa = 0.016` |
| K_Mg/Ca | 0.0024 | `K_MgCa = 0.0024` |
| K_Mg/Ca-LB | 0.0017 | `K_MgCa_b = 0.0017` |
| α₄₄/₄₀-calcite | 1.000 | `a44b = 1` |
| α₂₆/₂₄-calcite | 0.9963 | `alpha_26Mg = 0.9963` |
| α₂₆/₂₄-LB | 0.9950 | `a26c = 0.995` |

The low-K_Mg/Ca (0.0010) and high-K_Mg/Ca (0.0032) runs of Fig. 5 are
`matlab/original/PFMgCaSrcarb807_YesSW_Xtal_5MaF.m` and
`PFMgCaSrcarb807_YesSW_Xtal_NO_F.m`. Both are dated 24 July 2012, the same day
as the preferred script, and were found in JAH's Dropbox
(`Cenozoic seawater and climate/H&S Cenozoic Mg/New PF Models & Figs (as of
Oct 2011)/Site 807A pf (Oct 2011)/`) in December 2026. Besides Table 2's K and
alpha26 they change values Table 2 does not list:

| | preferred | low K (`5MaF`) | high K (`NO_F`) |
|---|---|---|---|
| K_Mg/Ca | 0.0024 | 0.0010 | 0.0032 |
| K_Mg/Ca-LB | 0.0017 | **0.0013** | **0.004** |
| K_Sr/Ca | 0.016 | **0.018** | 0.016 |
| α₂₆/₂₄-calcite | 0.9963 | 0.992 | 0.9963 in the file, 0.9975 commented beside it |
| α₂₆/₂₄-LB | 0.995 | **0.993** | **0.996** |
| R_LB | 1.25 Myr⁻¹ | **0.45** | **0.575** |
| lower boundary on from box | 70 (22.7 Myr) | **80** | **80** |
| seawater | ramp from 14.5 Ma | **ramp from 5.4 Ma, steeper** | **constant, 41.5 mM ²⁴Mg, 11 mM ⁴⁰Ca** |

`run('low_K')` and `run('high_K')` carry all of these. The high-K file was
saved with alpha26 = 0.9963, which is the dotted line of Fig. 5b; the solid
line is Table 2's 0.9975. The seawater history is the `sw_history`
parameter: `'preferred'` is the MATLAB ramp expression, with its start box
and coefficients as parameters (`sw_on_box`, `sw_Mg`, `sw_Ca`); `'constant'`
holds `Mg_early` and `Ca_early`. The reconstructions used before the scripts
were found (Table 2's K and alpha26 only) are kept as `low_K_table2_only` and
`high_K_table2_only`.

The coccolith script differs from Table 2 in two values; see "Known departures".

## Running it

Python, which needs nothing but numpy, scipy and matplotlib:

```bash
cd python
python validate.py       # check against the MATLAB output and against the paper
python make_figures.py   # redraw Figures 3 and 5 (and rewrite validation/fig5_kmgca_runs.json)
python -c "from hs2012_porefluid import run; o = run('preferred')"
```

A run takes about ten seconds. `run()` returns a dict of final depth profiles
keyed by `depth`, `Mg_pf`, `Ca_pf`, `Sr_pf`, `MgCa_sed`, `SrCa_sed`,
`d26Mg_pf`, `d26Mg_sed`, `d26Mg_bulk`, `d44Ca_pf` and the geometry. The
scenarios are `preferred`, `recryst_only`, `low_K`, `high_K`, `coccolith`,
`half_diffusivity` and `refitted` (the last is not a published run; see
below). Any parameter can be overridden: `run('low_K', alpha_26Mg=0.9963)`
is the dotted line of Fig. 5a.

The original MATLAB, for comparison:

```matlab
cd matlab
addpath('original','data')
extract_profiles('PFMgCaSrcarb807_YesSW_YesXtal_14Ma_F','preferred')
```

`extract_profiles` runs a model script and writes its final depth profiles to
CSV, using the same index pairings as the script's own plotting commands.
Reference output for the preferred and recrystallization-only runs is in
`validation/`. Note that the scripts begin with `clear all`, which wipes the
caller's workspace; `extract_profiles` works around this by running a copy
with that line commented out.

## How faithful the translation is

The Python reproduces the MATLAB to **10⁻⁸ mM, 10⁻⁹ ‰** or better on every
profile in `validation/`, round-off, not agreement to a tolerance.
`pytest` runs forty checks of that and of the paper.

Three features of the original are reproduced deliberately rather than tidied
away, because the published results depend on them:

- The finite-difference coefficients `C1..C30` carry no time index in the
  MATLAB, so the loop that fills them leaves behind the values belonging to
  the **final** timestep and the chemistry loop then uses those for every
  step. One consequence is worth knowing: `w`, the compaction velocity, is
  reset to zero on every timestep that does not deposit a layer, and the
  final timestep is not one of those, so **the advection terms are
  identically zero in the published runs**. Transport is by diffusion and
  reaction alone.
- Several reaction terms read the distribution-coefficient ratio, or the
  solid:fluid ratio `M`, one box away from the box being updated. The
  offsets are kept as written and flagged in comments in the Python.
- The column grows downward: a layer is added at the base every 630
  timesteps and the existing boxes keep their chemistry while their depth,
  porosity and temperature shift by one box. The MATLAB does this by
  shifting a fixed-size array anchored at its last row; the Python keeps a
  vector in which index 0 is the shallowest box, which is the same thing
  with the index arithmetic the other way up.

## What reproduces

`python/fig3.png` is the comparison. Modelled profiles from the preferred run
against the measurements in `matlab/data/`:

| quantity | measured | model |
|---|---|---|
| Mg pore fluid, seafloor | 52.3 mM | 52.9 mM |
| Mg pore fluid, base | 37.4 mM at 1092 mbsf | 37.7 mM at 1031 mbsf |
| **Mg pore fluid, total decline** | **14.9 mM** | **15.2 mM** |
| Ca pore fluid | 10.6 → 22.1 mM | 11.0 → 20.0 mM |
| Sr pore fluid | 130 → 789 µM | 165 → 1254 µM |
| Sr/Ca sediment | 1.1–1.8 mmol/mol, scattered | 1.68 → 1.21 |
| Mg/Ca sediment | 1.9–4.9 mmol/mol, scattered | 2.81 → 3.77 → 3.15 |
| δ²⁶Mg pore fluid | −0.8 → +0.7‰ | −0.82 → +0.15‰ |
| δ²⁶Mg sediment | −5.5 to −3.9‰, scattered | −4.54 to −4.46‰, uniform |
| δ⁴⁴Ca pore fluid | four points, −0.5 to +0.1‰ | −0.60 to −0.06‰, uniform |

Two numbers stated in the text come out almost exactly:

- **Sediment Mg/Ca peaks at 174 mbsf**, against "the modeled Mg/Ca peaks at
  ~180 mbsf".
- **It rises 34% from the surface to that peak**, against "increases the
  Mg/Ca of the sediment by 35% from 0 to 180 mbsf".

And the total pore-fluid Mg decline, 15.2 mM, matches the observed 14.9 mM.

Residuals worth noting: in the published run modelled pore-fluid Sr reaches
1254 µM at the base against 789 µM measured, and modelled Ca runs ~1 mM low between 100 and 400
mbsf and ~2 mM low at the base. The modelled δ⁴⁴Ca of the pore fluid is
uniform near −0.55‰; there are only four measurements to compare it with.

### Figure 5: the low and high K_Mg/Ca cases

`python/fig5.png` draws both panels of the published figure: for each case
the preferred run, the dotted line (alpha26 0.9963) and the solid line
(alpha26 from Table 2). The five runs are in
`validation/fig5_kmgca_runs.json`. Against what p. 391 and the caption state:

| | paper | model |
|---|---|---|
| low K: sediment Mg/Ca in the upper 60 m | rises ~2% | +2.4%, peak at 62 mbsf |
| low K: sediment Mg/Ca to 1000 mbsf | ~15% decline | −15% from the surface (−17% from the peak) to 2.39 mmol/mol |
| low K, alpha 0.9963: pore-fluid δ²⁶Mg | lower by up to 0.3‰ | lower by up to 0.31‰ (at 320 mbsf) |
| low K, alpha 0.9963: sediment δ²⁶Mg | unchanged | within 0.09‰ of preferred |
| low K, alpha 0.9920: sediment δ²⁶Mg | lowered by >1‰ | lowered by up to 0.75‰ (bulk −5.2‰) |
| high K: sediment Mg/Ca | 2.8 to 6.15 mmol/mol | 2.80 to 5.97 at 1000 mbsf (6.09 at the base) |
| high K, alpha 0.9963: shallow pore-fluid δ²⁶Mg | heavier by up to 0.3‰ | heavier by up to 0.17‰ (at 315 mbsf) |
| high K, alpha 0.9963: sediment δ²⁶Mg | changes slightly | heavier by up to 0.20‰ |
| high K, alpha 0.9975: sediment δ²⁶Mg | raised by up to 0.8‰ | raised by up to 1.1‰ (bulk −3.4‰ at depth) |

The final Fig. 5 PDFs (`H&S_2012_MgPW_Fig5a.pdf` and `Fig5b.pdf`, in the
paper's Final Documents folder) are vector drawings. Each model curve is a
smoothed two-segment Bézier, so only its end points can be read with
confidence. At 1000 mbsf:

| at 1000 mbsf | Fig. 5 (vector end point) | model | model before the scripts were found |
|---|---|---|---|
| low K: pore-fluid Mg, solid / dotted | 37.1 / 37.6 mM | 37.8 / 37.8 | 29.7 / 29.7 |
| low K: pore-fluid δ²⁶Mg, solid / dotted | +0.21 / +0.22‰ | +0.06 / +0.18 | −0.09 / +0.35 |
| low K: sediment Mg/Ca | 2.32 mmol/mol | 2.39 | 2.39 |
| low K: bulk sediment δ²⁶Mg, solid / dotted | −5.69 / −4.51‰ | −5.24 / −4.55 | −5.24 / −4.54 |
| high K: pore-fluid Mg, solid / dotted | 40.6 / 40.7 mM | 39.3 / 39.3 | 69.2 / 69.2 |
| high K: pore-fluid δ²⁶Mg, solid / dotted | +0.04 / −0.26‰ | +0.14 / −0.18 | +0.15 / −0.37 |
| high K: sediment Mg/Ca (965 mbsf, where the curve ends) | 6.00 mmol/mol | 5.86 | 5.95 |
| high K: bulk sediment δ²⁶Mg, solid / dotted | −3.52 / −4.38‰ | −3.37 / −4.33 | −3.33 / −4.33 |

With the original scripts the deep pore-fluid Mg reproduces to within
1.4 mM, where the Table 2 reconstruction missed by 8 and 29 mM. The
difference was the lower boundary: each script re-fitted K_Mg/Ca-LB, R_LB
and the boundary fractionation to its own K, as the paper's statement that
the boundary is nearly isochemical (p. 391) requires. The pore-fluid
δ²⁶Mg is within 0.15‰ on three of the four lines. The remaining misfits
are the low-K solid line (pore fluid 0.15‰ light and bulk sediment 0.45‰
heavy at the base) and the re-tuning shifts in the table above (0.75‰
against >1‰, 1.1‰ against 0.8‰). The low-K file's alpha26 line reads
`0.992; %0.9963; %0.992;`, so it was toggled between the two published
values; the solid line may have been drawn from a slightly different
saved state. Nothing was tuned to close these.

## Known departures from the paper

**The recrystallization share.** The paper attributes "~30% of the observed
decline in pore-fluid Mg concentrations with depth" to recrystallization,
with the rest coming from the rise in seawater Mg. Running the published
recrystallization-only script gives a decline of **6.3 mM** against an
observed **14.9 mM**, which is **42%**, not 30%. The code and the data are
consistent with each other; it is the published percentage that does not
follow from them as the sentence is written. The number that lands near 30
is the recrystallization-only decline as a fraction of that decline plus
the modelled rise in seawater Mg: the model takes seawater Mg from 36.96 to
52.90 mM (15.94 mM), and 6.26 / (6.26 + 15.94) = 28%, with the complement
72% against the paper's 70%. This is the most likely reading of the
sentence. It cannot be proved from the paper, and `validate.py` prints both
numbers.

**The rate law is printed wrong.** The paper gives the recrystallization rate
as `R(z) = λ + β·e^(−γ/z)`. The code uses `R = λ + β·exp(−z/γ)`, which is the
sensible form (γ = 140 m is a decay length, and recrystallization should
fall off with depth). The printed version has γ and z transposed. The same
expression appears, with the same transposition, in the Supplementary
Information of Higgins & Schrag (2015). The paper's governing equation also
prints the inner derivative of the diffusion term as dX/dt; the code, and
the physics, have dX/dz.

**The coccolith script does not match Table 2.** Table 2 gives
K_Mg/Ca-coccolith = 0.0012 and, by listing no other value, R_LB = 1.25
Myr⁻¹. `PFMgCaSrcarb807_YesSW_YesXtal_14Ma_cocco_F.m` has `K_MgCa = 0.0010`
(line 213) and `R(end,r+1) = 1.85e-6` (lines 689 and 951). The other
coccolith values (K_Mg/Ca-LB 0.00045, alpha 0.99525 and 0.9945, δ²⁶Mg of
coccolith −2.5‰ and foraminifera −4.65‰, 45% of bulk) match. The script is
the code that drew Fig. 6, so `run('coccolith')` follows the script, not
the table.

**The lower-boundary mass ratio is inconsistent between elements.** The
lower-boundary Ca exchange is multiplied by `M(end-1,r+1)`, the solid:fluid
mass ratio of the box above the base, about 3.3 (lines 955 to 957). The
lower-boundary Mg exchange is multiplied by `M(end,r+1)`, which line 436
hard-codes as `2.7*(1-0.2)/0.2` = 10.8 with the porosity-based form
commented out beside it. This looks like a slip in the original. It is
reproduced as written (Python: `M[E]` in `_geometry`, and `Mn[E]` against
`Mn[E - 1]` in the lower-boundary Mg and Ca updates). It may be part
of why modelled Ca runs about 2 mM low at the base.

### Choices in the original code that the paper does not state

Each is reproduced as written; MATLAB line numbers refer to the preferred
script.

- **Plotted sediment δ²⁶Mg is a two-component mixture.** After the run, the
  script mixes 40% of the reacting Mg with 60% unreactive foraminiferal Mg
  of 42 mmol/kg at −4.65‰ (`fcocco = 0.4`, lines 1043 to 1051), and this
  mixture is what Fig. 3 plots as sediment δ²⁶Mg. The paper describes the
  recrystallizing phase as the bulk sediment. `d26Mg_sed` in the Python
  output is the reacting phase alone; `d26Mg_bulk` is the mixture.
- **Lower-boundary recrystallization is on only for the last 22.7 Myr.**
  `R(end,r+1)` is zero for `r < 70*t_tstep` and 1.25 Myr⁻¹ after (lines
  686 to 689); the column is 44.8 Myr old at the end of the run.
- **The seawater histories step at 14.5 Ma.** At `r = 96*t_tstep` seawater
  ²⁴Mg jumps from 29.2 to 30.0 mM and ⁴⁰Ca from 23.0 to 22.0 mM, because
  the ramp expressions (lines 597 and 911) do not start from the early
  values.
- **Seawater Sr is 161 µM**, 1.8 times modern: `Sr86 = 16e-6` (line 779),
  times 1 + ⁸⁷Sr/⁸⁶Sr + ⁸⁸Sr/⁸⁶Sr. This is why the modelled seafloor Sr is
  165 µM against 130 µM measured.
- **Two porosity relations.** The mass of each deposited layer comes from
  `0.5*exp(-z/500) + 0.32` (line 62); compaction of the column uses
  `0.33*exp(-z/750) + 0.37` (lines 106 to 108).
- **The "uneven grid" stencil is a symmetric central difference.** The
  three-point weights are written for unequal spacings `zed_dm1(end-k+1)`
  and `zed_dp1(end-k)`, but these are the same number (both are half the
  sum of the box and its deeper neighbour), so the stencil collapses to the
  equal-spacing form using only the spacing to the deeper neighbour.

## A note on the reference files

The two files in `validation/` are not indexed alike, because the MATLAB
plotting commands they were extracted from are not. `reference_preferred_profiles.csv`
pairs `depth(:,c)` with each variable's rows `2:end` and so carries one
unused leading row; `reference_preferred_Mg.csv` pairs `depth(1:end-1,c)`
with `Mgtot(3:end,c)` and so is shifted one box deeper. `tests/` handles
both explicitly.

## Beyond the paper

[notes/beyond-the-paper.md](notes/beyond-the-paper.md) records analysis that
goes past reproduction and uses parameters the paper does not: the
compaction advection term switched on (it evaluates to zero in the published
runs, for the reason given above), and the rate law re-fitted against all
five measured quantities at once. Its one result worth knowing is that the
depth-independent background recrystallization rate λ collapses to zero once
advection is in the model, the paper's λ appears to be standing in for the
transport term its own code switched off. `run('refitted')` is that fit, and
it departs from Table 2; it is not the published model.

## Not done yet

- Figure 5 is compared with the end points of the published curves; the
  curves themselves are smoothed in the final figure and were not traced
  along their length.
- Figures 1, 4 and 6 have not been reproduced. The three seawater histories
  of Figure 4 are what `run()` returns as `MgSW` and `CaSW` for the
  preferred, `low_K` and `high_K` scenarios.
- The published Figure 3 has not been traced, so the comparison above is
  against the data files rather than curve against curve.

## Scope

Site 807A only. The 2012 paper uses no other site. The companion model for
ODP Site 1265 belongs with the Supplementary Information of Higgins & Schrag
(2015).

The model of Higgins & Schrag (2010, *GCA* 74, 5039–5053) is a different code
applied to a different set of sites (1082, 1012, 1086, 984, 925, 1219) and is
published separately.
