# Higgins & Schrag (2012) sediment–pore fluid model, ODP Site 807A

<!-- DOI badge goes here once the repository is connected to Zenodo and a release is made -->

> Higgins, J.A. & Schrag, D.P. (2012). Records of Neogene seawater chemistry
> and diagenesis in deep-sea carbonate sediments and pore fluids.
> *EPSL* 357–358, 386–396. doi:10.1016/j.epsl.2012.08.030

The original MATLAB survives (`matlab/original/`), and its parameters match
the "Preferred" case of Table 2 exactly. The Python translation matches the
MATLAB to round-off (10⁻⁸ mM), so MATLAB is not needed. The model carries Mg,
Ca and Sr and their isotopes in a growing, compacting column of carbonate
sediment that recrystallizes with its pore fluid. The full record is in
[notes/details.md](notes/details.md).

## Results

| | model | paper or data |
|---|---|---|
| decline in pore-fluid Mg | 15.2 mM | 14.9 mM measured |
| depth of the sediment Mg/Ca peak | 174 mbsf | ~180 mbsf |
| rise in sediment Mg/Ca to the peak | 34% | 35% |
| Figure 5, deep pore-fluid Mg, low / high K_Mg/Ca | 37.8 / 39.3 mM | 37.1 / 40.6 mM |
| Figure 5, low K, sediment Mg/Ca to 1000 mbsf | −15% | ~−15% |

**Not reproduced:**

- Pore-fluid Sr reaches 1254 µM at the base, against 789 µM measured.
- Pore-fluid Ca runs about 2 mM low at the base.
- Two Figure 5 shifts in sediment δ²⁶Mg: 0.75‰ against >1‰ (low K) and 1.1‰ against 0.8‰ (high K).

## Apparent errors in the paper

1. The rate law is printed as R = λ + β·e^(−γ/z). The code, and the physics, use e^(−z/γ). The same slip is in the Supplementary Information of Higgins & Schrag (2015).
2. The diffusion term prints dX/dt where it should read dX/dz.
3. Recrystallization alone gives 42% of the pore-fluid Mg decline, not ~30%. The paper's number matches a different ratio (28%) that includes the rise in seawater Mg.
4. The coccolith run of Figure 6 uses K_Mg/Ca = 0.0010 and R_LB = 1.85 Myr⁻¹, not the 0.0012 and 1.25 Myr⁻¹ of Table 2.

The code also contains choices the paper does not state (for example seawater
Sr at 1.8× modern, and a two-component sediment δ²⁶Mg). They are reproduced
as written and listed in notes/details.md.

## Running it

Needs numpy, scipy and matplotlib.

```
cd python
python validate.py       # against the MATLAB and the paper
python make_figures.py   # Figures 3 and 5
pytest ../tests
```

[notes/beyond-the-paper.md](notes/beyond-the-paper.md) records work outside
the paper. With compaction-driven advection on, the background
recrystallization rate λ falls to zero.
