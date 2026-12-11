"""
Check the Python model against the MATLAB reference output and against the
numbers reported in Higgins & Schrag (2012).

    python validate.py

Prints a table and exits non-zero if anything has drifted.
"""
import csv
import os
import sys
import warnings

import numpy as np

from hs2012_porefluid import run

warnings.simplefilter('ignore')
VAL = os.path.join(os.path.dirname(__file__), '..', 'validation')
TOL = 1e-6          # mM, mmol/mol or per mil, as appropriate to the field


def load(name):
    rows = list(csv.DictReader(open(os.path.join(VAL, name))))
    return {k: np.array([float(r[k]) if r[k] not in ('', 'NaN', 'nan') else np.nan
                         for r in rows]) for k in rows[0]}


def main():
    bad = 0
    preferred, xtal = run('preferred'), run('recryst_only')

    print("against the MATLAB reference output")
    ref = load('reference_preferred_profiles.csv')
    fields = [('Ca_pf', 'Ca_pf_mM', 1000), ('Sr_pf', 'Sr_pf_mM', 1000),
              ('MgCa_sed', 'MgCa_sed', 1), ('SrCa_sed', 'SrCa_sed', 1),
              ('d26Mg_pf', 'd26Mg_pf', 1), ('d26Mg_bulk', 'd26Mg_sed', 1),
              ('d44Ca_pf', 'd44Ca_pf', 1)]
    for field, key, scale in fields:
        got = scale * preferred[field][1:len(ref[key])]
        want = ref[key][1:]
        ok = np.isfinite(got) & np.isfinite(want)
        err = np.max(np.abs(got[ok] - want[ok]))
        bad += err >= TOL
        print(f"   {key:<12} max |difference| {err:9.2e}   "
              f"{'ok' if err < TOL else 'DRIFTED'}")
    for scenario, name, o in (('preferred', 'reference_preferred_Mg.csv', preferred),
                              ('recryst only', 'reference_recrystonly_Mg.csv', xtal)):
        want = load(name)['Mg_pf_mM']
        got = 1000 * o['Mg_pf'][1:1 + len(want)]
        err = np.max(np.abs(got - want))
        bad += err >= TOL
        print(f"   Mg_pf_mM, {scenario:<13} max |difference| {err:9.2e}   "
              f"{'ok' if err < TOL else 'DRIFTED'}")

    print("\nagainst the paper")
    mgca, z = preferred['MgCa_sed'][1:-1], preferred['depth'][1:-1]
    i = int(np.argmax(mgca))
    decline = lambda o: 1000 * (o['Mg_pf'][1] - o['Mg_pf'][142])
    # Seawater Mg rise in the model: the early value to the present value.
    sw_rise = 1000 * (preferred['MgSW'][-2] - preferred['MgSW'][2 * preferred['params']['t_tstep']])
    checks = [
        ("sediment Mg/Ca peak depth", z[i], "mbsf", 180.0, 15.0, "paper"),
        ("  rise to that peak", 100 * (mgca[i] / mgca[0] - 1), "%", 35.0, 3.0, "paper"),
        ("modelled pore-fluid Mg decline", decline(preferred), "mM", 14.9, 1.0, "paper"),
        # The paper says recrystallization accounts for ~30% of the observed
        # decline. The recrystallization-only script gives 42% of it. The
        # number nearest 30 is that decline over (decline + modelled rise in
        # seawater Mg), the most likely reading of the sentence; see README.
        ("recrystallization share of observed decline",
         100 * decline(xtal) / 14.9, "%", 42.0, 2.0, "paper says ~30; code gives"),
        ("  as share of (decline + seawater Mg rise)",
         100 * decline(xtal) / (decline(xtal) + sw_rise), "%", 28.0, 2.0,
         "paper ~30; this reading gives"),
        ("pore-fluid Mg at the seafloor", 1000 * preferred['Mg_pf'][1], "mM", 53.0, 1.0, "paper"),
        ("pore-fluid Ca at the base", 1000 * preferred['Ca_pf'][143], "mM", 20.0, 1.5, "paper"),
        ("pore-fluid Sr at the base", 1000 * preferred['Sr_pf'][143], "mM", 1.2, 0.15, "paper"),
    ]
    for what, got, unit, want, tol, src in checks:
        hit = abs(got - want) <= tol
        bad += not hit
        print(f"   {what:<44} {got:8.1f} {unit:<5} {src} {want:5.1f}   "
              f"{'ok' if hit else 'OUT OF RANGE'}")

    print("\n" + ("all checks passed" if not bad else f"{bad} check(s) failed"))
    return 1 if bad else 0


if __name__ == '__main__':
    sys.exit(main())
