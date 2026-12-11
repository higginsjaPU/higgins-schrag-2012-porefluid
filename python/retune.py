"""
Re-fit the recrystallization rate law to the measured pore-fluid profiles.

The 2012 model is not tuned box by box like its 2010 predecessor: the
recrystallization rate is a three-parameter curve,

    R(z) = lambda + beta * exp(-z / gamma)

with a separate rate R_LB at the lower boundary. That makes re-tuning a
small, well-posed optimisation rather than an inverse problem, so it is done
here directly, with compaction advection switched on.

    python retune.py
"""
import os
import sys

import numpy as np
from scipy.io import loadmat
from scipy.optimize import minimize

import hs2012_porefluid as m

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, '..', 'matlab', 'data')


def measured():
    """Pore-fluid Mg, Ca and Sr against depth."""
    d = loadmat(os.path.join(DATA, 'site807full.mat'))['site807full']
    z, mg, ca, sr = d[:, 0], d[:, 1], d[:, 2], d[:, 3]
    ok = np.isfinite(mg) & (mg != 0) & (z > 0)
    return z[ok], mg[ok], ca[ok], sr[ok]


def measured_solid():
    """Sediment Mg/Ca and Sr/Ca, mmol/mol, from both published datasets.

    Columns 8-10 are Delaney's measurements against dep5, columns 11-13 this
    study's against dep6. The two are concatenated: they are measurements of
    the same thing and the model has no way to tell them apart.
    """
    d = loadmat(os.path.join(DATA, 'site807full.mat'))['site807full']
    out = {}
    for zc, mc, sc in ((7, 8, 9), (10, 11, 12)):
        z, mgca, srca = d[:, zc], d[:, mc], d[:, sc]
        ok = np.isfinite(mgca) & (mgca != 0) & (z > 0)
        out.setdefault('z', []).append(z[ok])
        out.setdefault('MgCa', []).append(mgca[ok])
        out.setdefault('SrCa', []).append(srca[ok])
    return tuple(np.concatenate(out[k]) for k in ('z', 'MgCa', 'SrCa'))


def misfit(out, z=None, mg=None):
    """RMS difference between modelled and measured pore-fluid [Mg].

    Row 0 of every profile is the unused leading row the MATLAB leaves at the
    top of its column, holding zeros. Interpolating through it turns a
    measurement at 4 mbsf into a 30 mM residual all by itself, which is
    enough to dominate the whole statistic, so the profile starts at row 1.
    """
    if z is None:
        z, mg, _, _ = measured()
    depth, mgm = out['depth'][1:], 1000 * out['Mg_pf'][1:]
    k = (z <= depth[-1]) & (z >= depth[0])
    return float(np.sqrt(np.mean((np.interp(z[k], depth, mgm) - mg[k]) ** 2)))


# Observed range of each species, used to put the three misfits on a common
# footing so that Sr in micromolar does not swamp Mg in millimolar.
RANGES = dict(Mg=14.9, Ca=11.5, Sr=797.0, MgCa_sed=3.5, SrCa_sed=1.2)

# What the joint fit is allowed to move, and the published value of each.
# The rate law is the paper's own tunable; w_scale is the advection scale,
# which is unresolved; K_Sr/Ca is the knob that controls the strontium
# overshoot. K_Mg/Ca is deliberately **not** in this list and stays at the
# published 0.0024: it sits closest to the paper's argument, so the fit is
# not allowed to buy agreement with it.
JOINT = dict(Xtal_3=0.001e-6, Xtal_1=0.09e-6, Xtal_2=140.0,
             w_scale=0.25, K_SrCa=0.016)
K_MGCA_PINNED = 0.0024


def misfits(out, data=None, solid=None):
    """rmse of each measured quantity, in its own units.

    Pore-fluid Mg, Ca and Sr, and the bulk sediment Mg/Ca and Sr/Ca. The
    sediment ratios matter as much as the fluid: they carry the Mg/Ca peak
    the paper reports, and a fit to the fluid alone is free to move it.
    """
    if data is None:
        data = measured()
    if solid is None:
        solid = measured_solid()
    z, mg, ca, sr = data
    zs, mgca_obs, srca_obs = solid
    depth = out['depth'][1:]
    res = {}
    for name, key, scale, obs, zz in (
            ('Mg', 'Mg_pf', 1e3, mg, z), ('Ca', 'Ca_pf', 1e3, ca, z),
            ('Sr', 'Sr_pf', 1e6, sr, z),
            ('MgCa_sed', 'MgCa_sed', 1.0, mgca_obs, zs),
            ('SrCa_sed', 'SrCa_sed', 1.0, srca_obs, zs)):
        model = scale * out[key][1:]
        k = ((zz <= depth[-1]) & (zz >= depth[0]) & np.isfinite(obs)
             & (obs != 0) & np.isfinite(np.interp(zz, depth, model)))
        res[name] = float(np.sqrt(np.mean(
            (np.interp(zz[k], depth, model) - obs[k]) ** 2)))
    return res


def joint_cost(out, data=None, solid=None):
    """Each misfit as a fraction of that quantity's observed range."""
    r = misfits(out, data, solid)
    return sum(r[k] / RANGES[k] for k in r)


def fit_joint(maxiter=260, verbose=True):
    """Fit the rate law, the advection scale and the two distribution
    coefficients against the magnesium, calcium and strontium profiles at
    once, rather than against magnesium alone."""
    data, solid = measured(), measured_solid()
    keys = list(JOINT)
    base = np.array([JOINT[k] for k in keys])
    n = [0]

    def unpack(p):
        v = dict(zip(keys, np.abs(p) * base))
        v['Xtal_2'] = float(np.clip(v['Xtal_2'], 5.0, 2000.0))
        v['w_scale'] = float(np.clip(v['w_scale'], 0.0, 4.0))
        return v

    def cost(p):
        v = unpack(p)
        n[0] += 1
        try:
            out = m.run('preferred', advection=True,
                        K_MgCa=K_MGCA_PINNED, **v)
            c = joint_cost(out, data, solid)
        except Exception:
            return 1e3
        return c if np.isfinite(c) else 1e3

    res = minimize(cost, np.ones(len(keys)), method='Nelder-Mead',
                   options=dict(maxiter=maxiter, xatol=1e-2, fatol=1e-4))
    v = unpack(res.x)
    out = m.run('preferred', advection=True, K_MgCa=K_MGCA_PINNED, **v)
    if verbose:
        print(f"    {n[0]} evaluations")
    return v, out, (data, solid)


def fit(advection=True, maxiter=45, verbose=True):
    """Fit lambda, beta and gamma of the rate law to the measured [Mg]."""
    z, mg, _, _ = measured()
    base = dict(Xtal_3=0.001e-6, Xtal_1=0.09e-6, Xtal_2=140.0)
    scale = np.array([base['Xtal_3'], base['Xtal_1'], base['Xtal_2']])
    history = []

    def cost(p):
        lam, beta, gam = np.abs(p) * scale
        if not (1.0 < gam < 2000.0):
            return 1e3
        try:
            out = m.run('preferred', advection=advection, Xtal_3=lam,
                        Xtal_1=beta, Xtal_2=gam)
            r = misfit(out, z, mg)
        except Exception:
            return 1e3
        if not np.isfinite(r):
            return 1e3
        history.append((lam, beta, gam, r))
        return r

    res = minimize(cost, np.ones(3), method='Nelder-Mead',
                   options=dict(maxiter=maxiter, xatol=2e-2, fatol=2e-2))
    lam, beta, gam = np.abs(res.x) * scale
    out = m.run('preferred', advection=advection, Xtal_3=lam,
                Xtal_1=beta, Xtal_2=gam)
    if verbose:
        print(f"    evaluations: {len(history)}")
    return dict(Xtal_3=lam, Xtal_1=beta, Xtal_2=gam, out=out,
                rmse=misfit(out, z, mg))


def main():
    z, mg, _, _ = measured()
    print("Site 807A: re-fitting R(z) = lambda + beta exp(-z/gamma)\n")
    pub_off = m.run('preferred')
    pub_on = m.run('preferred', advection=True)
    print(f"  published rates, advection off : rmse {misfit(pub_off, z, mg):5.2f} mM")
    print(f"  published rates, advection on  : rmse {misfit(pub_on, z, mg):5.2f} mM")
    print("\n  fitting ...")
    f = fit(advection=True)
    print(f"\n  re-fitted, advection on        : rmse {f['rmse']:5.2f} mM")
    print(f"    lambda {f['Xtal_3']:.3e} /yr   (published 1.0e-09)")
    print(f"    beta   {f['Xtal_1']:.3e} /yr   (published 9.0e-08)")
    print(f"    gamma  {f['Xtal_2']:.1f} m        (published 140.0)")
    o = f['out']
    print(f"\n  [Mg] {1000*o['Mg_pf'][1]:.1f} -> {1000*o['Mg_pf'][142]:.1f} mM "
          f"(measured {mg[0]:.1f} -> {mg[-1]:.1f})")
    mgca = o['MgCa_sed'][1:-1]
    zz = o['depth'][1:-1]
    i = int(np.nanargmax(mgca))
    print(f"  sediment Mg/Ca peaks at {zz[i]:.0f} mbsf, up {100*(mgca[i]/mgca[0]-1):.0f}% "
          f"(paper ~180 mbsf, 35%)")
    return 0


if __name__ == '__main__':
    sys.exit(main())
