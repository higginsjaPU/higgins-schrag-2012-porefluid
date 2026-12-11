"""
Reproduce Figure 3 of Higgins & Schrag (2012): modelled depth profiles of the
pore fluid and the solid at ODP Site 807A against the measured data.

    python make_figures.py [outdir]

The measurements come from matlab/data/site807.mat and site807full.mat, which
are the data files the published MATLAB read; the column meanings are taken
from the header of the model script.
"""
import os
import sys
import warnings

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.io import loadmat

from hs2012_porefluid import run

warnings.simplefilter('ignore')
HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, '..', 'matlab', 'data')


def measurements():
    a = loadmat(os.path.join(DATA, 'site807.mat'))['site807']
    b = loadmat(os.path.join(DATA, 'site807full.mat'))['site807full']
    col = lambda m, i: m[:, i]
    # Pore-fluid Sr is tabulated in micromolar; everything else in the units
    # of the panel it is plotted in.
    return dict(
        d26Mg_pf=[(col(a, 0), col(a, 2), col(a, 3))],   # depth, value, error
        Mg_pf=[(col(b, 0), col(b, 1))],
        Ca_pf=[(col(b, 0), col(b, 2))],
        Sr_pf=[(col(b, 0), col(b, 3))],
        d44Ca_pf=[(col(b, 5), col(b, 4))],
        d26Mg_sed=[(col(b, 5), col(b, 6))],
        # two sediment datasets: Delaney's and this study's
        MgCa_sed=[(col(b, 7), col(b, 8)), (col(b, 10), col(b, 11))],
        SrCa_sed=[(col(b, 7), col(b, 9)), (col(b, 10), col(b, 12))],
    )


def main(outdir=None):
    outdir = outdir or HERE
    pref, xtal = run('preferred'), run('recryst_only')
    obs = measurements()
    v = slice(1, -1)
    z, zx = pref['depth'][v], xtal['depth'][v]

    panels = [
        ('Mg_pf', 'pore fluid Mg (mM)', 1000, True),
        ('Ca_pf', 'pore fluid Ca (mM)', 1000, True),
        ('Sr_pf', r'pore fluid Sr ($\mu$M)', 1e6, True),
        ('MgCa_sed', 'sediment Mg/Ca (mmol/mol)', 1, True),
        ('SrCa_sed', 'sediment Sr/Ca (mmol/mol)', 1, True),
        ('d26Mg_pf', r'pore fluid $\delta^{26}$Mg (‰)', 1, True),
        ('d26Mg_bulk', r'sediment $\delta^{26}$Mg (‰)', 1, False),
        ('d44Ca_pf', r'pore fluid $\delta^{44}$Ca (‰)', 1, False),
    ]

    fig, axes = plt.subplots(2, 4, figsize=(15, 8), sharey=True)
    for ax, (key, label, scale, show_xtal) in zip(axes.ravel(), panels):
        ax.plot(scale * pref[key][v], z, '-', color='k', lw=2,
                label='preferred', zorder=3)
        if show_xtal:
            ax.plot(scale * xtal[key][v], zx, '-', color='0.55', lw=1,
                    label='recrystallization only', zorder=2)
        obs_key = 'd26Mg_sed' if key == 'd26Mg_bulk' else key
        # Gaps in the data tables are filled with zeros, not blanks.
        for n, d in enumerate(obs.get(obs_key, [])):
            m = (np.isfinite(d[0]) & np.isfinite(d[1])
                 & (d[0] != 0) & (d[1] != 0))
            style = dict(ms=4, color=('tab:red', 'tab:blue')[n], zorder=4,
                         label='measured' if n == 0 else 'measured (2)')
            if len(d) == 3:
                ax.errorbar(d[1][m], d[0][m], xerr=d[2][m], fmt='o',
                            lw=0.8, **style)
            else:
                ax.plot(d[1][m], d[0][m], 'o', **style)
        ax.set_xlabel(label)
        ax.grid(alpha=0.25)
    axes[0, 0].set_ylabel('depth (mbsf)')
    axes[1, 0].set_ylabel('depth (mbsf)')
    axes[0, 0].set_ylim(1100, 0)
    axes[0, 0].legend(fontsize=8, loc='lower left')
    axes[0, 3].legend(fontsize=8, loc='lower right')
    fig.suptitle('Higgins & Schrag (2012) Figure 3 — ODP Site 807A', y=0.98)
    fig.tight_layout()
    path = os.path.join(outdir, 'fig3.png')
    fig.savefig(path, dpi=150)
    print(f"wrote {path}")


FIG5_JSON = os.path.join(HERE, '..', 'validation', 'fig5_kmgca_runs.json')

# The five runs of Figure 5. Each panel of the published figure has two
# model lines: dotted, the preferred run with only K_Mg/Ca and the seawater
# history changed; solid, the same with alpha26 re-tuned (Table 2's value).
FIG5_RUNS = {
    'low_K_dotted': ('low_K', dict(alpha_26Mg=0.9963)),
    'low_K': ('low_K', {}),
    'preferred': ('preferred', {}),
    'high_K': ('high_K', {}),
    'high_K_dotted': ('high_K', dict(alpha_26Mg=0.9963)),
}


def fig5_runs():
    """Run the five cases of Figure 5 and write them to validation/."""
    import json
    out = {}
    for lab, (scenario, kw) in FIG5_RUNS.items():
        o = run(scenario, **kw)
        v = slice(1, -1)
        z, mgca = o['depth'][v], o['MgCa_sed'][v]
        i = int(np.argmax(mgca))
        clean = lambda a: [None if not np.isfinite(x) else float(x) for x in a]
        out[lab] = dict(
            scenario=scenario, K_MgCa=o['params']['K_MgCa'],
            alpha_26Mg=o['params']['alpha_26Mg'],
            sw_history=o['params']['sw_history'],
            peak_m=float(z[i]), rise_pct=float(100 * (mgca[i] / mgca[0] - 1)),
            MgCa_1000m=float(np.interp(1000.0, z, mgca)),
            d26Mg_pf_base=float(o['d26Mg_pf'][-2]),
            Mg_pf_base_mM=float(1000 * o['Mg_pf'][-2]),
            depth=clean(o['depth']), MgCa_sed=clean(o['MgCa_sed']),
            Mg_pf_mM=clean(1000 * o['Mg_pf']), d26Mg_pf=clean(o['d26Mg_pf']),
            d26Mg_bulk=clean(o['d26Mg_bulk']))
    json.dump(out, open(FIG5_JSON, 'w'))
    print(f"wrote {FIG5_JSON}")
    return out


def fig5(outdir=None, runs=None):
    """Figure 5: the low (a) and high (b) K_Mg/Ca cases of Table 2 against
    the preferred run and the measurements. Reads validation/
    fig5_kmgca_runs.json, which fig5_runs() writes."""
    import json
    outdir = outdir or HERE
    runs = runs or json.load(open(FIG5_JSON))
    obs = measurements()
    arr = lambda a: np.array([np.nan if v is None else v for v in a])[1:-1]
    panels = [('Mg_pf_mM', 'pore fluid Mg (mM)'),
              ('MgCa_sed', 'sediment Mg/Ca (mmol/mol)'),
              ('d26Mg_pf', 'pore fluid $\\delta^{26}$Mg (‰)'),
              ('d26Mg_bulk', 'sediment $\\delta^{26}$Mg (‰)')]
    obs_key = {'Mg_pf_mM': 'Mg_pf', 'MgCa_sed': 'MgCa_sed',
               'd26Mg_pf': 'd26Mg_pf', 'd26Mg_bulk': 'd26Mg_sed'}
    fig, axes = plt.subplots(2, 4, figsize=(15, 9), sharey=True)
    for row, case in enumerate(('low_K', 'high_K')):
        lines = [('preferred', 'k', '-', 1.2, 'preferred'),
                 (case + '_dotted', 'tab:blue', ':', 2,
                  f"K = {runs[case]['K_MgCa']:.4f}, $\\alpha$ = 0.9963"),
                 (case, 'tab:blue', '-', 2,
                  f"K = {runs[case]['K_MgCa']:.4f}, $\\alpha$ = "
                  f"{runs[case]['alpha_26Mg']:.4f}")]
        for ax, (key, label) in zip(axes[row], panels):
            for lab, c, ls, lw, name in lines:
                r = runs[lab]
                ax.plot(arr(r[key]), arr(r['depth']), ls, color=c, lw=lw,
                        label=name, zorder=3)
            for n, d in enumerate(obs[obs_key[key]]):
                m = np.isfinite(d[0]) & np.isfinite(d[1]) & (d[0] != 0) & (d[1] != 0)
                ax.plot(d[1][m], d[0][m], 'o', ms=4, zorder=4,
                        color=('tab:red', 'tab:orange')[n],
                        label='measured' if n == 0 else 'measured (2)')
            ax.set_xlabel(label)
            ax.grid(alpha=0.25)
        axes[row, 0].set_ylabel('depth (mbsf)')
        axes[row, 1].legend(fontsize=7, loc='lower right')
    axes[0, 0].set_ylim(1100, 0)
    axes[0, 0].set_title('(a) low K$_{Mg/Ca}$: seawater Mg +15 mM over the last 5 Myr',
                         loc='left', fontsize=10)
    axes[1, 0].set_title('(b) high K$_{Mg/Ca}$: seawater Mg and Ca constant',
                         loc='left', fontsize=10)
    fig.suptitle('Higgins & Schrag (2012) Figure 5 — sensitivity to K$_{Mg/Ca}$')
    fig.tight_layout()
    path = os.path.join(outdir, 'fig5.png')
    fig.savefig(path, dpi=150)
    print(f"wrote {path}")


if __name__ == '__main__':
    outdir = sys.argv[1] if len(sys.argv) > 1 else None
    main(outdir)
    fig5(outdir, runs=fig5_runs())
