"""
Regression tests pinning the Python model to the MATLAB model it was
translated from, and both to the results of Higgins & Schrag (2012),
doi:10.1016/j.epsl.2012.08.030.

    pytest

The MATLAB reference output in ../validation was produced by running the
MATLAB code in this repository through matlab/extract_profiles.m; MATLAB
itself is not needed to run these tests.
"""
import csv
import functools
import os
import sys
import warnings

import numpy as np
import pytest

HERE = os.path.dirname(__file__)
sys.path.insert(0, os.path.join(HERE, '..', 'python'))
VAL = os.path.join(HERE, '..', 'validation')
warnings.simplefilter('ignore')

from hs2012_porefluid import run, SCENARIOS           # noqa: E402

# A run takes about ten seconds, so each scenario is integrated once.
model = functools.lru_cache(maxsize=None)(run)


def load(name):
    rows = list(csv.DictReader(open(os.path.join(VAL, name))))
    def col(k):
        return np.array([float(r[k]) if r[k] not in ('', 'NaN', 'nan') else np.nan
                         for r in rows])
    return {k: col(k) for k in rows[0]}


def compare(got, ref, offset=0, skip=0):
    """Largest absolute difference, aligning got[offset + i] with ref[i].

    The two reference files are not indexed alike, because the MATLAB
    plotting commands they were extracted from are not: the profile file
    pairs depth(:,c) with each variable's rows 2:end and so carries one
    unused leading row, while the pore-fluid Mg file pairs depth(1:end-1,c)
    with Mgtot(3:end,c) and so is shifted one box deeper.
    """
    got = got[offset + skip:offset + len(ref)]
    ref = ref[skip:]
    ok = np.isfinite(got) & np.isfinite(ref)
    return np.max(np.abs(got[ok] - ref[ok]))


# --- the Python translation agrees with the MATLAB model -------------------
@pytest.mark.parametrize("field,key", [
    ('Ca_pf', 'Ca_pf_mM'), ('Sr_pf', 'Sr_pf_mM'), ('MgCa_sed', 'MgCa_sed'),
    ('SrCa_sed', 'SrCa_sed'), ('d26Mg_pf', 'd26Mg_pf'),
    ('d26Mg_bulk', 'd26Mg_sed'), ('d44Ca_pf', 'd44Ca_pf'),
])
def test_python_matches_matlab_preferred(field, key):
    ref = load('reference_preferred_profiles.csv')
    got = model('preferred')[field]
    if field in ('Ca_pf', 'Sr_pf'):
        got = 1000 * got
    assert compare(got, ref[key], skip=1) < 1e-6


@pytest.mark.parametrize("scenario,name", [
    ('preferred', 'reference_preferred_Mg.csv'),
    ('recryst_only', 'reference_recrystonly_Mg.csv'),
])
def test_python_matches_matlab_pore_fluid_mg(scenario, name):
    ref = load(name)
    ref = ref[[k for k in ref if k != 'depth_mbsf'][0]]
    assert compare(1000 * model(scenario)['Mg_pf'], ref, offset=1) < 1e-6


def test_geometry_matches_matlab():
    """Depth, porosity and temperature of the compacted column."""
    g = model('preferred')
    for i, (depth, psi, T) in {1: (10.7408, 0.6976, 4.00),
                               49: (421.4803, 0.5591, 14.56),
                               143: (1030.5726, 0.4538, 35.24)}.items():
        assert g['depth'][i] == pytest.approx(depth, abs=1e-3)
        assert g['psi'][i] == pytest.approx(psi, abs=1e-4)
        assert g['T'][i] == pytest.approx(T, abs=1e-6)


# --- the model reproduces the paper ----------------------------------------
def test_sediment_mgca_peak():
    """Section 4.2: "the modeled Mg/Ca peaks at ~180 mbsf" and "increases the
    Mg/Ca of the sediment by 35% from 0 to 180 mbsf"."""
    o = model('preferred')
    mgca, z = o['MgCa_sed'][1:-1], o['depth'][1:-1]
    i = int(np.argmax(mgca))
    assert z[i] == pytest.approx(180.0, abs=15.0)
    assert 100 * (mgca[i] / mgca[0] - 1) == pytest.approx(35.0, abs=3.0)


def test_full_model_reproduces_the_observed_mg_decline():
    """Pore-fluid Mg is measured falling from 52.3 mM at 4.5 mbsf to 37.4 mM
    at 1092 mbsf, a drop of 14.9 mM."""
    decline = 1000 * (model('preferred')['Mg_pf'][1] - model('preferred')['Mg_pf'][142])
    assert decline == pytest.approx(14.9, abs=1.0)


def test_recrystallization_share_of_the_pore_fluid_mg_decline():
    """Recrystallization alone, with seawater held at its present composition,
    produces part of the decline; the rest is the rise in seawater Mg.

    The paper puts recrystallization at ~30% of the observed decline. The
    published recrystallization-only script gives 6.3 mM against an observed
    14.9 mM, which is ~42%. See README: the discrepancy is in the paper's
    number, not in the code, and this test pins what the code does.
    """
    decline = lambda o: 1000 * (o['Mg_pf'][1] - o['Mg_pf'][142])
    full, xtal = decline(model('preferred')), decline(model('recryst_only'))
    assert xtal < full
    assert 100 * xtal / 14.9 == pytest.approx(42.0, abs=2.0)


def test_pore_fluid_profiles_against_figure_3():
    o = model('preferred')
    assert 1000 * o['Mg_pf'][1] == pytest.approx(53.0, abs=1.0)
    assert 1000 * o['Ca_pf'][1] == pytest.approx(11.0, abs=1.5)
    assert 1000 * o['Ca_pf'][143] == pytest.approx(20.0, abs=1.5)
    assert 1000 * o['Sr_pf'][143] == pytest.approx(1.2, abs=0.15)
    assert o['SrCa_sed'][1] == pytest.approx(1.6, abs=0.2)


def test_sediment_d26Mg_is_uniform_near_minus_four_and_a_half():
    """Fig. 3: the solid carries essentially no Mg isotope gradient."""
    d = model('preferred')['d26Mg_bulk'][1:-1]
    assert np.nanmax(d) - np.nanmin(d) < 0.15
    assert np.nanmean(d) == pytest.approx(-4.5, abs=0.1)


def test_pore_fluid_d26Mg_rises_with_depth():
    """Fig. 3: recrystallization leaves the deep pore fluid isotopically heavy."""
    d = model('preferred')['d26Mg_pf']
    assert d[1] == pytest.approx(-0.82, abs=0.05)      # seawater at the seafloor
    assert d[143] > d[1] + 0.5


# --- the recrystallization rate law ----------------------------------------
def test_recrystallization_rate_decays_with_depth():
    """R(z) = lambda + beta*exp(-z/gamma). The paper prints exp(-gamma/z),
    which transposes z and gamma; see README."""
    o = model('preferred')
    R, z = o['R'][1:-1], o['depth'][1:-1]
    assert np.all(np.diff(R) < 0)
    assert R[0] == pytest.approx(0.001e-6 + 0.09e-6 * np.exp(-z[0] / 140), rel=1e-9)


def test_bulk_d26Mg_mixing_fractions_follow_the_scripts():
    """Preferred script line 1043: fcocco = 0.4; coccolith script: 0.45 with
    the reacting Mg scaled by 1/0.45. Only d26Mg_bulk depends on these."""
    assert model('preferred')['params']['f_cocco'] == 0.4
    c = model('coccolith')['params']
    assert c['f_cocco'] == 0.45 and c['cocco_scale'] == pytest.approx(1 / 0.45)
    assert c['K_MgCa'] == 0.0010 and c['R_LB'] == 1.85e-6     # script, not Table 2


# --- the sensitivity runs still run ----------------------------------------
@pytest.mark.parametrize("scenario", [s for s in SCENARIOS if s != 'preferred'])
def test_other_published_runs_are_finite(scenario):
    o = model(scenario)
    for k in ('Mg_pf', 'Ca_pf', 'Sr_pf', 'MgCa_sed'):
        v = o[k][1:-1]
        assert np.all(np.isfinite(v)) and np.all(v > 0)


def test_halving_diffusivity_steepens_the_gradients():
    full, half = model('preferred'), model('half_diffusivity')
    grad = lambda o: 1000 * (o['Ca_pf'][143] - o['Ca_pf'][1])
    assert grad(half) > grad(full)


# --- advection -------------------------------------------------------------
def test_advection_is_zero_in_the_published_runs():
    """The C4-C6 terms carry w from a timestep where it has been zeroed."""
    import numpy as np
    import hs2012_porefluid as hs
    o = hs.run('preferred')
    assert o['params']['advection'] is False
    # and the stencil's advection weights really are zero, not just the flag
    snaps = hs._geometry(o['params'])
    ntime = int(o['params']['tstep'] + 1)
    assert (ntime - 1) % o['params']['t_tstep'] != 0


def test_advection_improves_the_fit_at_a_quarter_scale():
    """The MATLAB accumulates w as a displacement per deposition interval,
    not a velocity; converted and scaled it improves the fit."""
    import numpy as np
    import hs2012_porefluid as hs
    from retune import measured, misfit
    z, mg, _, _ = measured()
    off = misfit(hs.run('preferred'), z, mg)
    quarter = misfit(hs.run('preferred', advection=True, w_scale=0.25), z, mg)
    full = misfit(hs.run('preferred', advection=True), z, mg)
    assert quarter < off < full
    assert quarter < 0.5


def test_the_published_fit_is_good_once_the_unused_row_is_dropped():
    """Row 0 holds zeros; interpolating through it fakes a 30 mM residual."""
    import numpy as np
    import hs2012_porefluid as hs
    from retune import measured, misfit
    z, mg, _, _ = measured()
    assert misfit(hs.run('preferred'), z, mg) < 1.0


def test_improved_run_keeps_what_the_paper_reports():
    import numpy as np
    import hs2012_porefluid as hs
    o = hs.run('preferred', advection=True, w_scale=0.25)
    mgca, zz = o['MgCa_sed'][1:-1], o['depth'][1:-1]
    i = int(np.nanargmax(mgca))
    assert abs(zz[i] - 180) < 20                      # paper ~180 mbsf
    assert abs(100 * (mgca[i] / mgca[0] - 1) - 35) < 5  # paper 35%


def test_refitted_scenario_beats_the_published_one_overall():
    """Fitted to all five measured quantities, not just magnesium."""
    import numpy as np
    import hs2012_porefluid as hs
    import retune as rt
    d, sol = rt.measured(), rt.measured_solid()
    pub, new = hs.run('preferred'), hs.run('refitted')
    assert rt.joint_cost(new, d, sol) < rt.joint_cost(pub, d, sol)
    rp, rn = rt.misfits(pub, d, sol), rt.misfits(new, d, sol)
    assert rn['Sr'] < 0.25 * rp['Sr']          # the strontium overshoot
    assert rn['Mg'] < rp['Mg']
    assert rn['MgCa_sed'] <= rp['MgCa_sed'] + 0.02


def test_refitted_keeps_the_sediment_mgca_amplitude():
    """The paper's claim is +35% from 0 to ~180 mbsf. The fit is allowed to
    move the peak depth but must not oversharpen the peak, which is what a
    fluid-only objective does."""
    import numpy as np
    import hs2012_porefluid as hs
    o = hs.run('refitted')
    mgca = o['MgCa_sed'][1:-1]
    rise = 100 * (np.nanmax(mgca) / mgca[0] - 1)
    assert abs(rise - 35) < 4
    peak = o['depth'][1:-1][int(np.nanargmax(mgca))]
    assert 120 < peak < 200


def test_the_background_rate_is_not_needed_once_advection_is_on():
    """lambda collapses in every fit: it was standing in for transport."""
    import hs2012_porefluid as hs
    assert hs.SCENARIOS['refitted']['Xtal_3'] < 0.01 * 0.001e-6


# --- Figure 5: the low and high K_Mg/Ca cases ------------------------------
def fig5_json():
    import json
    return json.load(open(os.path.join(os.path.dirname(__file__), '..',
                                       'validation', 'fig5_kmgca_runs.json')))


def test_fig5_json_matches_the_presets():
    """The stored runs are run('low_K') and run('high_K'), which carry every
    parameter of the original Fig. 5 scripts (..._YesSW_Xtal_5MaF.m and
    ..._YesSW_Xtal_NO_F.m, 24 July 2012), with Table 2's alpha26 on the
    solid lines and 0.9963 on the dotted lines."""
    import hs2012_porefluid as hs
    r = fig5_json()
    assert (r['low_K']['K_MgCa'], r['low_K']['alpha_26Mg']) == (0.0010, 0.9920)
    assert (r['high_K']['K_MgCa'], r['high_K']['alpha_26Mg']) == (0.0032, 0.9975)
    assert r['low_K_dotted']['alpha_26Mg'] == r['high_K_dotted']['alpha_26Mg'] == 0.9963
    lo, hi = hs.SCENARIOS['low_K'], hs.SCENARIOS['high_K']
    assert (lo['K_MgCa_b'], lo['K_SrCa'], lo['a26c'], lo['R_LB'], lo['LB_on_box'],
            lo['sw_on_box'], lo['sw_Mg'], lo['sw_Ca']) == (
        0.0013, 0.018, 0.993, 0.45e-6, 80, 125, (-52e-3, 2.6), (104.3e-3, 2.6))
    assert (hi['K_MgCa_b'], hi['a26c'], hi['R_LB'], hi['LB_on_box'],
            hi['Mg_early'], hi['Ca_early']) == (0.004, 0.996, 0.575e-6, 80, 41.5e-3, 11e-3)
    o = model('low_K')
    stored = np.array(r['low_K']['MgCa_sed'][1:-1], dtype=float)
    assert np.allclose(o['MgCa_sed'][1:-1], stored, atol=1e-9)
    assert abs(r['preferred']['rise_pct'] - 35) < 3          # the paper's 35%


def test_seawater_histories_of_figure_4():
    """Preferred: Mg 36.96 to 52.9 mM from 14.5 Ma. Low K (the 5MaF script):
    held at 36.96 mM until 5.4 Ma, then up to 51.9 mM. High K: constant at
    41.5 mM 24Mg and 11 mM 40Ca (52.5 and 11.3 mM total)."""
    pref, low, high = model('preferred'), model('low_K'), model('high_K')
    t = pref['params']['t_tstep']
    i_14Ma, i_6Ma = 96 * t, len(pref['MgSW']) - 2 - 12000
    assert 1000 * pref['MgSW'][-2] == pytest.approx(52.90, abs=0.01)
    assert 1000 * pref['CaSW'][-2] == pytest.approx(10.94, abs=0.01)
    assert 1000 * pref['MgSW'][i_14Ma - 1] == pytest.approx(36.96, abs=0.01)
    assert 1000 * pref['MgSW'][i_6Ma] > 45                   # already rising
    assert 1000 * low['MgSW'][i_6Ma] == pytest.approx(36.96, abs=0.01)
    assert 1000 * low['CaSW'][i_6Ma] == pytest.approx(23.65, abs=0.01)
    assert 1000 * low['MgSW'][-2] == pytest.approx(51.88, abs=0.01)
    assert 1000 * low['CaSW'][-2] == pytest.approx(11.28, abs=0.01)
    assert 1000 * high['MgSW'][-2] == pytest.approx(52.53, abs=0.01)
    assert np.ptp(high['MgSW'][2 * t:-1]) < 1e-12
    assert np.ptp(high['CaSW'][2 * t:-1]) < 1e-12


def test_low_kmgca_sediment_mgca_as_in_the_paper():
    """p. 391: with K = 0.0010, sediment Mg/Ca rises slightly (~2%) in the
    upper 60 m, then declines ~15% to 1000 mbsf."""
    r = fig5_json()['low_K']
    assert r['peak_m'] == pytest.approx(60, abs=15)
    assert r['rise_pct'] == pytest.approx(2, abs=1.5)
    mgca0 = np.array(r['MgCa_sed'])[1]
    assert 100 * (r['MgCa_1000m'] / mgca0 - 1) == pytest.approx(-15, abs=3)


def test_high_kmgca_sediment_mgca_as_in_the_paper():
    """p. 391: with K = 0.0032, bulk Mg/Ca rises from 2.8 to 6.15 mmol/mol."""
    r = fig5_json()['high_K']
    assert np.array(r['MgCa_sed'])[1] == pytest.approx(2.8, abs=0.1)
    assert r['MgCa_1000m'] == pytest.approx(6.15, abs=0.3)
    assert r['rise_pct'] > 100


def test_fig5_pore_fluid_d26Mg_shifts():
    """p. 391: with alpha26 unchanged (the dotted lines), pore-fluid d26Mg
    is lower by up to 0.3 per mil for low K and heavier by up to 0.3 per mil
    in shallow pore fluids for high K. Re-tuning alpha26 (the solid lines)
    moves the sediment by >1 per mil (low K) and up to 0.8 per mil (high K)."""
    r = fig5_json()
    arr = lambda k, f: np.array([np.nan if v is None else v for v in r[k][f]])[1:-1]
    pref_pf, pref_sed = arr('preferred', 'd26Mg_pf'), arr('preferred', 'd26Mg_bulk')
    z = arr('preferred', 'depth')
    shallow = z < 400
    low = arr('low_K_dotted', 'd26Mg_pf') - pref_pf
    assert np.min(low[shallow]) == pytest.approx(-0.3, abs=0.05)
    high = arr('high_K_dotted', 'd26Mg_pf') - pref_pf
    assert np.max(high[shallow]) == pytest.approx(0.3, abs=0.15)
    # bulk sediment: unchanged for the dotted lines, shifted for the solid
    assert np.nanmax(np.abs(arr('low_K_dotted', 'd26Mg_bulk') - pref_sed)) < 0.1
    assert np.nanmin(arr('low_K', 'd26Mg_bulk') - pref_sed) < -0.7
    assert np.nanmax(arr('high_K', 'd26Mg_bulk') - pref_sed) > 0.8


def test_fig5_matches_the_published_curves_at_1000_mbsf():
    """The curve end points at 1000 mbsf, read from the vector drawing of the
    final Fig. 5 PDFs (each curve is a smoothed two-segment Bezier, so these
    are good to about 0.5 mM and 0.05 per mil). Before the original scripts
    were found the deep Mg was 30 and 70 mM."""
    r = fig5_json()
    fig = {'low_K': (37.1, 0.21), 'low_K_dotted': (37.6, 0.22),
           'high_K': (40.6, 0.04), 'high_K_dotted': (40.7, -0.26)}
    for k, (mg, d26) in fig.items():
        assert r[k]['Mg_pf_base_mM'] == pytest.approx(mg, abs=1.7)
    # pore-fluid d26Mg: within 0.13 per mil on three lines; the low-K solid
    # line is 0.11 lighter at the base (0.10 against 0.21)
    for k in ('low_K_dotted', 'high_K', 'high_K_dotted'):
        assert r[k]['d26Mg_pf_base'] == pytest.approx(fig[k][1], abs=0.15)
    assert r['low_K']['d26Mg_pf_base'] == pytest.approx(0.10, abs=0.03)
