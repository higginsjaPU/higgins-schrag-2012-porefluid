"""
Higgins & Schrag (2012) sediment-pore fluid model, ODP Site 807A.

A translation of PFMgCaSrcarb807_YesSW_YesXtal_14Ma_F.m and its siblings,
doi:10.1016/j.epsl.2012.08.030.

The MATLAB holds every variable as a [box, timestep] array and anchors the
sediment column at the last row, shifting the contents up by one row each
time a layer is deposited. Here the same column is a fixed-length vector in
which index 0 is the shallowest box and index N-1 the base, the column
occupies indices E-K .. E while K layers have been deposited, and only the
current and next timestep are kept. Index arithmetic follows the MATLAB
exactly: MATLAB `end-j` is `E-j` below.

Two features of the original are reproduced deliberately rather than tidied
away, because the published results depend on them:

  * The finite-difference coefficients C1..C30 carry no time index in the
    MATLAB, so the loop that fills them leaves behind the values for the
    final timestep, and the chemistry loop then uses those for every step.
  * Several reaction terms read the distribution-coefficient ratio or the
    solid:fluid ratio M one box away from the box being updated. The
    offsets are kept as written and flagged in comments.

    run('preferred')  ->  dict of final depth profiles

See notes/details.md for which published run each scenario is.
"""
import numpy as np
from scipy.optimize import brentq

# --- scenarios -------------------------------------------------------------
# Only the parameters that differ between the published runs; everything else
# is shared. Table 2 of the paper specifies each of these.
SCENARIOS = {
    # Fig. 3 and Fig. 4, thick line. Table 2 "Preferred".
    'preferred': dict(),
    # Fig. 3, thin line: recrystallization alone, with seawater held at its
    # present composition and no flux across the lower boundary.
    'recryst_only': dict(sw_history='constant', Mg_early=41.5e-3,
                         Ca_early=11e-3, R_LB=0.0),
    # Fig. 5a, solid line: Table 2 "Low K_Mg/Ca". Every value is from the
    # original script PFMgCaSrcarb807_YesSW_Xtal_5MaF.m (24 July 2012, same
    # day as the preferred script), found in JAH's Dropbox in 2026-12. Besides
    # K and alpha26 (Table 2) it changes the lower boundary (K_LB 0.0013,
    # a26 at the boundary 0.993, R_LB 0.45e-6 from box 80), K_Sr/Ca 0.018,
    # and the seawater ramp (Fig. 4 thin line: starts at box 125, steeper).
    # None of these are in Table 2. The dotted line of Fig. 5a is
    # run('low_K', alpha_26Mg=0.9963), as commented in the script.
    'low_K': dict(K_MgCa=0.0010, K_MgCa_b=0.0013, K_SrCa=0.018,
                  alpha_26Mg=0.9920, a26c=0.993, R_LB=0.45e-6, LB_on_box=80,
                  sw_on_box=125, sw_Mg=(-52e-3, 2.6), sw_Ca=(104.3e-3, 2.6)),
    # Fig. 5b: Table 2 "High K_Mg/Ca", from PFMgCaSrcarb807_YesSW_Xtal_NO_F.m
    # (24 July 2012). Seawater held at 41.5 mM 24Mg and 11 mM 40Ca throughout
    # (Fig. 4 dotted line); K_LB 0.004, boundary a26 0.996, R_LB 0.575e-6
    # from box 80. The saved script has alpha26 0.9963 with Table 2's
    # 0.9975 commented beside it, so the saved state is the dotted line of
    # Fig. 5b and the solid line is this preset.
    'high_K': dict(K_MgCa=0.0032, K_MgCa_b=0.004, alpha_26Mg=0.9975,
                   a26c=0.996, R_LB=0.575e-6, LB_on_box=80,
                   sw_history='constant', Mg_early=41.5e-3, Ca_early=11e-3),
    # The reconstructions used before the Fig. 5 scripts were found: Table 2's
    # K and alpha26 only, everything else as the preferred run. Kept so the
    # comparison in notes/details.md can be rerun.
    'low_K_table2_only': dict(K_MgCa=0.0010, alpha_26Mg=0.9920,
                              sw_history='ramp_Myr'),
    'high_K_table2_only': dict(K_MgCa=0.0032, alpha_26Mg=0.9975,
                               sw_history='constant', Mg_early=41.5e-3,
                               Ca_early=11e-3),
    # Fig. 6: the coccolith fraction treated as a separate phase. These are
    # the values of the ..._cocco_F.m script, which differ from Table 2 in
    # K_MgCa (script 0.0010, table 0.0012) and R_LB (script 1.85, table
    # 1.25 by omission). See notes/details.md, "Known departures".
    'coccolith': dict(R_LB=1.85e-6, K_MgCa=0.0010, K_MgCa_b=0.00045,
                      Mg_solid=1.8e-3, alpha_26Mg=0.99525, a26c=0.9945,
                      d26Mg_sed_init=-2.5, f_cocco=0.45, cocco_scale=1 / 0.45),
    # Sensitivity test: molecular diffusivities halved.
    'half_diffusivity': dict(diffusivity_factor=0.5),
    # The preferred run with compaction advection on and the rate law,
    # advection scale and K_Sr/Ca fitted jointly to everything measured at
    # the site: pore-fluid Mg, Ca and Sr and sediment Mg/Ca and Sr/Ca.
    # K_Mg/Ca is held at the published 0.0024. Better than the published run
    # on three of the five (Mg, Sr, sediment Sr/Ca), unchanged on sediment
    # Mg/Ca and worse on pore-fluid Ca.
    # See notes/details.md.
    'refitted': dict(advection=True, w_scale=0.358866, K_SrCa=0.0214962,
                     Xtal_3=2.46463e-13, Xtal_1=1.09969e-07, Xtal_2=107.407),
}


def _geometry(P):
    """Everything the chemistry loop needs that depends only on burial.

    Returns a list of per-deposition-event snapshots. The MATLAB recomputes
    these inside a loop over every timestep, but they change only when a
    layer is added, so one snapshot per event is equivalent.
    """
    N, E, dt = P['N'], P['N'] - 1, P['dt']
    z0, omega, zeta, gamma, beta = P['z0'], P['omega'], P['zeta'], P['gamma'], P['beta']
    Tp0, Tgrad, t_tstep = P['Tp0'], P['Tgrad'], P['t_tstep']
    fD = P['diffusivity_factor']

    def diffusivities(T, psi):
        # Molecular diffusion in free solution, corrected for tortuosity by
        # 1 - ln(psi^2), converted from 1e-6 cm2/s to m2/yr.
        s = (60 * 60 * 24 * 365.15) / (100.0 ** 2) / (1 - np.log(psi ** 2))
        return (fD * (3.43 + 0.144 * T) * 1e-6 * s,
                fD * (3.69 + 0.169 * T) * 1e-6 * s,
                fD * (3.60 + 0.179 * T) * 1e-6 * s)

    def new_layer_thickness(z_top):
        # Uncompacted thickness omega of sediment, compacted against the
        # porosity-depth curve at the current top of the column.
        f = lambda z: z * (1 - (gamma * np.exp(beta * (z_top + 0.5 * z)) + zeta)) - omega
        return brentq(f, 1e-9, 10 * z0 + 10 * omega)

    z = np.zeros(N); psi = np.zeros(N); depth = np.zeros(N)
    T = np.zeros(N); w = np.zeros(N); M = np.zeros(N); R = np.zeros(N)
    D24 = np.zeros(N); D86 = np.zeros(N); D40 = np.zeros(N)
    d_psi = np.zeros(N)

    # first layer (MATLAB `for r = 1`)
    zn = new_layer_thickness(0.0)
    z[E] = zn; depth[E] = zn; psi[E] = 1 - omega / zn
    T[E] = Tp0
    D24[E], D86[E], D40[E] = diffusivities(T[E], psi[E])
    R[E] = P['Xtal_3'] + P['Xtal_1'] * np.exp(-depth[E] / P['Xtal_2'])
    M[E] = 2.8 * (1 - psi[E]) / psi[E]

    snaps, w_prev = [], np.zeros(N)
    for K in range(1, P['K_max'] + 1):
        # shift the existing column one box toward the surface
        sl, slo = slice(E - K, E), slice(E - K + 1, E + 1)
        psi_old = psi.copy()
        for a in (z, psi, T, depth, D24, D86, D40):
            a[sl] = a[slo]
        R[sl] = P['Xtal_3'] + P['Xtal_1'] * np.exp(-depth[sl] / P['Xtal_2'])
        M[sl] = 2.7 * (1 - psi[sl]) / psi[sl]

        # add the new layer at the base
        zn = new_layer_thickness(depth[E])
        depth[E] = depth[E] + zn
        z[E] = zn
        psi[E] = 1 - omega / zn
        T[E] = T[E] + Tgrad
        R[E] = P['Xtal_3'] + P['Xtal_1'] * np.exp(-depth[E] / P['Xtal_2'])
        M[E] = 2.7 * (1 - 0.2) / 0.2          # as written: fixed 0.2, not psi[E]
        D24[E], D86[E], D40[E] = diffusivities(T[E], psi[E])

        d_psi = np.maximum(psi_old - psi, 0.0)

        # compaction-driven pore-fluid velocity, integrated up from the base
        w[E] = (1 / -0.2) * 0.25 * z[E]
        for n in range(1, K + 1):
            w[E - n] = w_prev[E - n + 1] + (1 / -psi[E - n]) * d_psi[E - n] * z[E - n]
        if K >= 1:
            w[E - K + 1] = w[E - K + 2] if K >= 2 else w[E - K + 1]
        w_prev = w.copy()

        # grid spacings and the gradients that enter the transport operator
        zed_dm1 = np.zeros(N); zed_dp1 = np.zeros(N)
        dD24 = np.zeros(N); dD86 = np.zeros(N); dD40 = np.zeros(N); dpsi = np.zeros(N)
        k = np.arange(1, K)                       # k = 1 .. K-1
        if k.size:
            i = E - k
            zed_dm1[i] = 0.5 * (z[i - 1] + z[i])
            zed_dp1[i] = 0.5 * (z[i + 1] + z[i])
        zed_dp1[E - K] = 0.5 * (z[E - K + 1] + z[E - K])
        zed_dm1[E] = 0.5 * (z[E - 1] + z[E])
        dD24[E - K] = (D24[E - K + 1] - D24[E - K]) / zed_dp1[E - K]
        dD86[E - K] = (D86[E - K + 1] - D86[E - K]) / zed_dp1[E - K]
        dD40[E - K] = (D40[E - K + 1] - D40[E - K]) / zed_dp1[E - K]
        dpsi[E - K] = (psi[E - K + 1] - psi[E - K]) / zed_dp1[E - K]

        if k.size:
            # three-point gradients on the uneven grid, replacing the
            # two-point values above for the interior boxes
            i = E - k
            a, b = zed_dm1[i + 1], zed_dp1[i]
            for dst, src in ((dD24, D24), (dD86, D86), (dD40, D40), (dpsi, psi)):
                dst[i] = (-b * src[i - 1] / (a * (a + b))
                          + (b - a) * src[i] / (a * b)
                          + a * src[i + 1] / (b * (a + b)))

        snaps.append(dict(depth=depth.copy(), psi=psi.copy(), z=z.copy(), T=T.copy(),
                          w=w.copy(), M=M.copy(), R=R.copy(), D24=D24.copy(),
                          D86=D86.copy(), D40=D40.copy(), zed_dm1=zed_dm1,
                          zed_dp1=zed_dp1, dD24=dD24, dD86=dD86, dD40=dD40,
                          dpsi=dpsi))
    return snaps


def _coefficients(g, K, N, dt, w=None):
    """C1..C30 of the MATLAB, collapsed into the three stencil weights that
    each species actually uses. Built from one geometry snapshot.

    `w` is the compaction velocity to use in the advection terms C4-C6. The
    MATLAB sets w to zero on every timestep that does not deposit a layer,
    and the timestep whose coefficients survive is not one of those, so the
    advection terms are identically zero in the published runs. Passing w
    explicitly keeps that visible rather than buried in an index.
    """
    E = N - 1
    k = np.arange(1, K + 1)
    i = E - k
    a, b = g['zed_dm1'][i + 1], g['zed_dp1'][i]
    psi = g['psi'][i]
    w = np.zeros_like(psi) if w is None else w[i]
    up, mid, dn = -b / (a * (a + b)), (b - a) / (a * b), a / (b * (a + b))

    out = {}
    for name, D, dD in (('Mg', g['D24'][i], g['dD24'][i]),
                        ('Sr', g['D86'][i], g['dD86'][i]),
                        ('Ca', g['D40'][i], g['dD40'][i])):
        diff_up = 2 * D / (a * (a + b))          # C1  / C13 / C19
        diff_mid = 2 * D / (a * b)               # C2  / C14 / C20
        diff_dn = 2 * D / (b * (a + b))          # C3  / C15 / C21
        grad = (D / psi) * g['dpsi'][i]          # porosity-gradient term
        A = np.zeros(N); B = np.zeros(N); G = np.zeros(N)
        A[i] = diff_up - w * up + dD * up + grad * up
        B[i] = dD * mid + grad * mid - diff_mid - w * mid + 1.0 / dt
        G[i] = diff_dn + dD * dn + grad * dn - w * dn
        out[name] = (A, B, G)
    return out


def run(scenario='preferred', **overrides):
    """Integrate the model and return the final depth profiles."""
    if scenario not in SCENARIOS:
        raise ValueError(f"unknown scenario {scenario!r}; choose from {list(SCENARIOS)}")
    P = dict(
        dt=1000 / 2,
        tstep=int((1703 * 35 / 5 * 3 + 9000) * 2),
        t_tstep=int(8 * 35 * 3 * 0.75),
        psi_init=0.82,
        Tp0=4.0, Tgrad=0.22,
        zeta=0.37, gamma=0.33, beta=-1 / 750, z0=4.0,
        K_MgCa=0.0024, K_MgCa_b=0.0017, K_SrCa=0.016,
        Xtal_1=0.09e-6, Xtal_2=140.0, Xtal_3=0.001e-6,
        R_LB=1.25e-6,
        Mg_solid=22e-3, Ca_solid=9.65, Sr_solid=1.65e-3,
        alpha_26Mg=0.9963, alpha_25Mg=0.998, a25c=0.9975, a26c=0.995,
        # Seawater Mg and Ca through time at the upper boundary. 'preferred'
        # is the form hard-coded in the MATLAB: the early values until box
        # sw_on_box, then Mg = a + (b*r - 25*t_tstep)/ntime*38.36e-3 with
        # (a, b) = sw_Mg, and Ca = a - (b*r - 25*t_tstep)/ntime*38.5e-3 with
        # (a, b) = sw_Ca. The defaults are the preferred script (Fig. 4
        # thick line, from 14.5 Ma); the low K script uses other numbers.
        # 'constant' holds Mg_early and Ca_early throughout. 'ramp_Myr'
        # (used only by low_K_table2_only) holds the early values until
        # sw_ramp_Myr before the present, then ramps linearly to the
        # preferred present-day values.
        sw_history='preferred', sw_on_box=96,
        sw_Mg=(12.1e-3, 0.95), sw_Ca=(38.9e-3, 0.91), sw_ramp_Myr=5.0,
        Mg_early=29.2e-3, Ca_early=23e-3,
        # The lower-boundary exchange is switched on at box LB_on_box.
        LB_on_box=70,
        diffusivity_factor=1.0, d26Mg_sed_init=-4.5,
        # Bulk-sediment d26Mg is a two-component mixture drawn after the
        # run: f_cocco of the reacting Mg with (1 - f_cocco) of unreactive
        # foraminiferal Mg. The preferred script uses 0.4 (line 1043), the
        # coccolith script 0.45.
        f_cocco=0.4, Mg_foram=42e-3, d26Mg_foram=-4.65, cocco_scale=1.0,
        advection=False,
    )
    P.update(SCENARIOS[scenario])
    P.update(overrides)
    if 'seawater_history' in P:          # the old boolean, kept as an alias
        P['sw_history'] = 'preferred' if P.pop('seawater_history') else 'constant'
    if P['sw_history'] not in ('preferred', 'ramp_Myr', 'constant'):
        raise ValueError(f"unknown sw_history {P['sw_history']!r}")

    dt, tstep, t_tstep = P['dt'], P['tstep'], P['t_tstep']
    ntime = int(tstep + 1)
    sed_step = int(np.ceil(tstep / t_tstep))
    N = sed_step + 1
    E = N - 1
    P['N'], P['K_max'] = N, ntime // t_tstep

    # uncompacted column thickness, from the observed porosity-depth curve
    kk = np.arange(1, 1001)
    psi_z = 0.5 * np.exp(-kk / 500) + 0.32
    h = (1 - psi_z) / (1 - psi_z[0])
    sedrate_unc = h.sum() / (dt * tstep)
    P['omega'] = sedrate_unc * dt * t_tstep * (1 - P['psi_init'])

    # --- isotope reference ratios and end-member compositions --------------
    Mg2524STD, Mg2624STD = 0.12663, 0.13932
    Mg2524SW = (0.52 * -0.82 / 1000 + 1) * Mg2524STD
    Mg2624SW = (-0.82 / 1000 + 1) * Mg2624STD
    d_sed = P['d26Mg_sed_init']
    Mg2524sed = (0.52 * d_sed / 1000 + 1) * Mg2524STD
    Mg2624sed = (d_sed / 1000 + 1) * Mg2624STD
    Sr8786, Sr8886 = 7 / 9.86, 82.58 / 9.86
    Ca4440STD, Ca4240STD = 2.086 / 96.941, 0.647 / 96.941
    Ca4440SW = (0.9 / 1000 + 1) * Ca4440STD
    Ca4240SW = (0.45 / 1000 + 1) * Ca4240STD
    Ca4440sed = (-0.6 / 1000 + 1) * Ca4440STD
    Ca4240sed = (-0.3 / 1000 + 1) * Ca4240STD

    Mg_solid, Ca_solid, Sr_solid = P['Mg_solid'], P['Ca_solid'], P['Sr_solid']
    Mgt_solid = Mg_solid * (1 + Mg2524sed + Mg2624sed)
    Srt_solid = Sr_solid * (1 + Sr8786 + Sr8886)
    Cat_solid = Ca_solid * (1 + Ca4240sed + Ca4440sed)
    TOT = Cat_solid + Mgt_solid + Srt_solid

    K_MgCa, K_MgCa_b, K_SrCa = P['K_MgCa'], P['K_MgCa_b'], P['K_SrCa']
    a25b, a26b = P['alpha_25Mg'], P['alpha_26Mg']
    a25c, a26c = P['a25c'], P['a26c']

    snaps = _geometry(P)
    # C1..C30 are not indexed by time in the MATLAB, so the chemistry loop
    # inherits the values left behind for the last timestep. Reproduced here.
    # The coefficients left behind by the MATLAB belong to r = ntime - 1,
    # which is not a deposition step, so w there is zero and the advection
    # terms vanish. `advection=True` instead uses the compaction velocity
    # from the last deposition event, which is the transport the paper
    # describes: "transport by diffusion and advection".
    r_last = ntime - 1
    if P.get('advection'):
        # The MATLAB accumulates w as a displacement per deposition interval,
        # not a velocity: w(end) = -1.25 * zed is of order 9 m, which as m/yr
        # would be absurd for pore fluid but is a sensible 3e-5 m/yr once
        # divided by the interval, t_tstep * dt = 315 kyr.
        w_last = snaps[-1]['w'] / (t_tstep * dt) * P.get('w_scale', 1.0)
    else:
        w_last = snaps[-1]['w'] if r_last % t_tstep == 0 else None
    coef = _coefficients(snaps[-1], P['K_max'], N, dt, w=w_last)
    A_Mg, B_Mg, G_Mg = coef['Mg']
    A_Sr, B_Sr, G_Sr = coef['Sr']
    A_Ca, B_Ca, G_Ca = coef['Ca']

    z = lambda: np.zeros(N)
    Mg24, Mg25, Mg26 = z(), z(), z()
    Mg24s, Mg25s, Mg26s = z(), z(), z()
    Sr86, Sr87, Sr88 = z(), z(), z()
    Sr86s, Sr87s, Sr88s = z(), z(), z()
    Ca40, Ca42, Ca44 = z(), z(), z()
    Ca40s, Ca42s, Ca44s = z(), z(), z()

    r0 = 2 * t_tstep
    for j in (0, 1):                      # MATLAB `for k = 1:2` initial state
        Mg24s[E - j] = Mg_solid
        Sr86s[E - j] = Sr_solid
        Ca40s[E - j] = Ca_solid
        Mg24[E - j] = 25e-3
        Sr86[E - j] = 9e-6
        Ca40[E - j] = 25e-3
    Mg25s[:] = Mg24s * Mg2524sed; Mg26s[:] = Mg24s * Mg2624sed
    Mg25[:] = Mg24 * Mg2524SW;    Mg26[:] = Mg24 * Mg2624SW
    Sr87s[:] = Sr86s * Sr8786;    Sr88s[:] = Sr86s * Sr8886
    Sr87[:] = Sr86 * Sr8786;      Sr88[:] = Sr86 * Sr8886
    Ca42s[:] = Ca40s * Ca4240sed; Ca44s[:] = Ca40s * Ca4440sed
    Ca42[:] = Ca40 * Ca4240SW;    Ca44[:] = Ca40 * Ca4440SW

    Mgtot = Mg24 + Mg25 + Mg26;    Mgtot_s = Mg24s + Mg25s + Mg26s
    Srtot = Sr86 + Sr87 + Sr88;    Srtot_s = Sr86s + Sr87s + Sr88s
    Catot = Ca40 + Ca42 + Ca44;    Catot_s = Ca40s + Ca42s + Ca44s

    MgSW = np.zeros(ntime + 1)
    CaSW = np.zeros(ntime + 1)

    # Seawater at the upper boundary. The 'preferred' branch is the MATLAB
    # expression verbatim (preferred script lines 593-597 and 907-911):
    # 24Mg 29.2 mM and 40Ca 23 mM until r = sw_on_box*t_tstep, then linear
    # in r to the present.
    (mg_a, mg_b), (ca_a, ca_b) = P['sw_Mg'], P['sw_Ca']

    def sw_ramp(r, mg_a=mg_a, mg_b=mg_b, ca_a=ca_a, ca_b=ca_b):
        return (mg_a + ((mg_b * r - 25 * t_tstep) / ntime) * 38.36 / 1000,
                ca_a - ((ca_b * r - 25 * t_tstep) / ntime) * 38.5 / 1000)
    r_end = ntime - 1
    mg_end, ca_end = sw_ramp(r_end, 12.1e-3, 0.95, 38.9e-3, 0.91)
    r_on = r_end - int(round(P['sw_ramp_Myr'] * 1e6 / dt))
    sw = P['sw_history']
    sw_on = P['sw_on_box'] * t_tstep

    def seawater(r):
        if sw == 'preferred' and r >= sw_on:
            return sw_ramp(r)
        if sw == 'ramp_Myr' and r >= r_on:
            f = (r - r_on) / (r_end - r_on)
            return (P['Mg_early'] + f * (mg_end - P['Mg_early']),
                    P['Ca_early'] + f * (ca_end - P['Ca_early']))
        return P['Mg_early'], P['Ca_early']

    for r in range(r0, ntime):
        K = r // t_tstep
        Kn = (r + 1) // t_tstep
        g = snaps[K - 1]
        gn = snaps[Kn - 1]
        M, Mn = g['M'], gn['M']
        R = gn['R'].copy()
        R[E] = 0.0 if r < P['LB_on_box'] * t_tstep else P['R_LB']
        top = E - K

        # --- upper boundary: seawater through time -------------------------
        mg_sw, ca_sw = seawater(r)
        Mg24[top] = mg_sw
        Mg25[top] = mg_sw * Mg2524SW
        Mg26[top] = mg_sw * Mg2624SW
        Mgtot[top] = Mg24[top] + Mg25[top] + Mg26[top]
        MgSW[r] = Mgtot[top]
        Mg24s[top] = Mg_solid
        Mg25s[top] = Mg_solid * Mg2524sed
        Mg26s[top] = Mg_solid * Mg2624sed
        Mgtot_s[top] = Mg24s[top] + Mg25s[top] + Mg26s[top]

        Sr86[top] = 16e-6
        Sr87[top] = 16e-6 * Sr8786
        Sr88[top] = 16e-6 * Sr8886
        Srtot[top] = Sr86[top] + Sr87[top] + Sr88[top]
        Sr86s[top] = Sr_solid
        Sr87s[top] = Sr_solid * Sr8786
        Sr88s[top] = Sr_solid * Sr8886
        Srtot_s[top] = Sr86s[top] + Sr87s[top] + Sr88s[top]

        Ca40[top] = ca_sw
        Ca42[top] = ca_sw * Ca4240SW
        Ca44[top] = ca_sw * Ca4440SW
        Catot[top] = Ca40[top] + Ca42[top] + Ca44[top]
        CaSW[r] = Catot[top]
        Ca40s[top] = Ca_solid
        Ca42s[top] = Ca_solid * Ca4240sed
        Ca44s[top] = Ca_solid * Ca4440sed
        Catot_s[top] = Ca40s[top] + Ca42s[top] + Ca44s[top]

        # The MATLAB reports column r, which carries the boundary conditions
        # of step r but the chemistry of step r-1; its final update is thrown
        # away. Stopping here leaves the state it actually plots.
        if r == ntime - 1:
            break

        # index sets: `cur` is the interior, MATLAB rows end-1 .. end-K+1
        cur = slice(E - K + 1, E)
        up = slice(E - K, E - 1)
        dn = slice(E - K + 2, E + 1)
        dm1 = g['zed_dm1'][E]

        # ---------------- magnesium ---------------------------------------
        ratio_b = K_MgCa_b * (Catot_s[E - 1] / Catot[E])
        diff_b = 2 * g['D24'][E] * dt / dm1 ** 2
        nMg24_E = (diff_b * (Mg24[E - 1] - Mg24[E]) + Mg24[E]
                   - Mn[E] * R[E] * (ratio_b * Mg24[E] - Mg24s[E - 1]) * dt)
        nMg25_E = (diff_b * (Mg25[E - 1] - Mg25[E]) + Mg25[E]
                   - Mn[E] * R[E] * (K_MgCa_b * a25c * (Catot_s[E - 1] / Catot[E])
                                     * Mg25[E] - Mg25s[E - 1]) * dt)
        nMg26_E = (diff_b * (Mg26[E - 1] - Mg26[E]) + Mg26[E]
                   - Mn[E] * R[E] * (K_MgCa_b * a26c * (Catot_s[E - 1] / Catot[E])
                                     * Mg26[E] - Mg26s[E - 1]) * dt)

        # top box: as written, the reaction reads Catot one box deeper
        q_top = K_MgCa * (Catot_s[top + 1] / Catot[top + 1])
        nMg = {}
        nMgs = {}
        for nm, X, Xs, al in (('24', Mg24, Mg24s, 1.0), ('25', Mg25, Mg25s, a25b),
                              ('26', Mg26, Mg26s, a26b)):
            rx = (al * q_top * X[top] - Xs[top]) * dt * R[top]
            nMgs[nm + 't'] = Xs[top] + rx
            nMg[nm + 't'] = (dt * X[top] * (A_Mg[top] + B_Mg[top])
                             + dt * X[top + 1] * G_Mg[top] - Mn[top] * rx)
            # interior: M is read one box shallower than the box updated
            q = K_MgCa * (Catot_s[cur] / Catot[cur])
            rxi = (al * q * X[cur] - Xs[cur]) * dt * R[cur]
            nMgs[nm] = Xs[cur] + rxi
            nMg[nm] = (dt * (X[up] * A_Mg[cur] + X[cur] * B_Mg[cur] + X[dn] * G_Mg[cur])
                       - Mn[up] * rxi)

        # ---------------- strontium ---------------------------------------
        diff_b = 2 * g['D86'][E] * dt / dm1 ** 2
        nSr_E = [diff_b * (X[E - 1] - X[E]) + X[E] for X in (Sr86, Sr87, Sr88)]

        q_top = K_SrCa * (Catot_s[top + 1] / Catot[top + 1])
        nSr, nSrs = {}, {}
        for nm, X, Xs in (('86', Sr86, Sr86s), ('87', Sr87, Sr87s), ('88', Sr88, Sr88s)):
            rx = (q_top * X[top] - Xs[top]) * dt * R[top]
            nSrs[nm + 't'] = Xs[top] + rx
            nSr[nm + 't'] = (dt * X[top] * (A_Sr[top] + B_Sr[top])
                             + dt * X[top + 1] * G_Sr[top] - Mn[top] * rx)
            q = K_SrCa * (Catot_s[cur] / Catot[cur])
            rxi = (q * X[cur] - Xs[cur]) * dt * R[cur]
            nSrs[nm] = Xs[cur] + rxi
            nSr[nm] = (dt * (X[up] * A_Sr[cur] + X[cur] * B_Sr[cur] + X[dn] * G_Sr[cur])
                       - Mn[up] * rxi)

        # ---------------- calcium -----------------------------------------
        # Ca is not transferred by a distribution coefficient of its own: the
        # solid dissolves and reprecipitates, and its Ca is whatever is left
        # once Mg and Sr have taken their share.
        diff_b = 2 * g['D40'][E] * dt / dm1 ** 2
        den_E = 1 + K_MgCa_b * (Mgtot[E] / Catot[E]) + K_SrCa * (Srtot[E] / Catot[E])
        nCa_E = []
        for X, Xs in ((Ca40, Ca40s), (Ca42, Ca42s), (Ca44, Ca44s)):
            nCa_E.append(diff_b * (X[E - 1] - X[E]) + X[E]
                         + R[E] * dt * Mn[E - 1]
                         * (Xs[E] - (X[E] / Catot[E]) * TOT / den_E))

        den_t = 1 + K_MgCa * (Mgtot[top] / Catot[top]) + K_SrCa * (Srtot[top] / Catot[top])
        den_i = 1 + K_MgCa * (Mgtot[cur] / Catot[cur]) + K_SrCa * (Srtot[cur] / Catot[cur])
        nCa, nCas = {}, {}
        for nm, X, Xs in (('40', Ca40, Ca40s), ('42', Ca42, Ca42s), ('44', Ca44, Ca44s)):
            ex = Xs[top] - (X[top] / Catot[top]) * TOT / den_t
            nCas[nm + 't'] = Xs[top] - R[top] * dt * ex
            nCa[nm + 't'] = (dt * X[top] * (A_Ca[top] + B_Ca[top])
                             + dt * X[top + 1] * G_Ca[top] + R[top] * dt * Mn[top] * ex)
            exi = Xs[cur] - (X[cur] / Catot[cur]) * TOT / den_i
            nCas[nm] = Xs[cur] - R[cur] * dt * exi
            nCa[nm] = (dt * (X[up] * A_Ca[cur] + X[cur] * B_Ca[cur] + X[dn] * G_Ca[cur])
                       + R[cur] * dt * Mn[up] * exi)

        # ---------------- commit the new timestep --------------------------
        for X, Xs, nt, ns, nE, nmk in (
                (Mg24, Mg24s, nMg['24t'], nMgs['24t'], nMg24_E, '24'),
                (Mg25, Mg25s, nMg['25t'], nMgs['25t'], nMg25_E, '25'),
                (Mg26, Mg26s, nMg['26t'], nMgs['26t'], nMg26_E, '26')):
            X[top], Xs[top] = nt, ns
            X[cur], Xs[cur] = nMg[nmk], nMgs[nmk]
            X[E] = nE
        for i, nm in enumerate(('86', '87', '88')):
            X = (Sr86, Sr87, Sr88)[i]; Xs = (Sr86s, Sr87s, Sr88s)[i]
            X[top], Xs[top] = nSr[nm + 't'], nSrs[nm + 't']
            X[cur], Xs[cur] = nSr[nm], nSrs[nm]
            X[E] = nSr_E[i]
        for i, nm in enumerate(('40', '42', '44')):
            X = (Ca40, Ca42, Ca44)[i]; Xs = (Ca40s, Ca42s, Ca44s)[i]
            X[top], Xs[top] = nCa[nm + 't'], nCas[nm + 't']
            X[cur], Xs[cur] = nCa[nm], nCas[nm]
            X[E] = nCa_E[i]

        Mgtot[:] = Mg24 + Mg25 + Mg26;  Mgtot_s[:] = Mg24s + Mg25s + Mg26s
        Srtot[:] = Sr86 + Sr87 + Sr88;  Srtot_s[:] = Sr86s + Sr87s + Sr88s
        Catot[:] = Ca40 + Ca42 + Ca44;  Catot_s[:] = Ca40s + Ca42s + Ca44s

    d = lambda num, den, std: (num / den / std - 1) * 1000
    g = snaps[-1]
    # What the paper plots as sediment d26Mg is a two-component bulk: the
    # model's recrystallizing coccolith fraction mixed with foraminiferal
    # calcite of fixed Mg content and composition, which does not react.
    d26Mg_sed = d(Mg26s, Mg24s, Mg2624STD)
    Mg_bulk = (P['cocco_scale'] * Mgtot_s * P['f_cocco']
               + (1 - P['f_cocco']) * P['Mg_foram'])
    x = Mgtot_s / Mg_bulk
    d26Mg_bulk = d26Mg_sed * x + (1 - x) * P['d26Mg_foram']
    return dict(
        depth=g['depth'], psi=g['psi'], T=g['T'], R=g['R'], M=g['M'],
        Mg_pf=Mgtot, Ca_pf=Catot, Sr_pf=Srtot,
        Mg_sed=Mgtot_s, Ca_sed=Catot_s, Sr_sed=Srtot_s,
        MgCa_sed=1000 * Mgtot_s / Catot_s,
        SrCa_sed=1000 * Srtot_s / Catot_s,
        d26Mg_pf=d(Mg26, Mg24, Mg2624STD),
        d26Mg_sed=d26Mg_sed, d26Mg_bulk=d26Mg_bulk,
        d44Ca_pf=d(Ca44, Ca40, Ca4440STD),
        d44Ca_sed=d(Ca44s, Ca40s, Ca4440STD),
        MgSW=MgSW, CaSW=CaSW, scenario=scenario, params=P,
    )


if __name__ == '__main__':
    import sys
    out = run(sys.argv[1] if len(sys.argv) > 1 else 'preferred')
    print(f"{'depth':>9} {'Mg_pf mM':>9} {'Ca_pf mM':>9} {'Sr_pf mM':>9} "
          f"{'Mg/Ca':>8} {'Sr/Ca':>8} {'d26Mg_pf':>9}")
    for i in range(1, len(out['depth']), 10):
        print(f"{out['depth'][i]:9.1f} {1000*out['Mg_pf'][i]:9.2f} "
              f"{1000*out['Ca_pf'][i]:9.2f} {1000*out['Sr_pf'][i]:9.3f} "
              f"{out['MgCa_sed'][i]:8.3f} {out['SrCa_sed'][i]:8.3f} "
              f"{out['d26Mg_pf'][i]:9.3f}")
