"""Lead: catalogue-level cross-check of Antimatter543/oddball-worlds' DR4 dark-companion list (104 rows, pinned to commit
1c0a945) against our frozen DR4 pipeline. For each of their rows: the first step of OUR selection that drops it, our
masses (frozen Monte Carlo, uncorrected and with DR4 tentative_parallax_bias) next to theirs, and our main-sequence
offset next to theirs. Their file is read as data only; none of their code is run.
Usage: python -X utf8 -E -P scripts/dr4/lead_val_oddball.py ROOT"""
import sys, os
import numpy as np, pandas as pd
root = os.path.abspath(sys.argv[1]); R = os.path.join(root, 'results', 'dr4'); V = os.path.join(R, 'validate')
YR = 365.25
ms_m = np.array([0.10, 0.15, 0.20, 0.30, 0.40, 0.50, 0.60, 0.70, 0.80, 0.90, 1.00, 1.10, 1.20, 1.40, 1.60, 2.00, 2.50, 3.00, 4.00, 5.00])
ms_MG = np.array([15.0, 13.0, 12.0, 10.8, 10.0, 9.0, 8.0, 7.0, 6.0, 5.2, 4.6, 4.1, 3.6, 2.8, 2.2, 1.2, 0.4, -0.2, -1.0, -1.5])
MG_from_mass = lambda m: np.interp(np.asarray(m, float), ms_m, ms_MG)


def solve_m2(f, m1):  # copy of analyse.solve_m2 (as in lead_ns23_corrected.py)
    f = np.asarray(f, float); m1 = np.asarray(m1, float)
    f, m1 = np.broadcast_arrays(f, m1)
    ok = np.isfinite(f) & np.isfinite(m1) & (f > 0) & (m1 >= 0)
    ff = np.where(ok, f, 1.0); mm = np.where(ok, m1, 1.0)
    x = ff + mm + 3 * np.cbrt(ff) * (mm + 1) ** (2 / 3) + 1
    for _ in range(36):
        x = x - (x ** 3 - ff * (mm + x) ** 2) / (3 * x ** 2 - 2 * ff * (mm + x))
    return np.where(ok, x, np.nan)


def mc(o, plx, nmc, rng):  # same model as analyse.mc
    k = len(o)
    A = rng.normal(o.a0.values, np.nan_to_num(o.a0_err.values), (nmc, k))
    X = rng.normal(plx, np.nan_to_num(o.parallax_error.values), (nmc, k))
    Q = rng.normal(o.period.values, np.nan_to_num(o.period_error.values), (nmc, k))
    z = rng.normal(0, 1, (nmc, k)); m1 = o.m1_use.values
    sl = np.nan_to_num(m1 - o.m1_lo_use.values); sh = np.nan_to_num(o.m1_hi_use.values - m1)
    M1 = m1 + np.where(z < 0, z * sl, z * sh); M1 = np.where(M1 > 0, M1, np.nan)
    bad = (A <= 0) | (X <= 0) | (Q <= 0)
    f = np.where(bad, np.nan, (np.abs(A) / np.abs(X)) ** 3 / (np.abs(Q) / YR) ** 2)
    with np.errstate(all='ignore'):
        return np.nanpercentile(solve_m2(f, M1), [16, 50, 84], axis=0)


th = pd.read_csv(os.path.join(root, 'data', 'oddball', 'gaia_ns_candidates_1c0a945.csv'), dtype={'source_id': str})
assert len(th) == 104 and th.source_id.is_unique
o = pd.read_csv(os.path.join(V, 'their104_in_rows_all.csv'), dtype={'source_id': str}, low_memory=False)
o = o[o.source_id.isin(th.source_id)]
print('their rows: %d; found in our row table: %d (unique %d); solution rows per source max %d' % (
    len(th), o.source_id.nunique(), o.source_id.is_unique, o.groupby('source_id').size().max()))
b = pd.read_csv(os.path.join(root, 'data', 'dr4', 'val104', 'gaia_source_bias.csv'), dtype={'source_id': str}).set_index('source_id')
assert b.index.is_unique and set(th.source_id) <= set(b.index)
# check the archive values against the 28 fetched earlier from the bulk files
e = pd.read_csv(os.path.join(R, 'lead_ns28_parallax_check.csv'), dtype={'source_id': str}).set_index('source_id')
ov = e.index.intersection(b.index)
print('bias check vs earlier bulk fetch: %d overlap, max |diff| %.2e mas' % (
    len(ov), np.max(np.abs(e.loc[ov, 'tentative_parallax_bias'] - b.loc[ov, 'tentative_parallax_bias'])) if len(ov) else np.nan))
for c in ['cA_type', 'cA_plx', 'cA_S', 'cA_flags', 'cA_ecc', 'cA_giant_A1', 'cA_gof', 'ns_range', 'D2']:
    o[c] = o[c].astype(str).str.lower().eq('true')
steps = [('cA_type', 'solution type not Orbital/AstroSpectroSB1'), ('cA_plx', 'parallax/error < 10'), ('cA_S', 'significance < 10'),
         ('cA_flags', 'orbit flag bits 0-2'), ('cA_ecc', 'eccentricity error >= 0.1'), ('cA_giant_A1', 'giant without m1'),
         ('cA_gof', 'goodness of fit >= 4.01'), ('ns_range', 'mass not in 1.4-3 range (m2_16 <= 1.4 or m2_50 > 3)'),
         ('D2', 'darkness test: a pair of half-mass stars not excluded by light')]


def first_fail(r):
    for c, lab in steps:
        if not r[c]:
            return lab
    return 'passes all our cuts'


o['our_first_fail'] = o.apply(first_fail, axis=1)
# what happened to rows that passed all cuts: our three post-shortlist groups
n23 = set(pd.read_csv(os.path.join(R, 'ns_range_unflagged_23.csv'), dtype={'source_id': str}).source_id)
t23 = pd.read_csv(os.path.join(R, 'ns23_followup_table.csv'), dtype={'source_id': str}).set_index('source_id')
grp = e['vetting'].to_dict() if 'vetting' in e else {}
prim = e['primary'].to_dict() if 'primary' in e else {}


def fate(r):
    s = r.source_id
    if r.our_first_fail != 'passes all our cuts':
        return 'dropped: ' + r.our_first_fail
    if s in n23:
        return 'our 23; ' + ('kept after parallax correction (our 10)' if bool(t23.loc[s, 'ns_lower_bound_kept']) else
                            'dropped by parallax correction')
    if s in ('809741149368202752', '1854241667792418304'):
        return 'removed by us: already published (El-Badry 2026)'
    if prim.get(s, 'MS dwarf') != 'MS dwarf':
        return 'removed by us: primary not on main sequence (%s)' % prim.get(s)
    if grp.get(s) == 'flagged':
        return 'removed by us: flagged in vetting'
    return 'passed cuts, not in our 33 (top-N cap or other)'


o['our_fate'] = o.apply(fate, axis=1)
o['bias'] = o.source_id.map(b.tentative_parallax_bias); o['plx_corr'] = o.parallax - o.bias
q0 = mc(o, o.parallax.values, 40000, np.random.default_rng(1))
q1 = mc(o, o.plx_corr.values, 40000, np.random.default_rng(2))
o['m2_16_u'], o['m2_50_u'], o['m2_84_u'] = q0
o['m2_16_c'], o['m2_50_c'], o['m2_84_c'] = q1
o['MG_c'] = o.MG + 5 * np.log10(o.plx_corr / o.parallax)
o['D2_c'] = (MG_from_mass(o.m2_16_c / 2) - 2.5 * np.log10(2)) < o.MG_c
m = th.set_index('source_id').join(o.set_index('source_id')[[
    'solution_type', 'tier', 'our_first_fail', 'our_fate', 'm1_use', 'm2_16', 'm2_50', 'm2_16_u', 'm2_50_u', 'm2_84_u',
    'm2_16_c', 'm2_50_c', 'm2_84_c', 'D2', 'D2_c', 'MG', 'dMG_ms', 'giant', 'teff', 'bias', 'plx_corr', 'f_alias']],
    rsuffix='_ours', how='left').reset_index()
m.rename(columns={'tier': 'their_tier', 'tier_ours': 'our_tier'}, inplace=True)
print('rerun check: max |m2_16_u / frozen m2_16 - 1| = %.3f' % np.nanmax(np.abs(m.m2_16_u / m.m2_16 - 1)))
r_u = m.m2_cat_p50 / m.m2_50_u; r_c = m.m2_cat_p50 / m.m2_50_c
print('their m2_cat_p50 / ours: uncorrected median %.3f (16-84%% %.3f-%.3f); corrected median %.3f (%.3f-%.3f)' % (
    r_u.median(), r_u.quantile(.16), r_u.quantile(.84), r_c.median(), r_c.quantile(.16), r_c.quantile(.84)))
r_m1 = m.m1 / m.m1_use
print('their m1 / our m1: median %.3f, max |dev| %.3f' % (r_m1.median(), np.nanmax(np.abs(r_m1 - 1))))
pd.set_option('display.width', 250); pd.set_option('display.max_colwidth', 80)
print('\n== where their 104 drop out of our selection ==')
print(m.our_fate.value_counts().to_string())
print('\n== their tier x our fate ==')
print(pd.crosstab(m.our_fate, m.their_tier).to_string())
cols = ['source_id', 'their_tier', 'our_fate', 'G', 'bp_rp0', 'dG_ms', 'dMG_ms', 'm1', 'm2_cat_p16', 'm2_cat_p50', 'm2_16_u', 'm2_50_u',
        'm2_16_c', 'm2_50_c', 'D2', 'D2_c', 'reason']
print('\n== their tiers A-C ==')
print(m[m.their_tier.isin(['A', 'B', 'C'])][cols].round(3).to_string(index=False))
print('\n== our 23 in their list ==')
print(m[m.source_id.isin(n23)][cols].round(3).to_string(index=False))
m.to_csv(os.path.join(V, 'oddball104_crosscheck.csv'), index=False)
print('\nsaved', os.path.join(V, 'oddball104_crosscheck.csv'))
