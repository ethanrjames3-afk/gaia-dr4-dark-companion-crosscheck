"""Lead, POST HOC (outside rv_test_frozen.md): free-amplitude fit of the Gaia DR4 epoch RVs for the stars with valid,
orbit-independent epochs, to compare with oddball-worlds' reported A/K_pred (0.97 +- 0.07 for 6687541573416724608).
Model v = gamma + A * shape(t), shape from the DR4 orbit; A and gamma free (linear); errors = RVS error (+1 km/s
in quadrature, as in the frozen test); A's error rescaled by sqrt(chi2/dof) when chi2/dof > 1.
Usage: python -X utf8 -E -P scripts/dr4/lead_val_rv_posthoc.py ROOT"""
import sys, os, runpy, io, contextlib
import numpy as np
root = os.path.abspath(sys.argv[1])
with contextlib.redirect_stdout(io.StringIO()):
    g = runpy.run_path(os.path.join(root, 'scripts', 'dr4', 'lead_val_rvtest.py'), run_name='lead_val_rvtest')
E, pred, rv_shape = g['E'], g['pred'], g['rv_shape']
for s, lab in [('6687541573416724608', 'oddball tier A'), ('4373465352415301632', 'Gaia BH1'), ('5870569352746779008', 'Gaia BH2')]:
    e = E[(E.source_id == s) & (E.survey == 'GaiaRVS')]; p = pred[s]
    x = rv_shape(e.t_rel.values, p['P'], p['e'], p['tp'], p['om']); y = e.rv.values; sig = np.sqrt(e.err.values ** 2 + 1)
    X = np.vstack([np.ones_like(x), x]).T / sig[:, None]; b = y / sig
    cov = np.linalg.inv(X.T @ X); beta = cov @ X.T @ b; chi = np.sum((b - X @ beta) ** 2); dof = len(y) - 2
    sA = np.sqrt(cov[1, 1]) * max(1, np.sqrt(chi / dof))
    print('%s %-15s n=%d  A=%+.2f +- %.2f km/s  K_pred=%.2f  |A|/K_pred=%.3f +- %.3f  chi2/dof=%.2f' % (
        s, lab, len(y), beta[1], sA, p['K'], abs(beta[1]) / p['K'], sA / p['K'], chi / dof))

# POST HOC 2: the single LAMOST epoch of 1850894135919411840 against its DR4 AstroSpectroSB1 solution, which fixes
# gamma (center_of_mass_velocity), K (semi_amplitude_primary) and the sign. Independent of the DR4 fit (LAMOST data).
import glob, pandas as pd, pyarrow.dataset as ds, pyarrow.compute as pc
s = '1850894135919411840'
of = sorted(glob.glob(os.path.join(root, 'data', 'dr4', 'bulk', 'NssTwoBodyOrbit', '*.parquet')))
o = ds.dataset(of, format='parquet').to_table(columns=['source_id', 'solution_type', 'period', 'eccentricity', 't_periastron',
    'arg_periastron', 'semi_amplitude_primary', 'semi_amplitude_primary_error', 'center_of_mass_velocity',
    'center_of_mass_velocity_error'], filter=pc.field('source_id') == int(s)).to_pandas()
o = o[o.solution_type == 'AstroSpectroSB1'].iloc[0]
a = pd.read_csv(os.path.join(root, 'results', 'dr4', 'validate', 'rv_epochs', 'rv_epochs.csv'), dtype={'source_id': str})
a = a[(a.source_id == s) & (a.survey == 'LAMOST')].iloc[0]
t_rel = a.mjd + 2400000.5 - g['T_REF_JD']
v_pred = o.center_of_mass_velocity + o.semi_amplitude_primary * rv_shape(np.array([t_rel]), o.period, o.eccentricity, o.t_periastron, o.arg_periastron)[0]
sig = np.sqrt(a.rv_err_kms ** 2 + o.center_of_mass_velocity_error ** 2 + 3.0 ** 2)
print('%s LAMOST MJD %.2f: observed %.2f +- %.2f km/s; DR4 SB1 predicts %.2f (gamma %.2f, K %.2f); diff %.2f = %.1f sigma (3 km/s survey offset allowance); full swing gamma +- K' % (
    s, a.mjd, a.rv_kms, a.rv_err_kms, v_pred, o.center_of_mass_velocity, o.semi_amplitude_primary, a.rv_kms - v_pred, (a.rv_kms - v_pred) / sig))

# Convention self-check for POST HOC 2: the same fixed model (DR4 gamma, K, + sign, DR4 omega/t_periastron) against the
# star's own valid Gaia RVS epochs, which DR4 used in this AstroSpectroSB1 fit. If the convention is right this fits well.
G = g['G']; e = G[(G.source_id == s) & G.valid]
tt = e.obs_time_rv.values + g['GAIA_T0'] - g['T_REF_JD']
for sign in (+1, -1):
    vp = o.center_of_mass_velocity + sign * o.semi_amplitude_primary * rv_shape(tt, o.period, o.eccentricity, o.t_periastron, o.arg_periastron)
    sg = np.sqrt(e.radial_velocity_error.values ** 2 + 1.0)
    chi = np.sum(((e.radial_velocity.values - vp) / sg) ** 2)
    print('self-check %s sign %+d: %d Gaia epochs, chi2 %.1f (chi2/n %.2f), mean residual %+.2f km/s' % (
        s, sign, len(e), chi, chi / len(e), np.mean(e.radial_velocity.values - vp)))
