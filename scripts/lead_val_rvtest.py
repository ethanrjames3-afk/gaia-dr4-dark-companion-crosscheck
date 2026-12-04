"""Lead: the frozen archival-RV test (results/dr4/validate/rv_test_frozen.md, sha256 fec3baf9...) on the 16 validation
targets and the two controls. Inputs: DR4 orbits (local bulk NssTwoBodyOrbit), DR4 bias/positions (targets18_source.csv),
Gaia DR4 RVS epoch RVs (valid epochs only; independent only for solution type Orbital), and the worker's archival epochs
(results/dr4/validate/rv_epochs/rv_epochs.csv, flag_ok rows only) if present.
Usage: python -X utf8 -E -P scripts/dr4/lead_val_rvtest.py ROOT"""
import sys, os, glob, json
import numpy as np, pandas as pd, pyarrow.dataset as ds, pyarrow.compute as pc
from scipy.stats import chi2 as CHI2
root = os.path.abspath(sys.argv[1]); V = os.path.join(root, 'results', 'dr4', 'validate')
T_REF_JD = 2457936.875          # J2017.5 (TCB): DR4 t_periastron origin (as in corroborate.py)
GAIA_T0 = 2455197.5             # obs_time_rv origin (BJD TCB)
TARGETS = ['6687541573416724608', '3723361785181985280', '5256040690352632064', '1826472402163269120', '5805568321200905728',
           '4483329000943305344', '1339962382546739072', '1850894135919411840', '1319279645410447744', '2820326936759269760',
           '5486406346493956096', '5400670862165771008', '398878015123536000', '1976285499975087744', '1162338825994552960',
           '4274206214370247936']
CONTROLS = {'4373465352415301632': 'Gaia BH1', '5870569352746779008': 'Gaia BH2'}
ALL = TARGETS + list(CONTROLS)
src = pd.read_csv(os.path.join(root, 'data', 'dr4', 'val104', 'targets18_source.csv'), dtype={'source_id': str}).set_index('source_id')
assert set(ALL) <= set(src.index)

# DR4 orbits
of = sorted(glob.glob(os.path.join(root, 'data', 'dr4', 'bulk', 'NssTwoBodyOrbit', '*.parquet')))
cols = ['source_id', 'solution_type', 'period', 'eccentricity', 't_periastron', 'arg_periastron', 'inclination', 'a_thiele_innes',
        'b_thiele_innes', 'f_thiele_innes', 'g_thiele_innes', 'semi_major_axis', 'semi_amplitude_primary', 'significance']
orb = ds.dataset(of, format='parquet').to_table(columns=cols, filter=pc.field('source_id').isin([int(s) for s in ALL])).to_pandas()
orb['source_id'] = orb.source_id.astype(str)
keep_types = ['Orbital', 'AstroSpectroSB1', 'OrbitalTargetedSearchValidated', 'OrbitalTargetedSearch']
orb = orb[orb.solution_type.isin(keep_types)].drop_duplicates('source_id')
print('orbits found: %d of %d' % (len(orb), len(ALL)), sorted(set(ALL) - set(orb.source_id)))
orb = orb.set_index('source_id')


def a0_from_ti(A, B, F, G):  # photocentre semi-major axis from Thiele-Innes (Binnendijk)
    u = (A * A + B * B + F * F + G * G) / 2.0; v = A * G - B * F
    return np.sqrt(u + np.sqrt((u + v) * (u - v)))


def ecc_anom(M, e):
    E = M + e * np.sin(M)
    for _ in range(60):
        E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    return E


def rv_shape(t_rel, P, e, tp, om_deg):  # cos(nu+omega) + e cos(omega)
    M = 2 * np.pi * (t_rel - tp) / P
    E = ecc_anom(np.mod(M, 2 * np.pi), e)
    nu = 2 * np.arctan2(np.sqrt(1 + e) * np.sin(E / 2), np.sqrt(1 - e) * np.cos(E / 2))
    w = np.radians(om_deg)
    return np.cos(nu + w) + e * np.cos(w)


pred = {}
for s in ALL:
    if s not in orb.index:
        continue
    o = orb.loc[s]; plx_c = src.loc[s, 'parallax'] - src.loc[s, 'tentative_parallax_bias']
    a0 = float(o.semi_major_axis) if pd.notna(o.semi_major_axis) else a0_from_ti(o.a_thiele_innes, o.b_thiele_innes, o.f_thiele_innes, o.g_thiele_innes)
    e = 0.0 if pd.isna(o.eccentricity) else float(o.eccentricity)
    K = 29.7847 * (a0 / plx_c) * np.sin(np.radians(o.inclination)) / ((o.period / 365.25) * np.sqrt(1 - e * e))
    pred[s] = dict(P=float(o.period), e=e, tp=float(o.t_periastron), om=float(o.arg_periastron), K=float(K),
                   inc=float(o.inclination), a0=float(a0), type=o.solution_type, K_sb1=o.semi_amplitude_primary)

# epochs
ep = []
g = pd.read_parquet(os.path.join(root, 'data', 'dr4', 'a6', 'rveps_val16', 'rveps_val16.parquet'))
gc_files = sorted(glob.glob(os.path.join(root, 'data', 'dr4', 'a6', 'rveps', '*.parquet')))
gc = ds.dataset(gc_files, format='parquet').to_table(filter=pc.field('source_id').isin([int(s) for s in CONTROLS])).to_pandas()
G = pd.concat([g, gc[g.columns.intersection(gc.columns)]], ignore_index=True); G['source_id'] = G.source_id.astype(str)
G['valid'] = G.rv_validity_flag.astype(str).str.lower().isin(['true', '1', 'valid'])
print('Gaia epoch rows by star (all / valid):')
print(G.groupby('source_id').valid.agg(['size', 'sum']).rename(columns={'size': 'all', 'sum': 'valid'}).to_string())
for r in G[G.valid].itertuples():
    ep.append(dict(source_id=r.source_id, survey='GaiaRVS', t_rel=r.obs_time_rv + GAIA_T0 - T_REF_JD, rv=r.radial_velocity,
                   err=r.radial_velocity_error))
arch_p = os.path.join(V, 'rv_epochs', 'rv_epochs.csv')
if os.path.exists(arch_p):
    a = pd.read_csv(arch_p, dtype={'source_id': str})
    a = a[a.flag_ok.astype(str).str.lower().eq('true') & a.rv_kms.notna() & a.rv_err_kms.notna() & a.mjd.notna()]
    for r in a.itertuples():
        ep.append(dict(source_id=r.source_id, survey=r.survey, t_rel=r.mjd + 2400000.5 - T_REF_JD, rv=r.rv_kms, err=r.rv_err_kms))
    print('archival epochs used (flag_ok):', len(a))
else:
    print('archival epochs: file not present yet')
E = pd.DataFrame(ep)


def fit(t, y, sig, surv, model):  # model: array of predicted RV (without gamma); gamma per survey, analytic
    r = y - model; chi = 0.0; ng = 0
    for sv in np.unique(surv):
        m = surv == sv; w = 1 / sig[m] ** 2; gmm = np.sum(w * r[m]) / np.sum(w); chi += np.sum(((r[m] - gmm) / sig[m]) ** 2); ng += 1
    return chi, ng


def test(s, e, p, use_gaia):
    e = e if use_gaia else e[e.survey != 'GaiaRVS']
    if len(e) < 2:
        return dict(outcome='no test (<2 epochs)', n=len(e))
    multi = e.survey.nunique() > 1
    sig = np.sqrt(e.err.values ** 2 + (3.0 if multi else 1.0) ** 2)
    sh = rv_shape(e.t_rel.values, p['P'], p['e'], p['tp'], p['om']); surv = e.survey.values
    chi_p, ng = fit(e.t_rel.values, e.rv.values, sig, surv, +p['K'] * sh)
    chi_m, _ = fit(e.t_rel.values, e.rv.values, sig, surv, -p['K'] * sh)
    chi_0, _ = fit(e.t_rel.values, e.rv.values, sig, surv, 0 * sh)
    dof = len(e) - ng; span = p['K'] * (sh.max() - sh.min()); med = np.median(sig)
    out = dict(n=len(e), surveys='+'.join(sorted(e.survey.unique())), dof=dof, K_pred=p['K'], pred_span=span, med_sigma=med,
               chi2_plus=chi_p, chi2_minus=chi_m, chi2_const=chi_0)
    if dof < 1 or span <= 3 * med:
        out['outcome'] = 'uninformative'; return out
    lim = CHI2.ppf(0.99, dof); best = min(chi_p, chi_m)
    out['chi2_99'] = lim
    out['outcome'] = ('consistent' if (best <= lim and chi_0 - best >= 9) else 'inconsistent' if best > lim else 'inconclusive')
    return out


rows = []
for s in ALL:
    if s not in pred:
        rows.append(dict(source_id=s, outcome='no DR4 orbit row found')); continue
    p = pred[s]; e = E[E.source_id == s] if len(E) else pd.DataFrame(columns=['survey'])
    indep_gaia = p['type'] == 'Orbital'
    r = dict(source_id=s, label=CONTROLS.get(s, ''), sol_type=p['type'], P=p['P'], e=p['e'], K_pred=p['K'],
             gaia_used=indep_gaia or s in CONTROLS)
    r.update(test(s, e, p, use_gaia=(indep_gaia or s in CONTROLS)))
    rows.append(r)
res = pd.DataFrame(rows)
pd.set_option('display.width', 250)
print(res.round(2).to_string(index=False))

# null: other targets' predicted curves applied to each informative target's epochs
inf = [r['source_id'] for r in rows if r.get('outcome') in ('consistent', 'inconsistent', 'inconclusive') and r['source_id'] in TARGETS]
nn = nc = 0
for s in inf:
    p0 = pred[s]; e = E[E.source_id == s]
    if p0['type'] != 'Orbital':
        e = e[e.survey != 'GaiaRVS']
    for s2 in TARGETS:
        if s2 == s or s2 not in pred:
            continue
        o = test(s, e, pred[s2], use_gaia=True); nn += 1; nc += o.get('outcome') == 'consistent'
print('null: wrong-curve trials %d, "consistent" %d' % (nn, nc))
res.to_csv(os.path.join(V, 'rv_test_results.csv'), index=False)
json.dump(dict(null_trials=nn, null_consistent=nc, informative=inf), open(os.path.join(V, 'rv_test_null.json'), 'w'), indent=1)
print('saved', os.path.join(V, 'rv_test_results.csv'))
