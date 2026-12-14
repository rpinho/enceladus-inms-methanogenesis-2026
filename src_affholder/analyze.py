"""Samples, percentiles and likelihood reproduction for Affholder et al. 2021.

Run from the lane root:  .venv/bin/python src_affholder/analyze.py
Writes work/affholder_samples_<scenario>_<model>.npz, data/affholder_summary.csv,
data/affholder_likelihood_repro.csv
"""
import glob
import os
import sys
import time

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(__file__))
import affholder_like as al  # noqa: E402

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..'))
REPO = os.path.join(ROOT, 'data', 'raw', 'affholder_repo', 'data')
SCEN = {'std': 'hydrothermal_methane', 'hm': 'higher_methane'}
PRIOR = {'std': 'standard_thermocorr_taucorr2', 'hm': 'highermethane_thermocorr_taucorr2'}
PCTS = [1, 5, 16, 50, 84, 95, 99]


def load_rerun(prefix):
    fs = sorted(glob.glob(os.path.join(ROOT, 'work', 'affholder', prefix + '_0*.csv')))
    return pd.concat([pd.read_csv(f) for f in fs], ignore_index=True) if fs else None


def model_sets(raw):
    """Deterministic per-model sample sets (no random P(B|H) thinning; that only rescales)."""
    hab = al.habitable_mask(raw)
    totB = raw['totB'].values
    minb = np.sort(totB[totB > 0])[0]
    ab = al.observables(raw, np.zeros(len(raw), bool))
    bi = al.observables(raw, np.ones(len(raw), bool))
    sel = {'Hbar': (~hab, ab), 'Hab': (hab, ab), 'abiotic_all': (np.ones(len(raw), bool), ab),
           'B': (hab & (totB > minb), bi)}
    return {m: {k: v[mask] for k, v in o.items()} for m, (mask, o) in sel.items()}


def summarize(sets, scen, source, rows):
    lo_ratio = 1 / al.OBS_BOX['R1'][1]  # observed CH4/H2 lower edge = 1/14
    hi_ratio = 1 / al.OBS_BOX['R1'][0]
    for m, o in sets.items():
        ch4h2 = 1 / o['R1']
        for q, x in (('CH4/H2', ch4h2), ('PhiCH4_mol_per_yr', o['FCH4']), ('PhiH2_mol_per_yr', o['FH2'])):
            r = {'scenario': scen, 'source': source, 'model': m, 'quantity': q, 'n': len(x)}
            r.update({f'p{p}': float(v) for p, v in zip(PCTS, np.percentile(x, PCTS))})
            r['max'] = float(x.max())
            box = {'CH4/H2': (lo_ratio, hi_ratio), 'PhiCH4_mol_per_yr': al.OBS_BOX['FCH4'],
                   'PhiH2_mol_per_yr': al.OBS_BOX['FH2']}[q]
            r['frac_ge_obs_low'] = float(np.mean(x >= box[0]))
            r['frac_in_obs_box'] = float(np.mean((x >= box[0]) & (x <= box[1])))
            rows.append(r)
        # joint: all three observables inside the box simultaneously
        inall = ((o['R1'] >= al.OBS_BOX['R1'][0]) & (o['R1'] <= al.OBS_BOX['R1'][1]) &
                 (o['FH2'] >= al.OBS_BOX['FH2'][0]) & (o['FH2'] <= al.OBS_BOX['FH2'][1]) &
                 (o['FCH4'] >= al.OBS_BOX['FCH4'][0]) & (o['FCH4'] <= al.OBS_BOX['FCH4'][1]))
        rows.append({'scenario': scen, 'source': source, 'model': m, 'quantity': 'all3_in_box',
                     'n': len(inall), 'frac_in_obs_box': float(inall.mean()),
                     'frac_ge_obs_low': float(inall.sum())})


def main():
    t0 = time.time()
    rows, lrows = [], []
    os.makedirs(os.path.join(ROOT, 'work'), exist_ok=True)
    for scen, d in SCEN.items():
        raw = al.load_raw(os.path.join(REPO, d, '000', 'core_batch_000raw.csv'))
        prior = pd.read_csv(os.path.join(REPO, d, PRIOR[scen] + '.prior.csv'), sep=';', index_col=0)
        hab = al.habitable_mask(raw)
        sets = model_sets(raw)
        summarize(sets, scen, 'published_raw_50k', rows)
        # samples to disk, with the theta draws that produced them
        totB = raw['totB'].values
        masks = {'Hbar': ~hab, 'Hab': hab, 'abiotic_all': np.ones(len(raw), bool),
                 'B': hab & (totB > np.sort(totB[totB > 0])[0])}
        for m, o in sets.items():
            th = prior[masks[m]]
            np.savez_compressed(os.path.join(ROOT, 'work', f'affholder_samples_{scen}_{m}.npz'),
                                PhiH2=o['FH2'], PhiCH4=o['FCH4'], H2_CH4=o['R1'],
                                **{f'theta_{c}': th[c].values for c in th.columns})
        # rerun (bit-exact check) and fresh-seed samples
        rr = load_rerun(f'rerun_{scen}')
        if rr is not None:
            ref = raw.iloc[rr['row'].values]
            cols = ['H2_ab', 'H2', 'CO2_ab', 'CO2', 'CH4_ab', 'CH4', 'totF', 'totB']
            nexact = int(np.all(np.isclose(rr[cols].values, ref[cols].values, rtol=0, atol=0), axis=1).sum())
            lrows.append({'scenario': scen, 'check': 'rerun_rows_bit_exact', 'value': f'{nexact}/{len(rr)}'})
        fr = load_rerun(f'fresh_{scen}')
        if fr is not None:
            summarize(model_sets(fr), scen, f'fresh_seed_{len(fr)}', rows)

        # ---- likelihood reproduction
        # (a) their own published table (labels exactly as in their notebooks), P(B|H)=0.5
        tt = pd.read_csv(os.path.join(REPO, d, 'total_table.csv'), sep=';', index_col=0)
        L = al.published_style_likelihoods(tt[list(al.VARS)].values, tt['model'].values)
        for m, dv in L.items():
            for v, x in dv.items():
                lrows.append({'scenario': scen, 'check': f'total_table_PBH0.5_{m}_{v}', 'value': x})
        # (b) their P(B|H)=0.05 reference table (object .npy loaded with numpy-only unpickler)
        rd = al.safe_load_npy(os.path.join(REPO, d, 'reftable_data_005.npy'))
        rf = al.safe_load_npy(os.path.join(REPO, d, 'reftable_ref_005.npy'))
        tr = {'uninhabitable': 0, 'habitable': 1, 'inhabited': 2}
        lab = np.array([tr[s] for s in rf])
        logobs = np.column_stack([np.log10(np.asarray(rd[v], float)) for v in al.VARS])
        L = al.published_style_likelihoods(logobs, lab)
        for m, dv in L.items():
            for v, x in dv.items():
                lrows.append({'scenario': scen, 'check': f'reftable_005_PBH0.05_{m}_{v}', 'value': x})
        # (c) our relabelling of their raw sims with new seeds (robustness of the random labelling)
        for pih in (0.5, 0.05):
            lab = al.tablegen_labels(raw, pih, seed=12345, n=40000)
            L = al.published_style_likelihoods(al.log_observables(raw.iloc[:40000], lab), lab)
            for m, dv in L.items():
                for v, x in dv.items():
                    lrows.append({'scenario': scen, 'check': f'relabel_seed12345_PBH{pih}_{m}_{v}', 'value': x})
            # joint 3-D version via the posterior swap-in with uniform box draws (not in the paper)
            lo = al.log_observables(raw.iloc[:40000], lab)
            post = al.uniform_box_draws(20000, seed=1)
            for m in (0, 1, 2):
                sel = lab == m
                kde = al.ModelKDE(lo[sel], weight=sel.mean(), max_n=10000)
                j = al.posterior_likelihood(post, kde) * al.box_volume(('FH2', 'FCH4'))
                marg = al.posterior_likelihood(post, kde, variables=al.VARS, joint=False)
                lrows.append({'scenario': scen, 'check': f'joint2D_FH2xFCH4_box_PBH{pih}_{al.MODEL_NAMES[m]}', 'value': j})
                for v in al.VARS:
                    w = al.LOG_OBS_BOX[v][1] - al.LOG_OBS_BOX[v][0]
                    lrows.append({'scenario': scen, 'check': f'swapin_uniform_marg_PBH{pih}_{al.MODEL_NAMES[m]}_{v}',
                                  'value': marg[v] * w})
        print(scen, 'done', f'{time.time()-t0:.0f}s', flush=True)
    pd.DataFrame(rows).to_csv(os.path.join(ROOT, 'data', 'affholder_summary.csv'), index=False, float_format='%.6g')
    pd.DataFrame(lrows).to_csv(os.path.join(ROOT, 'data', 'affholder_likelihood_repro.csv'), index=False)
    print('total', f'{time.time()-t0:.0f}s')


if __name__ == '__main__':
    main()
