"""Run Affholder et al. 2021's own simulator (pyEnceladus.simulation_qstar.sim_meth_enc)
on rows of a prior table, exactly as their biosims.runOneBatch does, chunked to disk.

Only shims: numpy>=2 removed np.product -> alias to np.prod. No model code is changed.
Usage: run_sims.py PRIOR_CSV OUT_PREFIX START STOP [CHUNK]
       run_sims.py --fresh PRIOR_BOUNDS_CSV OUT_PREFIX N SEED [CHUNK]
"""
import sys, os, time
import numpy as np
import pandas as pd

np.product = np.prod  # numpy 2 shim (their code: universal_htv.ReactionQuotient / QstarToSol / RunBioHTV_Qstar)
REPO = os.path.join(os.path.dirname(__file__), '..', 'data', 'raw', 'affholder_repo')
sys.path.insert(0, os.path.abspath(REPO))
sys.dont_write_bytecode = True
import pyEnceladus.simulation_qstar as smqs  # noqa: E402
import pyEnceladus.data_htv as dhtv          # noqa: E402

COLS = ['H2_ab', 'H2', 'CO2_ab', 'CO2', 'CH4_ab', 'CH4', 'totF', 'totB']


def fresh_priors(bounds_csv, n, seed):
    """Same draws as biosims.makePriors (log-uniform concentrations, uniform Tf), new RandomState."""
    b = np.genfromtxt(bounds_csv, delimiter=';')
    rg = np.random.RandomState(seed)
    lu = lambda lo, hi: np.exp(rg.uniform(np.log(lo), np.log(hi), n))
    H2f, H2o, CO2f, CO2o, CH4f, CH4o = (lu(*b[k]) for k in range(6))
    Tf = rg.uniform(b[6][0], b[6][1], n)
    return pd.DataFrame({'H2o': H2o, 'H2f': H2f, 'CO2o': CO2o, 'CO2f': CO2f,
                         'CH4o': CH4o, 'CH4f': CH4f, 'Tf': Tf})


def run_rows(pri, out_prefix, start, stop, chunk=2000, dth=0.03, To=275):
    # dth=0.03: the value used for the published runs (README + hydrothermal_methane.log)
    tau = dhtv.BioRunMeth['tau']
    for c0 in range(start, stop, chunk):
        c1 = min(c0 + chunk, stop)
        fn = f'{out_prefix}_{c0:06d}_{c1:06d}.csv'
        if os.path.exists(fn):
            continue
        t0 = time.time()
        rows = []
        for i in range(c0, c1):
            r = pri.iloc[i]
            oconc = {'H2': r['H2o'], 'CO2': r['CO2o'], 'CH4': r['CH4o']}
            fconc = {'H2': r['H2f'], 'CO2': r['CO2f'], 'CH4': r['CH4f']}
            cplb, cplab, totF, Btot, s = smqs.sim_meth_enc(
                F=5e9, Tf=r['Tf'], To=To, oconc=oconc, fconc=fconc, dth=dth, tau=tau,
                **dhtv.methanogens, **smqs.defsimpar)
            rows.append([cplab['H2'], cplb['H2'], cplab['CO2'], cplb['CO2'],
                         cplab['CH4'], cplb['CH4'], totF, Btot, i, bool(s)])
        df = pd.DataFrame(rows, columns=COLS + ['row', 'success'])
        df[COLS] = df[COLS].astype(np.float32)  # runOneBatch stores float32
        df.to_csv(fn + '.tmp', index=False)
        os.replace(fn + '.tmp', fn)
        print(f'{fn} {c1-c0} sims {time.time()-t0:.1f}s', flush=True)


if __name__ == '__main__':
    a = sys.argv[1:]
    chunk = 2000
    if a[0] == '--fresh':
        bounds, prefix, n, seed = a[1], a[2], int(a[3]), int(a[4])
        if len(a) > 5: chunk = int(a[5])
        pri = fresh_priors(bounds, n, seed)
        pri.to_csv(prefix + '_prior.csv', index=False)
        run_rows(pri, prefix, 0, n, chunk)
    else:
        prior_csv, prefix, start, stop = a[0], a[1], int(a[2]), int(a[3])
        if len(a) > 4: chunk = int(a[4])
        pri = pd.read_csv(prior_csv, sep=';', index_col=0)
        run_rows(pri, prefix, start, stop, chunk)
