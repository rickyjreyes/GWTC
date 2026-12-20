"""Run from repo root. No target enters the spectral controls."""
import numpy as np
from scipy.linalg import eigvalsh_tridiagonal

for L in (1, 2):
    for N in (32, 64, 128):
        q = eigvalsh_tridiagonal(np.full(N-1, 2.), -np.ones(N-2))[0]*(N/L)**2
        exact = (np.pi/L)**2
        assert abs(q/exact-1) < 1/N**2
        for A in (.5, 1., 2.):
            print('Navier L,N,A,frequency,gap', L,N,A,np.sqrt(q),A*q*q+q)
            assert A*q*q+q > 0
# Independent prediction set is empty. Historical diagnostics only below.
import pandas as pd
import json
from pathlib import Path
from scipy.stats import spearmanr
from scipy.special import logsumexp
V = Path('validation/GWTC6_20261217')
d = pd.read_csv(V/'data/gwtc6_cumulative_clean.csv')
d = d[d.is_primary_entry].set_index('commonName')
pe = np.load(V/'results/gwtc6_pe_chirp_mass_source.npz')
f = json.loads((V/'frozen_inputs/tables/gwtc_v4_frozen_structured_null.json').read_text())['fixed_mode']
k = f['k']
def score(m):
    t = k*np.log(m)
    return 2*(f['a_cos']*np.cos(t)+f['b_sin']*np.sin(t)-np.log(f['normalizer_Z']))
for file in ['positive_control/gwtc5_holdout_events.json','results/gwtc6_included_events.json']:
    x = d.loc[json.loads((V/file).read_text())['names']]
    x = x[np.isfinite(x.M_chirp)&(x.M_chirp>0)]
    s = score(x.M_chirp)
    q = x.mass_2_source/x.mass_1_source
    eta = q/(1+q)**2
    print(len(s),s.sum(), 'LOO', s.sum()-s.max(),s.sum()-s.min(),
          'rho q,z',*[spearmanr(s,v,nan_policy='omit')[0] for v in (q,x.redshift)],
          'eta phasor',np.exp(-.6j*k*np.log(eta)).mean())
    if len(x)==67:
        print('PE expected T',sum(score(pe[n]).mean() for n in x.index))
        v = json.loads((V/'frozen_inputs/tables/gwtc_v3_frozen_unbinned_kde_mode.json').read_text())
        def mixture(c,h):
            u=(np.log(x.M_chirp.to_numpy())[:,None]-c)/h
            return (logsumexp(-u*u/2,axis=1)-np.log(len(c)*h)).sum()
        print('detected log-density proxy 2logLR vs peaks',
              s.sum()+2*(mixture(v['train_ell'],v['selected_bandwidth'])-
                         mixture(np.log([8,14,26,45]),.09)))
assert abs(s.sum()-5.501922928433937)<1e-9
for v in (k,31.3265306122449/np.pi,31.3265306122449,7.02583,15.22108):
    print(v,np.exp(2*np.pi/v))

# Exploratory broad-background stress test on the last (GWTC-6) sample.
def log_density(c, h):
    u = (np.log(x.M_chirp.to_numpy())[:, None]-c)/h
    return logsumexp(-u*u/2, axis=1)-np.log(len(c)*h)

model = json.loads((V/'frozen_inputs/tables/gwtc_v3_frozen_unbinned_kde_mode.json').read_text())
baseline = log_density(model['train_ell'], model['selected_bandwidth'])
peaks = log_density(np.log([8,14,26,45]), .09)
for w in (.1, .25, .5):
    print('peak fraction, tilted minus mixture 2logLR', w,
          s.sum()-2*np.log1p(w*np.expm1(peaks-baseline)).sum())
