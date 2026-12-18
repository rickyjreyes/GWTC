#!/usr/bin/env python3
"""Metadata-only disposition of every GWTC-6.0 row and the locked event JSON.
Computes no residual, likelihood ratio, frequency or p-value."""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
V = Path(__file__).resolve().parents[1]
fut = pd.read_csv(V/'data/gwtc6_cumulative_clean.csv')
hist = pd.read_csv(V/'frozen_inputs/tables/gwtc_events_clean.csv')
man = json.loads((V/'results/future_manifest_GWTC-6.0.json').read_text())
old = set(hist.commonName.astype(str)); sel = set(man['selected_event_names'])
g6 = fut[fut.catalog_version == 'GWTC-6.0'].sort_values('commonName').copy()
prim = g6.is_primary_entry.astype(str).str.lower().isin(['true', '1', 'yes'])
mass = pd.to_numeric(g6.M_chirp, errors='coerce')
disp = []
for (_, r), p, mm in zip(g6.iterrows(), prim, mass):
    n = r.commonName
    if n in old: d = 'EXCLUDED_ALREADY_IN_HISTORICAL_TABLE'
    elif not p: d = 'EXCLUDED_NOT_CANONICAL_PRIMARY'
    elif not (pd.to_numeric(r.p_astro, errors='coerce') >= 0.5): d = 'EXCLUDED_P_ASTRO_BELOW_0p5'
    elif not (np.isfinite(mm) and mm > 0): d = 'ELIGIBLE_BUT_NO_SOURCE_FRAME_CHIRP_MASS_(NO_PE;_COUNTED_INVALID_MASS)'
    else: d = 'INCLUDED'
    assert (n in sel) == (d.startswith('INCLUDED') or d.startswith('ELIGIBLE')), n
    disp.append(d)
g6['disposition'] = disp
g6['vetoed_per_GWOSC_release_page'] = g6.commonName.eq('GW250210_123213')
cols = ['commonName', 'event_key', 'catalog_version', 'GPS', 'observing_run', 'p_astro', 'far',
        'M_chirp', 'M_chirp_lower', 'M_chirp_upper', 'source_class', 'is_primary_entry',
        'vetoed_per_GWOSC_release_page', 'disposition']
g6[cols].to_csv(V/'results/gwtc6_event_ledger.csv', index=False)
inc = g6[g6.disposition == 'INCLUDED']
json.dump(dict(names=inc.commonName.tolist(), M_chirp=inc.M_chirp.tolist(),
               M_chirp_lower=inc.M_chirp_lower.tolist(), M_chirp_upper=inc.M_chirp_upper.tolist(),
               source_class=inc.source_class.tolist()), open(V/'results/gwtc6_included_events.json', 'w'), indent=1)
print(g6.disposition.value_counts().to_string())
