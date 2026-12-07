#!/usr/bin/env python3
"""06b - Sensitivity analysis: pre-ranked GSEA (gene-set permutation, 1000 perms) on Welch t statistics of
cell-line means (cluster vs rest; n = 14 cell lines, avoiding replicate pseudo-replication).
NOT the paper's method (paper: GSEA desktop, phenotype permutation presumably); reported as independent sensitivity analysis."""
import os, sys, json
import numpy as np, pandas as pd, gseapy as gp
from scipy import stats
sys.path.insert(0, os.path.dirname(__file__))
RUN = os.path.abspath(os.path.join(os.path.dirname(__file__), '..'))
TAB = f'{RUN}/results/tables'
lab = sys.argv[1] if len(sys.argv) > 1 else 'published'
O = f'{TAB}/functional_{lab}'
src = open(os.path.join(os.path.dirname(__file__), '06_gsea.py')).read().split('res = []')[0]
src = src.replace("os.path.dirname(__file__)", repr(os.path.dirname(os.path.abspath(__file__))))
g = {'__file__': os.path.abspath(__file__)}; sys.argv = [sys.argv[0], lab]; exec(src, g)
load, L, line, SETS = g['load'], g['L'], g['line'], g['SETS']
res = []
for name in ['WP_published', 'WP_quantms', 'PP_published', 'YP_published']:
    X = load(name)
    if name.startswith('YP'):
        # YP subtypes are replicate-level: use replicate columns directly
        cl = pd.Series({c: str(L['YP'][c]) for c in X.columns}); M = X
    else:
        ref = L['PP'] if name.startswith('PP') else L['WP']
        M = X.T.groupby(lambda c: line(c)).mean().T; cl = pd.Series({l: str(ref[l]) for l in M.columns})
    for c in sorted(cl.unique()):
        a, b = M.loc[:, cl[M.columns].values == c], M.loc[:, cl[M.columns].values != c]
        t = stats.ttest_ind(a, b, axis=1, equal_var=False).statistic
        rnk = pd.Series(t, index=M.index).dropna().sort_values(ascending=False)
        r = gp.prerank(rnk=rnk, gene_sets=SETS['Reactome'], permutation_num=1000, min_size=15, max_size=500, seed=7, threads=4, outdir=None, verbose=False)
        d = r.res2d.copy(); d['dataset'] = name; d['cluster'] = c; d['collection'] = 'Reactome_prerank'; res.append(d)
        print(name, c, 'FDR<0.25 & NES>0:', int(((d['FDR q-val'].astype(float) < 0.25) & (d.NES.astype(float) > 0)).sum()), flush=True)
pd.concat(res).to_csv(f'{O}/06b_gsea_prerank_all.tsv.gz', sep='\t', index=False)
