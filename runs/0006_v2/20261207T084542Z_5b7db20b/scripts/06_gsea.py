#!/usr/bin/env python3
"""06 - GSEA per subtype (paper: Broad GSEA v4.0.3 desktop, 'additional defined gene sets from the Broad Institute';
FDR < 0.25).  APPROXIMATION: gseapy (Python re-implementation of GSEA, phenotype permutation, signal2noise,
1000 permutations, set size 15-500, collapse to gene = max_probe) because the Broad GSEA application and
MSigDB (Hallmark / KEGG) were not reachable from this environment.  Gene sets: Reactome (via UniProt) and GO BP.
Usage: 06_gsea.py <published|reproduced>"""
import os, sys, json, gzip
import numpy as np, pandas as pd, gseapy as gp

RUN = os.path.abspath(os.path.join(os.path.dirname(__file__), '..'))
TAB = f'{RUN}/results/tables'
lab = sys.argv[1] if len(sys.argv) > 1 else 'published'
O = f'{TAB}/functional_{lab}'; os.makedirs(O, exist_ok=True)
L = json.load(open(f'{TAB}/{"published" if lab == "published" else "reproduced"}_assignments.json'))
line = lambda s: s.rsplit('_r', 1)[0]

def gmt(f):
    d = {}
    for l in gzip.open(f, 'rt'):
        p = l.rstrip('\n').split('\t'); d[p[0]] = [g for g in p[2:] if g]
    return d
SETS = {'Reactome': gmt(f'{TAB}/geneset_Reactome_UniProt.gmt.gz')}  # GO BP omitted from GSEA for runtime; GO BP covered by ORA (script 05)

up = pd.read_csv(f'{RUN}/data_cache/resources/uniprot_human.tsv.gz', sep='\t', quoting=3, usecols=[0, 1])
acc2gene = dict(zip(up.iloc[:, 0], up.iloc[:, 1]))

def load(name):
    if name == 'WP_published':
        d = pd.read_csv(f'{TAB}/wp_published_log2.tsv.gz', sep='\t', index_col=0); g = d.gene.astype(str).str.split(';').str[0]; X = d.iloc[:, 1:]
    elif name == 'WP_quantms':
        d = pd.read_csv(f'{TAB}/wp_quantms_log2_imputed_qnorm.tsv.gz', sep='\t', index_col=0); g = d.gene.astype(str).str.split(';').str[0]; X = d.iloc[:, 1:]
    elif name == 'PP_published':
        d = pd.read_csv(f'{TAB}/pp_published_log2.tsv.gz', sep='\t', index_col=0); g = d.gene.astype(str); X = d.iloc[:, 4:]
    else:
        d = pd.read_csv(f'{TAB}/yp_published_log2.tsv.gz', sep='\t', index_col=0)
        g = d.uniprot.str.split('-').str[0].map(acc2gene).astype(str); X = d.iloc[:, 4:]
    X = X.copy(); X['gene'] = g.values
    X = X[(X.gene != 'nan') & (X.gene != '')]
    # collapse: Max_probe analogue -> keep the feature with the highest mean per gene
    X['m'] = X.drop(columns='gene').mean(axis=1)
    X = X.sort_values('m', ascending=False).drop_duplicates('gene').set_index('gene').drop(columns='m')
    X = X[X.index.notna()]; X.index = X.index.astype(str)
    return X

def labels(name, cols):
    if name.startswith('YP'): return [str(L['YP'][c]) for c in cols]
    ref = L['PP'] if name.startswith('PP') else L['WP']
    return [str(ref[line(c)]) for c in cols]

res = []
for name in ['WP_published', 'WP_quantms', 'PP_published', 'YP_published']:
    X = load(name); cl = labels(name, X.columns)
    for c in sorted(set(cl)):
        cls = ['A' if x == c else 'B' for x in cl]
        for sname, gs in SETS.items():
            r = gp.gsea(data=X, gene_sets=gs, cls=cls, permutation_type='phenotype', permutation_num=1000,
                        method='signal_to_noise', min_size=15, max_size=500, outdir=None, seed=7, threads=4, verbose=False)
            t = r.res2d.copy(); t['dataset'] = name; t['cluster'] = c; t['collection'] = sname
            res.append(t)
            print(name, c, sname, 'FDR<0.25 & NES>0:', int(((t['FDR q-val'].astype(float) < 0.25) & (t.NES.astype(float) > 0)).sum()), flush=True)
R = pd.concat(res)
R.to_csv(f'{O}/06_gsea_all.tsv.gz', sep='\t', index=False)
