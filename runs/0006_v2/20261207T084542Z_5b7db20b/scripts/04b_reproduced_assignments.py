#!/usr/bin/env python3
"""04b - Build reproduced_assignments.json from the NMF runs at the paper's settings.
WP source is selectable (default: WP_quantms = re-quantified data, the dataset named in the prompt);
PP and YP come from the published Table S3 matrices (no quantms reanalysis exists for PP/YP).
Cluster numbers are matched to the published numbering by maximum overlap (Hungarian algorithm), so that
"1/2/3" have the same meaning as in the paper.  Cell-line label = majority over replicates.
If the integrative result of 08 (reproduced) exists, it is added (S1->EMT, S2->Metabolism by overlap).
Usage: 04b_reproduced_assignments.py [WP_dataset] [output_name]"""
import os, sys, json
import numpy as np, pandas as pd
from scipy.optimize import linear_sum_assignment
RUN = os.path.abspath(os.path.join(os.path.dirname(__file__), '..'))
TAB = f'{RUN}/results/tables'; NMF = f'{TAB}/nmf'
wp_ds = sys.argv[1] if len(sys.argv) > 1 else 'WP_quantms'
name = sys.argv[2] if len(sys.argv) > 2 else 'reproduced'   # output: <name>_assignments.json
P = json.load(open(f'{TAB}/published_assignments.json'))
line = lambda s: s.rsplit('_r', 1)[0]

def match(rep, pub):
    """rep, pub: dict sample->label; returns mapping rep_label->pub_label"""
    s = [k for k in rep if k in pub]
    r = sorted(set(rep[k] for k in s)); p = sorted(set(pub[k] for k in s))
    C = np.array([[sum(rep[k] == a and pub[k] == b for k in s) for b in p] for a in r])
    ri, ci = linear_sum_assignment(-C)
    m = {r[i]: p[j] for i, j in zip(ri, ci)}
    for a in r:
        if a not in m: m[a] = f'new{a}'
    return m

out = {'source': {'WP': f'{wp_ds} top10% MAD k=3', 'PP': 'PP_published top20% MAD k=2', 'YP': 'YP_published all sites k=3'}}
for key, ds, tag in [('WP', wp_ds, 'mad010_k3'), ('PP', 'PP_published', 'mad020_k2'), ('YP', 'YP_published', 'mad100_k3')]:
    a = pd.read_csv(f'{NMF}/{ds}/assign_{tag}.tsv', sep='\t').set_index('sample').cl_consensus.to_dict()
    if key == 'YP':
        m = match(a, P['YP']); out['YP'] = {s: m[v] for s, v in a.items()}
    else:
        pub_s = {s: P[key][line(s)] for s in a}
        m = match(a, pub_s)
        lab = pd.Series({s: m[v] for s, v in a.items()})
        out[key] = lab.groupby(lambda s: line(s)).agg(lambda x: x.value_counts().index[0]).to_dict()
        out[f'{key}_replicate_level'] = lab.to_dict()
f = f'{TAB}/integrative_{name}/integrative_assignments.tsv'
if os.path.exists(f):
    I = pd.read_csv(f, sep='\t').set_index('sample')
    pub = {s: P['integrative'][line(s)] for s in I.index}
    m = match(I.k2.to_dict(), pub)
    lab = I.k2.map(m)
    out['integrative'] = lab.groupby(lambda s: line(s)).agg(lambda x: x.value_counts().index[0]).to_dict()
else:
    out['integrative'] = P['integrative']  # placeholder until 08 (reproduced) has run
    out['integrative_note'] = 'placeholder = published; rerun after 08_integrative.R reproduced'
json.dump(out, open(f'{TAB}/{name}_assignments.json', 'w'), indent=1)
for k in ['WP', 'PP', 'integrative']:
    diff = {l: (out[k][l], P[k][l]) for l in out[k] if out[k][l] != P[k][l]}
    print(k, 'cell lines differing from published:', diff)
print('YP replicate samples differing:', {s: (out['YP'][s], P['YP'][s]) for s in out['YP'] if out['YP'][s] != P['YP'][s]})
