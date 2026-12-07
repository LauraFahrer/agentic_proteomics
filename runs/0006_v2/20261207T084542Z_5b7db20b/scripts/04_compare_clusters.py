#!/usr/bin/env python3
"""04 - Compile NMF rank surveys, apply the paper's selection rule, compare with published subtypes.
Published assignments were read from Fig. 2A (WP), Fig. 4A (PP), Fig. 4C (YP), Fig. 5A (integrative)."""
import os, glob, json
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt, seaborn as sns
from sklearn.metrics import adjusted_rand_score as ARI
from scipy.cluster.hierarchy import linkage, leaves_list
from scipy.spatial.distance import squareform

RUN = os.path.abspath(os.path.join(os.path.dirname(__file__), '..'))
TAB, FIG = f'{RUN}/results/tables', f'{RUN}/results/figures'
NMF = f'{TAB}/nmf'
line = lambda s: s.rsplit('_r', 1)[0]

# ---------------- published assignments (from figures)
WP1 = ['N87', 'MKN28', 'AGS', 'eAGS']                 # Cell prolif/EMT
WP2 = ['SNU1750', 'AZ521', 'TMK1']                   # EMT
WP3 = ['SNU601', 'NCC24', 'SNU719', 'Ocum1', 'YCC3', 'KatoIII', 'YCCEL1']  # Metabolism
PUB_WP = {**{l: 1 for l in WP1}, **{l: 2 for l in WP2}, **{l: 3 for l in WP3}}
PUB_PP = {**{l: 1 for l in WP1 + WP2}, **{l: 2 for l in WP3}}
PUB_INT = {**{l: 'EMT' for l in WP1 + WP2}, **{l: 'Metabolism' for l in WP3}}
PUB_YP = {}  # replicate-level (Fig. 4C)
for s in ['TMK1_r1', 'TMK1_r2', 'AZ521_r1', 'AZ521_r2', 'SNU1750_r1', 'SNU1750_r2', 'MKN28_r1', 'MKN28_r2',
          'AGS_r1', 'AGS_r2', 'YCC3_r1', 'YCC3_r2', 'Ocum1_r1']: PUB_YP[s] = 1
for s in ['N87_r1', 'N87_r2', 'KatoIII_r1', 'KatoIII_r2']: PUB_YP[s] = 2
for s in ['NCC24_r1', 'NCC24_r2', 'SNU601_r1', 'SNU601_r2', 'eAGS_r1', 'eAGS_r2', 'Ocum1_r2',
          'YCCEL1_r1', 'YCCEL1_r2', 'SNU719_r1', 'SNU719_r2']: PUB_YP[s] = 3
json.dump({'WP': PUB_WP, 'PP': PUB_PP, 'YP': PUB_YP, 'integrative': PUB_INT},
          open(f'{TAB}/published_assignments.json', 'w'), indent=1)

def pub_labels(ds, samples):
    if ds.startswith('YP'): return [PUB_YP.get(s) for s in samples]
    ref = PUB_PP if ds.startswith('PP') else PUB_WP
    return [ref[line(s)] for s in samples]

PAPER = {'WP': (10, 3), 'PP': (20, 2), 'YP': (100, 3)}
rows, chosen = [], {}
for d in sorted(glob.glob(f'{NMF}/*/rank_survey.tsv')):
    ds = os.path.basename(os.path.dirname(d))
    rs = pd.read_csv(d, sep='\t')
    for _, r in rs.iterrows():
        tag = f"mad{int(round(r.mad_frac*100)):03d}_k{int(r.k)}"
        a = pd.read_csv(f'{NMF}/{ds}/assign_{tag}.tsv', sep='\t')
        pl = pub_labels(ds, a['sample'])
        rows.append({**r.to_dict(), 'tag': tag,
                     'ARI_vs_published_same_dataset': ARI(pl, a.cl_consensus),
                     'ARI_vs_published_integrative': ARI([PUB_INT[line(s)] for s in a['sample']], a.cl_consensus),
                     'ARI_consensus_vs_H': ARI(a.cl_H, a.cl_consensus)})
S = pd.DataFrame(rows)
S.to_csv(f'{TAB}/04_nmf_rank_survey_all.tsv', sep='\t', index=False)

# ---------------- selection rule: "best combination of k and MAD resulting in most stable decomposition"
summary = []
for ds, g in S.groupby('dataset'):
    best = g.sort_values(['cophenetic', 'k'], ascending=[False, False]).iloc[0]
    # k>2 alternative (the paper selected k=3 for WP and YP)
    best3 = g[g.k >= 3].sort_values('cophenetic', ascending=False).iloc[0]
    key = ds.split('_')[0]
    pm, pk = PAPER[key]
    ps = g[(g.mad_frac.round(2) == pm / 100) & (g.k == pk)].iloc[0]
    for lab, r in [('max_cophenetic', best), ('max_cophenetic_k>=3', best3), ('paper_setting', ps)]:
        summary.append({'dataset': ds, 'selection': lab, 'mad_pct': int(round(r.mad_frac * 100)), 'n_features': int(r.n_features),
                        'k': int(r.k), 'cophenetic': round(r.cophenetic, 4), 'mean_silhouette': round(r.mean_silhouette, 3),
                        'ARI_vs_published': round(r.ARI_vs_published_same_dataset, 3),
                        'ARI_vs_published_integrative': round(r.ARI_vs_published_integrative, 3)})
Sm = pd.DataFrame(summary)
Sm.to_csv(f'{TAB}/04_nmf_selection_summary.tsv', sep='\t', index=False)
print(Sm.to_string())

# ---------------- cophenetic curves
dss = sorted(S.dataset.unique())
fig, axes = plt.subplots(1, len(dss), figsize=(4.2 * len(dss), 3.6), squeeze=False)
for ax, ds in zip(axes[0], dss):
    g = S[S.dataset == ds]
    for fr, gg in g.groupby('mad_frac'):
        ax.plot(gg.k, gg.cophenetic, marker='o', label=f'top {int(fr*100)}% MAD')
    ax.set_title(ds, fontsize=9); ax.set_xlabel('k'); ax.set_ylabel('cophenetic')
axes[0][-1].legend(fontsize=7)
plt.tight_layout(); plt.savefig(f'{FIG}/05_nmf_cophenetic_survey.png', dpi=150); plt.close()

# ---------------- consensus heatmaps at paper settings (Fig. 2A, 4A, 4C analogues)
pal = {1: '#e8262a', 2: '#fdd17a', 3: '#1f3b5a', 4: '#5bc0de', 5: '#999999', 'EMT': '#e8262a', 'Metabolism': '#1f3b5a', None: 'white'}
def consensus_plot(ds, tag, fname, title):
    C = pd.read_csv(f'{NMF}/{ds}/consensus_{tag}.tsv.gz', sep='\t', index_col=0)
    a = pd.read_csv(f'{NMF}/{ds}/assign_{tag}.tsv', sep='\t').set_index('sample')
    C.columns = C.index
    Z = linkage(squareform(1 - C.values, checks=False), 'average'); o = leaves_list(Z)
    C = C.iloc[o, o]
    pub = pd.Series(pub_labels(ds, C.index), index=C.index)
    colors = pd.DataFrame({'reproduced': [pal.get(v, 'grey') for v in a.loc[C.index, 'cl_consensus']],
                           'published': [pal.get(v, 'white') for v in pub],
                           'integrative(pub)': [pal[PUB_INT[line(s)]] for s in C.index]}, index=C.index)
    g = sns.clustermap(C, row_cluster=False, col_cluster=False, cmap='RdYlBu_r', vmin=0, vmax=1,
                       col_colors=colors, xticklabels=False, yticklabels=True, figsize=(8, 8.5))
    g.ax_heatmap.tick_params(axis='y', labelsize=6)
    g.fig.suptitle(title, fontsize=10, y=1.0)
    g.savefig(f'{FIG}/{fname}', dpi=150); plt.close('all')

for ds, (pm, pk), fn in [('WP_published', PAPER['WP'], '06a'), ('WP_quantms', PAPER['WP'], '06b'),
                         ('WP_quantms_valid70', PAPER['WP'], '06c'), ('WP_quantms_inPublished', PAPER['WP'], '06d'), ('WP_quantms_complete', PAPER['WP'], '06e'),
                         ('PP_published', PAPER['PP'], '07a'), ('YP_published', PAPER['YP'], '07b')]:
    tag = f'mad{pm:03d}_k{pk}'
    if os.path.exists(f'{NMF}/{ds}/consensus_{tag}.tsv.gz'):
        r = S[(S.dataset == ds) & (S.tag == tag)].iloc[0]
        consensus_plot(ds, tag, f'{fn}_nmf_consensus_{ds}_{tag}.png',
                       f'{ds}: top {pm}% MAD ({int(r.n_features)} features), k={pk}; cophenetic={r.cophenetic:.3f}; '
                       f'ARI vs published={r.ARI_vs_published_same_dataset:.2f}')

# ---------------- assignment table per cell line at paper settings
out = []
for ds, (pm, pk) in [('WP_published', PAPER['WP']), ('WP_quantms', PAPER['WP']), ('WP_quantms_valid70', PAPER['WP']),
                     ('PP_published', PAPER['PP']), ('YP_published', PAPER['YP'])]:
    f = f'{NMF}/{ds}/assign_mad{pm:03d}_k{pk}.tsv'
    if not os.path.exists(f): continue
    a = pd.read_csv(f, sep='\t'); a['dataset'] = ds; a['published'] = pub_labels(ds, a['sample'])
    out.append(a)
if out:
    A = pd.concat(out, ignore_index=True); A.to_csv(f'{TAB}/04_assignments_paper_settings.tsv', sep='\t', index=False)
    print(pd.crosstab([A.dataset, A.published], A.cl_consensus).to_string())
