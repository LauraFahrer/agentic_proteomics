#!/usr/bin/env python3
"""03 - QC and reproducibility (paper Methods 2.9: Pearson correlation of replicates) and
concordance between quantms re-quantified WP and the published (Spectronaut) WP matrix."""
import os, json
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt, seaborn as sns
from sklearn.decomposition import PCA

RUN = os.path.abspath(os.path.join(os.path.dirname(__file__), '..'))
TAB, FIG = f'{RUN}/results/tables', f'{RUN}/results/figures'
os.makedirs(FIG, exist_ok=True)
rd = lambda f, n: pd.read_csv(f'{TAB}/{f}', sep='\t', index_col=0).iloc[:, n:]
M = {'WP quantms (DIA-NN)': rd('wp_quantms_log2_imputed_qnorm.tsv.gz', 1),
     'WP published (Spectronaut)': rd('wp_published_log2.tsv.gz', 1),
     'PP published': rd('pp_published_log2.tsv.gz', 4),
     'YP published': rd('yp_published_log2.tsv.gz', 4)}
raw = rd('wp_quantms_log2_unimputed.tsv.gz', 1)
line = lambda s: s.rsplit('_r', 1)[0]
out = {}

# ---- identifications per run
ids = raw.notna().sum()
fig, ax = plt.subplots(figsize=(11, 3.6))
cols = sns.color_palette('tab20', 14)
lines = sorted(set(map(line, ids.index)), key=str.lower)
ax.bar(range(len(ids)), ids.values, color=[cols[lines.index(line(s))] for s in ids.index])
ax.set_xticks(range(len(ids))); ax.set_xticklabels(ids.index, rotation=90, fontsize=7)
ax.axhline(6091, ls='--', c='k', lw=.8); ax.text(0, 6150, 'paper: 6091 proteins identified (whole panel)', fontsize=7)
ax.set_ylabel('protein groups (q ≤ 0.01)'); ax.set_title('quantms/DIA-NN: protein groups quantified per run (PXD048538 WP)')
plt.tight_layout(); plt.savefig(f'{FIG}/01_qc_ids_per_run.png', dpi=150); plt.close()
out['ids_per_run_median'] = float(ids.median()); out['ids_per_run_range'] = [int(ids.min()), int(ids.max())]

# ---- replicate correlation (Pearson), within vs between cell lines
fig, axes = plt.subplots(1, 4, figsize=(22, 5.6))
for ax, (nm, X) in zip(axes, M.items()):
    C = X.corr(method='pearson')
    sns.heatmap(C, ax=ax, cmap='RdYlBu_r', xticklabels=False, yticklabels=True, cbar_kws={'shrink': .6})
    ax.tick_params(axis='y', labelsize=5); ax.set_title(nm, fontsize=10)
    ln = np.array([line(s) for s in C.index])
    same = ln[:, None] == ln[None, :]; off = ~np.eye(len(ln), dtype=bool)
    out[f'pearson_within_line_{nm}'] = float(C.values[same & off].mean())
    out[f'pearson_between_line_{nm}'] = float(C.values[~same].mean())
plt.tight_layout(); plt.savefig(f'{FIG}/02_qc_replicate_correlation.png', dpi=150); plt.close()

# ---- PCA
fig, axes = plt.subplots(1, 4, figsize=(22, 5))
for ax, (nm, X) in zip(axes, M.items()):
    Z = X.sub(X.mean(axis=1), axis=0).T
    p = PCA(4).fit(Z); sc = p.transform(Z)
    for l in lines:
        m = np.array([line(s) == l for s in X.columns])
        ax.scatter(sc[m, 0], sc[m, 1], s=22, color=cols[lines.index(l)], label=l)
    ax.set_xlabel(f'PC1 {p.explained_variance_ratio_[0]*100:.1f}%'); ax.set_ylabel(f'PC2 {p.explained_variance_ratio_[1]*100:.1f}%')
    ax.set_title(nm, fontsize=10)
axes[-1].legend(fontsize=7, bbox_to_anchor=(1, 1))
plt.tight_layout(); plt.savefig(f'{FIG}/03_qc_pca.png', dpi=150); plt.close()

# ---- concordance quantms vs published WP (match on any shared UniProt accession, base accession)
q, p = M['WP quantms (DIA-NN)'], M['WP published (Spectronaut)']
qraw = raw
base = lambda a: a.split('-')[0]
pmap = {}
for pid in p.index:
    for a in str(pid).split(';'):
        pmap.setdefault(base(a), pid)
pairs = {}
for qid in q.index:
    for a in qid.split(';'):
        if base(a) in pmap:
            pairs.setdefault(pmap[base(a)], qid); break
pairs = pd.Series(pairs)
out['published_WP_proteins_matched_in_quantms'] = int(len(pairs))
out['published_WP_proteins_total'] = int(len(p))
common = [c for c in p.columns if c in q.columns]
P = p.loc[pairs.index, common]; Q = q.loc[pairs.values, common]; Q.index = P.index
QR = qraw.loc[pairs.values, common]; QR.index = P.index
complete = QR.notna().all(axis=1)
r_prot = np.array([np.corrcoef(P.iloc[i], Q.iloc[i])[0, 1] for i in range(len(P))])
r_prot_cmp = r_prot[complete.values]
r_line = []
Pm = P.T.groupby(lambda s: line(s)).mean().T; Qm = Q.T.groupby(lambda s: line(s)).mean().T
r_line_prot = np.array([np.corrcoef(Pm.iloc[i], Qm.iloc[i])[0, 1] for i in range(len(Pm))])
r_samp = [np.corrcoef(P[c], Q[c])[0, 1] for c in common]
out.update({'median_per_protein_r_all_42samples': float(np.nanmedian(r_prot)),
            'median_per_protein_r_complete_in_quantms': float(np.nanmedian(r_prot_cmp)),
            'n_complete_in_quantms': int(complete.sum()),
            'median_per_protein_r_cellline_means': float(np.nanmedian(r_line_prot)),
            'median_per_sample_r': float(np.median(r_samp))})
pd.DataFrame({'quantms_id': pairs.values, 'r_42samples': r_prot, 'r_cellline_means': r_line_prot,
              'complete_in_quantms': complete.values}, index=pairs.index).to_csv(f'{TAB}/03_concordance_quantms_vs_published_WP.tsv', sep='\t')
fig, axes = plt.subplots(1, 3, figsize=(15, 4.2))
axes[0].hist(r_prot[~np.isnan(r_prot)], bins=60, color='grey', alpha=.6, label='all matched')
axes[0].hist(r_prot_cmp[~np.isnan(r_prot_cmp)], bins=60, color='C0', alpha=.6, label='complete in quantms')
axes[0].set_xlabel('per-protein Pearson r across 42 samples'); axes[0].legend(fontsize=8)
axes[1].hist(r_line_prot[~np.isnan(r_line_prot)], bins=60, color='C1'); axes[1].set_xlabel('per-protein r across 14 cell-line means')
a = P.values.ravel(); b = Q.values.ravel(); s = np.random.default_rng(0).choice(len(a), 30000, replace=False)
axes[2].scatter(a[s], b[s], s=2, alpha=.3); axes[2].set_xlabel('published log2 (Spectronaut, Table S3)'); axes[2].set_ylabel('quantms log2 (DIA-NN MaxLFQ, imputed, qnorm)')
axes[2].set_title(f'per-sample median r = {np.median(r_samp):.2f}')
plt.suptitle(f'Concordance quantms vs published WP ({len(pairs)}/{len(p)} published proteins matched)')
plt.tight_layout(); plt.savefig(f'{FIG}/04_concordance_quantms_vs_published_WP.png', dpi=150); plt.close()
json.dump(out, open(f'{TAB}/03_qc_summary.json', 'w'), indent=1)
print(json.dumps(out, indent=1))
