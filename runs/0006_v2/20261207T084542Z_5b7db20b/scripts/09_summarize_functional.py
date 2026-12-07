#!/usr/bin/env python3
"""09 - Summaries of functional analyses vs. paper claims (named proteins/phosphosites of Fig. 5B,
GSEA themes of Fig. 2B/4B/4D, ANOVA-GO terms, WGCNA modules).  Usage: 09_summarize_functional.py <published|reproduced>"""
import os, sys, json, re
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt, seaborn as sns

RUN = os.path.abspath(os.path.join(os.path.dirname(__file__), '..'))
TAB, FIG = f'{RUN}/results/tables', f'{RUN}/results/figures'
lab = sys.argv[1] if len(sys.argv) > 1 else 'published'
O = f'{TAB}/functional_{lab}'
out = {}

# ---------- Fig. 5B named molecules (integrative EMT vs Metabolism)
EMT_prot = ['AAMP', 'CCN1', 'LGALS1', 'TGFBI', 'STK3', 'STK4', 'PHLDB2']
EMT_phos = ['TGFB1I1', 'CTNNB1', 'YAP1', 'ABL2', 'APC', 'PHLDB2']
MET_prot = ['GLUL', 'ALAD', 'ACAA1', 'ACAA2', 'GCLC', 'AK3', 'ALDH3A1', 'ACSL5', 'AKR1A1']
MET_phos = ['G6PD', 'GSTA2', 'ALDH3A1', 'ACSL5', 'AKR1A1']
rows = []
for ds in ['WP_published', 'WP_quantms', 'PP_published', 'YP_published']:
    f = f'{O}/05d_limma_EMT_vs_Metabolism_{ds}.tsv.gz'
    if not os.path.exists(f): continue
    t = pd.read_csv(f, sep='\t')
    t['g1'] = t.gene.astype(str).str.split(';').str[0]
    lists = [('EMT', EMT_prot), ('Metabolism', MET_prot)] if ds.startswith('WP') else [('EMT', EMT_phos), ('Metabolism', MET_phos)]
    for direction, genes in lists:
        for g in genes:
            s = t[t.g1 == g]
            if s.empty: rows.append({'dataset': ds, 'gene': g, 'paper_up_in': direction, 'found': False}); continue
            b = s.loc[s.logFC.abs().idxmax()] if not ds.startswith('WP') else s.iloc[0]
            rows.append({'dataset': ds, 'gene': g, 'paper_up_in': direction, 'found': True, 'n_features': len(s),
                         'feature': (b['residue'] if ds.startswith('PP') else ('Y' + str(b['position']) if ds.startswith('YP') else b.feature)),
                         'logFC_EMT_vs_Met': round(b.logFC, 2), 'adj_P': float(b['adj.P.Val']),
                         'direction_agrees': bool((b.logFC > 0) == (direction == 'EMT')),
                         'meets_paper_threshold': bool(abs(b.logFC) > 1 and b['adj.P.Val'] < 0.05)})
N = pd.DataFrame(rows); N.to_csv(f'{O}/09_named_molecules_Fig5B_check.tsv', sep='\t', index=False)
print(N.to_string())
for ds, g in N[N.found].groupby('dataset'):
    out[f'Fig5B_{ds}_direction_agrees'] = f"{int(g.direction_agrees.sum())}/{len(g)}"
    out[f'Fig5B_{ds}_meets_threshold_and_direction'] = f"{int((g.direction_agrees & g.meets_paper_threshold).sum())}/{len(g)}"

# ---------- GSEA summary
def gsea_summary(f, tag):
    if not os.path.exists(f): return
    G = pd.read_csv(f, sep='\t'); G['FDR'] = G['FDR q-val'].astype(float); G['NES'] = G.NES.astype(float)
    sig = G[(G.FDR < 0.25) & (G.NES > 0)]
    sig.sort_values(['dataset', 'cluster', 'collection', 'FDR']).to_csv(f'{O}/09_gsea_significant_positive_{tag}.tsv', sep='\t', index=False)
    cnt = sig.groupby(['dataset', 'cluster', 'collection']).size().unstack(fill_value=0)
    cnt.to_csv(f'{O}/09_gsea_counts_{tag}.tsv', sep='\t'); print(cnt)
    # keyword themes corresponding to the paper's Hallmark/KEGG terms
    THEMES = {'EMT / ECM / migration': r'mesenchymal|extracellular matrix|collagen|cell migration|focal adhesion|integrin',
              'cell cycle / proliferation': r'cell cycle|mitotic|DNA replication|G2/M|E2F|chromosome segregation',
              'oxidative phosphorylation / TCA': r'oxidative phosphorylation|respiratory electron|citric acid|TCA|aerobic respiration',
              'fatty acid / lipid metabolism': r'fatty acid|lipid metabolic|beta-oxidation|peroxisom',
              'xenobiotic / bile acid / drug metabolism': r'xenobiotic|bile acid|biological oxidations|cytochrome P450|drug metabolic|glucuronidation',
              'glycolysis': r'glycoly',
              'immune / interferon / complement / antigen': r'interferon|complement|antigen|immune|MHC|cytokine',
              'WNT': r'\bWnt\b|WNT', 'TGF-beta': r'TGF|transforming growth factor', 'hypoxia': r'hypoxia',
              'apoptosis': r'apoptotic|apoptosis', 'cell-cell junction': r'cell-cell junction|tight junction|adherens|cell junction'}
    tr = []
    for (ds, c), g in sig.groupby(['dataset', 'cluster']):
        for th, rx in THEMES.items():
            m = g[g.Term.str.contains(rx, case=False, regex=True)]
            tr.append({'dataset': ds, 'cluster': c, 'theme': th, 'n_sets_FDR<0.25': len(m),
                       'best_FDR': m.FDR.min() if len(m) else np.nan, 'example': m.sort_values('FDR').Term.head(2).str.cat(sep=' | ') if len(m) else ''})
    TR = pd.DataFrame(tr); TR.to_csv(f'{O}/09_gsea_themes_{tag}.tsv', sep='\t', index=False)
    for ds in TR.dataset.unique():
        P = TR[TR.dataset == ds].pivot(index='theme', columns='cluster', values='best_FDR')
        P = -np.log10(P.astype(float).clip(lower=1e-3)).fillna(0)
        plt.figure(figsize=(4 + .5 * P.shape[1], 5)); sns.heatmap(P, cmap='Reds', vmin=0, vmax=3, annot=True, fmt='.1f', cbar_kws={'label': '-log10 best FDR (theme)'})
        plt.title(f'GSEA themes per subtype: {ds}\n({tag}, Reactome, NES>0, FDR<0.25; Fig. 2B/4B/4D analogue)', fontsize=8)
        plt.tight_layout(); plt.savefig(f'{FIG}/10_gsea_themes_{tag}_{ds}_{lab}.png', dpi=150); plt.close()

gsea_summary(f'{O}/06_gsea_all.tsv.gz', 'phenotype_perm')
gsea_summary(f'{O}/06b_gsea_prerank_all.tsv.gz', 'prerank')

# ---------- ANOVA GO checks (paper: WP2 'snRNA 3'-end processing'; WP1 'negative regulation of response to DNA damage')
f = f'{O}/05b_anova_GO_BP_WP_published.tsv'
if os.path.exists(f):
    A = pd.read_csv(f, sep='\t')
    for term in ["snRNA 3'-end processing", 'negative regulation of response to DNA damage stimulus']:
        m = A[A.term.str.lower() == term.lower()]
        out[f'ANOVA_GO_{term}'] = m[['cluster', 'p', 'padj', 'overlap']].to_dict('records')
    top = A.sort_values('p').groupby('cluster').head(8)[['cluster', 'term', 'overlap', 'set_size', 'padj']]
    top.to_csv(f'{O}/09_anova_GO_top_WP_published.tsv', sep='\t', index=False); print(top.to_string())
json.dump(out, open(f'{O}/09_summary.json', 'w'), indent=1, default=str)
print(json.dumps(out, indent=1, default=str))
