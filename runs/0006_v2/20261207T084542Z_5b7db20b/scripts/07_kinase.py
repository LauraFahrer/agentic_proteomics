#!/usr/bin/env python3
"""07 - Kinome analyses (paper Methods 2.12, Results 3.6-3.8).
Resources: PhosphoSitePlus Kinase_Substrate_Dataset (07/2021; human kinase -> human substrate) and the kinome table
(groups/families) bundled in kinase-library 1.8.0.  The live PhosphoSitePlus site, the InKA web server and phosmap
code were not reachable -> approximations, all labelled as such:
  (1) PP kinase activity, 6 matrices = {raw, protein-normalised PP} x {mean substrate fold difference, KSEA z-score,
      multilinear (ridge) regression}; EMT vs Metabolism Welch t-test; assignment if P<0.05 and |diff|>1;
      count of assignments per kinase (Fig. 8A analogue).
  (2) YP: INKA-like score per sample = sqrt(kinase-centric x substrate-centric), with kinase-centric = summed linear
      intensity of pY sites on the kinase and substrate-centric = summed linear intensity of its PSP pY substrate sites
      (original InKA uses spectral counts, activation-loop sites and NetworKIN predictions); top-10 tyrosine kinases.
  (3) Outlier kinases: kinase features whose cell-line z-score lies in the top 5% of all feature z-scores of a dataset.
  (4) Kinase family abundance (Fig. 6A/B analogue).
Usage: 07_kinase.py <published|reproduced>"""
import os, sys, json, re
import numpy as np, pandas as pd
from scipy import stats
from sklearn.linear_model import Ridge
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt, seaborn as sns

RUN = os.path.abspath(os.path.join(os.path.dirname(__file__), '..'))
TAB, FIG, RES = f'{RUN}/results/tables', f'{RUN}/results/figures', f'{RUN}/data_cache/resources'
lab = sys.argv[1] if len(sys.argv) > 1 else 'published'
MINSUB = int(os.environ.get('MINSUB', 1))  # paper: 'all detected substrate sites of the same kinase' -> no minimum
O = f'{TAB}/kinase_{lab}' + ('' if MINSUB == 1 else f'_minsub{MINSUB}'); os.makedirs(O, exist_ok=True)
L = json.load(open(f'{TAB}/{"published" if lab == "published" else "reproduced"}_assignments.json'))
INT = L['integrative']
line = lambda s: s.rsplit('_r', 1)[0]
summary = {}

# ---------------- resources
psp = pd.read_csv(f'{RES}/PSP_Kinase_Substrate_Dataset_2021-07.txt', sep='\t', skiprows=3, encoding='latin1')
psp = psp[(psp.KIN_ORGANISM == 'human') & (psp.SUB_ORGANISM == 'human')].copy()
psp['kin'] = psp.GENE.str.upper()
psp['site_acc'] = psp.SUB_ACC_ID.str.split('-').str[0] + '_' + psp.SUB_MOD_RSD
psp['site_gene'] = psp.SUB_GENE.str.upper() + '_' + psp.SUB_MOD_RSD
kin = pd.read_csv(f'{RES}/kinome_information.tsv', sep='\t', encoding='latin1')
ATYP = {'PIKK', 'Alpha', 'PDHK', 'ABC1', 'BRD', 'RIO', 'TIF1', 'FAST', 'Other_atypical'}
kin['family'] = np.where(kin.TYPE == 'tyrosine', kin.FAMILY, np.where(kin.FAMILY.isin(ATYP), 'Atypical', kin.FAMILY))
KIN = dict(zip(kin.GENE_NAME.str.upper(), kin.family)); KTYPE = dict(zip(kin.GENE_NAME.str.upper(), kin.TYPE))
up = pd.read_csv(f'{RES}/uniprot_human.tsv.gz', sep='\t', quoting=3, usecols=[0, 1])
acc2gene = dict(zip(up.iloc[:, 0], up.iloc[:, 1].astype(str).str.upper()))

# ---------------- data
wp = pd.read_csv(f'{TAB}/wp_published_log2.tsv.gz', sep='\t', index_col=0)
wp['g'] = wp.gene.astype(str).str.split(';').str[0].str.upper()
WPX = wp.drop(columns=['gene']).groupby('g').mean()
pp = pd.read_csv(f'{TAB}/pp_published_log2.tsv.gz', sep='\t', index_col=0)
PPX = pp.iloc[:, 4:]
pp_key_acc = pp.uniprot.astype(str).str.split('-').str[0] + '_' + pp.residue.astype(str)
pp_key_gene = pp.gene.astype(str).str.upper() + '_' + pp.residue.astype(str)
yp = pd.read_csv(f'{TAB}/yp_published_log2.tsv.gz', sep='\t', index_col=0)
YPX = yp.iloc[:, 4:]
yp['acc'] = yp.uniprot.astype(str).str.split('-').str[0]
yp['g'] = yp.acc.map(acc2gene)
yp_key_acc = yp.acc + '_Y' + yp.position.astype(str)

# =============== (1) PP kinase activity (6 matrices)
grp = np.array([INT[line(c)] for c in PPX.columns])
# protein-normalised PP: site log2 - protein log2 (same sample); sites without protein quantification dropped
pg = pp.gene.astype(str).str.upper()
hasP = pg.isin(WPX.index)
PPn = PPX[hasP.values] - WPX.loc[pg[hasP].values, PPX.columns].values
summary['PP_sites_with_protein_for_normalisation'] = int(hasP.sum())

def ks_map(index, key_acc, key_gene):
    """kinase -> list of row indices of its substrate sites (match on accession+site, fallback gene+site)"""
    sa = set(psp.site_acc); sg = set(psp.site_gene)
    m = {}
    for i, (a, g) in enumerate(zip(key_acc, key_gene)):
        hits = psp.kin[psp.site_acc == a] if a in sa else (psp.kin[psp.site_gene == g] if g in sg else [])
        for k in set(hits): m.setdefault(k, []).append(index[i])
    return m
# pre-index PSP for speed
acc_idx = psp.groupby('site_acc').kin.apply(set).to_dict(); gene_idx = psp.groupby('site_gene').kin.apply(set).to_dict()
def ks_map_fast(index, key_acc, key_gene):
    m = {}
    for i, a, g in zip(index, key_acc, key_gene):
        for k in acc_idx.get(a, gene_idx.get(g, set())): m.setdefault(k, []).append(i)
    return m
KS_raw = ks_map_fast(PPX.index, pp_key_acc, pp_key_gene)
KS_norm = ks_map_fast(PPn.index, pp_key_acc[hasP.values], pp_key_gene[hasP.values])
summary['PP_kinases_with_>=3_substrates_raw'] = sum(len(v) >= 3 for v in KS_raw.values())

def activities(X, KS, minsub=MINSUB):
    Xc = X.sub(X.mean(axis=1), axis=0)              # row-centred log2 (relative to panel mean)
    KS = {k: v for k, v in KS.items() if len(v) >= minsub}
    mean = pd.DataFrame({k: Xc.loc[v].mean() for k, v in KS.items()}).T
    mu, sd = Xc.mean(), Xc.std()
    ksea = pd.DataFrame({k: (Xc.loc[v].mean() - mu) * np.sqrt(len(v)) / sd for k, v in KS.items()}).T
    sites = sorted(set(s for v in KS.values() for s in v)); kins = sorted(KS)
    A = pd.DataFrame(0.0, index=sites, columns=kins)
    for k, v in KS.items(): A.loc[v, k] = 1.0
    mlr = pd.DataFrame(Ridge(alpha=1.0, fit_intercept=True).fit(A.values, Xc.loc[sites].values).coef_.T, index=kins, columns=X.columns)
    return {'mean': mean, 'KSEA': ksea, 'MLR': mlr}

ACT = {}
for nm, X, KS in [('raw', PPX, KS_raw), ('norm', PPn, KS_norm)]:
    for meth, A in activities(X, KS).items(): ACT[f'{nm}_{meth}'] = A
rows = []
for nm, A in ACT.items():
    A.to_csv(f'{O}/07_PP_kinase_activity_{nm}.tsv.gz', sep='\t')
    e, m = A.loc[:, grp == 'EMT'], A.loc[:, grp == 'Metabolism']
    t, p = stats.ttest_ind(e, m, axis=1, equal_var=False)
    d = e.mean(axis=1) - m.mean(axis=1)
    for k in A.index:
        call = 'EMT' if (p[A.index.get_loc(k)] < 0.05 and d[k] > 1) else ('Metabolism' if (p[A.index.get_loc(k)] < 0.05 and d[k] < -1) else '')
        rows.append({'matrix': nm, 'kinase': k, 'diff_EMT_minus_Met': d[k], 'p': p[A.index.get_loc(k)], 'call': call})
D = pd.DataFrame(rows); D.to_csv(f'{O}/07_PP_kinase_EMT_vs_Metabolism_all.tsv', sep='\t', index=False)
cnt = D[D.call != ''].groupby(['kinase', 'call']).size().unstack(fill_value=0)
for c in ['EMT', 'Metabolism']:
    if c not in cnt: cnt[c] = 0
cnt['net'] = cnt.EMT - cnt.Metabolism
cnt = cnt.sort_values('net'); cnt.to_csv(f'{O}/07_PP_kinase_assignment_counts.tsv', sep='\t')
PAPER_EMT = ['MTOR', 'CDK7', 'LATS1', 'PIK3CA', 'PIK3CB', 'AKT1', 'AKT3']; PAPER_MET = ['STK3', 'STK4', 'MKNK2', 'MAP2K2', 'EIF2AK1']
chk = []
for k in PAPER_EMT + PAPER_MET:
    sub = D[D.kinase == k]
    chk.append({'kinase': k, 'paper_assignment': 'EMT' if k in PAPER_EMT else 'Metabolism',
                'n_matrices_tested': len(sub), 'n_EMT': int((sub.call == 'EMT').sum()), 'n_Metabolism': int((sub.call == 'Metabolism').sum()),
                'median_diff_EMT_minus_Met': float(sub.diff_EMT_minus_Met.median()) if len(sub) else np.nan,
                'min_p': float(sub.p.min()) if len(sub) else np.nan})
CHK = pd.DataFrame(chk); CHK.to_csv(f'{O}/07_PP_kinase_paper_kinases_check.tsv', sep='\t', index=False)
print(CHK.to_string())
top = cnt[(cnt.EMT > 0) | (cnt.Metabolism > 0)]
top = pd.concat([top.head(20), top.tail(20)]).drop_duplicates()
fig, ax = plt.subplots(figsize=(5, max(4, .18 * len(top))))
ax.barh(top.index, top.EMT, color='#e8262a', label='EMT'); ax.barh(top.index, -top.Metabolism, color='#1f3b5a', label='Metabolism')
ax.set_xlabel('# of 6 activity matrices assigning kinase to subtype'); ax.tick_params(axis='y', labelsize=6); ax.legend(fontsize=7)
ax.set_title('PP-inferred differential kinase activity\n(EMT vs Metabolism; P<0.05, |diff|>1)', fontsize=9)
plt.tight_layout(); plt.savefig(f'{FIG}/11_PP_kinase_assignment_counts_{lab}_minsub{MINSUB}.png', dpi=150); plt.close()

# =============== (2) YP INKA-like
ty = {k for k, t in KTYPE.items() if t == 'tyrosine'}
Ylin = 2 ** YPX
psp_y = psp[psp.SUB_MOD_RSD.str.startswith('Y')]
yacc_idx = psp_y.groupby('site_acc').kin.apply(set).to_dict()
KC = Ylin.groupby(yp.g.values).sum()                           # kinase-centric: pY sites on kinase protein
SC = {}
for i, a in zip(Ylin.index, yp_key_acc):
    for k in yacc_idx.get(a, ()): SC.setdefault(k, []).append(i)
SCm = pd.DataFrame({k: Ylin.loc[v].sum() for k, v in SC.items()}).T
kins = sorted(ty & set(KC.index) & set(SCm.index))
INKA = np.sqrt(KC.loc[kins] * SCm.loc[kins]) / 1e6
INKA.to_csv(f'{O}/07_YP_INKA_like_scores.tsv', sep='\t')
summary['YP_tyrosine_kinases_scored_INKA_like'] = len(kins)
top10 = {s: INKA[s].nlargest(10).index.tolist() for s in INKA.columns}
freq = pd.Series([k for v in top10.values() for k in v]).value_counts()
act = INKA.mean(axis=1)
rank = pd.DataFrame({'top10_frequency': freq, 'mean_INKA_like': act}).fillna({'top10_frequency': 0}).sort_values(['top10_frequency', 'mean_INKA_like'], ascending=False)
rank.to_csv(f'{O}/07_YP_INKA_like_ranking.tsv', sep='\t')
print('YP INKA-like top:', rank.head(12).to_string())
fig, axes = plt.subplots(1, 2, figsize=(13, 4.8))
r = rank[rank.top10_frequency > 0]
axes[0].scatter(r.mean_INKA_like, r.top10_frequency, c=['#e8262a' if k == 'SRC' else ('#3a8fd1' if k in ['ABL1', 'EGFR', 'EPHA2', 'PTK2', 'MET'] else 'k') for k in r.index])
for k, rr in r.iterrows(): axes[0].annotate(k, (rr.mean_INKA_like, rr.top10_frequency), fontsize=7)
axes[0].set_xscale('log'); axes[0].set_xlabel('mean INKA-like score (a.u., log)'); axes[0].set_ylabel(f'# samples (of {INKA.shape[1]}) with kinase in top 10')
axes[0].set_title('YP INKA-like kinase activity (Fig. 7A analogue)\nred: SRC; blue: ABL1/EGFR/EPHA2/PTK2/MET (paper tier 2)', fontsize=9)
if 'SRC' in INKA.index:
    s = INKA.loc['SRC']; m = s.groupby(lambda c: line(c)).agg(['mean', 'min', 'max']).sort_values('mean')
    axes[1].bar(m.index, m['mean'], yerr=[m['mean'] - m['min'], m['max'] - m['mean']],
                color=['#e8262a' if INT[l] == 'EMT' else '#1f3b5a' for l in m.index])
    axes[1].tick_params(axis='x', rotation=90); axes[1].set_ylabel('SRC INKA-like score'); axes[1].set_title('SRC activity per cell line (Fig. 7D analogue)', fontsize=9)
    m.to_csv(f'{O}/07_YP_SRC_INKA_like_per_line.tsv', sep='\t')
plt.tight_layout(); plt.savefig(f'{FIG}/12_YP_INKA_like_{lab}.png', dpi=150); plt.close()

# =============== (3) outlier kinases (top 5% of cell-line z-scores within each dataset)
def linemean(X): return X.T.groupby(lambda c: line(c)).mean().T
def z(X): M = linemean(X); return M.sub(M.mean(axis=1), axis=0).div(M.std(axis=1), axis=0)
datasets = {'WP': (z(WPX), WPX.index.to_series()),
            'PP': (z(PPX), pp.gene.astype(str).str.upper() + '_' + pp.residue.astype(str)),
            'YP': (z(YPX), yp.g.astype(str) + '_Y' + yp.position.astype(str))}
outl = []
kinset = set(KIN)
for ds, (Z, lab_) in datasets.items():
    thr = np.nanpercentile(Z.values, 95)
    gene = lab_.str.split('_').str[0] if ds != 'WP' else lab_
    isk = gene.isin(kinset).values
    Zk = Z[isk]
    for f, row in Zk.iterrows():
        for l, v in row.items():
            if v >= thr: outl.append({'dataset': ds, 'feature': lab_.loc[f] if ds != 'WP' else f, 'kinase': gene.loc[f], 'cell_line': l, 'z': v, 'threshold_z': thr})
    summary[f'{ds}_kinases_mapped'] = int(gene[isk].nunique())
OUT = pd.DataFrame(outl); OUT.to_csv(f'{O}/07_outlier_kinases.tsv', sep='\t', index=False)
summary['outlier_kinases_total_unique'] = int(OUT.kinase.nunique())
checks = [('WP', 'ERBB2', 'N87'), ('WP', 'CDK12', 'N87'), ('PP', 'ERBB2', 'N87'), ('PP', 'CDK12', 'N87'),
          ('WP', 'FGFR2', 'KatoIII'), ('PP', 'FGFR2', 'KatoIII'), ('YP', 'FGFR2', 'KatoIII'),
          ('PP', 'CSNK1D_S384', 'MKN28'), ('PP', 'CSNK1E_S389', 'MKN28')]
ck = []
for ds, f, l in checks:
    Z, lab_ = datasets[ds]
    if ds == 'WP': idx = [f] if f in Z.index else []
    else: idx = lab_[(lab_ == f) | (lab_.str.startswith(f + '_'))].index.tolist() if '_' in f else lab_[lab_.str.split('_').str[0] == f].index.tolist()
    if not idx: ck.append({'dataset': ds, 'feature': f, 'cell_line': l, 'found': False}); continue
    zz = Z.loc[idx, l]; best = zz.idxmax()
    rk = Z.loc[best].rank(ascending=False)[l]
    ck.append({'dataset': ds, 'feature': f, 'cell_line': l, 'found': True, 'n_features': len(idx),
               'best_feature': lab_.loc[best] if ds != 'WP' else best, 'max_z_in_line': round(float(zz.max()), 2),
               'rank_of_line_among_14': int(rk), 'outlier_top5pct': bool(zz.max() >= np.nanpercentile(Z.values, 95))})
CK = pd.DataFrame(ck); CK.to_csv(f'{O}/07_outlier_kinase_paper_checks.tsv', sep='\t', index=False); print(CK.to_string())
# heatmap of selected outlier features
sel = []
for ds, f in [('WP', 'ERBB2'), ('WP', 'CDK12'), ('WP', 'FGFR2'), ('WP', 'CDK4'), ('WP', 'CDK6')]:
    if f in datasets['WP'][0].index: sel.append(datasets['WP'][0].loc[f].rename(f'WP {f}'))
for ds, pref in [('PP', 'ERBB2_'), ('PP', 'CDK12_'), ('PP', 'FGFR2_'), ('PP', 'CSNK1D_'), ('PP', 'CSNK1E_'), ('YP', 'FGFR2_'), ('YP', 'ERBB2_')]:
    Z, lab_ = datasets[ds]
    for i in lab_[lab_.str.startswith(pref)].index: sel.append(Z.loc[i].rename(f'{ds} {lab_.loc[i]}'))
H = pd.DataFrame(sel)
H = H[sorted(H.columns, key=lambda l: (INT[l], l))]
plt.figure(figsize=(8, max(4, .2 * len(H))))
sns.heatmap(H, cmap='RdBu_r', center=0, vmin=-3, vmax=3, cbar_kws={'label': 'z-score across 14 lines'})
plt.yticks(fontsize=6); plt.title('Selected kinase outlier features (Fig. 6 analogue)', fontsize=9)
plt.tight_layout(); plt.savefig(f'{FIG}/13_outlier_kinases_heatmap.png', dpi=150); plt.close()
# CDK4/CDK6 YCCEL1 vs MKN28 (paper: P=1e-4, 2.14e-2)
for g in ['CDK4', 'CDK6']:
    if g in WPX.index:
        a = WPX.loc[g, [c for c in WPX.columns if line(c) == 'YCCEL1']]; b = WPX.loc[g, [c for c in WPX.columns if line(c) == 'MKN28']]
        t, p = stats.ttest_ind(a, b); summary[f'{g}_YCCEL1_vs_MKN28'] = {'log2FC': float(a.mean() - b.mean()), 'p_student': float(p)}

# =============== (4) kinase family abundance
fam = {}
WPlin = (2 ** WPX).mean(axis=1); fam['WP'] = WPlin[WPlin.index.isin(kinset)].groupby(lambda g: KIN[g]).sum()
PPlin = (2 ** PPX).mean(axis=1); pg_ = pp.gene.astype(str).str.upper(); m = pg_.isin(kinset).values
fam['PP'] = PPlin[m].groupby(pg_[m].map(KIN).values).sum()
YPlin = (2 ** YPX).mean(axis=1); yg = yp.g.astype(str); m = yg.isin(kinset).values
fam['YP'] = YPlin[m].groupby(yg[m].map(KIN).values).sum()
F = pd.DataFrame(fam).fillna(0); F = F / F.sum()
F.to_csv(f'{O}/07_kinase_family_abundance_fraction.tsv', sep='\t')
fig, axes = plt.subplots(1, 3, figsize=(15, 5))
for ax, ds in zip(axes, ['WP', 'PP', 'YP']):
    s = F[ds].sort_values(ascending=False); s2 = pd.concat([s.head(8), pd.Series({'other': s.iloc[8:].sum()})])
    ax.pie(s2, labels=[f'{i} {v*100:.0f}%' for i, v in s2.items()], textprops={'fontsize': 7}); ax.set_title(f'{ds}: kinase intensity by group/family')
plt.tight_layout(); plt.savefig(f'{FIG}/14_kinase_family_abundance.png', dpi=150); plt.close()
print(F.round(3).to_string())

# kinase-only WP matrix for the kinomic NMF (Fig. 8B route)
wk = wp[wp.g.isin(kinset)].drop(columns=['g'])
wk.to_csv(f'{TAB}/wp_published_kinases_log2.tsv.gz', sep='\t')
summary['WP_kinase_proteins_for_kinomic_NMF'] = int(len(wk))
json.dump(summary, open(f'{O}/07_summary.json', 'w'), indent=1, default=float)
print(json.dumps(summary, indent=1, default=float))
