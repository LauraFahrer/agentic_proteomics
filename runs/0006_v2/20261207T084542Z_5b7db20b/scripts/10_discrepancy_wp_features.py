#!/usr/bin/env python3
"""10 - Why do quantms-WP NMF subtypes differ from the published ones? Characterise the top-10% MAD feature sets
(overlap with the published matrix, missingness before imputation) and repeat the paper-setting NMF on
restricted feature spaces (handled by 02_nmf_subtyping.R calls listed in README)."""
import os, json
import numpy as np, pandas as pd
RUN = os.path.abspath(os.path.join(os.path.dirname(__file__), '..')); TAB = f'{RUN}/results/tables'
mad = lambda X: X.sub(X.mean(axis=1), axis=0).abs().mean(axis=1)
q = pd.read_csv(f'{TAB}/wp_quantms_log2_imputed_qnorm.tsv.gz', sep='\t', index_col=0)
raw = pd.read_csv(f'{TAB}/wp_quantms_log2_unimputed.tsv.gz', sep='\t', index_col=0).drop(columns='gene')
p = pd.read_csv(f'{TAB}/wp_published_log2.tsv.gz', sep='\t', index_col=0)
base = lambda a: a.split('-')[0]
pacc = {base(a) for pid in p.index for a in str(pid).split(';')}
inpub = pd.Series({i: any(base(a) in pacc for a in i.split(';')) for i in q.index})
mq = mad(q.drop(columns='gene')).sort_values(ascending=False); top = mq.index[:round(len(mq) * .1)]
miss = raw.isna().mean(axis=1)
out = {'quantms_top10_n': len(top), 'quantms_top10_in_published_matrix': int(inpub[top].sum()),
       'quantms_top10_median_missing_fraction_before_imputation': float(miss[top].median()),
       'quantms_top10_n_with_>=30%_missing': int((miss[top] >= .3).sum()),
       'all_quantms_median_missing_fraction': float(miss.median())}
mp = mad(p.drop(columns='gene')).sort_values(ascending=False); ptop = mp.index[:568]
pt_acc = {base(str(i).split(';')[0]) for i in ptop}
out['overlap_top10_quantms_vs_published_by_accession'] = int(sum(base(i.split(';')[0]) in pt_acc for i in top))
# restricted matrices for sensitivity NMF: (i) quantms proteins also present in published matrix, (ii) complete (no missing) in quantms
q[inpub.values].to_csv(f'{TAB}/wp_quantms_log2_imputed_qnorm_inPublished.tsv.gz', sep='\t')
q[(miss == 0).reindex(q.index).values].to_csv(f'{TAB}/wp_quantms_log2_complete_qnorm.tsv.gz', sep='\t')
out['n_inPublished'] = int(inpub.sum()); out['n_complete'] = int((miss == 0).sum())
json.dump(out, open(f'{TAB}/10_wp_feature_discrepancy.json', 'w'), indent=1); print(json.dumps(out, indent=1))
