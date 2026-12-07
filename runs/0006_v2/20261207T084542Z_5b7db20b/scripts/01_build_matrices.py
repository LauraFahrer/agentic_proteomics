#!/usr/bin/env python3
"""
01 - Build analysis matrices.

(a) WP matrix from the quantms reanalysis (PXD048538 / e60b9e9aa4c8; DIA-NN PG.MaxLFQ, QPX pg view).
    Workflow mirrors the publication's Methods 2.8/2.9 as closely as possible:
      - protein groups with q-value > 0.01 excluded (run-level pg_qvalue and global_qvalue)
      - decoys / contaminants removed
      - log2 transform
      - missing value imputation  (paper: Spectronaut built-in imputation -> APPROXIMATION here:
        per-sample random draw from a down-shifted normal, Perseus-style width 0.3, shift 1.8 SD;
        Spectronaut v13 'global imputing' draws from the low-abundance tail of each run, closest public analogue)
      - quantile normalisation (preprocessCore-equivalent, ties averaged)
      - batch effect: proBatch was used only "if present"; no batch annotation is available in the
        SDRF, so batch structure is only assessed (PCA / correlation), not corrected.
(b) Published processed matrices (Table S3; WP, PP, YP) are parsed into tidy TSVs so that the
    downstream workflow can be run on (i) the published input (method reproduction) and
    (ii) the quantms re-quantified WP (data re-processing reproduction).
"""
import sys, os, re, json
import numpy as np, pandas as pd

RUN = os.path.abspath(os.path.join(os.path.dirname(__file__), '..'))
DC = f'{RUN}/data_cache'
TAB = f'{RUN}/results/tables'
os.makedirs(TAB, exist_ok=True)
rng = np.random.default_rng(20261207)

CANON = {'YCCE1': 'YCCEL1', 'TMK': 'TMK1', 'M28': 'MKN28', 'Ocum': 'Ocum1'}
def canon_line(x):
    return CANON.get(x, x)

# ---------------------------------------------------------------- (a) quantms WP
pg = pd.read_parquet(f'{DC}/quantms/PXD048538.pg.parquet',
                     columns=['pg_accessions', 'gg_names', 'anchor_protein', 'grouped_runs', 'global_qvalue',
                              'pg_qvalue', 'intensity', 'is_decoy', 'contaminant'])
n0 = len(pg)
pg['run'] = pg.grouped_runs.map(lambda r: r[0])
pg['protein'] = pg.pg_accessions.map(lambda a: ';'.join(a))
pg['gene'] = pg.gg_names.map(lambda a: ';'.join(a) if a is not None else '')
stats = {'pg_rows_total': int(n0)}
pg = pg[~pg.is_decoy & ~pg.contaminant]
stats['pg_rows_after_decoy_contaminant'] = int(len(pg))
pg = pg[(pg.pg_qvalue <= 0.01) & (pg.global_qvalue <= 0.01) & (pg.intensity > 0)]
stats['pg_rows_after_q001'] = int(len(pg))
dup = pg.duplicated(['protein', 'run']).sum()
stats['duplicated_protein_run_rows'] = int(dup)
wide = pg.pivot_table(index='protein', columns='run', values='intensity', aggfunc='max')
genes = pg.drop_duplicates('protein').set_index('protein').gene.reindex(wide.index)

def run2sample(r):
    m = re.match(r'Gastric_WP_DIA_(.+)_R(\d)$', r)
    return f'{canon_line(m.group(1))}_r{m.group(2)}'
wide.columns = [run2sample(c) for c in wide.columns]
wide = wide[sorted(wide.columns, key=lambda s: (s.split('_r')[0].lower(), s))]
stats['proteins_identified_any_run'] = int(wide.shape[0])
stats['ids_per_run'] = wide.notna().sum().to_dict()
log2 = np.log2(wide)
log2.insert(0, 'gene', genes)
log2.to_csv(f'{TAB}/wp_quantms_log2_unimputed.tsv.gz', sep='\t')

X = log2.drop(columns='gene').astype('float64')

def impute_downshift(M, width=0.3, shift=1.8):
    M = M.copy()
    for c in M.columns:
        v = M[c]; mu, sd = v.mean(), v.std()
        na = v.isna()
        M.loc[na, c] = rng.normal(mu - shift * sd, width * sd, na.sum())
    return M

def quantile_normalize(M):
    # preprocessCore::normalize.quantiles equivalent for complete matrices (ties get mean rank value)
    A = M.values
    srt = np.sort(A, axis=0)
    mean_q = srt.mean(axis=1)
    out = np.empty_like(A)
    for j in range(A.shape[1]):
        r = pd.Series(A[:, j]).rank(method='average').values
        out[:, j] = np.interp(r, np.arange(1, len(mean_q) + 1), mean_q)
    return pd.DataFrame(out, index=M.index, columns=M.columns)

# Primary ("faithful"): keep every protein group passing q<=0.01 in >=1 run (Spectronaut default
# keeps proteins identified in any run and imputes the rest)
Xi = impute_downshift(X)
Xq = quantile_normalize(Xi)
Xq.insert(0, 'gene', genes)
Xq.to_csv(f'{TAB}/wp_quantms_log2_imputed_qnorm.tsv.gz', sep='\t')
stats['wp_quantms_primary_rows'] = int(Xq.shape[0])
stats['wp_quantms_missing_fraction_before_imputation'] = float(X.isna().values.mean())

# Sensitivity variant: proteins with >=70% valid values overall
keep = X.notna().mean(axis=1) >= 0.7
Xs = quantile_normalize(impute_downshift(X[keep]))
Xs.insert(0, 'gene', genes[keep])
Xs.to_csv(f'{TAB}/wp_quantms_log2_imputed_qnorm_valid70.tsv.gz', sep='\t')
stats['wp_quantms_valid70_rows'] = int(Xs.shape[0])

# ---------------------------------------------------------------- (b) published Table S3
xls = f'{DC}/paper/supp/MOL2-18-1437-s005.xls'
S3 = pd.read_excel(xls, sheet_name=None)
wp = S3['processed WP matrix']
wp.columns = [str(c) for c in wp.columns]
smp = [c for c in wp.columns if re.search(r'_R\d$', c)]
wpm = wp.set_index('Protein Accessions')[['Genes'] + smp].rename(columns={'Genes': 'gene'})
wpm.columns = ['gene'] + [f"{canon_line(c.rsplit('_', 1)[0])}_r{c[-1]}" for c in smp]
wpm.to_csv(f'{TAB}/wp_published_log2.tsv.gz', sep='\t')

pp = S3['processed PP matrix']
smp = [c for c in pp.columns if re.search(r'_r\d$', str(c))]
pp['site_id'] = pp.GeneSymbol.astype(str) + '_' + pp.Residue.astype(str)
# duplicated site ids (multiple isoforms/peptides) -> make unique
pp['site_id'] = pp.site_id + pp.groupby('site_id').cumcount().map(lambda i: '' if i == 0 else f'.{i}')
ppm = pp.set_index('site_id')[['GeneSymbol', 'Residue', 'UniprotID', 'Sequence'] + smp]
ppm.columns = ['gene', 'residue', 'uniprot', 'sequence'] + [f"{canon_line(c.rsplit('_', 1)[0])}_r{c[-1]}" for c in smp]
ppm.to_csv(f'{TAB}/pp_published_log2.tsv.gz', sep='\t')

yp = S3['processed YP matrix']
smp = [c for c in yp.columns if re.search(r'_R\d$', str(c))]
def yp_parse(row):
    prot = str(row['Protein'])
    m = re.match(r'(?:sp|tr)\|([^|]+)\|', prot)
    acc = m.group(1) if m else prot
    gm = re.search(r'GN=([A-Za-z0-9\-\.]+)', str(row.get('Fasta headers', '')))
    pos = str(row['Positions within proteins']).split(';')[0]
    return acc, pos
yp['uniprot'], yp['position'] = zip(*yp.apply(yp_parse, axis=1))
yp['seqwin'] = yp['Sequence window'].astype(str).str.split(';').str[0]
ypm = yp[['uniprot', 'position', 'seqwin', 'Protein'] + smp].copy()
ypm.columns = ['uniprot', 'position', 'seqwin', 'protein_header'] + [f"{canon_line(c.rsplit('_', 1)[0])}_r{c[-1]}" for c in smp]
ypm.index = [f'Y{i}' for i in range(len(ypm))]
ypm.to_csv(f'{TAB}/yp_published_log2.tsv.gz', sep='\t')

stats.update({'published_WP_rows': int(wpm.shape[0]), 'published_WP_samples': int(wpm.shape[1] - 1),
              'published_PP_rows': int(ppm.shape[0]), 'published_PP_samples': int(ppm.shape[1] - 4),
              'published_YP_rows': int(ypm.shape[0]), 'published_YP_samples': int(ypm.shape[1] - 4),
              'published_YP_missing': int(ypm.iloc[:, 4:].isna().sum().sum()),
              'published_PP_missing': int(ppm.iloc[:, 4:].isna().sum().sum()),
              'published_WP_missing': int(wpm.iloc[:, 1:].isna().sum().sum())})
json.dump(stats, open(f'{TAB}/01_matrix_stats.json', 'w'), indent=1)
print(json.dumps({k: v for k, v in stats.items() if k != 'ids_per_run'}, indent=1))
