"""Build protein (WP) and phosphosite (PP) matrices from the quantms QPX files, plus QC.

WP: quantms PXD048538/e60b9e9aa4c8 (DIA-NN, protein-group LFQ = DIA-NN MaxLFQ), primary dataset.
PP: quantms PXD048538/41b03dd48c8b (DIA-NN rerun on Gastric_PP_DIA runs), supplementary.
Published matrices (Table S3, s005.xls) are loaded for concordance only.
"""
import json
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from common import *

stats = {}

# ---------------- WP -----------------
pg = pd.read_parquet(DATA / "PXD048538.pg.parquet",
                     columns=["pg_accessions", "gg_names", "anchor_protein", "grouped_runs", "global_qvalue",
                              "pg_qvalue", "intensity", "is_decoy", "contaminant", "peptide_counts"])
stats["wp_rows_raw"] = len(pg)
pg = pg[~pg.is_decoy & ~pg.contaminant.fillna(False)]
pg = pg[(pg.pg_qvalue <= 0.01) & (pg.global_qvalue <= 0.01) & pg.intensity.notna() & (pg.intensity > 0)]
pg["run"] = pg.grouped_runs.str[0]
pg["sample"] = pg.run.map(sample_name)
pg["pg"] = pg.pg_accessions.apply(lambda a: ";".join(a))
pg["gene"] = pg.gg_names.apply(lambda a: ";".join(a) if a is not None else "")
ann = pg.drop_duplicates("pg").set_index("pg")[["anchor_protein", "gene"]]
wp_raw = pg.pivot_table(index="pg", columns="sample", values="intensity", aggfunc="max")
wp_raw = wp_raw[ordered_samples(list(wp_raw.columns))]
wp_log = np.log2(wp_raw)
stats["wp_protein_groups_q01"] = int(wp_log.shape[0])
stats["wp_ids_per_run"] = wp_log.notna().sum().to_dict()

# per-cell-line detection (protein present in >=2 of 3 replicates)
cells = [c.split("_R")[0] for c in wp_log.columns]
det = wp_log.notna().T.groupby(cells).sum().T  # counts per cell line
detected = (det >= 2)[CELL_LINES]
detected.to_csv(TAB / "01_wp_detected_per_cell_line.tsv.gz", sep="\t")

# analysis matrix: >=70% valid values overall, quantile normalised, then low-value imputation
valid = wp_log.notna().mean(axis=1) >= 0.70
wp_f = wp_log[valid]
wp_qn = quantile_normalize(wp_f)
rng = np.random.default_rng(1)
imp = wp_qn.copy()
for c in imp.columns:  # Perseus-like down-shifted normal imputation (width 0.3, shift 1.8 SD)
    v = imp[c].dropna()
    m = imp[c].isna()
    imp.loc[m, c] = rng.normal(v.mean() - 1.8 * v.std(), 0.3 * v.std(), m.sum())
stats["wp_valid70"] = int(valid.sum())
stats["wp_missing_fraction_valid70_before_imputation"] = float(wp_qn.isna().mean().mean())
out = imp.copy()
out.insert(0, "gene", ann.loc[out.index, "gene"])
out.insert(0, "anchor", ann.loc[out.index, "anchor_protein"])
out.to_csv(TAB / "01_wp_log2_qn_imputed_valid70.tsv.gz", sep="\t")
wl = wp_log.copy()
wl.insert(0, "gene", ann.loc[wl.index, "gene"]); wl.insert(0, "anchor", ann.loc[wl.index, "anchor_protein"])
wl.to_csv(TAB / "01_wp_log2_raw_all.tsv.gz", sep="\t")

# ---------------- PP -----------------
cols = ["peptidoform", "run_file_name", "intensities", "anchor_protein", "unique", "pg_positions", "gg_names",
        "pg_global_qvalue", "is_decoy"]
ft = pq.read_table(DATA_PP / "PXD048538.feature.parquet", columns=cols).to_pandas()
stats["pp_features_raw"] = len(ft)
ft = ft[~ft.is_decoy & ft.peptidoform.str.contains("UNIMOD:21", regex=False)]
stats["pp_phospho_features"] = len(ft)
ft = ft[ft.unique.astype(bool)]
ft["intensity"] = ft.intensities.apply(lambda a: a[0]["intensity"] if a is not None and len(a) else np.nan)
ft = ft[ft.intensity > 0]


def sites(row):
    pos = row.pg_positions
    if pos is None or len(pos) == 0 or pos[0]["start"] is None:
        return []
    start = pos[0]["start"]
    acc = pos[0]["protein_accession"]
    out = []
    # parse peptidoform: residues followed by optional [UNIMOD:x]
    i, aa_idx = 0, 0
    s = row.peptidoform
    while i < len(s):
        ch = s[i]
        if ch == "[":
            j = s.index("]", i)
            if s[i + 1:j] == "UNIMOD:21" and aa_idx > 0:
                out.append(f"{acc}_{s[i - 1] if s[i-1] != ']' else '?'}{start + aa_idx - 1}")
            i = j + 1
            continue
        if ch.isalpha():
            aa_idx += 1
            last_aa = ch
        i += 1
    return out


# faster: correct residue letter by tracking the last amino acid
def sites2(row):
    pos = row.pg_positions
    if pos is None or len(pos) == 0 or pos[0]["start"] is None:
        return []
    start, acc = pos[0]["start"], pos[0]["protein_accession"]
    out, aa_idx, last = [], 0, ""
    s, i = row.peptidoform, 0
    while i < len(s):
        if s[i] == "[":
            j = s.index("]", i)
            if s[i + 1:j] == "UNIMOD:21" and aa_idx > 0:
                out.append(f"{acc}_{last}{start + aa_idx - 1}")
            i = j + 1
            continue
        if s[i].isalpha():
            aa_idx += 1
            last = s[i]
        i += 1
    return out


ft["sites"] = ft.apply(sites2, axis=1)
ft["gene"] = ft.gg_names.apply(lambda a: a[0] if a is not None and len(a) else "")
ft = ft[ft.sites.str.len() > 0]
ft["sample"] = ft.run_file_name.map(sample_name)
ex = ft[["sites", "sample", "intensity", "gene"]].explode("sites")
site_gene = ex.drop_duplicates("sites").set_index("sites")["gene"]
# phosphosite-centric matrix: sum precursor intensities of all phosphopeptides carrying the site (as in paper)
pp_raw = ex.groupby(["sites", "sample"]).intensity.sum().unstack()
pp_raw = pp_raw[ordered_samples(list(pp_raw.columns))]
pp_log = np.log2(pp_raw)
stats["pp_sites_non_STY_removed"] = int((~pd.Series(pp_log.index.str.split("_").str[1].str[0].isin(list("STY")))).sum())
pp_log = pp_log[pp_log.index.str.split("_").str[1].str[0].isin(list("STY"))]
stats["pp_sites"] = int(pp_log.shape[0])
stats["pp_sites_by_residue"] = pd.Series([s.split("_")[1][0] for s in pp_log.index]).value_counts().to_dict()
stats["pp_ids_per_run"] = pp_log.notna().sum().to_dict()
validp = pp_log.notna().mean(axis=1) >= 0.70
pp_qn = quantile_normalize(pp_log[validp])
impp = pp_qn.copy()
for c in impp.columns:
    v = impp[c].dropna(); m = impp[c].isna()
    impp.loc[m, c] = rng.normal(v.mean() - 1.8 * v.std(), 0.3 * v.std(), m.sum())
stats["pp_valid70"] = int(validp.sum())
o = impp.copy(); o.insert(0, "gene", site_gene.loc[o.index])
o.to_csv(TAB / "01_pp_site_log2_qn_imputed_valid70.tsv.gz", sep="\t")
o = pp_log.copy(); o.insert(0, "gene", site_gene.loc[o.index])
o.to_csv(TAB / "01_pp_site_log2_raw_all.tsv.gz", sep="\t")

# ---------------- published matrices (Table S3) -----------------
x = pd.ExcelFile(PAPER / "supp" / "MOL2-18-1437-s005.xls")
pub_wp = x.parse("processed WP matrix")
stats["published_wp_proteins"] = int(len(pub_wp))
pub_wp.to_csv(TAB / "00_published_WP_matrix.tsv.gz", sep="\t", index=False)
pub_pp = x.parse("processed PP matrix")
stats["published_pp_sites"] = int(len(pub_pp))
pub_pp.to_csv(TAB / "00_published_PP_matrix.tsv.gz", sep="\t", index=False)

# ---------------- QC figures -----------------
fig, ax = plt.subplots(1, 2, figsize=(13, 4))
ax[0].bar(range(wp_log.shape[1]), wp_log.notna().sum(), color="#4a6fa5")
ax[0].set_xticks(range(wp_log.shape[1])); ax[0].set_xticklabels(wp_log.columns, rotation=90, fontsize=6)
ax[0].set_title("WP protein groups per run (q<=0.01)"); ax[0].set_ylabel("count")
ax[1].bar(range(pp_log.shape[1]), pp_log.notna().sum(), color="#a5664a")
ax[1].set_xticks(range(pp_log.shape[1])); ax[1].set_xticklabels(pp_log.columns, rotation=90, fontsize=6)
ax[1].set_title("PP phosphosites per run (supplementary quantms version)")
plt.tight_layout(); plt.savefig(FIG / "01_qc_ids_per_run.png", dpi=150); plt.close()

fig, ax = plt.subplots(1, 2, figsize=(14, 6))
for a, m, t in [(ax[0], wp_qn, "WP"), (ax[1], pp_qn, "PP")]:
    c = m.corr()
    im = a.imshow(c, cmap="viridis", vmin=c.values.min(), vmax=1)
    a.set_xticks(range(len(c))); a.set_xticklabels(c.columns, rotation=90, fontsize=5)
    a.set_yticks(range(len(c))); a.set_yticklabels(c.columns, fontsize=5)
    a.set_title(f"{t} Pearson correlation (valid>=70%, QN, before imputation)")
    plt.colorbar(im, ax=a, fraction=0.04)
plt.tight_layout(); plt.savefig(FIG / "02_qc_correlation.png", dpi=150); plt.close()

# replicate correlation summary
rep = []
for name, m in [("WP", wp_qn), ("PP", pp_qn)]:
    c = m.corr()
    cl = [s.split("_R")[0] for s in c.columns]
    within = [c.iloc[i, j] for i in range(len(c)) for j in range(i + 1, len(c)) if cl[i] == cl[j]]
    between = [c.iloc[i, j] for i in range(len(c)) for j in range(i + 1, len(c)) if cl[i] != cl[j]]
    rep.append({"dataset": name, "within_cell_line_median_r": float(np.median(within)), "within_min_r": float(np.min(within)),
                "between_cell_line_median_r": float(np.median(between))})
stats["replicate_correlation"] = rep

json.dump(stats, open(TAB / "01_matrix_stats.json", "w"), indent=1, default=str)
print(json.dumps({k: v for k, v in stats.items() if "per_run" not in k}, indent=1, default=str))
