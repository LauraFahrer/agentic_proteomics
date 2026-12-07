"""Build the three analysis matrices and the data-processing QC (paper: 'Data processing', Fig. S1).

WP  (whole proteome): rebuilt INDEPENDENTLY from the quantms reanalysis of the raw DIA files
     (DIA-NN 2.5.1 PG.MaxLFQ, qpx pg view) -> q-value filter -> log2 -> quantile normalisation
     (self-implemented) -> completeness filter -> low-intensity random imputation (self-implemented
     approximation of Spectronaut 'global imputing').
     The authors' processed WP matrix (Table S3, Spectronaut 13) is loaded for comparison only and is
     also analysed in parallel as a 'published-input' arm so that method vs. input effects can be separated.
PP / YP: NOT part of the quantms dataset (quantms only reanalysed the 42 WP DIA runs).  The only
     available quantitative data are the authors' processed matrices in Table S3.  They are used as is
     (already quantile-normalised and imputed by the authors) - this is a documented limitation.
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pyarrow.parquet as pq

sys.path.insert(0, str(Path(__file__).parent))
from common import *  # noqa

rng = np.random.default_rng(SEED)
qc = {}

# ------------------------------------------------------------------ WP from quantms
pg = pq.read_table(DATA / "PXD048538.pg.parquet",
                   columns=["pg_accessions", "gg_names", "grouped_runs", "global_qvalue", "pg_qvalue",
                            "intensity", "is_decoy", "contaminant"]).to_pandas()
sdrf = pd.read_csv(DATA / "PXD048538.sdrf.tsv", sep="\t")
run2sample = {}
for _, r in sdrf.iterrows():
    run = r["comment[data file]"].replace(".raw", "")
    run2sample[run] = f"{canon_line(r['characteristics[cell line]'])}_R{int(r['characteristics[biological replicate]'])}"
pg["run"] = pg.grouped_runs.str[0]
pg["sample"] = pg.run.map(run2sample)
assert pg["sample"].notna().all()
pg["pgkey"] = pg.pg_accessions.apply(";".join)
pg["gene"] = pg.gg_names.apply(lambda x: ";".join(x) if x is not None and len(x) else "")
qc["quantms_pg_rows"] = int(len(pg))
filt = pg[(~pg.is_decoy) & (~pg.contaminant) & (pg.pg_qvalue <= 0.01) & (pg.global_qvalue <= 0.01) & (pg.intensity > 0)]
genes = filt.groupby("pgkey").gene.first()
raw = filt.pivot_table(index="pgkey", columns="sample", values="intensity", aggfunc="first")
samples = [f"{c}_R{i}" for c in CELL_LINES for i in (1, 2, 3)]
raw = raw[samples]
raw_log = np.log2(raw)
qc["wp_quantms_protein_groups_any_run"] = int(raw_log.shape[0])
qc["wp_quantms_ids_per_run"] = raw_log.notna().sum().describe().round(1).to_dict()
ids = raw_log.notna().sum()

# quantile normalisation (self-implemented, NaN tolerant)
qn = quantile_normalize(raw_log)
# completeness filter: valid in >= 2/3 of runs (assumption; paper does not state its filter)
nvalid = qn.notna().sum(1)
keep = nvalid >= int(np.ceil(2 / 3 * qn.shape[1]))
qn = qn[keep]
qc["wp_quantms_kept_after_2of3_filter"] = int(keep.sum())
qc["wp_quantms_missing_fraction_before_imputation"] = float(qn.isna().mean().mean())
# imputation: random draws from the low tail of the global distribution (approximates Spectronaut
# "global imputing": random sampling from the low-abundance signal distribution of the experiment)
allv = qn.to_numpy()[~np.isnan(qn.to_numpy())]
lo = np.quantile(allv, [0.01, 0.05])
imp = qn.copy()
mask = imp.isna().to_numpy()
draw = rng.uniform(lo[0], lo[1], size=mask.sum())
arr = imp.to_numpy().copy()
arr[mask] = draw
imp = pd.DataFrame(arr, index=qn.index, columns=qn.columns)
imp.insert(0, "gene", genes.reindex(imp.index).values)
imp.index.name = "protein_group"
imp.to_csv(TAB / "wp_quantms_processed_log2.csv.gz")
raw_log.insert(0, "gene", genes.reindex(raw_log.index).values)
raw_log.to_csv(TAB / "wp_quantms_unnormalised_log2_with_missing.csv.gz")

# ------------------------------------------------------------------ published matrices (Table S3)
xl = pd.ExcelFile(LIT / "supp/MOL2-18-1437-s005.xls")
wp = xl.parse("processed WP matrix")
wp = wp.rename(columns={c: canon_sample(c) for c in wp.columns[2:]})
wp = wp.rename(columns={"Protein Accessions": "protein_group", "Genes": "gene"}).set_index("protein_group")
wp = wp[["gene"] + samples]
wp.to_csv(TAB / "wp_published_log2.csv.gz")

pp = xl.parse("processed PP matrix")
pp = pp.rename(columns={c: canon_sample(c) for c in pp.columns[5:]})
pp["site_id"] = pp.GeneSymbol.astype(str) + "_" + pp.Residue.astype(str)
qc["pp_rows"] = int(len(pp))
qc["pp_duplicate_site_ids"] = int(pp.site_id.duplicated().sum())
pp = pp[["site_id", "GeneSymbol", "Residue", "UniprotID", "Sequence"] + samples]
pp.to_csv(TAB / "pp_published_log2.csv.gz", index=False)

yp = xl.parse("processed YP matrix")
ycols = [c for c in yp.columns[5:]]
yp = yp.rename(columns={c: canon_sample(c) for c in ycols})
ys = [f"{c}_R{i}" for c in CELL_LINES for i in (1, 2)]


def canonical_entry(prot_field, pos_field):
    """Pick the canonical (non-isoform) UniProt entry from MaxQuant 'Proteins' and its site position.
    FASTA headers in Table S3 have had spaces removed, so 'GN=SYMBOLPE=1SV=2' must be split on 'PE='."""
    import re
    prots = str(prot_field).split(";")
    poss = str(pos_field).split(";")
    best = None
    for p, q in zip(prots, poss):
        m = re.match(r"^(?:sp|tr)\|([^|]+)\|", p)
        g = re.search(r"GN=(.+?)(?=PE=\d|SV=\d|$)", p)
        if not m or not g:
            continue
        cand = (m.group(1), g.group(1), q)
        if best is None or ("-" in best[0] and "-" not in cand[0]):
            best = cand
    return best if best else ("", "", poss[0])


ent = [canonical_entry(a, b) for a, b in zip(yp["Proteins"], yp["Positions within proteins"])]
yp["uniprot"] = [e[0] for e in ent]
yp["gene"] = [e[1] for e in ent]
yp["position"] = [e[2] for e in ent]
yp["residue"] = yp["Sequence window"].astype(str).str.split(";").str[0].str[15]
qc["yp_unmapped_gene"] = int((yp.gene == "").sum())
yp["site_id"] = yp.gene + "_" + yp.residue + yp.position
qc["yp_rows"] = int(len(yp))
qc["yp_residue_counts"] = yp.residue.value_counts().to_dict()
qc["yp_duplicate_site_ids"] = int(yp.site_id.duplicated().sum())
yp = yp[["site_id", "gene", "uniprot", "residue", "position"] + ys]
yp.to_csv(TAB / "yp_published_log2.csv.gz", index=False)
for name, df, cols in [("wp_published", wp, samples), ("pp_published", pp, samples), ("yp_published", yp, ys)]:
    v = df[cols].to_numpy(float)
    qc[f"{name}_shape"] = list(v.shape)
    qc[f"{name}_nan"] = int(np.isnan(v).sum())

# ------------------------------------------------------------------ QC: replicate correlation (Fig. S1C)
def repcorr(df, cols):
    C = df[cols].astype(float).corr(method="pearson")
    within, between = [], []
    for i, a in enumerate(cols):
        for b in cols[i + 1:]:
            (within if line_of(a) == line_of(b) else between).append(C.loc[a, b])
    return C, np.array(within), np.array(between)


fig, axes = plt.subplots(1, 4, figsize=(22, 5.6))
for ax, (name, df, cols) in zip(axes, [("WP quantms (this work)", imp, samples), ("WP published", wp, samples),
                                         ("PP published", pp, samples), ("YP published", yp, ys)]):
    C, w, b = repcorr(df, cols)
    qc[f"repcorr_{name}"] = {"within_median": float(np.median(w)), "within_min": float(w.min()),
                             "between_median": float(np.median(b))}
    im = ax.imshow(C.to_numpy(), vmin=np.quantile(C.to_numpy(), 0.02), vmax=1, cmap="viridis")
    ax.set_xticks(range(len(cols)))
    ax.set_xticklabels(cols, rotation=90, fontsize=5)
    ax.set_yticks(range(len(cols)))
    ax.set_yticklabels(cols, fontsize=5)
    ax.set_title(f"{name}\nwithin-line r median {np.median(w):.3f} (min {w.min():.3f}); between {np.median(b):.3f}", fontsize=9)
    plt.colorbar(im, ax=ax, fraction=0.04)
fig.suptitle("Fig. S1C (reproduction): Pearson correlation between samples")
fig.tight_layout()
fig.savefig(FIG / "S1C_replicate_correlation.png", dpi=150)
plt.close(fig)

# ------------------------------------------------------------------ IDs per run (Fig. S1A-like)
fig, ax = plt.subplots(figsize=(12, 3.6))
ax.bar(range(len(samples)), ids[samples].values, color="#4C72B0")
ax.axhline(5677, color="k", ls="--", lw=1, label="published WP matrix (5677 protein groups)")
ax.set_xticks(range(len(samples)))
ax.set_xticklabels(samples, rotation=90, fontsize=7)
ax.set_ylabel("protein groups (q<=0.01)")
ax.set_title("WP identifications per run, quantms/DIA-NN reanalysis")
ax.legend(fontsize=8)
fig.tight_layout()
fig.savefig(FIG / "S1A_wp_ids_per_run_quantms.png", dpi=150)
plt.close(fig)

# ------------------------------------------------------------------ concordance quantms vs published
def first_acc(k):
    return {a.split("-")[0] for a in str(k).split(";")}


pub_idx = {}
for k in wp.index:
    for a in first_acc(k):
        pub_idx.setdefault(a, k)
pairs = []
for k in imp.index:
    hit = [pub_idx[a] for a in first_acc(k) if a in pub_idx]
    if hit:
        pairs.append((k, hit[0]))
pairs = pd.DataFrame(pairs, columns=["quantms", "published"]).drop_duplicates("published").drop_duplicates("quantms")
qc["wp_overlap_protein_groups"] = int(len(pairs))
qc["wp_published_only"] = int(len(wp) - len(pairs))
qc["wp_quantms_only"] = int(len(imp) - len(pairs))
A = imp.loc[pairs.quantms, samples].to_numpy(float)
B = wp.loc[pairs.published, samples].to_numpy(float)
per_sample = [np.corrcoef(A[:, j], B[:, j])[0, 1] for j in range(len(samples))]
# per-protein correlation of cell-line means (relative pattern across the panel)
Am = pd.DataFrame(A, columns=samples).T.groupby(lambda s: line_of(s)).mean().T.to_numpy()
Bm = pd.DataFrame(B, columns=samples).T.groupby(lambda s: line_of(s)).mean().T.to_numpy()
pp_r = np.array([stats.pearsonr(Am[i], Bm[i])[0] if Am[i].std() > 0 and Bm[i].std() > 0 else np.nan for i in range(len(Am))])
qc["wp_concordance_per_sample_r_median"] = float(np.median(per_sample))
qc["wp_concordance_per_protein_r_median"] = float(np.nanmedian(pp_r))
qc["wp_concordance_per_protein_r_gt_0.5_fraction"] = float(np.nanmean(pp_r > 0.5))
pd.DataFrame({"quantms": pairs.quantms.values, "published": pairs.published.values,
              "gene": wp.loc[pairs.published, "gene"].values, "r_cellline_means": pp_r}).to_csv(
    TAB / "wp_concordance_quantms_vs_published.csv.gz", index=False)
fig, axes = plt.subplots(1, 2, figsize=(10, 4))
axes[0].hexbin(B.mean(1), A.mean(1), gridsize=60, bins="log", cmap="Blues")
axes[0].set_xlabel("published (Spectronaut) mean log2")
axes[0].set_ylabel("quantms (DIA-NN) mean log2")
axes[0].set_title(f"{len(pairs)} shared protein groups; r={np.corrcoef(A.mean(1), B.mean(1))[0, 1]:.3f}")
axes[1].hist(pp_r[~np.isnan(pp_r)], bins=50, color="#55A868")
axes[1].set_xlabel("per-protein Pearson r across 14 cell-line means")
axes[1].set_title(f"median r = {np.nanmedian(pp_r):.3f}")
fig.tight_layout()
fig.savefig(FIG / "S1_wp_concordance_quantms_vs_published.png", dpi=150)
plt.close(fig)

import json
json.dump(qc, open(TAB / "qc_data_processing.json", "w"), indent=1, default=float)
print(json.dumps(qc, indent=1, default=float))
