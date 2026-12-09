"""Additional checks: quantms vs published WP concordance, pseudo-replication sensitivity,
CDK4/CDK6 YCCEL1 vs MKN28 (paper 3.6), FGFR2 phosphosites in KatoIII (unfiltered)."""
import json
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from common import *
from importlib import import_module
d3 = import_module("03_differential")

out = {}
wp = pd.read_csv(TAB / "01_wp_log2_qn_imputed_valid70.tsv.gz", sep="\t", index_col=0)
ann = wp[["anchor", "gene"]]; wp = wp.drop(columns=["anchor", "gene"])
pub = pd.read_csv(TAB / "00_published_WP_matrix.tsv.gz", sep="\t")
pub["anchor"] = pub["Protein Accessions"].str.split(";").str[0]
pub = pub.set_index("anchor").drop(columns=["Protein Accessions", "Genes"])
pub.columns = [CELL_ALIASES.get(c.split("_R")[0], c.split("_R")[0]) + "_R" + c.split("_R")[1] for c in pub.columns]
pub = pub.apply(pd.to_numeric, errors="coerce")
pub = pub.groupby(level=0).mean()
q = d3.cell_means(wp); q.index = ann.anchor.values; q = q.groupby(level=0).mean()
p = d3.cell_means(pub[ordered_samples(list(pub.columns))])
common = q.index.intersection(p.index)
out["WP_overlap"] = {"quantms_valid70": len(q), "published": len(p), "shared_anchor_accessions": len(common)}
r = [stats.spearmanr(q.loc[a], p.loc[a])[0] for a in common]
out["WP_per_protein_spearman_across_14_lines"] = {"median": float(np.nanmedian(r)), "frac>0.5": float(np.mean(np.array(r) > 0.5))}
# per-protein fold change agreement (EMT vs Metab)
lab = pd.Series(PUBLISHED_SUBTYPE)
rq, _ = d3.moderated_t(q.loc[common], lab); rp, _ = d3.moderated_t(p.loc[common], lab)
out["log2FC_EMT_vs_Metab_pearson_quantms_vs_published"] = float(np.corrcoef(rq.log2FC, rp.log2FC)[0, 1])
sq = set(rq.index[(rq.q < 0.05) & (rq.log2FC.abs() > 1)]); sp = set(rp.index[(rp.q < 0.05) & (rp.log2FC.abs() > 1)])
out["sig_overlap_cell_line_level"] = {"quantms": len(sq), "published": len(sp), "both": len(sq & sp)}
fig, ax = plt.subplots(1, 2, figsize=(11, 4.5))
ax[0].hist(r, bins=50, color="#4a6fa5"); ax[0].set_title(f"Per-protein Spearman, quantms vs published WP\n(cell-line means, n={len(common)} proteins)")
ax[1].scatter(rp.log2FC, rq.log2FC, s=3, alpha=.4, c="#444"); ax[1].set_xlabel("published matrix log2FC (EMT-Metab)"); ax[1].set_ylabel("quantms log2FC")
ax[1].set_title(f"EMT vs Metabolism log2FC, r={out['log2FC_EMT_vs_Metab_pearson_quantms_vs_published']:.2f}")
plt.tight_layout(); plt.savefig(FIG / "12_concordance_quantms_vs_published.png", dpi=150); plt.close()

# pseudo-replication sensitivity: treat the 3 replicates per line as independent samples
lab_rep = pd.Series({c: PUBLISHED_SUBTYPE[c.split("_R")[0]] for c in wp.columns})
rr, _ = d3.moderated_t(wp, lab_rep)
out["replicate_level_(pseudo-replicated)_sig_q05_fc1"] = int(((rr.q < 0.05) & (rr.log2FC.abs() > 1)).sum())
out["replicate_level_sig_q05"] = int((rr.q < 0.05).sum())

# CDK4 / CDK6: YCCEL1 vs MKN28 (paper: higher in YCCEL1, Student t)
g = ann.gene.fillna("")
for gene in ["CDK4", "CDK6"]:
    idx = g.index[g.str.split(";").apply(lambda x: gene in x)]
    if len(idx):
        v = wp.loc[idx[0]]
        a = v[[c for c in wp.columns if c.startswith("YCCEL1_")]]; b = v[[c for c in wp.columns if c.startswith("MKN28_")]]
        t, pv = stats.ttest_ind(a, b)
        out[f"{gene}_YCCEL1_minus_MKN28"] = {"log2diff": float(a.mean() - b.mean()), "t_test_p(n=3 vs 3 injections)": float(pv)}

# FGFR2 phosphosites (unfiltered PP matrix)
pr = pd.read_csv(TAB / "01_pp_site_log2_raw_all.tsv.gz", sep="\t", index_col=0)
f = pr[pr.gene == "FGFR2"]
cm = f.drop(columns=["gene"]).T.groupby([c.split("_R")[0] for c in f.columns[1:]]).mean().T
out["FGFR2_psites_cell_line_means(unfiltered)"] = {i: {k: round(v, 2) for k, v in row.dropna().items()} for i, row in cm.iterrows()}
cs = pr[pr.gene.isin(["CSNK1D", "CSNK1E"])]
cm2 = cs.drop(columns=["gene"]).T.groupby([c.split("_R")[0] for c in cs.columns[1:]]).mean().T
out["CSNK1D_E_psites_cell_line_means(unfiltered)"] = {i: {k: round(v, 2) for k, v in row.dropna().items()} for i, row in cm2.iterrows()}
json.dump(out, open(TAB / "05_extra_checks.json", "w"), indent=1)
print(json.dumps(out, indent=1))
