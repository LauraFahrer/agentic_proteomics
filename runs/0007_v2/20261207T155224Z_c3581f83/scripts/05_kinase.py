"""Kinase analyses (paper: 'Kinase activity prediction'; Fig. 6A/B, 7A/D, 8A/B, S6A-C/G, S7A, S8A-C).

Self-implemented:
  * kinome mapping & kinase-group intensity shares (Manning classification shipped with PhosR 1.8)
  * outlier kinase detection (top 5 % of cell-line-level z-scores among kinase features)
  * INKA-like tyrosine-kinase activity scoring on YP (Beekhof et al. 2019 formula
    sqrt(kinase-centric x substrate-centric); substrate evidence restricted to PhosphoSitePlus,
    NetworKIN predictions and activation-loop weighting NOT available -> approximation)
  * PP kinase activity, 3 methods x 2 matrices (raw PP; PP normalised to protein): mean substrate
    fold difference, KSEA (Casado 2013 z-score), multilinear regression (ridge-stabilised least squares,
    approximating PhosMap's MLR); differential calling P<0.05 & |difference|>1 (log2 / score units)
  * kinome NMF (k=2) and 40-kinase signature
"""
import json
import sys
from multiprocessing import Pool
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats
from scipy.cluster.hierarchy import dendrogram, fcluster, linkage
from sklearn.metrics import adjusted_rand_score

sys.path.insert(0, str(Path(__file__).parent))
from common import *  # noqa

S3 = [f"{c}_R{i}" for c in CELL_LINES for i in (1, 2, 3)]
S2 = [f"{c}_R{i}" for c in CELL_LINES for i in (1, 2)]
out = {}
wpq = pd.read_csv(TAB / "wp_quantms_processed_log2.csv.gz", index_col=0)
wpp = pd.read_csv(TAB / "wp_published_log2.csv.gz", index_col=0)
pp = pd.read_csv(TAB / "pp_published_log2.csv.gz").drop_duplicates("site_id")
yp = pd.read_csv(TAB / "yp_published_log2.csv.gz").drop_duplicates("site_id")
for df in (wpq, wpp):
    df["gene1"] = df.gene.astype(str).str.split(";").str[0]
pp["gene1"] = pp.GeneSymbol.astype(str).str.split(";").str[0]
yp["gene1"] = yp.gene.astype(str)
kf = pd.read_csv(ANNOT / "kinase_classification_PhosR1.8.csv")
kin_group = dict(zip(kf.gene_symbol, kf.kinase_group))
kin_family = dict(zip(kf.gene_symbol, kf.kinase_family))
ks = pd.read_csv(ANNOT / "kinase_substrate_PSP_human_PhosR1.8.csv")
ks["site_id"] = ks.substrate_gene + "_" + ks.site
grp_int = {s: PUB_INT[line_of(s)] for s in S3 + S2}

# ===================================================================== Fig. 6A/B kinome composition
def group_share(df, cols, key):
    d = df[df.gene1.isin(kin_group)].copy()
    d["grp"] = d.gene1.map(key)
    lin = (2 ** d[cols].astype(float)).sum(1)
    share = lin.groupby(d.grp).sum()
    return d.gene1.nunique(), (100 * share / share.sum()).sort_values(ascending=False)


n_wp, sh_wp = group_share(wpq, S3, kin_group)
n_wpp, sh_wpp = group_share(wpp, S3, kin_group)
n_pp, sh_pp = group_share(pp, S3, kin_group)
n_yp, sh_yp_all = group_share(yp, S2, kin_family)
# paper's Fig. 6B shows only tyrosine-kinase families -> restrict to Manning group TK
_ypt = yp[yp.gene1.map(kin_group) == "TK"]
n_yp_tk, sh_yp = group_share(_ypt, S2, kin_family)
sh_yp_all.round(2).to_csv(TAB / "Fig6B_YP_all_kinase_family_intensity_share.csv")
out["kinases_mapped"] = {"WP_quantms": n_wp, "WP_published": n_wpp, "PP": n_pp, "YP": n_yp, "YP_tyrosine_kinases": n_yp_tk,
                         "paper": {"WP": 198, "PP": 193, "YP": 140}}
paper_inner = {"CMGC": 36.05, "Other": 33.02, "Atypical": 22.01, "STE": 4.36, "TK": 4.03, "AGC": 0.48, "TKL": 0.07, "CAMK": 0.04, "CK1": 1.4e-5}
paper_outer = {"Atypical": 23, "CMGC": 20, "CAMK": 20, "STE": 11, "Other": 8, "TK": 6, "AGC": 6, "CK1": 3, "TKL": 2}
paper_yp = {"FGFR": 32.97, "EPH": 32.89, "Src": 14.67, "EGFR": 8.79, "JakA": 3.83, "Met": 3.37, "InsR": 1.18, "DDR": 0.77, "Abl": 0.67, "Axl": 0.3}
comp = pd.DataFrame({"WP_quantms_%": sh_wp, "WP_published_%": sh_wpp, "PP_%": sh_pp,
                     "paper_inner_ring_%": pd.Series(paper_inner), "paper_outer_ring_%": pd.Series(paper_outer)}).fillna(0).round(2)
comp.to_csv(TAB / "Fig6A_kinase_group_intensity_share.csv")
yp_comp = pd.DataFrame({"YP_%": sh_yp, "paper_%": pd.Series(paper_yp)}).fillna(0).round(2).sort_values("YP_%", ascending=False)
yp_comp.to_csv(TAB / "Fig6B_YP_kinase_family_intensity_share.csv")
fig, axes = plt.subplots(1, 3, figsize=(16, 5))
for ax, s, t in [(axes[0], sh_wp, f"WP quantms ({n_wp} kinases)"), (axes[1], sh_pp, f"PP ({n_pp} kinases)"), (axes[2], sh_yp.head(10), f"YP, tyrosine-kinase families ({n_yp_tk} TKs)")]:
    ax.pie(s.values, labels=[f"{k}: {v:.1f}%" for k, v in s.items()], textprops={"fontsize": 7})
    ax.set_title(t)
fig.suptitle("Fig. 6A/B (reproduction): share of kinase intensity by Manning group (WP, PP) / family (YP)")
fig.tight_layout(); fig.savefig(FIG / "Fig6AB_kinome_composition.png", dpi=150); plt.close(fig)

# ===================================================================== outlier kinases (Fig. S6)
def line_means(df, cols, idcol):
    m = df.set_index(idcol)[cols].T.groupby(lambda s: line_of(s)).mean().T
    return m[CELL_LINES]


outl = {}
rows = []
for tag, df, cols, idcol in [("WP", wpq, S3, "gene1"), ("PP", pp, S3, "site_id"), ("YP", yp, S2, "site_id")]:
    d = df[df.gene1.isin(kin_group)]
    if tag == "WP":
        d = d.drop_duplicates("gene1")
    m = line_means(d, cols, idcol)
    z = m.sub(m.mean(1), axis=0).div(m.std(1), axis=0)
    thr = np.nanquantile(z.to_numpy(), 0.95)
    hits = z.stack()
    hits = hits[hits >= thr]
    gene = pd.Series(d.gene1.values, index=d[idcol].values)
    for (feat, line), val in hits.items():
        rows.append({"dataset": tag, "feature": feat, "kinase": gene[feat], "cell_line": line, "z": val})
    outl[tag] = set(gene[hits.index.get_level_values(0)])
ot = pd.DataFrame(rows)
ot.to_csv(TAB / "outlier_kinases_top5pct.csv", index=False)
out["outlier_kinases_n"] = {"WP": len(outl["WP"]), "PP": len(outl["PP"]), "YP": len(outl["YP"]),
                            "union": len(outl["WP"] | outl["PP"] | outl["YP"]), "paper_union": 124}


def zrank(df, cols, idcol, feat_pred, line):
    d = df[df[idcol].astype(str).str.match(feat_pred)] if isinstance(feat_pred, str) else df
    if len(d) == 0:
        return None
    m = line_means(d, cols, idcol)
    full = line_means(df, cols, idcol)
    res = []
    for f in m.index:
        row = full.loc[f]
        z = (row - row.mean()) / row.std()
        res.append({"feature": f, "top_line": z.idxmax(), "z_in_line": float(z[line]), "rank_of_line": int((row.rank(ascending=False))[line])})
    return res


checks = {
    "ERBB2 protein high in N87 (WP)": zrank(wpq.drop_duplicates("gene1"), S3, "gene1", r"^ERBB2$", "N87"),
    "CDK12 protein high in N87 (WP)": zrank(wpq.drop_duplicates("gene1"), S3, "gene1", r"^CDK12$", "N87"),
    "ERBB2 phosphosites high in N87 (PP)": zrank(pp, S3, "site_id", r"^ERBB2_", "N87"),
    "CDK12 phosphosites high in N87 (PP)": zrank(pp, S3, "site_id", r"^CDK12_", "N87"),
    "FGFR2 pY high in KatoIII (YP)": zrank(yp, S2, "site_id", r"^FGFR2_", "KatoIII"),
    "FGFR2 pS/T high in KatoIII (PP)": zrank(pp, S3, "site_id", r"^FGFR2_", "KatoIII"),
    "CSNK1D_S384 high in MKN28 (PP)": zrank(pp, S3, "site_id", r"^CSNK1D_S38[0-9]$", "MKN28"),
    "CSNK1E_S389 high in MKN28 (PP)": zrank(pp, S3, "site_id", r"^CSNK1E_S389$", "MKN28"),
}
out["outlier_checks"] = checks
cdk = {}
for g in ["CDK4", "CDK6"]:
    for tag, df in [("WP_quantms", wpq), ("WP_published", wpp)]:
        r = df[df.gene1 == g]
        if len(r):
            a = r[[f"YCCEL1_R{i}" for i in (1, 2, 3)]].iloc[0].astype(float)
            b = r[[f"MKN28_R{i}" for i in (1, 2, 3)]].iloc[0].astype(float)
            t = stats.ttest_ind(a, b)
            cdk[f"{g}_{tag}"] = {"log2FC_YCCEL1_vs_MKN28": float(a.mean() - b.mean()), "p": float(t.pvalue)}
out["S6G_CDK4_6_YCCEL1_vs_MKN28"] = cdk

# ===================================================================== INKA-like on YP (Fig. 7A/D, S7A)
tk = set(kf[kf.kinase_group == "TK"].gene_symbol)
lin_yp = 2 ** yp.set_index("site_id")[S2].astype(float)
gene_site = yp.set_index("site_id").gene1
ksub = ks[ks.site_id.isin(lin_yp.index)].groupby("kinase").site_id.apply(set).to_dict()
inka = {}
for k in sorted(tk):
    kc = lin_yp[gene_site == k].sum()
    subs = ksub.get(k, set())
    if (gene_site == k).sum() == 0 or len(subs) == 0:
        continue
    sc = lin_yp.loc[list(subs)].sum()
    inka[k] = np.sqrt(kc * sc)
inka = pd.DataFrame(inka).T[S2]
inka_rank = inka.rank(ascending=False)
top10 = (inka_rank <= 10).sum(1)
summ = pd.DataFrame({"n_samples_top10": top10, "mean_log2_INKA": np.log2(inka).mean(1)}).sort_values(["n_samples_top10", "mean_log2_INKA"], ascending=False)
summ.to_csv(TAB / "Fig7A_INKA_like_TK_summary.csv")
inka.to_csv(TAB / "INKA_like_scores_YP.csv")
out["inka_kinases_scored"] = int(len(inka))
out["inka_top_tier"] = summ.head(8).reset_index().rename(columns={"index": "kinase"}).to_dict("records")
out["inka_paper_tier"] = ["SRC", "ABL1", "EGFR", "EPHA2", "PTK2", "MET"]
fig7d_digitised = {"KatoIII": 30, "N87": 55, "Ocum1": 80, "TMK1": 120, "SNU719": 125, "AZ521": 130, "NCC24": 140, "YCC3": 143,
                   "SNU1750": 160, "YCCEL1": 165, "MKN28": 175, "AGS": 190, "SNU601": 215, "eAGS": 215}
if "SRC" in inka.index:
    src = inka.loc["SRC"].groupby(lambda s: line_of(s)).mean()
    rho = stats.spearmanr([src[c] for c in fig7d_digitised], list(fig7d_digitised.values()))
    out["fig7d_src_activity_spearman_vs_digitised_paper"] = {"rho": float(rho[0]), "p": float(rho[1]),
                                                              "reproduced_order_low_to_high": src.sort_values().index.tolist()}
fig, axes = plt.subplots(1, 2, figsize=(13, 4.8))
axes[0].scatter(summ.mean_log2_INKA, summ.n_samples_top10, color="k", s=12)
for k, r in summ.head(15).iterrows():
    axes[0].annotate(k, (r.mean_log2_INKA, r.n_samples_top10), fontsize=7, color="red" if k in ["SRC", "ABL1", "EGFR", "EPHA2", "PTK2", "MET"] else "k")
axes[0].set_xlabel("mean log2 INKA-like score"); axes[0].set_ylabel("# samples (of 28) in top-10")
axes[0].set_title("Fig. 7A (reproduction): INKA-like TK activity (YP); red = paper's top tier", fontsize=9)
if "SRC" in inka.index:
    order = src.sort_values().index
    axes[1].bar(range(len(order)), [src[c] for c in order], color=["#d62728" if PUB_INT[c] == "EMT" else "#1f3b73" for c in order])
    axes[1].set_xticks(range(len(order))); axes[1].set_xticklabels(order, rotation=90)
    axes[1].set_title(f"Fig. 7D (reproduction): SRC INKA-like score; Spearman vs paper rho={out['fig7d_src_activity_spearman_vs_digitised_paper']['rho']:.2f}", fontsize=9)
fig.tight_layout(); fig.savefig(FIG / "Fig7AD_INKA_like.png", dpi=150); plt.close(fig)

# ===================================================================== PP kinase activity: 3 methods x 2 matrices (Fig. 8A)
ppm = pp.set_index("site_id")[S3].astype(float)
# protein normalisation with cell-line mean protein abundance (quantms WP); sites without protein are dropped
wpm = wpq.drop_duplicates("gene1").set_index("gene1")[S3].T.groupby(lambda s: line_of(s)).mean().T
prot = pd.DataFrame({s: wpm[line_of(s)] for s in S3})
g_of = pp.set_index("site_id").gene1
has = g_of.isin(prot.index)
ppn = ppm[has.values] - prot.loc[g_of[has].values].to_numpy()
mats = {"raw": ppm, "protein_normalised": ppn}
ksets = ks.groupby("kinase").site_id.apply(set).to_dict()


def rel(M):
    return M.sub(M.mean(1), axis=0)


def act_meanfold(M):
    R = rel(M)
    return pd.DataFrame({k: R.loc[list(v & set(R.index))].mean() for k, v in ksets.items() if len(v & set(R.index)) >= 1}).T


def act_ksea(M):
    R = rel(M)
    mu, sd = R.mean(), R.std()
    res = {}
    for k, v in ksets.items():
        sub = list(v & set(R.index))
        if len(sub) >= 1:
            res[k] = (R.loc[sub].mean() - mu) * np.sqrt(len(sub)) / sd
    return pd.DataFrame(res).T


def act_mlr(M, lam=1.0):
    R = rel(M)
    kins = [k for k, v in ksets.items() if len(v & set(R.index)) >= 1]
    sites = sorted(set().union(*[ksets[k] & set(R.index) for k in kins]))
    A = np.zeros((len(sites), len(kins)))
    si = {s: i for i, s in enumerate(sites)}
    for j, k in enumerate(kins):
        for s in ksets[k] & set(R.index):
            A[si[s], j] = 1
    Y = R.loc[sites].to_numpy()
    coef = np.linalg.solve(A.T @ A + lam * np.eye(len(kins)), A.T @ Y)
    return pd.DataFrame(coef, index=kins, columns=R.columns)


grp = np.array([grp_int[s] for s in S3])
calls = []
nsub = {}
for mname, M in mats.items():
    present = set(M.index)
    for k, v in ksets.items():
        nsub[(mname, k)] = len(v & present)
    for meth, fn in [("mean_fold", act_meanfold), ("KSEA", act_ksea), ("MLR", act_mlr)]:
        A = fn(M)
        A.to_csv(TAB / f"kinase_activity_PP_{mname}_{meth}.csv.gz")
        e = A.loc[:, grp == "EMT"]
        m = A.loc[:, grp == "Metabolism"]
        t = stats.ttest_ind(e, m, axis=1)
        diff = e.mean(1) - m.mean(1)
        for k in A.index:
            call = ""
            if t.pvalue[A.index.get_loc(k)] < 0.05 and abs(diff[k]) > 1:
                call = "EMT" if diff[k] > 0 else "Metabolism"
            calls.append({"matrix": mname, "method": meth, "kinase": k, "n_substrates": nsub[(mname, k)],
                          "diff_EMT_minus_Met": diff[k], "p": t.pvalue[A.index.get_loc(k)], "call": call})
calls = pd.DataFrame(calls)
calls.to_csv(TAB / "Fig8A_kinase_activity_calls_all.csv", index=False)
tally = calls[calls.call != ""].groupby(["kinase", "call"]).size().unstack(fill_value=0)
for c in ["EMT", "Metabolism"]:
    if c not in tally:
        tally[c] = 0
tally = tally.sort_values(["EMT", "Metabolism"], ascending=False)
tally.to_csv(TAB / "Fig8A_kinase_assignment_tally.csv")
paper8a = {"EMT": {"MTOR": 5, "CDK7": 4, "LATS1": 4, "PIK3CB": 4, "PKN2": 4, "SRPK1": 4, "ULK1": 4, "AKT3": 3, "MARK2": 3, "PDGFRB": 3,
                   "PIK3CA": 3, "PRKACB": 3, "RIPK3": 3, "AKT1": 2, "CIT": 2, "CLK1": 2, "CLK2": 2, "IRAK1": 2, "MAPK1": 2, "MAPK3": 2,
                   "PAK1": 2, "ROCK1": 2, "ROCK2": 2, "RPS6KB1": 2, "STK17A": 2, "STK4": 1},
           "Metabolism": {"STK3": 4, "MKNK2": 4, "STK4": 3, "MAP2K2": 3, "EIF2AK1": 3, "MAP3K15": 2}}
cmp = []
for side, d in paper8a.items():
    for k, n in d.items():
        cmp.append({"paper_side": side, "kinase": k, "paper_assignments": n,
                    "reproduced_EMT": int(tally.loc[k, "EMT"]) if k in tally.index else 0,
                    "reproduced_Metabolism": int(tally.loc[k, "Metabolism"]) if k in tally.index else 0,
                    "n_PSP_substrates_in_PP_raw": nsub.get(("raw", k), 0)})
cmp = pd.DataFrame(cmp)
cmp.to_csv(TAB / "Fig8A_comparison_with_paper.csv", index=False)
out["fig8a"] = {"kinases_called_any": int(len(tally)),
                "paper_kinases_called_same_side": int(sum((r.paper_side == "EMT" and r.reproduced_EMT > 0) or (r.paper_side == "Metabolism" and r.reproduced_Metabolism > 0) for r in cmp.itertuples())),
                "paper_kinases_called_opposite_side": int(sum((r.paper_side == "EMT" and r.reproduced_Metabolism > 0) or (r.paper_side == "Metabolism" and r.reproduced_EMT > 0) for r in cmp.itertuples())),
                "paper_kinases_total": int(len(cmp)), "paper_kinases_without_PSP_substrates_in_PP": int((cmp.n_PSP_substrates_in_PP_raw == 0).sum())}
top = tally.head(30)
fig, ax = plt.subplots(figsize=(6, 0.25 * len(top) + 1.5))
ax.barh(range(len(top)), -top["EMT"], color="#d62728", label="EMT")
ax.barh(range(len(top)), top["Metabolism"], color="#1f3b73", label="Metabolism")
ax.set_yticks(range(len(top))); ax.set_yticklabels(top.index, fontsize=7); ax.invert_yaxis()
ax.axvline(0, color="k", lw=0.5); ax.set_xlabel("assigned times (of 6 matrices)"); ax.legend(fontsize=7)
ax.set_title("Fig. 8A (reproduction): differential kinase activity, PP", fontsize=9)
fig.tight_layout(); fig.savefig(FIG / "Fig8A_kinase_activity_tally.png", dpi=150); plt.close(fig)

# ===================================================================== kinome NMF + 40 DE kinases (Fig. 8B, S8B/C)
kin_wp = wpq[wpq.gene1.isin(kin_group)].drop_duplicates("gene1").set_index("gene1")[S3].astype(float)
with Pool(4) as pool:
    cc = {}
    for k in (2, 3):
        C, best, _ = nmf_consensus(kin_wp.to_numpy(), k, nrun=100, pool=pool)
        coph, Z = cophenetic_coef(C)
        cc[k] = (coph, fcluster(Z, k, "maxclust"))
lab2 = cc[2][1]
ref = np.array([1 if PUB_INT[line_of(s)] == "EMT" else 2 for s in S3])
out["kinome_NMF_k2"] = {"n_kinases": int(len(kin_wp)), "cophenetic_k2": cc[2][0], "cophenetic_k3": cc[3][0],
                        "ARI_vs_integrative": float(adjusted_rand_score(ref, lab2)),
                        "clusters_by_line": pd.Series(lab2, index=S3).groupby(lambda s: line_of(s)).agg(lambda x: "/".join(map(str, sorted(set(x))))).to_dict()}
lt = limma_contrast(kin_wp.to_numpy(), np.array([grp_int[s] for s in S3]), "EMT", "Metabolism")
lt.index = kin_wp.index
lt.sort_values("P.Value").to_csv(TAB / "kinases_WP_limma_EMT_vs_Met.csv")
top40 = lt.sort_values("P.Value").index[:40]
paper40 = ["BAZ1B", "STK24", "CASK", "KALRN", "STK39", "COQ8A", "RPS6KA3", "TAOK3", "MST1R", "ABR", "MAP2K3", "MAPK13", "MET", "EPHB2",
           "SRC", "GAK", "PAK1", "CAMK2D", "LYN", "CDK2", "CDK1", "CSNK2A1", "CDK7", "TGM2", "STK3", "BMP2K", "NRBP1", "STK4", "SCYL2",
           "BRD2", "CDK9", "YES1", "MAP3K7", "MAP3K20", "ILK", "BRD4", "PTK7", "CAMK1", "IGF1R"]
sub = kin_wp.loc[top40]
zs = sub.sub(sub.mean(1), axis=0).div(sub.std(1), axis=0)
Zc = linkage(zs.T.to_numpy(), "average", metric="correlation")
lab40 = fcluster(Zc, 2, "maxclust")
out["fig8b_40kinases"] = {"overlap_with_paper_list(39 legible)": int(len(set(top40) & set(paper40))),
                          "paper_list_present_in_WP_quantms": int(len(set(paper40) & set(kin_wp.index))),
                          "ARI_hclust_vs_integrative": float(adjusted_rand_score(ref, lab40)),
                          "note": "signature selected with the same labels it is then shown to separate (circular)"}
paper40_present = [k for k in paper40 if k in kin_wp.index]
p40 = lt.loc[paper40_present]
out["fig8b_paper_kinases_direction_in_quantms"] = {"higher_in_EMT": int((p40.logFC > 0).sum()), "higher_in_Met": int((p40.logFC < 0).sum()),
                                                   "adjP<0.05": int((p40["adj.P.Val"] < 0.05).sum())}
order = dendrogram(Zc, no_plot=True)["leaves"]
fig, ax = plt.subplots(figsize=(11, 7))
im = ax.imshow(zs.iloc[:, order].to_numpy(), cmap="cividis", vmin=-2, vmax=2, aspect="auto")
ax.set_yticks(range(40)); ax.set_yticklabels([g + (" *" if g in paper40 else "") for g in zs.index], fontsize=6)
ax.set_xticks(range(len(S3))); ax.set_xticklabels([S3[i] for i in order], rotation=90, fontsize=6)
for j, i in enumerate(order):
    ax.add_patch(plt.Rectangle((j - .5, -2.0), 1, 1.0, color="#d62728" if grp_int[S3[i]] == "EMT" else "#1f3b73", clip_on=False))
plt.colorbar(im, ax=ax, label="z-score")
ax.set_title("Fig. 8B (reproduction): top-40 differentially expressed kinases (WP quantms); * = also in paper's list", fontsize=9)
fig.tight_layout(); fig.savefig(FIG / "Fig8B_40_kinase_signature.png", dpi=150); plt.close(fig)

json.dump(out, open(TAB / "kinase_summary.json", "w"), indent=1, default=float)
print(json.dumps(out, indent=1, default=float))
