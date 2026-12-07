"""Functional annotation (paper: 'Functional annotation'; Fig. 1B, 2B, 4B, 4D, 5B, S2C/D, S4C/D/G, S5D).

All statistics self-implemented (see common.py):
  * GO cellular-component landscape (MSigDB v7.1 C5 CC gene sets as GO annotation source)
  * GSEA (phenotype permutation, S2N, 1000 permutations; GSEA-desktop defaults; FDR < 0.25)
  * WGCNA-like co-expression modules (soft-threshold adjacency, unsigned TOM, average-linkage
    hierarchy, static tree cut + eigengene merging: SIMPLIFIED vs. dynamic tree cut)
  * one-way ANOVA / limma-style moderated t + GO BP over-representation (hypergeometric)
  * integrative differential analysis EMT vs Metabolism (|log2FC|>1, adj.P<0.05) + pathway ORA
  * PTM-SEA approximation: single-sample rank-based enrichment of PhosphoSitePlus kinase-substrate
    site sets (PTMsigDB itself was not accessible)
"""
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import squareform

sys.path.insert(0, str(Path(__file__).parent))
from common import *  # noqa

S3 = [f"{c}_R{i}" for c in CELL_LINES for i in (1, 2, 3)]
S2 = [f"{c}_R{i}" for c in CELL_LINES for i in (1, 2)]
out = {}

wpq = pd.read_csv(TAB / "wp_quantms_processed_log2.csv.gz", index_col=0)
wpp = pd.read_csv(TAB / "wp_published_log2.csv.gz", index_col=0)
pp = pd.read_csv(TAB / "pp_published_log2.csv.gz")
yp = pd.read_csv(TAB / "yp_published_log2.csv.gz")
for df in (wpq, wpp):
    df["gene1"] = df.gene.astype(str).str.split(";").str[0]
pp["gene1"] = pp.GeneSymbol.astype(str).str.split(";").str[0]
yp["gene1"] = yp.gene.astype(str)

H = gene_sets("H")
K = gene_sets("C2", "CP:KEGG")
BP = gene_sets("C5", "BP")
CC = gene_sets("C5", "CC")


def labels_from(file, cols):
    a = pd.read_csv(TAB / file).set_index("sample")
    return a.loc[cols, "cluster"].to_numpy()


def collapse_max(df, cols, gene_col="gene1"):
    """GSEA 'Max_probe' collapse: per sample maximum over features mapping to the same gene."""
    d = df[[gene_col] + cols].copy()
    d = d[d[gene_col].notna() & (d[gene_col] != "") & (d[gene_col] != "nan")]
    return d.groupby(gene_col)[cols].max()


# ===================================================================== Fig. 1B GO CC landscape
cc_map = {"Nucleus": "GO_NUCLEUS", "Nucleolus": "GO_NUCLEOLUS", "Mitochondrion": "GO_MITOCHONDRION",
          "Peroxisome": "GO_PEROXISOME", "Lysosome": "GO_LYSOSOME", "Extracellular exosome": "GO_EXTRACELLULAR_EXOSOME",
          "Centrosome": "GO_CENTROSOME", "Cytoskeleton": "GO_CYTOSKELETON", "Membrane": "GO_MEMBRANE",
          "Cytosol": "GO_CYTOSOL", "Golgi apparatus": "GO_GOLGI_APPARATUS", "Endoplasmic reticulum": "GO_ENDOPLASMIC_RETICULUM",
          "Ribosomes": "GO_RIBOSOME", "Extracellular matrix": "GO_EXTRACELLULAR_MATRIX"}
paper_cc = {"Nucleus": (2307, 2206), "Nucleolus": (493, 464), "Mitochondrion": (757, 476), "Peroxisome": (88, 64),
            "Lysosome": (229, 80), "Extracellular exosome": (1523, 1172), "Centrosome": (172, 231),
            "Cytoskeleton": (434, 512), "Membrane": (1785, 1627), "Cytosol": (1786, 1768), "Golgi apparatus": (581, 350),
            "Endoplasmic reticulum": (751, 15), "Ribosomes": (138, 99), "Extracellular matrix": (129, 100)}
wp_genes_q = set(g for x in wpq.gene.dropna() for g in str(x).split(";"))
wp_genes_p = set(g for x in wpp.gene.dropna() for g in str(x).split(";"))
pgenes = set(pp.gene1) | set(yp.gene1)
qg = {"Nucleus": "nucleus", "Nucleolus": "nucleolus", "Mitochondrion": "mitochondrion", "Peroxisome": "peroxisome",
      "Lysosome": "lysosome", "Extracellular exosome": "extracellular_exosome", "Centrosome": "centrosome",
      "Cytoskeleton": "cytoskeleton", "Membrane": "membrane", "Cytosol": "cytosol", "Golgi apparatus": "golgi",
      "Endoplasmic reticulum": "endoplasmic_reticulum", "Ribosomes": "ribosome", "Extracellular matrix": "extracellular_matrix"}
rows = []
for lab, term in cc_map.items():
    # GO annotation source: EBI QuickGO (term + descendants, human); MSigDB C5 lacks the large CC terms
    s = set(open(ANNOT / "quickgo" / f"{qg[lab]}.txt").read().split())
    rows.append({"compartment": lab, "GO_term": term + " (QuickGO, incl. descendants)", "WP_quantms": len(s & wp_genes_q), "WP_published_matrix": len(s & wp_genes_p),
                 "phosphoproteins_PP+YP": len(s & pgenes), "paper_WP": paper_cc[lab][0], "paper_phospho": paper_cc[lab][1]})
cc_df = pd.DataFrame(rows)
cc_df.to_csv(TAB / "Fig1B_GO_CC_distribution.csv", index=False)
out["GO_CC_spearman_WPquantms_vs_paper"] = float(stats.spearmanr(cc_df.WP_quantms, cc_df.paper_WP)[0])
out["GO_CC_spearman_phospho_vs_paper"] = float(stats.spearmanr(cc_df["phosphoproteins_PP+YP"], cc_df.paper_phospho)[0])
fig, ax = plt.subplots(figsize=(10, 4.5))
x = np.arange(len(cc_df)); w = 0.2
for i, (c, col) in enumerate([("paper_WP", "#999"), ("WP_quantms", "#4C72B0"), ("paper_phospho", "#e6a"), ("phosphoproteins_PP+YP", "#C44E52")]):
    ax.bar(x + (i - 1.5) * w, cc_df[c], w, label=c, color=col)
ax.set_xticks(x); ax.set_xticklabels(cc_df.compartment, rotation=45, ha="right")
ax.set_ylabel("proteins annotated"); ax.legend(fontsize=8)
ax.set_title("Fig. 1B (reproduction): GO cellular component annotation of quantified (phospho)proteins")
fig.tight_layout(); fig.savefig(FIG / "Fig1B_GO_CC_distribution.png", dpi=150); plt.close(fig)


# ===================================================================== GSEA
def run_gsea_one_vs_rest(Xg, labels, sets, tag, permutation="phenotype"):
    res = []
    tag = f"{tag}_{permutation}Perm"
    for c in sorted(set(labels)):
        lab = labels == c
        r = gsea(Xg.to_numpy(float), Xg.index.to_numpy(), lab, sets, nperm=1000, permutation=permutation)
        r.insert(0, "cluster", c)
        res.append(r)
        print(tag, "cluster", c, "sig(FDR<0.25, NES>0):", int(((r.FDR_q < 0.25) & (r.NES > 0)).sum()), flush=True)
    res = pd.concat(res)
    res.to_csv(TAB / f"gsea_{tag}.csv", index=False)
    return res


def gsea_heatmap(res, terms, title, fname, clusters):
    M = np.zeros((len(terms), len(clusters)))
    for i, t in enumerate(terms):
        for j, c in enumerate(clusters):
            r = res[(res.term == t) & (res.cluster == c)]
            if len(r) and r.NES.iloc[0] > 0:
                M[i, j] = -np.log10(max(r.FDR_q.iloc[0], 1e-3))
    fig, ax = plt.subplots(figsize=(1.6 + 0.6 * len(clusters), 0.32 * len(terms) + 1.2))
    im = ax.imshow(M, cmap="Reds", vmin=0, vmax=3, aspect="auto")
    for i in range(len(terms)):
        for j in range(len(clusters)):
            r = res[(res.term == terms[i]) & (res.cluster == clusters[j])]
            if len(r) and r.NES.iloc[0] > 0 and r.FDR_q.iloc[0] < 0.25:
                ax.text(j, i, "*", ha="center", va="center", fontsize=9)
    ax.set_yticks(range(len(terms))); ax.set_yticklabels([pretty_term(t) for t in terms], fontsize=7)
    ax.set_xticks(range(len(clusters))); ax.set_xticklabels([f"C{c}" for c in clusters])
    plt.colorbar(im, ax=ax, label="-log10 FDR q (positive NES)")
    ax.set_title(title, fontsize=8)
    fig.tight_layout(); fig.savefig(FIG / fname, dpi=150); plt.close(fig)


wp_lab_rep = labels_from("subtypes_WP_quantms_paper_setting.csv", S3)
wp_lab_pub = np.array([PUB_WP[line_of(s)] for s in S3])
WPg = collapse_max(wpq, S3)
HK = {**H, **K}
fig2b_terms = ["HALLMARK_COMPLEMENT", "HALLMARK_GLYCOLYSIS", "HALLMARK_UV_RESPONSE_UP", "HALLMARK_ALLOGRAFT_REJECTION",
               "HALLMARK_P53_PATHWAY", "HALLMARK_INTERFERON_ALPHA_RESPONSE", "HALLMARK_INTERFERON_GAMMA_RESPONSE",
               "HALLMARK_KRAS_SIGNALING_UP", "HALLMARK_PEROXISOME", "HALLMARK_XENOBIOTIC_METABOLISM",
               "HALLMARK_BILE_ACID_METABOLISM", "HALLMARK_ADIPOGENESIS", "HALLMARK_FATTY_ACID_METABOLISM",
               "HALLMARK_OXIDATIVE_PHOSPHORYLATION", "HALLMARK_APOPTOSIS", "HALLMARK_PI3K_AKT_MTOR_SIGNALING",
               "HALLMARK_MYC_TARGETS_V1", "HALLMARK_UV_RESPONSE_DN", "HALLMARK_MITOTIC_SPINDLE", "HALLMARK_TGF_BETA_SIGNALING",
               "HALLMARK_TNFA_SIGNALING_VIA_NFKB", "HALLMARK_HEDGEHOG_SIGNALING", "HALLMARK_E2F_TARGETS",
               "HALLMARK_G2M_CHECKPOINT", "HALLMARK_HYPOXIA", "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION",
               "HALLMARK_WNT_BETA_CATENIN_SIGNALING"]
paper_fig2b = {1: ["HALLMARK_APOPTOSIS", "HALLMARK_PI3K_AKT_MTOR_SIGNALING", "HALLMARK_MYC_TARGETS_V1", "HALLMARK_UV_RESPONSE_DN",
                   "HALLMARK_MITOTIC_SPINDLE", "HALLMARK_TGF_BETA_SIGNALING", "HALLMARK_TNFA_SIGNALING_VIA_NFKB",
                   "HALLMARK_HEDGEHOG_SIGNALING", "HALLMARK_E2F_TARGETS", "HALLMARK_G2M_CHECKPOINT", "HALLMARK_HYPOXIA",
                   "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION"],
               2: ["HALLMARK_HYPOXIA", "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION", "HALLMARK_WNT_BETA_CATENIN_SIGNALING"],
               3: ["HALLMARK_COMPLEMENT", "HALLMARK_GLYCOLYSIS", "HALLMARK_UV_RESPONSE_UP", "HALLMARK_ALLOGRAFT_REJECTION",
                   "HALLMARK_P53_PATHWAY", "HALLMARK_INTERFERON_GAMMA_RESPONSE", "HALLMARK_KRAS_SIGNALING_UP",
                   "HALLMARK_PEROXISOME", "HALLMARK_XENOBIOTIC_METABOLISM", "HALLMARK_BILE_ACID_METABOLISM",
                   "HALLMARK_ADIPOGENESIS", "HALLMARK_FATTY_ACID_METABOLISM", "HALLMARK_OXIDATIVE_PHOSPHORYLATION", "HALLMARK_APOPTOSIS"]}


def concordance_table(res, paper_terms, tag):
    rows = []
    for c, terms in paper_terms.items():
        for t in terms:
            r = res[(res.term == t) & (res.cluster == c)]
            nes = float(r.NES.iloc[0]) if len(r) else np.nan
            q = float(r.FDR_q.iloc[0]) if len(r) else np.nan
            rows.append({"analysis": tag, "cluster": c, "term": t, "NES": nes, "FDR_q": q,
                         "reproduced(NES>0 & FDR<0.25)": bool(nes > 0 and q < 0.25)})
    return pd.DataFrame(rows)


conc = []
for perm in ["phenotype", "gene_set"]:
    for tag, labs in [("WP_quantms_reproducedClusters", wp_lab_rep), ("WP_quantms_publishedClusters", wp_lab_pub)]:
        res = run_gsea_one_vs_rest(WPg, labs, HK, tag, perm)
        gsea_heatmap(res, fig2b_terms, f"Fig. 2B (reproduction) GSEA Hallmark, {tag}, {perm} permutation", f"Fig2B_GSEA_{tag}_{perm}Perm.png", [1, 2, 3])
        conc.append(concordance_table(res, paper_fig2b, f"{tag}_{perm}Perm"))
    WPpg = collapse_max(wpp, S3)
    res = run_gsea_one_vs_rest(WPpg, wp_lab_pub, HK, "WP_published_publishedClusters", perm)
    conc.append(concordance_table(res, paper_fig2b, f"WP_published_publishedClusters_{perm}Perm"))

    # PP GSEA (KEGG) - Fig. 4B
    pp_lab_rep = labels_from("subtypes_PP_published_paper_setting.csv", S3)
    PPg = collapse_max(pp, S3)
    paper_fig4b = {2: ["KEGG_NATURAL_KILLER_CELL_MEDIATED_CYTOTOXICITY", "KEGG_CALCIUM_SIGNALING_PATHWAY", "KEGG_FC_EPSILON_RI_SIGNALING_PATHWAY",
                       "KEGG_CHEMOKINE_SIGNALING_PATHWAY", "KEGG_FC_GAMMA_R_MEDIATED_PHAGOCYTOSIS", "KEGG_GAP_JUNCTION",
                       "KEGG_VEGF_SIGNALING_PATHWAY", "KEGG_LONG_TERM_POTENTIATION", "KEGG_REGULATION_OF_ACTIN_CYTOSKELETON",
                       "KEGG_GNRH_SIGNALING_PATHWAY", "KEGG_ENDOCYTOSIS"]}
    res = run_gsea_one_vs_rest(PPg, pp_lab_rep, K, "PP_published_reproducedClusters", perm)
    gsea_heatmap(res, paper_fig4b[2], f"Fig. 4B (reproduction) GSEA KEGG on PP (gene-collapsed), {perm} permutation", f"Fig4B_GSEA_PP_{perm}Perm.png", [1, 2])
    conc.append(concordance_table(res, paper_fig4b, f"PP_published_reproducedClusters_{perm}Perm"))
    # YP GSEA (KEGG) - Fig. 4D
    yp_lab_rep = labels_from("subtypes_YP_published_paper_setting.csv", S2)
    YPg = collapse_max(yp, S2)
    paper_fig4d = {1: ["KEGG_ANTIGEN_PROCESSING_AND_PRESENTATION"],
                   3: ["KEGG_JAK_STAT_SIGNALING_PATHWAY", "KEGG_CELL_ADHESION_MOLECULES_CAMS", "KEGG_GNRH_SIGNALING_PATHWAY",
                       "KEGG_FOCAL_ADHESION", "KEGG_FC_EPSILON_RI_SIGNALING_PATHWAY", "KEGG_ERBB_SIGNALING_PATHWAY",
                       "KEGG_T_CELL_RECEPTOR_SIGNALING_PATHWAY", "KEGG_INSULIN_SIGNALING_PATHWAY",
                       "KEGG_NATURAL_KILLER_CELL_MEDIATED_CYTOTOXICITY", "KEGG_CHEMOKINE_SIGNALING_PATHWAY"]}
    res = run_gsea_one_vs_rest(YPg, yp_lab_rep, K, "YP_published_reproducedClusters", perm)
    gsea_heatmap(res, paper_fig4d[1] + paper_fig4d[3], f"Fig. 4D (reproduction) GSEA KEGG on YP (gene-collapsed), {perm} permutation", f"Fig4D_GSEA_YP_{perm}Perm.png", [1, 2, 3])
    conc.append(concordance_table(res, paper_fig4d, f"YP_published_reproducedClusters_{perm}Perm"))
conc = pd.concat(conc)
conc.to_csv(TAB / "gsea_concordance_with_paper.csv", index=False)
out["gsea_concordance"] = conc.groupby("analysis")["reproduced(NES>0 & FDR<0.25)"].agg(["sum", "count"]).to_dict("index")


# ===================================================================== WGCNA-like modules
def wgcna_like(X, sample_traits, tag, min_module=30, merge_cut=0.25, max_features=None):
    """X: features x samples (DataFrame). Unsigned network, soft threshold chosen by scale-free fit R^2>=0.8."""
    if max_features is not None and len(X) > max_features:
        v = X.var(1).sort_values(ascending=False)
        X = X.loc[v.index[:max_features]]
    Z = X.to_numpy(float)
    Z = (Z - Z.mean(1, keepdims=True)) / Z.std(1, keepdims=True)
    cor = np.corrcoef(Z)
    np.fill_diagonal(cor, 1)
    fits = []
    for beta in [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 14, 16, 18, 20]:
        A = np.abs(cor) ** beta
        kk = A.sum(1) - 1
        hist, edges = np.histogram(kk, bins=10)
        mids = (edges[1:] + edges[:-1]) / 2
        ok = hist > 0
        r = stats.linregress(np.log10(mids[ok]), np.log10(hist[ok] / hist.sum()))
        fits.append((beta, -np.sign(r.slope) * r.rvalue ** 2, float(np.mean(kk))))
    chosen = next((b for b, r2, _ in fits if r2 >= 0.8), max(fits, key=lambda t: t[1])[0])
    A = np.abs(cor) ** chosen
    np.fill_diagonal(A, 0)
    kk = A.sum(1)
    L = A @ A
    TOM = (L + A) / (np.minimum.outer(kk, kk) + 1 - A)
    np.fill_diagonal(TOM, 1)
    D = 1 - TOM
    np.fill_diagonal(D, 0)
    Zl = linkage(squareform(D, checks=False), "average")
    # static cut at 99 % of the merge-height range (cf. cutreeDynamic default cutHeight), then
    # eigengene-based merging; SIMPLIFIED relative to the dynamic hybrid tree cut used by WGCNA
    hmin, hmax = Zl[:, 2].min(), Zl[:, 2].max()
    lab = fcluster(Zl, hmin + 0.99 * (hmax - hmin), "distance")
    cnt = pd.Series(lab).value_counts()
    lab = np.where(pd.Series(lab).map(cnt).to_numpy() >= min_module, lab, 0)

    def eigengenes(lab):
        me = {}
        for m in sorted(set(lab) - {0}):
            sub = Z[lab == m]
            u, s, vt = np.linalg.svd(sub - sub.mean(1, keepdims=True), full_matrices=False)
            e = vt[0]
            if np.corrcoef(e, sub.mean(0))[0, 1] < 0:
                e = -e
            me[m] = e
        return me
    # merge close modules (eigengene correlation > 1 - merge_cut)
    while True:
        me = eigengenes(lab)
        keys = list(me)
        if len(keys) < 2:
            break
        E = np.corrcoef(np.array([me[k] for k in keys]))
        np.fill_diagonal(E, -1)
        i, j = np.unravel_index(np.argmax(E), E.shape)
        if E[i, j] > 1 - merge_cut:
            lab = np.where(lab == keys[j], keys[i], lab)
        else:
            break
    me = eigengenes(lab)
    mods = sorted(me, key=lambda m: -np.sum(lab == m))
    names = {m: f"M{i+1}" for i, m in enumerate(mods)}
    names[0] = "grey"
    mod = pd.Series([names[x] for x in lab], index=X.index, name="module")
    traits = sample_traits
    rows = []
    for m in mods:
        for t in traits.columns:
            r, p = stats.pearsonr(me[m], traits[t].to_numpy(float))
            rows.append({"module": names[m], "size": int(np.sum(lab == m)), "trait": t, "r": r, "p": p})
    mt = pd.DataFrame(rows)
    return mod, mt, {"soft_power": int(chosen), "scale_free_fits": fits, "n_modules": len(mods),
                     "n_grey": int(np.sum(lab == 0))}


def module_go(mod, gene_of, universe, tag, sets=BP):
    rows = []
    for m in sorted(set(mod) - {"grey"}):
        genes = {gene_of[i] for i in mod.index[mod == m]}
        r = ora(genes, universe, sets, min_size=10, max_size=500)
        if len(r):
            r.insert(0, "module", m)
            rows.append(r.head(15))
    res = pd.concat(rows) if rows else pd.DataFrame()
    res.to_csv(TAB / f"wgcna_module_GO_BP_{tag}.csv", index=False)
    return res


traits = pd.DataFrame({f"WPcluster{c}": (wp_lab_rep == c).astype(int) for c in [1, 2, 3]}, index=S3)
Xw = wpq[S3]
mod, mt, info = wgcna_like(Xw, traits, "WP")
mt.to_csv(TAB / "wgcna_WP_module_trait.csv", index=False)
mod.to_csv(TAB / "wgcna_WP_modules.csv")
gene_of = wpq.gene1.to_dict()
go_mod = module_go(mod, gene_of, set(wpq.gene1), "WP")
out["wgcna_WP"] = {k: v for k, v in info.items() if k != "scale_free_fits"}
# PP modules
tr_pp = pd.DataFrame({f"PPcluster{c}": (pp_lab_rep == c).astype(int) for c in [1, 2]}, index=S3)
Xp = pp.set_index("site_id")[S3]
Xp = Xp[~Xp.index.duplicated()]
modp, mtp, infop = wgcna_like(Xp, tr_pp, "PP")
mtp.to_csv(TAB / "wgcna_PP_module_trait.csv", index=False)
gene_of_p = pp.drop_duplicates("site_id").set_index("site_id").gene1.to_dict()
module_go(modp, gene_of_p, set(pp.gene1), "PP")
out["wgcna_PP"] = {k: v for k, v in infop.items() if k != "scale_free_fits"}


def plot_mt(mt, fname, title):
    P = mt.pivot(index="module", columns="trait", values="r")
    Pp = mt.pivot(index="module", columns="trait", values="p")
    sizes = mt.drop_duplicates("module").set_index("module")["size"]
    fig, ax = plt.subplots(figsize=(1.2 * P.shape[1] + 2.5, 0.4 * P.shape[0] + 1.5))
    im = ax.imshow(P.to_numpy(), cmap="RdBu_r", vmin=-1, vmax=1, aspect="auto")
    for i in range(P.shape[0]):
        for j in range(P.shape[1]):
            ax.text(j, i, f"{P.iloc[i, j]:.2f}\n({Pp.iloc[i, j]:.0e})", ha="center", va="center", fontsize=6)
    ax.set_yticks(range(P.shape[0])); ax.set_yticklabels([f"{m} (n={sizes[m]})" for m in P.index], fontsize=7)
    ax.set_xticks(range(P.shape[1])); ax.set_xticklabels(P.columns, fontsize=8)
    plt.colorbar(im, ax=ax); ax.set_title(title, fontsize=9)
    fig.tight_layout(); fig.savefig(FIG / fname, dpi=150); plt.close(fig)


plot_mt(mt, "S2C_WGCNA_WP_module_trait.png", f"Fig. S2C (reproduction): WP modules (simplified WGCNA, power {info['soft_power']})")
plot_mt(mtp, "S4D_WGCNA_PP_module_trait.png", f"Fig. S4D (reproduction): PP modules (simplified WGCNA, power {infop['soft_power']})")


# ===================================================================== ANOVA + GO (Fig. S2D, S4G) and PP diff (S4C)
def anova_go(X, labels, gene_series, tag):
    groups = sorted(set(labels))
    F, P = stats.f_oneway(*[X[:, labels == g] for g in groups], axis=1)
    q = bh(P)
    means = np.array([X[:, labels == g].mean(1) for g in groups]).T
    top = np.array(groups)[means.argmax(1)]
    df = pd.DataFrame({"feature": gene_series.index, "gene": gene_series.values, "F": F, "p": P, "q": q, "highest_in": top})
    df.to_csv(TAB / f"anova_{tag}.csv.gz", index=False)
    rows = []
    universe = set(gene_series.dropna())
    for g in groups:
        hits = set(df[(df.q < 0.05) & (df.highest_in == g)].gene)
        r = ora(hits, universe, BP, min_size=10, max_size=500)
        if len(r):
            r.insert(0, "cluster", g)
            rows.append(r.head(30))
    res = pd.concat(rows)
    res.to_csv(TAB / f"anova_GO_BP_{tag}.csv", index=False)
    return df, res


_, go_wp = anova_go(wpq[S3].to_numpy(float), wp_lab_rep, wpq.gene1, "WP_quantms")
_, go_yp = anova_go(yp[S2].to_numpy(float), yp_lab_rep, yp.gene1, "YP")
checks = {
    "WP C2 'snRNA 3-end processing'": go_wp[(go_wp.cluster == 2) & go_wp.term.str.contains("SNRNA_3")],
    "WP C1 'negative regulation of response to DNA damage'": go_wp[(go_wp.cluster == 1) & go_wp.term.str.contains("NEGATIVE_REGULATION_OF_RESPONSE_TO_DNA_DAMAGE")],
    "YP C3 'MAPK cascade'": go_yp[(go_yp.cluster == 3) & go_yp.term.str.contains("MAPK_CASCADE")],
}
out["anova_go_checks"] = {k: (v[["term", "FDR"]].to_dict("records") if len(v) else "not in top-30 terms") for k, v in checks.items()}

# ===================================================================== integrative differential (Fig. 5B)
def diff_integrative(df, cols, feat_ids, genes, tag):
    grp = np.array([PUB_INT[line_of(s)] for s in cols])
    r = limma_contrast(df[cols].to_numpy(float), grp, "EMT", "Metabolism")
    r.insert(0, "feature", feat_ids)
    r.insert(1, "gene", genes)
    r["sig"] = np.where((r["adj.P.Val"] < 0.05) & (r.logFC > 1), "up_EMT",
                        np.where((r["adj.P.Val"] < 0.05) & (r.logFC < -1), "up_Metabolism", ""))
    r.to_csv(TAB / f"diff_integrative_EMT_vs_Metabolism_{tag}.csv.gz", index=False)
    return r


# integrative labels: reproduced (from WP_quantms integration) - used if it matches the paper
int_rep = pd.read_csv(TAB / "integrative_clusters_WP_quantms.csv")
out["integrative_labels_used"] = "published S1/S2 (identical to reproduced)" if (int_rep.integrative_cluster == int_rep.published).all() else "published S1/S2 (reproduced differs, see subtyping_summary.json)"
dwp = diff_integrative(wpq, S3, wpq.index, wpq.gene1.values, "WP_quantms")
dwpp = diff_integrative(wpp, S3, wpp.index, wpp.gene1.values, "WP_published")
dpp = diff_integrative(pp, S3, pp.site_id.values, pp.gene1.values, "PP")
dyp = diff_integrative(yp, S2, yp.site_id.values, yp.gene1.values, "YP")
out["integrative_diff_counts"] = {t: d.sig.value_counts().to_dict() for t, d in
                                  [("WP_quantms", dwp), ("WP_published", dwpp), ("PP", dpp), ("YP", dyp)]}
named = {"EMT_protein": ["AAMP", "CCN1", "CYR61", "LGALS1", "TGFBI", "STK3", "STK4", "PHLDB2"],
         "EMT_phospho": ["TGFB1I1", "CTNNB1", "YAP1", "ABL2", "APC", "PHLDB2"],
         "Met_protein": ["GLUL", "ALAD", "ACAA1", "ACAA2", "GCLC", "AK3", "ALDH3A1", "ACSL5", "AKR1A1"],
         "Met_phospho": ["G6PD", "GSTA2", "ALDH3A1", "ACSL5", "AKR1A1"]}
rows = []
for cat, gl in named.items():
    for g in gl:
        for tag, d in ([("WP_quantms", dwp), ("WP_published", dwpp)] if cat.endswith("protein") else [("PP", dpp), ("YP", dyp)]):
            sub = d[d.gene == g]
            if len(sub) == 0:
                rows.append({"claim": cat, "gene": g, "data": tag, "n_features": 0})
                continue
            b = sub.iloc[np.argmax(np.abs(sub.t.to_numpy()))]
            expected = "up_EMT" if cat.startswith("EMT") else "up_Metabolism"
            rows.append({"claim": cat, "gene": g, "data": tag, "n_features": len(sub), "best_feature": b.feature,
                         "logFC_EMT_vs_Met": b.logFC, "adj.P.Val": b["adj.P.Val"],
                         "n_sig_in_expected_direction": int((sub.sig == expected).sum()),
                         "consistent_direction": bool(np.sign(b.logFC) == (1 if expected == "up_EMT" else -1)),
                         "meets_paper_threshold": bool(b.sig == expected)})
named_df = pd.DataFrame(rows)
named_df.to_csv(TAB / "Fig5B_named_proteins_check.csv", index=False)
# pathway ORA of significant features (gene level) against Hallmark + KEGG
rows = []
for tag, d in [("WP_quantms", dwp), ("PP", dpp), ("YP", dyp)]:
    universe = set(d.gene.dropna())
    for direction in ["up_EMT", "up_Metabolism"]:
        r = ora(set(d[d.sig == direction].gene), universe, HK, min_size=10, max_size=500)
        if len(r):
            r.insert(0, "data", tag); r.insert(1, "direction", direction)
            rows.append(r)
ora_int = pd.concat(rows)
ora_int.to_csv(TAB / "Fig5B_integrative_pathway_ORA.csv", index=False)
fig5b_terms = {"up_EMT": ["HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION", "HALLMARK_WNT_BETA_CATENIN_SIGNALING", "HALLMARK_TGF_BETA_SIGNALING",
                          "HALLMARK_G2M_CHECKPOINT", "HALLMARK_HYPOXIA", "KEGG_WNT_SIGNALING_PATHWAY", "KEGG_TGF_BETA_SIGNALING_PATHWAY"],
               "up_Metabolism": ["KEGG_FATTY_ACID_METABOLISM", "KEGG_GLYCOLYSIS_GLUCONEOGENESIS", "KEGG_GLUTATHIONE_METABOLISM",
                                 "HALLMARK_KRAS_SIGNALING_UP", "HALLMARK_P53_PATHWAY", "KEGG_P53_SIGNALING_PATHWAY", "HALLMARK_APOPTOSIS",
                                 "KEGG_APOPTOSIS", "KEGG_TIGHT_JUNCTION", "HALLMARK_FATTY_ACID_METABOLISM", "HALLMARK_GLYCOLYSIS"]}
rows = []
for direction, terms in fig5b_terms.items():
    for t in terms:
        for tag in ["WP_quantms", "PP", "YP"]:
            r = ora_int[(ora_int.data == tag) & (ora_int.direction == direction) & (ora_int.term == t)]
            rows.append({"direction": direction, "term": t, "data": tag, "overlap": int(r.overlap.iloc[0]) if len(r) else 0,
                         "p": float(r.p.iloc[0]) if len(r) else np.nan, "FDR": float(r.FDR.iloc[0]) if len(r) else np.nan})
pd.DataFrame(rows).to_csv(TAB / "Fig5B_paper_terms_ORA_check.csv", index=False)

# ===================================================================== PTM-SEA approximation (Fig. S5D)
ks = pd.read_csv(ANNOT / "kinase_substrate_PSP_human_PhosR1.8.csv")
ks["site_id"] = ks.substrate_gene + "_" + ks.site
sets = ks.groupby("kinase").site_id.apply(set).to_dict()
Xs = pp.drop_duplicates("site_id").set_index("site_id")[S3]


def ssgsea_scores(X, sets, min_size=5, alpha=0.25):
    """single-sample GSEA (Barbie 2009 / ssGSEA2 'area under the running sum'), self-implemented."""
    idx = {g: i for i, g in enumerate(X.index)}
    names = [k for k, v in sets.items() if len([s for s in v if s in idx]) >= min_size]
    Hm = np.zeros((len(names), len(X)), bool)
    for i, k in enumerate(names):
        Hm[i, [idx[s] for s in sets[k] if s in idx]] = True
    out_s = np.zeros((len(names), X.shape[1]))
    Xv = X.to_numpy(float)
    for j in range(X.shape[1]):
        order = np.argsort(-Xv[:, j])
        ranks = (len(order) - np.arange(len(order))).astype(float)
        Hj = Hm[:, order]
        w = ranks ** alpha
        hit = Hj * w
        hit = hit / hit.sum(1, keepdims=True)
        miss = (~Hj) / (~Hj).sum(1, keepdims=True)
        out_s[:, j] = np.cumsum(hit - miss, axis=1).sum(1)
    return pd.DataFrame(out_s, index=names, columns=X.columns)


scores = ssgsea_scores(Xs, sets)
grp = np.array([PUB_INT[line_of(s)] for s in S3])
lt = limma_contrast(scores.to_numpy(), grp, "EMT", "Metabolism")
lt.insert(0, "kinase_set", scores.index)
lt["n_sites"] = [len(sets[k] & set(Xs.index)) for k in scores.index]
lt.sort_values("t", ascending=False).to_csv(TAB / "S5D_PTMSEA_approx_PSP_kinase_sets_EMT_vs_Met.csv", index=False)
out["ptmsea_cdk_sets"] = lt[lt.kinase_set.isin(["CDK1", "CDK2", "CDK4", "CDK5", "CDK6"])][["kinase_set", "n_sites", "logFC", "t", "adj.P.Val"]].to_dict("records")

json.dump(out, open(TAB / "functional_summary.json", "w"), indent=1, default=float)
print(json.dumps(out, indent=1, default=float))
