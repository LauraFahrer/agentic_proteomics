"""Reproduce the NMF-based subtyping (paper section 2.10 / 3.2-3.5), independently implemented.

- Feature selection: top x% of features by mean absolute deviation (MAD) across samples.
- NMF consensus clustering (100 random initialisations, scikit-learn), k = 2..5, cophenetic correlation.
- Input to NMF: rows centred, then split into positive/negative parts (non-negative representation).
  Sensitivity: un-centred log2 values (closest to feeding log intensities directly to NMF).
- Applied to quantms WP (primary), quantms PP (supplementary), and the published WP/PP matrices
  (Table S3) to separate pipeline effects from data effects.
- Integrative clustering: binary subtype-membership table -> resampled hierarchical consensus (500x), k=2.
"""
import json
import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import linkage, cophenet, fcluster
from scipy.spatial.distance import squareform
from sklearn.decomposition import NMF
from sklearn.metrics import adjusted_rand_score
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import warnings
warnings.filterwarnings("ignore")
from common import *

N_RUNS = 100


def mad_top(m, frac):
    mad = (m.sub(m.mean(axis=1), axis=0)).abs().mean(axis=1)
    n = max(int(round(len(m) * frac)), 10)
    return m.loc[mad.sort_values(ascending=False).index[:n]]


def to_nonneg(m, centred=True):
    if centred:
        c = m.sub(m.mean(axis=1), axis=0)
        return pd.concat([c.clip(lower=0), (-c).clip(lower=0)])
    return m - min(0, m.values.min())


def nmf_consensus(X, k, runs=N_RUNS, seed=0):
    n = X.shape[1]
    C = np.zeros((n, n))
    labels_all = []
    for r in range(runs):
        model = NMF(n_components=k, init="random", random_state=seed + r, max_iter=600, tol=1e-4)
        model.fit(X.values)
        H = model.components_
        lab = H.argmax(0)
        labels_all.append(lab)
        C += (lab[:, None] == lab[None, :])
    C /= runs
    D = 1 - C
    np.fill_diagonal(D, 0)
    Z = linkage(squareform(D, checks=False), "average")
    coph = cophenet(Z, squareform(D, checks=False))[0]
    cons = fcluster(Z, k, "maxclust")
    return C, coph, cons, Z


def cellline_majority(labels, samples):
    s = pd.Series(labels, index=samples)
    cl = s.groupby([x.split("_R")[0] for x in samples]).agg(lambda v: v.value_counts().index[0])
    return cl


def survey(name, m, fracs, ks, centred=True):
    rows = []
    best = None
    for f in fracs:
        sub = mad_top(m, f)
        X = to_nonneg(sub, centred)
        for k in ks:
            C, coph, cons, Z = nmf_consensus(X, k)
            cl = cellline_majority(cons, list(m.columns))
            ari = adjusted_rand_score([PUBLISHED_SUBTYPE[c] for c in cl.index], cl.values) if k == 2 else np.nan
            rows.append({"dataset": name, "centred": centred, "mad_frac": f, "n_features": len(sub), "k": k,
                         "cophenetic": coph, "ARI_vs_published_integrative(k=2)": ari,
                         "assignment": ";".join(f"{c}:{v}" for c, v in cl.items())})
            print(rows[-1], flush=True)
    return pd.DataFrame(rows)


def load():
    wp = pd.read_csv(TAB / "01_wp_log2_qn_imputed_valid70.tsv.gz", sep="\t", index_col=0).drop(columns=["anchor", "gene"])
    pp = pd.read_csv(TAB / "01_pp_site_log2_qn_imputed_valid70.tsv.gz", sep="\t", index_col=0).drop(columns=["gene"])
    pub_wp = pd.read_csv(TAB / "00_published_WP_matrix.tsv.gz", sep="\t")
    pub_wp = pub_wp.set_index("Protein Accessions").drop(columns=["Genes"])
    pub_wp.columns = [c.replace("YCCE1", "YCCEL1") for c in pub_wp.columns]
    pub_pp = pd.read_csv(TAB / "00_published_PP_matrix.tsv.gz", sep="\t")
    pub_pp.index = pub_pp.UniprotID.astype(str) + "_" + pub_pp.Residue.astype(str)
    pub_pp = pub_pp[[c for c in pub_pp.columns if "_r" in c or "_R" in c]]
    pub_pp.columns = [c.replace("_r", "_R") for c in pub_pp.columns]
    for d in (pub_wp, pub_pp):
        d.columns = [CELL_ALIASES.get(c.split("_R")[0], c.split("_R")[0]) + "_R" + c.split("_R")[1] for c in d.columns]
    pub_pp = pub_pp.groupby(level=0).mean()
    pub_wp = pub_wp.apply(pd.to_numeric, errors="coerce").dropna()
    pub_pp = pub_pp.apply(pd.to_numeric, errors="coerce").dropna()
    if pub_wp.values.max() > 100:
        pub_wp = np.log2(pub_wp)
    if pub_pp.values.max() > 100:
        pub_pp = np.log2(pub_pp)
    return wp, pp, pub_wp[ordered_samples(list(pub_wp.columns))], pub_pp[ordered_samples(list(pub_pp.columns))]


if __name__ == "__main__":
    wp, pp, pub_wp, pub_pp = load()
    print("matrices", wp.shape, pp.shape, pub_wp.shape, pub_pp.shape)
    fracs = [0.1, 0.2, 0.3, 0.5]
    ks = [2, 3, 4, 5]
    res = pd.concat([
        survey("WP_quantms", wp, fracs, ks),
        survey("WP_published", pub_wp, fracs, ks),
        survey("PP_quantms", pp, fracs, ks),
        survey("PP_published", pub_pp, fracs, ks),
        survey("WP_quantms", wp, [0.1], [2, 3], centred=False),
        survey("WP_published", pub_wp, [0.1], [2, 3], centred=False),
    ])
    res.to_csv(TAB / "02_nmf_survey.tsv", sep="\t", index=False)

    # paper settings: WP top10% k=3 ; PP top20% k=2
    settings = {"WP_quantms": (wp, 0.1, 3), "WP_published": (pub_wp, 0.1, 3),
                "PP_quantms": (pp, 0.2, 2), "PP_published": (pub_pp, 0.2, 2)}
    assign = {}
    fig, axes = plt.subplots(1, 4, figsize=(24, 6))
    for ax, (nm, (m, f, k)) in zip(axes, settings.items()):
        C, coph, cons, Z = nmf_consensus(to_nonneg(mad_top(m, f)), k)
        from scipy.cluster.hierarchy import leaves_list
        o = leaves_list(Z)
        ax.imshow(C[np.ix_(o, o)], cmap="RdBu_r", vmin=0, vmax=1)
        lab = np.array(m.columns)[o]
        ax.set_xticks(range(len(o))); ax.set_xticklabels(lab, rotation=90, fontsize=5)
        ax.set_yticks(range(len(o))); ax.set_yticklabels(lab, fontsize=5)
        ax.set_title(f"{nm}: top {int(f*100)}% MAD, k={k}, coph={coph:.3f}")
        assign[nm] = cellline_majority(cons, list(m.columns))
    plt.tight_layout(); plt.savefig(FIG / "03_nmf_consensus_paper_settings.png", dpi=150); plt.close()

    A = pd.DataFrame(assign)
    A["published_integrative"] = pd.Series(PUBLISHED_SUBTYPE)
    A = A.loc[CELL_LINES]

    # integrative clustering of binary table (WP k=3 + PP k=2), separately for quantms and published inputs
    rng = np.random.default_rng(7)
    integ = {}
    for tag, cols in [("quantms", ["WP_quantms", "PP_quantms"]), ("published_inputs", ["WP_published", "PP_published"])]:
        B = pd.get_dummies(A[cols].astype(str)).astype(float).T  # subtypes x cell lines
        n = B.shape[1]
        Cm = np.zeros((n, n)); cnt = np.zeros((n, n))
        for it in range(500):
            idx = rng.choice(n, int(0.8 * n), replace=False)
            sub = B.iloc[:, idx]
            Z = linkage(sub.T.values, "average", metric="jaccard")
            lab = fcluster(Z, 2, "maxclust")
            same = (lab[:, None] == lab[None, :]).astype(float)
            Cm[np.ix_(idx, idx)] += same; cnt[np.ix_(idx, idx)] += 1
        Cm = Cm / np.maximum(cnt, 1)
        D = 1 - Cm; np.fill_diagonal(D, 0)
        lab = fcluster(linkage(squareform(D, checks=False), "average"), 2, "maxclust")
        s = pd.Series(lab, index=B.columns)
        # name clusters by majority overlap with published EMT
        emt_cluster = s[[c for c in s.index if PUBLISHED_SUBTYPE[c] == "EMT"]].value_counts().index[0]
        integ[tag] = s.map(lambda v: "EMT" if v == emt_cluster else "Metabolism")
    for t, s in integ.items():
        A[f"integrative_{t}"] = s
    summary = {}
    for col in A.columns:
        if col == "published_integrative":
            continue
        k = A[col].nunique()
        if k == 2:
            summary[col] = {"ARI_vs_published": adjusted_rand_score(A.published_integrative, A[col])}
        else:
            # map: do 3 WP clusters collapse onto the 2 published integrative groups?
            ct = pd.crosstab(A[col], A.published_integrative)
            purity = ct.max(axis=1).sum() / ct.values.sum()
            summary[col] = {"purity_vs_published_integrative": purity, "crosstab": ct.to_dict()}
    A.to_csv(TAB / "02_subtype_assignments.tsv", sep="\t")
    json.dump(summary, open(TAB / "02_subtype_concordance.json", "w"), indent=1, default=str)
    print(A.to_string()); print(json.dumps(summary, indent=1, default=str))
