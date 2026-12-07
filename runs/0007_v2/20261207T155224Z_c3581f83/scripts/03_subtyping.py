"""Subtype identification (paper: 'Subtype identification'; Fig. 2A, 4A, 4C, 5A, S2A/B, S4A/B/E/F).

Self-implemented: MAD feature filter, Brunet NMF (100 random starts), consensus matrix, cophenetic
correlation, consensus silhouette, ConsensusClusterPlus-style integrative clustering (500 reps).
Model selection grid: top 10/20/30/50 % MAD (+100 % as used for YP) x k = 2..5.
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
from scipy.cluster.hierarchy import dendrogram, fcluster
from sklearn.metrics import adjusted_rand_score

sys.path.insert(0, str(Path(__file__).parent))
from common import *  # noqa

S3 = [f"{c}_R{i}" for c in CELL_LINES for i in (1, 2, 3)]
S2 = [f"{c}_R{i}" for c in CELL_LINES for i in (1, 2)]

datasets = {
    "WP_quantms": (pd.read_csv(TAB / "wp_quantms_processed_log2.csv.gz", index_col=0), S3),
    "WP_published": (pd.read_csv(TAB / "wp_published_log2.csv.gz", index_col=0), S3),
    "PP_published": (pd.read_csv(TAB / "pp_published_log2.csv.gz").set_index("site_id"), S3),
    "YP_published": (pd.read_csv(TAB / "yp_published_log2.csv.gz").set_index("site_id"), S2),
}
paper_setting = {"WP_quantms": (0.10, 3), "WP_published": (0.10, 3), "PP_published": (0.20, 2), "YP_published": (1.0, 3)}
mad_levels = {"WP_quantms": [0.1, 0.2, 0.3, 0.5], "WP_published": [0.1, 0.2, 0.3, 0.5],
              "PP_published": [0.1, 0.2, 0.3, 0.5], "YP_published": [0.1, 0.2, 0.3, 0.5, 1.0]}
KS = [2, 3, 4, 5]


def ref_labels(name, cols):
    if name.startswith("WP"):
        return np.array([PUB_WP[line_of(s)] for s in cols])
    if name.startswith("PP"):
        return np.array([PUB_PP[line_of(s)] for s in cols])
    return np.array([PUB_YP_SAMPLE[s] for s in cols])


def select(df, cols, frac):
    X = df[cols].astype(float)
    m = mad(X.to_numpy())
    n = int(round(frac * len(X)))
    idx = np.argsort(-m)[:n]
    return X.iloc[idx]


def order_labels(lab, ref):
    """relabel clusters to best match reference labels (for display/contingency only)."""
    from itertools import permutations
    u = sorted(set(lab))
    best, bestmap = -1, None
    refu = sorted(set(ref))
    for perm in permutations(range(1, max(len(u), len(refu)) + 1), len(u)):
        mp = dict(zip(u, perm))
        sc = np.sum(np.array([mp[x] for x in lab]) == ref)
        if sc > best:
            best, bestmap = sc, mp
    return np.array([bestmap[x] for x in lab])


def main():
    summary = {}
    grid_rows = []
    assignments = {}
    pool = Pool(4)
    for name, (df, cols) in datasets.items():
        X0 = df[cols].astype(float)
        assert np.nanmin(X0.to_numpy()) >= 0, name
        ref = ref_labels(name, cols)
        results = {}
        for frac in mad_levels[name]:
            Xs = select(df, cols, frac)
            for k in KS:
                C, best, labs = nmf_consensus(Xs.to_numpy(), k, nrun=100, pool=pool)
                coph, Z = cophenetic_coef(C)
                lab = fcluster(Z, k, "maxclust")
                sil = consensus_silhouette(C, lab)
                ari = adjusted_rand_score(ref, lab)
                results[(frac, k)] = (C, Z, lab, sil, Xs.shape[0], best)
                grid_rows.append({"dataset": name, "mad_top_fraction": frac, "n_features": Xs.shape[0], "k": k,
                                  "cophenetic": coph, "mean_silhouette": float(sil.mean()),
                                  "ARI_vs_published": ari})
                print(name, frac, k, Xs.shape[0], round(coph, 4), round(float(sil.mean()), 3), round(ari, 3), flush=True)
        g = pd.DataFrame([r for r in grid_rows if r["dataset"] == name])
        # 'most stable decomposition': highest cophenetic; ties broken by silhouette; k=2 excluded
        # only if the paper did not choose k=2 (report both)
        best_any = g.sort_values(["cophenetic", "mean_silhouette"], ascending=False).iloc[0]
        frac_p, k_p = paper_setting[name]
        C, Z, lab, sil, nfeat, bestfit = results[(frac_p, k_p)]
        lab_o = order_labels(lab, ref)
        H = bestfit[3]
        assignments[name] = pd.DataFrame({"sample": cols, "cluster": lab_o, "published_cluster": ref,
                                          "silhouette": sil, "bestfit_H_argmax": H.argmax(0) + 1})
        assignments[name].to_csv(TAB / f"subtypes_{name}_paper_setting.csv", index=False)
        ct = pd.crosstab(pd.Series([line_of(s) for s in cols], name="line"), pd.Series(lab_o, name="cluster"))
        summary[name] = {
            "paper_setting": {"mad_top_fraction": frac_p, "k": k_p, "n_features": int(nfeat),
                              "cophenetic": float(g[(g.mad_top_fraction == frac_p) & (g.k == k_p)].cophenetic.iloc[0]),
                              "mean_silhouette": float(sil.mean()),
                              "ARI_vs_published": float(adjusted_rand_score(ref, lab)),
                              "sample_agreement_after_relabel": float(np.mean(lab_o == ref))},
            "best_cophenetic_setting": {k: (float(v) if isinstance(v, (int, float, np.floating, np.integer)) else v)
                                        for k, v in best_any.to_dict().items()},
            "cluster_by_line": {l: ct.loc[l][ct.loc[l] > 0].to_dict() for l in ct.index},
        }
        # figure: consensus heatmap at the paper's setting
        order = dendrogram(Z, no_plot=True)["leaves"]
        fig = plt.figure(figsize=(9, 8.5))
        ax = fig.add_axes([0.2, 0.08, 0.62, 0.62])
        im = ax.imshow(C[np.ix_(order, order)], cmap="RdYlBu_r", vmin=0, vmax=1)
        ax.set_yticks(range(len(cols)))
        ax.set_yticklabels([cols[i] for i in order], fontsize=6)
        ax.set_xticks([])
        cmap = plt.get_cmap("tab10")
        for row, (vals, title) in enumerate([(lab_o, "reproduced"), (ref, "published"), (sil, "silhouette")]):
            axb = fig.add_axes([0.2, 0.71 + 0.025 * row, 0.62, 0.022])
            v = np.array(vals)[order]
            if title == "silhouette":
                axb.imshow(v[None, :], aspect="auto", cmap="Greens", vmin=0, vmax=1)
            else:
                axb.imshow(v[None, :], aspect="auto", cmap="tab10", vmin=0, vmax=9)
            axb.set_xticks([]); axb.set_yticks([0]); axb.set_yticklabels([title], fontsize=7)
        plt.colorbar(im, ax=ax, fraction=0.04, label="consensus")
        fig.suptitle(f"{name}: NMF consensus (top {int(frac_p*100)}% MAD, {nfeat} features, k={k_p}, 100 runs)\n"
                     f"cophenetic={summary[name]['paper_setting']['cophenetic']:.3f}, "
                     f"ARI vs published={summary[name]['paper_setting']['ARI_vs_published']:.2f}", fontsize=10)
        fig.savefig(FIG / f"{ {'WP_quantms':'Fig2A','WP_published':'Fig2A_pubinput','PP_published':'Fig4A','YP_published':'Fig4C'}[name]}_NMF_consensus_{name}.png", dpi=150)
        plt.close(fig)
    pool.close()
    grid = pd.DataFrame(grid_rows)
    grid.to_csv(TAB / "nmf_model_selection_grid.csv", index=False)
    fig, axes = plt.subplots(1, 4, figsize=(18, 3.8))
    for ax, name in zip(axes, datasets):
        g = grid[grid.dataset == name]
        for frac, gg in g.groupby("mad_top_fraction"):
            ax.plot(gg.k, gg.cophenetic, marker="o", label=f"top {int(frac*100)}% MAD")
        ax.set_title(name); ax.set_xlabel("k"); ax.set_ylabel("cophenetic"); ax.legend(fontsize=7)
    fig.suptitle("Fig. S2A/S4A/S4E (reproduction): cophenetic correlation across MAD filters and k")
    fig.tight_layout(); fig.savefig(FIG / "S2A_S4A_S4E_cophenetic_grid.png", dpi=150); plt.close(fig)

    # ---------------- integrative clustering (Fig. 5A) ----------------
    def integrate(wp_name):
        rows = {}
        for nm, prefix in [(wp_name, "WP"), ("PP_published", "PP"), ("YP_published", "YP")]:
            a = assignments[nm].set_index("sample")
            for c in sorted(a.cluster.unique()):
                rows[f"{prefix}subtype{c}"] = {s: int(a.cluster.get(s) == c) for s in S2}
        B = pd.DataFrame(rows).T[S2]
        C, lab, Z = consensus_clusterplus(B.to_numpy(float), 2, reps=500, p_item=0.8, distance="correlation")
        lab = np.array(lab)
        ref = np.array([1 if PUB_INT[line_of(s)] == "EMT" else 2 for s in S2])
        lab_o = order_labels(lab, ref)
        return B, C, lab_o, ref, Z

    integ = {}
    for wpn in ["WP_quantms", "WP_published"]:
        B, C, lab, ref, Z = integrate(wpn)
        B.to_csv(TAB / f"integrative_binary_table_{wpn}.csv")
        out = pd.DataFrame({"sample": S2, "integrative_cluster": np.where(lab == 1, "EMT", "Metabolism"),
                            "published": [PUB_INT[line_of(s)] for s in S2]})
        out.to_csv(TAB / f"integrative_clusters_{wpn}.csv", index=False)
        integ[wpn] = {"agreement": float(np.mean(lab == ref)), "ARI": float(adjusted_rand_score(ref, lab)),
                      "cluster_by_line": out.groupby(out["sample"].map(line_of)).integrative_cluster.agg(lambda x: "/".join(sorted(set(x)))).to_dict()}
        order = dendrogram(Z, no_plot=True)["leaves"]
        fig, ax = plt.subplots(figsize=(12, 3.8))
        ax.imshow(B.to_numpy()[:, order], cmap="Reds", aspect="auto")
        ax.set_yticks(range(B.shape[0])); ax.set_yticklabels(B.index, fontsize=8)
        ax.set_xticks(range(len(S2))); ax.set_xticklabels([S2[i] + ("*" if lab[i] != ref[i] else "") for i in order], rotation=90, fontsize=7)
        for j, i in enumerate(order):
            ax.add_patch(plt.Rectangle((j - .5, -1.6), 1, 0.8, color="#d62728" if lab[i] == 1 else "#1f3b73", clip_on=False))
        ax.set_title(f"Fig. 5A (reproduction, WP input = {wpn}): integrative consensus clustering (500 reps, k=2); "
                     f"agreement with published S1/S2 = {integ[wpn]['agreement']:.2f} (* = discordant)", fontsize=9)
        fig.tight_layout(); fig.savefig(FIG / f"Fig5A_integrative_clustering_{wpn}.png", dpi=150); plt.close(fig)
    summary["integrative"] = integ
    json.dump(summary, open(TAB / "subtyping_summary.json", "w"), indent=1, default=float)
    print(json.dumps(summary, indent=1, default=float))


if __name__ == "__main__":
    main()
