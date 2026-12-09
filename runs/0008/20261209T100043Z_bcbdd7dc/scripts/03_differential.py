"""EMT vs Metabolism differential abundance / phosphorylation, functional enrichment,
check of named molecules (paper Fig. 5B) and outlier kinases (paper section 3.6).

Statistical unit = cell line (mean of replicates), n = 7 vs 7, to avoid treating technical/biological
replicate injections of the same line as independent. Moderated t (limma-style empirical Bayes, implemented here).
Primary labels: the published integrative subtypes (so that the paper's claims are tested on reprocessed data).
"""
import json
import numpy as np
import pandas as pd
from scipy import stats, special, optimize
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from common import *
from enrich import ora, gsea_prerank


def moderated_t(m: pd.DataFrame, groups: pd.Series, a="EMT", b="Metabolism"):
    """limma-like eBayes two-group test on rows of m (columns = units)."""
    ga = [c for c in m.columns if groups[c] == a]
    gb = [c for c in m.columns if groups[c] == b]
    xa, xb = m[ga].values, m[gb].values
    na, nb = (~np.isnan(xa)).sum(1), (~np.isnan(xb)).sum(1)
    ma, mb = np.nanmean(xa, 1), np.nanmean(xb, 1)
    va, vb = np.nanvar(xa, 1, ddof=1), np.nanvar(xb, 1, ddof=1)
    df = na + nb - 2
    s2 = ((na - 1) * va + (nb - 1) * vb) / df
    ok = (df > 0) & (s2 > 0) & (na >= 3) & (nb >= 3)
    # fit scaled F prior (Smyth 2004) by moments of log s2
    z = np.log(s2[ok]); d = df[ok]
    e = z - special.digamma(d / 2) + np.log(d / 2)
    emean = e.mean()
    evar = np.mean((e - emean) ** 2 * len(e) / (len(e) - 1) - special.polygamma(1, d / 2))
    if evar > 0:
        d0 = 2 * optimize.brentq(lambda x: special.polygamma(1, x) - evar, 1e-6, 1e6)
        s02 = np.exp(emean + special.digamma(d0 / 2) - np.log(d0 / 2))
    else:
        d0, s02 = np.inf, np.exp(emean)
    s2post = (d0 * s02 + df * s2) / (d0 + df) if np.isfinite(d0) else np.full_like(s2, s02)
    se = np.sqrt(s2post * (1 / na + 1 / nb))
    t = (ma - mb) / se
    dft = df + (d0 if np.isfinite(d0) else 1e6)
    p = 2 * stats.t.sf(np.abs(t), dft)
    p[~ok] = np.nan
    res = pd.DataFrame({"log2FC": ma - mb, "mean_EMT": ma, "mean_Metab": mb, "t": t, "p": p,
                        "n_EMT": na, "n_Metab": nb}, index=m.index)
    res["q"] = bh(res.p.values)
    return res, {"d0": float(d0), "s0^2": float(s02)}


def cell_means(m):
    return m.T.groupby([c.split("_R")[0] for c in m.columns]).mean().T[CELL_LINES]


if __name__ == "__main__":
    labels = pd.Series(PUBLISHED_SUBTYPE)
    out = {}
    wp = pd.read_csv(TAB / "01_wp_log2_qn_imputed_valid70.tsv.gz", sep="\t", index_col=0)
    wann = wp[["anchor", "gene"]]; wp = wp.drop(columns=["anchor", "gene"])
    pp = pd.read_csv(TAB / "01_pp_site_log2_qn_imputed_valid70.tsv.gz", sep="\t", index_col=0)
    pann = pp[["gene"]]; pp = pp.drop(columns=["gene"])

    res_wp, pri = moderated_t(cell_means(wp), labels)
    res_wp = wann.join(res_wp)
    res_wp.sort_values("p").to_csv(TAB / "03_diff_WP_EMT_vs_Metabolism.tsv.gz", sep="\t")
    out["WP_prior"] = pri
    res_pp, pri = moderated_t(cell_means(pp), labels)
    res_pp = pann.join(res_pp)
    res_pp["acc"] = res_pp.index.str.split("_").str[0]
    # protein-adjusted phosphorylation (site minus parent protein, cell-line means) where the protein is quantified
    wpm = cell_means(wp); wpm.index = wann.anchor.values; wpm = wpm.groupby(level=0).mean()
    ppm = cell_means(pp)
    acc = ppm.index.str.split("_").str[0]
    have = acc.isin(wpm.index)
    adj = ppm[have] - wpm.loc[acc[have]].values
    res_ppn, _ = moderated_t(adj, labels)
    res_pp = res_pp.join(res_ppn[["log2FC", "p", "q"]].add_suffix("_protein_adjusted"))
    res_pp.sort_values("p").to_csv(TAB / "03_diff_PP_EMT_vs_Metabolism.tsv.gz", sep="\t")
    out["PP_prior"] = pri

    thr = lambda r, fc=1.0: r[(r.q < 0.05) & (r.log2FC.abs() > fc)]
    out["n_WP_tested"] = int(res_wp.p.notna().sum())
    out["n_WP_sig_q05_fc1"] = {"up_EMT": int((thr(res_wp).log2FC > 0).sum()), "up_Metab": int((thr(res_wp).log2FC < 0).sum())}
    out["n_PP_tested"] = int(res_pp.p.notna().sum())
    out["n_PP_sig_q05_fc1"] = {"up_EMT": int((thr(res_pp).log2FC > 0).sum()), "up_Metab": int((thr(res_pp).log2FC < 0).sum())}
    out["n_PP_protein_adjusted_sig_q05_fc1"] = int(((res_pp.q_protein_adjusted < 0.05) & (res_pp.log2FC_protein_adjusted.abs() > 1)).sum())

    # volcano
    fig, ax = plt.subplots(1, 2, figsize=(12, 5))
    for a, r, t in [(ax[0], res_wp, "WP (protein)"), (ax[1], res_pp, "PP (phosphosite)")]:
        sig = (r.q < 0.05) & (r.log2FC.abs() > 1)
        a.scatter(r.log2FC, -np.log10(r.p), s=3, c=np.where(sig, np.where(r.log2FC > 0, "#c0392b", "#2c6fbb"), "#bbbbbb"))
        a.set_xlabel("log2FC EMT - Metabolism (cell-line means)"); a.set_ylabel("-log10 p")
        a.set_title(f"{t}: {sig.sum()} sig (q<0.05, |log2FC|>1)")
    plt.tight_layout(); plt.savefig(FIG / "04_volcano_EMT_vs_Metabolism.png", dpi=150); plt.close()

    # ---- functional enrichment (preranked GSEA on moderated t; ORA on significant sets) ----
    universe = set(wann.anchor)
    tw = res_wp.dropna(subset=["t"]).groupby("anchor").t.mean()
    gs = []
    cache = TAB / "03_gsea_prerank_EMT_vs_Metabolism.tsv"
    for lib in ([] if cache.exists() else ["GO_BP", "Reactome"]):
        g = gsea_prerank(tw, lib, n_perm=2000)
        g.insert(0, "dataset", "WP")
        gs.append(g)
    # PP: protein-level score = site with max |t| per protein
    tp = res_pp.dropna(subset=["t"]).copy()
    tp = tp.loc[tp.groupby("acc").t.apply(lambda s: s.abs().idxmax())].set_index("acc").t
    for lib in ([] if cache.exists() else ["GO_BP", "Reactome"]):
        g = gsea_prerank(tp, lib, n_perm=2000)
        g.insert(0, "dataset", "PP(max|t| site per protein)")
        gs.append(g)
    gs = pd.read_csv(cache, sep="\t") if cache.exists() else pd.concat(gs, ignore_index=True)
    gs["direction"] = np.where(gs.NES > 0, "up_EMT", "up_Metab")
    gs.to_csv(TAB / "03_gsea_prerank_EMT_vs_Metabolism.tsv", sep="\t", index=False)
    out["gsea_q025_counts"] = {"|".join(k): int(v) for k, v in gs[gs.q < 0.25].groupby(["dataset", "library", "direction"]).size().items()}
    ora_rows = []
    sw = thr(res_wp)
    for direction, sub in [("up_EMT", sw[sw.log2FC > 0]), ("up_Metab", sw[sw.log2FC < 0])]:
        for lib in ["GO_BP", "Reactome"]:
            o = ora(set(sub.anchor), universe, lib)
            o.insert(0, "direction", direction); o.insert(0, "dataset", "WP")
            ora_rows.append(o)
    pd.concat(ora_rows).to_csv(TAB / "03_ora_WP_sig_EMT_vs_Metabolism.tsv", sep="\t", index=False)

    # themes plot (top GSEA terms)
    top = gs[(gs.q < 0.05)].copy()
    fig, axes = plt.subplots(1, 2, figsize=(16, 9))
    for a, ds in zip(axes, ["WP", "PP(max|t| site per protein)"]):
        t = top[top.dataset == ds].sort_values("NES")
        t = pd.concat([t.head(15), t.tail(15)]).drop_duplicates()
        a.barh(range(len(t)), t.NES, color=np.where(t.NES > 0, "#c0392b", "#2c6fbb"))
        a.set_yticks(range(len(t))); a.set_yticklabels([f"[{l[:2]}] {n[:60]}" for l, n in zip(t.library, t.name)], fontsize=7)
        a.set_title(f"{ds}: preranked GSEA, q<0.05 (red = up in EMT)"); a.set_xlabel("NES")
    plt.tight_layout(); plt.savefig(FIG / "05_gsea_EMT_vs_Metabolism.png", dpi=150); plt.close()

    # ---- named molecules from paper Fig 5B ----
    named = {
        "protein_up_EMT": ["AAMP", "CCN1", "LGALS1", "TGFBI", "STK3", "STK4", "PHLDB2"],
        "phospho_up_EMT": ["TGFB1I1", "CTNNB1", "YAP1", "ABL2", "APC", "PHLDB2"],
        "protein_up_Metab": ["GLUL", "ALAD", "ACAA1", "ACAA2", "GCLC", "AK3", "ALDH3A1", "ACSL5", "AKR1A1"],
        "phospho_up_Metab": ["G6PD", "GSTA2", "ALDH3A1", "ACSL5", "AKR1A1"],
    }
    rows = []
    for cat, genes in named.items():
        for g in genes:
            if cat.startswith("protein"):
                r = res_wp[res_wp.gene.fillna("").str.split(";").apply(lambda x: g in x)]
                if len(r) == 0:
                    rows.append((cat, g, "not quantified (valid>=70%)", np.nan, np.nan, np.nan, ""))
                    continue
                r = r.sort_values("p").iloc[0]
                rows.append((cat, g, r.name, r.log2FC, r.p, r.q, ""))
            else:
                r = res_pp[res_pp.gene.fillna("") == g].dropna(subset=["p"])
                if len(r) == 0:
                    rows.append((cat, g, "no phosphosite quantified", np.nan, np.nan, np.nan, ""))
                    continue
                want = 1 if "EMT" in cat else -1
                best = r.loc[(r.log2FC * want).idxmax()]
                rows.append((cat, g, best.name, best.log2FC, best.p, best.q, f"{len(r)} sites; {int(((r.q<0.05)&(np.sign(r.log2FC)==want)).sum())} sig in claimed direction"))
    nm = pd.DataFrame(rows, columns=["claim", "gene", "feature", "log2FC_EMT_vs_Metab", "p", "q", "note"])
    nm["direction_consistent"] = np.where(nm.log2FC_EMT_vs_Metab.isna(), "NA",
                                          np.where(np.sign(nm.log2FC_EMT_vs_Metab) == np.where(nm.claim.str.contains("EMT"), 1, -1), "yes", "no"))
    nm["significant_q05"] = nm.q < 0.05
    nm.to_csv(TAB / "03_named_molecules_Fig5B_check.tsv", sep="\t", index=False)
    out["named_molecules"] = nm.groupby("claim").apply(lambda d: f"{(d.direction_consistent=='yes').sum()}/{len(d)} consistent, {(d.significant_q05 & (d.direction_consistent=='yes')).sum()} sig").to_dict()

    # ---- outlier kinases (paper 3.6) ----
    u = pd.read_csv(ANNOT / "uniprot_min.tsv", sep="\t")
    kin = set(u[u.kinase].acc)
    wcm = cell_means(wp); wcm.index = wann.anchor.values; wcm = wcm.groupby(level=0).mean()
    z = wcm.sub(wcm.mean(1), axis=0).div(wcm.std(1), axis=0)
    gene_of = u.set_index("acc").gene
    checks = []
    for g, cl in [("ERBB2", "N87"), ("CDK12", "N87"), ("FGFR2", "KatoIII"), ("CDK4", "YCCEL1"), ("CDK6", "YCCEL1"), ("CSNK1D", "MKN28"), ("CSNK1E", "MKN28")]:
        acc = gene_of[gene_of == g].index
        acc = [a for a in acc if a in wcm.index]
        if acc:
            v = wcm.loc[acc[0]]
            checks.append(("WP", g, cl, float(z.loc[acc[0], cl]), int(v.rank(ascending=False)[cl]), ""))
        else:
            # fall back to unfiltered matrix (protein removed by the >=70% valid-value filter)
            rw = pd.read_csv(TAB / "01_wp_log2_raw_all.tsv.gz", sep="\t", index_col=0)
            rr = rw[rw.gene.fillna("").str.split(";").apply(lambda x: g in x)]
            if len(rr):
                v = rr.iloc[0, 2:].astype(float).groupby([c.split("_R")[0] for c in rw.columns[2:]]).mean().dropna()
                zz = (v - v.mean()) / v.std()
                checks.append(("WP(unfiltered)", g, cl, float(zz.get(cl, np.nan)), int(v.rank(ascending=False).get(cl, -1)),
                               f"removed by valid>=70% filter; detected in {len(v)}/14 lines; z among detecting lines"))
            else:
                checks.append(("WP", g, cl, np.nan, np.nan, "not detected"))
    pcm = cell_means(pp)
    pz = pcm.sub(pcm.mean(1), axis=0).div(pcm.std(1), axis=0)
    for g, site, cl in [("CSNK1D", "S384", "MKN28"), ("CSNK1E", "S389", "MKN28"), ("ERBB2", None, "N87"), ("CDK12", None, "N87"), ("FGFR2", None, "KatoIII")]:
        r = pann[pann.gene == g]
        ids = [i for i in r.index if (site is None or i.endswith("_" + site))]
        if not ids:
            # look in unfiltered matrix for detection only
            raw = pd.read_csv(TAB / "01_pp_site_log2_raw_all.tsv.gz", sep="\t", index_col=0, usecols=[0, 1]) if "raw_pp" not in globals() else raw_pp
            globals()["raw_pp"] = raw
            ids_raw = [i for i in raw[raw.gene == g].index if (site is None or i.endswith("_" + site))]
            checks.append(("PP", g + (f"_{site}" if site else ""), cl, np.nan, np.nan,
                           f"not in valid>=70% matrix; {len(ids_raw)} site(s) detected in any run"))
            continue
        best = max(ids, key=lambda i: pz.loc[i, cl])
        checks.append(("PP", best + f" ({g})", cl, float(pz.loc[best, cl]), int(pcm.loc[best].rank(ascending=False)[cl]), f"{len(ids)} sites"))
    ck = pd.DataFrame(checks, columns=["dataset", "feature", "claimed_outlier_cell_line", "z_score_in_that_line", "rank_of_line_(1=highest)", "note"])
    ck.to_csv(TAB / "03_outlier_kinase_check.tsv", sep="\t", index=False)
    # global outlier kinases: top 5% of (kinase x cell line) z-scores
    kz = z.loc[[a for a in z.index if a in kin]]
    thrz = np.nanpercentile(kz.values, 95)
    ok = kz.stack().reset_index(); ok.columns = ["acc", "cell_line", "z"]
    ok = ok[ok.z >= thrz].sort_values("z", ascending=False)
    ok["gene"] = ok.acc.map(gene_of)
    ok.to_csv(TAB / "03_outlier_kinases_WP_top5pct.tsv", sep="\t", index=False)
    out["n_kinases_WP_valid70"] = int(len(kz)); out["n_outlier_kinases_WP"] = int(ok.acc.nunique())
    json.dump(out, open(TAB / "03_summary.json", "w"), indent=1, default=str)
    print(json.dumps(out, indent=1, default=str)); print(nm.to_string()); print(ck.to_string())
