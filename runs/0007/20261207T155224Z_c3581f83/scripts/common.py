"""Shared helpers for the prompt_0007 v2 reproduction of Wang et al. (2024) Mol Oncol 18:1437
("Proteome-based molecular subtyping and therapeutic target prediction in gastric cancer").

Everything analytical in this module is SELF-IMPLEMENTED with NumPy / SciPy / scikit-learn
primitives (general-purpose libraries).  Nothing is delegated to a specialised proteomics,
NMF, GSEA, limma, WGCNA, PhosR, KSEA or InKA package.

Self-implemented methods (re-implementations of the published algorithms):
  * quantile normalisation (Bolstad 2003)
  * NMF, Brunet et al. 2004 multiplicative updates (default algorithm of the R package NMF)
  * consensus matrix, cophenetic correlation (Brunet 2004) and consensus silhouette
  * ConsensusClusterPlus-style resampling consensus clustering (Monti 2003 / Wilkerson 2010)
  * GSEA with signal-to-noise ranking and phenotype permutation (Subramanian 2005; GSEA desktop defaults)
  * limma-style empirical-Bayes moderated t statistics (Smyth 2004), incl. fitFDist moment estimator
  * Benjamini-Hochberg FDR
  * hypergeometric over-representation analysis
"""
from __future__ import annotations

import os
import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import special, stats
from scipy.cluster.hierarchy import cophenet, fcluster, linkage
from scipy.spatial.distance import squareform

BASE = Path(os.environ.get("RUN_BASE", Path(__file__).resolve().parents[1]))
DATA = BASE / "data_cache"
ANNOT = DATA / "annot"
LIT = BASE / "literature"
TAB = BASE / "results" / "tables"
FIG = BASE / "results" / "figures"
for _p in (TAB, FIG):
    _p.mkdir(parents=True, exist_ok=True)

SEED = 20261207

# --------------------------------------------------------------------------------------
# cell-line naming
# --------------------------------------------------------------------------------------
CELL_LINES = ["AGS", "AZ521", "eAGS", "KatoIII", "MKN28", "N87", "NCC24", "Ocum1",
              "SNU1750", "SNU601", "SNU719", "TMK1", "YCC3", "YCCEL1"]
_ALIASES = {"M28": "MKN28", "Ocum": "Ocum1", "TMK": "TMK1", "AGS-EBV": "eAGS", "EBV-AGS": "eAGS", "AGS-EBV (eAGS)": "eAGS", "AZ-521": "AZ521",
            "KATOIII": "KatoIII", "KATO III": "KatoIII", "NCI-N87": "N87", "SNU-NCC-24": "NCC24",
            "OCUM-1": "Ocum1", "SNU-1750": "SNU1750", "SNU-601": "SNU601", "SNU-719": "SNU719",
            "YCC-3": "YCC3", "YCCEL-1": "YCCEL1", "YCC-EL1": "YCCEL1", "MKN-28": "MKN28", "TMK-1": "TMK1"}


def canon_line(x: str) -> str:
    x = str(x).strip()
    if x in CELL_LINES:
        return x
    if x in _ALIASES:
        return _ALIASES[x]
    for c in CELL_LINES:
        if c.lower() == x.lower():
            return c
    raise KeyError(x)


def canon_sample(col: str) -> str:
    """'M28_r2' -> 'MKN28_R2'"""
    m = re.match(r"^(.*)_[rR](\d)$", col)
    return f"{canon_line(m.group(1))}_R{m.group(2)}"


def line_of(sample: str) -> str:
    return sample.rsplit("_", 1)[0]


# --------------------------------------------------------------------------------------
# Published reference assignments (read off Fig. 2A, 4A, 4C and the Results text / Fig. 5A)
# --------------------------------------------------------------------------------------
PUB_WP = {**{c: 1 for c in ["N87", "MKN28", "AGS", "eAGS"]},
          **{c: 2 for c in ["SNU1750", "AZ521", "TMK1"]},
          **{c: 3 for c in ["SNU601", "NCC24", "SNU719", "Ocum1", "YCC3", "KatoIII", "YCCEL1"]}}
PUB_WP_NAMES = {1: "Cell prolif/EMT", 2: "EMT", 3: "Metabolism"}
PUB_PP = {**{c: 1 for c in ["AGS", "AZ521", "eAGS", "MKN28", "N87", "SNU1750", "TMK1"]},
          **{c: 2 for c in ["SNU601", "KatoIII", "NCC24", "Ocum1", "SNU719", "YCC3", "YCCEL1"]}}
# YP is replicate-level in the paper (Ocum1 split between clusters 1 and 3)
PUB_YP_SAMPLE = {}
for s in ["TMK1_R1", "TMK1_R2", "AZ521_R1", "AZ521_R2", "SNU1750_R1", "SNU1750_R2", "MKN28_R1", "MKN28_R2",
          "AGS_R1", "AGS_R2", "YCC3_R1", "YCC3_R2", "Ocum1_R2"]:
    PUB_YP_SAMPLE[s] = 1
for s in ["N87_R1", "N87_R2", "KatoIII_R1", "KatoIII_R2"]:
    PUB_YP_SAMPLE[s] = 2
for s in ["NCC24_R1", "NCC24_R2", "SNU601_R1", "SNU601_R2", "eAGS_R1", "eAGS_R2", "Ocum1_R1",
          "YCCEL1_R1", "YCCEL1_R2", "SNU719_R1", "SNU719_R2"]:
    PUB_YP_SAMPLE[s] = 3
PUB_INT = {**{c: "EMT" for c in ["AGS", "eAGS", "AZ521", "N87", "MKN28", "SNU1750", "TMK1"]},
           **{c: "Metabolism" for c in ["KatoIII", "NCC24", "Ocum1", "SNU601", "SNU719", "YCC3", "YCCEL1"]}}


# --------------------------------------------------------------------------------------
# basic numerics
# --------------------------------------------------------------------------------------
def bh(p):
    p = np.asarray(p, float)
    out = np.full_like(p, np.nan)
    ok = ~np.isnan(p)
    pv = p[ok]
    n = len(pv)
    if n == 0:
        return out
    order = np.argsort(pv)
    ranked = pv[order] * n / np.arange(1, n + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    res = np.empty(n)
    res[order] = np.minimum(ranked, 1)
    out[ok] = res
    return out


def quantile_normalize(df: pd.DataFrame) -> pd.DataFrame:
    """Quantile normalisation tolerant of NaN (each column's observed values are mapped onto the
    mean quantile function evaluated at the column's own relative ranks)."""
    X = df.to_numpy(float)
    n, m = X.shape
    grid = np.linspace(0, 1, n)
    qs = []
    for j in range(m):
        v = np.sort(X[~np.isnan(X[:, j]), j])
        qs.append(np.interp(grid, np.linspace(0, 1, len(v)), v))
    ref = np.mean(qs, axis=0)
    out = np.full_like(X, np.nan)
    for j in range(m):
        ok = ~np.isnan(X[:, j])
        r = stats.rankdata(X[ok, j], method="average")
        pos = (r - 1) / max(ok.sum() - 1, 1)
        out[ok, j] = np.interp(pos, grid, ref)
    return pd.DataFrame(out, index=df.index, columns=df.columns)


def mad(x, axis=1):
    """R's mad(): median absolute deviation * 1.4826 (constant does not affect ranking)."""
    med = np.nanmedian(x, axis=axis, keepdims=True)
    return 1.4826 * np.nanmedian(np.abs(x - med), axis=axis)


# --------------------------------------------------------------------------------------
# NMF (Brunet multiplicative updates; same update rules / stopping rule family as R NMF 'brunet')
# --------------------------------------------------------------------------------------
def nmf_brunet(V, k, rng, maxiter=2000, tol_stable=40, eps=1e-16):
    n, m = V.shape
    W = rng.random((n, k)) * V.max()
    H = rng.random((k, m)) * V.max()
    W = np.maximum(W, eps)
    H = np.maximum(H, eps)
    last = None
    stable = 0
    for it in range(maxiter):
        WH = W @ H + eps
        H *= (W.T @ (V / WH)) / (W.sum(0)[:, None] + eps)
        WH = W @ H + eps
        W *= ((V / WH) @ H.T) / (H.sum(1)[None, :] + eps)
        if it % 10 == 0:
            lab = H.argmax(0)
            if last is not None and np.array_equal(lab, last):
                stable += 10
                if stable >= tol_stable:
                    break
            else:
                stable = 0
            last = lab
    WH = W @ H + eps
    kl = np.sum(V * np.log((V + eps) / WH) - V + WH)
    return W, H, kl


def _nmf_worker(args):
    V, k, seed = args
    rng = np.random.default_rng(seed)
    W, H, kl = nmf_brunet(V, k, rng)
    return H.argmax(0), kl, W, H


def nmf_consensus(V, k, nrun=100, seed=SEED, pool=None):
    """Run NMF nrun times from random starts; return consensus matrix, best fit and per-run labels."""
    V = np.asarray(V, float)
    seeds = [seed + 1000 * k + r for r in range(nrun)]
    args = [(V, k, s) for s in seeds]
    res = pool.map(_nmf_worker, args) if pool is not None else list(map(_nmf_worker, args))
    m = V.shape[1]
    C = np.zeros((m, m))
    for lab, *_ in res:
        C += (lab[:, None] == lab[None, :])
    C /= nrun
    best = min(res, key=lambda r: r[1])
    return C, best, [r[0] for r in res]


def cophenetic_coef(C):
    D = 1 - C
    np.fill_diagonal(D, 0)
    d = squareform(D, checks=False)
    Z = linkage(d, "average")
    c, _ = cophenet(Z, d)
    return float(c), Z


def consensus_silhouette(C, labels):
    """Silhouette using 1-consensus as dissimilarity (as reported by R NMF's silhouette on consensus)."""
    from sklearn.metrics import silhouette_samples
    D = 1 - C
    np.fill_diagonal(D, 0)
    if len(np.unique(labels)) < 2:
        return np.zeros(len(labels))
    return silhouette_samples(D, labels, metric="precomputed")


def consensus_clusterplus(X, k, reps=500, p_item=0.8, seed=SEED, linkage_method="average", distance="euclidean"):
    """ConsensusClusterPlus-style consensus: X = features x samples."""
    rng = np.random.default_rng(seed)
    X = np.asarray(X, float)
    n = X.shape[1]
    M = np.zeros((n, n))
    I = np.zeros((n, n))
    from scipy.spatial.distance import pdist
    for _ in range(reps):
        idx = np.sort(rng.choice(n, int(round(p_item * n)), replace=False))
        sub = X[:, idx].T
        d = pdist(sub, metric="euclidean" if distance == "euclidean" else distance)
        if np.all(d == 0):
            lab = np.ones(len(idx), int)
        else:
            Z = linkage(d, linkage_method)
            lab = fcluster(Z, k, "maxclust")
        same = lab[:, None] == lab[None, :]
        M[np.ix_(idx, idx)] += same
        I[np.ix_(idx, idx)] += 1
    C = np.divide(M, I, out=np.zeros_like(M), where=I > 0)
    np.fill_diagonal(C, 1)
    D = 1 - C
    np.fill_diagonal(D, 0)
    Z = linkage(squareform(D, checks=False), linkage_method)
    lab = fcluster(Z, k, "maxclust")
    return C, lab, Z


# --------------------------------------------------------------------------------------
# moderated t statistics (limma eBayes re-implementation)
# --------------------------------------------------------------------------------------
def _trigamma_inverse(x):
    # Newton iteration as in limma::trigammaInverse
    x = np.asarray(x, float)
    y = 0.5 + 1 / x
    for _ in range(50):
        tri = special.polygamma(1, y)
        dif = tri * (1 - tri / x) / special.polygamma(2, y)
        y = y + dif
        if np.all(np.abs(dif / y) < 1e-8):
            break
    return y


def fit_f_dist(s2, df1):
    """limma::fitFDist moment estimator (no covariate)."""
    s2 = np.asarray(s2, float)
    ok = np.isfinite(s2) & (s2 > 1e-15)
    s2 = s2[ok]
    df1 = np.broadcast_to(df1, ok.shape)[ok]
    z = np.log(s2)
    e = z - special.digamma(df1 / 2) + np.log(df1 / 2)
    emean = e.mean()
    evar = np.sum((e - emean) ** 2) / (len(e) - 1) - np.mean(special.polygamma(1, df1 / 2))
    if evar > 0:
        d0 = 2 * _trigamma_inverse(evar)
        s02 = np.exp(emean + special.digamma(d0 / 2) - np.log(d0 / 2))
    else:
        d0 = np.inf
        s02 = np.exp(emean)
    return float(s02), float(d0)


def limma_contrast(Y, groups, g1, g2):
    """Moderated t-test for g1 vs g2 using a one-way (cell-means) design over all groups,
    as limma lmFit + contrasts.fit + eBayes would do. Y: features x samples (NaN allowed:
    features are fitted on observed samples only)."""
    Y = np.asarray(Y, float)
    groups = np.asarray(groups)
    levels = list(dict.fromkeys(groups))
    nf = Y.shape[0]
    coef = np.full(nf, np.nan)
    se_unscaled = np.full(nf, np.nan)
    s2 = np.full(nf, np.nan)
    dfr = np.zeros(nf)
    for i in range(nf):
        y = Y[i]
        ok = ~np.isnan(y)
        g = groups[ok]
        yy = y[ok]
        mus = {}
        ns = {}
        rss = 0.0
        for L in levels:
            v = yy[g == L]
            if len(v):
                mus[L] = v.mean()
                ns[L] = len(v)
                rss += np.sum((v - mus[L]) ** 2)
        if g1 not in mus or g2 not in mus:
            continue
        d = ok.sum() - len(mus)
        if d < 1:
            continue
        coef[i] = mus[g1] - mus[g2]
        se_unscaled[i] = np.sqrt(1 / ns[g1] + 1 / ns[g2])
        s2[i] = rss / d
        dfr[i] = d
    s02, d0 = fit_f_dist(s2[np.isfinite(s2)], dfr[np.isfinite(s2)])
    if np.isinf(d0):
        s2post = np.full(nf, s02)
        dft = np.full(nf, np.inf)
    else:
        s2post = (d0 * s02 + dfr * s2) / (d0 + dfr)
        dft = dfr + d0
    t = coef / (se_unscaled * np.sqrt(s2post))
    p = 2 * stats.t.sf(np.abs(t), np.where(np.isinf(dft), 1e9, dft))
    res = pd.DataFrame({"logFC": coef, "t": t, "P.Value": p, "s2_prior": s02, "df_prior": d0})
    res["adj.P.Val"] = bh(res["P.Value"].to_numpy())
    return res


# --------------------------------------------------------------------------------------
# GSEA (Subramanian 2005), phenotype permutation, signal2noise metric (GSEA desktop defaults)
# --------------------------------------------------------------------------------------
def s2n(X, lab):
    """X: genes x samples, lab boolean (True = class A). GSEA desktop signal2noise with sigma floor."""
    a = X[:, lab]
    b = X[:, ~lab]
    ma, mb = a.mean(1), b.mean(1)
    sa, sb = a.std(1, ddof=1), b.std(1, ddof=1)
    sa = np.maximum(sa, 0.2 * np.abs(ma)); sa[sa == 0] = 0.2
    sb = np.maximum(sb, 0.2 * np.abs(mb)); sb[sb == 0] = 0.2
    return (ma - mb) / (sa + sb)


def _es_matrix(metric, Hmask, p=1.0):
    """metric: (n_genes,), Hmask: (n_sets, n_genes) bool. Returns ES for each set (weighted KS)."""
    order = np.argsort(-metric, kind="mergesort")
    r = metric[order]
    Hm = Hmask[:, order]
    w = np.abs(r) ** p
    hitw = Hm * w[None, :]
    NR = hitw.sum(1, keepdims=True)
    NR[NR == 0] = 1
    nh = Hm.sum(1, keepdims=True)
    Nmiss = Hm.shape[1] - nh
    Nmiss[Nmiss == 0] = 1
    run = np.cumsum(hitw / NR - (~Hm) / Nmiss, axis=1)
    imax = np.argmax(np.abs(run), axis=1)
    return run[np.arange(run.shape[0]), imax]


def gsea(X, genes, lab, gene_sets: dict, nperm=1000, min_size=15, max_size=500, seed=SEED, permutation="phenotype"):
    """GSEA. X genes x samples (no NaN), lab bool array.
    permutation='phenotype' (GSEA desktop default) or 'gene_set' (random gene sets of equal size on the
    observed S2N ranking; GSEA desktop option recommended for small/non-independent sample groups)."""
    genes = np.asarray(genes)
    gidx = {g: i for i, g in enumerate(genes)}
    names, members = [], []
    for name, gs in gene_sets.items():
        idx = sorted({gidx[g] for g in gs if g in gidx})
        if min_size <= len(idx) <= max_size:
            names.append(name)
            members.append(idx)
    if not names:
        return pd.DataFrame()
    H = np.zeros((len(names), len(genes)), bool)
    for i, idx in enumerate(members):
        H[i, idx] = True
    metric = s2n(X, lab)
    obs = _es_matrix(metric, H)
    rng = np.random.default_rng(seed)
    null = np.empty((nperm, len(names)))
    if permutation == "phenotype":
        for b in range(nperm):
            perm = rng.permutation(lab)
            null[b] = _es_matrix(s2n(X, perm), H)
    else:
        ng = len(genes)
        for j, idx in enumerate(members):
            R = np.zeros((nperm, ng), bool)
            for b in range(nperm):
                R[b, rng.choice(ng, len(idx), replace=False)] = True
            null[:, j] = _es_matrix(metric, R)
    # normalise by mean of same-signed null ES (per set)
    pos_mean = np.array([null[:, j][null[:, j] >= 0].mean() if np.any(null[:, j] >= 0) else np.nan for j in range(len(names))])
    neg_mean = np.array([-null[:, j][null[:, j] < 0].mean() if np.any(null[:, j] < 0) else np.nan for j in range(len(names))])
    nes = np.where(obs >= 0, obs / pos_mean, obs / neg_mean)
    nnull = np.where(null >= 0, null / pos_mean[None, :], null / neg_mean[None, :])
    pval = np.array([
        (np.sum(null[:, j] >= obs[j]) / max(np.sum(null[:, j] >= 0), 1)) if obs[j] >= 0 else
        (np.sum(null[:, j] <= obs[j]) / max(np.sum(null[:, j] < 0), 1)) for j in range(len(names))])
    # FDR as in GSEA: compare NES to all null NES of same sign (all sets pooled)
    allpos = nnull[nnull >= 0]
    allneg = nnull[nnull < 0]
    obspos = nes[nes >= 0]
    obsneg = nes[nes < 0]
    fdr = np.empty(len(names))
    for j in range(len(names)):
        if nes[j] >= 0:
            a = np.mean(allpos >= nes[j]) if len(allpos) else 1
            b = np.mean(obspos >= nes[j])
        else:
            a = np.mean(allneg <= nes[j]) if len(allneg) else 1
            b = np.mean(obsneg <= nes[j])
        fdr[j] = min(1.0, a / b) if b > 0 else 1.0
    # enforce monotonicity within sign (as GSEA does)
    out = pd.DataFrame({"term": names, "size": [len(m) for m in members], "ES": obs, "NES": nes,
                        "NOM_p": pval, "FDR_q": fdr})
    for sgn in (1, -1):
        sub = out[np.sign(out.NES).replace(0, 1) == sgn].sort_values("NES", ascending=(sgn < 0))
        q = np.minimum.accumulate(sub.FDR_q.to_numpy()[::-1])[::-1]
        out.loc[sub.index, "FDR_q"] = q
    return out.sort_values("NES", ascending=False).reset_index(drop=True)


# --------------------------------------------------------------------------------------
# over-representation analysis (hypergeometric, as geneontology.org/PANTHER Fisher one-sided)
# --------------------------------------------------------------------------------------
def ora(hits, universe, gene_sets: dict, min_size=5, max_size=2000):
    hits = set(hits) & set(universe)
    U = set(universe)
    N = len(U)
    n = len(hits)
    rows = []
    for name, gs in gene_sets.items():
        G = set(gs) & U
        if not (min_size <= len(G) <= max_size):
            continue
        k = len(G & hits)
        if k == 0:
            continue
        p = stats.hypergeom.sf(k - 1, N, len(G), n)
        rows.append((name, len(G), k, k / max(n, 1) / (len(G) / N), p, ";".join(sorted(G & hits))))
    df = pd.DataFrame(rows, columns=["term", "set_size", "overlap", "fold_enrichment", "p", "genes"])
    if len(df):
        df["FDR"] = bh(df.p.to_numpy())
        df = df.sort_values("p").reset_index(drop=True)
    return df


# --------------------------------------------------------------------------------------
# gene sets
# --------------------------------------------------------------------------------------
_GS_CACHE = {}


def gene_sets(cat: str, subcat: str | None = None) -> dict:
    key = (cat, subcat)
    if key in _GS_CACHE:
        return _GS_CACHE[key]
    gs = pd.read_parquet(ANNOT / "genesets_msigdb_v7.1.parquet")
    sub = gs[gs.gs_cat == cat]
    if subcat is not None:
        sub = sub[sub.gs_subcat == subcat]
    d = sub.groupby("gs_name")["gene_symbol"].apply(lambda s: sorted(set(s))).to_dict()
    _GS_CACHE[key] = d
    return d


def pretty_term(t: str) -> str:
    for pre in ("HALLMARK_", "KEGG_", "GO_"):
        if t.startswith(pre):
            t = t[len(pre):]
    return t.replace("_", " ").capitalize()
