"""Gene-set utilities: libraries, over-representation (hypergeometric) and preranked GSEA."""
import numpy as np
import pandas as pd
from scipy.stats import hypergeom
from common import ANNOT, bh

_LIBS = {}


def library(name, universe=None, min_size=10, max_size=500):
    if name not in _LIBS:
        _LIBS[name] = pd.read_csv(ANNOT / f"genesets_{name}.tsv", sep="\t")
    g = _LIBS[name]
    if universe is not None:
        g = g[g.acc.isin(set(universe))]
    sets = g.groupby("term").acc.apply(set)
    names = g.drop_duplicates("term").set_index("term").name
    sizes = sets.str.len()
    keep = sizes[(sizes >= min_size) & (sizes <= max_size)].index
    return {t: sets[t] for t in keep}, names


def ora(hits, universe, libname, min_size=10, max_size=500, min_overlap=2):
    universe = set(universe)
    hits = set(hits) & universe
    sets, names = library(libname, universe, min_size, max_size)
    N, n = len(universe), len(hits)
    rows = []
    for t, s in sets.items():
        k = len(s & hits)
        if k < min_overlap:
            continue
        p = hypergeom.sf(k - 1, N, len(s), n)
        rows.append((libname, t, names[t], len(s), k, k / max(n * len(s) / N, 1e-12), p, ";".join(sorted(s & hits))))
    df = pd.DataFrame(rows, columns=["library", "term", "name", "set_size", "overlap", "fold_enrichment", "p", "members"])
    if len(df):
        df["q"] = bh(df.p)
        df = df.sort_values("p")
    return df


def gsea_prerank(scores: pd.Series, libname, n_perm=2000, min_size=15, max_size=500, seed=0, weight=1.0):
    """Preranked GSEA (Subramanian 2005 running-sum statistic, gene-set permutation null, NES, BH q)."""
    scores = scores.dropna().sort_values(ascending=False)
    genes = scores.index.values
    sets, names = library(libname, set(genes), min_size, max_size)
    pos = {g: i for i, g in enumerate(genes)}
    absw = np.abs(scores.values) ** weight
    N = len(genes)
    rng = np.random.default_rng(seed)

    def es(idx):
        hit = np.zeros(N, bool); hit[idx] = True
        w = np.where(hit, absw, 0.0)
        ph = np.cumsum(w) / w.sum()
        pm = np.cumsum(~hit) / (N - hit.sum())
        d = ph - pm
        return d[np.argmax(np.abs(d))]

    # null per set size (cache by size)
    null_cache = {}
    rows = []
    for t, s in sets.items():
        idx = np.array([pos[g] for g in s])
        e = es(idx)
        m = len(idx)
        if m not in null_cache:
            null_cache[m] = np.array([es(rng.choice(N, m, replace=False)) for _ in range(n_perm)])
        nl = null_cache[m]
        if e >= 0:
            p = (np.sum(nl >= e) + 1) / (np.sum(nl >= 0) + 1)
            nes = e / nl[nl >= 0].mean()
        else:
            p = (np.sum(nl <= e) + 1) / (np.sum(nl < 0) + 1)
            nes = -e / nl[nl < 0].mean()
        rows.append((libname, t, names[t], m, e, nes, p))
    df = pd.DataFrame(rows, columns=["library", "term", "name", "size", "ES", "NES", "p"])
    df["q"] = bh(df.p)
    return df.sort_values("p")
