"""Shared paths and helpers for run 0008 (PXD048538 / HIPPIE PPI analysis)."""
from pathlib import Path
import re
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"            # quantms e60b9e9aa4c8 (whole proteome, DIA-NN)
DATA_PP = ROOT / "data_alt"     # quantms 41b03dd48c8b (phosphoproteome, DIA-NN) - supplementary
HIPPIE = ROOT / "hippie"
PAPER = ROOT / "paper"
ANNOT = ROOT / "annot"
RES = ROOT / "results"
FIG = RES / "figures"
TAB = RES / "tables"
for p in (FIG, TAB, ANNOT):
    p.mkdir(parents=True, exist_ok=True)

# canonical cell-line names (as used in the publication)
CELL_ALIASES = {
    "AGS": "AGS", "eAGS": "eAGS", "AZ521": "AZ521", "KatoIII": "KatoIII",
    "MKN28": "MKN28", "N87": "N87", "NCC24": "NCC24", "Ocum1": "Ocum1",
    "SNU1750": "SNU1750", "SNU601": "SNU601", "SNU719": "SNU719",
    "TMK1": "TMK1", "YCC3": "YCC3", "YCCE1": "YCCEL1", "YCCEL1": "YCCEL1", "YCCEL": "YCCEL1", "Ocum": "Ocum1", "M28": "MKN28", "TMK": "TMK1",
}
CELL_LINES = ["AGS", "eAGS", "AZ521", "MKN28", "N87", "SNU1750", "TMK1",
              "KatoIII", "NCC24", "Ocum1", "SNU601", "SNU719", "YCC3", "YCCEL1"]

# Published integrative subclusters (Hu et al. 2024, Mol Oncol, section 3.5)
PUBLISHED_SUBTYPE = {c: "EMT" for c in ["AGS", "eAGS", "AZ521", "N87", "MKN28", "SNU1750", "TMK1"]}
PUBLISHED_SUBTYPE.update({c: "Metabolism" for c in ["KatoIII", "NCC24", "Ocum1", "SNU601", "SNU719", "YCC3", "YCCEL1"]})
SUBTYPE_COLORS = {"EMT": "#c0392b", "Metabolism": "#2c6fbb"}

HC, MC = 0.72, 0.63  # HIPPIE confidence thresholds


def run_to_sample(run: str):
    """'Gastric_WP_DIA_YCCE1_R2' -> ('YCCEL1', 2)"""
    m = re.match(r"Gastric_(?:WP|PP)_DIA_(.+)_[Rr](\d)$", run)
    cell, rep = m.group(1), int(m.group(2))
    return CELL_ALIASES[cell], rep


def sample_name(run: str) -> str:
    c, r = run_to_sample(run)
    return f"{c}_R{r}"


def ordered_samples(cols):
    key = {c: (CELL_LINES.index(c.split("_R")[0]), int(c.split("_R")[1])) for c in cols}
    return sorted(cols, key=lambda c: key[c])


def quantile_normalize(df: pd.DataFrame) -> pd.DataFrame:
    """Quantile normalisation that tolerates NaN (rank-based, per column)."""
    arr = df.values.astype(float)
    sorted_cols = np.sort(arr, axis=0)  # NaN go last
    n_obs = (~np.isnan(arr)).sum(0)
    # reference distribution: mean of each column's quantile function on a common grid
    grid = np.linspace(0, 1, int(n_obs.max()))
    qf = []
    for j in range(arr.shape[1]):
        v = sorted_cols[: n_obs[j], j]
        qf.append(np.interp(grid, np.linspace(0, 1, len(v)), v))
    ref = np.mean(qf, axis=0)
    out = np.full_like(arr, np.nan)
    for j in range(arr.shape[1]):
        ok = ~np.isnan(arr[:, j])
        ranks = pd.Series(arr[ok, j]).rank(method="average").values
        q = (ranks - 1) / max(ok.sum() - 1, 1)
        out[ok, j] = np.interp(q, grid, ref)
    return pd.DataFrame(out, index=df.index, columns=df.columns)


def bh(p):
    p = np.asarray(p, float)
    out = np.full_like(p, np.nan)
    ok = ~np.isnan(p)
    pv = p[ok]
    n = len(pv)
    if n == 0:
        return out
    o = np.argsort(pv)
    r = pv[o] * n / np.arange(1, n + 1)
    r = np.minimum.accumulate(r[::-1])[::-1]
    res = np.empty(n)
    res[o] = np.minimum(r, 1)
    out[ok] = res
    return out
