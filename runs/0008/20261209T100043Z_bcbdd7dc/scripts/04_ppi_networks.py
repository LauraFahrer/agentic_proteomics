"""HIPPIE 3.0-based protein interaction network analyses on the PXD048538 (quantms) proteome.

Principles (prompt_0008 constraints):
- Edges come ONLY from HIPPIE 3.0 (experimentally supported human PPIs). HC = score >= 0.72 (primary),
  MC = 0.63 <= score < 0.72 (included only where stated, always flagged). Scores reported for every edge.
- A "cell-line network" = HIPPIE edges whose two partners are both detected in that cell line.
  This is a detection-constrained *potential* interactome; it does NOT show that the interaction occurs
  in that cell line, and absence of an edge may only reflect a detection limit.
- Co-abundance and phosphorylation are overlaid as correlation-based / measurement-based annotations,
  never used to create edges.
"""
import json
import numpy as np
import pandas as pd
import networkx as nx
import igraph as ig
import leidenalg
from scipy import stats
from scipy.cluster.hierarchy import linkage, leaves_list
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from common import *
from enrich import ora
from importlib import import_module
moderated_t = import_module("03_differential").moderated_t
cell_means = import_module("03_differential").cell_means

S = {}
rng = np.random.default_rng(11)
uni = pd.read_csv(ANNOT / "uniprot_min.tsv", sep="\t").set_index("acc")
gene_of = uni.gene.to_dict()
labels = pd.Series(PUBLISHED_SUBTYPE)

# ------------------------------------------------------------------ HIPPIE
h = pd.read_csv(HIPPIE / "HIPPIE-current.txt.gz", sep="\t", dtype=str)
h["score"] = h.score.astype(float)
S["hippie_rows"] = len(h)
h["isoA"] = h.uniprot_accession_A.str.contains(r"-\d+$", na=False)
h["isoB"] = h.uniprot_accession_B.str.contains(r"-\d+$", na=False)
h["A"] = h.uniprot_accession_A.str.replace(r"-\d+$", "", regex=True)
h["B"] = h.uniprot_accession_B.str.replace(r"-\d+$", "", regex=True)
h = h.dropna(subset=["A", "B"])
h["isoform_specific"] = h.isoA | h.isoB
h["experiments"] = h["info"].str.extract(r"experiments:([^;]*)")[0].fillna("")
h["pmids"] = h["info"].str.extract(r"pmids:([^;]*)")[0].fillna("")
h["sources"] = h["info"].str.extract(r"sources:([^;]*)")[0].fillna("")
S["hippie_isoform_specific_rows"] = int(h.isoform_specific.sum())
S["hippie_self_interactions"] = int((h.A == h.B).sum())
h = h[h.A != h.B]
key = np.where(h.A < h.B, h.A + "|" + h.B, h.B + "|" + h.A)
h["pair"] = key
# collapse to canonical protein pairs: keep max score, union of evidence, isoform flags
agg = h.sort_values("score", ascending=False).groupby("pair").agg(
    score=("score", "max"), n_records=("score", "size"),
    isoform_specific_any=("isoform_specific", "any"),
    isoform_records=("isoform_specific", "sum"),
    isoform_accessions=("uniprot_accession_A", lambda s: ""),  # filled below
    experiments=("experiments", lambda s: ",".join(sorted(set(",".join(s).split(",")) - {""}))[:300]),
    pmids=("pmids", lambda s: ",".join(sorted(set(",".join(s).split(",")) - {""}))[:200]),
    sources=("sources", lambda s: ",".join(sorted(set(",".join(s).split(",")) - {""}))),
).reset_index()
iso = h[h.isoform_specific].groupby("pair").apply(
    lambda d: ";".join(sorted(set(d.uniprot_accession_A[d.isoA]).union(d.uniprot_accession_B[d.isoB])))).rename("iso")
agg["isoform_accessions"] = agg.pair.map(iso).fillna("")
agg[["A", "B"]] = agg.pair.str.split("|", expand=True)
agg["confidence"] = np.select([agg.score >= HC, agg.score >= MC], ["high (>=0.72)", "medium (0.63-0.72)"], "low (<0.63)")
S["hippie_unique_pairs"] = len(agg)
S["hippie_pairs_by_confidence"] = agg.confidence.value_counts().to_dict()

# ------------------------------------------------------------------ proteome
wp_raw = pd.read_csv(TAB / "01_wp_log2_raw_all.tsv.gz", sep="\t", index_col=0)
pg_anchor = wp_raw.anchor
det = pd.read_csv(TAB / "01_wp_detected_per_cell_line.tsv.gz", sep="\t", index_col=0)
det.index = pg_anchor.loc[det.index].values
det = det.groupby(level=0).max()[CELL_LINES]
detected_any = set(det.index[det.any(axis=1)])
S["proteins_detected_any_cell_line(>=2/3 reps)"] = len(detected_any)
S["detected_protein_groups_with_isoform_anchor"] = int(pd.Series(list(detected_any)).str.contains("-").sum())
wp = pd.read_csv(TAB / "01_wp_log2_qn_imputed_valid70.tsv.gz", sep="\t", index_col=0)
wpa = wp.anchor; wp = wp.drop(columns=["anchor", "gene"])
wcm = cell_means(wp); wcm.index = wpa.values; wcm = wcm.groupby(level=0).mean()
dwp = pd.read_csv(TAB / "03_diff_WP_EMT_vs_Metabolism.tsv.gz", sep="\t", index_col=0).groupby("anchor").first()
dpp = pd.read_csv(TAB / "03_diff_PP_EMT_vs_Metabolism.tsv.gz", sep="\t", index_col=0)

E = agg[agg.A.isin(detected_any) & agg.B.isin(detected_any)].copy()
E_hc = E[E.score >= HC]
E_mc = E[(E.score >= MC) & (E.score < HC)]
S["edges_detected_proteome_HC"] = len(E_hc)
S["edges_detected_proteome_MC_only"] = len(E_mc)
S["edges_detected_proteome_isoform_specific_HC"] = int(E_hc.isoform_specific_any.sum())
S["nodes_detected_proteome_with_HC_edge"] = len(set(E_hc.A) | set(E_hc.B))
S["detected_proteins_absent_from_HIPPIE"] = len(detected_any - set(agg.A) - set(agg.B))

# ------------------------------------------------------------------ per-cell-line networks
cl_stats, cl_edges = [], {}
for c in CELL_LINES:
    nodes = set(det.index[det[c]])
    for tag, ed in [("HC", E_hc), ("HC+MC", pd.concat([E_hc, E_mc]))]:
        e = ed[ed.A.isin(nodes) & ed.B.isin(nodes)]
        G = nx.from_pandas_edgelist(e, "A", "B")
        lcc = max(nx.connected_components(G), key=len) if len(G) else set()
        cl_stats.append({"cell_line": c, "subtype": PUBLISHED_SUBTYPE[c], "network": tag, "detected_proteins": len(nodes),
                         "nodes_with_edges": G.number_of_nodes(), "edges": G.number_of_edges(),
                         "mean_degree": 2 * G.number_of_edges() / max(G.number_of_nodes(), 1),
                         "density": nx.density(G), "LCC_nodes": len(lcc),
                         "MC_edges_in_network": int((e.score < HC).sum())})
        if tag == "HC":
            cl_edges[c] = set(e.pair)
cs = pd.DataFrame(cl_stats)
cs.to_csv(TAB / "04_cell_line_network_stats.tsv", sep="\t", index=False)
S["cell_line_HC_edges_range"] = [int(cs[cs.network == "HC"].edges.min()), int(cs[cs.network == "HC"].edges.max())]

# per-cell-line edge lists (HC + MC, flagged)
rows = []
for c in CELL_LINES:
    nodes = set(det.index[det[c]])
    e = pd.concat([E_hc, E_mc])
    e = e[e.A.isin(nodes) & e.B.isin(nodes)]
    rows.append(e.assign(cell_line=c)[["cell_line", "A", "B", "score", "confidence", "isoform_specific_any", "isoform_accessions", "sources", "experiments", "pmids"]])
el = pd.concat(rows)
el["gene_A"] = el.A.map(gene_of); el["gene_B"] = el.B.map(gene_of)
el.to_csv(TAB / "04_cell_line_network_edges_HC_MC.tsv.gz", sep="\t", index=False)

# Jaccard between cell-line HC edge sets
J = pd.DataFrame(index=CELL_LINES, columns=CELL_LINES, dtype=float)
for a in CELL_LINES:
    for b in CELL_LINES:
        J.loc[a, b] = len(cl_edges[a] & cl_edges[b]) / len(cl_edges[a] | cl_edges[b])
J.to_csv(TAB / "04_cell_line_edge_jaccard_HC.tsv", sep="\t")
within = [J.loc[a, b] for a in CELL_LINES for b in CELL_LINES if a < b and PUBLISHED_SUBTYPE[a] == PUBLISHED_SUBTYPE[b]]
between = [J.loc[a, b] for a in CELL_LINES for b in CELL_LINES if a < b and PUBLISHED_SUBTYPE[a] != PUBLISHED_SUBTYPE[b]]
# permutation test on subtype labels
obs = np.mean(within) - np.mean(between)
perm = []
for _ in range(5000):
    lab = dict(zip(CELL_LINES, rng.permutation(list(PUBLISHED_SUBTYPE[c] for c in CELL_LINES))))
    w = [J.loc[a, b] for a in CELL_LINES for b in CELL_LINES if a < b and lab[a] == lab[b]]
    bt = [J.loc[a, b] for a in CELL_LINES for b in CELL_LINES if a < b and lab[a] != lab[b]]
    perm.append(np.mean(w) - np.mean(bt))
S["edge_jaccard_within_vs_between_subtype"] = {"within_mean": float(np.mean(within)), "between_mean": float(np.mean(between)),
                                               "perm_p": float((np.sum(np.array(perm) >= obs) + 1) / 5001)}

# edges whose detection differs between subtypes (both partners detected in >=6/7 of one, <=1/7 of other)
present = pd.DataFrame({c: E_hc.pair.isin(cl_edges[c]).values for c in CELL_LINES}, index=E_hc.pair.values)
emt = [c for c in CELL_LINES if PUBLISHED_SUBTYPE[c] == "EMT"]; met = [c for c in CELL_LINES if PUBLISHED_SUBTYPE[c] == "Metabolism"]
ne, nm_ = present[emt].sum(1), present[met].sum(1)
dd = E_hc.set_index("pair").loc[present.index].assign(n_EMT_lines=ne.values, n_Metab_lines=nm_.values)
dd = dd[((ne >= 6) & (nm_ <= 1)) | ((nm_ >= 6) & (ne <= 1))]
dd["gene_A"] = dd.A.map(gene_of); dd["gene_B"] = dd.B.map(gene_of)
dd.to_csv(TAB / "04_subtype_detection_differential_edges_HC.tsv", sep="\t")
S["subtype_detection_differential_HC_edges"] = {"EMT_only": int((dd.n_EMT_lines >= 6).sum()), "Metab_only": int((dd.n_Metab_lines >= 6).sum())}

# ------------------------------------------------------------------ pan network, hubs
G = nx.from_pandas_edgelist(E_hc, "A", "B", edge_attr=["score"])
deg = pd.Series(dict(G.degree()))
hippie_deg = pd.concat([agg[agg.score >= HC].A, agg[agg.score >= HC].B]).value_counts()
lcc = G.subgraph(max(nx.connected_components(G), key=len)).copy()
btw = pd.Series(nx.betweenness_centrality(lcc, k=min(1000, len(lcc)), seed=1, weight=None))
hub_thr = np.percentile(deg.values, 99)
hubs = pd.DataFrame({"degree_detected_HC": deg, "degree_HIPPIE_HC_all": hippie_deg.reindex(deg.index).fillna(0).astype(int),
                     "betweenness_LCC_approx": btw.reindex(deg.index)})
hubs["fraction_of_HIPPIE_partners_detected"] = hubs.degree_detected_HC / hubs.degree_HIPPIE_HC_all
hubs["gene"] = hubs.index.map(gene_of)
hubs["n_cell_lines_detected"] = det.reindex(hubs.index).sum(1)
hubs = hubs.join(dwp[["log2FC", "q"]].add_prefix("WP_EMTvsMetab_"))
hubs["is_hub_top1pct"] = hubs.degree_detected_HC >= hub_thr
# per cell-line degree of hubs
for c in CELL_LINES:
    sub = E_hc[E_hc.pair.isin(cl_edges[c])]
    d = pd.concat([sub.A, sub.B]).value_counts()
    hubs[f"deg_{c}"] = d.reindex(hubs.index).fillna(0).astype(int)
hubs.sort_values("degree_detected_HC", ascending=False).to_csv(TAB / "04_hubs_degree_HC.tsv.gz", sep="\t")
S["hub_degree_threshold_top1pct"] = float(hub_thr)
S["n_hubs"] = int(hubs.is_hub_top1pct.sum())
S["degree_vs_HIPPIE_degree_spearman"] = float(stats.spearmanr(hubs.degree_detected_HC, hubs.degree_HIPPIE_HC_all)[0])
# hub variability across cell lines: relative degree change
hv = hubs[hubs.is_hub_top1pct][[f"deg_{c}" for c in CELL_LINES]]
hv_t = []
for g_, r in hv.iterrows():
    a_ = r[[f"deg_{c}" for c in emt]].values; b_ = r[[f"deg_{c}" for c in met]].values
    p_ = stats.mannwhitneyu(a_, b_).pvalue if (a_.std() + b_.std()) > 0 else 1.0
    hv_t.append((g_, gene_of.get(g_), a_.mean(), b_.mean(), p_))
hv_t = pd.DataFrame(hv_t, columns=["acc", "gene", "mean_deg_EMT", "mean_deg_Metab", "p_MWU"])
hv_t["q"] = bh(hv_t.p_MWU)
hv_t.sort_values("p_MWU").to_csv(TAB / "04_hub_degree_by_subtype.tsv", sep="\t", index=False)
S["hubs_with_subtype_degree_difference_q05"] = int((hv_t.q < 0.05).sum())

# ------------------------------------------------------------------ modules (Leiden on HC network)
ig_g = ig.Graph.TupleList(E_hc[["A", "B", "score"]].itertuples(index=False), directed=False, edge_attrs=["score"])
part = leidenalg.find_partition(ig_g, leidenalg.ModularityVertexPartition, weights="score", seed=42, n_iterations=-1)
memb = pd.Series(part.membership, index=ig_g.vs["name"])
sizes = memb.value_counts()
keep = sizes[sizes >= 15].index
memb = memb[memb.isin(keep)]
remap = {m: f"M{i+1:02d}" for i, m in enumerate(memb.value_counts().index)}
memb = memb.map(remap)
S["leiden_modularity"] = float(part.modularity)
S["n_modules_size>=15"] = int(memb.nunique())
# module stability: rerun Leiden with 20 seeds, adjusted Rand vs reference (on nodes in modules)
from sklearn.metrics import adjusted_rand_score
aris = []
for sd in range(1, 21):
    p2 = leidenalg.find_partition(ig_g, leidenalg.ModularityVertexPartition, weights="score", seed=sd, n_iterations=-1)
    m2 = pd.Series(p2.membership, index=ig_g.vs["name"]).loc[memb.index]
    aris.append(adjusted_rand_score(memb.values, m2.values))
S["leiden_seed_stability_ARI_median"] = float(np.median(aris))

universe_net = set(G.nodes())
mod_rows, mod_enr = [], []
z = wcm.sub(wcm.mean(1), axis=0).div(wcm.std(1), axis=0)
mod_score = {}
corr_all = wcm.T.corr(method="spearman") if len(wcm) < 7000 else None
for m in sorted(memb.unique()):
    mem = set(memb[memb == m].index)
    sub = E_hc[E_hc.A.isin(mem) & E_hc.B.isin(mem)]
    q = [a for a in mem if a in z.index]
    if len(q) >= 5:
        sc = z.loc[q].mean()
        mod_score[m] = sc
    # co-abundance coherence: mean Spearman among members vs random same-size sets (correlation-based)
    coh, pcoh = np.nan, np.nan
    if len(q) >= 5 and corr_all is not None:
        cm = corr_all.loc[q, q].values
        coh = cm[np.triu_indices(len(q), 1)].mean()
        nulls = []
        allp = list(corr_all.index)
        for _ in range(200):
            rs = rng.choice(allp, len(q), replace=False)
            cr = corr_all.loc[rs, rs].values
            nulls.append(cr[np.triu_indices(len(q), 1)].mean())
        pcoh = (np.sum(np.array(nulls) >= coh) + 1) / 201
    e1 = ora(mem, universe_net, "GO_BP", min_size=10, max_size=500)
    e2 = ora(mem, universe_net, "Reactome", min_size=10, max_size=500)
    top = pd.concat([e1, e2]).sort_values("p")
    for d in (e1, e2):
        if len(d):
            mod_enr.append(d.assign(module=m))
    mod_rows.append({"module": m, "n_proteins": len(mem), "n_internal_HC_edges": len(sub),
                     "mean_internal_HIPPIE_score": sub.score.mean(), "n_quantified_valid70": len(q),
                     "hub_members": ";".join(sorted(gene_of.get(a, a) for a in mem if a in hubs.index and hubs.loc[a, "is_hub_top1pct"])),
                     "coabundance_mean_spearman": coh, "coabundance_perm_p": pcoh,
                     "top_GO_BP": e1.name.iloc[0] if len(e1) else "", "top_GO_BP_q": e1.q.iloc[0] if len(e1) else np.nan,
                     "top_Reactome": e2.name.iloc[0] if len(e2) else "", "top_Reactome_q": e2.q.iloc[0] if len(e2) else np.nan,
                     "members": ";".join(sorted(gene_of.get(a, a) for a in mem))})
mods = pd.DataFrame(mod_rows)
# module activity difference EMT vs Metabolism (moderated t on module scores across 14 cell lines)
ms = pd.DataFrame(mod_score).T[CELL_LINES]
mres, _ = moderated_t(ms, labels)
mods = mods.set_index("module").join(mres[["log2FC", "t", "p", "q"]].rename(columns={"log2FC": "score_diff_EMT_minus_Metab(z)"}))
# phospho: modules enriched for proteins with differential phosphosites
sigp = dpp[(dpp.q < 0.05) & (dpp.log2FC.abs() > 1)]
sigp_acc = set(sigp.acc)
pp_universe = set(dpp.acc) & universe_net
for m in mods.index:
    mem = set(memb[memb == m].index) & pp_universe
    k = len(mem & sigp_acc); M = len(pp_universe); n = len(sigp_acc & pp_universe)
    mods.loc[m, "n_members_with_quantified_psites"] = len(mem)
    mods.loc[m, "n_members_with_diff_psite"] = k
    mods.loc[m, "diff_psite_enrichment_p"] = stats.hypergeom.sf(k - 1, M, len(mem), n) if len(mem) else np.nan
mods["diff_psite_enrichment_q"] = bh(mods.diff_psite_enrichment_p.values)
mods.sort_values("p").to_csv(TAB / "04_modules_HC_leiden.tsv", sep="\t")
memb.rename("module").to_frame().assign(gene=lambda d: d.index.map(gene_of)).to_csv(TAB / "04_module_membership.tsv", sep="\t")
pd.concat(mod_enr).to_csv(TAB / "04_module_enrichment_GO_Reactome.tsv.gz", sep="\t", index=False)
S["modules_diff_EMT_vs_Metab_q05"] = int((mods.q < 0.05).sum())
S["modules_coherent_perm_p<0.05"] = int((mods.coabundance_perm_p < 0.05).sum())

# ------------------------------------------------------------------ edge co-abundance (correlation-based annotation)
cA = wcm.reindex(E.A).values; cB = wcm.reindex(E.B).values
ok = ~np.isnan(cA).any(1) & ~np.isnan(cB).any(1)
def rowspear(a, b):
    ra = np.apply_along_axis(stats.rankdata, 1, a); rb = np.apply_along_axis(stats.rankdata, 1, b)
    ra -= ra.mean(1, keepdims=True); rb -= rb.mean(1, keepdims=True)
    return (ra * rb).sum(1) / np.sqrt((ra ** 2).sum(1) * (rb ** 2).sum(1))
E["coabundance_spearman_14lines"] = np.nan
E.loc[E.index[ok], "coabundance_spearman_14lines"] = rowspear(cA[ok], cB[ok])
idx = list(wcm.index)
ra_ = rng.choice(len(idx), 20000); rb_ = rng.choice(len(idx), 20000)
rand_r = rowspear(wcm.values[ra_], wcm.values[rb_])
corr_cmp = {"HC": E.loc[E.score >= HC, "coabundance_spearman_14lines"].dropna(),
            "MC": E.loc[(E.score >= MC) & (E.score < HC), "coabundance_spearman_14lines"].dropna(),
            "low(<0.63)": E.loc[E.score < MC, "coabundance_spearman_14lines"].dropna(),
            "random pairs": pd.Series(rand_r)}
S["edge_coabundance_median"] = {k: float(v.median()) for k, v in corr_cmp.items()}
S["edge_coabundance_n"] = {k: int(len(v)) for k, v in corr_cmp.items()}
S["edge_coabundance_HC_vs_random_MWU_p"] = float(stats.mannwhitneyu(corr_cmp["HC"], corr_cmp["random pairs"]).pvalue)
S["edge_coabundance_HC_vs_MC_MWU_p"] = float(stats.mannwhitneyu(corr_cmp["HC"], corr_cmp["MC"]).pvalue)
E["gene_A"] = E.A.map(gene_of); E["gene_B"] = E.B.map(gene_of)

# ------------------------------------------------------------------ differential subnetworks
sig = dwp[(dwp.q < 0.05) & (dwp.log2FC.abs() > 1)]
up_e, up_m = set(sig[sig.log2FC > 0].index), set(sig[sig.log2FC < 0].index)
sigl = dwp[(dwp.q < 0.10)]
up_el, up_ml = set(sigl[sigl.log2FC > 0].index), set(sigl[sigl.log2FC < 0].index)
S["WP_sig_mapped_to_network"] = {"strict(q<0.05,|FC|>1)": {"up_EMT": len(up_e & universe_net), "up_Metab": len(up_m & universe_net)},
                                 "lenient(q<0.10)": {"up_EMT": len(up_el & universe_net), "up_Metab": len(up_ml & universe_net)}}
sub_rows = []
for tag, ss in [("up_EMT", up_e), ("up_Metab", up_m), ("up_EMT_lenient", up_el), ("up_Metab_lenient", up_ml)]:
    for conf, ed in [("HC", E_hc), ("HC+MC", E[(E.score >= MC)])]:
        e = ed[ed.A.isin(ss) & ed.B.isin(ss)]
        g = nx.from_pandas_edgelist(e, "A", "B")
        comps = sorted(nx.connected_components(g), key=len, reverse=True)
        # null: number of internal edges among random same-size sets of network nodes
        nodes_pool = list(universe_net)
        k_ = len(ss & universe_net)
        null = []
        edset = set(ed.pair)
        for _ in range(300):
            rs = set(rng.choice(nodes_pool, k_, replace=False))
            null.append(int((ed.A.isin(rs) & ed.B.isin(rs)).sum()))
        S[f"diffsubnet_{tag}_{conf}"] = {"n_sig_nodes_in_net": k_, "internal_edges": len(e), "null_mean": float(np.mean(null)),
                                          "perm_p": float((np.sum(np.array(null) >= len(e)) + 1) / 301),
                                          "largest_component": len(comps[0]) if comps else 0}
        for i, cmp in enumerate(comps):
            if len(cmp) < 3:
                continue
            ce = e[e.A.isin(cmp) & e.B.isin(cmp)]
            sub_rows.append({"direction": tag, "network": conf, "component": i + 1, "n_proteins": len(cmp), "n_edges": len(ce),
                             "n_MC_edges": int((ce.score < HC).sum()),
                             "proteins": ";".join(sorted(gene_of.get(a, a) for a in cmp)),
                             "edges(gene_A-gene_B:score:conf)": ";".join(f"{gene_of.get(a,a)}-{gene_of.get(b,b)}:{s:.3f}:{'HC' if s>=HC else 'MC'}"
                                                                          for a, b, s in ce[["A", "B", "score"]].itertuples(index=False))})
subn = pd.DataFrame(sub_rows)
subn.to_csv(TAB / "04_differential_subnetworks.tsv", sep="\t", index=False)
# enrichment of the differential subnetworks (HC, components >=3) -> universe = network nodes
de_rows = []
for tag in ["up_EMT", "up_Metab", "up_EMT_lenient", "up_Metab_lenient"]:
    s_ = subn[(subn.direction == tag) & (subn.network == "HC")] if len(subn) else subn
    genes_ = set(";".join(s_.proteins).split(";")) if len(s_) else set()
    accs_ = {a for a in universe_net if gene_of.get(a) in genes_}
    for lib in ["GO_BP", "Reactome"]:
        o = ora(accs_, universe_net, lib)
        de_rows.append(o.assign(direction=tag))
pd.concat(de_rows).to_csv(TAB / "04_differential_subnetwork_enrichment.tsv", sep="\t", index=False)

# edges among differential proteins with phospho overlay
dpp_best = dpp.dropna(subset=["p"]).rename_axis("site").reset_index().sort_values("p").groupby("acc").first()
ann_e = E[(E.score >= MC) & (E.A.isin(up_e | up_m) | E.B.isin(up_e | up_m) | E.A.isin(sigp_acc) | E.B.isin(sigp_acc))].copy()
for s_ in ["A", "B"]:
    ann_e[f"WP_log2FC_{s_}"] = ann_e[s_].map(dwp.log2FC); ann_e[f"WP_q_{s_}"] = ann_e[s_].map(dwp.q)
    ann_e[f"best_psite_{s_}"] = ann_e[s_].map(dpp_best.site)
    ann_e[f"psite_log2FC_{s_}"] = ann_e[s_].map(dpp_best.log2FC); ann_e[f"psite_q_{s_}"] = ann_e[s_].map(dpp_best.q)
    ann_e[f"psite_protein_adj_log2FC_{s_}"] = ann_e[s_].map(dpp_best.log2FC_protein_adjusted)
ann_e["both_WP_sig_same_dir"] = (((ann_e.WP_q_A < .05) & (ann_e.WP_q_B < .05) & (np.sign(ann_e.WP_log2FC_A) == np.sign(ann_e.WP_log2FC_B))
                                  & (ann_e.WP_log2FC_A.abs() > 1) & (ann_e.WP_log2FC_B.abs() > 1)))
ann_e["any_psite_sig"] = (ann_e.psite_q_A < .05) | (ann_e.psite_q_B < .05)
ann_e.sort_values("score", ascending=False).to_csv(TAB / "04_edges_with_differential_overlay.tsv.gz", sep="\t", index=False)

# kinase-partner edges with differential phosphorylation of the partner (hypothesis-generating only)
kin = set(uni.index[uni.kinase])
kp = E[(E.score >= HC) & ((E.A.isin(kin) & E.B.isin(sigp_acc)) | (E.B.isin(kin) & E.A.isin(sigp_acc)))].copy()
kp["kinase"] = np.where(kp.A.isin(kin), kp.A, kp.B); kp["partner"] = np.where(kp.A.isin(kin), kp.B, kp.A)
kp["kinase_gene"] = kp.kinase.map(gene_of); kp["partner_gene"] = kp.partner.map(gene_of)
kp["partner_diff_sites"] = kp.partner.map(sigp.groupby("acc").apply(lambda d: ";".join(f"{i.split('_')[1]}({fc:+.2f})" for i, fc in d.log2FC.items())))
kp["kinase_WP_log2FC"] = kp.kinase.map(dwp.log2FC); kp["kinase_WP_q"] = kp.kinase.map(dwp.q)
kp[["kinase_gene", "partner_gene", "score", "confidence", "partner_diff_sites", "kinase_WP_log2FC", "kinase_WP_q", "experiments", "sources"]].sort_values(
    "score", ascending=False).to_csv(TAB / "04_kinase_partner_edges_with_diff_phospho_HC.tsv", sep="\t", index=False)
S["kinase_partner_HC_edges_partner_diffphospho"] = len(kp)

# ------------------------------------------------------------------ complexes (GO CC protein-containing complex terms)
ccache = json.load(open(ANNOT / "quickgo_GO_CC_ancestors.json"))
cc = pd.read_csv(ANNOT / "genesets_GO_CC.tsv", sep="\t")
complex_terms = {t for t, v in ccache.items() if "GO:0032991" in v["anc"] and t != "GO:0032991"}
cc = cc[cc.term.isin(complex_terms) & cc.acc.isin(wcm.index)]
cx_rows = []
for t, d in cc.groupby("term"):
    mem = sorted(set(d.acc))
    if not (5 <= len(mem) <= 60):
        continue
    sc = z.loc[mem].mean()
    e = E_hc[E_hc.A.isin(mem) & E_hc.B.isin(mem)]
    possible = len(mem) * (len(mem) - 1) / 2
    cmv = corr_all.loc[mem, mem].values
    cx_rows.append({"term": t, "name": d.name.iloc[0], "n_quantified": len(mem), "HC_internal_edges": len(e),
                    "HC_internal_density": len(e) / possible, "mean_HIPPIE_score_internal": e.score.mean(),
                    "coabundance_mean_spearman": cmv[np.triu_indices(len(mem), 1)].mean(),
                    **{f"z_{c}": sc[c] for c in CELL_LINES}})
cx = pd.DataFrame(cx_rows).set_index("term")
cres, _ = moderated_t(cx[[f"z_{c}" for c in CELL_LINES]].rename(columns=lambda c: c[2:]), labels)
cx = cx.join(cres[["log2FC", "t", "p", "q"]].rename(columns={"log2FC": "mean_z_diff_EMT_minus_Metab"}))
# require physical support: at least 1 HC internal edge
cx["HIPPIE_supported"] = cx.HC_internal_edges >= 1
cx.sort_values("p").to_csv(TAB / "04_complexes_GO_CC_EMT_vs_Metab.tsv", sep="\t")
S["complexes_tested"] = int(len(cx)); S["complexes_q05_with_HC_support"] = int(((cx.q < 0.05) & cx.HIPPIE_supported).sum())

# isoform-specific HIPPIE interactions touching differential proteins
iso_e = E[(E.score >= MC) & E.isoform_specific_any & (E.A.isin(up_e | up_m) | E.B.isin(up_e | up_m))]
iso_e[["gene_A", "gene_B", "score", "confidence", "isoform_accessions", "experiments", "sources"]].to_csv(
    TAB / "04_isoform_specific_edges_touching_diff_proteins.tsv", sep="\t", index=False)
S["isoform_specific_edges_touching_diff_proteins"] = len(iso_e)

E.drop(columns=["isoform_records"]).to_csv(TAB / "04_detected_proteome_HIPPIE_edges_all_conf.tsv.gz", sep="\t", index=False)
json.dump(S, open(TAB / "04_summary.json", "w"), indent=1, default=str)
print(json.dumps(S, indent=1, default=str))

# ------------------------------------------------------------------ figures
fig, ax = plt.subplots(1, 3, figsize=(18, 4.5))
hc = cs[cs.network == "HC"].set_index("cell_line").loc[CELL_LINES]
cols = [SUBTYPE_COLORS[PUBLISHED_SUBTYPE[c]] for c in CELL_LINES]
ax[0].bar(CELL_LINES, hc.detected_proteins, color=cols); ax[0].set_title("Detected proteins (>=2/3 replicates)")
ax[1].bar(CELL_LINES, hc.edges, color=cols); ax[1].set_title("HIPPIE HC edges (both partners detected)")
mcn = cs[cs.network == "HC+MC"].set_index("cell_line").loc[CELL_LINES]
ax[1].bar(CELL_LINES, mcn.edges - hc.edges, bottom=hc.edges, color="#dddddd", label="+ MC edges (0.63-0.72)"); ax[1].legend(fontsize=7)
ax[2].scatter(hc.detected_proteins, hc.edges, c=cols)
for c in CELL_LINES:
    ax[2].annotate(c, (hc.loc[c, "detected_proteins"], hc.loc[c, "edges"]), fontsize=7)
ax[2].set_xlabel("detected proteins"); ax[2].set_ylabel("HC edges"); ax[2].set_title("Edges scale with detection depth")
for a in ax[:2]:
    a.tick_params(axis="x", rotation=90)
plt.tight_layout(); plt.savefig(FIG / "06_cell_line_network_size.png", dpi=150); plt.close()

o = leaves_list(linkage(1 - J.values[np.triu_indices(14, 1)], "average"))
fig, ax = plt.subplots(figsize=(7, 6))
Jo = J.iloc[o, o]
im = ax.imshow(Jo, cmap="magma"); plt.colorbar(im)
ax.set_xticks(range(14)); ax.set_xticklabels(Jo.columns, rotation=90); ax.set_yticks(range(14)); ax.set_yticklabels(Jo.index)
for t_ in ax.get_xticklabels() + ax.get_yticklabels():
    t_.set_color(SUBTYPE_COLORS[PUBLISHED_SUBTYPE[t_.get_text()]])
ax.set_title("Jaccard similarity of cell-line HC edge sets\n(label colour = published subtype)")
plt.tight_layout(); plt.savefig(FIG / "07_cell_line_edge_jaccard.png", dpi=150); plt.close()

fig, ax = plt.subplots(1, 2, figsize=(12, 4.5))
ax[0].hist(deg.values, bins=np.logspace(0, np.log10(deg.max() + 1), 40), color="#4a6fa5"); ax[0].set_xscale("log"); ax[0].set_yscale("log")
ax[0].axvline(hub_thr, color="k", ls="--"); ax[0].set_title("Degree distribution, detected-proteome HC network"); ax[0].set_xlabel("degree")
top = hubs.sort_values("degree_detected_HC", ascending=False).head(30)
ax[1].barh(range(30)[::-1], top.degree_detected_HC, color=np.where(top.WP_EMTvsMetab_q < 0.05, np.where(top.WP_EMTvsMetab_log2FC > 0, "#c0392b", "#2c6fbb"), "#999999"))
ax[1].set_yticks(range(30)[::-1]); ax[1].set_yticklabels(top.gene, fontsize=7); ax[1].set_title("Top-30 hubs (colour: WP q<0.05 EMT red / Metab blue)")
plt.tight_layout(); plt.savefig(FIG / "08_hubs.png", dpi=150); plt.close()

ms_o = ms.loc[mods.sort_values("t").index.intersection(ms.index)]
fig, ax = plt.subplots(figsize=(9, max(4, 0.32 * len(ms_o))))
im = ax.imshow(ms_o.values, cmap="RdBu_r", vmin=-1.2, vmax=1.2, aspect="auto"); plt.colorbar(im, label="mean z (module members)")
ax.set_xticks(range(14)); ax.set_xticklabels(CELL_LINES, rotation=90)
for t_ in ax.get_xticklabels():
    t_.set_color(SUBTYPE_COLORS[PUBLISHED_SUBTYPE[t_.get_text()]])
ax.set_yticks(range(len(ms_o)))
ax.set_yticklabels([f"{m} (n={mods.loc[m,'n_proteins']}, q={mods.loc[m,'q']:.2g}) {str(mods.loc[m,'top_GO_BP'])[:45]}" for m in ms_o.index], fontsize=7)
ax.set_title("HIPPIE-HC Leiden modules: abundance score per cell line")
plt.tight_layout(); plt.savefig(FIG / "09_module_scores.png", dpi=150); plt.close()

fig, ax = plt.subplots(figsize=(7, 4.5))
for k_, v in corr_cmp.items():
    ax.hist(v, bins=60, density=True, histtype="step", lw=1.6, label=f"{k_} (n={len(v)}, median={v.median():.2f})")
ax.set_xlabel("Spearman r of partner abundances across 14 cell lines"); ax.legend(fontsize=7)
ax.set_title("Co-abundance of HIPPIE interaction partners (correlation, not interaction evidence)")
plt.tight_layout(); plt.savefig(FIG / "10_edge_coabundance.png", dpi=150); plt.close()

# draw the largest differential subnetworks (HC solid, MC dashed)
fig, axes = plt.subplots(1, 2, figsize=(18, 9))
for a, tag, ss, strict in [(axes[0], "up_EMT (q<0.10)", up_el, up_e), (axes[1], "up_Metab (q<0.10)", up_ml, up_m)]:
    e = E[(E.score >= MC) & E.A.isin(ss) & E.B.isin(ss)]
    g = nx.from_pandas_edgelist(e, "A", "B", edge_attr=["score"])
    keepn = set().union(*[c for c in nx.connected_components(g) if len(c) >= 3]) if len(g) else set()
    g = g.subgraph(keepn)
    if len(g) == 0:
        a.set_title(f"{tag}: no component >=3"); continue
    pos = nx.spring_layout(g, seed=3, k=0.6)
    hc_e = [(u, v) for u, v, d in g.edges(data=True) if d["score"] >= HC]
    mc_e = [(u, v) for u, v, d in g.edges(data=True) if d["score"] < HC]
    nx.draw_networkx_edges(g, pos, edgelist=hc_e, ax=a, width=[1 + 3 * (g[u][v]["score"] - HC) / (1 - HC) for u, v in hc_e], edge_color="#444")
    nx.draw_networkx_edges(g, pos, edgelist=mc_e, ax=a, style="dashed", edge_color="#aaa")
    fc_ = [abs(dwp.log2FC.get(n, 0)) for n in g.nodes()]
    has_p = [n in sigp_acc for n in g.nodes()]
    nx.draw_networkx_nodes(g, pos, ax=a, node_size=[60 + 40 * f for f in fc_],
                           node_color=[SUBTYPE_COLORS["EMT" if tag.startswith("up_EMT") else "Metabolism"] if n in strict else "#f0b0a8" if tag.startswith("up_EMT") else "#a8c4e6" for n in g.nodes()],
                           edgecolors=["gold" if x else "white" for x in has_p], linewidths=2)
    nx.draw_networkx_labels(g, pos, {n: gene_of.get(n, n) for n in g.nodes()}, font_size=6, ax=a)
    a.set_title(f"{tag}: proteins q<0.05 & |log2FC|>1 connected by HIPPIE edges\nsolid=HC (width~score), dashed=MC; dark fill = q<0.05&|FC|>1; gold ring = diff. phosphosite (q<0.05,|FC|>1)")
    a.axis("off")
plt.tight_layout(); plt.savefig(FIG / "11_differential_subnetworks.png", dpi=150); plt.close()
print("done")
