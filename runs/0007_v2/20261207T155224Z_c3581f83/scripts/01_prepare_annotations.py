"""Convert annotation data objects (R serialisations inside conda packages) to plain tables.
Uses only a generic R-serialisation reader (python package `rdata`); no R code is executed."""
import sys, pickle
from pathlib import Path
import numpy as np, pandas as pd, rdata
sys.path.insert(0, str(Path(__file__).parent))
from common import ANNOT
from rdb_reader import load_lazy

# --- MSigDB v7.1 (msigdbr 7.1.1) -------------------------------------------------------
d = load_lazy(str(ANNOT / "msigdbr/lib/R/library/msigdbr/R/sysdata"))
genes, sets, orth = d["msigdbr_genes"], d["msigdbr_genesets"], d["msigdbr_orthologs"]
hs = orth[orth.species_name == "Homo sapiens"][["human_entrez_gene", "human_gene_symbol"]].drop_duplicates()
long = genes.merge(sets, on="gs_id").merge(hs, on="human_entrez_gene")
long = long.rename(columns={"human_gene_symbol": "gene_symbol"})
keep = long[(long.gs_cat == "H") | (long.gs_subcat.isin(["CP:KEGG"])) | (long.gs_cat == "C5")]
keep = keep[["gs_id", "gs_name", "gs_cat", "gs_subcat", "gene_symbol"]].drop_duplicates()
keep.to_parquet(ANNOT / "genesets_msigdb_v7.1.parquet")
print(keep.groupby(["gs_cat", "gs_subcat"]).gs_name.nunique())

# --- PhosR 1.8.0: PhosphoSitePlus kinase-substrate (human) + kinase classification -----
pdir = ANNOT / "phosr/lib/R/library/PhosR/data"
psp = rdata.conversion.convert(rdata.parser.parse_file(str(pdir / "PhosphoSitePlus.rda")))["PhosphoSite.human"]
rows = []
for kin, subs in psp.items():
    for s in np.atleast_1d(subs):
        g, site = str(s).split(";")[:2]
        rows.append((str(kin), g, site, site[0], int(site[1:])))
ks = pd.DataFrame(rows, columns=["kinase", "substrate_gene", "site", "residue", "position"]).drop_duplicates()
ks.to_csv(ANNOT / "kinase_substrate_PSP_human_PhosR1.8.csv", index=False)
print("PSP human kinase-substrate pairs:", len(ks), "kinases:", ks.kinase.nunique())

p = rdata.parser.parse_file(str(pdir / "KinaseFamily.rda"))
o = p.object.value[0]
vals = [x.value.decode() if x.value is not None else None for x in o.value]
dim = list(o.attributes.value[0].value)
cols = [x.value.decode() for x in o.attributes.value[1].value[0].value[1].value]
kf = pd.DataFrame(np.array(vals, dtype=object).reshape(dim[::-1]).T, columns=cols)
kf.to_csv(ANNOT / "kinase_classification_PhosR1.8.csv", index=False)
print("kinases classified:", len(kf), kf.kinase_group.value_counts().to_dict())
