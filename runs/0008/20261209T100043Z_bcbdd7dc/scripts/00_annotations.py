"""Build gene-set libraries from UniProt (reviewed human) + QuickGO ancestors.

Outputs (annot/):
  genesets_GO_BP.tsv  (GO BP, propagated via is_a/part_of using QuickGO ancestors)
  genesets_GO_CC.tsv
  genesets_Reactome.tsv (UniProt Reactome cross-references with pathway names; lowest-level only)
  uniprot_min.tsv  (accession, gene, kinase flag)
Gene-set membership is keyed by UniProt accession.
"""
import json, re, time, urllib.request
import pandas as pd
from common import ANNOT

u = pd.read_csv(ANNOT / "uniprot_human_reviewed.tsv", sep="\t", dtype=str).fillna("")
u["kinase"] = u["Keywords"].str.contains(r"(^|;)Kinase(;|$)") & u["Keywords"].str.contains("Transferase")
u[["Entry", "Gene Names (primary)", "Protein names", "kinase", "Length"]].rename(
    columns={"Entry": "acc", "Gene Names (primary)": "gene", "Protein names": "protein"}).to_csv(
    ANNOT / "uniprot_min.tsv", sep="\t", index=False)


def parse_go(col):
    rows = []
    for acc, s in zip(u.Entry, u[col]):
        for m in re.finditer(r"(.+?) \[(GO:\d{7})\](?:; |$)", s):
            rows.append((acc, m.group(2), m.group(1).strip()))
    return pd.DataFrame(rows, columns=["acc", "term", "name"])


def ancestors(ids, cache_file):
    cache = json.load(open(cache_file)) if cache_file.exists() else {}
    todo = [i for i in ids if i not in cache]
    for k in range(0, len(todo), 100):
        chunk = todo[k:k + 100]
        url = ("https://www.ebi.ac.uk/QuickGO/services/ontology/go/terms/" + ",".join(chunk) +
               "/ancestors?relations=is_a,part_of")
        for attempt in range(4):
            try:
                d = json.load(urllib.request.urlopen(url, timeout=120))
                break
            except Exception as e:  # retry
                time.sleep(3 * (attempt + 1))
        else:
            raise RuntimeError(url)
        for r in d["results"]:
            cache[r["id"]] = {"name": r["name"], "anc": r.get("ancestors", []), "obsolete": r.get("isObsolete")}
        json.dump(cache, open(cache_file, "w"))
        print(f"{cache_file.name}: {k + len(chunk)}/{len(todo)}", flush=True)
    return cache


for col, tag in [("Gene Ontology (biological process)", "GO_BP"), ("Gene Ontology (cellular component)", "GO_CC")]:
    g = parse_go(col)
    cache = ancestors(sorted(g.term.unique()), ANNOT / f"quickgo_{tag}_ancestors.json")
    # ancestor names
    extra = sorted({a for t in cache.values() for a in t["anc"]} - set(cache))
    if extra:
        cache = ancestors(extra, ANNOT / f"quickgo_{tag}_ancestors.json")
    rows = set()
    for acc, term in zip(g.acc, g.term):
        for a in cache.get(term, {"anc": [term]})["anc"] + [term]:
            rows.add((acc, a))
    gs = pd.DataFrame(sorted(rows), columns=["acc", "term"])
    gs["name"] = gs.term.map(lambda t: cache.get(t, {}).get("name", t))
    gs.to_csv(ANNOT / f"genesets_{tag}.tsv", sep="\t", index=False)
    print(tag, gs.term.nunique(), "terms", len(gs), "annotations")

# Reactome names via UniProt JSON stream
url = ("https://rest.uniprot.org/uniprotkb/stream?query=organism_id:9606+AND+reviewed:true"
       "&format=json&fields=accession,xref_reactome")
d = json.load(urllib.request.urlopen(url, timeout=600))
rows = []
for e in d["results"]:
    for x in e.get("uniProtKBCrossReferences", []):
        if x["database"] == "Reactome":
            nm = [p["value"] for p in x.get("properties", []) if p["key"] == "PathwayName"]
            rows.append((e["primaryAccession"], x["id"], nm[0] if nm else x["id"]))
r = pd.DataFrame(rows, columns=["acc", "term", "name"]).drop_duplicates()
r.to_csv(ANNOT / "genesets_Reactome.tsv", sep="\t", index=False)
print("Reactome", r.term.nunique(), "pathways", len(r))
