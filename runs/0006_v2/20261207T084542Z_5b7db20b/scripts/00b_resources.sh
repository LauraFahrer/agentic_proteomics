#!/usr/bin/env bash
# Annotation resources reachable from this environment (MSigDB / KEGG / PhosphoSitePlus / InKA / PTMsigDB hosts were NOT reachable)
set -euo pipefail
D="$(dirname "$0")/../data_cache/resources"; mkdir -p "$D"
# UniProt human reviewed proteome: gene names, Reactome pathways (with names), GO, families
[ -s "$D/uniprot_human.tsv.gz" ] || curl -sSfL -o "$D/uniprot_human.tsv.gz" \
 "https://rest.uniprot.org/uniprotkb/stream?compressed=true&format=tsv&query=organism_id:9606+AND+reviewed:true&fields=accession,gene_primary,gene_synonym,xref_reactome_full,go_p,go_c,protein_families,keyword"
# PhosphoSitePlus Kinase_Substrate_Dataset (07/2021, CC BY-NC-SA 3.0) and kinome table, as bundled in the PyPI wheel kinase-library==1.8.0
W=$(mktemp -d); pip download --no-deps -q kinase-library==1.8.0 -d "$W"
python3 -I - "$W"/kinase_library-1.8.0-py3-none-any.whl "$D" <<'PY'
import zipfile,sys
z=zipfile.ZipFile(sys.argv[1]); d=sys.argv[2]
open(f'{d}/PSP_Kinase_Substrate_Dataset_2021-07.txt','wb').write(z.read('kinase_library/databases/substrates/Kinase_Substrate_Dataset_count_07_2021.txt'))
open(f'{d}/kinome_information.tsv','wb').write(z.read('kinase_library/databases/kinase_data/kinome_information.tsv'))
PY
