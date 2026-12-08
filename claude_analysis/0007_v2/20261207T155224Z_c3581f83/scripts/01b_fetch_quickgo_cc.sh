#!/usr/bin/env bash
# Human GO cellular-component annotations (incl. descendant terms) for the 14 compartments of Fig. 1B,
# from EBI QuickGO (MSigDB C5 omits the very large CC terms such as nucleus/cytosol/membrane).
set -euo pipefail
O=data_cache/annot/quickgo; mkdir -p $O
for t in nucleus:GO:0005634 nucleolus:GO:0005730 mitochondrion:GO:0005739 peroxisome:GO:0005777 lysosome:GO:0005764 \
         extracellular_exosome:GO:0070062 centrosome:GO:0005813 cytoskeleton:GO:0005856 membrane:GO:0016020 \
         cytosol:GO:0005829 golgi:GO:0005794 endoplasmic_reticulum:GO:0005783 ribosome:GO:0005840 extracellular_matrix:GO:0031012; do
  n=${t%%:*}; go=${t#*:}
  curl -sS -m 600 -H "Accept:text/tsv" "https://www.ebi.ac.uk/QuickGO/services/annotation/downloadSearch?goId=$go&goUsage=descendants&taxonId=9606&taxonUsage=exact&geneProductType=protein&downloadLimit=2000000&selectedFields=symbol" \
    | tail -n +2 | sort -u > $O/$n.txt
  echo "$n $go $(wc -l < $O/$n.txt)"
done
date -u +%Y-%m-%dT%H:%M:%SZ > $O/retrieved_utc.txt
