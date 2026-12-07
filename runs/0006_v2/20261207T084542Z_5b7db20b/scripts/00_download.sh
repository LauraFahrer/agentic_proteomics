#!/usr/bin/env bash
# Download quantms reanalysis of PXD048538 (version e60b9e9aa4c8) and the publication + supplementary files.
set -euo pipefail
D="$(dirname "$0")/../data_cache"; mkdir -p "$D"/quantms "$D"/paper
B=https://browse.quantms.org/quantms/datasets/PXD048538/e60b9e9aa4c8
for f in PXD048538.dataset.parquet PXD048538.pg.parquet PXD048538.run.parquet PXD048538.sample.parquet \
         PXD048538.sdrf.tsv PXD048538.provenance.parquet provenance.json PXD048538.ontology.parquet \
         PXD048538_msstats_in.csv.gz PXD048538.feature.parquet; do
  [ -s "$D/quantms/$f" ] || curl -sSfL -o "$D/quantms/$f" "$B/$f"
done
# Publication (open access, PMC11161736) full text + supplementary files via Europe PMC
curl -sSfL -o "$D/paper/paper.xml" "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC11161736/fullTextXML"
curl -sSfL -o "$D/paper/supp.zip" "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC11161736/supplementaryFiles"
(cd "$D/paper" && unzip -oq supp.zip -d supp)
