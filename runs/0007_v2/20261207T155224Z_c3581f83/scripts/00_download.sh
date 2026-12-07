#!/usr/bin/env bash
# Download all inputs used by this run. Run from the run directory: bash scripts/00_download.sh
set -euo pipefail
D=data_cache; A=$D/annot; L=literature
mkdir -p $D $A $L/supp
# 1) quantms reanalysis of PXD048538 (version e60b9e9aa4c8; DIA-NN 2.5.1 / qpx 1.1.4)
B=https://browse.quantms.org/quantms/datasets/PXD048538/e60b9e9aa4c8
for f in provenance.json PXD048538.sdrf.tsv PXD048538.dataset.parquet PXD048538.ontology.parquet \
         PXD048538.provenance.parquet PXD048538.run.parquet PXD048538.sample.parquet PXD048538.pg.parquet \
         PXD048538.h5mu PXD048538_msstats_in.csv.gz PXD048538.feature.parquet; do
  [ -s $D/$f ] || curl -sSL -o $D/$f $B/$f
done
# 2) publication full text + supplementary material (Europe PMC, PMC11161736)
curl -sSL -o $L/PMC11161736.xml "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC11161736/fullTextXML"
curl -sSL -o $L/supp.zip "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC11161736/supplementaryFiles"
python3 -c "import zipfile,sys;zipfile.ZipFile(sys.argv[1]).extractall(sys.argv[2])" $L/supp.zip $L/supp && rm $L/supp.zip
# 3) annotation DATA shipped inside conda packages (only data objects are used; no R code is run)
#    MSigDB v7.1 gene sets (msigdbr 7.1.1), PhosphoSitePlus kinase-substrate lists + Manning kinase
#    classification (PhosR 1.8.0)
curl -sSL -o $A/r-msigdbr-7.1.1.tar.bz2 https://conda.anaconda.org/conda-forge/noarch/r-msigdbr-7.1.1-r40h6115d3f_0.tar.bz2
curl -sSL -o $A/bioconductor-phosr-1.8.0.tar.bz2 https://conda.anaconda.org/bioconda/noarch/bioconductor-phosr-1.8.0-r42hdfd78af_0.tar.bz2
mkdir -p $A/msigdbr $A/phosr
tar xjf $A/r-msigdbr-7.1.1.tar.bz2 -C $A/msigdbr
tar xjf $A/bioconductor-phosr-1.8.0.tar.bz2 -C $A/phosr
sha256sum $D/PXD048538.* $D/provenance.json > run_info/input_sha256.txt
