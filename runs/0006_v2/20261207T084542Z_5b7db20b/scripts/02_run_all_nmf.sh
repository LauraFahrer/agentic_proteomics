#!/usr/bin/env bash
# Runs the NMF rank/MAD survey for every input matrix (k = 2..5, nrun = 100).
set -euo pipefail
cd "$(dirname "$0")/.."
T=results/tables
Rscript scripts/02_nmf_subtyping.R YP_published  $T/yp_published_log2.tsv.gz 4 5 100
Rscript scripts/02_nmf_subtyping.R WP_published  $T/wp_published_log2.tsv.gz 1 5 100
Rscript scripts/02_nmf_subtyping.R WP_quantms    $T/wp_quantms_log2_imputed_qnorm.tsv.gz 1 5 100
Rscript scripts/02_nmf_subtyping.R PP_published  $T/pp_published_log2.tsv.gz 4 5 100
Rscript scripts/02_nmf_subtyping.R WP_quantms_valid70 $T/wp_quantms_log2_imputed_qnorm_valid70.tsv.gz 1 5 100
