#!/usr/bin/env bash
# Second part of the NMF survey (after YP_published and WP_published ran with scripts/02_run_all_nmf.sh).
# The paper surveyed top 10/20/30/50% MAD for WP and PP ("all MADs" only for YP) -> 100% omitted here.
set -euo pipefail
cd "$(dirname "$0")/.."
T=results/tables
Rscript scripts/02_nmf_subtyping.R WP_quantms   $T/wp_quantms_log2_imputed_qnorm.tsv.gz 1 5 100 0.1,0.2,0.3,0.5
Rscript scripts/02_nmf_subtyping.R PP_published $T/pp_published_log2.tsv.gz 4 5 100 0.1,0.2,0.3,0.5
Rscript scripts/02_nmf_subtyping.R WP_quantms_valid70 $T/wp_quantms_log2_imputed_qnorm_valid70.tsv.gz 1 5 100 0.1,0.2,0.3,0.5
Rscript scripts/02_nmf_subtyping.R WP_published_kinases $T/wp_published_kinases_log2.tsv.gz 1 5 100 0.1,0.2,0.3,0.5,1.0
