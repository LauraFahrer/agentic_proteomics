#!/usr/bin/env bash
# Part 3 (replaces the tail of part 2 after PP_published): kinome NMF + sensitivity NMF for the discrepancy
# investigation (script 10): restricted quantms WP feature spaces; valid70 variant only at paper's MAD 10%.
set -euo pipefail
cd "$(dirname "$0")/.."
T=results/tables
Rscript scripts/02_nmf_subtyping.R WP_published_kinases   $T/wp_published_kinases_log2.tsv.gz 1 5 100 0.1,0.2,0.3,0.5,1.0
Rscript scripts/02_nmf_subtyping.R WP_quantms_complete    $T/wp_quantms_log2_complete_qnorm.tsv.gz 1 5 100 0.1,0.2,0.3,0.5
Rscript scripts/02_nmf_subtyping.R WP_quantms_inPublished $T/wp_quantms_log2_imputed_qnorm_inPublished.tsv.gz 1 5 100 0.1
Rscript scripts/02_nmf_subtyping.R WP_quantms_valid70     $T/wp_quantms_log2_imputed_qnorm_valid70.tsv.gz 1 5 100 0.1
