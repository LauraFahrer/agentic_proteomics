# prompt_0006_v2 — execution order
All paths are relative to the run directory. R 4.3.3 with Ubuntu packages r-bioc-limma, r-cran-nmf, r-cran-wgcna,
r-bioc-consensusclusterplus, r-bioc-go.db, r-bioc-org.hs.eg.db, r-cran-cluster, r-cran-data.table; Python packages in run_info/python_packages.txt.

1. `bash scripts/00_download.sh`            quantms PXD048538/e60b9e9aa4c8 + paper/supplements (Europe PMC) -> data_cache/ (git-ignored)
2. `bash scripts/00b_resources.sh`          UniProt human proteome, PhosphoSitePlus K-S 2021-07 + kinome table (kinase-library wheel)
3. `python3 scripts/01_build_matrices.py`   quantms WP matrix (filter, log2, impute, quantile-norm) + Table S3 matrices
4. `python3 scripts/03_qc.py`               QC, replicate correlation, PCA, quantms-vs-published concordance
5. `python3 scripts/04_compare_clusters.py` (first call writes published_assignments.json; rerun after NMF)
6. `bash scripts/02_run_all_nmf.sh` (YP_published, WP_published; full grid) then
   `bash scripts/02_run_all_nmf_part2.sh` (WP_quantms, PP_published; 10-50 % MAD as in the paper) and
   `python3 scripts/10_discrepancy_wp_features.py` + `bash scripts/02_run_all_nmf_part3.sh` (kinome + sensitivity NMF).
   Note: part2 originally also listed WP_quantms_valid70 and WP_published_kinases; these were stopped and run in part3 instead.
7. `python3 scripts/04_compare_clusters.py`
8. `python3 scripts/04b_reproduced_assignments.py WP_quantms reproduced`; `Rscript scripts/08_integrative.R reproduced`; rerun 04b (adds integrative)
   `python3 scripts/04b_reproduced_assignments.py WP_published reproducedPubWP`; `Rscript scripts/08_integrative.R reproducedPubWP`; rerun 04b
   `Rscript scripts/08_integrative.R published`
9. For LAB in published reproduced:
   `Rscript scripts/05_limma_go_wgcna.R LAB`; `python3 scripts/06_gsea.py LAB` (published only); `python3 scripts/06b_gsea_prerank.py LAB`;
   `python3 scripts/09_summarize_functional.py LAB`; `python3 scripts/07_kinase.py LAB` (and `MINSUB=3 python3 scripts/07_kinase.py published`)
