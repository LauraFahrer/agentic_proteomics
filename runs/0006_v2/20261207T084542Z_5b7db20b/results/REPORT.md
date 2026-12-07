# Reproduction report — PXD048538 (quantms e60b9e9aa4c8) vs. Hu *et al.* 2024, *Mol Oncol* 18:1437

**Prompt:** `prompt_0006_v2` · **Run:** 2026-12-07 · **Publication:** "Proteome-based molecular subtyping and therapeutic target prediction in gastric cancer" (doi:10.1002/1878-0261.13654, PMC11161736)

Scope (as instructed): data processing, subtype classification (WP/PP/YP NMF and integrative), functional annotation and kinase-activity analysis. The machine-learning model, public-cohort mapping (DepMap/GDSC/TCGA/ACRG, survival) and all wet-lab assays were **not** reproduced.

---

## 1. Summary of verdicts

| Paper claim / result | Reproduction verdict | Evidence |
|---|---|---|
| Replicates highly reproducible (Pearson) | **Reproduced** | within-line r 0.95 (quantms WP), 0.93 (published WP), 0.83 (PP), 0.72 (YP) vs between-line 0.83/0.81/0.64/0.48 |
| WP NMF: top 10 % MAD (568 proteins), k = 3 → 3 subtypes (Fig. 2A) | **Exactly reproduced on the published WP matrix** (ARI = 1.00, 42/42 samples). **Not reproduced on the quantms re-quantified data** (ARI = 0.31) — cause identified (§4.1) | Fig. 06a/06b/06d |
| PP NMF: top 20 % MAD (1,691 sites), k = 2 (Fig. 4A) | **Largely reproduced** (39/42 samples; AGS switches cluster, ARI 0.73). Top 10 % MAD, k = 2 gives the exact published split | Fig. 07a |
| YP NMF: all 4,780 sites, k = 3 (Fig. 4C) | **Exactly reproduced** (ARI = 1.00, 28/28 replicate samples incl. the Ocum1 replicate split) | Fig. 07b |
| Selection rule "most stable k/MAD combination" picks the above settings | **Not reproduced.** Maximum cophenetic coefficient selects other settings (WP: k = 5; YP: 10 % MAD, k = 2; PP: 10 % MAD, k = 2) | Fig. 05, Table 04 |
| Integrative clustering → S1 "EMT" (7 lines) / S2 "Metabolism" (7 lines) (Fig. 5A) | **Exactly reproduced** with published WP + re-derived PP/YP calls. With quantms WP calls: 11/14 lines agree (AGS, eAGS, N87 move to Metabolism), unstable (PAC 0.36) | Fig. 09 |
| Named Fig. 5B proteins up in EMT / Metabolism (WP) | **Reproduced** 16/16 direction and threshold (published WP); 16/16 direction, 12/16 threshold (quantms WP) | Table 09 |
| Named Fig. 5B phosphosites | PP (EMT side): 6/6 direction, 5/6 threshold. Metabolism-side molecules (G6PD, ALDH3A1, ACSL5, AKR1A1, GSTA2) are absent from the published PP matrix; in YP 3/10 meet threshold | Table 09 |
| GSEA themes per WP subtype (Fig. 2B) | **Partially reproduced** — only with an approximate method and different gene sets (Reactome, not MSigDB Hallmark): cluster 1 proliferation/cell cycle ✔, cluster 2 hypoxia + ECM/EMT ✔, cluster 3 OXPHOS + fatty-acid metabolism ✔; EMT enrichment in cluster 1 ✘. Phenotype-permutation GSEA (closest to GSEA 4.0.3 defaults) yields almost no significant sets | Table 09 gsea_themes |
| ANOVA-GO terms (snRNA 3′-end processing in WP2; negative regulation of DNA-damage response in WP1) | **Not reproduced** (terms not enriched) | Table 05b |
| WGCNA: 12 modules; migration/mitosis modules ↑ in WP1; metabolic module ↑ in WP3 | **Partially**: 22 modules (published WP); WP3-associated modules are xenobiotic/mitochondrial-metabolism modules ✔; no clear migration module for WP1 | Fig. 08 |
| Outlier kinases: ERBB2 & CDK12 (N87), FGFR2 (KatoIII), CSNK1D S384 / CSNK1E S389 (MKN28) | **Reproduced** (each ranks #1 of 14 lines, all within top-5 % outliers) | Table 07 outlier checks, Fig. 13 |
| CDK4/CDK6 higher in YCCEL1 than MKN28 (P = 1×10⁻⁴, 2.14×10⁻²) | **Exactly reproduced** (P = 1.01×10⁻⁴ and 2.14×10⁻²) | 07_summary.json |
| 124 outlier kinases; 198/193/140 kinases mapped in WP/PP/YP | **Not reproduced** (191 outliers; 144/121/132 kinases) — definitions and kinase list differ | 07_summary.json |
| YP kinase family abundance: FGFR + EPH ≈ ⅔ of pY intensity | **Not reproduced** (CMGC dominates, 90 %) | Fig. 14 |
| InKA: SRC first tier; ABL1, EGFR, EPHA2, PTK2, MET next | **Partially** (INKA-like approximation): SRC in top 10 in 25/28 samples (4th most frequent); EGFR, EPHA2, PTK2 also top; MET 9th, ABL1 12th; ERBB2 ranks high (not in paper's list). Per-line SRC activity correlates weakly with Fig. 7D (Spearman ρ = 0.47, P = 0.09); KatoIII and N87 lowest two in both | Fig. 12 |
| PP kinase activity: MTOR, CDK7, LATS1 ↑ EMT; STK3/4, MKNK2, MAP2K2, EIF2AK1 ↑ Metabolism (Fig. 8A) | **Not reproduced** with published subtypes (none assigned). With quantms-derived subtypes LATS1 (4/6) and MTOR (1/6) → EMT, but STK3 → EMT (opposite). CDK2/3/4/6/9 consistently EMT-biased (agrees with the paper's PTM-SEA CDK finding) | Fig. 11 |

**Overall:** Given the authors' processed matrices, the *clustering* workflow is reproducible to the sample, and the main biological dichotomy (EMT-like vs. metabolism-like gastric-cancer lines), the outlier kinases and the named marker proteins are robustly supported. The stated parameter-selection rule does not lead to the published parameters, the WP subtypes are not robust to re-quantification of the same raw data, and the kinase-activity conclusions (Fig. 8A) are not reproduced. Reproduction of GSEA and InKA results is only approximate because the original tools/gene sets were not reachable. All validation here is **computational re-analysis of the same data**; nothing in this report constitutes experimental validation.

---

## 2. Data and resources actually used

| Input | Source | Notes |
|---|---|---|
| WP quantities | quantms portal, PXD048538 version **e60b9e9aa4c8** (`PXD048538.pg.parquet`, SDRF) | recipe `quantmsdiann-2.5.1-enterprise-qpx1.1.4`; DIA-NN PG.MaxLFQ; **42 WP DIA runs only** (14 lines × 3). quantms did **not** reanalyse the PP (DIA) or YP (DDA) runs. |
| Published processed matrices | Table S3 (`MOL2-18-1437-s005.xls`) via Europe PMC | WP 5,677 × 42; PP 8,452 × 42; YP 4,780 × 28 (log2, normalised, imputed, batch-adjusted by the authors) |
| Paper text, figures, Tables S1–S7 | Europe PMC REST (open access) | Published cluster labels were read from Figs 2A, 4A, 4C, 5A (`results/tables/published_assignments.json`) |
| Kinase–substrate relations, kinome groups | PhosphoSitePlus Kinase_Substrate_Dataset (07/2021, CC BY-NC-SA) + kinome table, as bundled in PyPI `kinase-library` 1.8.0 | live phosphosite.org not reachable |
| GO | Bioconductor `GO.db`/`org.Hs.eg.db` 3.18 (GO 2023-07-27) | |
| Pathways | Reactome memberships from UniProt REST (human reviewed) | MSigDB/KEGG not reachable |

Because PP and YP exist only as the authors' processed matrices, every PP/YP result tests **reproducibility of the analysis given the authors' data processing**, not re-processing from raw spectra.

## 3. Reconstructed workflow and implementation status

| Step (paper) | Original | This run | Status |
|---|---|---|---|
| WP identification/quantification | Spectronaut 13 (HRM-DIA, project library), q ≤ 0.01 | quantms DIA-NN (MaxLFQ), run- and global PG q ≤ 0.01, no decoys/contaminants | **Alternative tool** (given by the prompt's dataset) |
| PP/YP quantification | Spectronaut (PP), MaxQuant 1.6.0.16 (YP), phosphosite-centric summing | Published Table S3 matrices | **Authors' output reused** |
| Quantile normalisation | not specified | preprocessCore-equivalent (Python) on quantms WP | Exact algorithm, implementation independent |
| Imputation | Spectronaut / PhosR / Perseus | quantms WP: Perseus-style down-shifted normal (shift 1.8 SD, width 0.3) | **Approximate** |
| Batch correction (proBatch, "if present") | proBatch | No batch annotation in SDRF → assessed by PCA/correlation only, not corrected | **Not performed** |
| Feature filter | mean absolute deviation, top 10/20/30/50 % | same (100 % added for YP, as the paper used "all MADs") | Exact |
| NMF | R `NMF`, 100 runs, cophenetic | R `NMF` 0.27, `brunet`, nrun = 100, seed 123456, k = 2–5; consensus-hclust labels; silhouettes | **Exact package**, version may differ |
| Integrative clustering | ConsensusClusterPlus, 500 reps on binary table | ConsensusClusterPlus 1.66, 500 reps, defaults (pItem 0.8, hc, Pearson) | **Exact package** |
| Differential analysis | limma / one-way ANOVA, BH | limma 3.58 F-test (ANOVA) and EMT-vs-Metabolism (|log2FC| > 1, adj.P < 0.05) | Exact package |
| GSEA | GSEA 4.0.3 + Broad gene sets, FDR < 0.25 | gseapy 1.3.2 phenotype permutation (1,000, signal-to-noise) + pre-ranked sensitivity analysis; Reactome sets | **Approximate** (tool + gene sets) |
| GO enrichment | geneontology.org (PANTHER) | hypergeometric ORA, GO BP (GO.db), BH | **Approximate** |
| WGCNA | `WGCNA` | WGCNA 1.72-5, unsigned, auto soft-threshold, minModuleSize 30, mergeCutHeight 0.25 | Exact package, parameters not reported in paper |
| PTM-SEA | GenePattern + PTMsigDB | — | **Not performed** (not reachable) |
| Functional phosphosites (apoptosis/autophagy, Fig. S5) | PhosphoSitePlus Regulatory_sites | — | **Not performed** (dataset not reachable) |
| YP kinase activity | InKA web server | INKA-like score = √(kinase-centric × substrate-centric) on linear intensities, PSP substrates only, tyrosine kinases | **Independent approximation** |
| PP kinase activity | phosmap: mean fold, KSEA, MLR × raw/protein-normalised | own implementation: mean of centred substrate log2, KSEA z-score, ridge multilinear regression × raw/normalised (6 matrices); Welch t; P < 0.05 & |Δ| > 1 | **Independent approximation** |
| Outlier kinases | "top 5 % of features" | kinase features whose cell-line z-score is in the dataset's top 5 % | Interpretation |
| Kinomic NMF (Fig. 8B route) | NMF on WP kinases | NMF on 146 WP kinases | Exact package |

## 4. Results

### 4.1 Data processing and QC (Figs 01–04)
* quantms/DIA-NN: 8,152 protein groups pass q ≤ 0.01 in ≥ 1 run (paper: 6,091 identified, 5,677 in the processed matrix); median 6,087 per run (5,509–6,436); 26 % missing before imputation.
* 5,431/5,677 published proteins were matched. Per-protein Pearson correlation between quantms and published values: median 0.72 across 42 samples, 0.82 across the 14 cell-line means; per-sample r median 0.79. The two pipelines agree moderately, not closely.
* Replicate correlation within lines exceeded between-line correlation in all four matrices (§1). In PCA, replicates co-localise in every dataset; no separate batch structure was evident (no batch metadata exist to test formally).

### 4.2 Subtype classification (Figs 05–07; `tables/04_*`)
* **Method reproduction (published matrices):** at the paper's settings, NMF reproduces WP (k = 3) and YP (k = 3) exactly and PP (k = 2) for 39/42 samples. The heatmaps closely resemble Figs 2A/4A/4C.
* **Parameter selection:** taking the maximum cophenetic coefficient over the paper's grid does not reproduce the reported choices (WP: k = 5, 0.970 vs. 0.956 at k = 3; YP: 10 % MAD, k = 2, 0.975 vs. 0.926 for all sites, k = 3). The paper's parameters therefore reflect additional, unreported judgement (e.g. a preference for k > 2, consensus-map inspection or silhouette values).
* **Re-quantified WP (quantms):** at top 10 % MAD, k = 3, the "EMT" cluster (SNU1750, AZ521, TMK1) is recovered, but the other lines regroup into {all four EBV-positive lines NCC24, SNU719, YCCEL1, eAGS + parental AGS} vs. {MKN28, N87, KatoIII, Ocum1, SNU601, YCC3} (ARI 0.31). k = 2 recovers the EMT/Metabolism dichotomy well (ARI 0.81 vs. integrative).
* **Cause of the WP discrepancy (script 10):** 557 of the 815 top-MAD quantms features had ≥ 30 % missing values before imputation (overall median 7 %); only 245 overlap with the published top-568. **Restricting the quantms matrix to the 5,436 proteins present in the published matrix reproduces the published WP subtypes exactly (ARI = 1.00, cophenetic 0.934)**, whereas restricting to fully observed proteins (no imputation, 3,531 proteins) or requiring ≥ 70 % valid values does not (ARI 0.42 and 0.19). Hence the published WP classification depends on the feature universe (the proteins Spectronaut reported), not on quantitative differences among shared proteins. The EBV-associated grouping in the quantms result is driven largely by sparsely detected, imputed proteins and should be treated as a hypothesis, not a finding.
* **Kinomic NMF (146 WP kinases):** k = 2 on all kinases gives ARI 0.81 vs. the integrative subtypes, supporting the paper's statement that the kinome alone largely resolves EMT vs. Metabolism.

### 4.3 Integrative subclassification (Fig. 09)
* Published WP/PP/YP calls → ConsensusClusterPlus (500 reps) reproduces S1/S2 exactly (PAC k = 2: 0).
* Published WP + re-derived PP/YP calls (AGS differs in PP) → S1/S2 still exactly reproduced.
* quantms WP + re-derived PP/YP → 11/14 lines concordant; AGS, eAGS and N87 move to "Metabolism"; PAC k = 2 = 0.36 (low stability).

### 4.4 Functional annotation (Figs 08, 10; `tables/functional_*`)
* **ANOVA (limma F, BH < 0.05):** 2,223/5,677 WP proteins, 858/8,452 PP sites, 848/4,780 YP sites. GO ORA: WP3 (Metabolism) → organic-acid/lipid/small-molecule catabolism (padj ≈ 10⁻¹⁵); WP1 → cytoplasmic translation, ribosome biogenesis, mitotic cell-cycle phase transition; WP2 → neuron-projection/cell-morphogenesis. YP3 → transmembrane RTK and ephrin signalling (paper: receptor signalling/MAPK cascade ✔); YP2 → cell–cell junction. The paper's highlighted terms "snRNA 3′-end processing" (WP2) and "negative regulation of response to DNA damage" (WP1) were not enriched.
* **GSEA:** phenotype permutation (Broad default) found significant positive sets only for WP3 (published WP) and WP1 (quantms); the cross-replicate permutation with 3–7 lines per class is very conservative. In a pre-ranked sensitivity analysis on cell-line means (Reactome), themes match the paper for WP clusters 2 and 3 and partly for cluster 1 (§1). PP cluster 2: interferon-γ signalling (paper: immune pathways ✔). YP3: SCF-KIT, PI3K/AKT, EPH, RET signalling (paper: JAK/STAT, ERBB, insulin; similar RTK theme). MSigDB Hallmark/KEGG sets could not be used, so term-level agreement cannot be assessed.
* **WGCNA (published WP):** soft-threshold power 8, 22 modules (paper: 12). WP3-positive modules: yellow (152; xenobiotic response), purple (79; xenobiotic metabolism), salmon (66; mitochondrial electron transport). WP2-positive: greenyellow, brown (collagen catabolism). No module clearly matched the paper's WP1 "migration" (pink) module.
* **Fig. 5B molecules:** all 16 named WP proteins (AAMP, CCN1, LGALS1, TGFBI, STK3/4, PHLDB2 ↑EMT; GLUL, ALAD, ACAA1/2, GCLC, AK3, ALDH3A1, ACSL5, AKR1A1 ↑Metabolism) reproduce direction and the |log2FC| > 1 / adj.P < 0.05 threshold in the published WP; 12/16 meet it in the quantms WP. PP sites of TGFB1I1, CTNNB1, ABL2, APC, PHLDB2 are significantly higher in EMT (YAP1 direction only).
* **GO-CC coverage (Fig. 1B analogue):** counts are of the same order but systematically differ (e.g. nucleus 2,944 vs 2,307), as expected from different GO releases and protein lists.

### 4.5 Kinome (Figs 11–14; `tables/kinase_*`)
* **Outlier kinases:** ERBB2 and CDK12 (N87; WP and PP), FGFR2 (KatoIII; WP, PP Y656, YP), CSNK1D S384 and CSNK1E S389 (MKN28) are the highest of all 14 lines and within the top-5 % outlier set. CDK4/CDK6 YCCEL1 vs MKN28: log2FC 1.16/1.63, P = 1.01×10⁻⁴ / 2.14×10⁻² (paper: 1×10⁻⁴ / 2.14×10⁻²).
* **Kinase family abundance:** WP: STE 21 %, CMGC 19 %, AGC 15 %; PP: CMGC 72 %; YP: CMGC 90 %. The paper's "FGFR + EPH ≈ ⅔ of YP intensity" is not reproduced; this likely reflects different kinase lists/mapping (all pY sites on the kinase protein were summed here; the paper's rule is not specified).
* **YP (INKA-like):** most frequent top-10 tyrosine kinases: EPHA2 (27/28), ERBB2 (27), EGFR (26), SRC (25), PTK2 (23). SRC activity per line correlates only weakly with Fig. 7D.
* **PP (6 activity matrices, EMT vs Metabolism):** with published subtypes, none of the paper's kinases (MTOR, CDK7, LATS1; STK3, MKNK2, MAP2K2, EIF2AK1) is assigned (STK4, EIF2AK1, PIK3CA/B have no PSP substrate sites in the PP matrix). Consistently EMT-biased: CDK3/4/6/9/18, MAPK9, PAK2; Metabolism-biased: SRC, PRKCA. With quantms-derived subtypes: LATS1/LATS2, STK3, STK38/38L, CDK6/9, AKT2 → EMT. The kinase-level conclusions depend strongly on subtype membership and on the inference method; this evidence is **insufficient** to confirm Fig. 8A.

## 5. Discrepancies — likely causes
1. **Quantification software/feature universe** (Spectronaut vs DIA-NN): the main driver of WP subtype differences; demonstrated by the restricted-feature experiment.
2. **Imputation:** many high-MAD features are imputed presence/absence patterns; subtype results built on them are fragile.
3. **Unreported selection judgement:** the stated cophenetic rule does not yield the published k/MAD choices.
4. **Tool unavailability:** GSEA 4.0.3/MSigDB, InKA, phosmap, PTM-SEA/PTMsigDB and current PhosphoSitePlus datasets were not reachable; replacements are approximate (2021 PSP snapshot, Reactome, own implementations).
5. **Under-specified methods:** outlier definition, kinase list and family mapping, WGCNA parameters, GSEA permutation type and collapsing are not reported.
6. **Seeds/versions:** NMF and ConsensusClusterPlus are stochastic; package versions differ from the original (not reported).

## 6. Limitations
* PP/YP were not re-processed from raw files (no quantms reanalysis; Spectronaut is commercial; MaxQuant download not attempted). PP/YP conclusions therefore inherit any errors in the authors' processing.
* Published cluster labels were read manually from figure images (Figs 2A, 4A, 4C, 5A).
* No batch correction (no batch annotation available).
* All findings here are computational. No experimental validation was attempted or implied.

## 7. Further domain access that would enable a more faithful reproduction
* `www.gsea-msigdb.org`, `data.broadinstitute.org` — GSEA 4.0.3 and MSigDB Hallmark/KEGG/C2 gene sets (Figs 2B, 4B, 4D)
* `www.phosphosite.org` — current Kinase_Substrate and Regulatory_sites datasets (kinase activity; apoptosis/autophagy site analysis, Fig. S5)
* INKA web server (`inkascore.org`, as tested) — original YP kinase-activity scoring (Fig. 7)
* `cloud.genepattern.org` and `github.com`/`raw.githubusercontent.com` (broadinstitute/ssGSEA2.0, PTMsigDB) — PTM-SEA; also code of `phosmap`
* `cran.r-project.org`, `bioconductor.org` — `proBatch`, `PhosR` (not in Ubuntu repositories)
* `geneontology.org`/`pantherdb.org` — the GO enrichment service used by the authors
* `rest.kegg.jp`/`www.kegg.jp` — KEGG pathway names (KEGG mappings from org.Hs.eg.db could not be labelled)
* Out of scope here, but needed for the remaining paper sections: `depmap.org`, `www.cancerrxgene.org`, `www.cbioportal.org`, `www.ncbi.nlm.nih.gov` (GEO cohorts)

## 8. Files
* `scripts/` — `00_download.sh`, `00b_resources.sh`, `01_build_matrices.py`, `02_nmf_subtyping.R` (+ `02_run_all_nmf*.sh`), `03_qc.py`, `04_compare_clusters.py`, `04b_reproduced_assignments.py`, `05_limma_go_wgcna.R`, `06_gsea.py`, `06b_gsea_prerank.py`, `07_kinase.py`, `08_integrative.R`, `09_summarize_functional.py`, `10_discrepancy_wp_features.py`. Order and arguments: `scripts/README.md`.
* `results/figures/` — 01–04 QC; 05 cophenetic survey; 06a–e WP consensus maps (published, quantms, valid70, in-published, complete); 07a/b PP/YP consensus; 08 WGCNA; 09 integrative; 10 GSEA themes; 11 PP kinase assignments; 12 YP INKA-like; 13 outlier kinases; 14 kinase families.
* `results/tables/` — matrices, NMF outputs (`nmf/<dataset>/`), `04_nmf_rank_survey_all.tsv`, `04_nmf_selection_summary.tsv`, `functional_{published,reproduced}/`, `kinase_{published,reproduced}/`, `integrative_*/`, `*_assignments.json`.
* `run_info/` — prompt, package versions, R sessionInfo, quantms provenance, run metadata.

"published" = analyses grouped by the paper's subtype labels; "reproduced" = grouped by labels re-derived here (quantms WP + published-matrix PP/YP); "reproducedPubWP" = published WP matrix + re-derived calls.
