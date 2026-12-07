# Independent reproduction of the (phospho)proteomic workflow of Wang et al. 2024 (Mol Oncol 18:1437), PXD048538

**Prompt:** `prompt_0007` v2 · **Run:** `20261207T155224Z_c3581f83` · **Date:** 2026-12-07
**Publication:** *Proteome-based molecular subtyping and therapeutic target prediction in gastric cancer*, doi:10.1002/1878-0261.13654 (PMC11161736)
**Dataset:** quantms reanalysis of PXD048538, version `e60b9e9aa4c8` (DIA-NN 2.5.1 / qpx 1.1.4)

All validation in this report is **computational**: re-analysis of published data and comparison with published numbers and figures. No experimental validation was performed. Wet-lab results in the paper (western blots, inhibitor and siRNA assays, colony formation) were neither reproduced nor tested.

---

## 1. Executive summary

| Paper component | Reproduced? | Key evidence |
|---|---|---|
| WP NMF subtyping (top 10 % MAD, k = 3) | **Yes, exactly, when the authors' Spectronaut matrix is the input.** Partly from the independent quantms/DIA-NN matrix. | Published matrix: ARI = 1.00. It also has the highest cophenetic coefficient in the grid (0.969), so the paper's setting choice is reproduced. quantms matrix: ARI = 0.63 at k = 3 and 0.95 at k = 4 (best cophenetic 0.931). |
| PP NMF subtyping (top 20 % MAD, k = 2) | **Yes** (published PP matrix) | 1,690 sites (paper: 1,691). ARI = 1.00. The grid's best cophenetic is at top 10 % (0.958 vs 0.947), with identical clusters. |
| YP NMF subtyping (all sites, k = 3) | **Largely** (published YP matrix) | 26/28 samples agree, ARI = 0.75. The Ocum1 replicate split is reproduced, but the two replicates are swapped. |
| Integrative clustering (EMT S1 vs Metabolism S2) | **Yes, exactly** | 28/28 samples agree with either WP input (quantms or published). |
| GSEA, WP clusters (Fig. 2B) | **Mostly, but only with gene-set permutation** | Gene-set permutation reproduces 21/29 of the paper's term/cluster calls on the published matrix and 16–18/29 on quantms. With phenotype permutation (GSEA default), 0–3/29 reach FDR < 0.25. |
| GSEA, PP / YP clusters (Fig. 4B/D) | **Partly / weakly** | PP: 5/11 KEGG terms (gene-set permutation). YP: 2/11. |
| WGCNA (Fig. S2C, S4D) | **Not reproduced** (simplified method) | 27 WP modules (paper: 12). Biological associations are only partly concordant. |
| ANOVA + GO (Fig. S2D, S4G) | **Not reproduced** for the specific terms cited | The broad themes are reproduced: metabolism/mitochondria for WP C3, RNA processing for C2. |
| Integrative differential network (Fig. 5B) | **Largely** | Most named proteins and phosphosites move in the paper's direction, and most meet the paper's threshold. Fatty-acid metabolism, glutathione, glycolysis, KRAS and EMT terms are enriched as reported. |
| GO-CC landscape (Fig. 1B) | **Yes (qualitatively)** | Spearman ρ = 0.96 (WP) and 0.81 (phospho) against the paper's counts. |
| Kinome composition (Fig. 6A/B) | **6B yes; 6A no** | YP tyrosine-kinase families match closely: FGFR 31.6 vs 33.0 %, Src 13.4 vs 14.7 %. WP/PP group shares do not match, and the paper's own text and figure disagree on them. |
| Outlier kinases (Fig. S6) | **Yes for all named examples**. Total count not reproduced. | ERBB2 and CDK12 are top in N87. FGFR2 pY/pS is top in KatoIII. CSNK1D S384 and CSNK1E S389 are top in MKN28. Outlier-kinase union is 194 here vs 124 in the paper (definition ambiguous). |
| INKA tyrosine-kinase activity (Fig. 7A/D) | **Partly** (approximate INKA) | SRC, EGFR, EPHA2, ABL1 and MET are in the top tier, but EPHA2 ranks first rather than SRC. Per-line SRC activity correlates with the paper's Fig. 7D only weakly (ρ = 0.47, p = 0.09). |
| PP kinase activity, EMT vs Metabolism (Fig. 8A) | **Not reproduced** | Only 2/32 of the paper's kinases are called on the same side, and 2 on the opposite side. MTOR, the paper's headline EMT kinase, is not called. |
| Kinome NMF and 40-kinase signature (Fig. 8B, S8B/C) | **Yes** (with a circularity caveat) | Kinome NMF k = 2 gives ARI = 1.00 vs the integrative subtypes. 23 of the 39 legible paper kinases are among my top-40. |

**Bottom line:**
- The **subtype structure** reproduces robustly with independently implemented methods. It is exact on the authors' processed matrices and largely holds on an independent DIA-NN re-quantification of the raw WP data.
- The **metabolism-versus-EMT/proliferation biology** reproduces at the pathway level, provided an appropriate GSEA null is used.
- The **kinase-activity-based therapeutic predictions** (MTOR / CDK7 / LATS1 for EMT; MAP2K2 / STK3 / MKNK2 for Metabolism) could **not** be reproduced with independent methods and a PhosphoSitePlus-only kinase–substrate network. The evidence available here is insufficient to support or refute them.

---

## 2. Data and what could (not) be used

| Layer | Source used | Comment |
|---|---|---|
| WP, independent | quantms `PXD048538.pg.parquet`: DIA-NN 2.5.1 PG.MaxLFQ, 42 runs (14 lines × 3 replicates) | Independent of the authors' Spectronaut 13 processing. |
| WP, published | Table S3 sheet "processed WP matrix" (5,677 × 42) | Used for comparison and as a "published-input" arm. |
| PP | Table S3 "processed PP matrix" (8,452 sites × 42) | **Not in quantms.** The authors' processed (quantile-normalised and imputed) matrix was used as is. |
| YP | Table S3 "processed YP matrix" (4,780 pY sites × 28) | **Not in quantms.** Same caveat as PP. |
| Reference results | Paper text and figure images (Fig. 2A, 4A/C, 5A, 6A/B, 7A/D, 8A/B) | Cluster memberships and values were read off the images. Fig. 7D values were digitised by eye (approximate). |

**Consequence:** for PP and YP the reproduction tests the *analysis* (feature selection, NMF, clustering, enrichment, kinase inference), not the upstream preprocessing (spectral library search, PhosR imputation, Perseus imputation, proBatch).

---

## 3. Methods: reconstructed workflow and implementation status

Legend:
- **SI**: self-implemented here.
- **GP**: general-purpose library function (NumPy, SciPy, scikit-learn, pandas, matplotlib).
- **EXT**: external resource (data only; no external analysis tool was executed).

| Paper step (tool / version) | This reproduction | Status |
|---|---|---|
| DIA search: Spectronaut 13.12, q < 0.01 | quantms DIA-NN 2.5.1 output (EXT, pre-computed by quantms). Filter pg_qvalue ≤ 0.01, global q ≤ 0.01, no decoys or contaminants. | **Different tool**: the published preprocessing was not re-run. |
| Quantile normalisation | NaN-tolerant quantile normalisation (SI) | Faithful |
| WP imputation (Spectronaut) | Valid values required in ≥ 2/3 of runs (5,565 protein groups; **assumption**, the paper does not state its filter). Missing values drawn uniformly from the 1–5 % quantiles of all values (SI; approximates Spectronaut "global imputing"). | Approximate |
| PP imputation (PhosR); YP imputation (Perseus); batch correction (proBatch) | Not re-run: the authors' imputed PP/YP matrices were used. | Not reproduced (no raw PP/YP in quantms) |
| Replicate Pearson correlation | GP | Faithful |
| MAD filter (10/20/30/50 %; YP 100 %) × k; 100 NMF runs; cophenetic; consensus; silhouette (R package NMF) | Brunet multiplicative-update NMF, 100 random starts, consensus matrix, cophenetic correlation, consensus silhouette (SI). Hierarchical clustering via SciPy (GP). Grid k = 2–5. | Faithful re-implementation of R NMF's default algorithm. Random seeds differ. |
| Integrative clustering (ConsensusClusterPlus, 500 reps) | Binary subtype × sample table; 500 resamplings of 80 % of samples; average-linkage hclust on 1 − Pearson; consensus (SI) | Faithful re-implementation |
| GO-CC landscape (Fig. 1B) | EBI QuickGO human annotations, term plus descendants (EXT data) | Faithful in spirit (GO release differs) |
| GSEA 4.0.3, Broad gene sets | GSEA with S2N metric, weighted KS ES, NES, nominal p, FDR (SI). Run with both phenotype permutation and gene-set permutation (1,000 each). MSigDB v7.1 Hallmark + KEGG (EXT data from r-msigdbr 7.1.1). Features collapsed per gene by max. | Faithful algorithm. **The permutation type used by the authors is unknown.** |
| WGCNA | Soft threshold (scale-free R² ≥ 0.8), unsigned adjacency, TOM, average linkage, static cut at 99 % of height range, eigengene merge at 0.25 (SI) | **Simplified**: no dynamic hybrid tree cut |
| limma / ANOVA, BH | limma-style empirical-Bayes moderated t, re-implementing fitFDist and the trigamma inverse (SI). One-way ANOVA (GP). BH (SI). | Faithful |
| GO analysis on geneontology.org | Hypergeometric ORA against MSigDB v7.1 GO BP (SI) | Approximate (different GO release and test implementation) |
| PTM-SEA (GenePattern, PTMsigDB) | ssGSEA-style single-sample scores of PhosphoSitePlus kinase–substrate *site* sets, then moderated t (SI) | **Approximation**: PTMsigDB was not accessible |
| Integrative network (Cytoscape 3.9.1) | Differential tables at the paper's thresholds (\|log2FC\| > 1, adj.P < 0.05). Named-protein checks. Hallmark/KEGG ORA. | Network drawing not reproduced. Content checked. |
| InKA web server (YP) | INKA-like score √(kinase-centric × substrate-centric), using summed linear pY intensities of the kinase's own sites and of its PhosphoSitePlus substrates; tyrosine kinases only (SI) | **Approximation**: no NetworKIN predictions, no activation-loop weighting, intensities instead of spectral counts |
| PhosMap: mean fold, KSEA, MLR × raw / protein-normalised PP | Mean substrate log-fold, KSEA z-score, ridge-stabilised multilinear regression (SI). Protein normalisation with quantms WP cell-line means. Kinase–substrate network: PhosphoSitePlus via PhosR 1.8 (EXT data). Calls: t-test P < 0.05 and \|difference\| > 1. | **Approximation**: PhosMap's own kinase–substrate DB and MLR details are unknown |
| Kinase classification (UniProt / PSP) | Manning classification shipped with PhosR 1.8 (EXT data) | Approximate |
| Machine learning, DepMap / GDSC / CCLE / cohort mining, survival, wet-lab | **Out of scope**: machine learning was excluded by the prompt. depmap.org / cBioPortal are not reachable from this environment. | Not attempted |

Data-only external resources (no external code executed): MSigDB v7.1 sets inside the conda package `r-msigdbr 7.1.1`; PhosphoSitePlus human kinase–substrate list and Manning kinase classification inside `bioconductor-phosr 1.8.0`. Both were decoded with a generic R-serialisation reader (`rdata`). GO-CC annotations came from EBI QuickGO. **These come from different releases than the authors used**, which is a source of discrepancy for every annotation-based result.

---

## 4. Results

### 4.1 Data processing and QC (Fig. S1)
- **quantms WP:** 6,033 ± 233 protein groups per run (range 5,509–6,436); 8,152 in total; 5,565 after the ≥ 2/3 completeness filter (5.2 % missing values imputed). Paper: 6,091 proteins identified; published matrix 5,677.
- **Replicate correlation** (median within-line Pearson r): quantms WP 0.971 (min 0.937); published WP 0.936; PP 0.825; YP 0.716. Paper: "strong consistency". `figures/S1C_replicate_correlation.png`.
- **quantms vs published WP:** 4,725 shared protein groups. Per-protein Pearson r of cell-line means has a median of 0.83, and 88 % of proteins have r > 0.5. Per-sample r has a median of 0.81. `figures/S1_wp_concordance_quantms_vs_published.png`.
- **Feature counts match the paper's arithmetic:** the published matrices give exactly the paper's NMF input sizes (WP 10 % → 568; PP 20 % → 1,690 vs 1,691; YP all → 4,780). This confirms that Table S3 is the matrix the authors clustered.
- **GO-CC landscape (Fig. 1B):** counts per compartment are similar to the paper's; Spearman ρ = 0.96 (WP) and 0.81 (phosphoproteins). Two notable differences: the paper reports only 15 ER phosphoproteins (here 411), and its membrane/cytosol counts are lower. Both likely reflect GO release or term definitions; the ER value of 15 looks like a possible error in the paper. `tables/Fig1B_GO_CC_distribution.csv`.

### 4.2 Subtype identification (Fig. 2A, 4A, 4C, 5A; S2A, S4A, S4E)

| Input | Setting | Cophenetic | Mean silhouette | ARI vs paper | Notes |
|---|---|---|---|---|---|
| WP published | 10 %, k = 3 | **0.969 (grid max)** | 0.59 | **1.00** | Exact. C1 = AGS, eAGS, MKN28, N87; C2 = AZ521, SNU1750, TMK1; C3 = the other 7 lines. |
| WP quantms | 10 %, k = 3 | 0.878 | 0.35 | 0.63 | AGS and eAGS join AZ521/SNU1750; TMK1 joins the metabolism cluster. |
| WP quantms | 10 %, k = 4 (grid max 0.931) | 0.931 | 0.39 | 0.95 | Splitting TMK1 recovers the paper's partition almost exactly. |
| PP published | 20 %, k = 2 | 0.947 (max 0.958 at 10 %) | 0.71 | **1.00** | Exact |
| YP published | 100 %, k = 3 | 0.886 | 0.34 | 0.75 | Only Ocum1_R1 and Ocum1_R2 differ: the replicate split is reproduced with the labels swapped. |
| Integrative (quantms or published WP + PP + YP) | 500 reps, k = 2 | – | – | **1.00** | EMT = AGS, eAGS, AZ521, N87, MKN28, SNU1750, TMK1; Metabolism = KatoIII, NCC24, Ocum1, SNU601, SNU719, YCC3, YCCEL1 |

Model selection mostly confirms the paper: on the published matrices the paper's choices are at or very near the cophenetic maximum. For YP, the cophenetic maximum is at top 20 % / k = 2 (0.922), not "all MADs, k = 3"; that choice by the authors is not uniquely supported. The WP subtype boundary between "Cell-proliferation/EMT" (C1) and "EMT" (C2) is the least robust part: it depends on the quantification software. In contrast, the EMT/proliferation-vs-metabolism split, and every integrative assignment, is invariant to input. Figures: `Fig2A_*`, `Fig4A_*`, `Fig4C_*`, `Fig5A_*`, `S2A_S4A_S4E_cophenetic_grid.png`; tables `nmf_model_selection_grid.csv`, `subtypes_*`, `integrative_*`.

### 4.3 Functional annotation

**GSEA (Fig. 2B, 4B, 4D; `tables/gsea_concordance_with_paper.csv`).**
- **Phenotype permutation** (GSEA default) gives almost no term at FDR < 0.25, on any input. Replicates of a line are strongly correlated, so permuted labels still carve out whole cell lines and inflate the null. With 3 replicates × 14 lines, the effective sample size is about 14.
- **Gene-set permutation** reproduces most of the paper's Fig. 2B calls:

  | Input / labels | Paper calls reproduced |
  |---|---|
  | Published WP, published labels | 21/29 |
  | quantms WP, published labels | 18/29 |
  | quantms WP, reproduced labels | 16/29 |

  The metabolism cluster (C3) reproduces almost entirely: OXPHOS, fatty-acid, bile-acid and xenobiotic metabolism, adipogenesis, peroxisome, p53, KRAS-up, IFN-γ, allograft rejection. Cluster 1 reproduces EMT, E2F, G2M, mitotic spindle, TGF-β, TNF-α/NF-κB and hypoxia. PI3K-AKT-mTOR, MYC targets, apoptosis and UV-response-down are **not** reproduced for C1.
- **The authors do not state which permutation they used.** The paper's significance claims therefore cannot be checked exactly, but they are consistent with gene-set permutation.
- **PP (KEGG; immune/signalling terms for PP C2):** 5/11 reproduced (NK cytotoxicity, calcium, gap junction, GnRH, long-term potentiation). Chemokine, Fc-ε/γ, VEGF, actin and endocytosis are not.
- **YP C3:** 2/11 reproduced (JAK-STAT, ERBB). YP C1 antigen presentation is not.

**WGCNA (Fig. S2C, S4D).** The simplified implementation gives 27 WP and 28 PP modules (paper: 12 and 5), so module structure is **not** reproduced. The two strongest WP associations are:
- **M4** (r = 0.78 with WP C1): only weak vesicle-transport GO terms (FDR 0.22), not "cell migration/cell cycle".
- **M1** (1,378 proteins, r = 0.76 with WP C3): mitochondrial translation/metabolism, consistent with the paper's metabolism-associated turquoise module.

The module count depends strongly on the tree-cut algorithm, which was simplified here; this is a method limitation, not evidence against the paper.

**ANOVA + GO (Fig. S2D, S4G).** The specific novel terms the paper highlights are **not** found among the top 30 terms (FDR-ranked) for their clusters:
- "snRNA 3′-end processing" (WP C2);
- "negative regulation of response to DNA damage" (WP C1);
- "MAPK cascade" (YP C3).

Dominant themes do reproduce: WP C3 → oxidation-reduction, mitochondrial organisation and drug metabolism (FDR ≤ 1e-14); WP C2 → mRNA processing and RNA export (FDR ≤ 1e-8). Note that this ANOVA used the reproduced quantms clusters, which differ from the paper's for AGS, eAGS and TMK1.

**Integrative differential analysis (Fig. 5B).** EMT vs Metabolism (moderated t; \|log2FC\| > 1, adj.P < 0.05) gives:

| Layer | Up in EMT | Up in Metabolism |
|---|---|---|
| WP (quantms) | 110 | 424 |
| WP (published) | 144 | 269 |
| PP | 311 | 448 |
| YP | 15 | 178 |

Named examples (`tables/Fig5B_named_proteins_check.csv`):
- **Metabolism proteins:** GLUL, ALAD, ACAA1, ACAA2, GCLC, AK3, ALDH3A1 (log2FC −5.3 to −7.0), ACSL5 and AKR1A1 are all higher in Metabolism. All meet the threshold on the published WP; GLUL and AKR1A1 fall short on quantms.
- **EMT proteins:** AAMP, LGALS1, STK3 and STK4 are all higher in EMT. CCN1, TGFBI and PHLDB2 are absent from the filtered quantms matrix but significant in the published one.
- **EMT phosphosites:** TGFB1I1, CTNNB1, YAP1, ABL2, APC and PHLDB2 all meet the threshold in PP.
- **Metabolism phosphosites:** G6PD and ACSL5 pY are higher in Metabolism. GSTA2 and AKR1A1 phosphosites were not significant or not found.

Pathway ORA on quantms WP confirms the Metabolism nodes fatty-acid metabolism (FDR 2e-5 to 2e-8), glutathione metabolism (1e-4), glycolysis (0.04) and KRAS-up (0.004), and the EMT node (FDR 0.004). Wnt, TGF-β, G2M, p53, apoptosis and tight junction are **not** significant by ORA.

**PTM-SEA approximation (Fig. S5D).** CDK4 (adj.P 0.002), CDK6 (0.0004) and CDK2 (0.04) substrate sets are higher in EMT, consistent with "CDK1-2 and 4-6 signalling enriched in the EMT subset". CDK1 is in the same direction but not significant (0.15).

### 4.4 Kinase analyses
- **Kinome mapping:** 158 / 122 / 129 kinases mapped in WP (quantms) / PP / YP (paper: 198 / 193 / 140). The classification sources differ.
- **Fig. 6A** (WP and PP kinase-group shares): **not reproduced**. For example, CMGC is 56.9 % of PP kinase intensity here, against 20 % (outer ring) or 36 % in the paper. The paper is internally inconsistent: the figure gives CMGC 36 % for the inner (WP) ring, while the text attributes 36 % to PP. Intensity shares also depend on the scale used (log2 matrix vs raw intensities), which the paper does not specify.
- **Fig. 6B** (YP tyrosine-kinase families): reproduced.

  | Family | Here | Paper |
  |---|---|---|
  | FGFR | 31.6 % | 33.0 % |
  | Eph | 26.6 % | 32.9 % |
  | Src | 13.4 % | 14.7 % |
  | EGFR | 6.6 % | 8.8 % |
  | Jak | 3.7 % | 3.8 % |
  | Met | 2.9 % | 3.4 % |
  | InsR | 1.0 % | 1.2 % |

- **Outlier kinases (Fig. S6):** every example named in the paper is reproduced as the top cell line:

  | Example | Top cell line (z) |
  |---|---|
  | ERBB2 protein | N87 (z = 3.1) |
  | CDK12 protein | N87 (z = 3.0) |
  | ERBB2 pS/T sites, 8 of 9 | N87 |
  | CDK12 pS sites | N87 |
  | FGFR2 pY608 / pY586 / pY656/657 | KatoIII (z 2.5–3.4) |
  | CSNK1D S384 | MKN28 (z = 2.9) |
  | CSNK1E S389 | MKN28 (z = 2.2) |

  CDK4 and CDK6 are higher in YCCEL1 than MKN28: in the published WP, P = 1.0e-4 and 0.021, exactly matching the paper's 1e-4 and 2.14e-2; in quantms, P = 0.17 and 0.019. The *total* number of outlier kinases (union 194 vs 124) is not reproduced because "top 5 % of molecular features" is ambiguous.
- **INKA (Fig. 7A/D):** the INKA-like top tier contains EPHA2 (top-10 in 28/28 samples), ERBB2, EGFR, SRC (25/28), LCK, ABL1 and MET. Five of the paper's six first-tier kinases (SRC, ABL1, EGFR, EPHA2, MET) are in my top 8; PTK2 ranks 11th. SRC is not uniquely first. Per-line SRC scores correlate only weakly with the digitised Fig. 7D (Spearman ρ = 0.47, p = 0.09). KatoIII and N87 are the two lowest, as in the paper. The approximation lacks NetworKIN and activation-loop terms, so this is **partial** support for "SFKs are commonly activated".
- **PP kinase activity (Fig. 8A): not reproduced.** Across the 6 activity matrices:
  - 33 kinases receive at least one call.
  - Of the paper's 32 kinases, only 2 are called on the same side (CLK2 and MAPK3, both EMT) and 2 on the opposite side (MARK2 and CLK1 are called Metabolism in all 6 / 3 matrices here, but EMT in the paper).
  - **MTOR (30 PSP substrate sites in PP) is never called**, nor are MAP2K2, STK3 or MKNK2.
  - 10 of the paper's 32 kinases have no PhosphoSitePlus substrate in the PP data (PIK3CA/B, PKN2, PDGFRB, PRKACB, CIT, IRAK1, STK17A, EIF2AK1, MAP3K15), so PhosMap must have used a different or larger kinase–substrate resource.
  - The strongest reproduced signal is CDK3/4/6/9/18 → EMT (4/6 each), consistent with the PTM-SEA CDK result and the proliferation phenotype.
- **Kinome NMF and 40-kinase signature (Fig. S8B/C, 8B):**
  - NMF on 158 WP kinases (k = 2, cophenetic 0.84) recovers the integrative EMT/Metabolism split exactly (ARI = 1.00).
  - My top-40 differentially expressed kinases overlap the paper's legible list by 23/39, and hierarchical clustering on them separates the subtypes perfectly.
  - The second part is circular: the signature is selected with the labels it then separates.

---

## 5. Sources of discrepancy

1. **Upstream quantification** (Spectronaut 13 vs DIA-NN 2.5.1, imputation, completeness filter): this explains the WP C1/C2 boundary shift on quantms, while the published matrix reproduces exactly.
2. **GSEA permutation type and sample non-independence:** the dominant factor for whether the GSEA claims "reach significance". Directions are robust.
3. **Annotation releases** (MSigDB 7.1 vs the authors' Broad sets; QuickGO current GO; PhosphoSitePlus via PhosR 1.8): this affects GO-CC counts, kinome mapping, and above all kinase–substrate-based inference.
4. **Kinase–substrate resource and algorithm details for PhosMap and InKA** (not public in the paper; web tools not accessible here): the most likely cause of the Fig. 8A failure. Fig. 8A combines six weakly correlated estimators with a hard threshold, which makes it inherently unstable.
5. **Under-specified steps:** the completeness filter, the outlier definition, the WGCNA parameters, how the integrative clustering distance is defined, and the intensity scale used for kinase-family shares.
6. **Paper-internal inconsistencies:** Fig. 6A (inner/outer ring) contradicts the text; the ER phosphoprotein count of 15 is implausible.

---

## 6. Limitations
- PP and YP were **not** independently re-quantified from raw data (absent from quantms; re-searching phospho-DIA/DDA raw files was not feasible here), so their preprocessing is not tested.
- Several methods are approximations (WGCNA tree cut, INKA, PhosMap MLR, PTM-SEA via PhosphoSitePlus sets). Their non-reproduction is not evidence that the paper is wrong.
- The reference memberships and Fig. 7D values were read from figure images; small reading errors are possible.
- ML subtype transfer, cohort/survival analyses, DepMap/GDSC/CCLE mining and all wet-lab experiments were not reproduced.
- Single random seed (20261207). NMF consensus over 100 runs limits seed sensitivity, but the GSEA nulls are seed-dependent at the margin.

## 7. Conclusion
- **Successfully reproduced** (computationally, from published processed data with independent implementations):
  - the WP, PP and YP NMF subtypes;
  - the integrative EMT/Metabolism classification;
  - the metabolism and EMT/proliferation pathway character of the subtypes;
  - the named outlier kinases;
  - the YP tyrosine-kinase landscape.
- **Robust to independent re-quantification of the raw WP data:** the integrative classification and the metabolism signatures. The finer three-way WP split is **not** fully robust to it.
- **Not reproduced:** the subgroup-selective kinase-activity predictions (Fig. 8A), several specific GO/WGCNA claims, and the kinase-family pie for WP/PP. The available evidence is **insufficient** to establish them. Their therapeutic interpretation (mTOR inhibitors for EMT, MEK inhibitors for Metabolism) rests in the paper on experimental data that were outside the scope of this computational reproduction.

---

## 8. File index
- `scripts/` (run in order from the run directory with `RUN_BASE=<run dir>`):
  - `00_download.sh`, `01b_fetch_quickgo_cc.sh`: downloads
  - `01_prepare_annotations.py`: annotation tables
  - `02_build_matrices.py`: matrices and QC
  - `03_subtyping.py`: NMF and integrative clustering
  - `04_functional.py`: GSEA, WGCNA, ANOVA/limma, ORA, PTM-SEA approximation
  - `05_kinase.py`: kinase analyses
  - `common.py`: all self-implemented algorithms
  - `rdb_reader.py`: R lazy-load data reader
- `results/tables/`:
  - processed matrices (`*_log2.csv.gz`)
  - QC (`qc_data_processing.json`)
  - subtyping (`nmf_model_selection_grid.csv`, `subtypes_*.csv`, `integrative_*.csv`, `subtyping_summary.json`)
  - functional (`gsea_*`, `wgcna_*`, `anova_*`, `diff_integrative_*`, `Fig5B_*`, `S5D_*`, `functional_summary.json`)
  - kinase (`Fig6*`, `outlier_kinases_top5pct.csv`, `INKA_like_scores_YP.csv`, `Fig7A_*`, `kinase_activity_PP_*`, `Fig8A_*`, `kinases_WP_limma_EMT_vs_Met.csv`, `kinase_summary.json`)
- `results/figures/`: reproductions labelled by the paper's figure numbers (`Fig1B`, `Fig2A`, `Fig2B` × permutation type, `Fig4A–D`, `Fig5A`, `Fig6AB`, `Fig7AD`, `Fig8A`, `Fig8B`, `S1*`, `S2A_S4A_S4E`, `S2C`, `S4D`)
- `run_info/`: prompt, datasets, package versions, run metadata, input checksums
- `data_cache/` (git-ignored) and `literature/`: raw inputs; recreate with `scripts/00_download.sh`
