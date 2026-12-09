# Run 0008 – HIPPIE 3.0 protein-interaction analysis of the PXD048538 gastric-cancer cell-line proteome

*Prompt: `prompts/prompt_0008.yaml` (version 1). Analysis date: 2026-12-09. Everything here is computational. No experimental validation was done, and none of the statements below should be read as experimentally validated.*

---

## 0. Summary

| Question | Answer (short) |
|---|---|
| Does the quantms re-processing reproduce the paper's proteome-based split into EMT and Metabolism cell lines? | **Partly.** Under the paper's settings (top 10 % MAD, k = 3), the quantms whole proteome (WP) puts all 7 "Metabolism" lines into one cluster, plus TMK1 (purity 13/14). With k = 2 or with the phosphoproteome (PP), the split does **not** match the published one (ARI 0.28). My pipeline run on the *published* WP matrix gives the same 568 MAD features as the paper and the same 13/14 purity. |
| Are the paper's pathway themes reproduced? | **Mostly.** Proliferation and cell-cycle terms are up in the EMT group. Fatty-acid β-oxidation, OXPHOS / mitochondrial translation, glutathione metabolism and MHC-I antigen presentation are up in the Metabolism group (GSEA q < 0.05). **Not reproduced:** GO "epithelial to mesenchymal transition" (q = 0.71), TGF-β signalling and ECM organisation; "positive regulation of cell migration" is higher in the *Metabolism* group. |
| Named molecules (paper Fig. 5B) | All 9 "Metabolism-up" proteins go in the claimed direction (ALDH3A1 and ACSL5 at q < 0.05). 4 of 4 quantifiable "EMT-up" proteins go in the claimed direction, none significant. Phosphosite claims were mostly not testable: most named proteins had no quantified site. |
| Outlier kinases | Reproduced: ERBB2 and CDK12 in N87 (protein and phosphosite, rank 1/14), FGFR2 in KatoIII (activation-loop pY656/pY657 detected **only** in KatoIII), CSNK1D/E protein and phosphorylation highest in MKN28, CDK6 higher in YCCEL1 than MKN28. |
| HIPPIE networks per cell line | 14 detection-constrained networks with 73–81 k high-confidence (HC) edges each. They are **almost identical** (edge-set Jaccard 0.75–0.90). Differences mostly reflect how many proteins were detected in each line. |
| Hubs | The 78 top-1 % hubs (CUL3, TP53, YWHAx, HSPA8, KRAS, EGFR, VCP, BRD4, …) are explained by HIPPIE's literature-wide degree (Spearman 0.96). This is study bias, not cell-line biology. No hub changes degree between subtypes (q > 0.9). |
| Modules | 12 Leiden modules (modularity 0.45; seed stability ARI 0.65). Two differ between subtypes (q < 0.05): M06 (mitochondrial gene expression, higher in Metabolism lines) and M10 (RNA Pol II transcription, higher in EMT lines). |
| Differential sub-networks | Proteins that differ between subtypes are **not** more interconnected in HIPPIE than random protein sets (permutation p = 0.22–0.71). Only small components exist (≤ 5 proteins with HC edges). |
| Interactions linked to subtypes | Candidates where both partners are detected in nearly all lines of one subtype and at most one line of the other: **ITGA5–ITGB1** (0.966) and **ITGA5–FN1** (0.899) in EMT lines; **HNF1A–PCBD1** (0.963), **HNF1A–EP300**, **IFNGR1–STAT1** (0.897) and **IGF1R–PIK3R1** (0.966) in Metabolism lines. These are hypotheses about *co-detection*, not evidence that the interactions occur. |
| Phosphorylation integration | Weak. With cell lines as the statistical unit, only 4 phosphosites reach q < 0.05 (all higher in Metabolism lines, e.g. NEDD4L S342 and S303, PLCH1 S1307). Eight HC kinase–partner edges involve a differentially phosphorylated partner (7 of them are NEDD4L). These are hypotheses only. |

**Overall verdict.** On the reprocessed data, the main biological conclusion of the paper — a metabolic/immune-like subgroup versus a proliferative subgroup — is **partially supported**. The "EMT" label is **not** supported by EMT-specific gene sets. The paper itself did not do a HIPPIE network analysis, so all network results here are new. They are **descriptive and hypothesis-generating**. Because HIPPIE edges carry no cell-type context, they mostly reflect proteome coverage and literature bias, not cell-line-specific wiring.

---

## 1. Data and sources

| Item | Source | Notes |
|---|---|---|
| Whole proteome (WP, **primary**) | quantms `PXD048538/e60b9e9aa4c8` (recipe `quantmsdiann-2.5.1-enterprise-qpx1.1.4-proteome-run-20260928`), downloaded from `browse.quantms.org` | DIA-NN, 42 runs = 14 cell lines × 3 replicates; protein-group "LFQ" intensities; UniProt reviewed FASTA (canonical sequences only). |
| Phosphoproteome (PP, **supplementary**) | quantms `PXD048538/41b03dd48c8b` (recipe `...-rerun-20260925`), runs `Gastric_PP_DIA_*` | **The prompt names version e60b9e9aa4c8, which contains no phospho data.** To answer the phosphorylation tasks at all, I used the second quantms version of the same project, which holds the PP DIA runs. All PP results are therefore from a different quantms version and are flagged as supplementary. |
| Tyrosine phosphoproteome (YP) | not available in quantms | The DDA MaxQuant YP data from the paper were **not reprocessed**, so YP-based analyses (YP clustering, INKA, Src) could not be reproduced. |
| Publication | Hu C, *et al.* (2024) *Mol Oncol* 18:1437, doi:10.1002/1878-0261.13654, PMC11161736 (full text from PMC; supplementary files from Europe PMC) | Table S3 (processed WP/PP/YP matrices) was used **only** to tell pipeline effects from data effects. |
| PPIs | **HIPPIE v3.0** (`HIPPIE-current.txt.gz`, `HIPPIE-current.mitab.txt.gz`, `techniques_scoring_3.0.tsv`) from cbdm-01.zdv.uni-mainz.de | 1,179,347 records; 70,913 isoform-specific records; 5,340 self-interactions. |
| Annotations | UniProt REST (reviewed human: GO BP/CC, Reactome cross-references with pathway names, kinase keyword); QuickGO REST for GO ancestor propagation (is_a, part_of) | MSigDB Hallmark/KEGG, CORUM and PhosphoSitePlus were **not reachable**, so the paper's Hallmark/KEGG GSEA, PTM-SEA and kinase–substrate analyses could not be repeated directly (see §7). |

Downloaded inputs are not committed; the scripts fetch them (see §8).

---

## 2. Methods (independent re-implementation, Python)

1. **Matrices** (`01_build_matrices.py`).
   - WP: protein groups with run-level and global q ≤ 0.01; decoys and contaminants removed; log2 intensities.
   - Detection per cell line = quantified in ≥ 2 of 3 replicates.
   - Analysis matrix: ≥ 70 % valid values over the 42 runs, quantile normalisation, then down-shifted normal imputation (1.8 SD shift, 0.3 SD width).
   - PP: phosphopeptide precursors with a unique protein mapping. Sites are placed on the protein via `pg_positions`, and the intensities of all precursors carrying a site are summed (as in the paper). Non-S/T/Y assignments (141) were removed. Same filtering, normalisation and imputation as WP.
   - *DIA-NN site-localisation probabilities are not present in the QPX feature table, so sites were **not** filtered for localisation confidence.*
2. **Subtyping** (`02_subtyping.py`).
   - Top x % features by mean absolute deviation (x = 10, 20, 30, 50).
   - Rows centred, then split into positive and negative parts so NMF gets non-negative input. NMF (scikit-learn), 100 random starts, consensus matrix, cophenetic correlation, k = 2–5.
   - Sensitivity check on uncentred log2 values.
   - Cell-line labels by majority vote over replicates.
   - Integrative clustering: binary subtype table (WP k = 3 + PP k = 2) → 500 × 80 % resampled average-linkage (Jaccard) consensus, k = 2.
   - Everything was repeated on the published Table S3 matrices.
3. **Differential analysis** (`03_differential.py`).
   - Published integrative labels (EMT: AGS, eAGS, AZ521, MKN28, N87, SNU1750, TMK1; Metabolism: KatoIII, NCC24, Ocum1, SNU601, SNU719, YCC3, YCCEL1).
   - **Statistical unit = cell line** (mean of replicates, n = 7 vs 7). Moderated t-test (limma-style empirical Bayes, implemented here) and Benjamini–Hochberg correction.
   - PP was also tested after subtracting the parent protein level ("protein-adjusted").
   - Preranked GSEA (running-sum statistic, 2,000 gene-set permutations) on GO BP and Reactome; over-representation analysis (ORA) on significant proteins.
4. **Networks** (`04_ppi_networks.py`).
   - HIPPIE records collapsed to canonical protein pairs (isoform suffix removed; the maximum score kept; isoform-specific records flagged and listed).
   - Confidence classes: **HC ≥ 0.72** (primary), **MC 0.63–0.72** (reported separately, dashed in figures), low < 0.63 (excluded from networks).
   - A cell-line network has a node for each protein detected in that line and a HIPPIE edge where both partners are detected.
   - Hubs: top 1 % degree in the HC network of all detected proteins, compared against HIPPIE-wide degree.
   - Modules: Leiden (modularity, weighted by HIPPIE score) on the pan-line HC network; modules ≥ 15 proteins; seed stability (20 seeds); ORA per module; module score = mean z-score of members per cell line; moderated t between subtypes.
   - Co-abundance of interaction partners (Spearman across 14 lines) is reported **only as a correlation-based annotation**.
   - Differential sub-networks: HIPPIE edges among proteins that differ between subtypes, tested against random node sets (300 permutations).
   - Complexes: GO CC descendants of "protein-containing complex" (GO:0032991), 5–60 quantified members, required to have ≥ 1 internal HC edge.
   - Subtype-associated *detection* of edges: both partners detected in ≥ 6/7 lines of one subtype and ≤ 1/7 of the other.
5. **Extra checks** (`05_extra_checks.py`): quantms vs published concordance, a pseudo-replication sensitivity test, and specific kinase claims.

---

## 3. Reproduction of the published workflow

### 3.1 Data overview and QC
- Quantms WP: **8,152 protein groups** (q ≤ 0.01) versus 6,091 proteins in the paper (Spectronaut); 7,977 are detected in at least one cell line. **5,388** pass the ≥ 70 % filter (paper: 5,677 in Table S3).
- Quantms PP: **20,908 S/T/Y sites** (16,696 S / 3,606 T / 606 Y); 6,677 pass the ≥ 70 % filter (paper: 8,452 sites in Table S3).
- Replicate reproducibility (Fig. 02): median within-cell-line Pearson r is 0.980 for WP (minimum 0.954) and 0.910 for PP, against 0.886 and 0.771 between cell lines. This is consistent with the paper's "strong consistency between biological replicates".
- Concordance with the published WP matrix (Fig. 12): 4,565 shared proteins; median per-protein Spearman across lines 0.81; EMT-vs-Metabolism log2 fold changes correlate at r = 0.86.

Figures: `01_qc_ids_per_run.png`, `02_qc_correlation.png`, `12_concordance_quantms_vs_published.png`.

### 3.2 NMF subtyping (`02_nmf_survey.tsv`, `02_subtype_assignments.tsv`, Fig. 03)

| Input | Paper setting | Cophenetic | Agreement with published integrative EMT/Metabolism |
|---|---|---|---|
| WP published matrix (my pipeline) | top 10 % (568 features — the same number as in the paper), k = 3 | 0.99996 | Metabolism lines + N87 in one cluster; EMT lines split 5 + TMK1. Purity 0.93 |
| WP quantms | top 10 % (539), k = 3 | 0.991 | All 7 Metabolism lines + TMK1 in one cluster; the other 6 EMT lines in two clusters. Purity 0.93 |
| WP quantms / published, k = 2 | – | 0.98 / 0.9999 | ARI 0.28 / 0.71 |
| PP quantms | top 20 %, k = 2 | 0.969 | ARI 0.28 (AGS, MKN28, N87 group with the Metabolism lines) |
| PP published matrix (my pipeline) | top 20 % (1,690 features; paper: 1,691), k = 2 | 0.971 | ARI 0.14 (ARI 0.71 at top 10 %) |
| Integrative (WP + PP quantms) | – | – | ARI 0.28 |
| Integrative (WP + PP published inputs) | – | – | ARI 0.47 (no YP layer available) |

**Interpretation.**
- The WP separation of the 7 Metabolism lines is robust: it holds across both data sources and both pipelines.
- The PP-based k = 2 split, and hence the integrative split, is **not robust** to the choice of MAD fraction or processing. My pipeline does not reproduce it even on the authors' own PP matrix at their parameters, except at 10 % MAD. The paper's integrative result also depended on the YP layer, which I could not include.
- Cophenetic values are ≥ 0.9 for almost all settings. They do not discriminate between k values, so choosing parameters by "most stable k" leaves considerable freedom.

### 3.3 EMT vs Metabolism differences (`03_*`)
- Cell-line level (n = 7 vs 7): **57 proteins** at q < 0.05 and |log2FC| > 1 (4 up in EMT, 53 up in Metabolism), and **4 phosphosites** (all up in Metabolism). Three sites remain after protein adjustment.
- *Pseudo-replication check:* treating the 3 injections per line as independent samples inflates the count to **478 proteins** (1,705 at q < 0.05). Large differential lists obtained by treating replicates as independent should be read with this in mind.
- Of the significant proteins, 33 overlap with the same test on the published matrix (53 vs 77).
- Top Metabolism-up proteins: AGR2 (−7.0), ALDH3A1 (−6.9), BDH1, ACSL5, EPHB2, PRR15, KALRN, DGAT1, ABCC3. EMT-up proteins: HEXIM1, CAMSAP2 (small set).
- **GSEA** (q < 0.05; Fig. 05; `03_gsea_prerank_EMT_vs_Metabolism.tsv`):
  - Metabolism-up: mitochondrial translation, respiratory chain and complex IV assembly, fatty-acid (β-)oxidation, carboxylic-acid catabolism, glutathione metabolism, MHC-I antigen processing and presentation, ephrin signalling, positive regulation of cell migration.
  - EMT-up: cytoplasmic translation and ribosome biogenesis, mRNA processing and transcription elongation, cell-cycle checkpoints, DNA replication.
  - No PP gene set reached q < 0.05.
  - Paper consistency: the metabolism, immune and proliferation themes **agree**. The **EMT, TGF-β, Wnt, Hippo and ECM themes are not supported** (GO EMT NES 0.94, q 0.71; TGF-β receptor signalling q 0.94; Wnt and Hippo regulation q > 0.8).
  - Caveat: Hallmark and KEGG sets were not available, so this comparison is not set-for-set.
- **Named molecules** (paper Fig. 5B, `03_named_molecules_Fig5B_check.tsv`):
  - Protein, Metabolism-up: 9/9 in the claimed direction, 2 significant (ALDH3A1, ACSL5).
  - Protein, EMT-up: 4/4 quantified in the claimed direction (LGALS1 +2.9, STK3 +1.3, AAMP +0.8, STK4 +0.4), none significant. CCN1, TGFBI and PHLDB2 fail the 70 % filter.
  - Phospho, EMT-up: CTNNB1, YAP1, ABL2 and APC sites are higher in EMT lines (ABL2 S620 p = 6.5e-5, q = 0.051). TGFB1I1 and PHLDB2 have no quantified sites.
  - Phospho, Metabolism-up: no quantified sites for any of the 5 named proteins.
- **Outlier kinases** (`03_outlier_kinase_check.tsv`, `05_extra_checks.json`):

| Paper claim | Quantms result |
|---|---|
| ERBB2 high in N87 | Protein z = 3.25 (rank 1/14); ERBB2 T1060 site z = 3.12 (rank 1) |
| CDK12 high in N87 | Protein z = 3.04 (rank 1); CDK12 S385 site rank 1 |
| FGFR2 high in KatoIII | Protein detected in 5 lines (KatoIII log2 26.1 vs 19.8–21.0 elsewhere). Activation-loop **Y656/Y657** detected only in KatoIII; S453/T454 strongly higher in KatoIII |
| CSNK1D S384 / CSNK1E S389 high in MKN28 | CSNK1D and CSNK1E proteins rank 1 in MKN28. CSNK1E S389 is highest in MKN28 (detected in 2 lines). CSNK1D S384 is not detected; the nearby S382 (and S356, T352) are highest in MKN28. Positions depend on site placement and isoform numbering |
| CDK4/CDK6 higher in YCCEL1 than MKN28 | CDK6 +1.89 log2 (p = 0.019, injection-level t-test as in the paper); CDK4 +1.00 (p = 0.18, not significant) |

---

## 4. HIPPIE 3.0 network analyses (new, not in the paper)

### 4.1 Coverage
- HIPPIE has 1,103,566 unique canonical pairs: 222,451 HC, 289,431 MC and 591,684 low.
- Among the 7,977 detected proteins: **101,525 HC edges** (7,621 proteins with at least one HC edge) and **123,065 MC-only edges**. Only 13 detected proteins are absent from HIPPIE.
- **Isoforms:** 18,454 of the HC edges come from isoform-specific HIPPIE records. However, DIA-NN quantified canonical protein groups only (no isoform-level groups in the data). Isoform-specific interactions therefore **cannot be matched to isoform-resolved measurements**. They are listed for the differential proteins in `04_isoform_specific_edges_touching_diff_proteins.tsv` (211 edges, isoform accessions given).
- Every edge table reports the HIPPIE score, confidence class, source databases, detection methods and PMIDs.

### 4.2 Cell-line networks (`04_cell_line_network_stats.tsv`, `04_cell_line_network_edges_HC_MC.tsv.gz` [regenerable], Figs 06–07)
- Each line has 5,681–6,339 detected proteins and **73,282–81,464 HC edges**: 156–174 k edges with MC included, mean HC degree about 26, and a single giant component.
- The number of edges is almost a linear function of the number of detected proteins (Fig. 06). Network "size" differences between lines are therefore detection-depth differences.
- Edge-set Jaccard similarity is 0.75–0.90 for every pair of lines. It is slightly higher within subtypes than between them (0.815 vs 0.806; label-permutation p = 0.026): a very small effect.
- **There is no basis for claiming cell-line-specific interactions.** HIPPIE edges are context-free, and an edge "missing" from a line only means that a partner was not detected there.

### 4.3 Hubs (`04_hubs_degree_HC.tsv.gz`, `04_hub_degree_by_subtype.tsv`, Fig. 08)
- Top-1 % hubs (degree ≥ 198, n = 78): CUL3 (710), MAPT (641; detected in only 3 lines), TP53, YWHAG, ANLN, HSPA8, HTT, KRAS, VCP, BRD4, EGFR, NPM1, histones H3/H4, RPA1-3, STAU1, 14-3-3 isoforms, CDC42, ATG16L1.
- Degree in the detected network correlates with HIPPIE-wide degree at Spearman **0.96**. Hub status reflects how intensively a protein has been studied, not anything specific to this dataset.
- No hub differs significantly in abundance between subtypes, and no hub's per-line degree differs between subtypes (all q > 0.9). Hub analysis therefore yields **no subtype-specific insight**.

### 4.4 Functional modules (`04_modules_HC_leiden.tsv`, `04_module_enrichment_GO_Reactome.tsv.gz`, Fig. 09)
- 12 modules of ≥ 15 proteins (modularity 0.45). Median ARI against 20 other Leiden seeds is **0.65**, so module boundaries are only moderately stable.
- 11 of 12 modules show co-abundance across lines above random sets (permutation p < 0.05). Effect sizes are small (mean Spearman 0.01–0.19). The highest values are for ribosome biogenesis (M08, 0.19), mitochondrial gene expression (M06, 0.16) and mRNA metabolism (M07, 0.14), i.e. stable complexes.
- **Modules that differ between subtypes** (moderated t on module scores, n = 7 vs 7):
  - **M06, mitochondrial gene expression / translation** (619 proteins, 4,839 HC edges, mean score 0.83): higher in Metabolism lines (Δz = −0.59, q = 0.0035). Matches the GSEA OXPHOS and mitochondrial-translation signal; highest in NCC24 and lowest in SNU1750.
  - **M10, RNA Pol II transcription initiation / APC-Cdc20** (222 proteins): higher in EMT lines (Δz = +0.35, q = 0.029).
  - Trends at q ≈ 0.06: M08 ribosome biogenesis and M07 mRNA metabolism, higher in EMT lines. YCCEL1 has strongly negative scores for these modules.
- No module is enriched for differentially phosphorylated proteins; too few sites are significant.

### 4.5 Edge co-abundance (correlation-based; Fig. 10)
- Median Spearman across the 14 lines: **HC 0.147**, MC 0.073, low-confidence 0.059, random pairs 0.002. HC > MC (p ≈ 0) and HC > random (p ≈ 0).
- So higher HIPPIE confidence goes with stronger co-abundance of the partners, as expected if many HC edges reflect stable complexes.
- This is used **only** as a plausibility annotation, never to infer edges.

### 4.6 Interactions and complexes associated with differential abundance
- **Differential sub-networks** (`04_differential_subnetworks.tsv`, Fig. 11):
  - Strict set: 49 Metabolism-up and 4 EMT-up proteins in the network, with only 7 HC edges among them (null mean 9.0, p = 0.66). Lenient set (q < 0.10): 83/13 proteins, 10 HC edges (p = 0.71).
  - **Differential proteins do not form connected HIPPIE neighbourhoods more than expected by chance.**
  - Largest HC components (Metabolism-up): AGR2–MDH2 (0.817), AGR2–ASPH (0.762), ASPH–MCU (0.827), ASPH–TNFRSF10B (0.762); and HMGCL–ACADVL (0.827), ACADVL–MRM1 (0.817), MRM1–ATPAF2 (0.871), MRM1–COQ8A (0.762).
  - The MC extension adds DGAT1, TSPAN15, ACSL5 and THEM6 (dashed edges).
- **Complexes** (GO CC complexes with HIPPIE support; `04_complexes_GO_CC_EMT_vs_Metab.tsv`): 18 of 348 differ at q < 0.05.
  - Higher in Metabolism lines: oxoglutarate dehydrogenase / TCA enzyme complexes, respiratory complex IV, cytochrome complex, MICOS, ubiquinone biosynthesis, calcium channel complex.
  - Higher in EMT lines: PAF1 complex, eIF3, origin recognition complex, signal recognition particle, CDK holoenzymes, COP9 signalosome, transcription-elongation complexes.
  - These complexes have high internal HC density (e.g. eIF3: 79 edges, density 0.87, mean score 0.93) and positive member co-abundance (0.2–0.66). This supports the view that **whole assemblies shift together**, which is compatible with mitochondrial-respiration versus growth/translation programmes.
- **Interactions whose co-detection is subtype-associated** (`04_subtype_detection_differential_edges_HC.tsv`; 83 EMT-associated, 162 Metabolism-associated):
  - EMT lines (7/7 vs 1/7): **ITGA5–ITGB1** (0.966) and **ITGA5–FN1** (0.899). This is the clearest EMT-compatible signal in the data, through α5β1 integrin and fibronectin. It is driven by detection of ITGA5 and FN1 in EMT lines.
  - Metabolism lines (7/7 vs 0–1/7):
    - **HNF1A–PCBD1** (0.963) and **HNF1A–EP300** (0.873): HNF1A is an intestinal/gastric epithelial differentiation transcription factor.
    - **GATA4–EP300** (0.856).
    - **IFNGR1–STAT1** (0.897, 6/7 vs 0/7): compatible with the paper's "immune" feature of this group.
    - **IGF1R–PIK3R1** (0.966), PIK3R1–PIK3CA (0.966), ERBB2–EFNB1 (0.931).
    - Several AGR3 edges.

### 4.7 Phosphorylation overlay (supplementary PP data)
- `04_edges_with_differential_overlay.tsv.gz` annotates every HC/MC edge touching a differential protein or site with protein fold changes and the best phosphosite fold change (raw and protein-adjusted).
- HC kinase–partner edges whose partner carries a differential site (`04_kinase_partner_edges_with_diff_phospho_HC.tsv`; 8 edges): WNK1, TNK2, RAF1, BRAF, PIK3CA, MAP3K2 and EGFR with **NEDD4L** (S342: −4.67, protein-adjusted −3.85, q = 0.029; S303: −2.32), and EGFR–PLCH1 (S1307).
  - Most of these edges come from BioGRID affinity-capture data. **A physical interaction does not show that the kinase phosphorylates that site.**
  - These are low-priority, hypothesis-only leads.

---

## 5. Hypotheses (computational, untested)

1. **H1 – A mitochondrial programme defines the "Metabolism" cell lines at the complex level.** The M06 module (mitochondrial translation, 619 proteins) and the OGDH, complex IV and MICOS complexes are coordinately higher in KatoIII, NCC24, Ocum1, SNU601, SNU719, YCC3 and YCCEL1. Testable: Seahorse oxygen-consumption rate, mitochondrial-translation inhibitors (e.g. tigecycline, doxycycline) or mitoribosome knockdown, comparing the two groups. Evidence: proteome only. *Not novel in a broad sense* (OXPHOS-high GC subgroups are described in the literature); new here is the complex- and network-level resolution in these lines.
2. **H2 – HNF1A-centred transcriptional complexes (HNF1A–PCBD1, HNF1A–EP300, GATA4–EP300) mark the Metabolism group**, consistent with intestinal-type, glandular differentiation. Testable: HNF1A/GATA4 knockdown and the effect on ALDH3A1, ACSL5 and AGR2 expression. Caveat: the evidence is co-detection of HIPPIE partners, not interaction in these cells.
3. **H3 – α5β1 integrin–fibronectin (ITGA5–ITGB1–FN1) is the only interaction-level EMT-like feature of the "EMT" group.** Testable: surface ITGA5 flow cytometry and fibronectin-adhesion or migration assays. GO-level EMT enrichment was absent, so the "EMT" label may overstate the mesenchymal state.
4. **H4 – IFNGR1–STAT1 co-expression in Metabolism lines** supports the paper's "immune mimicry" observation. Testable: IFN-γ stimulation and measurement of pSTAT1, MHC-I induction.

The evidence for H2–H4 is **insufficient** to claim functional interactions. It relies on protein detection and HIPPIE literature edges.

---

## 6. Limitations

- **Data**
  - Version e60b9e9aa4c8 contains only the whole proteome. PP comes from a different quantms version (41b03dd48c8b), and YP is not reprocessed at all.
  - PP sites lack localisation-probability filtering.
  - Protein-level quantification is canonical only, so HIPPIE's isoform-specific information cannot be used quantitatively.
  - The ≥ 70 % valid-value filter removes lineage-restricted proteins (e.g. FGFR2, TGFBI, CCN1, PHLDB2), which are exactly the kind of proteins that drive subtype differences. Detection tables keep them for the network part.
- **Statistics**
  - n = 7 vs 7 cell lines gives limited power; the replicate-level test shown in §3.3 is pseudo-replicated.
  - Subtype labels were taken from the paper, so the test is not independent of the paper's clustering.
  - Module boundaries are moderately unstable (ARI 0.65).
- **PPI inference**
  - HIPPIE edges are context-free, literature-derived and biased towards well-studied proteins (degree correlation 0.96).
  - No edge here demonstrates that an interaction occurs in a given cell line or subtype. Co-abundance is correlation, and phosphorylation-to-kinase links are not substrate evidence.
  - MC edges are always marked and were never used for the primary statistics, except in the explicitly labelled "HC+MC" variants.
- **Resources not reachable** from this environment: MSigDB (Hallmark/KEGG), CORUM, PhosphoSitePlus, PTM-SEA, InKA, DepMap/GDSC, cBioPortal. The kinase-activity, drug-sensitivity, patient-cohort and survival parts of the paper were **not** reproduced. Wiley's site refused automated access, so the paper was read from PMC.
- **Validation:** all results are computational. The paper's experimental validations (western blots, inhibitor assays) were not repeated and are not supported or contradicted by this analysis.

---

## 7. Agreement with the publication — checklist

| Paper result | Status |
|---|---|
| Replicate consistency | ✅ reproduced |
| WP NMF top 10 % MAD k = 3 (568 proteins) | ✅ feature count identical on the published matrix; ⚠️ clusters partly reproduced (Metabolism cluster yes; EMT lines split differently, TMK1 differs) |
| PP NMF k = 2 = WP1 + 2 vs WP3 | ❌ not reproduced (ARI 0.14–0.28; parameter-sensitive) |
| Integrative S1/S2 | ⚠️ partial (ARI 0.28 quantms, 0.47 published inputs, without YP) |
| Metabolism/immune features of S2 | ✅ reproduced (FA oxidation, OXPHOS, glutathione, MHC-I) |
| Proliferation features of S1 | ✅ reproduced (cell cycle, DNA replication, translation) |
| EMT/TGF-β/Wnt/Hippo features of S1 | ❌ not reproduced with GO/Reactome (Hallmark not available) |
| Fig. 5B named proteins | ✅ directionally consistent (13/13 quantifiable), mostly not significant at cell-line level |
| ERBB2/CDK12 (N87), FGFR2 (KatoIII), CSNK1D/E (MKN28) outliers | ✅ reproduced |
| CDK4/CDK6 YCCEL1 > MKN28 | ✅ CDK6; ⚠️ CDK4 not significant |
| YP/INKA/Src, PTM-SEA, kinase-activity, DepMap/GDSC, cohort and survival analyses | ⛔ not reproducible here (data or resource unavailable) |

---

## 8. Reproducibility

- Scripts are in `scripts/`; run them in order: `00_annotations.py`, `01_build_matrices.py`, `02_subtyping.py`, `03_differential.py`, `04_ppi_networks.py`, `05_extra_checks.py`.
- They expect the downloaded inputs in `data/` (quantms e60b9e9aa4c8), `data_alt/` (quantms 41b03dd48c8b), `hippie/` (HIPPIE v3.0 files) and `paper/supp/` (Europe PMC supplementary zip for PMC11161736) next to `scripts/`. Downloaded inputs and the derived Table S3 copies (`00_published_*`) are not committed.
- File SHA-256 values for the quantms inputs are listed in the quantms `provenance.json`.
- Random seeds are fixed (NMF seeds 0–99, Leiden seed 42, numpy seeds).
- Python 3.13, pandas 3.0, scikit-learn, networkx, python-igraph, leidenalg, scipy.
- One large regenerable table (`04_cell_line_network_edges_HC_MC.tsv.gz`, 38 MB) is not committed. It can be rebuilt from `04_detected_proteome_HIPPIE_edges_all_conf.tsv.gz` and `01_wp_detected_per_cell_line.tsv.gz`, or by re-running `04_ppi_networks.py`.
