# Results and Summary: Experiment 2 (Reproduction of Hu et al. 2024)

## Overview

Goal: reproduce the analysis workflow of the publication on dataset PXD048538. The steps covered were data processing, subtype classification, functional annotation and kinase-activity analysis; the machine-learning model was excluded.

- **Run 0006 (prompt_0006):** reproduce the workflow with the **same tools** as the paper (or the closest available version)
- **Run 0007 (prompt_0007):** reproduce the workflow with **self-written code** (only general libraries such as numpy, scipy, pandas, matplotlib)

Both runs used the same input data:
- Whole proteome (WP): the authors' processed matrix (Table S3) and, as an independent check, the quantms reprocessing
- Phosphoproteome (PP) and tyrosine phosphorylation (YP): only the authors' processed matrices (Table S3), because quantms has no phospho data

## Run 0006: Original Tools

- **Tools used:** R packages NMF, ConsensusClusterPlus, WGCNA and limma, plus GSEA 4.3.2 (the paper used 4.0.3)
- **Subtypes:** the WP, PP and YP clusters and the integrative EMT/Metabolism classification are **identical to the paper** (ARI = 1.0)
- **Parameter choice:** the paper's own rule ("most stable clustering") would **not** have chosen the reported parameters
- **GSEA:** same processes found (e.g. oxidative phosphorylation and fatty-acid metabolism in Metabolism; cell cycle and EMT in EMT), but much weaker significance. The result depends on the permutation method, which the paper does not report.
- **WGCNA:** 32 / 44 modules instead of the paper's 12 / 5 (parameters not reported)
- **Kinome:** outlier kinases (ERBB2 in N87, FGFR2 in KatoIII, CSNK1D/E in MKN28) and the 40 differential kinases reproduced
- **Not run:** INKA, PhosMap (six-matrix kinase activity) and PTM-SEA. They are only available as GitHub code or web servers, and running cloned GitHub code was blocked by the session's permission system.

## Run 0007: Self-Written Code

- **Methods written from scratch:** NMF, consensus clustering, moderated t-test (validated against limma), GSEA, PTM-SEA, WGCNA-like modules, KSEA/mean/MLR kinase activity and INKA. No specialised tool was run.
- **Subtypes:** WP, YP and integrative classification **identical to the paper**. PP: the 3 AGS replicates fall into the wrong cluster (ARI 0.73), because AGS is a borderline sample.
- **GSEA, GO, outlier kinases, 40 differential kinases:** same results as run 0006
- **PTM-SEA:** CDK4 and CDK6 signatures significantly higher in EMT, which **confirms** the paper
- **INKA:** SRC, ABL1, EGFR, EPHA2 and MET among the most active tyrosine kinases, which **mostly confirms** the paper (5 of 6)
- **Kinase activity between subtypes (Fig. 8A):** **not reproduced**. MTOR, CDK7 and LATS1 (EMT) and MAP2K2, MKNK2 and STK3/4 (Metabolism) show no difference. Two plausible implementation details of the original tool were tested and do not explain the gap.

## Comparison

**Approach**

| Step | Paper | Run 0006 (original tools) | Run 0007 (self-written code) |
| --- | --- | --- | --- |
| Data processing | - Spectronaut, MaxQuant, PhosR, Perseus, proBatch | - processed data from paper (Table S3)<br>- WP also from quantms, own normalisation/imputation | - same as 0006, all steps in own Python code |
| Subtype classification | - MAD, NMF, cophenetic, silhouette, ConsensusClusterPlus (R) | - same R packages | - all methods self-written |
| Functional annotation | - GSEA 4.0.3, WGCNA, limma, GO (PANTHER web), PTM-SEA (GenePattern web) | - GSEA 4.3.2, WGCNA, limma<br>- GO enrichment approximated (PANTHER not reachable)<br>- PTM-SEA not run | - all methods self-written, including PTM-SEA |
| Kinase-activity analysis | - INKA (web server)<br>- PhosMap: mean, KSEA, MLR | - not run (GitHub code blocked) | - INKA, mean, KSEA and MLR self-written |

**Results**

| Analysis | Run 0006 | Run 0007 | Verdict |
| --- | --- | --- | --- |
| Replicate correlation | - 0.93 / 0.83 / 0.72 (paper: 0.93 / 0.82 / 0.72) | - same | reproduced |
| NMF subtypes | - WP, PP, YP identical (ARI 1.0) | - WP, YP identical<br>- PP: AGS in wrong cluster (ARI 0.73) | reproduced (AGS borderline) |
| Integrative subtypes | - identical (EMT vs Metabolism) | - identical | reproduced |
| Choice of NMF parameters | - not reproduced | - not reproduced | rule in paper unclear |
| GSEA | - same processes, weaker significance | - same | partially reproduced |
| WGCNA | - 32 / 44 modules (paper 12 / 5) | - 25 / 27 modules | not reproduced (parameters missing) |
| Marker proteins (Fig. 5B) | - all 16 protein-level markers confirmed | - same | reproduced |
| Outlier kinases | - ERBB2/CDK12 (N87), FGFR2 (KatoIII), CSNK1D/E (MKN28) | - same | reproduced |
| 40 differential kinases | - all 37 testable in top 40 | - same | reproduced |
| PTM-SEA | - not run | - CDK4/6 higher in EMT | reproduced |
| INKA | - not run | - 5 of 6 top kinases found | mostly reproduced |
| Kinase activity EMT vs Metabolism (Fig. 8A) | - not run | - not reproduced | not reproduced |

## Conclusion

- The **main result of the paper, the classification into EMT and Metabolism subtypes, was reproduced in both runs**, with the original tools and with self-written code
- Both runs agree with each other wherever both ran the same analysis; **the results do not depend on the software used**
- Most reproduced results also agree with the paper: marker proteins, outlier kinases, the 40 differential kinases, the CDK signal in PTM-SEA and SRC/EGFR activity in INKA
- **Not reproduced:** the subtype-specific kinase activities (Fig. 8A: mTOR in EMT, MEK in Metabolism). This finding is the basis of the paper's treatment suggestion. The evidence from the data is not sufficient to support it.
- **Main reasons for deviations:** missing details in the paper, not the software:
  - how the NMF parameters were chosen
  - the GSEA permutation method
  - the WGCNA parameters
  - the exact kinase-activity settings
- **Data limitations:** quantms only contains the whole proteome. All phospho analyses depend on the authors' processed tables, so the upstream processing (Spectronaut) could not be reproduced.
- **Accessibility issues:**
  - run 0006: original tools only on GitHub or web servers (INKA, PhosMap, PTM-SEA) could not be run (blocked by the permission system or the network)
  - run 0007: writing the methods from scratch avoided this problem
- Self-written code took more effort but made every step transparent and allowed the complete workflow to run. Using the original tools gave an exact match for the clustering, but required many installations and workarounds.
- All results are computational re-analyses of the same data. They are **not** an independent or experimental validation.
