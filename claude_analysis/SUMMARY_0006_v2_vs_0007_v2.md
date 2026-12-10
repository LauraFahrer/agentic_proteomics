# Summary and comparison: runs 0006_v2 and 0007_v2

**Paper:** Proteome-based molecular subtyping and therapeutic target prediction in gastric cancer, Mol Oncol 18:1437 (2024), doi:10.1002/1878-0261.13654
**Dataset:** PXD048538, quantms version e60b9e9aa4c8 (14 gastric cancer cell lines)
**Task (both runs):** reproduce the paper's data processing, subtype classification, functional annotation and kinase-activity analysis. The machine-learning part, cohort analyses and wet-lab experiments were out of scope.

The two prompts differ in a single instruction:
- **0006**: use the paper's original tools, packages and databases wherever possible.
- **0007**: implement the methods yourself. Only general-purpose libraries (numpy, pandas, scipy, scikit-learn, matplotlib) are allowed, plus external databases used as data.

Both runs had the same input data:
- **WP (whole proteome):** two versions. The quantms re-quantification (DIA-NN) of the raw files, and the authors' processed matrix from supplementary Table S3.
- **PP (phosphoproteome) and YP (tyrosine phosphoproteome):** only the authors' processed matrices from Table S3. quantms did not reanalyse these raw files.

All validation in both runs is computational. Neither run did any experimental validation.

---

## Run 0006_v2: original tools

**Approach:** used the R packages named in the paper (NMF, ConsensusClusterPlus, limma, WGCNA). It replaced the tools it could not reach with the closest options: gseapy with Reactome gene sets instead of GSEA 4.0.3 with MSigDB, and its own approximations of InKA and PhosMap.

**Key results**
- **Subtypes on the authors' matrices:** WP and YP reproduced exactly (ARI 1.00). PP reproduced in 39 of 42 samples (ARI 0.73; the AGS line switches cluster).
- **Integrative EMT vs Metabolism split:** reproduced exactly on the published WP matrix.
- **quantms WP subtypes:** clearly different from the paper (ARI 0.31). The run found the cause. The high-variance proteins were mostly sparsely detected, imputed proteins. When the quantms data was limited to the proteins in the published matrix, the paper's subtypes came back exactly (ARI 1.00). The result therefore depends on which proteins each software reports, not on different measured values.
- **Parameter choice:** the paper's stated rule (highest cophenetic coefficient) did **not** give the paper's settings. For WP, for example, it picked k = 5 instead of k = 3.
- **Functional analysis:** the broad themes were partly reproduced (proliferation, EMT/hypoxia, OXPHOS/fatty-acid metabolism). The paper's specific GO terms were not. WGCNA found 22 modules instead of 12.
- **Kinases:**
  - Reproduced: all named outlier kinases (ERBB2 and CDK12 in N87, FGFR2 in KatoIII, CSNK1D/E in MKN28) and the CDK4/6 p-values.
  - Partly reproduced: the InKA-like ranking (SRC in the top tier, but not ranked first).
  - Not reproduced: the YP kinase-family shares and the subtype-specific kinase activities in Fig. 8A (MTOR, CDK7, LATS1 vs STK3, MKNK2, MAP2K2).

## Run 0007_v2: self-implemented methods

**Approach:** wrote its own versions of NMF (Brunet), consensus clustering, GSEA, a limma-style moderated t-test, WGCNA, ORA, a PTM-SEA approximation, an INKA-like score and the PhosMap estimators. External resources were used only as data: MSigDB v7.1 and PhosphoSitePlus extracted from the conda/Bioconductor packages msigdbr and PhosR, and GO from QuickGO.

**Key results**
- **Subtypes on the authors' matrices:** WP and PP reproduced exactly (ARI 1.00). YP reproduced in 26 of 28 samples (ARI 0.75; the two Ocum1 replicates are swapped).
- **Parameter choice:** the paper's WP and PP settings are at or close to the cophenetic maximum, so the selection rule largely holds here.
- **quantms WP subtypes:** partly reproduced (ARI 0.63 at k = 3, 0.95 at k = 4).
- **Integrative EMT vs Metabolism split:** reproduced exactly with **both** WP inputs (28/28 samples).
- **GSEA:** with the real MSigDB Hallmark/KEGG sets, 21 of 29 of the paper's WP calls were reproduced, but only with gene-set permutation. With the GSEA default (phenotype permutation), almost nothing was significant. The paper does not say which permutation it used.
- **Not reproduced:** the specific GO terms and the WGCNA modules (27 instead of 12, with a simplified tree cut).
- **Kinases:**
  - Reproduced: all named outlier kinases, the YP tyrosine-kinase family shares (FGFR 31.6 % vs 33.0 %), and the kinome NMF (ARI 1.00).
  - Not reproduced: Fig. 8A. Only 2 of the paper's 32 kinases were called on the same side, and MTOR was never called.
- **Paper inconsistencies found:** the Fig. 6A pie chart disagrees with the paper's text, and the ER phosphoprotein count (15) is implausible.

---

## Comparison

| Step | Run 0006 (original tools) | Run 0007 (self-implemented) |
| --- | --- | --- |
| Data processing | - quantms WP: quantile normalisation, down-shift imputation, no missing-value filter<br>- PP/YP: authors' matrices | - quantms WP: quantile normalisation, ≥ 2/3 valid-value filter, low-value imputation<br>- PP/YP: authors' matrices |
| Subtype classification (tools) | R packages NMF and ConsensusClusterPlus | self-written NMF, consensus clustering, cophenetic, silhouette |
| Subtypes, published WP / PP / YP | exact / 39 of 42 samples / exact | exact / exact / 26 of 28 samples |
| Subtypes, quantms WP | different (ARI 0.31); cause found (protein set) | partly (ARI 0.63, k = 4: 0.95) |
| Integrative EMT vs Metabolism | exact (published WP), 11/14 lines (quantms WP) | exact with both WP inputs |
| Paper's parameter choice | not supported by the cophenetic rule | mostly supported |
| Functional annotation (tools) | limma, WGCNA, gseapy + Reactome, GO.db | self-written GSEA, limma-style test, WGCNA, ORA; MSigDB v7.1 as data |
| GSEA vs paper | themes partly reproduced; gene sets not comparable | 21/29 WP calls reproduced (gene-set permutation only) |
| Specific GO terms / WGCNA | not reproduced | not reproduced |
| Outlier kinases, CDK4/6 | reproduced | reproduced |
| Kinase-family shares (Fig. 6) | not reproduced | YP reproduced; WP/PP not |
| InKA (Fig. 7) | partly (own approximation) | partly (own approximation) |
| Kinase activity (Fig. 8A) | not reproduced | not reproduced |
| Unreachable resources | GSEA/MSigDB, InKA, PTM-SEA/PTMsigDB, PhosphoSitePlus website, phosmap | InKA, PhosMap, PTMsigDB, DepMap/cBioPortal (MSigDB/PSP obtained via conda packages) |

## Conclusion

- **Both runs agree on the main result:** the subtype structure and the EMT vs Metabolism split are reproducible from the authors' processed data, and so are the named outlier kinases. The subtype-specific kinase-activity predictions (Fig. 8A), which underlie the paper's therapeutic suggestions, could not be reproduced in either run.
- **Self-implementation was not worse:** run 0007 matched the paper as well as or better than run 0006 in most steps, though not in all (YP subtypes). Writing the methods itself made it easier to reach the tools' core results. It also found the original MSigDB gene sets through a package, which 0006 missed.
- **Same data and same paper, but some different conclusions:**
  - Does the paper's parameter choice follow its own rule? 0006: no; 0007: mostly yes.
  - Are the YP kinase-family shares reproduced? 0006: no; 0007: yes.
  - Are the quantms WP subtypes close to the paper? 0006: ARI 0.31; 0007: ARI 0.63.

  The causes are the choices each agent made: random seeds and NMF implementation, the missing-value filter, and how kinase shares are counted. Single runs are therefore not fully reliable, and results near a threshold should be checked over repeated runs.
- **Preprocessing matters more than the method:** in both runs, the published WP matrix reproduced the paper, while the quantms re-quantification of the same raw data changed the finer WP subtypes. Run 0006 showed that this is due to the protein set each software reports.
- **Missing method details limit reproduction:** missing-value filter, GSEA permutation type, outlier definition, kinase-substrate database and WGCNA settings are not stated in the paper. Both runs flagged these as main causes of discrepancy.
- **Inaccessible tools:** web tools and licensed databases (InKA, PTM-SEA/GenePattern, PhosMap, PhosphoSitePlus, DepMap) were not reachable in either run. This forced approximations exactly in the kinase-activity part, where reproduction failed.
- **Minor inconsistency between the reports:** 0006 cites the first author as "Hu C. et al.", 0007 as "Wang et al.". This should be checked against the paper.
