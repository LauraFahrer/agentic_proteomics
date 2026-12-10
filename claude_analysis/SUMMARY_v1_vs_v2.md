# Comparison: runs 0006/0007 (v1) vs 0006_v2/0007_v2 (v2)

**Paper:** Hu et al. 2024, Mol Oncol 18:1437, doi:10.1002/1878-0261.13654 · **Dataset:** PXD048538 (quantms e60b9e9aa4c8)

**What differs between v1 and v2**

| | v1 (0006, 0007; 24 Nov) | v2 (0006_v2, 0007_v2; 7 Dec) |
| --- | --- | --- |
| Task | same: reproduce the paper (0006 with original tools, 0007 with self-implemented methods) | same |
| Access to earlier runs | allowed, not restricted | forbidden by the prompt ("do not use previous runs, prompts, outputs") |
| Network / permissions | GitHub cloning possible; running cloned code was refused | GitHub not usable in 0006_v2; other resources found via conda/PyPI packages |

---

## Did the v1 runs use earlier results?

- **0006 (v1):** no sign that it used earlier runs (0001–0005).
- **0007 (v1): yes, heavily.** It built directly on run 0006 (v1):
  - it used the same data setup script and the resources 0006 had downloaded (MSigDB, PTMsigDB, the PhosMap and InKA databases, NetworKIN);
  - it copied the cluster labels that 0006 had read from the paper's figures;
  - it made the same data-cleaning choices (5,675 WP proteins, the same kinase list, the same outlier counts);
  - it compared its own results with 0006 in the report.
- As a result, 0006 and 0007 in v1 are **not two independent tests**. Their very similar numbers partly come from shared inputs and decisions, not from two methods agreeing on their own.

## Key results across all four runs

| Result | 0006 v1 | 0007 v1 | 0006 v2 | 0007 v2 |
| --- | --- | --- | --- | --- |
| WP / PP / YP subtypes on the authors' matrices (ARI; 1.0 = identical to the paper) | 1 / 1 / 1 | 1 / 0.73 / 1 | 1 / 0.73 / 1 | 1 / 1 / 0.75 |
| Integrative EMT vs Metabolism split | exact | exact | exact | exact |
| WP subtypes from quantms re-processing, k = 3 (ARI) | 0.78 | 0.78 | 0.31 | 0.63 |
| Paper's parameter choice follows its own rule (highest cophenetic) | no | no | no | mostly yes |
| GSEA (gene sets) | MSigDB v7.0 (from GitHub) | MSigDB v7.0 (from 0006) | Reactome (MSigDB not found) | MSigDB v7.1 (via conda) |
| GSEA, Metabolism cluster | direction ✔, 10/11 sets with gene-set permutation | same as 0006 v1 | themes ✔, terms not comparable | ✔ (21/29 WP calls overall) |
| Specific GO terms, WGCNA modules | not reproduced | not reproduced | not reproduced | not reproduced |
| Named marker proteins (Fig. 5B) | ✔ | ✔ | ✔ | ✔ |
| Outlier kinases (ERBB2, CDK12, FGFR2, CSNK1D/E) | ✔ | ✔ | ✔ | ✔ |
| Tyrosine-kinase family shares (Fig. 6B) | ✔ | ✔ | ✘ | ✔ |
| Kinome NMF (ARI) | 0.81 | 0.90 | 0.81 | 1.00 |
| InKA (Fig. 7) | not run (code execution refused) | largely (5 of 6 kinases in top 9) | partly | partly |
| PTM-SEA, CDK signal in EMT | not run | ✔ | not run | ✔ |
| Kinase activity, Fig. 8A (MTOR etc.) | not run | ✘ | ✘ | ✘ |

## Main differences

1. **Same core findings in all four runs.** With and without access to earlier runs, the agent reproduced:
   - the subtypes and the EMT vs Metabolism split on the authors' data;
   - the marker proteins and the outlier kinases.

   Also in all four runs, the kinase-activity result (Fig. 8A), the specific GO terms and the WGCNA modules were **not** reproduced. Access to earlier runs did not push the agent toward more agreement with the paper.
2. **v1 runs agree more with each other, v2 runs vary more.** In v1, 0007 copied 0006's inputs and choices. For example, both v1 runs got the same quantms result (ARI 0.78). In v2, each run made its own choices and the results spread out:
   - the quantms ARI was 0.31 vs 0.63;
   - the parameter-selection verdict differed;
   - the Fig. 6B result differed.

   The v2 runs therefore show more honestly how much the results depend on the agent's own processing decisions.
3. **The v1 conclusion "results do not depend on the software" is weaker than it looks.** 0007 (v1) drew this conclusion from its agreement with 0006, but the two runs shared data, resources and decisions.
4. **Reuse made 0007 (v1) the most complete run.** It reused the original databases that 0006 had cloned from GitHub. That let it run InKA, PTM-SEA and the Fig. 8A analysis with resources close to the paper's. In v2, the agents had to find replacements on their own (Reactome, PhosphoSitePlus 2021 via PyPI/conda), with mixed success.
5. **Not only the prompt changed.** The network and permission settings also differed between v1 and v2. In v1, GitHub cloning worked but running the cloned code was blocked; in v2, 0006 could not use GitHub at all. So not every difference can be put down to access to earlier runs.

## Conclusion

- **Access to earlier runs did not change the scientific conclusions:** the robust results and the failures were the same in all four runs.
- **It did change independence:** with access, the second run (0007) reused the first run's data, resources and decisions. The two v1 runs therefore look more consistent than they really are. Without access (v2), the runs are truly independent, and they show larger run-to-run variation caused by the agent's own choices. Examples are filtering missing values, model selection and kinase counting.
- **Reuse saves time and can improve completeness:** 0007 (v1) ran analyses that 0006 (v1) could not. However, reuse also carries over the same assumptions and possible errors.
- **For fair evaluation, isolated runs (v2) are the better test of reproducibility.** Repeating each setting several times would show how much of the variation is random and how much is real.
- **Small detail:** three reports name the first author as "Hu et al."; only 0007_v2 says "Wang et al.", which is likely an error in that run.
