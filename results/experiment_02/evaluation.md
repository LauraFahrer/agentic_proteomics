# Evaluation

## Using Identical or Similar Tools

## Using Self-Written Code

## Conclusion

- run 0006: using original tools and settings as far as possible
- run 0007: using self-written code

1. Subtype classification:

| Analysis | Result 0006 | Result 0007 | Verdict |
| --- | --- | --- | ---|
| NMF Clustering | - fully reproduced (ARI 1.0)<br>- NMF parameters missing (-> how was this reproduced then?) | - (partially) reproduced<br>- AGS cellline in wrong cluster<br>- PP NMF ARI: 0.73, the other 1.0<br>- NMF parameter for most stable decomposition NOT reproduced | - original tools more successful<br>- |



2. Functional analysis:

| Analysis | Result 0006 | Result 0007 | Verdict |
| --- | --- | --- | ---|
| GO | | - distribution on cellular components mostly reproduced | |
| GSEA | - same processes identified<br>- significance depend on variant of permutation method (undefined in paper)<br>- weaker significance for PP YP | - same results as in run 0006 | |
| WGCNA | - parameters not reported in paper<br>- strong deviation of identified protein modules | - strong deviation of identified protein modules<br>- strongest modules associated with subtypes | - not reproduced<br>- could depend on unclear parameters | |


3. Kinase-activity analysis:

| Analysis | Result 0006 | Result 0007 | Verdict |
| --- | --- | --- | ---|
| PTM-SEA | - not run (only as Github code available) | - CDK4- and CDK6-signatures in EMT significantly higher<br>- confirmes paper findings | - self-written code reproduced exactly (->?) |
| Kinome clustering/differential kinases | - confirms EMT/Metabolite classification<br>- ARI 0.81 vs exact split in paper<br>- differentially expressed kinases gives ARI 1.0 | - mainly reproduced -> ARI 0.90<br>- clustering of differential kinases separates subtypes completely -> ARI 1.0 | - both approaches can largly reproduce paper findings |
| Outlier kinases | - mostly reproduced, especially named examples<br>- e.g. ERBB2/CDK12 in N87, FGFR2 in KatoIII, CSNK1D S384 and CSNK1E S389 in MKN28<br>- unclear definitions in the paper | - similar to established tools<br>- named findings recovered but definition-dependend | - deviations perhaps due to unclear definitions |


- results of the paper are mainly reproduced with both approaches
- not reproduced are the subtype-specific kinase activities (mTOR in EMT, MEK in Metabolism) -> how was this reproduced/achieved in the first experiment?
- identification of missing parameter settings or unclear method description as most likely source of deviations
- for both runs the results seem to be overly successful -> probably Claude has used results from previous runs to optimize the implementations
- technical setup during the runs:
    - prompt_0006 and prompt_0007 have been run in the same chat. No other analyses have been performed in this chat so far
    - memory was disabled in the settings
- technical optimizations to disable data leakage:
    - including a configuration file for Claude to the repository to disable the access to previous prompts, results, runs and notes in the repository
    - explicitly constrain/prohibit to use any information, setup or implementation from previous runs to prevent data leakage