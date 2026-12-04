# Evaluation

## Using Identical or Similar Tools

## Using Self-Written Code

## Conclusion

1. Subtype classification:

| Analysis | Result 0006 | Result 0007 | Verdict |
| --- | --- | --- | ---|
| NMF Clustering | - (partially) reproduced<br>- AGS cellline in wrong cluster<br>- PP NMF ARI: 0.73, the other 1.0<br>- NMF parameter for most stable decomposition NOT reproduced | | |



2. Functional analysis:

| Analysis | Result 0006 | Result 0007 | Verdict |
| --- | --- | --- | ---|
| GO | - distribution on cellular components mostly reproduced |
| GSEA | - same processes identified<br>- significance depend on variant of permutation method (undefined in paper)<br>- weaker significance for PP YP | | |
| WGCNA | - parameters not reported in paper<br>- strong deviation of identified protein modules<br>- strongest modules associated with subtypes | | |


3. Kinase-activity analsis:
| PTM-SEA | - CDK4- and CDK6-signatures in EMT significantly higher<br>- confirmes paper findings | | |
| Kinome clustering/differential kinases | - confirms EMT/Metabloite classification | | |
| Outlier kinases | - mostly reproduced<br>- e.g. ERBB2 in N87 und FGFR2 in KatoIII | | |

- for both runs the results seem to be overly successful -> probably Claude has used results from previous runs to optimize the implementations
- technical setup during the runs:
    - prompt_0006 and prompt_0007 have been run in the same chat. No other analyses have been performed in this chat so far
    - memory was disabled in the settings
- technical optimizations to disable data leakage:
    - including a configuration file for Claude to the repository to disable the access to previous prompts, results, runs and notes in the repository
    - explicitly constrain/prohibit to use any information, setup or implementation from previous runs to prevent data leakage