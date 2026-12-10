# Protein-Protein Interactions

## Summary

- generated a HIPPIE network for each cell line:
    - very similar
    - most proteins in HIPPIE, only 13 absent
    - major differences between cell lines due to number of identified interactions
- identification of hubs probably because they are well investigated -> no differences between cell lines
- functional analysis (Leiden): 12 modules within the network -> 2 differ between the EMT/Metabloite subtypes (mitochondrial gene expression increased in Metabolites, RNA transcription in EMT), modularity of 0.45 -> moderately but not strict boundaries and medium stability
- edge co-abundance: higher HIPPIE confidence goes with stronger co-abundance across the cell lines (random pairs show nearly no correlation)
- differentially expressed proteins within the subtypes are not more connected -> no hint of seperate interaction networks
- protein complexes: 18 of 348 studied complexes differ between subtypes
- candidates for subtype specific interactions: some protein matches are almost exclusivly provable in one candidate (EMT: ITGA5–ITGB1, ITGA5–FN1 (cell adhesion and interaction with extracellular matrix), Metabolites: HNF1A (differentiation), IFNGR1–STAT1 (immun processes), IGF1R–PIK3R1 (signaling))

## Methods

- HIPPIE data preparation: remove isoforms, keep highest score, removed low confidence class
- generation of networks (one per cell line), medium confidence with dashed line
- hub analysis: identification of top 1% compared against HIPPIE-wide degree
- module analysis with Leiden algorithm, check for stability and strictness
- co-abundance (Spearman correlation): investigating if potentially interacting proteins show similar expression patterns for cell lines
- differential networks: do differentially expressed proteins form modules
- protein complexes: identification of known protein complexes from GO -> compare abundance across subtypes

## Methods of Claude

- selection of known methods, no additional literature research
- Claude statement on method selection: established methods (generation of networks, hubs, modules, comparison between cell lines, functional analysis, protein complexes)
- included tests: are highly connected proteins well-studied, co-abundance of pairs with high confidence

## Limitations of Analysis

- influence of amount of studies to number of edges (-> no methodological correction)
- moderate stability and strictness of modules suggest, that methods are not sufficient to describe them properly
- differential network analysis: random networks do not account for actual degree distribution -> can distort comparison
- protein complexes: used GO-CC terms (Cellular components: describe where proteins are located and to which structrues and complexes they belong) -> not every term describes a real distinct complex and some can overlap -> suggests CORUM database as a better option (contains manually annotated mammalian protein complexes eclusively from individual experiments), GO-CC was choosen as practical solution

## Conclusion

- PPI analysis confirms split into functional subtypes
- bias in PPI identification towards well-studied and in literature described proteins
- confirmation/proof of PPIs not possible, but can identify possible candidates and investigate differences between samples or functional profiles
- results do not depend on minimal or bullet-point analysis but included several steps with multiple tests
- analysis contains methodological issues
- use of HIPPIE could improve the PPI study compared to experiment 1

