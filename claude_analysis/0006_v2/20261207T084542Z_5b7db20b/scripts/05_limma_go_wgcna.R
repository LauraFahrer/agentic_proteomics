#!/usr/bin/env Rscript
# 05 - Functional annotation (paper Methods 2.11 / 2.20)
#  (a) GO cellular component coverage of WP / PP proteins (Fig. 1B analogue)
#  (b) one-way ANOVA (limma F-test) across subtypes + GO BP over-representation per subtype
#      (paper used geneontology.org/PANTHER web service -> APPROXIMATION: hypergeometric test against
#       GO.db/org.Hs.eg.db (GO release 2023-07-27), background = all quantified genes)
#  (c) WGCNA on the WP data (module-subtype correlation, GO BP of modules)
#  (d) limma EMT vs Metabolism (integrative subtypes) on WP, PP, YP: |log2FC|>1, adj.P<0.05
#  (e) export gene sets (GO BP, Reactome via UniProt) for GSEA (script 06)
# Usage: Rscript 05_limma_go_wgcna.R <labels: published|reproduced>
suppressMessages({library(limma); library(WGCNA); library(data.table); library(org.Hs.eg.db); library(GO.db); library(jsonlite)})
options(stringsAsFactors = FALSE); allowWGCNAThreads(4); cor <- WGCNA::cor  # avoid masking by other packages
lab <- commandArgs(trailingOnly = TRUE)[1]; if (is.na(lab)) lab <- "published"
run_dir <- normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), ".."))
T <- file.path(run_dir, "results", "tables"); O <- file.path(T, paste0("functional_", lab)); dir.create(O, showWarnings = FALSE)
F <- file.path(run_dir, "results", "figures")
set.seed(1)
line <- function(s) sub("_r[0-9]+$", "", s)
L <- fromJSON(file.path(T, if (lab == "published") "published_assignments.json" else "reproduced_assignments.json"))

rd <- function(f, nann) { d <- fread(file.path(T, f), data.table = FALSE); rownames(d) <- d[[1]]
  list(ann = d[, 1:(1 + nann), drop = FALSE], X = as.matrix(d[, (2 + nann):ncol(d)])) }
WP <- rd("wp_published_log2.tsv.gz", 1); WPq <- rd("wp_quantms_log2_imputed_qnorm.tsv.gz", 1)
PP <- rd("pp_published_log2.tsv.gz", 4); YP <- rd("yp_published_log2.tsv.gz", 4)
up <- fread(file.path(run_dir, "data_cache/resources/uniprot_human.tsv.gz"), data.table = FALSE, quote = "")
acc2gene <- setNames(up$`Gene Names (primary)`, up$Entry)
YP$ann$gene <- unname(acc2gene[sub("-.*", "", YP$ann$uniprot)])
first <- function(g) sub(";.*", "", g)
WP$gene <- first(WP$ann$gene); WPq$gene <- first(WPq$ann$gene); PP$gene <- PP$ann$gene; YP$gene <- YP$ann$gene

# ---------------- GO annotation (propagated) for symbols
sym2eg <- AnnotationDbi::select(org.Hs.eg.db, keys = keys(org.Hs.eg.db, "SYMBOL"), keytype = "SYMBOL", columns = "ENTREZID")
go_all <- AnnotationDbi::select(org.Hs.eg.db, keys = unique(sym2eg$ENTREZID), keytype = "ENTREZID", columns = c("GOALL", "ONTOLOGYALL"))
go_all <- unique(go_all[!is.na(go_all$GOALL), c("ENTREZID", "GOALL", "ONTOLOGYALL")])
go_all$SYMBOL <- sym2eg$SYMBOL[match(go_all$ENTREZID, sym2eg$ENTREZID)]
bp <- go_all[go_all$ONTOLOGYALL == "BP", ]
bp_sets <- split(bp$SYMBOL, bp$GOALL); bp_sets <- lapply(bp_sets, unique)
term <- Term(GOTERM)

# (e) export GMTs for GSEA
sz <- lengths(bp_sets); keep <- sz >= 10 & sz <= 500
con <- gzfile(file.path(T, "geneset_GO_BP.gmt.gz"), "w")
for (id in names(bp_sets)[keep]) writeLines(paste(c(paste0(id, " ", term[id]), "GO", bp_sets[[id]]), collapse = "\t"), con); close(con)
rx <- up[up$Reactome != "", c("Gene Names (primary)", "Reactome")]
rr <- do.call(rbind, lapply(seq_len(nrow(rx)), function(i) {
  p <- regmatches(rx$Reactome[i], gregexpr("R-HSA-[0-9]+; [^\"]+", rx$Reactome[i]))[[1]]
  if (!length(p)) return(NULL); data.frame(gene = rx[i, 1], path = sub("\\.$", "", p)) }))
rsets <- split(rr$gene, rr$path); rsets <- rsets[lengths(rsets) >= 10 & lengths(rsets) <= 500]
con <- gzfile(file.path(T, "geneset_Reactome_UniProt.gmt.gz"), "w")
for (id in names(rsets)) writeLines(paste(c(id, "Reactome", unique(rsets[[id]])), collapse = "\t"), con); close(con)

ora <- function(genes, universe, sets = bp_sets, minsz = 10, maxsz = 500) {
  universe <- unique(universe[!is.na(universe) & universe != ""]); genes <- intersect(unique(genes), universe)
  res <- lapply(names(sets), function(id) { s <- intersect(sets[[id]], universe); n <- length(s)
    if (n < minsz || n > maxsz) return(NULL); k <- length(intersect(s, genes)); if (k < 2) return(NULL)
    data.frame(id = id, term = term[id], set_size = n, overlap = k, n_query = length(genes),
               p = phyper(k - 1, n, length(universe) - n, length(genes), lower.tail = FALSE)) })
  r <- do.call(rbind, res); if (is.null(r)) return(NULL); r$padj <- p.adjust(r$p, "BH"); r[order(r$p), ] }

# ---------------- (a) GO CC coverage
cc_terms <- c(Nucleus = "GO:0005634", Nucleolus = "GO:0005730", Mitochondrion = "GO:0005739", Peroxisome = "GO:0005777",
  Lysosome = "GO:0005764", `Extracellular exosome` = "GO:0070062", Centrosome = "GO:0005813", Cytoskeleton = "GO:0005856",
  Membrane = "GO:0016020", Cytosol = "GO:0005829", `Endoplasmic reticulum` = "GO:0005783", `Golgi apparatus` = "GO:0005794",
  Ribosome = "GO:0005840", `Extracellular matrix` = "GO:0031012")
cc <- go_all[go_all$ONTOLOGYALL == "CC", ]
cnt <- function(genes) sapply(cc_terms, function(t) length(intersect(unique(genes), cc$SYMBOL[cc$GOALL == t])))
paper_wp <- c(2307, 493, 757, 88, 229, 1523, 172, 434, 1785, 1786, 751, 581, 138, 129)
paper_pp <- c(2206, 464, 476, 64, 80, 1172, 231, 512, 1627, 1768, 15, 350, 99, 100)
ccdf <- data.frame(compartment = names(cc_terms), GO = cc_terms, WP_published_matrix = cnt(WP$gene), WP_quantms = cnt(WPq$gene),
                   PP_published_matrix = cnt(unique(PP$gene)), paper_Fig1B_WP = paper_wp, paper_Fig1B_PP = paper_pp)
fwrite(ccdf, file.path(O, "05a_GO_CC_coverage.tsv"), sep = "\t")

# ---------------- (b) ANOVA + GO ORA
anova_go <- function(X, genes, cl, name) {
  cl <- paste0("C", cl); f <- factor(cl); des <- model.matrix(~0 + f); colnames(des) <- levels(f)
  fit <- eBayes(lmFit(X, des)); con <- makeContrasts(contrasts = paste0(levels(f)[-1], "-", levels(f)[1]), levels = des)
  fit2 <- eBayes(contrasts.fit(lmFit(X, des), con))
  tt <- topTableF(fit2, number = Inf, sort.by = "none"); tt$adj.P.Val <- p.adjust(tt$P.Value, "BH")
  mu <- sapply(levels(f), function(l) rowMeans(X[, cl == l, drop = FALSE]))
  tt$high_in <- levels(f)[apply(mu, 1, which.max)]; tt$gene <- genes
  fwrite(cbind(feature = rownames(X), tt), file.path(O, paste0("05b_anova_", name, ".tsv.gz")), sep = "\t")
  sig <- tt$adj.P.Val < 0.05
  out <- do.call(rbind, lapply(levels(f), function(l) { r <- ora(tt$gene[sig & tt$high_in == l], genes)
    if (is.null(r)) return(NULL); r$cluster <- l; head(r, 200) }))
  fwrite(out, file.path(O, paste0("05b_anova_GO_BP_", name, ".tsv")), sep = "\t")
  cat(name, ": ANOVA significant (BH<0.05) =", sum(sig), "of", nrow(X), "\n")
  data.frame(dataset = name, n_features = nrow(X), n_sig = sum(sig))
}
wp_cl <- unlist(L$WP)[line(colnames(WP$X))]
pp_cl <- unlist(L$PP)[line(colnames(PP$X))]
yp_cl <- if (lab == "published") unlist(L$YP)[colnames(YP$X)] else unlist(L$YP)[colnames(YP$X)]
an <- rbind(anova_go(WP$X, WP$gene, wp_cl, "WP_published"),
            anova_go(WPq$X, WPq$gene, unlist(L$WP)[line(colnames(WPq$X))], "WP_quantms"),
            anova_go(PP$X, PP$gene, pp_cl, "PP_published"),
            anova_go(YP$X, YP$gene, yp_cl, "YP_published"))
fwrite(an, file.path(O, "05b_anova_summary.tsv"), sep = "\t")

# ---------------- (c) WGCNA (WP)
wgcna <- function(X, genes, cl, name) {
  cl <- setNames(as.vector(cl), colnames(X)); dat <- t(X); gsg <- goodSamplesGenes(dat, verbose = 0); dat <- dat[gsg$goodSamples, gsg$goodGenes]
  sft <- pickSoftThreshold(dat, powerVector = c(1:10, seq(12, 20, 2)), verbose = 0); print(name)
  pw <- sft$powerEstimate; if (is.na(pw)) pw <- 6
  net <- blockwiseModules(dat, power = pw, TOMType = "unsigned", minModuleSize = 30, reassignThreshold = 0,
                          mergeCutHeight = 0.25, numericLabels = FALSE, maxBlockSize = 10000, verbose = 0)
  mods <- net$colors; ME <- orderMEs(net$MEs)
  traits <- sapply(sort(unique(cl)), function(l) as.numeric(cl[rownames(dat)] == l)); colnames(traits) <- paste0("cluster_", sort(unique(cl)))
  cr <- cor(ME, traits); pv <- corPvalueStudent(cr, nrow(dat))
  mt <- data.frame(module = rownames(cr), size = as.integer(table(mods)[sub("^ME", "", rownames(cr))]), cr, setNames(as.data.frame(pv), paste0("p_", colnames(pv))))
  g <- genes[match(colnames(dat), rownames(X))]
  top <- do.call(rbind, lapply(setdiff(unique(mods), "grey"), function(m) { r <- ora(g[mods == m], g)
    if (is.null(r)) return(NULL); r$module <- m; head(r, 10) }))
  fwrite(mt, file.path(O, paste0("05c_wgcna_module_trait_", name, ".tsv")), sep = "\t")
  fwrite(top, file.path(O, paste0("05c_wgcna_module_GO_", name, ".tsv")), sep = "\t")
  png(file.path(F, paste0("08_wgcna_module_trait_", name, "_", lab, ".png")), 900, 120 + 40 * nrow(cr), res = 120)
  par(mar = c(5, 9, 3, 2))
  labeledHeatmap(cr, xLabels = colnames(traits), yLabels = rownames(cr), ySymbols = paste0(rownames(cr), " (", mt$size, ")"),
                 colors = blueWhiteRed(50), textMatrix = paste0(signif(cr, 2), "\n(", signif(pv, 1), ")"), setStdMargins = FALSE,
                 cex.text = 0.6, zlim = c(-1, 1), main = paste("WGCNA module-subtype relationships:", name, "power", pw))
  dev.off()
  cat(name, "WGCNA power", pw, "modules (excl. grey):", length(setdiff(unique(mods), "grey")), "\n")
  data.frame(dataset = name, power = pw, n_modules_excl_grey = length(setdiff(unique(mods), "grey")))
}
wg <- rbind(wgcna(WP$X, WP$gene, wp_cl, "WP_published"), wgcna(WPq$X, WPq$gene, unlist(L$WP)[line(colnames(WPq$X))], "WP_quantms"))
fwrite(wg, file.path(O, "05c_wgcna_summary.tsv"), sep = "\t")

# ---------------- (d) integrative EMT vs Metabolism limma
integ <- unlist(L$integrative)
dl <- function(X, genes, name, ann = NULL) {
  g <- factor(integ[line(colnames(X))], levels = c("Metabolism", "EMT")); des <- model.matrix(~g)
  fit <- eBayes(lmFit(X, des)); tt <- topTable(fit, coef = 2, number = Inf, sort.by = "none")
  tt$gene <- genes; tt$sig <- abs(tt$logFC) > 1 & tt$adj.P.Val < 0.05
  if (!is.null(ann)) tt <- cbind(ann, tt)
  fwrite(cbind(feature = rownames(X), tt), file.path(O, paste0("05d_limma_EMT_vs_Metabolism_", name, ".tsv.gz")), sep = "\t")
  up <- ora(tt$gene[tt$sig & tt$logFC > 0], genes); dn <- ora(tt$gene[tt$sig & tt$logFC < 0], genes)
  if (!is.null(up)) up$direction <- "up_in_EMT"; if (!is.null(dn)) dn$direction <- "up_in_Metabolism"
  fwrite(rbind(head(up, 100), head(dn, 100)), file.path(O, paste0("05d_GO_BP_EMT_vs_Metabolism_", name, ".tsv")), sep = "\t")
  data.frame(dataset = name, n = nrow(X), up_EMT = sum(tt$sig & tt$logFC > 0), up_Metabolism = sum(tt$sig & tt$logFC < 0))
}
dd <- rbind(dl(WP$X, WP$gene, "WP_published"), dl(WPq$X, WPq$gene, "WP_quantms"),
            dl(PP$X, PP$gene, "PP_published", PP$ann[, c("residue", "uniprot")]),
            dl(YP$X, YP$gene, "YP_published", YP$ann[, c("uniprot", "position")]))
fwrite(dd, file.path(O, "05d_limma_summary.tsv"), sep = "\t"); print(dd)
