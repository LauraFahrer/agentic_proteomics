#!/usr/bin/env Rscript
# 02 - NMF subtype identification (paper Methods 2.10)
#  - features ranked by mean absolute deviation (MAD; paper wording "mean absolute deviation")
#  - top 10/20/30/50/100 % MAD features, k = 2..6
#  - NMF (R package NMF, default algorithm 'brunet'), nrun = 100 per (MAD, k)
#  - robustness: cophenetic correlation coefficient of the consensus matrix
#  - final per-sample assignment: consensus-matrix hierarchical clustering (as in Fig. 2A/4A/4C)
#    and basis/coefficient (max H) assignment; silhouette widths from consensus matrix.
# Usage: Rscript 02_nmf_subtyping.R <dataset_name> <matrix.tsv.gz> <n_annotation_cols> [kmax] [nrun] [comma-separated MAD fractions]
suppressMessages({library(NMF); library(cluster); library(data.table)})
args <- commandArgs(trailingOnly = TRUE)
name <- args[1]; f <- args[2]; nann <- as.integer(args[3])
kmax <- ifelse(length(args) >= 4, as.integer(args[4]), 6)
nrun <- ifelse(length(args) >= 5, as.integer(args[5]), 100)
run_dir <- normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), ".."))
out <- file.path(run_dir, "results", "tables", "nmf", name); dir.create(out, recursive = TRUE, showWarnings = FALSE)

d <- fread(f, data.table = FALSE)
rownames(d) <- d[[1]]
X <- as.matrix(d[, (2 + nann):ncol(d)])
storage.mode(X) <- "double"
stopifnot(all(X > 0))
madv <- apply(X, 1, function(x) mean(abs(x - mean(x))))
ord <- order(madv, decreasing = TRUE)
fracs <- if (length(args) >= 6) as.numeric(strsplit(args[6], ",")[[1]]) else c(0.1, 0.2, 0.3, 0.5, 1.0)
summ <- list()
set.seed(123456)
for (fr in fracs) {
  nfeat <- round(nrow(X) * fr)
  Xs <- X[ord[seq_len(nfeat)], ]
  for (k in 2:kmax) {
    t0 <- Sys.time()
    res <- nmf(Xs, k, method = "brunet", nrun = nrun, seed = 123456, .options = "p4v0")
    C <- consensus(res)
    coph <- cophcor(res)
    hc <- hclust(as.dist(1 - C), method = "average")
    cl_cons <- cutree(hc, k)
    cl_H <- as.integer(predict(res))
    sil <- silhouette(cl_cons, dmatrix = 1 - C)
    summ[[length(summ) + 1]] <- data.frame(dataset = name, mad_frac = fr, n_features = nfeat, k = k,
      cophenetic = coph, dispersion = dispersion(res), mean_silhouette = mean(sil[, 3]),
      runtime_s = as.numeric(difftime(Sys.time(), t0, units = "secs")))
    tag <- sprintf("mad%03d_k%d", round(fr * 100), k)
    write.table(data.frame(sample = colnames(Xs), cl_consensus = cl_cons, cl_H = cl_H, silhouette = sil[, 3]),
                file.path(out, paste0("assign_", tag, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
    write.table(round(C, 4), gzfile(file.path(out, paste0("consensus_", tag, ".tsv.gz"))), sep = "\t", quote = FALSE)
    # metagenes / characteristic features (Kim & Park scoring, NMF::extractFeatures)
    ef <- tryCatch(extractFeatures(res), error = function(e) list())
    mg <- do.call(rbind, lapply(seq_along(ef), function(i) if (length(ef[[i]]) && !all(is.na(ef[[i]])))
      data.frame(component = i, feature = rownames(Xs)[ef[[i]]]) else NULL))
    if (!is.null(mg)) write.table(mg, file.path(out, paste0("features_", tag, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
    # H (coefficient) matrix to map components to clusters
    write.table(round(coef(res), 5), file.path(out, paste0("coefH_", tag, ".tsv")), sep = "\t", quote = FALSE)
    cat(name, tag, "coph=", round(coph, 4), "\n")
  }
  fwrite(do.call(rbind, summ), file.path(out, "rank_survey.tsv"), sep = "\t")
}
fwrite(do.call(rbind, summ), file.path(out, "rank_survey.tsv"), sep = "\t")
cat("done", name, "\n")
