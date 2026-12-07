#!/usr/bin/env Rscript
# 08 - Integrative clustering (paper Methods 2.10, Fig. 5A):
#   WP, PP and YP subtype calls -> binary (subtype x sample) table -> ConsensusClusterPlus, 500 repetitions.
#   Only replicates r1 and r2 of WP/PP are used (to align with the 2-replicate YP matrix, as in Fig. 5A).
#   ConsensusClusterPlus defaults otherwise (pItem 0.8, pFeature 1, hierarchical clustering, Pearson distance).
# Usage: Rscript 08_integrative.R <assignment_source: published|reproduced>
suppressMessages({library(ConsensusClusterPlus); library(jsonlite); library(data.table)})
src <- commandArgs(trailingOnly = TRUE)[1]
run_dir <- normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), ".."))
T <- file.path(run_dir, "results", "tables"); F <- file.path(run_dir, "results", "figures")
L <- fromJSON(file.path(T, paste0(src, "_assignments.json")))
line <- function(s) sub("_r[0-9]+$", "", s)
smp <- sort(names(L$YP))
wp <- unlist(L$WP)[line(smp)]; pp <- unlist(L$PP)[line(smp)]; yp <- unlist(L$YP)[smp]
B <- rbind(sapply(sort(unique(wp)), function(k) as.numeric(wp == k)) |> t() |> `rownames<-`(paste0("WPsubtype", sort(unique(wp)))),
           sapply(sort(unique(pp)), function(k) as.numeric(pp == k)) |> t() |> `rownames<-`(paste0("PPsubtype", sort(unique(pp)))),
           sapply(sort(unique(yp)), function(k) as.numeric(yp == k)) |> t() |> `rownames<-`(paste0("YPsubtype", sort(unique(yp)))))
colnames(B) <- smp
od <- file.path(T, paste0("integrative_", src)); dir.create(od, showWarnings = FALSE)
res <- ConsensusClusterPlus(B, maxK = 6, reps = 500, pItem = 0.8, pFeature = 1, clusterAlg = "hc", distance = "pearson",
                            seed = 20240101, plot = "png", title = file.path(od, "ccp"))
icl <- calcICL(res, title = file.path(od, "ccp"), plot = "png")
pacs <- sapply(2:6, function(k) { M <- res[[k]]$consensusMatrix; mean(M[lower.tri(M)] > 0.1 & M[lower.tri(M)] < 0.9) })
pub_int <- unlist(fromJSON(file.path(T, "published_assignments.json"))$integrative)
out <- data.frame(sample = smp, k2 = res[[2]]$consensusClass, k3 = res[[3]]$consensusClass, published_integrative = pub_int[line(smp)])
fwrite(out, file.path(od, "integrative_assignments.tsv"), sep = "\t")
fwrite(data.frame(k = 2:6, PAC_0.1_0.9 = pacs), file.path(od, "integrative_PAC.tsv"), sep = "\t")
fwrite(cbind(subtype = rownames(B), as.data.frame(B)), file.path(od, "binary_table.tsv"), sep = "\t")
print(table(out$k2, out$published_integrative)); print(data.frame(k = 2:6, PAC = pacs))
png(file.path(F, paste0("09_integrative_binary_table_", src, ".png")), 1400, 520, res = 130)
o <- order(out$k2, out$published_integrative, smp)
par(mar = c(7, 8, 3, 1))
image(t(B[nrow(B):1, o]), col = c("black", "red"), axes = FALSE, main = paste0("Integrative clustering (", src, " WP/PP/YP calls); top bar = ConsensusClusterPlus k=2"))
axis(1, at = seq(0, 1, length.out = length(o)), labels = smp[o], las = 2, cex.axis = .6)
axis(2, at = seq(0, 1, length.out = nrow(B)), labels = rev(rownames(B)), las = 1, cex.axis = .7)
mtext(paste(ifelse(out$k2[o] == out$k2[o][1], "1", "2"), collapse = " "), side = 3, line = 0.2, cex = .5)
dev.off()
