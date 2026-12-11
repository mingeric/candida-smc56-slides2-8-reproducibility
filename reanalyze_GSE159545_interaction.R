#!/usr/bin/env Rscript
# GSE159545: Cu x fluconazole interaction at each harvest time, limma-voom.
# Usage: Rscript reanalyze_GSE159545_interaction.R [package_root]

suppressPackageStartupMessages({
  library(limma)
  library(edgeR)
})

args <- commandArgs(trailingOnly = TRUE)
root <- if (length(args)) normalizePath(args[1]) else normalizePath(getwd())

counts_file <- file.path(root, "data", "gse159545", "GSE159545_Raw_gene_counts_matrix.tsv.gz")
samples_file <- file.path(root, "data", "gse159545", "GSE159545_samples.tsv")
out_dir <- file.path(root, "results")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

counts <- read.csv(gzfile(counts_file), check.names = FALSE)
colnames(counts)[1] <- "gene"
samples <- read.delim(samples_file, stringsAsFactors = FALSE)

timepoints <- c("0.25", "0.67", "1", "3", "5", "7")
fits <- list()

for (tp in timepoints) {
  cols <- samples$sample[samples$time_h == tp]
  if (length(cols) != 12) stop("Expected 12 libraries at ", tp, " h, found ", length(cols))

  mat <- round(as.matrix(counts[, cols]))
  rownames(mat) <- make.unique(counts$gene)
  cu <- factor(samples$cu[match(cols, samples$sample)])
  flu <- factor(samples$fluconazole[match(cols, samples$sample)])

  dge <- DGEList(mat)
  keep <- filterByExpr(dge, group = interaction(cu, flu))
  dge <- dge[keep, , keep.lib.sizes = FALSE]
  dge <- calcNormFactors(dge)

  design <- model.matrix(~ cu * flu)
  v <- voom(dge, design)
  fit <- eBayes(lmFit(v, design), trend = FALSE)
  tt <- topTable(fit, coef = "cu1:flu1", number = Inf, sort.by = "P")

  fits[[tp]] <- data.frame(time = tp, gene = rownames(tt),
                           logFC = tt$logFC, p = tt$P.Value,
                           padj_time = tt$adj.P.Val, stringsAsFactors = FALSE)
}

all <- do.call(rbind, fits)
all$padj_all <- p.adjust(all$p, method = "BH")
all <- all[order(all$time, all$p), ]
write.table(all, file.path(out_dir, "GSE159545_interaction_by_time.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

targets <- c("MMS21", "SMC5", "SMC6")
hits <- all[all$gene %in% targets, c("time", "gene", "logFC", "p", "padj_time", "padj_all")]
write.table(hits, file.path(out_dir, "GSE159545_interaction_targets.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

cat("Rows:", nrow(all), " timepoints:", paste(timepoints, collapse = ", "), "\n")
print(hits[hits$time == "7", ], row.names = FALSE, digits = 5)
