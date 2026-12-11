#!/usr/bin/env Rscript
# Refit the genotype x oxygen x time interaction for GSE194223 from the bundled counts.
# Usage: Rscript reanalyze_GSE194223_factorial.R [package_root]

suppressPackageStartupMessages({
  library(DESeq2)
  library(edgeR)
})

args <- commandArgs(trailingOnly = TRUE)
root <- if (length(args)) normalizePath(args[1]) else normalizePath(getwd())

counts_file <- file.path(root, "data", "biofilm", "GSE194223_Raw.Counts.Stp2.Biofilms.csv.gz")
out_dir <- file.path(root, "results")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

raw <- read.csv(gzfile(counts_file), sep = ";", check.names = FALSE)
colnames(raw)[1] <- "gene_id"
samples <- colnames(raw)[-1]

# Assembly 22 splits many loci into _A and _B allele rows; sum them per locus.
locus <- sub("_[AB]$", "", raw$gene_id)
counts <- as.matrix(raw[, -1])
storage.mode(counts) <- "integer"
rownames(counts) <- locus
counts <- rowsum(counts, group = locus)

# The sample names carry the design, e.g. a12bfh_8h for hypoxic stp2delta at 8 h.
meta <- data.frame(sample = samples, stringsAsFactors = FALSE)
meta$oxygen <- ifelse(grepl("^a[0-9]+bfh", samples), "hypoxia", "normoxia")
meta$genotype <- ifelse(grepl("stp2d", samples), "stp2d", "WT")
meta$time <- factor(ifelse(grepl("48h", samples), "48",
                    ifelse(grepl("24h", samples), "24", "8")),
                    levels = c("8", "24", "48"))
stopifnot(all(table(meta$genotype, meta$oxygen, meta$time) == 3))
meta$genotype <- factor(meta$genotype, levels = c("WT", "stp2d"))
meta$oxygen <- factor(meta$oxygen, levels = c("normoxia", "hypoxia"))
rownames(meta) <- meta$sample

keep <- filterByExpr(counts, group = interaction(meta$genotype, meta$oxygen, meta$time))
dds <- DESeqDataSetFromMatrix(counts[keep, , drop = FALSE], meta,
                              design = ~ genotype * oxygen * time)
dds <- DESeq(dds, test = "LRT", reduced = ~ genotype + oxygen + time, quiet = TRUE)

res <- as.data.frame(results(dds))
res$gene <- rownames(res)
res <- res[order(res$pvalue), c("gene", "baseMean", "stat", "pvalue", "padj")]
write.table(res, file.path(out_dir, "GSE194223_omnibus_lrt.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# Core complex plus the two loci the deck labels NSE5/NSE6.
targets <- c("SMC5" = "CR_03100W", "SMC6" = "C7_01580W",
             "NSE1" = "C5_04790C", "NSE2/MMS21" = "C3_06200C",
             "NSE3" = "C4_03170W", "NSE4" = "C4_00800W",
             "NSE5-cand" = "C3_06260C", "NSE6-cand" = "C5_04310W")
ix <- match(unname(targets), res$gene)
out <- data.frame(symbol = names(targets),
                  locus = unname(targets),
                  class = ifelse(grepl("-cand$", names(targets)), "candidate", "canonical"),
                  baseMean = res$baseMean[ix],
                  stat = res$stat[ix],
                  pvalue = res$pvalue[ix],
                  padj = res$padj[ix],
                  rank = ix,
                  n_tested = sum(keep))
write.table(out, file.path(out_dir, "GSE194223_target_omnibus.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
print(out, digits = 6)
