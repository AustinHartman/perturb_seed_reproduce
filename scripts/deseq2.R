# Run one order at a time, e.g. Rscript scripts/deseq2.R GL3CRQ
suppressPackageStartupMessages(library(DESeq2))
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
root <- dirname(dirname(normalizePath(script)))
data_dir <- file.path(root, "data")
args <- commandArgs(trailingOnly = TRUE)
samples <- read.delim(file.path(data_dir, "samples.tsv"))
if (length(args) != 1 || !args[1] %in% samples$order) {
  stop("Supply one order ID from data/samples.tsv")
}
id <- args[1]
out <- file.path(root, "tables", id)
dir.create(out, recursive = TRUE, showWarnings = FALSE)

meta <- samples[samples$order == id, ]
rownames(meta) <- meta$sample
meta$replicate <- factor(meta$replicate)
meta$condition <- factor(meta$condition, levels = unique(meta$condition[meta$replicate == 1]))
meta$condition <- relevel(meta$condition, ref = "NT")

# Fractional assignments from the vendor must be rounded for DESeq2.
expr <- read.delim(file.path(data_dir, paste0(id, "-expression-matrix.tsv.gz")),
                   check.names = FALSE)
counts <- round(as.matrix(expr[, paste0(meta$sample, "_count")]))
dimnames(counts) <- list(expr$gene_id, meta$sample)
symbols <- setNames(expr$gene_name, expr$gene_id)

fit_model <- function(samples, design) {
  dds <- DESeqDataSetFromMatrix(counts[, samples$sample], samples, design)
  DESeq(dds[rowSums(counts(dds)) >= 10, ])
}

write_genes <- function(values, filename) {
  ids <- rownames(values)
  tab <- data.frame(gene_id = ids, gene_name = symbols[ids], values, check.names = FALSE)
  write.table(tab, file.path(out, filename), sep = "\t", quote = FALSE, row.names = FALSE)
}

write_contrast <- function(model, contrast, filename) {
  # Use the same set of tested genes across guide contrasts.
  res <- results(model, contrast = contrast, alpha = 0.05, independentFiltering = FALSE)
  columns <- c("baseMean", "log2FoldChange", "lfcSE", "pvalue", "padj")
  write_genes(as.data.frame(res)[order(res$padj), columns], filename)
}

model <- fit_model(meta, ~ replicate + condition)
write_genes(assay(vst(model, blind = FALSE)), "vst_counts.tsv")
for (guide in setdiff(levels(meta$condition), "NT")) {
  write_contrast(model, c("condition", guide, "NT"), paste0(guide, "_vs_NT.tsv"))
}

# Jurkat heatmap selection compares g1 with g2 within each target, excluding NT.
if (id == "8ST5JR") {
  paired <- droplevels(meta[meta$condition != "NT", ])
  paired$target <- factor(sub("_g[12]$", "", paired$condition))
  paired$group <- factor(ifelse(grepl("_g1$", paired$condition), "offtarget", "clean"))
  paired_model <- fit_model(paired, ~ replicate + target + group)
  write_contrast(paired_model, c("group", "offtarget", "clean"), "paired.tsv")
}
