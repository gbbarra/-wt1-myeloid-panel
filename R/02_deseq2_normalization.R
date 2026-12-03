# Normalization of the expression targets with DESeq2 (Love et al., Genome Biol 2014): median-of-ratios size factors
# estimated on the reference genes chosen by geNorm only (controlGenes), with the "poscounts" variant for zero counts.
# Usage: Rscript R/02_deseq2_normalization.R data/synthetic/counts.csv results/ PUM1,PSMB2
# Output: results/normalized_expression.csv with the size factor and log2(count / size factor + 1) of the 5 targets,
#         and results/normalization_constants.csv with the effective constant of each reference gene, so that a new
#         sample can be normalized without refitting: size factor = exp(mean over reference genes of log(count / constant)).

suppressMessages(library(DESeq2))
args <- commandArgs(TRUE)
counts_file <- if (length(args) >= 1) args[1] else "data/synthetic/counts.csv"
out_dir <- if (length(args) >= 2) args[2] else "results"
REF <- if (length(args) >= 3) strsplit(args[3], ",")[[1]] else c("PUM1", "PSMB2")
TARGETS <- c("WT1", "BAALC", "MECOM", "MYC", "SMC1A")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

ct <- read.csv(counts_file, stringsAsFactors = FALSE)
m <- t(as.matrix(ct[, c(TARGETS, REF)])); colnames(m) <- ct$sample_id; storage.mode(m) <- "integer"
dds <- DESeqDataSetFromMatrix(m, colData = data.frame(row.names = colnames(m), g = factor(rep("a", ncol(m)))), design = ~1)
dds <- estimateSizeFactors(dds, type = "poscounts", controlGenes = which(rownames(dds) %in% REF))
norm <- log2(counts(dds, normalized = TRUE)[TARGETS, , drop = FALSE] + 1)
write.csv(data.frame(sample_id = colnames(m), size_factor = sizeFactors(dds), t(norm), check.names = FALSE),
          file.path(out_dir, "normalized_expression.csv"), row.names = FALSE)

# Effective constants: c_g such that size factor = exp(mean over g of log(count_g / c_g))
const <- sapply(REF, function(g) exp(mean(log(counts(dds)[g, ]) - log(sizeFactors(dds)))))
check <- exp(colMeans(log(counts(dds)[REF, , drop = FALSE] / const)))
if (max(abs(check / sizeFactors(dds) - 1)) > 1e-6)
  warning("Some size factors differ from the constant-based formula (a reference gene with zero count?).")
write.csv(data.frame(gene = REF, constant = const), file.path(out_dir, "normalization_constants.csv"), row.names = FALSE)
cat(R.version.string, "| DESeq2", as.character(packageVersion("DESeq2")), "\n")
cat("Reference genes:", REF, "| constants:", sprintf("%s = %.1f", REF, const), "\n")
