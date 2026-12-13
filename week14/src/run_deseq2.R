#!/usr/bin/env Rscript

# Differential expression analysis using DESeq2.
# Outputs a CSV with DESeq2 stats (including an FDR column) alongside the
# raw sample counts so it can be passed directly into src/plot_pca.R.

required_pkgs <- c("optparse", "DESeq2")
missing_pkgs <- required_pkgs[!vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs) > 0) {
  stop("Missing required packages: ", paste(missing_pkgs, collapse = ", "), call. = FALSE)
}

suppressPackageStartupMessages({
  library(optparse)
  library(DESeq2)
})

option_list <- list(
  make_option(c("-d", "--design_file"), type = "character", default = "data/design.csv",
              help = "Input sample design CSV [default: %default]"),
  make_option(c("-c", "--count_file"), type = "character", default = "data/gene_counts.csv",
              help = "Input gene counts CSV [default: %default]"),
  make_option(c("-o", "--output"), type = "character", default = "results/de_results.csv",
              help = "Output DE results + counts CSV [default: %default]"),
  make_option(c("-m", "--mincount"), type = "integer", default = 10L,
              dest = "min_count", help = "Minimum counts in smallest group [default: %default]"),
  make_option(c("-r", "--ref"), type = "character", default = NULL,
              help = "Reference group level for contrast [default: first group in design]"),
  make_option(c("-f", "--fdr"), type = "double", default = 0.05,
              help = "FDR threshold for summary count [default: %default]")
)

opt <- parse_args(OptionParser(option_list = option_list))

# 1. Load design
message("# Loading design from: ", opt$design_file)
if (!file.exists(opt$design_file)) stop("Design file not found: ", opt$design_file, call. = FALSE)
design <- read.csv(opt$design_file, strip.white = TRUE, stringsAsFactors = FALSE)
if (!all(c("sample", "group") %in% names(design))) {
  stop("Design file must have 'sample' and 'group' columns.", call. = FALSE)
}

# 2. Load counts
message("# Loading gene counts from: ", opt$count_file)
if (!file.exists(opt$count_file)) stop("Count file not found: ", opt$count_file, call. = FALSE)
counts <- read.csv(opt$count_file, strip.white = TRUE, check.names = FALSE, stringsAsFactors = FALSE)
if (!"id" %in% names(counts)) stop("Count file must have an 'id' column.", call. = FALSE)

missing_samples <- setdiff(design$sample, names(counts))
if (length(missing_samples) > 0) {
  stop("Count file is missing samples: ", paste(missing_samples, collapse = ", "), call. = FALSE)
}

mat <- as.matrix(round(counts[, design$sample, drop = FALSE]))
storage.mode(mat) <- "integer"
rownames(mat) <- counts$id

# 3. Filter low-count genes
n_smallest <- min(table(design$group))
keep <- rowSums(mat >= opt$min_count) >= n_smallest
message(sprintf("# Filtering genes (count >= %d in >= %d samples): %d of %d retained",
                opt$min_count, n_smallest, sum(keep), nrow(mat)))
mat <- mat[keep, , drop = FALSE]
counts <- counts[keep, , drop = FALSE]

# 4. Run DESeq2
coldata <- data.frame(
  group = factor(design$group, levels = unique(design$group)),
  row.names = design$sample
)

if (!is.null(opt$ref)) {
  if (!opt$ref %in% levels(coldata$group)) {
    stop("Reference group '", opt$ref, "' not found in design$group.", call. = FALSE)
  }
  coldata$group <- relevel(coldata$group, ref = opt$ref)
}

message("# Reference group: ", levels(coldata$group)[1])
message("# Running DESeq2...")
dds <- DESeqDataSetFromMatrix(countData = mat, colData = coldata, design = ~group)
dds <- DESeq(dds, quiet = TRUE)
res <- as.data.frame(results(dds))

# 5. Combine annotations, DE stats (padj renamed to FDR), and raw counts
out <- data.frame(id = counts$id, stringsAsFactors = FALSE)
if ("name" %in% names(counts)) out$name <- counts$name

out$baseMean       <- res$baseMean
out$log2FoldChange <- res$log2FoldChange
out$lfcSE          <- res$lfcSE
out$stat           <- res$stat
out$pvalue         <- res$pvalue
out$FDR            <- res$padj

out <- cbind(out, counts[, design$sample, drop = FALSE])
out <- out[order(out$FDR, out$pvalue, na.last = TRUE), ]

n_sig <- sum(!is.na(out$FDR) & out$FDR < opt$fdr)
message(sprintf("# Significant DE genes (FDR < %g): %d of %d", opt$fdr, n_sig, nrow(out)))

# 6. Write output
dir.create(dirname(opt$output), showWarnings = FALSE, recursive = TRUE)
write.csv(out, opt$output, row.names = FALSE, quote = FALSE)
message("# Saved DE results to: ", opt$output)