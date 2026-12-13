#!/usr/bin/env Rscript

# Differential expression with edgeR.
# Supports simple two-group (~group) or paired/blocked (~block + group) designs.
# log2FC is log2(comparison group / reference group).
# Low-count genes are filtered with filterByExpr().
# Normalized sample columns use TMM normalization on the count scale.

# --- Tunable Parameters ---
DESIGN_FILE <- "data/design.csv"
COUNT_FILE  <- "data/counts.csv"
RESULT_FILE <- "results/edger.csv"
METHOD      <- "qlf"    # "qlf" (quasi-likelihood F-test) or "classic" (exact test)
REF_GROUP   <- NULL     # Reference group (NULL = first group in design file)
BLOCK_COL   <- NULL     # Optional blocking column (e.g., "celltype") for paired designs
MIN_COUNT   <- 10L      # Minimum count passed to filterByExpr()
PVAL        <- 0.05     # P-value and FDR cutoff reported in the summary

required_pkgs <- c("optparse", "edgeR")
missing_pkgs <- required_pkgs[!vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs) > 0) {
  stop(
    "Missing required packages: ", paste(missing_pkgs, collapse = ", "), "\n",
    "Install via pixi, e.g.: pixi add r-optparse bioconductor-edger",
    call. = FALSE
  )
}

suppressPackageStartupMessages({
  library(optparse)
  library(edgeR)
})

option_list <- list(
  make_option(c("-d", "--design_file"), type = "character", default = DESIGN_FILE,
              help = "Input sample design CSV [default: %default]"),
  make_option(c("-c", "--count_file"), type = "character", default = COUNT_FILE,
              help = "Input counts CSV with an 'id' column [default: %default]"),
  make_option(c("-o", "--output"), type = "character", default = RESULT_FILE,
              dest = "result_file", help = "Output DE results CSV [default: %default]"),
  make_option(c("-e", "--method"), type = "character", default = METHOD,
              help = "edgeR test: 'qlf' or 'classic' [default: %default]"),
  make_option(c("-r", "--ref"), type = "character", default = REF_GROUP,
              help = "Reference group level [default: first group in design]"),
  make_option(c("-b", "--block"), type = "character", default = BLOCK_COL,
              help = "Optional blocking factor column (e.g., celltype) for qlf [default: none]"),
  make_option(c("-m", "--mincount"), type = "integer", default = MIN_COUNT,
              dest = "min_count", help = "Minimum count passed to filterByExpr() [default: %default]"),
  make_option(c("-p", "--pval"), type = "double", default = PVAL,
              help = "P-value and FDR cutoff reported in the summary [default: %default]")
)

opt <- parse_args(OptionParser(option_list = option_list))
opt$method <- match.arg(opt$method, c("qlf", "classic"))

if (!is.null(opt$block) && opt$method == "classic") {
  stop("Blocking (--block) requires --method qlf; 'classic' exactTest only supports single-factor designs.",
       call. = FALSE)
}

read_design <- function(path, ref_group, block_col) {
  message("# Loading design from: ", path)
  if (!file.exists(path)) stop("Design file not found: ", path, call. = FALSE)
  design <- read.csv(path, strip.white = TRUE, stringsAsFactors = FALSE)
  
  if (!all(c("sample", "group") %in% names(design))) {
    stop("Design file must have 'sample' and 'group' columns.", call. = FALSE)
  }
  if (anyDuplicated(design$sample)) stop("Sample names are not unique.", call. = FALSE)
  
  design$group <- factor(design$group, levels = unique(design$group))
  if (!is.null(ref_group)) {
    if (!ref_group %in% levels(design$group)) {
      stop("Reference group '", ref_group, "' not found in design$group.", call. = FALSE)
    }
    design$group <- relevel(design$group, ref = ref_group)
  }
  
  groups <- levels(design$group)
  if (length(groups) != 2) {
    stop("Design must contain exactly two groups, found: ", paste(groups, collapse = ", "), call. = FALSE)
  }
  if (any(table(design$group) < 2)) stop("Each group needs at least two samples.", call. = FALSE)
  
  if (!is.null(block_col)) {
    if (!block_col %in% names(design)) {
      stop("Blocking column '", block_col, "' not found in design file.", call. = FALSE)
    }
    design[[block_col]] <- factor(design[[block_col]], levels = unique(design[[block_col]]))
    message(sprintf("# Blocking factor: %s (%d levels)", block_col, nlevels(design[[block_col]])))
  }
  
  message("# Reference group: ", groups[1])
  message("# Comparison group: ", groups[2])
  for (g in groups) {
    message(sprintf("# Group %s has %d samples", g, sum(design$group == g)))
  }
  design
}

read_counts <- function(path, design) {
  message("# Loading counts from: ", path)
  if (!file.exists(path)) stop("Count file not found: ", path, call. = FALSE)
  counts <- read.csv(path, check.names = FALSE, strip.white = TRUE, stringsAsFactors = FALSE)
  
  if (!"id" %in% names(counts)) stop("Count file must have an 'id' column.", call. = FALSE)
  if (anyDuplicated(counts$id)) stop("Gene IDs are not unique.", call. = FALSE)
  
  missing <- setdiff(design$sample, colnames(counts))
  if (length(missing) > 0) {
    stop("Missing samples in counts: ", paste(missing, collapse = ", "), call. = FALSE)
  }
  if (anyNA(counts[, design$sample])) stop("Count matrix contains missing values.", call. = FALSE)
  
  message(sprintf("# Input: %d genes", nrow(counts)))
  counts
}

count_matrix <- function(counts, samples) {
  mat <- round(as.matrix(counts[, samples, drop = FALSE]))
  storage.mode(mat) <- "integer"
  rownames(mat) <- counts$id
  if (any(mat < 0)) stop("Counts must be non-negative.", call. = FALSE)
  mat
}

fit_edger <- function(mat, design, method, min_count, block_col) {
  groups <- levels(design$group)
  dge <- DGEList(counts = mat, group = design$group)
  
  if (method == "qlf") {
    if (!is.null(block_col)) {
      model_df <- data.frame(block = design[[block_col]], group = design$group)
      design_mat <- model.matrix(~ block + group, data = model_df)
    } else {
      model_df <- data.frame(group = design$group)
      design_mat <- model.matrix(~ group, data = model_df)
    }
    keep <- filterByExpr(dge, design = design_mat, min.count = min_count)
  } else {
    keep <- filterByExpr(dge, min.count = min_count)
  }
  
  message(sprintf("# Filtering low-count genes (min.count = %d): removed %d, kept %d",
                  min_count, sum(!keep), sum(keep)))
  dge <- dge[keep, , keep.lib.sizes = FALSE]
  if (nrow(dge) == 0) stop("No genes passed the count filter.", call. = FALSE)
  dge <- normLibSizes(dge)
  
  message(sprintf("# Method: %s | Fitting edgeR on %d genes", method, nrow(dge)))
  message(sprintf("# Contrast: %s vs %s", groups[2], groups[1]))
  
  if (method == "qlf") {
    dge <- estimateDisp(dge, design_mat)
    fit <- glmQLFit(dge, design_mat)
    coef_idx <- ncol(design_mat)
    test <- glmQLFTest(fit, coef = coef_idx)
  } else {
    dge <- estimateCommonDisp(dge)
    dge <- estimateTagwiseDisp(dge)
    test <- exactTest(dge, pair = c(groups[1], groups[2]))
  }
  
  # TMM-normalized counts on the original count scale
  scale <- dge$samples$lib.size * dge$samples$norm.factors
  norm <- sweep(dge$counts, 2, scale, "/") * mean(scale)
  list(res = topTags(test, n = Inf, sort.by = "none")$table, norm = norm)
}

result_table <- function(counts, design, res, norm) {
  groups <- levels(design$group)
  a <- design$sample[design$group == groups[1]]
  b <- design$sample[design$group == groups[2]]
  genes <- rownames(res)
  anno_cols <- setdiff(colnames(counts), design$sample)
  anno <- counts[match(genes, counts$id), anno_cols, drop = FALSE]
  rownames(anno) <- NULL
  
  pvalue <- res$PValue
  fdr <- res$FDR
  pvalue[is.na(pvalue)] <- 1
  fdr[is.na(fdr)] <- 1
  norm <- norm[genes, c(a, b), drop = FALSE]
  lfc <- as.numeric(res$logFC)
  
  tab <- data.frame(
    anno,
    baseMean   = round(rowMeans(norm), 1),
    baseMeanA  = round(rowMeans(norm[, a, drop = FALSE]), 1),
    baseMeanB  = round(rowMeans(norm[, b, drop = FALSE]), 1),
    foldChange = round(2^lfc, 3),
    log2FC     = round(lfc, 3),
    PValue     = signif(as.numeric(pvalue), 4),
    FDR        = signif(as.numeric(fdr), 4),
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  
  rownames(tab) <- genes
  tab <- tab[order(tab$FDR, tab$PValue), , drop = FALSE]
  tab$falsePos <- round(seq_len(nrow(tab)) * tab$FDR, 1)
  
  for (sample in c(a, b)) {
    tab[[sample]] <- round(norm[rownames(tab), sample], 1)
  }
  rownames(tab) <- NULL
  tab
}

report <- function(tab, pval) {
  n <- nrow(tab)
  n_p <- sum(tab$PValue < pval)
  sig <- tab$FDR < pval
  n_f <- sum(sig)
  n_up <- sum(sig & tab$log2FC > 0)
  n_dn <- sum(sig & tab$log2FC < 0)
  
  message(sprintf("# Fitted: %d genes", n))
  message(sprintf("# Uncorrected P-value < %g: %d (%.1f%%)", pval, n_p, 100 * n_p / n))
  message(sprintf("# Significant FDR < %g: %d (%.1f%%) [Up: %d | Down: %d]",
                  pval, n_f, 100 * n_f / n, n_up, n_dn))
}

# --- Main execution ---
design <- read_design(opt$design_file, opt$ref, opt$block)
counts <- read_counts(opt$count_file, design)
mat <- count_matrix(counts, design$sample)
fit <- fit_edger(mat, design, opt$method, opt$min_count, opt$block)
tab <- result_table(counts, design, fit$res, fit$norm)
report(tab, opt$pval)

dir.create(dirname(opt$result_file), showWarnings = FALSE, recursive = TRUE)
message("# Saving results to: ", opt$result_file)
write.csv(tab, opt$result_file, row.names = FALSE, quote = TRUE)