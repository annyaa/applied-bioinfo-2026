#!/usr/bin/env Rscript

# PCA of samples in a raw gene count matrix using DESeq2 VST.
# Keeps genes with at least MIN_COUNT reads in at least N samples
# (where N = size of the smallest group). Optionally filters by FDR
# if an FDR column is present.

required_pkgs <- c("optparse", "DESeq2", "ggplot2")
missing_pkgs <- required_pkgs[!vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs) > 0) {
  stop("Missing required packages: ", paste(missing_pkgs, collapse = ", "),
       "\nInstall them before running this script.", call. = FALSE)
}

suppressPackageStartupMessages({
  library(optparse)
  library(DESeq2)
  library(ggplot2)
})

has_ggrepel <- requireNamespace("ggrepel", quietly = TRUE)

option_list <- list(
  make_option(c("-d", "--design_file"), type = "character", default = "data/design.csv",
              help = "Input sample design CSV [default: %default]"),
  make_option(c("-c", "--count_file"), type = "character", default = "data/gene_counts.csv",
              help = "Input gene counts CSV [default: %default]"),
  make_option(c("-o", "--output"), type = "character", default = "pdf/pca.pdf",
              dest = "pca_plot", help = "Output PCA plot path [default: %default]"),
  make_option(c("-m", "--mincount"), type = "integer", default = 10L,
              dest = "min_count", help = "Minimum counts in smallest group [default: %default]"),
  make_option(c("-f", "--fdr"), type = "double", default = 0.05,
              help = "FDR cutoff when an FDR column is present [default: %default]"),
  make_option(c("-i", "--invert"), action = "store_true", default = FALSE,
              help = "Keep genes failing the FDR cutoff instead of passing"),
  make_option(c("--color_by"), type = "character", default = "group",
              help = "Design column used to color points [default: %default]"),
  make_option(c("--shape_by"), type = "character", default = NULL,
              help = "Optional design column used for point shapes [default: none]"),
  make_option(c("--ntop"), type = "integer", default = 500L,
              help = "Number of top variable genes for PCA [default: %default]"),
  make_option(c("-n", "--nudge"), type = "double", default = 1.0,
              dest = "nudge_y", help = "Label Y-nudge when ggrepel is unavailable [default: %default]"),
  make_option(c("-w", "--width"), type = "double", default = 9.0,
              dest = "plot_width", help = "Plot width in inches [default: %default]"),
  make_option(c("--height"), type = "double", default = 6.0,
              dest = "plot_height", help = "Plot height in inches [default: %default]")
)

opt <- parse_args(OptionParser(option_list = option_list))

filter_fdr <- function(counts, fdr, invert) {
  if (!"FDR" %in% names(counts)) return(counts)
  values <- suppressWarnings(as.numeric(counts$FDR))
  pass <- !is.na(values) & values < fdr
  keep <- if (invert) !pass else pass
  label <- if (invert) "not passing" else "passing"
  message(sprintf("# Genes %s FDR < %g: %d of %d", label, fdr, sum(keep), nrow(counts)))
  if (!any(keep)) stop("No genes left after the FDR filter.", call. = FALSE)
  counts[keep, , drop = FALSE]
}

read_matrix <- function(path, design, fdr, invert) {
  if (!file.exists(path)) stop("Count file not found: ", path, call. = FALSE)
  counts <- read.csv(path, strip.white = TRUE, check.names = FALSE, stringsAsFactors = FALSE)
  if (!"id" %in% names(counts)) stop("Count file must have an 'id' column.", call. = FALSE)
  has_fdr <- "FDR" %in% names(counts)
  counts <- filter_fdr(counts, fdr, invert)
  
  missing <- setdiff(design$sample, names(counts))
  if (length(missing) > 0) {
    stop("Count file is missing samples: ", paste(missing, collapse = ", "), call. = FALSE)
  }
  
  mat <- as.matrix(counts[, design$sample, drop = FALSE])
  if (anyNA(mat)) stop("Count matrix contains NA values.", call. = FALSE)
  mat <- round(mat)
  storage.mode(mat) <- "integer"
  rownames(mat) <- counts$id
  attr(mat, "has_fdr") <- has_fdr
  mat
}

filter_counts <- function(mat, design, min_count) {
  n <- min(table(design$group))
  keep <- rowSums(mat >= min_count) >= n
  message(sprintf("# Smallest group has %d samples", n))
  message(sprintf("# Genes retained (count >= %d): %d of %d", min_count, sum(keep), nrow(mat)))
  mat[keep, , drop = FALSE]
}

vst_matrix <- function(mat, design, color_by, shape_by) {
  cols_needed <- unique(c("group", color_by, shape_by))
  coldata <- data.frame(row.names = design$sample)
  for (col in cols_needed) {
    coldata[[col]] <- factor(design[[col]], levels = unique(design[[col]]))
  }
  
  dds <- DESeqDataSetFromMatrix(countData = mat, colData = coldata, design = ~group)
  
  if (nrow(dds) < 1000) {
    message("# Fewer than 1000 genes; using varianceStabilizingTransformation()")
    return(varianceStabilizingTransformation(dds, blind = TRUE))
  }
  
  tryCatch(
    vst(dds, blind = TRUE),
    error = function(e) {
      message("# vst() failed (", conditionMessage(e), "); falling back to varianceStabilizingTransformation()")
      varianceStabilizingTransformation(dds, blind = TRUE)
    }
  )
}

plot_pca <- function(vsd, color_by, shape_by, ntop, nudge_y, n_genes) {
  intgroup <- unique(c(color_by, shape_by))
  pca_data <- plotPCA(vsd, intgroup = intgroup, ntop = min(ntop, nrow(vsd)), returnData = TRUE)
  pct_var <- round(100 * attr(pca_data, "percentVar"))
  
  aes_map <- if (!is.null(shape_by)) {
    aes(x = PC1, y = PC2, color = .data[[color_by]], shape = .data[[shape_by]])
  } else {
    aes(x = PC1, y = PC2, color = .data[[color_by]])
  }
  
  p <- ggplot(pca_data, aes_map) +
    geom_point(size = 3, alpha = 0.9) +
    xlab(paste0("PC1: ", pct_var[1], "% variance")) +
    ylab(paste0("PC2: ", pct_var[2], "% variance")) +
    coord_fixed() +
    theme_bw(base_size = 12) +
    labs(
      title = paste("PCA colored by", color_by),
      subtitle = sprintf("Top %d variable genes | %d genes retained after filtering",
                         min(ntop, nrow(vsd)), n_genes),
      color = color_by,
      shape = shape_by
    )
  
  if (has_ggrepel) {
    p <- p + ggrepel::geom_text_repel(aes(label = name), size = 3, show.legend = FALSE)
  } else {
    p <- p + geom_text(aes(label = name), position = position_nudge(y = nudge_y),
                       size = 3, show.legend = FALSE)
  }
  p
}

# --- Main execution ---
message("# Loading design from: ", opt$design_file)
if (!file.exists(opt$design_file)) stop("Design file not found: ", opt$design_file, call. = FALSE)
design <- read.csv(opt$design_file, strip.white = TRUE, stringsAsFactors = FALSE)

if (!all(c("sample", "group") %in% names(design))) {
  stop("Design file must have 'sample' and 'group' columns.", call. = FALSE)
}
if (anyDuplicated(design$sample)) {
  stop("Design file contains duplicate sample IDs.", call. = FALSE)
}
if (!opt$color_by %in% names(design)) {
  stop("Design file has no column: ", opt$color_by, call. = FALSE)
}
if (!is.null(opt$shape_by) && !opt$shape_by %in% names(design)) {
  stop("Design file has no column: ", opt$shape_by, call. = FALSE)
}

message("# Loading gene counts from: ", opt$count_file)
mat <- read_matrix(opt$count_file, design, opt$fdr, opt$invert)
if (nrow(mat) == 0) stop("The count data has no rows.", call. = FALSE)

mat <- filter_counts(mat, design, opt$min_count)
if (nrow(mat) == 0) stop("No genes passed the count filter.", call. = FALSE)

message("# Applying variance stabilizing transformation")
vsd <- vst_matrix(mat, design, opt$color_by, opt$shape_by)

dir.create(dirname(opt$pca_plot), showWarnings = FALSE, recursive = TRUE)
message("# Saving PCA plot to: ", opt$pca_plot)
p <- plot_pca(vsd, opt$color_by, opt$shape_by, opt$ntop, opt$nudge_y, nrow(mat))
ggsave(opt$pca_plot, plot = p, width = opt$plot_width, height = opt$plot_height)