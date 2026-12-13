#!/usr/bin/env Rscript

# Heatmap of samples in a gene count or DE results matrix using ComplexHeatmap.
# Filters by FDR when an FDR column is present, optionally applies log2(CPM + 1)
# normalization, scales each gene to a row z-score capped at +/- Z_LIMIT, and
# annotates columns from the design file.

# Default parameters
DESIGN_FILE  <- "data/design.csv"
COUNT_FILE   <- "results/de_results.csv"
HEATMAP_PLOT <- "pdf/heatmap.pdf"
FDR_CUTOFF   <- 0.05
INVERT       <- FALSE
TOP_N        <- 0L
TRANSFORM    <- "log2cpm"
COLOR_BY     <- "group"
Z_LIMIT      <- 2.0
FONT_ROW     <- 8
PLOT_WIDTH   <- 9.0
PLOT_HEIGHT  <- 6.0

required_pkgs <- c("optparse", "ComplexHeatmap", "circlize", "grid")
missing_pkgs <- required_pkgs[!vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs) > 0) {
  stop(
    "Missing required packages: ", paste(missing_pkgs, collapse = ", "), "\n",
    "Install via pixi, e.g.:\n",
    "  pixi add r-optparse bioconductor-complexheatmap r-circlize",
    call. = FALSE
  )
}

suppressPackageStartupMessages({
  library(optparse)
  library(ComplexHeatmap)
  library(circlize)
  library(grid)
})

option_list <- list(
  make_option(c("-d", "--design_file"), type = "character", default = DESIGN_FILE,
              help = "Input sample design CSV [default: %default]"),
  make_option(c("-c", "--count_file"), type = "character", default = COUNT_FILE,
              help = "Input gene counts or DE results CSV [default: %default]"),
  make_option(c("-o", "--output"), type = "character", default = HEATMAP_PLOT,
              dest = "heatmap_plot", help = "Output heatmap (PDF, PNG, or JPG) [default: %default]"),
  make_option(c("-f", "--fdr"), type = "double", default = FDR_CUTOFF,
              help = "Keep genes with FDR <= cutoff when FDR column exists [default: %default]"),
  make_option(c("-i", "--invert"), action = "store_true", default = INVERT,
              help = "Keep genes that fail the FDR cutoff instead of passing"),
  make_option(c("-t", "--top"), type = "integer", default = TOP_N,
              help = "Limit to top N genes after filtering (0 = all) [default: %default]"),
  make_option(c("--transform"), type = "character", default = TRANSFORM,
              help = "Pre-z-score transform: 'log2cpm' or 'none' [default: %default]"),
  make_option(c("--color_by"), type = "character", default = COLOR_BY,
              help = "Design column used to annotate columns [default: %default]"),
  make_option(c("-z", "--zlimit"), type = "double", default = Z_LIMIT,
              dest = "z_limit", help = "Cap z-score color scale at +/- this value [default: %default]"),
  make_option(c("-w", "--width"), type = "double", default = PLOT_WIDTH,
              dest = "plot_width", help = "Plot width in inches [default: %default]"),
  make_option(c("--height"), type = "double", default = PLOT_HEIGHT,
              dest = "plot_height", help = "Plot height in inches [default: %default]")
)

opt <- parse_args(OptionParser(option_list = option_list))

if (!opt$transform %in% c("log2cpm", "none")) {
  stop("--transform must be 'log2cpm' or 'none'.", call. = FALSE)
}

filter_fdr <- function(counts, fdr, invert) {
  if (!"FDR" %in% names(counts)) return(counts)
  values <- suppressWarnings(as.numeric(counts$FDR))
  pass <- !is.na(values) & values <= fdr
  keep <- if (invert) !pass else pass
  label <- if (invert) "not passing" else "passing"
  message(sprintf("# Genes %s FDR <= %g: %d of %d", label, fdr, sum(keep), nrow(counts)))
  if (!any(keep)) stop("No genes left after the FDR filter.", call. = FALSE)
  counts[keep, , drop = FALSE]
}

read_matrix <- function(path, design, fdr, invert, top_n) {
  if (!file.exists(path)) stop("Count file not found: ", path, call. = FALSE)
  counts <- read.csv(path, strip.white = TRUE, check.names = FALSE, stringsAsFactors = FALSE)
  if (!"id" %in% names(counts)) stop("Count file must have an 'id' column.", call. = FALSE)
  
  has_fdr <- "FDR" %in% names(counts)
  counts <- filter_fdr(counts, fdr, invert)
  
  if (top_n > 0 && nrow(counts) > top_n) {
    if (has_fdr) {
      counts <- counts[order(suppressWarnings(as.numeric(counts$FDR)), na.last = TRUE), , drop = FALSE]
    }
    counts <- counts[seq_len(top_n), , drop = FALSE]
    message(sprintf("# Limiting to top %d genes", top_n))
  }
  
  missing <- setdiff(design$sample, names(counts))
  if (length(missing) > 0) {
    stop("Count file is missing samples: ", paste(missing, collapse = ", "), call. = FALSE)
  }
  
  mat <- as.matrix(counts[, design$sample, drop = FALSE])
  storage.mode(mat) <- "double"
  if (anyNA(mat)) stop("Count matrix contains missing values.", call. = FALSE)
  
  rows <- if ("name" %in% names(counts)) counts$name else counts$id
  blank <- is.na(rows) | rows == ""
  rows[blank] <- counts$id[blank]
  rownames(mat) <- make.unique(as.character(rows))
  
  attr(mat, "has_fdr") <- has_fdr
  mat
}

transform_counts <- function(mat, method) {
  if (method == "none") return(mat)
  lib_sizes <- colSums(mat)
  if (any(lib_sizes <= 0)) stop("At least one sample has zero total counts.", call. = FALSE)
  cpm <- sweep(mat, 2, lib_sizes / 1e6, FUN = "/")
  log2(cpm + 1)
}

zscore <- function(mat, limit) {
  s <- apply(mat, 1, sd)
  keep <- !is.na(s) & s > 0
  message(sprintf("# Variable genes drawn: %d of %d", sum(keep), nrow(mat)))
  if (sum(keep) < 2) stop("Not enough variable genes to draw a heatmap.", call. = FALSE)
  mat <- mat[keep, , drop = FALSE]
  z <- t(scale(t(mat)))
  z[z > limit] <- limit
  z[z < -limit] <- -limit
  dimnames(z) <- dimnames(mat)
  z
}

label_slots <- function(height, fontsize) {
  body <- max(height - 1.8, 2)
  gap <- fontsize / 72 + 0.04
  max(8, floor(body / gap))
}

spaced_rows <- function(order, n) {
  at <- unique(as.integer(round(seq(1, length(order), length.out = n))))
  order[at]
}

mark_padding <- function(n_genes, n_labels, height) {
  body <- max(height - 1.2, 2)
  gap_mm <- body / n_labels * 25.4
  font_mm <- FONT_ROW / 72 * 25.4
  row_mm <- body / n_genes * 25.4
  unit(max(1, gap_mm - font_mm + row_mm), "mm")
}

get_annotation_colors <- function(design, color_by, levels_vec) {
  # Use design$color directly when coloring by group and mapping is 1-to-1
  if (color_by == "group" && "color" %in% names(design)) {
    mapping <- unique(design[, c("group", "color")])
    if (nrow(mapping) == length(levels_vec) && !anyNA(mapping$color)) {
      return(setNames(mapping$color[match(levels_vec, mapping$group)], levels_vec))
    }
  }
  base_pal <- c("#1B9E77", "#D95F02", "#7570B3", "#E7298A",
                "#66A61E", "#E6AB02", "#A6761D", "#666666")
  pal <- if (length(levels_vec) <= length(base_pal)) {
    base_pal[seq_along(levels_vec)]
  } else {
    grDevices::hcl.colors(length(levels_vec), palette = "Dark 3")
  }
  setNames(pal, levels_vec)
}

plot_heatmap <- function(mat, design, color_by, z_limit, height) {
  dend <- as.dendrogram(hclust(dist(mat)))
  order <- order.dendrogram(dend)
  n <- min(nrow(mat), label_slots(height, FONT_ROW))
  show_all <- n >= nrow(mat)
  mark <- if (show_all) integer(0) else spaced_rows(order, n)
  
  vals <- design[[color_by]][match(colnames(mat), design$sample)]
  vals <- factor(vals, levels = unique(design[[color_by]]))
  ann_col <- get_annotation_colors(design, color_by, levels(vals))
  
  ann_args <- list(
    col = setNames(list(ann_col), color_by),
    show_annotation_name = FALSE
  )
  ann_args[[color_by]] <- vals
  top <- do.call(HeatmapAnnotation, ann_args)
  
  right <- NULL
  if (!show_all) {
    right <- rowAnnotation(
      link = anno_mark(
        at = mark,
        labels = rownames(mat)[mark],
        labels_gp = gpar(fontsize = FONT_ROW),
        link_width = unit(8, "mm"),
        padding = mark_padding(nrow(mat), length(mark), height)
      ),
      show_annotation_name = FALSE
    )
  }
  
  message(sprintf("# Row labels shown: %d of %d",
                  if (show_all) nrow(mat) else length(mark), nrow(mat)))
  
  Heatmap(
    mat,
    name = "z-score",
    col = circlize::colorRamp2(c(-z_limit, 0, z_limit), c("#2166AC", "#F7F7F7", "#B2182B")),
    cluster_rows = dend,
    cluster_columns = TRUE,
    show_row_names = show_all,
    row_names_side = "right",
    row_names_gp = gpar(fontsize = FONT_ROW),
    column_names_rot = 45,
    column_names_gp = gpar(fontsize = 9),
    top_annotation = top,
    right_annotation = right,
    column_title = sprintf("Heatmap: %s (%d genes)", color_by, nrow(mat)),
    row_dend_width = unit(12, "mm"),
    use_raster = nrow(mat) > 200,
    raster_quality = 2,
    border = FALSE
  )
}

save_heatmap <- function(ht, path, width, height) {
  ext <- tolower(tools::file_ext(path))
  if (ext == "png") {
    png(path, width = width, height = height, units = "in", res = 150)
  } else if (ext %in% c("jpg", "jpeg")) {
    jpeg(path, width = width, height = height, units = "in", res = 150, quality = 95)
  } else {
    pdf(path, width = width, height = height)
  }
  draw(
    ht,
    heatmap_legend_side = "left",
    annotation_legend_side = "left",
    padding = unit(c(16, 2, 2, 6), "mm")
  )
  invisible(dev.off())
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

message("# Loading counts from: ", opt$count_file)
mat <- read_matrix(opt$count_file, design, opt$fdr, opt$invert, opt$top)
if (nrow(mat) == 0) stop("The count data has no rows.", call. = FALSE)

message("# Transforming counts: ", opt$transform)
mat <- transform_counts(mat, opt$transform)

message(sprintf("# Scaling each gene to a z-score (capped at +/- %g)", opt$z_limit))
z <- zscore(mat, opt$z_limit)

dir.create(dirname(opt$heatmap_plot), showWarnings = FALSE, recursive = TRUE)
message("# Saving heatmap to: ", opt$heatmap_plot)
ht <- plot_heatmap(z, design, opt$color_by, opt$z_limit, opt$plot_height)
save_heatmap(ht, opt$heatmap_plot, opt$plot_width, opt$plot_height)