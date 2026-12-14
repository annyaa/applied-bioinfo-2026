#!/usr/bin/env Rscript

# Functional enrichment plotting suite (ORA + GSEA).
# Generates up to 9 publication-grade PDF figures:
#   1. Mirrored horizontal bar plot (Up on left, Down on right; length = gene count)
#   2. Lollipop plot (circle size = gene count)
#   3. GO dot plot (% of input genes on x-axis, p.adjust as color, size = gene count)
#   4. Heatmap of per-term mean expression z-scores across samples
#   5. UpSet plot of gene overlap among top enriched terms
#   6. Term overlap network (Jaccard similarity >= JACCARD_MIN)
#   7. Semantic-space clustering plot (simplifyEnrichment::GO_similarity + simplifyGO)
#   8. GSEA running enrichment-score plot (top GO term or user-specified GO ID)
#   9. GSEA ridgeplot (log2FC distribution of genes annotated to top GSEA terms)

# --- Tunable Parameters ---
DESIGN_FILE  <- "data/design.csv"
DE_FILE      <- "results/edger.csv"
ORA_FILE     <- "results/ora_terms.csv"
ZSCORE_FILE  <- "results/ora_scores.csv"
OUT_DIR      <- "pdf"
PLOTS        <- "all"         # "all" or comma-separated subset, e.g. "1,2,3,4,5"
TOP_N        <- 15L           # Max terms per direction (or total for UpSet/network)
JACCARD_MIN  <- 0.2           # Minimum Jaccard similarity for network edges
ONT          <- "BP"          # GO ontology for simplifyGO and gseGO (BP, MF, CC)
ORG_DB       <- "org.Hs.eg.db"
NAME_COL     <- "name"
KEY_TYPE     <- "SYMBOL"
GSEA_TERM    <- ""            # Optional specific GO ID for Plot 8 (blank = top term)
GSEA_PADJ    <- 0.05
PLOT_WIDTH   <- 10.0
PLOT_HEIGHT  <- 7.0

required_pkgs <- c("optparse", "ggplot2", "ComplexHeatmap", "circlize", "grid")
missing_pkgs <- required_pkgs[!vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs) > 0) {
  stop(
    "Missing required packages: ", paste(missing_pkgs, collapse = ", "), "\n",
    "Install via pixi, e.g.: pixi add r-optparse r-ggplot2 bioconductor-complexheatmap r-circlize",
    call. = FALSE
  )
}

suppressPackageStartupMessages({
  library(optparse)
  library(ggplot2)
  library(ComplexHeatmap)
  library(circlize)
  library(grid)
})

option_list <- list(
  make_option(c("-d", "--design_file"), type = "character", default = DESIGN_FILE,
              help = "Sample design CSV [default: %default]"),
  make_option(c("-e", "--de_file"), type = "character", default = DE_FILE,
              help = "DE results CSV (needed for GSEA plots 8-9) [default: %default]"),
  make_option(c("-r", "--ora_file"), type = "character", default = ORA_FILE,
              help = "ORA enrichment terms CSV [default: %default]"),
  make_option(c("-z", "--zscore_file"), type = "character", default = ZSCORE_FILE,
              help = "ORA per-term mean z-scores CSV [default: %default]"),
  make_option(c("-o", "--out_dir"), type = "character", default = OUT_DIR,
              help = "Output directory for PDF plots [default: %default]"),
  make_option(c("-p", "--plots"), type = "character", default = PLOTS,
              help = "Plots to run: 'all' or comma-separated 1-9 [default: %default]"),
  make_option(c("-t", "--top_n"), type = "integer", default = TOP_N,
              help = "Top N terms to display [default: %default]"),
  make_option(c("-j", "--jaccard"), type = "double", default = JACCARD_MIN,
              help = "Minimum Jaccard similarity for network edges [default: %default]"),
  make_option(c("--ont"), type = "character", default = ONT,
              help = "GO ontology for simplifyGO & gseGO: BP, MF, CC [default: %default]"),
  make_option(c("--orgdb"), type = "character", default = ORG_DB,
              help = "OrgDb package for gseGO [default: %default]"),
  make_option(c("--name"), type = "character", default = NAME_COL,
              help = "Gene ID column in DE file for gseGO [default: %default]"),
  make_option(c("--keytype"), type = "character", default = KEY_TYPE,
              help = "Gene ID keyType for gseGO [default: %default]"),
  make_option(c("--gsea_term"), type = "character", default = GSEA_TERM,
              help = "Specific GO ID for Plot 8 (blank = top enriched term)"),
  make_option(c("--gsea_padj"), type = "double", default = GSEA_PADJ,
              help = "Adjusted p-value cutoff for gseGO [default: %default]"),
  make_option(c("-w", "--width"), type = "double", default = PLOT_WIDTH,
              help = "Plot width in inches [default: %default]"),
  make_option(c("--height"), type = "double", default = PLOT_HEIGHT,
              help = "Plot height in inches [default: %default]")
)

opt <- parse_args(OptionParser(option_list = option_list))
dir.create(opt$out_dir, showWarnings = FALSE, recursive = TRUE)

selected_plots <- if (tolower(opt$plots) == "all") {
  1:9
} else {
  as.integer(trimws(strsplit(opt$plots, ",")[[1]]))
}

# Helper: truncate long GO descriptions for readable axes
short_label <- function(x, width = 48) {
  ifelse(nchar(x) > width, paste0(substr(x, 1, width - 3), "..."), x)
}

# Helper: select top N terms per direction
top_per_dir <- function(ora, n) {
  up <- ora[ora$direction == "up", , drop = FALSE]
  dn <- ora[ora$direction == "down", , drop = FALSE]
  up <- head(up[order(up$p.adjust), , drop = FALSE], n)
  dn <- head(dn[order(dn$p.adjust), , drop = FALSE], n)
  rbind(up, dn)
}

# Load ORA inputs if any of plots 1-7 are requested
if (any(selected_plots %in% 1:7)) {
  if (!file.exists(opt$ora_file)) stop("ORA file not found: ", opt$ora_file, call. = FALSE)
  ora <- read.csv(opt$ora_file, stringsAsFactors = FALSE, check.names = FALSE)
  ora$short_desc <- make.unique(short_label(ora$description))
}

# ==============================================================================
# 1. Horizontal Bar Plot (Up on LEFT, Down on RIGHT; bar length = gene count)
# ==============================================================================
if (1 %in% selected_plots) {
  message("# [1/9] Generating mirrored horizontal bar plot...")
  df1 <- top_per_dir(ora, opt$top_n)
  df1$signed_count <- ifelse(df1$direction == "up", -df1$count, df1$count)
  df1$direction_lbl <- ifelse(df1$direction == "up", "Upregulated", "Downregulated")
  df1$short_desc <- factor(df1$short_desc, levels = df1$short_desc[order(df1$signed_count)])
  
  max_c <- max(df1$count, na.rm = TRUE)
  p1 <- ggplot(df1, aes(x = signed_count, y = short_desc, fill = direction_lbl)) +
    geom_col(width = 0.75) +
    geom_vline(xintercept = 0, color = "grey30", linewidth = 0.5) +
    scale_x_continuous(
      limits = c(-max_c * 1.1, max_c * 1.1),
      labels = function(x) abs(x)
    ) +
    scale_fill_manual(values = c("Upregulated" = "#B2182B", "Downregulated" = "#2166AC")) +
    labs(
      title = "Enriched GO Terms by Direction",
      subtitle = "Upregulated (left) vs. Downregulated (right)",
      x = "Number of Annotated Genes",
      y = NULL,
      fill = "Direction"
    ) +
    theme_bw(base_size = 11) +
    theme(legend.position = "top")
  
  ggsave(file.path(opt$out_dir, "01_ora_barplot.pdf"), p1, width = opt$width, height = opt$height)
}

# ==============================================================================
# 2. Lollipop Plot (circle size = number of annotated genes)
# ==============================================================================
if (2 %in% selected_plots) {
  message("# [2/9] Generating lollipop plot...")
  df2 <- top_per_dir(ora, opt$top_n)
  df2$short_desc <- factor(df2$short_desc, levels = rev(unique(df2$short_desc[order(df2$direction, df2$p.adjust)])))
  
  p2 <- ggplot(df2, aes(x = neglog10_padj, y = short_desc, color = direction)) +
    geom_segment(aes(x = 0, xend = neglog10_padj, y = short_desc, yend = short_desc), linewidth = 0.7) +
    geom_point(aes(size = count)) +
    scale_color_manual(values = c("up" = "#B2182B", "down" = "#2166AC"),
                       labels = c("up" = "Upregulated", "down" = "Downregulated")) +
    scale_size_continuous(range = c(2.5, 8)) +
    labs(
      title = "GO Enrichment Lollipop Plot",
      x = expression(-log[10]("adjusted p-value")),
      y = NULL,
      size = "Gene Count",
      color = "Direction"
    ) +
    theme_bw(base_size = 11)
  
  ggsave(file.path(opt$out_dir, "02_ora_lollipop.pdf"), p2, width = opt$width, height = opt$height)
}

# ==============================================================================
# 3. GO Dot Plot (% of input genes on x-axis, p.adjust as color, size = count)
# ==============================================================================
if (3 %in% selected_plots) {
  message("# [3/9] Generating GO dot plot (% input genes)...")
  df3 <- top_per_dir(ora, opt$top_n)
  df3$pct_input <- 100 * df3$ratio
  df3$short_desc <- factor(df3$short_desc, levels = df3$short_desc[order(df3$pct_input)])
  
  p3 <- ggplot(df3, aes(x = pct_input, y = short_desc, size = count, color = p.adjust)) +
    geom_point(alpha = 0.9) +
    facet_grid(direction ~ ., scales = "free_y", space = "free_y",
               labeller = labeller(direction = c(up = "Upregulated", down = "Downregulated"))) +
    scale_color_viridis_c(option = "turbo", direction = -1, trans = "log10") +
    scale_size_continuous(range = c(2.5, 8)) +
    labs(
      title = "GO Dot Plot: Percent of Input Genes Annotated",
      x = "Percent of Input Genes (%)",
      y = NULL,
      size = "Gene Count",
      color = "Adjusted P-value"
    ) +
    theme_bw(base_size = 11)
  
  ggsave(file.path(opt$out_dir, "03_ora_dotplot.pdf"), p3, width = opt$width, height = opt$height)
}

# ==============================================================================
# 4. Heatmap of Mean Gene Expression Z-Scores per Term
# ==============================================================================
if (4 %in% selected_plots) {
  message("# [4/9] Generating per-term mean expression heatmap...")
  if (!file.exists(opt$zscore_file)) stop("Z-score file not found: ", opt$zscore_file, call. = FALSE)
  if (!file.exists(opt$design_file)) stop("Design file not found: ", opt$design_file, call. = FALSE)
  
  zs <- read.csv(opt$zscore_file, stringsAsFactors = FALSE)
  design <- read.csv(opt$design_file, stringsAsFactors = FALSE)
  top_ids <- unique(top_per_dir(ora, opt$top_n)$id)
  zs_sub <- zs[zs$id %in% top_ids, , drop = FALSE]
  
  # Pivot to term x sample matrix
  terms <- unique(zs_sub$label)
  samples <- design$sample
  mat <- matrix(NA_real_, nrow = length(terms), ncol = length(samples),
                dimnames = list(short_label(terms, 50), samples))
  for (i in seq_len(nrow(zs_sub))) {
    r <- match(zs_sub$label[i], terms)
    c <- match(zs_sub$sample[i], samples)
    if (!is.na(r) && !is.na(c)) mat[r, c] <- zs_sub$zscore[i]
  }
  mat <- mat[stats::complete.cases(mat), , drop = FALSE]
  
  grp <- factor(design$group, levels = unique(design$group))
  grp_cols <- setNames(c("#1B9E77", "#D95F02", "#7570B3", "#E7298A")[seq_along(levels(grp))], levels(grp))
  top_ann <- HeatmapAnnotation(Group = grp, col = list(Group = grp_cols), show_annotation_name = FALSE)
  
  z_lim <- max(1.5, min(2.5, max(abs(mat), na.rm = TRUE)))
  ht <- Heatmap(
    mat,
    name = "Mean z-score",
    col = colorRamp2(c(-z_lim, 0, z_lim), c("#2166AC", "#F7F7F7", "#B2182B")),
    top_annotation = top_ann,
    cluster_columns = TRUE,
    cluster_rows = TRUE,
    row_names_gp = gpar(fontsize = 8.5),
    column_names_rot = 45,
    column_title = "Mean Expression (z-score) of Genes Annotated to Enriched Terms"
  )
  
  pdf(file.path(opt$out_dir, "04_ora_heatmap.pdf"), width = opt$width, height = opt$height)
  draw(ht, heatmap_legend_side = "left", annotation_legend_side = "left",
       padding = unit(c(10, 4, 4, 10), "mm"))
  invisible(dev.off())
}

# ==============================================================================
# 5. UpSet Plot of Gene Overlap Among Selected Terms
# ==============================================================================
if (5 %in% selected_plots) {
  message("# [5/9] Generating UpSet plot of gene overlap...")
  df5 <- head(ora[order(ora$p.adjust), , drop = FALSE], min(10L, opt$top_n))
  gene_sets <- setNames(strsplit(df5$genes, "/"), df5$short_desc)
  cm <- make_comb_mat(gene_sets, mode = "distinct")
  # Keep top 25 non-empty intersections for readability
  if (length(comb_size(cm)) > 25) {
    cm <- cm[order(comb_size(cm), decreasing = TRUE)[1:25]]
  }
  
  pdf(file.path(opt$out_dir, "05_ora_upset.pdf"), width = opt$width, height = opt$height)
  draw(
    UpSet(
      cm,
      comb_order = order(comb_size(cm), decreasing = TRUE),
      top_annotation = upset_top_annotation(cm, add_numbers = TRUE,
                                            axis_param = list(gp = gpar(fontsize = 9))),
      right_annotation = upset_right_annotation(cm, add_numbers = TRUE),
      row_names_gp = gpar(fontsize = 9)
    ),
    column_title = "Gene Overlap Across Top Enriched GO Terms"
  )
  invisible(dev.off())
}

# ==============================================================================
# 6. Term Overlap Network (Jaccard similarity >= JACCARD_MIN)
# ==============================================================================
if (6 %in% selected_plots) {
  message("# [6/9] Generating term overlap network (Jaccard >= ", opt$jaccard, ")...")
  if (!requireNamespace("igraph", quietly = TRUE) || !requireNamespace("ggraph", quietly = TRUE)) {
    message("# Skipping Plot 6: install missing packages with: pixi add r-igraph r-ggraph")
  } else {
    suppressPackageStartupMessages({
      library(igraph)
      library(ggraph)
    })
    df6 <- head(ora[order(ora$p.adjust), , drop = FALSE], min(30L, opt$top_n * 2L))
    df6$node_id <- paste0(df6$id, "_", df6$direction)
    gsets <- strsplit(df6$genes, "/")
    n_t <- nrow(df6)
    edges <- list()
    for (i in seq_len(n_t - 1)) {
      for (j in (i + 1):n_t) {
        inter <- length(intersect(gsets[[i]], gsets[[j]]))
        union_sz <- length(union(gsets[[i]], gsets[[j]]))
        jacc <- if (union_sz > 0) inter / union_sz else 0
        if (jacc >= opt$jaccard) {
          edges[[length(edges) + 1]] <- data.frame(
            from = df6$node_id[i], to = df6$node_id[j], jaccard = jacc, stringsAsFactors = FALSE
          )
        }
      }
    }
    
    if (length(edges) == 0) {
      message("# No term pairs reached Jaccard >= ", opt$jaccard, "; skipping Plot 6.")
    } else {
      edge_df <- do.call(rbind, edges)
      node_df <- data.frame(
        name = df6$node_id,
        label = short_label(df6$description, 32),
        count = df6$count,
        padj = df6$p.adjust,
        direction = df6$direction,
        stringsAsFactors = FALSE
      )
      g <- graph_from_data_frame(edge_df, vertices = node_df, directed = FALSE)
      
      set.seed(42)
      p6 <- ggraph(g, layout = "fr") +
        geom_edge_link(aes(width = jaccard, alpha = jaccard), color = "grey60") +
        geom_node_point(aes(size = count, color = padj)) +
        geom_node_text(aes(label = label), repel = TRUE, size = 2.8, max.overlaps = 30) +
        scale_edge_width(range = c(0.4, 2.5), name = "Jaccard") +
        scale_edge_alpha(range = c(0.35, 0.9), guide = "none") +
        scale_color_viridis_c(option = "turbo", direction = -1, trans = "log10", name = "Adjusted P-value") +
        scale_size_continuous(range = c(3, 9), name = "Gene Count") +
        labs(
          title = "GO Term Overlap Network",
          subtitle = sprintf("Edges connect term pairs with Jaccard similarity >= %g", opt$jaccard)
        ) +
        theme_void(base_size = 11) +
        theme(plot.margin = margin(10, 10, 10, 10))
      
      ggsave(file.path(opt$out_dir, "06_ora_network.pdf"), p6, width = opt$width, height = opt$height)
    }
  }
}

# ==============================================================================
# 7. Semantic-Space Plot (simplifyEnrichment::GO_similarity + simplifyGO)
# ==============================================================================
if (7 %in% selected_plots) {
  message("# [7/9] Generating semantic-space plot (simplifyEnrichment)...")
  if (!requireNamespace("simplifyEnrichment", quietly = TRUE)) {
    message("# Skipping Plot 7: install with: pixi add bioconductor-simplifyenrichment")
  } else {
    go_ids <- unique(ora$id[ora$ontology == opt$ont])
    if (length(go_ids) < 5) {
      message("# Fewer than 5 GO terms in ontology ", opt$ont, "; skipping Plot 7.")
    } else {
      mat_sim <- simplifyEnrichment::GO_similarity(go_ids, ont = opt$ont)
      pdf(file.path(opt$out_dir, "07_ora_semantic_space.pdf"), width = opt$width, height = opt$height)
      simplifyEnrichment::simplifyGO(mat_sim)
      invisible(dev.off())
    }
  }
}

# ==============================================================================
# 8 & 9. GSEA Running Enrichment Score Plot & Ridgeplot
# ==============================================================================
if (any(selected_plots %in% 8:9)) {
  gsea_pkgs <- c("clusterProfiler", "enrichplot", "ggridges", opt$orgdb)
  miss_gsea <- gsea_pkgs[!vapply(gsea_pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(miss_gsea) > 0) {
    message("# Skipping Plots 8-9: missing packages: ", paste(miss_gsea, collapse = ", "))
    message("# Install with: pixi add bioconductor-clusterprofiler bioconductor-enrichplot r-ggridges bioconductor-",
            tolower(opt$orgdb))
  } else {
    suppressPackageStartupMessages({
      library(clusterProfiler)
      library(enrichplot)
      library(opt$orgdb, character.only = TRUE)
    })
    
    if (!file.exists(opt$de_file)) stop("DE file not found for GSEA: ", opt$de_file, call. = FALSE)
    de <- read.csv(opt$de_file, stringsAsFactors = FALSE, check.names = FALSE)
    if (!"log2FC" %in% names(de) && "log2FoldChange" %in% names(de)) de$log2FC <- de$log2FoldChange
    
    de$gene <- as.character(de[[opt$name]])
    if (opt$keytype == "ENSEMBL") de$gene <- sub("\\.[0-9]+$", "", de$gene)
    de <- de[!is.na(de$gene) & de$gene != "" & !is.na(de$log2FC), , drop = FALSE]
    de <- de[order(abs(de$log2FC), decreasing = TRUE), , drop = FALSE]
    de <- de[!duplicated(de$gene), , drop = FALSE]
    
    gene_list <- sort(setNames(de$log2FC, de$gene), decreasing = TRUE)
    message("# Running gseGO (", opt$ont, ") on ", length(gene_list), " ranked genes...")
    set.seed(42)
    gsea_res <- gseGO(
      geneList     = gene_list,
      OrgDb        = get(opt$orgdb),
      keyType      = opt$keytype,
      ont          = opt$ont,
      pvalueCutoff = opt$gsea_padj,
      verbose      = FALSE
    )
    
    if (is.null(gsea_res) || nrow(as.data.frame(gsea_res)) == 0) {
      message("# No significant GSEA terms found at padj < ", opt$gsea_padj, "; skipping Plots 8-9.")
    } else {
      gsea_df <- as.data.frame(gsea_res)
      
      # 8. GSEA Running Enrichment Score Plot
      if (8 %in% selected_plots) {
        term_id <- if (nzchar(opt$gsea_term)) opt$gsea_term else gsea_df$ID[1]
        term_title <- gsea_df$Description[match(term_id, gsea_df$ID)]
        if (is.na(term_title)) stop("Requested --gsea_term '", term_id, "' not found in GSEA results.", call. = FALSE)
        message("# [8/9] Generating GSEA running score plot for ", term_id, " (", term_title, ")...")
        p8 <- gseaplot2(gsea_res, geneSetID = term_id, title = paste0(term_title, " (", term_id, ")"))
        pdf(file.path(opt$out_dir, "08_gsea_running_score.pdf"), width = opt$width, height = opt$height)
        print(p8)
        invisible(dev.off())
      }
    }
  }
}

message("# Done. Plots saved in: ", opt$out_dir)