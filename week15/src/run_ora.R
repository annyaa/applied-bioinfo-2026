#!/usr/bin/env Rscript

# GO over-representation analysis (ORA) with clusterProfiler.
# Input: DE table from src/run_edger.R (or DESeq2) with gene IDs, log2FC, FDR,
#        and normalized sample columns.
# Outputs:
#   ORA_FILE    - one row per enriched GO term and direction (for bar/dot/lollipop plots)
#   ZSCORE_FILE - per-term mean log2(x + 1) z-scores per sample (for heatmaps)

# --- Tunable Parameters ---
DESIGN_FILE <- "data/design.csv"
COUNT_FILE  <- "results/edger.csv"
ORA_FILE    <- "results/ora_terms.csv"
ZSCORE_FILE <- "results/ora_scores.csv"
NAME_COL    <- "name"
KEY_TYPE    <- "SYMBOL"       # SYMBOL, ENSEMBL, or ENTREZID
ORG_DB      <- "org.Hs.eg.db"
ONT         <- "BP"           # BP, MF, CC, or ALL
FDR_CUTOFF  <- 0.05
MIN_LFC     <- 0.0
PADJ        <- 0.05
MIN_SIZE    <- 10L
MAX_SIZE    <- 500L
SIMPLIFY    <- FALSE
SIM_CUTOFF  <- 0.7

if (!requireNamespace("optparse", quietly = TRUE)) {
  stop("Missing required package: optparse\nInstall with: pixi add r-optparse", call. = FALSE)
}
suppressPackageStartupMessages(library(optparse))

option_list <- list(
  make_option(c("-d", "--design_file"), type = "character", default = DESIGN_FILE,
              help = "Input sample design CSV [default: %default]"),
  make_option(c("-c", "--count_file"), type = "character", default = COUNT_FILE,
              help = "Input differential expression CSV [default: %default]"),
  make_option(c("-o", "--output"), type = "character", default = ORA_FILE,
              dest = "ora_file", help = "Output enrichment terms CSV [default: %default]"),
  make_option(c("-z", "--zscore"), type = "character", default = ZSCORE_FILE,
              dest = "zscore_file", help = "Output per-term mean z-scores CSV [default: %default]"),
  make_option(c("-n", "--name"), type = "character", default = NAME_COL,
              dest = "name_col", help = "Column with gene identifiers [default: %default]"),
  make_option(c("-k", "--keytype"), type = "character", default = KEY_TYPE,
              dest = "key_type", help = "Identifier type: SYMBOL, ENSEMBL, ENTREZID [default: %default]"),
  make_option(c("-g", "--orgdb"), type = "character", default = ORG_DB,
              dest = "org_db", help = "Organism annotation package [default: %default]"),
  make_option(c("-t", "--ont"), type = "character", default = ONT,
              help = "GO ontology: BP, MF, CC, or ALL [default: %default]"),
  make_option(c("-f", "--fdr"), type = "double", default = FDR_CUTOFF,
              help = "Select genes with FDR < cutoff [default: %default]"),
  make_option(c("-l", "--lfc"), type = "double", default = MIN_LFC,
              dest = "min_lfc", help = "Select genes with |log2FC| >= cutoff [default: %default]"),
  make_option(c("-p", "--padj"), type = "double", default = PADJ,
              help = "Report terms with adjusted p-value < cutoff [default: %default]"),
  make_option(c("--min_size"), type = "integer", default = MIN_SIZE,
              help = "Smallest GO term size tested [default: %default]"),
  make_option(c("--max_size"), type = "integer", default = MAX_SIZE,
              help = "Largest GO term size tested [default: %default]"),
  make_option(c("-s", "--simplify"), action = "store_true", default = SIMPLIFY,
              help = "Remove redundant GO terms with clusterProfiler::simplify()"),
  make_option(c("--sim_cutoff"), type = "double", default = SIM_CUTOFF,
              help = "Semantic similarity cutoff for --simplify [default: %default]")
)

opt <- parse_args(OptionParser(option_list = option_list))
opt$ont <- match.arg(opt$ont, c("BP", "MF", "CC", "ALL"))

# --- Bioconductor / pixi package & annotation data loader ---
MIRRORS <- c(
  BIOCONDUCTOR      = "https://bioconductor.org",
  GALAXY_BIOARCHIVE = "https://bioarchive.galaxyproject.org",
  GALAXY_DEPOT      = "https://depot.galaxyproject.org"
)

has_pkg <- function(pkg) nzchar(system.file(package = pkg))

stub_file <- function(pkg) {
  prefix <- Sys.getenv("CONDA_PREFIX")
  path <- file.path(prefix, "bin", paste0(".bioconductor-", tolower(pkg), "-post-link.sh"))
  if (nzchar(prefix) && file.exists(path)) path else ""
}

check_pkgs <- function(pkgs) {
  miss <- pkgs[!vapply(pkgs, has_pkg, logical(1)) & !nzchar(vapply(pkgs, stub_file, character(1)))]
  if (!length(miss)) return(invisible())
  stop(
    "Missing libraries: ", paste(miss, collapse = ", "), "\n",
    "R in use: ", R.home(), "\n",
    "Install with:\n  pixi add ", paste(paste0("bioconductor-", tolower(miss)), collapse = " "),
    call. = FALSE
  )
}

get_data <- function(pkg) {
  message("# Downloading annotation data for ", pkg)
  prefix <- Sys.getenv("CONDA_PREFIX")
  key <- sub('.*installBiocDataPackage.sh "([^"]+)".*', "\\1",
             paste(readLines(stub_file(pkg)), collapse = " "))
  info <- jsonlite::fromJSON(
    file.path(prefix, "share", "bioconductor-data-packages", "dataURLs.json")
  )[[key]]
  if (is.null(info)) stop("No download URL for: ", key, call. = FALSE)
  tarball <- file.path(tempdir(), info$fn)
  for (url in info$urls) {
    for (m in names(MIRRORS)) url <- sub(paste0("^", m), MIRRORS[[m]], url)
    ok <- tryCatch(download.file(url, tarball, mode = "wb", quiet = TRUE) == 0, error = function(e) FALSE)
    if (ok && unname(tools::md5sum(tarball)) == info$md5) {
      message("# Installing ", pkg, " into: ", .libPaths()[1])
      install.packages(tarball, repos = NULL, type = "source", lib = .libPaths()[1], quiet = TRUE)
      return(invisible())
    }
  }
  stop("Could not download annotation data for: ", pkg, call. = FALSE)
}

load_pkg <- function(pkg) {
  err <- tryCatch({
    suppressPackageStartupMessages(library(pkg, character.only = TRUE))
    NULL
  }, error = function(e) conditionMessage(e))
  if (!is.null(err)) stop("Failed to load library '", pkg, "': ", err, call. = FALSE)
}

bioc_pkgs <- c("clusterProfiler", "AnnotationDbi", "GO.db", opt$org_db)
check_pkgs(bioc_pkgs)
options(timeout = max(600, getOption("timeout")))
for (pkg in bioc_pkgs) if (!has_pkg(pkg)) get_data(pkg)
for (pkg in bioc_pkgs) load_pkg(pkg)

# --- Core Functions ---
read_design <- function(path) {
  message("# Loading design from: ", path)
  if (!file.exists(path)) stop("Design file not found: ", path, call. = FALSE)
  design <- read.csv(path, strip.white = TRUE, stringsAsFactors = FALSE)
  if (!all(c("sample", "group") %in% names(design))) {
    stop("Design file must have 'sample' and 'group' columns.", call. = FALSE)
  }
  if (anyDuplicated(design$sample)) stop("Design file contains duplicate sample IDs.", call. = FALSE)
  design
}

read_table <- function(path, name_col, key_type, design) {
  message("# Loading DE table from: ", path)
  if (!file.exists(path)) stop("DE table not found: ", path, call. = FALSE)
  tab <- read.csv(path, strip.white = TRUE, check.names = FALSE, stringsAsFactors = FALSE)
  
  # Support both edgeR (log2FC) and DESeq2 (log2FoldChange)
  if (!"log2FC" %in% names(tab) && "log2FoldChange" %in% names(tab)) {
    tab$log2FC <- tab$log2FoldChange
  }
  
  need <- c(name_col, "log2FC", "FDR")
  miss <- setdiff(need, names(tab))
  if (length(miss)) stop("Table is missing columns: ", paste(miss, collapse = ", "), call. = FALSE)
  
  miss_samples <- setdiff(design$sample, names(tab))
  if (length(miss_samples)) {
    stop("Table is missing samples: ", paste(miss_samples, collapse = ", "), call. = FALSE)
  }
  
  tab$gene <- as.character(tab[[name_col]])
  if (key_type == "ENSEMBL") {
    tab$gene <- sub("\\.[0-9]+$", "", tab$gene)
  }
  
  tab <- tab[!is.na(tab$gene) & tab$gene != "", , drop = FALSE]
  tab$FDR[is.na(tab$FDR)] <- 1
  # Sort by FDR before deduplicating so the most significant entry is retained
  tab <- tab[order(tab$FDR), , drop = FALSE]
  tab <- tab[!duplicated(tab$gene), , drop = FALSE]
  
  message(sprintf("# Unique genes with valid '%s': %d", name_col, nrow(tab)))
  tab
}

select_genes <- function(tab, fdr, min_lfc, org_db, key_type) {
  keep <- tab$FDR < fdr & abs(tab$log2FC) >= min_lfc
  up <- tab$gene[keep & tab$log2FC > 0]
  down <- tab$gene[keep & tab$log2FC < 0]
  
  # Check how many genes map to the OrgDb
  valid_keys <- AnnotationDbi::keys(get(org_db), keytype = key_type)
  n_univ_mapped <- sum(tab$gene %in% valid_keys)
  message(sprintf("# Selection: FDR < %g and |log2FC| >= %g", fdr, min_lfc))
  message(sprintf("# Upregulated: %d | Downregulated: %d | Background: %d (%d mapped to %s)",
                  length(up), length(down), nrow(tab), n_univ_mapped, org_db))
  
  if (n_univ_mapped == 0) {
    stop("Zero genes mapped to ", org_db, " using keyType '", key_type,
         "'. Check --name, --keytype, and --orgdb.", call. = FALSE)
  }
  list(up = up, down = down, universe = tab$gene)
}

run_ora <- function(genes, universe, dir, opt) {
  message(sprintf("# Running enrichGO on %d %s genes...", length(genes), dir))
  if (!length(genes)) return(data.frame())
  
  ego <- enrichGO(
    gene          = genes,
    universe      = universe,
    OrgDb         = opt$org_db,
    keyType       = opt$key_type,
    ont           = opt$ont,
    pvalueCutoff  = opt$padj,
    qvalueCutoff  = 1,
    minGSSize     = opt$min_size,
    maxGSSize     = opt$max_size
  )
  
  if (is.null(ego) || !nrow(ego)) {
    message(sprintf("# Terms found for %s: 0", dir))
    return(data.frame())
  }
  
  if (opt$simplify) {
    if (opt$ont == "ALL") {
      message("# Note: --simplify is skipped when --ont ALL; run BP, MF, or CC to simplify.")
    } else {
      n_before <- nrow(ego)
      ego <- simplify(ego, cutoff = opt$sim_cutoff)
      message(sprintf("# Simplified %s terms: %d -> %d", dir, n_before, nrow(ego)))
    }
  }
  
  df <- as.data.frame(ego)
  message(sprintf("# Terms found for %s: %d", dir, nrow(df)))
  df$direction <- dir
  df
}

ratio_num <- function(x) {
  parts <- do.call(rbind, strsplit(x, "/"))
  as.numeric(parts[, 1]) / as.numeric(parts[, 2])
}

go_ontology <- function(df, ont) {
  if (ont != "ALL") return(rep(ont, nrow(df)))
  if ("ONTOLOGY" %in% names(df)) return(as.character(df$ONTOLOGY))
  map <- suppressMessages(AnnotationDbi::select(GO.db::GO.db, df$ID, "ONTOLOGY", "GOID"))
  map$ONTOLOGY[match(df$ID, map$GOID)]
}

tidy_ora <- function(df, ont) {
  ratio <- ratio_num(df$GeneRatio)
  bg_ratio <- ratio_num(df$BgRatio)
  sign <- ifelse(df$direction == "down", -1, 1)
  padj_safe <- pmax(df$p.adjust, .Machine$double.xmin)
  
  out <- data.frame(
    direction     = df$direction,
    ontology      = go_ontology(df, ont),
    id            = df$ID,
    description   = df$Description,
    label         = paste0(df$Description, " (", df$ID, ")"),
    count         = df$Count,
    ratio         = signif(ratio, 4),
    signed_ratio  = signif(sign * ratio, 4),
    bg_ratio      = signif(bg_ratio, 4),
    fold          = round(ratio / bg_ratio, 3),
    GeneRatio     = df$GeneRatio,
    BgRatio       = df$BgRatio,
    pvalue        = signif(df$pvalue, 4),
    p.adjust      = signif(df$p.adjust, 4),
    qvalue        = signif(df$qvalue, 4),
    neglog10_padj = round(-log10(padj_safe), 3),
    genes         = df$geneID,
    check.names   = FALSE,
    stringsAsFactors = FALSE
  )
  out[order(out$direction != "up", out$p.adjust), , drop = FALSE]
}

gene_zscores <- function(tab, samples) {
  mat <- log2(as.matrix(tab[, samples, drop = FALSE]) + 1)
  rownames(mat) <- tab$gene
  z <- t(scale(t(mat)))
  z[stats::complete.cases(z), , drop = FALSE]
}

term_zscores <- function(z, design, ora) {
  rows <- lapply(seq_len(nrow(ora)), function(i) {
    genes <- intersect(strsplit(ora$genes[i], "/")[[1]], rownames(z))
    if (!length(genes)) return(NULL)
    means <- colMeans(z[genes, design$sample, drop = FALSE])
    data.frame(
      direction = ora$direction[i],
      ontology  = ora$ontology[i],
      id        = ora$id[i],
      label     = ora$label[i],
      sample    = design$sample,
      group     = design$group,
      zscore    = round(means, 3),
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

save_csv <- function(df, path) {
  dir.create(dirname(path), showWarnings = FALSE, recursive = TRUE)
  message(sprintf("# Saving %d rows to: %s", nrow(df), path))
  write.csv(df, path, row.names = FALSE)
}

# --- Main execution ---
design <- read_design(opt$design_file)
tab <- read_table(opt$count_file, opt$name_col, opt$key_type, design)
sel <- select_genes(tab, opt$fdr, opt$min_lfc, opt$org_db, opt$key_type)

message(sprintf("# Ontology: %s | OrgDb: %s (%s) | Size: %d-%d | padj < %g",
                opt$ont, opt$org_db, opt$key_type, opt$min_size, opt$max_size, opt$padj))

res <- rbind(
  run_ora(sel$up, sel$universe, "up", opt),
  run_ora(sel$down, sel$universe, "down", opt)
)
if (!nrow(res)) stop("No enriched GO terms found.", call. = FALSE)

ora <- tidy_ora(res, opt$ont)

message("# Computing per-term mean z-scores...")
z <- gene_zscores(tab, design$sample)
zs <- term_zscores(z, design, ora)

save_csv(ora, opt$ora_file)
save_csv(zs, opt$zscore_file)