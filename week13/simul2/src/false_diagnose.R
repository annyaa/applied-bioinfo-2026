#!/usr/bin/env Rscript

# Select representative FP and FN genes to diagnose edgeR or DESeq2 decisions.

# --- Configuration (defaults) ---
CLASSIFIED_FILE = "edger_classified.csv"
N_PER_CATEGORY  = 2

# --- Command line options ---
suppressPackageStartupMessages(library(optparse))

option_list <- list(
  make_option(c("-i", "--input"), action = "store", default = CLASSIFIED_FILE, dest = "classified_file",
              type = "character", help = "input classified CSV (edgeR or DESeq2) [%default]"),
  make_option(c("-n", "--num"), action = "store", default = N_PER_CATEGORY, dest = "n_per_cat",
              type = "integer", help = "number of genes to select per category [%default]")
)

opt <- parse_args(OptionParser(option_list = option_list))
classified_file <- opt$classified_file
n_per_cat       <- opt$n_per_cat

# --- Load data ---
cat("# Loading classified results from:", classified_file, "\n")
if (!file.exists(classified_file)) stop("File not found: ", classified_file)
df <- read.csv(classified_file, stringsAsFactors = FALSE)

# --- Auto-detect replicate columns (A1..An, B1..Bn) ---
group_a_cols <- grep("^A[0-9]+$", names(df), value = TRUE)
group_b_cols <- grep("^B[0-9]+$", names(df), value = TRUE)
if (length(group_a_cols) == 0 || length(group_b_cols) == 0) {
  stop("Could not detect A/B replicate columns (expected A1..An and B1..Bn).")
}

# --- Compute within-group SD to spot outliers and high dispersion ---
df$sdA <- round(apply(df[, group_a_cols, drop = FALSE], 1, sd), 1)
df$sdB <- round(apply(df[, group_b_cols, drop = FALSE], 1, sd), 1)
df$absLFC <- abs(df$log2FC)

cols_to_show <- c(
  "category", "id", "outcome", "baseMean", "log2FC", "PValue", "FDR",
  "sdA", "sdB", group_a_cols, group_b_cols
)

# --- Helper to safely pick top N rows ---
pick_top <- function(data, order_col, decreasing = FALSE, label, n = n_per_cat) {
  if (nrow(data) == 0) return(NULL)
  sub <- data[order(data[[order_col]], decreasing = decreasing), , drop = FALSE]
  sub <- head(sub, n)
  sub$category <- label
  sub
}

# --- 1. Select False Positives ---
fp_pick <- pick_top(df[df$outcome == "FP", , drop = FALSE], "FDR", decreasing = FALSE, "FP_most_sig")

# --- 2. Select False Negatives across 4 failure archetypes ---
fn_df <- df[df$outcome == "FN", , drop = FALSE]

fn_borderline <- pick_top(fn_df, "FDR",      decreasing = FALSE, "FN_borderline")
fn_high_lfc   <- pick_top(fn_df, "absLFC",   decreasing = TRUE,  "FN_large_LFC_noisy")
fn_low_count  <- pick_top(fn_df, "baseMean", decreasing = FALSE, "FN_low_count")
fn_high_count <- pick_top(fn_df, "baseMean", decreasing = TRUE,  "FN_high_count_subtle")

# --- Combine and deduplicate ---
picks <- Filter(Negate(is.null), list(fp_pick, fn_borderline, fn_high_lfc, fn_low_count, fn_high_count))
if (length(picks) == 0) {
  cat("# No FP or FN genes found in", classified_file, "\n")
  quit(status = 0)
}

inspect <- do.call(rbind, picks)
inspect <- inspect[!duplicated(inspect$id), cols_to_show, drop = FALSE]

cat("# Selected", nrow(inspect), "genes for inspection:\n\n")
print(inspect, row.names = FALSE)