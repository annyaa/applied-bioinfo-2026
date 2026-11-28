# res <- read.csv("edger.csv")
# 
# # Confusion matrix at FDR < 0.05
# conf <- table(Truth = res$status, Called = res$FDR < 0.05)
# print(conf)
# 
# tp <- sum(res$status == "changed" & res$FDR < 0.05)
# fp <- sum(res$status == "unchanged" & res$FDR < 0.05)
# changed_tested <- sum(res$status == "changed")
# 
# cat("True DE genes surviving filterByExpr():", changed_tested, "of 183\n")
# cat("Empirical FDR:", round(fp / (tp + fp) * 100, 2), "%\n")
# cat("Power (of tested DE genes):", round(tp / changed_tested * 100, 2), "%\n")
# cat("Power (of all 183 DE genes):", round(tp / 183 * 100, 2), "%\n")


#!/usr/bin/env Rscript

#!/usr/bin/env Rscript

# Compare ground-truth simulation status against differential expression results.

# --- Configuration (defaults) ---
RESULT_FILE = "edger.csv"
OUTPUT_FILE = "edger_classified.csv"
FDR_CUTOFF  = 0.05

# --- Command line options ---
suppressPackageStartupMessages(library(optparse))

option_list <- list(
  make_option(c("-i", "--input"), action = "store", default = RESULT_FILE, dest = "result_file",
              type = "character", help = "input differential expression table [%default]"),
  make_option(c("-o", "--output"), action = "store", default = OUTPUT_FILE, dest = "output_file",
              type = "character", help = "output classified table [%default]"),
  make_option(c("-p", "--fdr"), action = "store", default = FDR_CUTOFF, dest = "fdr_cutoff",
              type = "double", help = "FDR significance cutoff [%default]")
)

opt <- parse_args(OptionParser(option_list = option_list))
result_file <- opt$result_file
output_file <- opt$output_file
fdr_cutoff  <- opt$fdr_cutoff

# --- Load data ---
cat("# Loading results from:", result_file, "\n")
res <- read.csv(result_file, stringsAsFactors = FALSE)

required_cols <- c("id", "status", "FDR")
missing_cols <- setdiff(required_cols, names(res))
if (length(missing_cols) > 0) {
  stop("Missing required columns: ", paste(missing_cols, collapse = ", "))
}
cat("# Loaded", nrow(res), "tested genes\n")

# --- Classify each gene ---
is_changed <- res$status == "changed"
is_sig     <- !is.na(res$FDR) & (res$FDR < fdr_cutoff)

res$outcome <- ifelse(
  is_changed & is_sig,   "TP",
  ifelse(
    !is_changed & is_sig,  "FP",
    ifelse(
      !is_changed & !is_sig, "TN",
      "FN"
    )
  )
)

# --- Compute counts ---
tp <- sum(res$outcome == "TP")
fp <- sum(res$outcome == "FP")
tn <- sum(res$outcome == "TN")
fn <- sum(res$outcome == "FN")

cat("# Classification complete (FDR cutoff:", fdr_cutoff, ")\n\n")

# --- Summary table ---
summary_df <- data.frame(
  Metric = c("TP", "FP", "TN", "FN"),
  Description = c(
    "Changed & FDR < cutoff",
    "Unchanged & FDR < cutoff",
    "Unchanged & FDR >= cutoff",
    "Changed & FDR >= cutoff"
  ),
  Count = c(tp, fp, tn, fn)
)
print(summary_df, row.names = FALSE)

# --- Derived rates ---
tpr <- ifelse((tp + fn) > 0, tp / (tp + fn), NA)
fdr <- ifelse((tp + fp) > 0, fp / (tp + fp), NA)
tnr <- ifelse((tn + fp) > 0, tn / (tn + fp), NA)

cat(sprintf("\n# Sensitivity (TPR): %.2f%%\n", tpr * 100))
cat(sprintf("# Specificity (TNR): %.2f%%\n", tnr * 100))
cat(sprintf("# Empirical FDR:     %.2f%%\n", fdr * 100))

# --- Save classified table ---
write.csv(res, output_file, row.names = FALSE, quote = FALSE)
cat("# Saved classified results to:", output_file, "\n")