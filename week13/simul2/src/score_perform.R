#!/usr/bin/env Rscript

# Compute MCC, F1, and Youden's J from a classified differential expression table.

# --- Configuration (defaults) ---
INPUT_FILE = "edger_classified.csv"

# --- Command line options ---
suppressPackageStartupMessages(library(optparse))

option_list <- list(
  make_option(c("-i", "--input"), action = "store", default = INPUT_FILE, dest = "input_file",
              type = "character", help = "input classified CSV with an outcome column [%default]")
)

opt <- parse_args(OptionParser(option_list = option_list))
input_file <- opt$input_file

# --- Scoring function ---
score_confusion <- function(tp, fp, tn, fn) {
  tp <- as.numeric(tp); fp <- as.numeric(fp)
  tn <- as.numeric(tn); fn <- as.numeric(fn)
  
  # Matthews Correlation Coefficient (MCC)
  denom <- sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
  mcc <- ifelse(denom == 0, 0, ((tp * tn) - (fp * fn)) / denom)
  
  # F1 Score
  f1 <- ifelse((2 * tp + fp + fn) == 0, 0, (2 * tp) / (2 * tp + fp + fn))
  
  # Youden's J Statistic
  sens <- ifelse((tp + fn) == 0, NA, tp / (tp + fn))
  spec <- ifelse((tn + fp) == 0, NA, tn / (tn + fp))
  youden_j <- sens + spec - 1
  
  c(MCC = round(mcc, 4), F1 = round(f1, 4), Youden_J = round(youden_j, 4))
}

# --- Load and validate data ---
cat("# Loading classified results from:", input_file, "\n")
if (!file.exists(input_file)) stop("File not found: ", input_file)
df <- read.csv(input_file, stringsAsFactors = FALSE)

if (!"outcome" %in% names(df)) {
  stop("Input file must contain an 'outcome' column (TP, FP, TN, FN).")
}

# --- Tally confusion matrix counts ---
tp <- sum(df$outcome == "TP", na.rm = TRUE)
fp <- sum(df$outcome == "FP", na.rm = TRUE)
tn <- sum(df$outcome == "TN", na.rm = TRUE)
fn <- sum(df$outcome == "FN", na.rm = TRUE)

cat("# Tallied", nrow(df), "genes\n\n")

# --- Compute and print scores ---
scores <- score_confusion(tp = tp, fp = fp, tn = tn, fn = fn)

out <- data.frame(
  File     = basename(input_file),
  TP       = tp,
  FP       = fp,
  TN       = tn,
  FN       = fn,
  MCC      = scores["MCC"],
  F1       = scores["F1"],
  Youden_J = scores["Youden_J"],
  row.names = NULL,
  stringsAsFactors = FALSE
)

print(out, row.names = FALSE)