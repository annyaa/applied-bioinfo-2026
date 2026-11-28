#!/usr/bin/env Rscript

# Compare edgeR and DESeq2 benchmarks side by side (MCC, F1, Youden's J)
# and inspect method-specific True Positives (edgeR-only vs. DESeq2-only).

# --- Configuration ---
EDGER_FILE     = "edger.csv"
DESEQ2_FILE    = "deseq2.csv"
OUTPUT_FILE    = "method_comparison.csv"
UNIQUE_TP_FILE = "unique_tp_comparison.csv"
FDR_CUTOFF     = 0.05

# --- Helper: Evaluate one method's result table ---
evaluate_method <- function(path, method_name, fdr_cutoff = 0.05) {
  cat("# Loading", method_name, "results from:", path, "\n")
  if (!file.exists(path)) stop("File not found: ", path)
  res <- read.csv(path, stringsAsFactors = FALSE)
  
  required_cols <- c("id", "status", "baseMean", "log2FC", "PValue", "FDR")
  missing_cols <- setdiff(required_cols, names(res))
  if (length(missing_cols) > 0) {
    stop(method_name, " is missing columns: ", paste(missing_cols, collapse = ", "))
  }
  
  is_changed <- res$status == "changed"
  is_sig     <- !is.na(res$FDR) & (res$FDR < fdr_cutoff)
  
  tp <- as.numeric(sum(is_changed & is_sig))
  fp <- as.numeric(sum(!is_changed & is_sig))
  tn <- as.numeric(sum(!is_changed & !is_sig))
  fn <- as.numeric(sum(is_changed & !is_sig))
  
  emp_fdr  <- ifelse((tp + fp) > 0, fp / (tp + fp), NA)
  sens     <- ifelse((tp + fn) > 0, tp / (tp + fn), NA)
  spec     <- ifelse((tn + fp) > 0, tn / (tn + fp), NA)
  youden_j <- sens + spec - 1
  f1       <- ifelse((2 * tp + fp + fn) == 0, 0, (2 * tp) / (2 * tp + fp + fn))
  
  denom <- sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
  mcc   <- ifelse(denom == 0, 0, ((tp * tn) - (fp * fn)) / denom)
  
  summary_row <- data.frame(
    Method       = method_name,
    Tested_Genes = nrow(res),
    TP           = tp,
    FP           = fp,
    TN           = tn,
    FN           = fn,
    Emp_FDR_Pct  = round(emp_fdr * 100, 2),
    Sens_Pct     = round(sens * 100, 2),
    MCC          = round(mcc, 4),
    F1           = round(f1, 4),
    Youden_J     = round(youden_j, 4),
    stringsAsFactors = FALSE
  )
  
  list(
    summary = summary_row,
    data    = res,
    tp_ids  = res$id[is_changed & is_sig],
    fp_ids  = res$id[!is_changed & is_sig]
  )
}

# --- Helper: Build side-by-side table for method-specific TPs ---
build_unique_tp_table <- function(gene_ids, detected_by, edger_df, deseq2_df) {
  if (length(gene_ids) == 0) return(NULL)
  
  e_sub <- edger_df[match(gene_ids, edger_df$id), c("baseMean", "log2FC", "PValue", "FDR")]
  d_sub <- deseq2_df[match(gene_ids, deseq2_df$id), c("baseMean", "log2FC", "PValue", "FDR")]
  
  # Flag whether the other method dropped the gene before testing or tested it and missed
  other_fdr <- if (detected_by == "edgeR_only") d_sub$FDR else e_sub$FDR
  other_status <- ifelse(is.na(other_fdr), "Filtered_Out", "Tested_Not_Sig")
  
  data.frame(
    Detected_By   = detected_by,
    id            = gene_ids,
    Other_Status  = other_status,
    edgeR_Mean    = e_sub$baseMean,
    edgeR_LFC     = e_sub$log2FC,
    edgeR_FDR     = e_sub$FDR,
    DESeq2_Mean   = d_sub$baseMean,
    DESeq2_LFC    = d_sub$log2FC,
    DESeq2_FDR    = d_sub$FDR,
    stringsAsFactors = FALSE
  )
}

# --- Run evaluation ---
cat("# Starting side-by-side benchmark (FDR <", FDR_CUTOFF, ")\n")
edger_eval  <- evaluate_method(EDGER_FILE,  "edgeR",  FDR_CUTOFF)
deseq2_eval <- evaluate_method(DESEQ2_FILE, "DESeq2", FDR_CUTOFF)

comparison <- rbind(edger_eval$summary, deseq2_eval$summary)

cat("\n# --- Side-by-Side Performance Summary ---\n")
print(comparison, row.names = FALSE)

# --- Overlap check ---
shared_tp_ids      <- intersect(edger_eval$tp_ids, deseq2_eval$tp_ids)
only_edger_tp_ids  <- setdiff(edger_eval$tp_ids, deseq2_eval$tp_ids)
only_deseq2_tp_ids <- setdiff(deseq2_eval$tp_ids, edger_eval$tp_ids)
shared_fp_ids      <- intersect(edger_eval$fp_ids, deseq2_eval$fp_ids)

cat("\n# --- True Positive Overlap ---\n")
cat("# Shared TPs:       ", length(shared_tp_ids), "\n")
cat("# edgeR-only TPs:   ", length(only_edger_tp_ids), "\n")
cat("# DESeq2-only TPs:  ", length(only_deseq2_tp_ids), "\n")
cat("# Shared FPs:       ", length(shared_fp_ids), "\n")

# --- Inspect method-specific TPs ---
edger_only_tab  <- build_unique_tp_table(only_edger_tp_ids,  "edgeR_only",  edger_eval$data, deseq2_eval$data)
deseq2_only_tab <- build_unique_tp_table(only_deseq2_tp_ids, "DESeq2_only", edger_eval$data, deseq2_eval$data)
unique_tps      <- rbind(edger_only_tab, deseq2_only_tab)

if (!is.null(unique_tps) && nrow(unique_tps) > 0) {
  cat("\n# --- Method-Specific True Positives ---\n")
  print(unique_tps, row.names = FALSE)
  write.csv(unique_tps, UNIQUE_TP_FILE, row.names = FALSE, quote = FALSE)
  cat("\n# Saved method-specific TPs to:", UNIQUE_TP_FILE, "\n")
} else {
  cat("\n# No method-specific TPs found (100% overlap).\n")
}

# --- Save summary table ---
write.csv(comparison, OUTPUT_FILE, row.names = FALSE, quote = FALSE)
cat("# Saved comparison summary to:", OUTPUT_FILE, "\n")