# src/compare_group_expression.r

# This script calculates the average expression per experimental group for both 
# the featureCounts and Salmon-derived gene count matrices. It then merges 
# these averages and computes the absolute error and relative error for each 
# gene to quantify differences between the two alignment methods.

# Path to the featureCounts gene counts file
FC_COUNTS = "results/gene_counts.csv"

# Path to the Salmon-derived gene counts file
SALMON_COUNTS = "results/gene_counts_from_transcripts.csv"

# Path to the experimental design file
DESIGN_FILE = "design.csv"

# Output file for the calculated errors
OUTPUT_ERRORS = "results/group_expression_errors.csv"


# Check working directory so script works from root or src/
if (basename(getwd()) == "src") {
  setwd("..")
}

# Install and load required packages
if (!requireNamespace("dplyr", quietly = TRUE)) install.packages("dplyr", repos = "https://cloud.r-project.org/")
library(dplyr)
cat("Loaded required packages.\n")

# Load design and count files
design <- read.csv(DESIGN_FILE, stringsAsFactors = FALSE)
design$sample <- trimws(design$sample)

fc_data <- read.csv(FC_COUNTS, stringsAsFactors = FALSE)
salmon_data <- read.csv(SALMON_COUNTS, stringsAsFactors = FALSE)
cat("Loaded design and count files from: results/ and the project root.\n")

# Aggregate featureCounts data by gene name to ensure 1-to-1 matching
fc_agg <- fc_data %>%
  filter(!is.na(name) & name != "") %>%
  select(-Geneid) %>%
  group_by(name) %>%
  summarise(across(everything(), \(x) sum(x, na.rm = TRUE))) %>%
  ungroup()
cat("Aggregated featureCounts data by gene name.\n")

# Calculate group averages
groups <- unique(design$group)
fc_avg <- fc_agg %>% select(name)
salmon_avg <- salmon_data %>% select(name)

for (grp in groups) {
  grp_samples <- design$sample[design$group == grp]
  
  if (length(grp_samples) > 1) {
    fc_avg[[grp]] <- rowMeans(fc_agg[, grp_samples, drop = FALSE], na.rm = TRUE)
    salmon_avg[[grp]] <- rowMeans(salmon_data[, grp_samples, drop = FALSE], na.rm = TRUE)
  } else {
    fc_avg[[grp]] <- fc_agg[, grp_samples]
    salmon_avg[[grp]] <- salmon_data[, grp_samples]
  }
}
cat("Calculated average expression per group for both methods.\n")

# Rename columns to distinguish them before merging
colnames(fc_avg)[-1] <- paste0(colnames(fc_avg)[-1], "_fc")
colnames(salmon_avg)[-1] <- paste0(colnames(salmon_avg)[-1], "_salmon")

error_df <- inner_join(fc_avg, salmon_avg, by = "name")
cat("Merged group averages into a single matrix.\n")

# Compute absolute and relative errors
for (grp in groups) {
  col_fc <- paste0(grp, "_fc")
  col_salmon <- paste0(grp, "_salmon")
  col_abs_err <- paste0(grp, "_abs_error")
  col_rel_err <- paste0(grp, "_rel_error")
  
  # The absolute error is the absolute difference between the two averages
  error_df[[col_abs_err]] <- abs(error_df[[col_fc]] - error_df[[col_salmon]])
  
  # The relative error divides that difference by the average of the two means
  avg_of_means <- (error_df[[col_fc]] + error_df[[col_salmon]]) / 2
  
  # Use ifelse to handle division by zero (where genes have 0 counts in both methods)
  error_df[[col_rel_err]] <- ifelse(avg_of_means == 0, 0, error_df[[col_abs_err]] / avg_of_means)
}
cat("Computed absolute and relative errors for each gene.\n")

# Ensure the results directory exists and save
dir.create(dirname(OUTPUT_ERRORS), recursive = TRUE, showWarnings = FALSE)
write.csv(error_df, OUTPUT_ERRORS, row.names = FALSE, quote = FALSE)
cat(paste("Saving error calculations to:", OUTPUT_ERRORS, "\n"))

cat("Expression comparison complete.\n")