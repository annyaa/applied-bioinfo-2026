# src/summarize_gene_counts.r

# This script loads the combined gene count matrix and experimental design file.
# It calculates the average read counts across samples for each experimental group,
# and prints summary statistics detailing how many genes are unexpressed, 
# how many are expressed, and a binned distribution of those expression levels.

# Path to the combined gene counts matrix
COUNTS_FILE = "results/gene_counts.csv"

# Path to the experimental design file containing sample-to-group mappings
DESIGN_FILE = "design.csv"

# Threshold below which a gene is considered not expressed
EXPRESSION_THRESHOLD = 0

# Numeric breaks for binning expressed genes
BIN_BREAKS = c(0, 10, 100, 1000, 10000, Inf)

# Labels corresponding to the expression bins
BIN_LABELS = c("1-10", "11-100", "101-1000", "1001-10000", ">10000")

cat("Loading experimental design from:", DESIGN_FILE, "\n")
design <- read.csv(DESIGN_FILE, stringsAsFactors = FALSE)

cat("Loading gene counts from:", COUNTS_FILE, "\n")
counts <- read.csv(COUNTS_FILE, stringsAsFactors = FALSE)

cat("Averaging gene counts by experimental group...\n")
# Identify unique experimental groups from the design file
groups <- unique(design$group)

# Create a new dataframe to hold group averages, keeping the Geneid and name
group_avg <- counts[, c("Geneid", "name")]

for (grp in groups) {
  # Subset the sample columns that belong to the current group
  grp_samples <- design$sample[design$group == grp]
  
  # Calculate row means for these samples (handles single-sample groups gracefully)
  if (length(grp_samples) > 1) {
    group_avg[[grp]] <- rowMeans(counts[, grp_samples, drop = FALSE], na.rm = TRUE)
  } else {
    group_avg[[grp]] <- counts[, grp_samples]
  }
}

cat("Summarizing expression levels per group...\n")

for (grp in groups) {
  cat("\n--------------------------------------------------\n")
  cat("Summary for group:", grp, "\n")
  cat("--------------------------------------------------\n")
  
  grp_expr <- group_avg[[grp]]
  
  # Calculate unexpressed and expressed based on the threshold
  not_expressed <- sum(grp_expr <= EXPRESSION_THRESHOLD, na.rm = TRUE)
  expressed <- sum(grp_expr > EXPRESSION_THRESHOLD, na.rm = TRUE)
  
  cat("Genes not expressed (avg <=", EXPRESSION_THRESHOLD, "):", not_expressed, "\n")
  cat("Genes expressed (avg >", EXPRESSION_THRESHOLD, "):", expressed, "\n")
  
  if (expressed > 0) {
    cat("Expression level breakdown for expressed genes:\n")
    # Extract only the expressed genes for binning
    expressed_vals <- grp_expr[grp_expr > EXPRESSION_THRESHOLD]
    binned <- cut(expressed_vals, breaks = BIN_BREAKS, labels = BIN_LABELS, right = TRUE)
    bin_counts <- table(binned)
    
    # Print the counts for each bin
    for (i in 1:length(bin_counts)) {
      cat("  Range", names(bin_counts)[i], "reads :", bin_counts[i], "genes\n")
    }
  }
}

cat("\nGene count summarization complete.\n")