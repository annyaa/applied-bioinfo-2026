# src/aggregate_transcripts_to_genes.r

# This script loads a transcript-level count matrix and computes gene-level 
# expression. It filters out transcripts without a mapped gene symbol, groups 
# the remaining transcripts by their common gene name, and sums the transcript 
# counts for all samples to generate a consolidated gene-level count matrix.

# Input file containing transcript-level counts
INPUT_TRANSCRIPTS = "results/transcript_counts.csv"

# Output file for the summarized gene-level counts
OUTPUT_GENE_COUNTS = "results/gene_counts_from_transcripts.csv"


cat("Checking working directory...\n")
if (basename(getwd()) == "src") {
  setwd("..")
}

cat("Loading required packages...\n")
if (!requireNamespace("dplyr", quietly = TRUE)) {
  install.packages("dplyr", repos = "https://cloud.r-project.org/")
}
library(dplyr)

cat(paste("Loading transcript counts from:", INPUT_TRANSCRIPTS, "\n"))
transcript_data <- read.csv(INPUT_TRANSCRIPTS, stringsAsFactors = FALSE)

cat("Filtering out unmapped transcripts (missing gene names)...\n")
mapped_transcripts <- transcript_data %>%
  filter(!is.na(name) & name != "")

cat("Summing transcript counts to the gene level...\n")
gene_counts <- mapped_transcripts %>%
  select(-TranscriptID) %>%
  group_by(name) %>%
  summarise(across(everything(), \(x) sum(x, na.rm = TRUE))) %>%
  ungroup()

dir.create(dirname(OUTPUT_GENE_COUNTS), recursive = TRUE, showWarnings = FALSE)

cat(paste("Saving aggregated gene counts to:", OUTPUT_GENE_COUNTS, "\n"))
write.csv(gene_counts, OUTPUT_GENE_COUNTS, row.names = FALSE, quote = FALSE)

cat("Gene-level count summarization complete.\n")