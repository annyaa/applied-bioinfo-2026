# Generate RNA-Seq count matrices

# Gene counts

I started by guiding Gemini with the following statement:

*"To begin with, all our interactions/activities should be guided by the following skill file:
 [I inserted the suggested skill file content here]"*

Next, I started with the following prompt:

*"I used the make batch command from the @Makefile and generated counts with featureCounts
I need an r script that can combine these counts into a single count matrix where the samples are named by the sample names in the @design.csv
the result should be a matrix that contains the gene names and one column per sample
place the resulting code into the src/combine_gene_counts.r file
put the results of running the script into results/gene_counts.csv"*

## After the initial prompt, view the results below:

`xan view results/gene_counts.csv | head`

![gcount01](images/gcount01.png)

## Check for line (mis)match

`cat counts/*.txt | grep ENSG00000040608.13 | cut -f 7`

![gcount02](images/gcount02.png)


## Next, I used the following prompt in an attempt to add gene names:

*"The gene names follow the Ensembl naming scheme. I would like to add a new column called name that displays the common gene name.

I have the relevant bioconductor packages installed"*

The following was added to the script after executing the prompt:

```
# Finished loading individual gene count files

cat("Merging individual counts into a single count matrix...\n")
combined_counts <- Reduce(function(x, y) merge(x, y, by = "Geneid", all = TRUE), count_list)
# Merged individual counts into a single matrix

cat("Mapping Ensembl IDs to common gene names...\n")
# Strip version numbers from Ensembl IDs if they exist (e.g., ENSG00000139618.1 -> ENSG00000139618)
clean_ensembl <- gsub("\\.[0-9]+$", "", combined_counts$Geneid)

# Query the human annotation database for gene symbols
gene_symbols <- mapIds(org.Hs.eg.db,
                       keys = clean_ensembl,
                       column = "SYMBOL",
                       keytype = "ENSEMBL",
                       multiVals = "first")

# Add the new 'name' column and reorder so it sits next to the Ensembl ID
combined_counts$name <- gene_symbols
combined_counts <- combined_counts[, c("Geneid", "name", sample_names)]
# Added common gene names to the count matrix
```

During my first attempt to run the updated script, I got the following error: 

`Error in library(org.Hs.eg.db) : there is no package called ‘org.Hs.eg.db’ Execution halted`

After entering the error in gemini, it suggested adding the following to the script:

```
cat("Checking and loading required annotation packages...\n")
# Ensure packages are installed before attaching them
if (!requireNamespace("AnnotationDbi", quietly = TRUE)) {
  BiocManager::install("AnnotationDbi", update = FALSE, ask = FALSE)
}
if (!requireNamespace("org.Hs.eg.db", quietly = TRUE)) {
  BiocManager::install("org.Hs.eg.db", update = FALSE, ask = FALSE)
}
```

When I saved this modified, version, R studio asked me to install BiocManager which I did before running it.

I still got the error: ```Checking and loading required annotation packages...
Error in loadNamespace(x) : there is no package called ‘BiocManager’
Calls: loadNamespace -> withRestarts -> withOneRestart -> doWithOneRestart
Execution halted```

I then got the following feedback from Gemini about the error:

```My mistake. The previous script tried to use BiocManager to install the annotation packages without first ensuring that BiocManager itself was installed in your environment. Here is the fully corrected script, which now explicitly installs BiocManager via CRAN first before attempting to load the Bioconductor databases.```

The edit made at this point allowed the script to complete an error-free run successfully. 

![gcount03](images/gcount03.png)

Look at some of the results once again:

`xan view results/gene_counts.csv`

![gcount04](images/gcount04.png)


## Refining results

To view the distribution of gene expression levels across the data,I used the following prompt:

*"I need another script that summarizes the gene count matrix and prints how many genes are not expressed, how many are expressed, and some kind of binning that shows how many genes are expressed at each level of expression. Since we have groups, average over groups as shown in @design.csv

place the resulting code into the src/summarize_gene_counts.r file"*

I run the cript in the terminal as follows: `Rscript src/summarize_gene_counts.r`

![gcount05](images/gcount05.png)

To spot check the results of running the Range 101-1000 reads of `HBR`, I ran the following:

```
cat results/gene_counts.csv | xan filter '(HBR_1 + HBR_2 + HBR_3)/3  >= 101 ' | \
                              xan filter '(HBR_1 + HBR_2 + HBR_3)/3  < 1001 ' | xan count
```

The result was **106** did not match the 109 value from the script.


Gemini clarified that the initial check in xan handled decimal points differently as explained below:

- The R script logic: The cut function with breaks = c(..., 100, 1000, ...) evaluates intervals as strictly greater than the lower bound and less than or equal to the upper bound (100, 1000]. If a gene's counts sum to 301 (average 100.33) or 302 (average 100.67), the R script includes it in this bin because it is strictly greater than 100.

- The xan logic: Your command strictly filters for >= 101. This completely excludes the 3 genes that have floating-point averages of 100.33 and 100.67.

When I ran the recommended update below, I got a match **109**:

```
cat results/gene_counts.csv | xan filter '(HBR_1 + HBR_2 + HBR_3)/3 > 100' | \
> xan filter '(HBR_1 + HBR_2 + HBR_3)/3 <= 1000' | xan count
```


# Transcript counts

I started with the prompt below:

"I have used the @Makefile and the @design.csv to generate abundance calls with the salmon tool that generated the count matrices such as @counts/HBR_1/quant.sf
Write an R script that generates a transcript expression matrix where each column corresponds to a sample in the design file and each row to a transcript.
The tximport package might be useful for that, should be installed already.
Use counts not TPM"

View the transcript counts matrix with `xan view results/transcript_counts.csv`

![gcount06](images/gcount06.png)


To add the gene names, to the transcript counts file, I used the prompt below:

"Just as in the case of the gene counts computation, gene names follow the Ensembl naming scheme. I would like to add a new column called name that displays the common gene name.
I have the relevant bioconductor packages installed"

![gcount07](images/gcount07.png)

## View transcript summaries:

`Rscript src/summarize_transcript_counts.r`

![gcount08](images/gcount08.png)


## Summarize genes from transcripts

I used the folllowing prompt:

"Now, I want to write a new/different script. 
My goal now is to compute gene-level counts from my transcript data.
Use the following definition of Gene-level counts: the sum of the transcript-level counts for all transcripts in a gene.
Using the guidelines in the skill file, summarize gene counts from the transcript counts by adding up the counts of all transcripts that belong to the same gene.
Once this is done I should have a gene count matrix obtained from transcript data that can be compared to the gene count matrix obtained from genome alignment data."

## View the transcript-to-gene matrix:

`xan view results/gene_counts_from_transcripts.csv`

![gcount09](images/gcount09.png)

## Compare the matrices

When I asked Gemini to suggest how I could compare the matrices, it suggested generating scatter plot of the log-transformed counts (the script is available in `compare_count_methods.r`)

A screenshot of the pdf is shown below:

![gcount10](images/gcount10.png)

## Compare the average expression per group

Finally, I asked Gemini to assist with comparing the average expression per group with the prompt below:

"compare the average expression per group. 
report the absolute and relative error for each gene. 
The absolute error is the absolute difference between the two averages. 
The relative error divides that difference by the average of the two means."

Here are some snapshots of its output: 

![gcount11](images/gcount11.png)

![gcount12](images/gcount12.png)

![gcount13](images/gcount13.png)

Below is a breakdown of each column:

- name: The common gene symbol.

- [group]_fc: The average read count for the gene across all samples in that group, calculated using featureCounts.

- [group]_salmon: The average read count for the gene across all samples in that group, calculated using Salmon.

- [group]_abs_error: The absolute difference between the two method averages (|featureCounts - Salmon|). This shows the raw magnitude of the disagreement in read counts.

- [group]_rel_error: The relative error, calculated by dividing the absolute error by the mean of the two averages. This normalizes the variance, showing the proportional disagreement (e.g., an absolute error of 100 reads is highly significant for a gene with a baseline expression of 50, but negligible for a gene with 50,000 reads).
