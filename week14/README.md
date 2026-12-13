# Generate visualization plots

## Preparing the Rscript for PCA analysis

### To start with, I made the following modifications to the Rscript

1. Adjust the package handling/ reproducibility portion of the code. Instead of auto-installing packages inside an analysis script which often breaks reproducibility, fails on offline or HPC environments, first check all required packages upfront, so that the script fails fast with a clear list of what to install, while treating ggrepel as an optional enhancement.

```
required_pkgs <- c("optparse", "DESeq2", "ggplot2")
missing_pkgs <- required_pkgs[!vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs) > 0) {
  stop("Missing required packages: ", paste(missing_pkgs, collapse = ", "),
       "\nInstall them before running this script.", call. = FALSE)
}
has_ggrepel <- requireNamespace("ggrepel", quietly = TRUE)
```


2. Removed the 10 uppercase default constants `(DESIGN_FILE = "design.csv", MIN_COUNT = 10, etc.)` and the 10 reassignment lines `(design_file = opt$design_file, etc.).`

This is becase putting defaults directly inside `make_option()` and using `opt$...` throughout removes 20+ lines of boilerplate and keeps a single source of truth. Default paths were updated to data/ to match the Makefile. Adding `--shape_by` lets you visualize a second metadata variable (e.g., batch or sex), and `--ntop` lets you change the number of top variable genes without editing the script. Updated lines below:

```
make_option(c("-d", "--design_file"), type = "character", default = "data/design.csv", ...),
make_option(c("-c", "--count_file"), type = "character", default = "data/gene_counts.csv", ...),
make_option(c("--shape_by"), type = "character", default = NULL, ...),
make_option(c("--ntop"), type = "integer", default = 500L, ...)
```


3. Add in read_matrix(). This is because the original script would throw cryptic read.csv() or DESeq2 errors if a file was missing, contained NAs, or had duplicate sample names. These guards catch common data issues immediately with clear messages.

```
if (!file.exists(path)) stop("Count file not found: ", path, call. = FALSE)
if (anyNA(mat)) stop("Count matrix contains NA values.", call. = FALSE)
if (anyDuplicated(design$sample)) stop("Design file contains duplicate sample IDs.", call. = FALSE)
if (!is.null(opt$shape_by) && !opt$shape_by %in% names(design)) {
  stop("Design file has no column: ", opt$shape_by, call. = FALSE)
}
```


4. Adjust status logging to use `message()` instead of `cat()`. This is because cat() prints to stdout, whereas message() prints to stderr. Using stderr for progress logs is standard CLI practice so logs don't pollute redirected output and can be suppressed cleanly with suppressMessages().

### Next run the necessary lines in the terminal as follows:

1. Create the necessary directories *src, pdf, data*

``` 
make setup
```

2. Download the design file and count matrix

```
make download \
  DESIGN_URL="https://actual-link.com/design.csv" \
  COUNT_URL="https://actual-link.com/gene_counts.csv"
```

3. Plot PCA  for all genes

```
make plot COLOR_BY=group MIN_COUNT=20 NTOP=1000
mkdir -p pdf
Rscript src/plot_pca.R \
        --design_file data/design.csv \
        --count_file data/gene_counts.csv \
        --output pdf/pca.pdf \
        --mincount 20 \
        --fdr 0.05 \
        --color_by group \
        --ntop 1000 \
        --width 9 \
        --height 6
```

![plot01](images/plot01.png)


4. Plot PCA for differentially expressed genes

```
make plot-de
mkdir -p results
Rscript src/run_deseq2.R \
        --design_file data/design.csv \
        --count_file data/gene_counts.csv \
        --output results/de_results.csv \
        --mincount 10 \
        --fdr 0.05
```

![plot02](images/plot02.png)


5. Examine the non-differentially expressed genes

```
make plot-non-de
mkdir -p pdf
Rscript src/plot_pca.R \
        --design_file data/design.csv \
        --count_file results/de_results.csv \
        --output pdf/pca_non_de.pdf \
        --mincount 10 \
        --fdr 0.05 \
        --invert \
        --color_by group \
        --ntop 500 \
        --width 9 \
        --height 6
```

![plot03](images/plot03.png)


6. Heatmap of the differentially expressed genes

```
make heatmap-de
mkdir -p pdf
Rscript src/plot_heatmap.R \
    --design_file data/design.csv \
    --count_file results/de_results.csv \
    --output pdf/heatmap_de.pdf \
    --fdr 0.05 \
    --top 0 \
    --color_by group \
    --zlimit 2 \
    --width 9 \
    --height 6
    
```    

![plot04](images/plot04.png)


## Assess Robustness

- The PCA plot for all genes has PC1 at 90% which is much higher than the baseline of 100%/6 ~ 16.67%. 

- After plotting the PCA on differentially expressed genes only, there is a slight increase (90% ---> 94%) in PC1 variance explained, and overall, it seems we get higher axes changes and stronger effects.

- A look at the non-differentially expressed genes shows much weaker structuring left.

- From the heatmap, it seems more genes are upregulated than downregulated (controls are NT1,NT2, NT3; treatment group has NaP)1, NaP2, NaP3). However it seems the replicates are not consistent between red and blue.
