# Perform a functional enrichment analysis

### First, I run edgeR using an updated version of the class script as follows:

```
Rscript src/run_edger.R \
  --design_file data/design.csv \
  --count_file data/counts.csv \
  --output results/edger.csv \
  --block celltype
```


### Next, I run g:Profiler on the edgeR results

```
bio gprofiler -n name -c results/edger.csv -d hsapiens
```

![func01](images/func01.png)

### Below are the results of running Enrichr on the same edgeR results:

```
bio enrichr -n name -c results/edger.csv -d hsapiens 
```

![func02](images/func02.png)

### Finally, I modified and executed the code for running clusterProfiler on the edgeR results

```
Rscript src/run_ora.R \
  --design_file data/design.csv \
  --count_file results/edger.csv \
  --output results/ora_terms.csv \
  --zscore results/ora_scores.csv \
  --ont BP \
  --simplify
```

![func03](images/func03.png)

## Visualize the enrichment analysis results with plots below

```
Rscript src/plot_enrichment.R
```

### 1. Plot 1: Mirrored horizontal bar plot (Up on left, Down on right; length = gene count) based on Over-representation analysis (ORA)

![func04](images/func04.png)

### 2. Plot 2: Lollipop plot (circle size = gene count) - ORA

![func05](images/func05.png)

### 3. Plot 3: GO dot plot (% of input genes on x-axis, p.adjust as color, size = gene count) - ORA

![func06](images/func06.png)

### 4. Plot 4: Heatmap of per-term mean expression z-scores across samples - ORA

![func07](images/func07.png)

### 5. Plot 5: UpSet plot of gene overlap among top enriched terms - ORA

![func08](images/func08.png)

### 6. Plot 6: Term overlap network (Jaccard similarity >= JACCARD_MIN) - ORA

![func09(images/func09.png)

### 7. Plot 7: Semantic-space clustering plot (simplifyEnrichment::GO_similarity + simplifyGO) - ORA

![func10](images/func10.png)

### 8. Plot 8: GSEA running enrichment-score plot (top GO term or user-specified GO ID)

![func11](images/func11.png)

## Summarize a few key results

For gene ontology terms that are upregulated, the gene counts (and percent of input genes) are higher. While not relying on p-values, it does also seem the p-values for the upregulated genes range very widely whereas those for the upregulated genes are very similar/narrow. The heatmap also indicates that there is consistency among replicates. 

In terms of gene overlap among the selected enriched terms, the highest number of genes with overlapping terms is three, comprising these 7 overlapping terms: regulation of cell adhesion, actin cytoskeleton organization, cellular response to hormone stimulus, cell surface receptor protein tyrosine kinase, positive regulation of locomotion, positive regulation of cell motility, cell−substrate adhesion. There are also 3 genes that have 6 overlapping terms, which are the same as above except *cell surface receptor protein tyrosine kinase*. Again, 3 genes have 5 overlapping terms, the same as above except *cell surface receptor protein tyrosine kinase* and *cellular response to hormone stimulus*.



