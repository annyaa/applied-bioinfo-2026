# Evaluate RNA-seq simulations

Previously, we ran a differential expression analysis on simulated data. Here, we write code that compares the known answer from the simulation with the results of the differential expression analysis.


## Run a simulation then perform a differential expression analysis on the simulated data.

Below is the necessary script to perform an RNA-Seq simulation and create simulated_design.csv and simulated_counts.csv

```
Rscript src/simulate_counts.r
```

![evalsim01](images/evalsim01.png)

From the above, while 183 genes changed in this simulation, 151 of them passed the coverage filter.

We can already expect that in this simulated experiment we will miss 183-151 = 32 genes because of insufficient coverage.


## Run deseq2 and edgeR analyses on the simulated data
```
# Create the src directory if it doesn't exist.
mkdir -p src

# Download the edger code.
curl -fsSL https://data.biostarhandbook.com/rscript/edger.2026.r > src/edger.r

# Download the deseq2 code.
curl -fsSL https://data.biostarhandbook.com/rscript/deseq2.2026.r > src/deseq2.r

# Run the differential expression (using optparse flags to override defaults) with edgeR
Rscript src/edger.r -c simulated_counts.csv -d simulated_design.csv

# Run the differential expression (using optparse flags to override defaults) with deseq
Rscript src/deseq2.r -d simulated_design.csv -c simulated_counts.csv
```

### Terminal output from edgeR

![evalsim02](images/evalsim02.png)

### Terminal output from Deseq2

![evalsim03](images/evalsim03.png)



## Write code that compares the known state with the results of the differential expression analysis and finds the TP, FP, TN & FN:

- TP: True positives - genes that were changed and have an FDR < 0.05

- FP: False positives - genes that were unchanged yet have FDR < 0.05

- TN: True negatives - genes that were unchanged and have FDR >= 0.05

- FN: False negatives - genes that were changed yet have FDR >= 0.05


### Using edgeR, the following are the TP, FP, TN, FN

```
Rscript src/eval_sim.r 
```

![evalsim04](images/evalsim04.png)

### Using deseq2, the following are the TP, FP, TN, FN

```
Rscript src/eval_sim.r -i deseq2.csv -o deseq2_classified.csv
```

![evalsim05](images/evalsim05.png)


## Pick a few FP or FN genes and look at the data for those genes. Explain why the method made the decision it did.

```
Rscript src/false_diagnose.r -i edger_classified.csv

Rscript src/false_diagnose.r -i deseq2_classified.csv
```

![evalsim06](images/evalsim06.png)

### From the above, we see that for edgeR:

- GENE-2418 and GENE-8763, both false positives and have no overlap between groups. Every single number in one group is clearly higher than every single number in the other group, with an empty gap between them. Both have very low p-values and low FDR yet they are marked as unchanged.

- GENE-2549 and GENE-9186: Both genes were faslse negatives but they have zero overlap and very low raw PValues . However, by testing 2,240 genes at once with only 3 replicates per group the strict penalty needed meant they did not make it into the 60 genes with FDR below 0.05. They ended up being just borderline (0.062 and 0.065) and got labeled non-significant.

- GENE-3779 was also a false negative. In group A, there is very high dispersion such that A3(5503) is more than 10x of A1 or A2 (496.2, 180.1). While groups A and B overlap, B2 (1268.6) is also over 40x higher than B1 or B2 (4.0, 27.0) hence a dispersion penalty is applied. 

- GENE-3650 and GENE-8850: False negatives, both have inflated variance estimates (361.3 vs 21.5 and 542.5 vs 295.4)

### **Now Deseq2**

![evalsim07](images/evalsim07.png)

### From the above, we see that for deseq2:

- GENE-2418 and GENE-8763, both false positives as with edgeR. Interestingly, p-values and FDR are even lower using DESeq2 (6.179e-08 and 4.133e-06 vs 0.0004201 0.02189; 2.050e-06 and 1.073e-04 vs 0.0008977 0.03591)

- GENE-8309 and GENE-2870: According to gemini, these got FDR = 1.000 because of a two-step interaction inside deseq2.r such that while edgeR dropped these low-count genes before testing via filterByExpr(), DESeq2 tested them, gave them tiny raw p-values, and then effectively dropped them after testing via independent filtering.

- GENE-29 (A = [24.8, 53.6, 4.9], B = [5.9, 4.0, 6.9]: Replicate A3 (4.9) drops right into Group B's range, inflating within-group dispersion enough to hold FDR at 0.099.

- GENE-6195: False negative in both edgeR and deseq2.

**Based on the above observations, it does seem the first step to improve the error rates would be to increase the number of replicates from 3 in future simulations**


## Come up with one (or more) scoring formula(s) that use these values to quantify the performance as a single number

1. Option 1: The **F1 score**, which takes into account precision and recall but excludes true negatives

2. Option 2: The **Matthews correlation coefficient (MCC)**, a [metric](https://pmc.ncbi.nlm.nih.gov/articles/PMC9938573/) considered more [informative](https://pmc.ncbi.nlm.nih.gov/articles/PMC6941312/) because it "produces a high score only if the prediction obtained good results in all of the four confusion matrix categories (true positives, false negatives, true negatives, and false positives), proportionally both to the size of positive elements and the size of negative elements in the dataset."

Below are the formulae for MCC, F1, and, comparatively, accuracy. 

![evalsim10](images/evalsim10.png)

![evalsim11](images/evalsim11.png)

3. Option 3: **Youden's J** which ranges between 0 and 1 with 1 only posible if there are both zero false positives and zero false negatives. It is coputed using the [formula](https://acsjournals.onlinelibrary.wiley.com/doi/epdf/10.1002/1097-0142%281950%293%3A1%3C32%3A%3AAID-CNCR2820030106%3E3.0.CO%3B2-3) below:

![evalsim14](images/evalsim14.png)

To compute the scoring metrics, run the following:

```
Rscript src/score_perform.r -i edger_classified.csv

Rscript src/score_perform.r -i deseq2_classified.csv
```

### Below, score edgeR performance

![evalsim08](images/evalsim08.png)

### Below score deseq2 performance

![evalsim09](images/evalsim09.png)


## Compare the results from  edgeR and DESeq2 

```
Rscript src/compare_diff
```

As seen below, beginning from the number of genes filtered out, edgeR and deseq2 results differ.

![evalsim12](images/evalsim12.png)

**We see that for all three scoring formulas, edgeR is seemingly more accurate than DESeq2.**

### Below, we zoom in on and inspect the genes that only one method detected (edgeR-only vs. DESeq2-only TP):

![evalsim13](images/evalsim13.png)


## If you rerun the simulation, do you get the same results?

Run a new simulation using the folder `simul2` to save results

This time, the random seed is 97. 168 genes changed and 139 passed the filter. We will miss 168-139 = 29 genes.

![evalsim15](images/evalsim15.png)

### Here, we see edgeR outputs

![evalsim16](images/evalsim16.png)

### Here, we see deseq2 outputs

![evalsim17](images/evalsim17.png)

### Examine TP, FP, TN, FN for edgeR

![evalsim18](images/evalsim18.png)

### Examine TP, FP, TN, FN for deseq2

![evalsim19](images/evalsim19.png)

### Inspect the false positives and negatives for edgeR

![evalsim20](images/evalsim20.png)

### Inspect the false positives and negatives for deseq2

![evalsim21](images/evalsim21.png)

### Compare the deseq2 and edgeR results

![evalsim22](images/evalsim22.png)

Again, edgeR seems more accurate.

![evalsim23](images/evalsim23.png)


