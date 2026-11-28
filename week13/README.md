# Evaluate RNA-seq simulations

Previously, we ran a differential expression analysis on simulated data. Here, we write code that compares the known answer from the simulation with the results of the differential expression analysis.


## Run a simulation then perform a differential expression analysis on the simulated data.

![evalsim01](images/evalsim01.png)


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

![evalsim07](images/evalsim07.png)


## Come up with one (or more) scoring formula(s) that use these values to quantify the performanc as a single number

1. Option 1: The F1 score, which takes into account precision and recall but excludes true negatives

2. Option 2: The Matthews correlation coefficient (MCC), a metric considered more informative because it "produces a high score only if the prediction obtained good results in all of the four confusion matrix categories (true positives, false negatives, true negatives, and false positives), proportionally both to the size of positive elements and the size of negative elements in the dataset."

https://pmc.ncbi.nlm.nih.gov/articles/PMC9938573/

 https://pmc.ncbi.nlm.nih.gov/articles/PMC6941312/


Check out the [Project Documentation](https://example.com) for more details.

Below are the formulae for MCC, F1, and You

![evalsim10](images/evalsim10.png)

![evalsim11](images/evalsim11.png)

3. Option 3: Youden's J which ranges between 0 and 1 with 1 only posible if there are both zero false positives and zero false negatives. It is coputed using the [formula](https://acsjournals.onlinelibrary.wiley.com/doi/epdf/10.1002/1097-0142%281950%293%3A1%3C32%3A%3AAID-CNCR2820030106%3E3.0.CO%3B2-3) below:

![evalsim14](images/evalsim14.png)

To compute the scoring metrics, run the following:

```
Rscript src/score_perform.r -i edger_classified.csv

Rscript src/score_perform.r -i deseq2_classified.csv
```

![evalsim08](images/evalsim08.png)

![evalsim09](images/evalsim09.png)


## Compare the results from  edgeR and DESeq2 

As seen below, 
evaluate whether they produce the same results?
Which method seems to be more accurate?

![evalsim12](images/evalsim12.png)

![evalsim13](images/evalsim13.png)


## If you rerun the simulation, do you get the same results?


![evalsim15](images/evalsim15.png)


