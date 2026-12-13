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
