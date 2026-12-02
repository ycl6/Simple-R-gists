# Test `lfcShrink` behaviour when using DESeq2

I-Hsuan Lin

University of Manchester

December 02, 2026


**Content**

1. <a href="#1.-Create-mock-data">Create mock data</a>
2. <a href="#2.-Introduce-outlier-expression-values-to-some-genes-in-some-samples">Introduce outlier expression values to some genes in some samples</a>
3. <a href="#3.-Run-DESeq-function">Run `DESeq` function</a>
- With default settings (`dds1`)
- With replaced counts (`dds2`)
- with replacement turned off (`dds3`)
4. <a href="#4.-See-DEA-results">See DEA results</a>
5. <a href="#5.-See-how-counts-replacement-affects-the-fold-change-in-detail">See how counts replacement affects the fold change in detail</a>

---

See [issue #136](https://github.com/thelovelab/DESeq2/issues/136) for more context about this, which was first raised on 2 Oct 2026. 

Some of the code below is adapted from that provided by musharna in [issue #136](https://github.com/thelovelab/DESeq2/issues/136)

This affects **apeglm** and **normal**, and DESeq2 has been updated in v1.55.1 to address this issue ([see commit 0bbdc83](https://github.com/thelovelab/DESeq2/commit/0bbdc838df687fba8ca4bfef87a5ddb6f20e0f9f)).

<div class="alert alert-info" role="alert">
    <p>CHANGES IN VERSION 1.55.1</p>
    <ul>
        <li><code>lfcShrink()</code> gains 'useReplaced' (default <code>FALSE</code>). 
            When <code>TRUE</code>, <code>type="apeglm"</code> and <code>type="normal"</code> fit on the outlier-replaced counts, 
            <code>assays(dds)[["replaceCounts"]]</code>, 
            so the shrunken LFCs are consistent with the parameter estimates and p-values.
            With the default, a message is printed if <code>DESeq()</code> replaced any counts (suppressed with <code>quiet=TRUE</code>). 
            Default output is unchanged. 
            Thanks to Jaret Arnold (@musharna) and @bennybuoy on GitHub for reporting this (GitHub issue #136).</li>
        <li>New vignette paragraph on outlier replacement and <code>lfcShrink</code>.</li>
    </ul>
</div>

<div class="alert alert-warning" role="alert">
    <p>Please consider using <code>lfcShrink(..., useReplaced=TRUE)</code> if there are outlier genes where their counts are replaced, or use <code>DESeq(..., minReplicatesForReplace=Inf)</code> to never replace outlier counts. See <code>?lfcShrink</code>.</p>
</div>

<div class="alert alert-success" role="alert">
    <p>When using <code>DESeq(..., minReplicatesForReplace=Inf)</code>, outliers are correctly reported as such, and does not gain <code>pvalue</code> and <code>padj</code> values, allows user to not select these genes as DEGs.</p>
</div>


```R
suppressPackageStartupMessages({
    library(DESeq2)
    library(ggplot2)
    library(scRUtils)       # with customised functions
})
```


```R
# Set output window width
options(width = 110) # default 80; getOption("width")

# Set figure size; width = 10, height = 7, res = 120
fig()
```

## 1. Create mock data


```R
set.seed(7)
mock <- makeExampleDESeqDataSet(n = 2000, m = 16, betaSD = 1)
mock
```


    class: DESeqDataSet 
    dim: 2000 16 
    metadata(1): version
    assays(1): counts
    rownames(2000): gene1 gene2 ... gene1999 gene2000
    rowData names(3): trueIntercept trueBeta trueDisp
    colnames(16): sample1 sample2 ... sample15 sample16
    colData names(1): condition



```R
counts(mock)[85:89,]
```


<table class="dataframe">
<caption>A matrix: 5 × 16 of type int</caption>
<thead>
	<tr><th></th><th scope=col>sample1</th><th scope=col>sample2</th><th scope=col>sample3</th><th scope=col>sample4</th><th scope=col>sample5</th><th scope=col>sample6</th><th scope=col>sample7</th><th scope=col>sample8</th><th scope=col>sample9</th><th scope=col>sample10</th><th scope=col>sample11</th><th scope=col>sample12</th><th scope=col>sample13</th><th scope=col>sample14</th><th scope=col>sample15</th><th scope=col>sample16</th></tr>
</thead>
<tbody>
	<tr><th scope=row>gene85</th><td> 8</td><td> 0</td><td> 1</td><td> 7</td><td> 5</td><td>13</td><td> 3</td><td> 4</td><td> 0</td><td> 0</td><td> 4</td><td> 0</td><td> 3</td><td> 4</td><td>2</td><td> 2</td></tr>
	<tr><th scope=row>gene86</th><td>17</td><td>15</td><td>10</td><td> 3</td><td>16</td><td> 7</td><td>11</td><td> 1</td><td>13</td><td> 3</td><td>12</td><td>15</td><td> 8</td><td> 1</td><td>8</td><td>10</td></tr>
	<tr><th scope=row>gene87</th><td>14</td><td> 1</td><td>20</td><td> 4</td><td>10</td><td> 1</td><td> 7</td><td>10</td><td> 1</td><td>34</td><td>31</td><td> 2</td><td>15</td><td>33</td><td>6</td><td> 3</td></tr>
	<tr><th scope=row>gene88</th><td>10</td><td>15</td><td> 1</td><td>13</td><td>14</td><td>10</td><td>22</td><td> 6</td><td> 0</td><td> 4</td><td>11</td><td> 6</td><td> 6</td><td> 6</td><td>8</td><td>15</td></tr>
	<tr><th scope=row>gene89</th><td> 4</td><td> 0</td><td> 1</td><td> 0</td><td> 5</td><td> 5</td><td> 2</td><td> 2</td><td> 2</td><td> 1</td><td> 6</td><td> 0</td><td>10</td><td> 1</td><td>0</td><td> 3</td></tr>
</tbody>
</table>



## 2. Introduce outlier expression values to some genes in some samples


```R
set.seed(7)
idx.r <- sample(nrow(mock), 60)
idx.c <- sample(ncol(mock), 60, replace = TRUE)
cnt <- counts(mock)
cnt[cbind(idx.r, idx.c)] <- 5000L
counts(mock) <- cnt
```


```R
# For example, gene88 in sample7 has been replaced with outlier expression
counts(mock)[85:89,]
```


<table class="dataframe">
<caption>A matrix: 5 × 16 of type int</caption>
<thead>
	<tr><th></th><th scope=col>sample1</th><th scope=col>sample2</th><th scope=col>sample3</th><th scope=col>sample4</th><th scope=col>sample5</th><th scope=col>sample6</th><th scope=col>sample7</th><th scope=col>sample8</th><th scope=col>sample9</th><th scope=col>sample10</th><th scope=col>sample11</th><th scope=col>sample12</th><th scope=col>sample13</th><th scope=col>sample14</th><th scope=col>sample15</th><th scope=col>sample16</th></tr>
</thead>
<tbody>
	<tr><th scope=row>gene85</th><td> 8</td><td> 0</td><td> 1</td><td> 7</td><td> 5</td><td>13</td><td>   3</td><td> 4</td><td> 0</td><td> 0</td><td> 4</td><td> 0</td><td> 3</td><td> 4</td><td>2</td><td> 2</td></tr>
	<tr><th scope=row>gene86</th><td>17</td><td>15</td><td>10</td><td> 3</td><td>16</td><td> 7</td><td>  11</td><td> 1</td><td>13</td><td> 3</td><td>12</td><td>15</td><td> 8</td><td> 1</td><td>8</td><td>10</td></tr>
	<tr><th scope=row>gene87</th><td>14</td><td> 1</td><td>20</td><td> 4</td><td>10</td><td> 1</td><td>   7</td><td>10</td><td> 1</td><td>34</td><td>31</td><td> 2</td><td>15</td><td>33</td><td>6</td><td> 3</td></tr>
	<tr><th scope=row>gene88</th><td>10</td><td>15</td><td> 1</td><td>13</td><td>14</td><td>10</td><td>5000</td><td> 6</td><td> 0</td><td> 4</td><td>11</td><td> 6</td><td> 6</td><td> 6</td><td>8</td><td>15</td></tr>
	<tr><th scope=row>gene89</th><td> 4</td><td> 0</td><td> 1</td><td> 0</td><td> 5</td><td> 5</td><td>   2</td><td> 2</td><td> 2</td><td> 1</td><td> 6</td><td> 0</td><td>10</td><td> 1</td><td>0</td><td> 3</td></tr>
</tbody>
</table>



## 3. Run `DESeq` function

### With default settings

Note on the message where 64 genes were replaced and refitted.

New counts are available in `assay(dds1, "replaceCounts")`


```R
dds1 <- DESeq(mock)
```

    estimating size factors
    
    estimating dispersions
    
    gene-wise dispersion estimates
    
    mean-dispersion relationship
    
    final dispersion estimates
    
    fitting model and testing
    
    -- replacing outliers and refitting for 64 genes
    -- DESeq argument 'minReplicatesForReplace' = 7 
    -- original counts are preserved in counts(dds)
    
    estimating dispersions
    
    fitting model and testing
    



```R
rep <- which(mcols(dds1)$replace %in% TRUE)

cat(sprintf("%d outliers refitted", length(rep)))
```

    64 outliers refitted


```R
counts(dds1)[rep,1:14][1:5,] # original counts
```


<table class="dataframe">
<caption>A matrix: 5 × 14 of type int</caption>
<thead>
	<tr><th></th><th scope=col>sample1</th><th scope=col>sample2</th><th scope=col>sample3</th><th scope=col>sample4</th><th scope=col>sample5</th><th scope=col>sample6</th><th scope=col>sample7</th><th scope=col>sample8</th><th scope=col>sample9</th><th scope=col>sample10</th><th scope=col>sample11</th><th scope=col>sample12</th><th scope=col>sample13</th><th scope=col>sample14</th></tr>
</thead>
<tbody>
	<tr><th scope=row>gene88</th><td> 10</td><td>  15</td><td>  1</td><td> 13</td><td>  14</td><td> 10</td><td>5000</td><td>  6</td><td>  0</td><td> 4</td><td>11</td><td> 6</td><td>  6</td><td> 6</td></tr>
	<tr><th scope=row>gene134</th><td> 37</td><td>  24</td><td> 19</td><td>  6</td><td>   6</td><td> 20</td><td>  13</td><td> 34</td><td> 12</td><td>26</td><td>25</td><td>26</td><td> 16</td><td>34</td></tr>
	<tr><th scope=row>gene150</th><td>  7</td><td>5000</td><td> 17</td><td>  6</td><td>   0</td><td>  2</td><td>   0</td><td>  0</td><td>  0</td><td> 0</td><td> 1</td><td> 4</td><td>  0</td><td> 5</td></tr>
	<tr><th scope=row>gene168</th><td> 52</td><td>  44</td><td> 67</td><td> 27</td><td>5000</td><td> 67</td><td>  33</td><td> 32</td><td> 94</td><td>61</td><td>88</td><td>62</td><td> 77</td><td>87</td></tr>
	<tr><th scope=row>gene181</th><td>323</td><td> 185</td><td>161</td><td>507</td><td> 295</td><td>332</td><td>5000</td><td>360</td><td>108</td><td>44</td><td>87</td><td>67</td><td>122</td><td>53</td></tr>
</tbody>
</table>




```R
assay(dds1, "replaceCounts")[rep,1:14][1:5,] # replaced counts
```


<table class="dataframe">
<caption>A matrix: 5 × 14 of type int</caption>
<thead>
	<tr><th></th><th scope=col>sample1</th><th scope=col>sample2</th><th scope=col>sample3</th><th scope=col>sample4</th><th scope=col>sample5</th><th scope=col>sample6</th><th scope=col>sample7</th><th scope=col>sample8</th><th scope=col>sample9</th><th scope=col>sample10</th><th scope=col>sample11</th><th scope=col>sample12</th><th scope=col>sample13</th><th scope=col>sample14</th></tr>
</thead>
<tbody>
	<tr><th scope=row>gene88</th><td> 10</td><td> 15</td><td>  1</td><td> 13</td><td> 14</td><td> 10</td><td>  8</td><td>  6</td><td>  0</td><td> 4</td><td>11</td><td> 6</td><td>  6</td><td> 6</td></tr>
	<tr><th scope=row>gene134</th><td> 37</td><td> 24</td><td> 19</td><td>  6</td><td>  6</td><td> 20</td><td> 13</td><td> 34</td><td> 12</td><td>26</td><td>25</td><td>26</td><td> 16</td><td>34</td></tr>
	<tr><th scope=row>gene150</th><td>  7</td><td>  2</td><td> 17</td><td>  6</td><td>  0</td><td>  2</td><td>  0</td><td>  0</td><td>  0</td><td> 0</td><td> 1</td><td> 4</td><td>  0</td><td> 5</td></tr>
	<tr><th scope=row>gene168</th><td> 52</td><td> 44</td><td> 67</td><td> 27</td><td> 65</td><td> 67</td><td> 33</td><td> 32</td><td> 94</td><td>61</td><td>88</td><td>62</td><td> 77</td><td>87</td></tr>
	<tr><th scope=row>gene181</th><td>323</td><td>185</td><td>161</td><td>507</td><td>295</td><td>332</td><td>177</td><td>360</td><td>108</td><td>44</td><td>87</td><td>67</td><td>122</td><td>53</td></tr>
</tbody>
</table>



### Create a new `DESeqDataSet` to store `replaceCounts` in the `counts` slot.


```R
dds2 <- dds1
counts(dds2) <- assay(dds1, "replaceCounts")
```

### Run `DESeq` function with `minReplicatesForReplace=Inf`


```R
dds3 <- DESeq(mock, minReplicatesForReplace=Inf)
```

    estimating size factors
    
    estimating dispersions
    
    gene-wise dispersion estimates
    
    mean-dispersion relationship
    
    final dispersion estimates
    
    fitting model and testing
    



```R
cat(sprintf("%d outliers refitted", length(which(mcols(dds3)$replace %in% TRUE))))
```

    0 outliers refitted

## 4. See DEA results

### Default, `lfcShrink` not performed


```R
unshrunk <- results(dds1, name = "condition_B_vs_A", lfcThreshold = 0)
```


```R
summary(unshrunk)
```

    
    out of 1999 with nonzero total read count
    adjusted p-value < 0.1
    LFC > 0 (up)       : 332, 17%
    LFC < 0 (down)     : 358, 18%
    outliers [1]       : 0, 0%
    low counts [2]     : 117, 5.9%
    (mean count < 2)
    [1] see 'cooksCutoff' argument of ?results
    [2] see 'independentFiltering' argument of ?results
    



```R
table("Is padj < 0.05" = unshrunk$padj < 0.05, "Is outlier" = mcols(dds1)$replace, useNA = "always")
```


                  Is outlier
    Is padj < 0.05 FALSE TRUE <NA>
             FALSE  1288   38    0
             TRUE    539   17    0
             <NA>    108    9    1


### Run `lfcShrink` on `dds1` (use the default apeglm)

Default behaviour is to pass the original counts to apeglm, while parameter estimates and p-values come from the replaced-count fit.

Here, the number of genes in "LFC > 0 (up)" and "LFC < 0 (down)" is different from the `unshrunk` results.


```R
old <- lfcShrink(dds1, coef = "condition_B_vs_A", type = "apeglm", lfcThreshold = 0)
```

    using 'apeglm' for LFC shrinkage. If used in published research, please cite:
        Zhu, A., Ibrahim, J.G., Love, M.I. (2018) Heavy-tailed prior distributions for
        sequence count data: removing the noise and preserving large differences.
        Bioinformatics. https://doi.org/10.1093/bioinformatics/bty895
    



```R
summary(old)
```

    
    out of 1999 with nonzero total read count
    adjusted p-value < 0.1
    LFC > 0 (up)       : 337, 17%
    LFC < 0 (down)     : 353, 18%
    outliers [1]       : 0, 0%
    low counts [2]     : 117, 5.9%
    (mean count < 2)
    [1] see 'cooksCutoff' argument of ?results
    [2] see 'independentFiltering' argument of ?results
    



```R
table("Is padj < 0.05" = old$padj < 0.05, "Is outlier" = mcols(dds1)$replace, useNA = "always")
```


                  Is outlier
    Is padj < 0.05 FALSE TRUE <NA>
             FALSE  1288   38    0
             TRUE    539   17    0
             <NA>    108    9    1


### Run `lfcShrink` on `dds2` (use the default apeglm)

Here, "replaceCounts" is to pass  to apeglm, together with parameter estimates and p-values come from the replaced-count fit.

Also, the number of genes in "LFC > 0 (up)" and "LFC < 0 (down)" is the same as the unshrunk results.


```R
new <- lfcShrink(dds2, coef = "condition_B_vs_A", type = "apeglm", lfcThreshold = 0)
```

    using 'apeglm' for LFC shrinkage. If used in published research, please cite:
        Zhu, A., Ibrahim, J.G., Love, M.I. (2018) Heavy-tailed prior distributions for
        sequence count data: removing the noise and preserving large differences.
        Bioinformatics. https://doi.org/10.1093/bioinformatics/bty895
    



```R
summary(new)
```

    
    out of 1999 with nonzero total read count
    adjusted p-value < 0.1
    LFC > 0 (up)       : 332, 17%
    LFC < 0 (down)     : 358, 18%
    outliers [1]       : 0, 0%
    low counts [2]     : 117, 5.9%
    (mean count < 2)
    [1] see 'cooksCutoff' argument of ?results
    [2] see 'independentFiltering' argument of ?results
    



```R
table("Is padj < 0.05" = new$padj < 0.05, "Is outlier" = mcols(dds1)$replace, useNA = "always")
```


                  Is outlier
    Is padj < 0.05 FALSE TRUE <NA>
             FALSE  1288   38    0
             TRUE    539   17    0
             <NA>    108    9    1


### Run `lfcShrink` on `dds3` (use the default apeglm)

When using `minReplicatesForReplace=Inf`, the outliers counts are not replaced. Instead, it is reported as outliers when using `summary()`. 

Also, outliers genes have `NA` for both pvalue and padj. This is the expected behaviour with regard to outliers, see [Note on p-values set to NA](https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html#pvaluesNA).


```R
noReplacement <- lfcShrink(dds3, coef = "condition_B_vs_A", type = "apeglm", lfcThreshold = 0)
```

    using 'apeglm' for LFC shrinkage. If used in published research, please cite:
        Zhu, A., Ibrahim, J.G., Love, M.I. (2018) Heavy-tailed prior distributions for
        sequence count data: removing the noise and preserving large differences.
        Bioinformatics. https://doi.org/10.1093/bioinformatics/bty895
    



```R
summary(noReplacement)
```

    
    out of 1999 with nonzero total read count
    adjusted p-value < 0.1
    LFC > 0 (up)       : 323, 16%
    LFC < 0 (down)     : 344, 17%
    outliers [1]       : 64, 3.2%
    low counts [2]     : 117, 5.9%
    (mean count < 2)
    [1] see 'cooksCutoff' argument of ?results
    [2] see 'independentFiltering' argument of ?results
    



```R
table("Is padj < 0.05" = noReplacement$padj < 0.05, "Is outlier" = mcols(dds1)$replace, useNA = "always")
```


                  Is outlier
    Is padj < 0.05 FALSE TRUE <NA>
             FALSE  1279    0    0
             TRUE    539    0    0
             <NA>    117   64    1



```R
table("Is pvalue NA" = is.na(noReplacement$pvalue), "Is outlier" = mcols(dds1)$replace, useNA = "always")
```


                Is outlier
    Is pvalue NA FALSE TRUE <NA>
           FALSE  1935    0    0
           TRUE      0   64    1
           <NA>      0    0    0



```R
# gene362 is not expressed in any of the sample (baseMean == 0)
# in this case, log2fc, pvalue and padj will all be set to NA (see "Note on p-values set to NA")
mcols(dds1)[is.na(mcols(dds1)$replace),]
```


    DataFrame with 1 row and 26 columns
            trueIntercept  trueBeta  trueDisp  baseMean   baseVar   allZero dispGeneEst dispGeneIter   dispFit
                <numeric> <numeric> <numeric> <numeric> <numeric> <logical>   <numeric>    <numeric> <numeric>
    gene362     -0.617109  -1.58892    6.2352         0         0      TRUE          NA           NA        NA
            dispersion  dispIter dispOutlier   dispMAP Intercept condition_B_vs_A SE_Intercept
             <numeric> <numeric>   <logical> <numeric> <numeric>        <numeric>    <numeric>
    gene362         NA        NA          NA        NA        NA               NA           NA
            SE_condition_B_vs_A WaldStatistic_Intercept WaldStatistic_condition_B_vs_A WaldPvalue_Intercept
                      <numeric>               <numeric>                      <numeric>            <numeric>
    gene362                  NA                      NA                             NA                   NA
            WaldPvalue_condition_B_vs_A  betaConv  betaIter  deviance  maxCooks   replace
                              <numeric> <logical> <numeric> <numeric> <logical> <logical>
    gene362                          NA        NA        NA        NA        NA        NA


## 5. See how counts replacement affects the fold change in detail

While the total number of DEGs is unchanged among `unshrunk`, `old` and `new`, the estimated log fold change of outliers can have their signs (+/-) flipped, i.e. a negative log2fc can become a positive value, and vice versa. See Figure A below.

When outlier replacement is turned off, `lfcShrink` estimates log fold change from the original counts.


```R
# Outliers
d1 <- data.frame(baseMean = unshrunk$baseMean[rep], unshrunkLFC = unshrunk$log2FoldChange[rep], 
                 oldLFC = old$log2FoldChange[rep], newLFC = new$log2FoldChange[rep], 
                 noReplacementLFC = noReplacement$log2FoldChange[rep])
```


```R
p1 <- ggplot(d1, aes(unshrunkLFC, oldLFC, color = log1p(baseMean))) + geom_point(size = 1, alpha = 1) +
    geom_vline(xintercept = 0, linewidth = 0.2) + geom_hline(yintercept = 0, linewidth = 0.2) +
    xlim(-10, 10) + ylim(-10, 10) + theme_bw(16) + 
    annotate("rect", xmin = 0, xmax = 10, ymin = -10, ymax = 0, fill = "red", alpha = 0.1) +
    annotate("rect", xmin = -10, xmax = 0, ymin = 0, ymax = 10, fill = "red", alpha = 0.1) +
    annotate("text", x = 7, y = -2.5, label = "Sign flip") +
    annotate("text", x = -7, y = 2.5, label = "Sign flip") +
    ggtitle("With replacement\nNo lfcShrink vs. lfcShrink on orignal counts", 
            subtitle = sprintf("%d outliers", length(rep)))

p2 <- ggplot(d1, aes(unshrunkLFC, newLFC, color = log1p(baseMean))) + geom_point(size = 1, alpha = 1) +
    geom_vline(xintercept = 0, linewidth = 0.2) + geom_hline(yintercept = 0, linewidth = 0.2) +
    xlim(-5, 5) + ylim(-5, 5) + theme_bw(16) + 
    ggtitle("With replacement\nNo lfcShrink vs. lfcShrink on replaced counts", 
            subtitle = sprintf("%d outliers", length(rep)))

p3 <- ggplot(d1, aes(noReplacementLFC, oldLFC, color = log1p(baseMean))) + geom_point(size = 1, alpha = 1) +
    geom_vline(xintercept = 0, linewidth = 0.2) + geom_hline(yintercept = 0, linewidth = 0.2) +
    xlim(-10, 10) + ylim(-10, 10) + theme_bw(16) + 
    ggtitle("lfcShrink on orignal counts\nNo replacement vs. With replacement", 
            subtitle = sprintf("%d outliers", length(rep)))
```


```R
fig(width = 16, height = 13)
cowplot::plot_grid(p1, p2, p3, labels = "AUTO", label_size = 24)
```


    
![png](images/README_40_0.png)
    


Non-outliers are unaffected as their counts are not replaced and refitted. See Figure A and B below.


```R
# Non-outliers
d2 <- data.frame(baseMean = unshrunk$baseMean[-rep], unshrunkLFC = unshrunk$log2FoldChange[-rep], 
                 oldLFC = old$log2FoldChange[-rep], newLFC = new$log2FoldChange[-rep], 
                 noReplacementLFC = noReplacement$log2FoldChange[-rep])
```


```R
p4 <- ggplot(d2, aes(unshrunkLFC, oldLFC, color = log1p(baseMean))) + geom_point(size = 1, alpha = 1) +
    geom_vline(xintercept = 0, linewidth = 0.2) + geom_hline(yintercept = 0, linewidth = 0.2) +
    xlim(-5.5, 5.5) + ylim(-5.5, 5.5) + theme_bw(16) + 
    theme_bw(18) + ggtitle("With replacement\nNo lfcShrink vs. lfcShrink on orignal counts", 
                           subtitle = "Non-outliers")

p5 <- ggplot(d2, aes(unshrunkLFC, newLFC, color = log1p(baseMean))) + geom_point(size = 1, alpha = 1) +
    geom_vline(xintercept = 0, linewidth = 0.2) + geom_hline(yintercept = 0, linewidth = 0.2) +
    xlim(-5.5, 5.5) + ylim(-5.5, 5.5) + theme_bw(16) + 
    theme_bw(18) + ggtitle("With replacement\nNo lfcShrink vs. lfcShrink on replaced counts", 
                           subtitle = "Non-outliers")

p6 <- ggplot(d2, aes(noReplacementLFC, oldLFC, color = log1p(baseMean))) + geom_point(size = 1, alpha = 1) +
    geom_vline(xintercept = 0, linewidth = 0.2) + geom_hline(yintercept = 0, linewidth = 0.2) +
    xlim(-5.5, 5.5) + ylim(-5.5, 5.5) + theme_bw(16) + 
    theme_bw(18) + ggtitle("lfcShrink on orignal counts\nNo replacement vs. With replacement", 
                           subtitle = "Non-outliers")
```


```R
fig(width = 16, height = 13)
cowplot::plot_grid(p4, p5, p6, labels = "AUTO", label_size = 24)
```

    Warning message:
    “[1m[22mRemoved 1 row containing missing values or values outside the scale range (`geom_point()`).”
    Warning message:
    “[1m[22mRemoved 1 row containing missing values or values outside the scale range (`geom_point()`).”
    Warning message:
    “[1m[22mRemoved 1 row containing missing values or values outside the scale range (`geom_point()`).”



    
![png](images/README_44_1.png)
    



```R
sessionInfo()
```


    R version 4.5.3 (2026-03-11)
    Platform: x86_64-conda-linux-gnu
    Running under: Ubuntu 20.04.6 LTS
    
    Matrix products: default
    BLAS/LAPACK: /home/ihsuan/miniconda3/envs/r4.5/lib/libopenblasp-r0.3.30.so;  LAPACK version 3.12.0
    
    locale:
     [1] LC_CTYPE=en_GB.UTF-8       LC_NUMERIC=C               LC_TIME=en_GB.UTF-8       
     [4] LC_COLLATE=en_GB.UTF-8     LC_MONETARY=en_GB.UTF-8    LC_MESSAGES=en_GB.UTF-8   
     [7] LC_PAPER=en_GB.UTF-8       LC_NAME=C                  LC_ADDRESS=C              
    [10] LC_TELEPHONE=C             LC_MEASUREMENT=en_GB.UTF-8 LC_IDENTIFICATION=C       
    
    time zone: Europe/London
    tzcode source: system (glibc)
    
    attached base packages:
    [1] grid      stats4    stats     graphics  grDevices utils     datasets  methods   base     
    
    other attached packages:
     [1] scRUtils_0.4.1              ggplot2_4.0.3               DESeq2_1.50.2              
     [4] SummarizedExperiment_1.40.0 Biobase_2.70.0              MatrixGenerics_1.22.0      
     [7] matrixStats_1.5.0           GenomicRanges_1.62.1        Seqinfo_1.0.0              
    [10] IRanges_2.44.0              S4Vectors_0.49.1-1          BiocGenerics_0.56.0        
    [13] generics_0.1.4             
    
    loaded via a namespace (and not attached):
      [1] gridExtra_2.3               rlang_1.2.0                 magrittr_2.0.5             
      [4] clue_0.3-68                 GetoptLong_1.1.1            scater_1.38.1              
      [7] compiler_4.5.3              png_0.1-9                   systemfonts_1.3.2          
     [10] vctrs_0.7.3                 pkgconfig_2.0.3             shape_1.4.6.1              
     [13] crayon_1.5.3                fastmap_1.2.0               XVector_0.50.0             
     [16] labeling_0.4.3              scuttle_1.20.0              ggbeeswarm_0.7.3           
     [19] ragg_1.5.2                  purrr_1.2.2                 bluster_1.20.0             
     [22] WriteXLS_6.8.0              beachmat_2.26.0             jsonlite_2.0.0             
     [25] DelayedArray_0.36.1         uuid_1.2-2                  BiocParallel_1.44.0        
     [28] tweenr_2.0.3                irlba_2.3.7                 parallel_4.5.3             
     [31] cluster_2.1.8.2             R6_2.6.1                    RColorBrewer_1.1-3         
     [34] numDeriv_2016.8-1.1         Rcpp_1.1.1-1.1              IRkernel_1.3.2             
     [37] iterators_1.0.14            base64enc_0.1-6             Matrix_1.7-5               
     [40] igraph_2.3.0                tidyselect_1.2.1            dichromat_2.0-0.1          
     [43] abind_1.4-8                 viridis_0.6.5               enrichR_3.4                
     [46] doParallel_1.0.17           codetools_0.2-20            curl_7.1.0                 
     [49] plyr_1.8.9                  lattice_0.22-9              tibble_3.3.1               
     [52] withr_3.0.2                 S7_0.2.2                    coda_0.19-4.1              
     [55] evaluate_1.0.5              polyclip_1.10-7             circlize_0.4.18            
     [58] pillar_1.11.1               foreach_1.5.2               emdbook_1.3.14             
     [61] IRdisplay_1.1               scales_1.4.0                glue_1.8.1                 
     [64] apeglm_1.32.0               tools_4.5.3                 ggnewscale_0.5.2           
     [67] BiocNeighbors_2.4.0         ScaledMatrix_1.18.0         locfit_1.5-9.12            
     [70] pbdZMQ_0.3-14               mvtnorm_1.3-7               Cairo_1.7-0                
     [73] cowplot_1.2.0               bbmle_1.0.25.1              tidyr_1.3.2                
     [76] bdsmatrix_1.3-7             colorspace_2.1-2            SingleCellExperiment_1.32.0
     [79] repr_1.1.7                  beeswarm_0.4.0              BiocSingular_1.26.1        
     [82] ggforce_0.5.0               vipor_0.4.7                 cli_3.6.6                  
     [85] rsvd_1.0.5                  textshaping_1.0.5           viridisLite_0.4.3          
     [88] S4Arrays_1.10.1             ComplexHeatmap_2.26.1       dplyr_1.2.1                
     [91] gtable_0.3.6                digest_0.6.39               SparseArray_1.10.10        
     [94] ggrepel_0.9.8               rjson_0.2.23                farver_2.1.2               
     [97] htmltools_0.5.9             lifecycle_1.0.5             httr_1.4.8                 
    [100] GlobalOptions_0.1.4         MASS_7.3-65                

