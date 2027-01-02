# The effect of a high-fat high-sugar (HFHS) diet on the mouse microbiome

## Overview

High-fat, high-sugar (HFHS) diets are known to profoundly alter the gut
microbiome. Susin et al. (2020) evaluated the effects of diet on the gut
microbiome of 47 C57BL/6 female mice. The mice were fed either an HFHS
diet or a normal diet, and fecal samples were collected on days 0, 1, 4,
and 7. Illumina MiSeq was used to generate 16S rRNA sequencing data,
which were processed with QIIME 1.9.0. We use the preprocessed dataset
from Kodikara and Lê Cao (2025), which keeps the 46 mice (23 per diet)
sampled at all four timepoints. The dataset can be accessed through the
GitHub repository of the [`LUPINE` R
package](https://github.com/SarithaKodikara/LUPINE).

Here, we use phylotime to build a longitudinal visualization of this
dataset. The PCA scatter plot separates HFHS and normal diet mice, while
the time series tracks how individual taxa change abundance over the
seven-day study period.

## Setup

``` r

library(phylotime)
library(dplyr)
#> Warning: package 'dplyr' was built under R version 4.5.2
library(stringr)
library(zen4R)      # download from zenodo link
```

## Data Loading

The HFHS dataset is stored in the LUPINE package as `HFHSdata`, and the
same data are available on Zenodo. We download it from there. It
contains separate 3D OTU count arrays (mice × OTUs × days) for the HFHS
and normal diet groups, along with taxonomic annotations.

``` r

download_zenodo("10.5281/zenodo.18791960", tempdir(), quiet = TRUE)
HFHSdata <- readRDS(file.path(tempdir(), "HFHS-data.rds"))
hfhs   <- HFHSdata$OTUdata_HFHS
normal <- HFHSdata$OTUdata_Normal
taxa   <- HFHSdata$filtered_taxonomy
```

## Data Preparation

[`phylotime()`](https://mkdiro-o.github.io/phylotime/reference/phylotime.md)
expects a flat samples × OTUs matrix, with `subject_id`, `timepoint`,
and optional `group` vectors. We flatten the two 3D arrays (subjects ×
OTUs × days) and combine them.

Sequencing depth ranges from about 17,000 to 133,000 reads per sample,
so raw counts are not comparable between mice or days. We convert each
sample to relative abundances (compositions) by dividing by its total
count.

``` r

days <- c("Day0", "Day1", "Day4", "Day7")
hfhs_mice   <- dimnames(hfhs)[[1]]
normal_mice  <- dimnames(normal)[[1]]

# Flatten each 3D array by stacking time slices
hfhs_flat   <- do.call(rbind, lapply(1:4, function(t) hfhs[, , t]))
normal_flat <- do.call(rbind, lapply(1:4, function(t) normal[, , t]))

# Build metadata vectors
subject_id <- c(rep(hfhs_mice, 4), rep(normal_mice, 4))
timepoint  <- c(rep(days, each = length(hfhs_mice)),
                rep(days, each = length(normal_mice)))
group      <- c(rep("HFHS", length(hfhs_mice) * 4),
                rep("Normal", length(normal_mice) * 4))

x <- rbind(hfhs_flat, normal_flat)
x <- x / rowSums(x)
```

## Taxonomy Cleaning

The taxonomy table uses prefixed labels with a leading space (e.g.,
`" p__Firmicutes"`). We trim the whitespace, strip these prefixes, and
replace empty strings with `NA` so that
[`phylotime()`](https://mkdiro-o.github.io/phylotime/reference/phylotime.md)
can build a clean tree hierarchy.

``` r

tax_clean <- taxa[, c("X2", "X3", "X4", "X5", "X6", "X7", "X8")]
colnames(tax_clean) <- c("Kingdom", "Phylum", "Class", "Order",
                          "Family", "Genus", "Species")
tax_clean[] <- lapply(tax_clean, function(col) {
    v <- str_replace(str_trim(col), "^[a-z]__", "")
    if_else(v == "", NA_character_, v)
})
tax_clean <- as.matrix(tax_clean)
rownames(tax_clean) <- taxa$X1
```

## Visualization

[`phylotime()`](https://mkdiro-o.github.io/phylotime/reference/phylotime.md)
requires numeric sampling times, which
[`time_from_labels()`](https://mkdiro-o.github.io/phylotime/reference/time_from_labels.md)
extracts from the day labels. In the visualization, the tree is the
taxonomic hierarchy, the PCA separates samples by diet, and the time
series follows relative abundance from day 0 to day 7. The option
`color = "scatter brush"` compares groups of mice selected on the PCA.

``` r

phylotime(x, tax_clean,
    subject_id = subject_id,
    timepoint  = time_from_labels(timepoint),
    group      = group,
    time_label = "Day",
    color = "scatter brush"
)
```

### Interpretation

With `color = "scatter brush"`, each PCA rectangle has its own color.
The selected mice’s lines in the time series take that color, and all
mice are gray before the first brush. Hover over a tree node to plot it
or press Space to lock it. The time series plots the clade’s relative
abundance divided by its number of OTUs. These values are small for
large clades.

Shape encodes diet in both the PCA and the time series: circles for HFHS
mice, squares for mice on the normal diet. The HFHS samples from days 1,
4, and 7 form their own cluster, while the day 0 HFHS samples, taken
before the diets differ, sit with the normal diet mice (hover over a
point to see its mouse and day).

Brush the HFHS cluster first and then the normal diet cluster, and lock
Bacteroidetes or the S24-7 family that makes up most of it. This shows
the shift reported in other high-fat diet studies (Jo et al. 2021,
Kodikara and Lê Cao 2025). In HFHS mice, Bacteroidetes falls to about a
fifth of its day-0 level by days 4 and 7 (from about 43% of reads to
5–8%), while Firmicutes rises by about 40% (from about 55% of reads to
76%). Both stay flat in the normal diet group.

The order of the two rectangles matters. Each mouse takes the color of
the first rectangle that contains any of its samples, and every HFHS
mouse’s day 0 sample sits in the normal diet cluster. Brushing the
normal diet cluster first would therefore give all 46 mice the same
color.

![](Figures/hfhs_bacteroidetes.png)

*phylotime view of the HFHS data with the Bacteroidetes node locked. On
the PCA (bottom left), the green box selects the HFHS cluster and the
blue box selects the normal diet mice. In the time series (right),
Bacteroidetes falls toward zero by days 4 and 7 in HFHS mice (green) and
stays flat in normal diet mice (blue).*

![](Figures/hfhs_firmicutes.png)

*The same brushes with the Firmicutes node locked. Firmicutes rises in
HFHS mice (green) from day 0 to days 4 and 7 and stays flat in normal
diet mice (blue).*

## Session Info

``` r

sessionInfo()
#> R version 4.5.1 (2025-06-13)
#> Platform: aarch64-apple-darwin20
#> Running under: macOS Tahoe 26.6.2
#> 
#> Matrix products: default
#> BLAS:   /Library/Frameworks/R.framework/Versions/4.5-arm64/Resources/lib/libRblas.0.dylib 
#> LAPACK: /Library/Frameworks/R.framework/Versions/4.5-arm64/Resources/lib/libRlapack.dylib;  LAPACK version 3.12.1
#> 
#> locale:
#> [1] C.UTF-8/C.UTF-8/C.UTF-8/C/C.UTF-8/C.UTF-8
#> 
#> time zone: America/Los_Angeles
#> tzcode source: internal
#> 
#> attached base packages:
#> [1] stats     graphics  grDevices utils     datasets  methods   base     
#> 
#> other attached packages:
#> [1] zen4R_0.10.5     stringr_1.6.0    dplyr_1.2.1      phylotime_0.1.0 
#> [5] BiocStyle_2.38.0
#> 
#> loaded via a namespace (and not attached):
#>  [1] jsonlite_2.0.0      compiler_4.5.1      BiocManager_1.30.27
#>  [4] tidyselect_1.2.1    Rcpp_1.1.1          xml2_1.5.2         
#>  [7] jquerylib_0.1.4     systemfonts_1.3.2   textshaping_1.0.5  
#> [10] yaml_2.3.12         fastmap_1.2.0       R6_2.6.1           
#> [13] plyr_1.8.9          generics_0.1.4      curl_7.0.0         
#> [16] knitr_1.51          htmlwidgets_1.6.4   XML_3.99-0.20      
#> [19] tibble_3.3.1        bookdown_0.46       desc_1.4.3         
#> [22] pillar_1.11.1       bslib_0.10.0        rlang_1.2.0        
#> [25] utf8_1.2.6          stringi_1.8.7       cachem_1.1.0       
#> [28] xfun_0.57           fs_2.1.0            sass_0.4.10        
#> [31] otel_0.2.0          cli_3.6.6           pkgdown_2.2.0      
#> [34] magrittr_2.0.5      digest_0.6.39       keyring_1.4.1      
#> [37] lifecycle_1.0.5     vctrs_0.7.3         evaluate_1.0.5     
#> [40] glue_1.8.1          ragg_1.5.2          rmarkdown_2.31     
#> [43] httr_1.4.7          pkgconfig_2.0.3     tools_4.5.1        
#> [46] htmltools_0.5.9
```
