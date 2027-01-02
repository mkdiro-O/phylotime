# Antibiotic treatment and recovery of the gut microbiome

## Overview

Antibiotic treatment can dramatically reshape the gut microbiome, and
the degree of recovery after treatment cessation is a key clinical
question. Dethlefsen and Relman (2011) followed the gut microbiome of
three subjects (D, E, and F) over ten months spanning two courses of
ciprofloxacin (Cp). This dataset, stored as a phyloseq object, groups
their samples into seven phases: before antibiotics, during each course,
the period right after each course (WPC), the interim between courses,
and after treatment.

We use phylotime to find the taxa depleted by the antibiotic and those
that recover.

## Setup

``` r

library(phylotime)
library(phyloseq)
#> Warning: package 'phyloseq' was built under R version 4.5.2
library(stringr)
```

## Data Loading

The ABT data is a phyloseq object containing OTU counts, sample metadata
(subject, treatment phase), and taxonomic annotations. The treatment
phases define the temporal axis.

``` r

load(system.file("extdata", "abt.rda", package = "phylotime"))

sd  <- as.data.frame(sample_data(abt))
sd$sample_id <- rownames(sd)
otu <- as.matrix(otu_table(abt))
tax <- as.data.frame(tax_table(abt))
```

## Data Preparation

Samples are not averaged. The column `time` numbers each subject’s
samples in order (D has 56, E 52, F 54). Since they are unevenly spaced
in time, it records order, not duration.

Sequencing depth ranges from about 6,000 to 42,000 reads per sample, so
we first convert each sample to relative abundances.

``` r

# Relative abundances: divide each sample (column) by its total count
rel <- sweep(otu, 2, colSums(otu), "/")
x <- t(rel[taxa_names(abt), sd$sample_id])
```

Point shape encodes phase. To keep shapes distinct, we merge the two
courses (Cp) and the two periods after them (WPC), leaving five classes.

``` r

phase <- c(
    "Pre Cp" = "Before", "1st Cp" = "Cp", "1st WPC" = "WPC",
    "Interim" = "Between", "2nd Cp" = "Cp", "2nd WPC" = "WPC",
    "Post Cp" = "After"
)
sd$phase <- unname(phase[as.character(sd$condition)])
```

A sample number need not fall in the same phase for every subject. The
table gives the first and last sample number of each phase.

``` r

ranges <- tapply(
    sd$time, list(sd$condition, sd$ind),
    function(t) paste(range(t), collapse = "-")
)
knitr::kable(data.frame(Shape = unname(phase[rownames(ranges)]), ranges))
```

|         | Shape   | D     | E     | F     |
|:--------|:--------|:------|:------|:------|
| Pre Cp  | Before  | 1-11  | 1-11  | 1-11  |
| 1st Cp  | Cp      | 12-16 | 12-16 | 12-16 |
| 1st WPC | WPC     | 17-23 | 17-20 | 17-23 |
| Interim | Between | 24-39 | 21-36 | 24-40 |
| 2nd Cp  | Cp      | 40-44 | 37-41 | 41-44 |
| 2nd WPC | WPC     | 45-51 | 42-47 | 45-51 |
| Post Cp | After   | 52-56 | 48-52 | 52-54 |

## Taxonomy Cleaning

We strip any single-character prefixes (e.g., `p__`, `c__`) and mark
empty strings as `NA`.

``` r

rank_cols <- c("Domain", "Phylum", "Taxon_3", "Taxon_4",
               "Taxon_5", "Taxon_6", "Taxon_7")
tax_mat <- as.matrix(tax[, rank_cols])

for (rc in colnames(tax_mat)) {
    tax_mat[, rc] <- str_replace(tax_mat[, rc], "^[a-z]__", "")
    tax_mat[, rc] <- ifelse(tax_mat[, rc] %in% c("", "__"),
                            NA_character_, tax_mat[, rc])
}
```

## Filtering Rare OTUs

Because the full dataset has 2,582 OTUs, most of them very rare, the
tree is too crowded to select individual branches. We keep only the OTUs
whose mean relative abundance across samples is above 0.05%. This
retains about 90% of reads while making the tree readable. Because we
filter after converting to relative abundances, the values of the kept
OTUs are unchanged; the rare OTUs are simply left out.

``` r

keep    <- colMeans(x) > 5e-4
x_sub   <- x[, keep]
tax_sub <- tax_mat[colnames(x_sub), ]

c(otus_kept = ncol(x_sub), share_of_reads = mean(rowSums(x_sub)))
#>      otus_kept share_of_reads 
#>    229.0000000      0.8996559
```

## Visualization

The five classes are passed as `group`, which may vary within a subject.
Setting `color = "timepoint"` colors sample number alike in both panels.

``` r

phylotime(x_sub, tax_sub,
    subject_id = as.character(sd$ind),
    timepoint  = sd$time,
    group      = sd$phase,
    group_label = "Phase",
    time_label = "Sample number",
    color      = "timepoint"
)
```

### Interpretation

The PCA separates the three subjects: samples are generally closer
within a subject than between subjects, in agreement with the
individualized responses described by Dethlefsen and Relman (2011).
Brushing one cluster restricts the time series to that subject.

Locking tree nodes (hover and press Space) shows which taxa respond to
ciprofloxacin. Averaged by phase, Rikenellaceae, a Bacteroidetes family,
falls during the first course from 10% to 0.3% of reads in D, 1.4% to
0.3% in E, and 2.0% to 0.4% in F. In the interim it recovers, fully only
in E. The second course depletes it again in D, and less in E and F.
(The time series shows these shares divided by the clade’s number of
OTUs.)

![](Figures/abt_rikenellaceae.png)

*Rikenellaceae locked; color is sample number, shape is phase. The
family collapses around samples 12 to 23, the first course and the days
after it.*

In contrast, *Bacteroides* (`Bacteroidaceae_Bacteroides`) is higher in
each WPC period than before treatment in all subjects (after the first
course, 54-60% of reads against 30-46%). Clostridiales decrease after
the first course in E and F, but not D; F has not recovered by the end.

![](Figures/abt_bacteroides.png)

*Bacteroides locked. It is high after each course and lower between
them.*

The mean number of OTUs detected per sample is lowest after the second
course in D and E, and after the first in F. In all three it is lower
after treatment than before, in agreement with the incomplete recovery
originally reported.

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
#> [1] stringr_1.6.0    phyloseq_1.54.2  phylotime_0.1.0  BiocStyle_2.38.0
#> 
#> loaded via a namespace (and not attached):
#>  [1] gtable_0.3.6        xfun_0.57           bslib_0.10.0       
#>  [4] ggplot2_4.0.2       htmlwidgets_1.6.4   rhdf5_2.52.1       
#>  [7] Biobase_2.70.0      lattice_0.22-9      rhdf5filters_1.20.0
#> [10] vctrs_0.7.3         tools_4.5.1         generics_0.1.4     
#> [13] biomformat_1.38.3   stats4_4.5.1        parallel_4.5.1     
#> [16] tibble_3.3.1        cluster_2.1.8.2     pkgconfig_2.0.3    
#> [19] Matrix_1.7-4        data.table_1.18.2.1 RColorBrewer_1.1-3 
#> [22] S7_0.2.1            desc_1.4.3          S4Vectors_0.48.1   
#> [25] lifecycle_1.0.5     compiler_4.5.1      farver_2.1.2       
#> [28] textshaping_1.0.5   Biostrings_2.78.0   Seqinfo_1.0.0      
#> [31] codetools_0.2-20    permute_0.9-10      htmltools_0.5.9    
#> [34] sass_0.4.10         yaml_2.3.12         pkgdown_2.2.0      
#> [37] pillar_1.11.1       crayon_1.5.3        jquerylib_0.1.4    
#> [40] MASS_7.3-65         cachem_1.1.0        vegan_2.7-3        
#> [43] iterators_1.0.14    foreach_1.5.2       nlme_3.1-168       
#> [46] tidyselect_1.2.1    digest_0.6.39       stringi_1.8.7      
#> [49] dplyr_1.2.1         reshape2_1.4.5      bookdown_0.46      
#> [52] splines_4.5.1       ade4_1.7-24         fastmap_1.2.0      
#> [55] grid_4.5.1          cli_3.6.6           magrittr_2.0.5     
#> [58] survival_3.8-6      ape_5.8-1           scales_1.4.0       
#> [61] rmarkdown_2.31      XVector_0.50.0      multtest_2.66.0    
#> [64] igraph_2.3.0        otel_0.2.0          ragg_1.5.2         
#> [67] evaluate_1.0.5      knitr_1.51          IRanges_2.44.0     
#> [70] mgcv_1.9-4          rlang_1.2.0         Rcpp_1.1.1         
#> [73] glue_1.8.1          BiocManager_1.30.27 BiocGenerics_0.56.0
#> [76] jsonlite_2.0.0      Rhdf5lib_1.30.0     R6_2.6.1           
#> [79] plyr_1.8.9          systemfonts_1.3.2   fs_2.1.0
```
