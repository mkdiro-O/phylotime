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

We use phylotime to visualize how microbial composition changes across
treatment phases and to identify taxa that are depleted during
antibiotic exposure and those that recover afterward.

## Setup

``` r

library(phylotime)
library(phyloseq)
#> Warning: package 'phyloseq' was built under R version 4.5.2
library(dplyr)
#> Warning: package 'dplyr' was built under R version 4.5.2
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

The treatment phases serve as ordered timepoints. Sequencing depth
ranges from about 6,000 to 42,000 reads per sample, so we first convert
each sample to relative abundances. Then, for each subject-phase
combination, we average the samples to produce a single abundance
profile.

``` r

phases <- c("Pre Cp", "1st Cp", "1st WPC", "Interim",
            "2nd Cp", "2nd WPC", "Post Cp")

subjects  <- sort(unique(sd$ind))
otu_names <- taxa_names(abt)

# Relative abundances: divide each sample (column) by its total count
rel <- sweep(otu, 2, colSums(otu), "/")

# Build flat matrix: one row per subject-phase pair
rows_list <- list()
subj_vec  <- c()
time_vec  <- c()

for (sid in subjects) {
    for (ph in phases) {
        samps <- sd$sample_id[sd$ind == sid & sd$condition == ph]
        if (length(samps) == 0) next
        vals <- if (length(samps) == 1) {
            as.numeric(rel[otu_names, samps])
        } else {
            rowMeans(rel[otu_names, samps, drop = FALSE])
        }
        rows_list[[length(rows_list) + 1]] <- vals
        subj_vec <- c(subj_vec, sid)
        time_vec <- c(time_vec, ph)
    }
}

x <- do.call(rbind, rows_list)
colnames(x) <- otu_names
```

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
whose mean relative abundance across subject-phase profiles is above
0.05%. This retains about 90% of reads while making the tree readable.
Because we filter after converting to relative abundances, the values of
the kept OTUs are unchanged; the rare OTUs are simply left out.

``` r

keep    <- colMeans(x) > 5e-4
x_sub   <- x[, keep]
tax_sub <- tax_mat[colnames(x_sub), ]

c(otus_kept = ncol(x_sub), share_of_reads = mean(rowSums(x_sub)))
#>      otus_kept share_of_reads 
#>    228.0000000      0.9006738
```

## Visualization

Since all three subjects received the same treatment, we omit the
`group` argument. The time axis shows the seven treatment phases in
order.

With only three subjects, the challenge is not choosing subjects but
telling the phases apart. We set `color = "timepoint"`, which colors the
dots in the time series by phase using the same colors as the PCA, so a
point in one panel can be matched to its phase in the other.

``` r

phylotime(x_sub, tax_sub,
    subject_id = subj_vec,
    timepoint  = time_vec,
    time_label = "Phase",
    color      = "timepoint"
)
```

### Interpretation

The PCA panel separates the three subjects almost completely: each
person’s samples, across all seven phases, are more similar to each
other than to any other subject’s. This matches the individualized
responses described by Dethlefsen and Relman (2011). Within each
subject’s cluster, the phase colors trace that person’s path through
treatment and recovery. Brushing one cluster restricts the time series
to that subject.

Locking tree nodes (hover and press Space) shows which taxa respond to
ciprofloxacin. Rikenellaceae, a Bacteroidetes family, falls from about
5% of reads before treatment to under 0.5% during and after the first
course, recovers only partly in the interim, and drops again with the
second course.

![](Figures/abt_rikenellaceae.png)

phylotime view of the antibiotic data with the Rikenellaceae node
locked. The PCA (bottom left) shows one cluster per subject, with points
colored by phase. In the time series (right), Rikenellaceae collapses
during the first ciprofloxacin course, partly recovers in the interim,
and drops again with the second course.\*

Not all Bacteroidetes decline: *Bacteroides* (the
`Bacteroidaceae_Bacteroides` node) rises from about 40% to over 55% of
reads after each course, so the phylum as a whole increases.
Clostridiales dip in the period right after each course (WPC) and
largely recover.

![](Figures/abt_bacteroides.png)

The same view with the Bacteroidaceae_Bacteroides node locked.
Bacteroides rises in all three subjects after each ciprofloxacin course
(1st WPC and 2nd WPC) and falls back in between.\*

Diversity follows the same pattern. The number of OTUs detected per
sample is lowest in the WPC phases, and in all three subjects it is
still lower after treatment than before it, consistent with the
incomplete recovery reported in the original study.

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
#> [1] stringr_1.6.0    dplyr_1.2.1      phyloseq_1.54.2  phylotime_0.0.1 
#> [5] BiocStyle_2.38.0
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
#> [49] reshape2_1.4.5      bookdown_0.46       splines_4.5.1      
#> [52] ade4_1.7-24         fastmap_1.2.0       grid_4.5.1         
#> [55] cli_3.6.6           magrittr_2.0.5      survival_3.8-6     
#> [58] ape_5.8-1           scales_1.4.0        rmarkdown_2.31     
#> [61] XVector_0.50.0      multtest_2.66.0     igraph_2.3.0       
#> [64] otel_0.2.0          ragg_1.5.2          evaluate_1.0.5     
#> [67] knitr_1.51          IRanges_2.44.0      mgcv_1.9-4         
#> [70] rlang_1.2.0         Rcpp_1.1.1          glue_1.8.1         
#> [73] BiocManager_1.30.27 BiocGenerics_0.56.0 jsonlite_2.0.0     
#> [76] Rhdf5lib_1.30.0     R6_2.6.1            plyr_1.8.9         
#> [79] systemfonts_1.3.2   fs_2.1.0
```
