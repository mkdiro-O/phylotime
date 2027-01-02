# Getting Started

## Overview

phylotime is an interactive visualization package for exploring
longitudinal microbiome data. It combines three linked panels — a
collapsible taxonomy tree, a PCA scatter plot, and a timesearcher-style
line plot — to help identify taxa whose abundance changes over time or
differs between groups.

The main function,
[`phylotime()`](https://mkdiro-o.github.io/phylotime/reference/phylotime.md),
takes a table of abundances, a taxonomy table, and vectors identifying
subjects and sampling times. Times are numbers, and subjects do not need
to be sampled at the same ones. An optional group variable splits
subjects into cohorts (e.g., treatment vs control) for comparison.

## Installation

You can install the development version of phylotime from GitHub:

``` r

remotes::install_github("mkdiro-O/phylotime")
```

## Quick Start

The block below applies phylotime to a small random dataset. Hover over
a tree node to plot its average abundance over time and press Space to
lock it. Brush the PCA to select subjects.

``` r

library(phylotime)

set.seed(42)
x <- matrix(rpois(60, 10), nrow = 6, ncol = 10,
            dimnames = list(NULL, paste0("OTU", 1:10)))

taxonomy <- matrix(
    c(rep("Bacteria", 10),
      rep(c("Firmicutes", "Bacteroidetes"), 5),
      paste0("Class", rep(1:5, each = 2))),
    nrow = 10,
    dimnames = list(paste0("OTU", 1:10),
                    c("Kingdom", "Phylum", "Class"))
)

phylotime(x, taxonomy,
    subject_id = rep(c("S1", "S2", "S3"), 2),
    timepoint  = time_from_labels(rep(c("T1", "T2"), each = 3)),
    group      = rep(c("A", "B", "A"), 2)
)
```

## Sampling Times

`timepoint` is numeric.
[`time_from_labels()`](https://mkdiro-o.github.io/phylotime/reference/time_from_labels.md)
converts labels: it reads the number in `"Day4"`, or takes the order or
values you give it.

``` r

time_from_labels(c("Day0", "Day4", "Day7"))
#> [1] 0 4 7
time_from_labels(c("Post", "Pre"), levels = c("Pre", "Post"))
#> [1] 2 1
time_from_labels(c("Post", "Pre"), levels = c(Pre = 0, Post = 30))
#> [1] 30  0
```

Subjects can have their own sampling times and different numbers of
visits. Only measured samples are drawn. `time_breaks` optionally names
particular times on the time axis and color bar.

``` r

phylotime(x, taxonomy,
    subject_id  = c("S1", "S1", "S1", "S2", "S2", "S3"),
    timepoint   = c(0, 2, 9, 1, 7, 4),
    time_breaks = c(Start = 0, "Week 1" = 7),
    time_label  = "Day"
)
```

## Interacting with the Visualization

- **Tree.** Hover over a node to show its name and time series. Press
  **Space** to lock or unlock it. Click a node to collapse or expand its
  subtree, and press **Esc** to freeze the hover highlight. To find a
  taxon, type in the search box and pick a suggested name; its branch is
  highlighted.
- **PCA.** Drag a rectangle to select subjects; the time series then
  shows only those subjects. Drawing another rectangle adds to the
  selection, existing rectangles can be moved or resized, the × button
  removes one, and *Clear brushes* removes them all.
- **Time series.** Hover near a point to see which subject it belongs
  to.

The `color` argument switches between linking styles:

- `NULL` (default): PCA points are colored by time on a continuous scale
  and time series lines are gray.
- `"timepoint"`: as the default, but time series dots are also colored
  by time.
- `"scatter brush"`: each PCA rectangle gets its own color, and the
  selected subjects’ lines take that color.
- `"tree"`: each locked node gets a new color, so that taxa can be
  compared. The hovered node is previewed beside them.

In every mode, the time series shows all subjects until you brush the
PCA.

## Vignettes

The vignettes below apply phylotime to two published microbiome studies,
each illustrating a different experimental design and time axis.

### [HFHS Diet and the Mouse Microbiome](https://mkdiro-o.github.io/phylotime/articles/hfhs.md)

Analyzes 16S rRNA data from 46 mice on either normal or high-fat,
high-sugar (HFHS) diets on days 0, 1, 4, and 7. The PCA and time series
panels highlight the divergence between diet groups over time.

### [Antibiotic Treatment and Recovery](https://mkdiro-o.github.io/phylotime/articles/abt.md)

Tracks the gut microbiome of three subjects over about 50 samples each,
through two antibiotic courses and recovery periods. The visualization
reveals how microbial composition shifts during treatment and partially
recovers afterward.

## Function Reference

[`phylotime()`](https://mkdiro-o.github.io/phylotime/reference/phylotime.md)
accepts the following arguments:

- `x` — Numeric matrix of abundances (samples × OTUs).
- `taxonomy` — Taxonomy table (OTUs × ranks) whose rownames match
  `colnames(x)`, or an `ape` `phylo` tree whose tip labels match
  `colnames(x)`.
- `subject_id` — Character vector of subject IDs, one per row of `x`.
- `timepoint` — Numeric vector of sampling times, one per row of `x`.
- `group` — Optional vector of group labels, one per row, shown as point
  shapes on the PCA. A subject’s group may change over time.
- `group_label` — Heading for the groups in the legend (default
  `"Group"`).
- `color` — Linking style: `NULL`, `"timepoint"`, `"scatter brush"`, or
  `"tree"` (see above).
- `palette` — Optional color palette for the tree visualization.
- `width`, `height` — Widget dimensions in pixels (default: auto-sized).
- `tree_width`, `tree_height` — Dimensions of the tree panel (default
  350 × 200).
- `time_label` — Label for the time axis (default `"Time"`).
- `time_breaks` — Optional named numeric vector of times to label.

A few things to check before calling
[`phylotime()`](https://mkdiro-o.github.io/phylotime/reference/phylotime.md):

- **Normalize counts.** `x` is used as given. Because sequencing depth
  varies between samples, convert counts to relative abundances (e.g.,
  `x / rowSums(x)`) so that abundances are comparable.
- **Replicates are averaged.** Samples that share a subject and time are
  averaged into one point.
- **Filter rare taxa for large datasets.** With thousands of taxa the
  tree is too crowded to select individual branches. The antibiotic
  vignette shows how to keep only the more abundant taxa.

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
#> [1] phylotime_0.1.0  BiocStyle_2.38.0
#> 
#> loaded via a namespace (and not attached):
#>  [1] cli_3.6.6           knitr_1.51          rlang_1.2.0        
#>  [4] xfun_0.57           otel_0.2.0          textshaping_1.0.5  
#>  [7] jsonlite_2.0.0      htmltools_0.5.9     ragg_1.5.2         
#> [10] sass_0.4.10         rmarkdown_2.31      evaluate_1.0.5     
#> [13] jquerylib_0.1.4     fastmap_1.2.0       yaml_2.3.12        
#> [16] lifecycle_1.0.5     bookdown_0.46       BiocManager_1.30.27
#> [19] compiler_4.5.1      fs_2.1.0            htmlwidgets_1.6.4  
#> [22] systemfonts_1.3.2   digest_0.6.39       R6_2.6.1           
#> [25] bslib_0.10.0        tools_4.5.1         pkgdown_2.2.0      
#> [28] cachem_1.1.0        desc_1.4.3
```
