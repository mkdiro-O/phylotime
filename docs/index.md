# phylotime

phylotime is an interactive visualization package for longitudinal
microbiome data. It links three views of the same data: a collapsible
taxonomy tree, a PCA scatter plot of samples, and a time series of
abundances. Locking a node in the tree plots that taxon’s abundance over
time for every subject, and brushing points on the PCA restricts the
time series to the selected subjects. This makes it easy to find taxa
whose abundance changes over time or differs between groups.

The main function,
[`phylotime()`](https://mkdiro-o.github.io/phylotime/reference/phylotime.md),
takes a samples × taxa abundance matrix, a taxonomy table (or a `phylo`
tree), and vectors identifying the subject and sampling time of each
sample, with an optional group label (a fixed cohort or something that
changes over time, such as a treatment phase). Times are numeric, and
subjects may be sampled at different times;
[`time_from_labels()`](https://mkdiro-o.github.io/phylotime/reference/time_from_labels.md)
converts labels such as `"Day4"`. The tree is drawn with
[phylobar](https://github.com/mkdiro-O/phylobar).

![The HFHS vignette: the Bacteroidetes node is locked, and two PCA
brushes compare mice on a high-fat high-sugar diet (green) with mice on
a normal diet (blue).](articles/Figures/hfhs_bacteroidetes.png)

The HFHS vignette: the Bacteroidetes node is locked, and two PCA brushes
compare mice on a high-fat high-sugar diet (green) with mice on a normal
diet (blue).

## Installation

You can install phylotime from GitHub using:

``` r

remotes::install_github("mkdiro-O/phylotime")
```

To also install the packages used by the vignettes and build them
locally:

``` r

remotes::install_github(
    "mkdiro-O/phylotime",
    dependencies = TRUE,
    build_vignettes = TRUE
)
browseVignettes("phylotime")
```

## Quick Start

This block applies phylotime to a small random data set:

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

Hover over the tree to plot each node’s abundance over time as you move.
Press Space to lock a node so that its series stays; press Space again
to unlock it. The time series shows all subjects until you brush the
PCA. Click a node to collapse or expand its subtree, and press Escape to
freeze the hover highlight. To find a taxon by name, start typing in the
search box and pick one of the suggested names; the matching branch is
highlighted in the tree. Drag rectangles on the PCA to select subjects,
and use the × button or *Clear brushes* to remove them.

The `color` argument chooses how the panels are linked:

- `NULL` (default): PCA points are colored by time on a continuous scale
  and the time series lines are gray.
- `"timepoint"`: as the default, but time series dots are also colored
  by time.
- `"scatter brush"`: each PCA rectangle gets its own color, and the
  selected subjects’ lines take that color.
- `"tree"`: each Space press locks the hovered node in a new color, so
  several taxa can be compared in the time series. The next node you
  hover is previewed beside them.

## Vignettes

- **Getting Started**: inputs, interactions, and color modes.
- **HFHS**: a high-fat high-sugar diet study in mice (Susin et
  al. 2020), comparing diet groups with `color = "scatter brush"`.
- **abt**: repeated antibiotic treatment of the human gut microbiome
  (Dethlefsen and Relman 2011), following about 50 samples from each of
  three subjects with `color = "timepoint"` and point shapes for the
  treatment phase.

## Limitations

- Times must be numbers. Convert dates to numbers, such as days since
  enrollment, before calling
  [`phylotime()`](https://mkdiro-o.github.io/phylotime/reference/phylotime.md).
- The PCA and time series panels have fixed sizes; only the tree size
  can be set from R (`tree_width`, `tree_height`).
