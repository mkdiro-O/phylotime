# Interactive Longitudinal Microbiome Visualization

Creates an interactive visualization combining a phylobar tree, PCA
scatter plot, and timesearcher line plot for exploring longitudinal
microbiome data.

## Usage

``` r
phylotime(
  x,
  taxonomy,
  subject_id,
  timepoint,
  group = NULL,
  color = NULL,
  palette = NULL,
  width = NULL,
  height = NULL,
  tree_width = 350,
  tree_height = 200,
  time_label = "Time",
  element_id = NULL
)
```

## Arguments

- x:

  A numeric matrix of abundances (samples x OTUs). Column names should
  match either the rownames of `taxonomy` (if a matrix/data.frame) or
  the tip labels of `taxonomy` (if a `phylo` object).

- taxonomy:

  Either a taxonomy table or a tree object:

  - A matrix or data.frame of taxonomy classifications. Rows are OTUs
    (rownames must match `colnames(x)`). Columns are taxonomy ranks from
    broadest (e.g. Kingdom) to most specific (e.g. Species). Use `NA` or
    empty strings for missing ranks.

  - An object of class `phylo` (from the ape package). Tip labels must
    match `colnames(x)`. Internal node labels are used as node names in
    the tree; if absent, defaults are generated.

- subject_id:

  Character vector of subject IDs, one per row of `x`.

- timepoint:

  Character vector of timepoint labels, one per row of `x`.

- group:

  Optional character vector of group labels, one per row of `x`.

- color:

  Color mode for linking the PCA and timesearcher. `NULL` (default) uses
  the original gray-line behavior. `"scatter brush"` assigns a distinct
  color to each PCA brush box and colors timesearcher lines to match.
  `"tree"` allows locking multiple tree nodes with different colors.
  `"timepoint"` colors dots by timepoint.

- palette:

  Character vector of colors for the tree visualization.

- width:

  Widget width in pixels. `NULL` for auto-sizing.

- height:

  Widget height in pixels. `NULL` for auto-sizing.

- tree_width:

  Width of the tree panel in pixels. Defaults to 350.

- tree_height:

  Height of the tree panel in pixels. Defaults to 200.

- time_label:

  Label for the time axis in the PCA legend. Defaults to `"Time"`.

- element_id:

  Optional HTML element ID.

## Value

An `htmlwidget` object.

## Details

Samples that share a subject and timepoint are averaged. Timepoints are
shown in the order they first appear in `timepoint`, so sort the samples
by time (or make sure the earliest timepoint comes first) before calling
`phylotime()`.

Every subject should be sampled at every timepoint. Missing
subject-timepoint combinations are filled with zeros, so they appear as
drops to zero in the time series and as extra points in the PCA. Remove
such subjects or timepoints beforehand.

`x` is used as given. Because sequencing depth usually varies between
samples, convert counts to relative abundances (e.g., `x / rowSums(x)`)
first so that abundances are comparable.

## Examples

``` r
if (FALSE) { # \dontrun{
# Using a taxonomy matrix
x <- matrix(rpois(40, 5), nrow = 4,
            dimnames = list(NULL, paste0("OTU", 1:10)))
taxonomy <- matrix(c(rep("Bacteria", 10), rep("Firmicutes", 10)),
                   nrow = 10, dimnames = list(paste0("OTU", 1:10),
                   c("Kingdom", "Phylum")))
phylotime(x, taxonomy,
  subject_id = c("S1", "S1", "S2", "S2"),
  timepoint = c("T1", "T2", "T1", "T2")
)

# Using a phylo tree (requires ape)
library(ape)
tree <- rtree(10)
x <- matrix(rpois(40, 5), nrow = 4, dimnames = list(NULL, tree$tip.label))
phylotime(x, tree,
  subject_id = c("S1", "S1", "S2", "S2"),
  timepoint = c("T1", "T2", "T1", "T2")
)
} # }
```
