# Changelog

## phylotime 0.1.0

- **Breaking:** `timepoint` must now be numeric. Convert text labels
  with the new
  [`time_from_labels()`](https://mkdiro-o.github.io/phylotime/reference/time_from_labels.md).
- Subjects may be sampled at different times. Missing visits are no
  longer filled with zeros; the tree, PCA, and time series use measured
  samples only.
- The time axis is proportional to time, lines are straight between
  visits, and hovering selects the nearest measured point.
- Time is colored on a continuous (viridis) scale. PCA shapes show group
  only.
- `group` may change over time within a subject, such as a treatment
  phase. Previously only each subject’s first value was used. The new
  `group_label` argument names the groups in the legend.
- Time-series points use the same group shapes as the PCA.
- Hovering over the tree now plots each node’s time series as the mouse
  moves. Space locks a node so that it stays. With `color = "tree"`, the
  hovered node is previewed beside the locked ones.
- With `color = "tree"` and `"scatter brush"`, the time series shows all
  subjects until the PCA is brushed, instead of staying empty.
- New `time_breaks` argument names times on the axis and color bar.
- The bundled tree code is updated to a newer `phylobar-js`, which
  includes a fix to the tree legend.

## phylotime 0.0.1

- Initial release.
  [`phylotime()`](https://mkdiro-o.github.io/phylotime/reference/phylotime.md)
  links a taxonomy (or `phylo`) tree, a PCA scatter plot, and a time
  series of abundances for longitudinal microbiome data, with four
  `color` modes: default, `"timepoint"`, `"scatter brush"`, and
  `"tree"`.
- Vignettes: Getting Started, a high-fat high-sugar diet study in mice
  (HFHS), and a study of antibiotic treatment and recovery in the human
  gut (abt).
