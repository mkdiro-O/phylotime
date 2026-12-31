# Numeric, unaligned time in phylotime

Status: approved (per-sample numbers for the antibiotic example; legend is not clickable, so a continuous color bar)

## Intent

Microbiome studies often sample subjects at different times. phylotime
assumes every subject shares one set of labelled timepoints and fills gaps
with zeros. Time becomes a number, and only measured samples are shown,
colored and selected.

## Goals

- Subjects may have different sampling times and visit counts.
- No invented data: a missing visit does not exist anywhere (tree, PCA,
  time series).
- Time is encoded by a continuous gradient for all inputs.
- Existing categorical examples run through a small adapter.

## Non-goals

- A brush on the time series. There is none today.
- Binning, interpolation or imputation of times.
- Dates or date-times as input. Users convert them to numbers.
- Rebuilding the pkgdown site in `docs/`.

## Anti-goals

- Any change that affects phylobar. Do not edit `phylobar` or `phylobar-js`.
- A zero-filled or interpolated value presented or selectable as a measurement.

## Repositories

- `phylotime` (R package, this directory).
- `phylotime-js` (cloned at `./phylotime-js`, ignored by git and R build).
  `npm run gbuild` copies to `../phylotime-r/`, which does not exist here;
  fix the path to `../inst/htmlwidgets/`.
- Commit locally on a matching branch in each repository; do not push.
  (Author's call.)

## Approaches considered

- **A. One record per measured sample (chosen).** R sends a sample table;
  node values follow its order. Changes R and JS.
- **B. Grid over all observed times with missing cells.** Smaller edit, but
  mostly empty for unaligned data, and every consumer must skip gaps.
- Rejected: binning into windows, which forces alignment again.

## R interface

`phylotime()` keeps its arguments, with:

- `timepoint`: numeric, finite, no `NA`. Character or factor input is an
  error naming `time_from_labels()`. This breaks phylotime's current text
  input.
- `time_breaks` (new, optional): named finite numeric vector. Names replace
  the numbers as ticks on the x-axis and color bar. Tooltips, the selected-sample
  list and sample ids show numbers. (Author's call.)
- `time_label`: unchanged.

New exported `time_from_labels(labels, levels = NULL)`, returning a numeric
vector:

- `levels` named numeric: look each label up by name.
- `levels` unnamed character: position in that order (1, 2, ...).
- `levels = NULL`: accept a number with an optional word prefix
  (`"Day4"` -> 4, `"T-1"` -> -1, `"12"` -> 12). Anything else, such as
  `"1st Cp"`, is an error that lists the labels and asks for `levels`.
- Labels absent from `levels` are an error.
- With `levels = NULL`, mixed prefixes (`"Day1"`, `"Week1"`) are an error,
  so different units are never merged. (Author's call.)

## Data model

- One record per distinct (subject, time). Rows of `x` sharing both are
  averaged, as today.
- Order: subjects by first appearance, then time ascending. Input row order
  no longer affects the time order.
- Tree node `value` vectors and PCA points use this same order.
- PCA runs on measured records only. Subjects with more visits therefore
  carry more weight.
- Tree summaries are sums over measured records.

## Time series

- Linear x-axis over the range of all measured times, fixed while filtering.
- Straight segments join a subject's consecutive measured visits, with a dot
  at each visit. A single visit is a dot.
- Hover picks the subject with the nearest measured dot (within the current
  40 px threshold) and highlights its whole line. Position between visits
  does not count.

## Color

- Viridis, mapped to the numeric value (not the rank), with one domain over
  all measured times, shared by the PCA and time series.
- A vertical color bar replaces the list of timepoints, ticked with
  `time_breaks` names when given.
- Where time color applies does not change: PCA points in default and
  `"timepoint"` modes; time-series dots in `"timepoint"` mode and on hover in
  default mode.
- Brush-group and tree-node colors stay categorical.
- PCA shapes no longer encode time. Shape encodes group only; without groups
  every point is a circle.

## Protecting phylobar

phylotime-js imports `phylobar-js`; nothing in phylobar depends on phylotime.

- Pin `phylobar-js` to a commit in `package.json` and commit a lockfile.
- Before changing source, build the untouched code and compare with the
  shipped bundle. Resolve any difference first.
- Scope new CSS under phylotime classes. SVG gradient ids must be unique per
  widget.
- Check that a page holding both widgets renders both.

## Examples

- **HFHS:** `time_from_labels(timepoint)`; axis spacing becomes 0, 1, 4, 7.
- **Getting started:** adapter on `"T1"`, `"T2"`; add a small unaligned
  example.
- **Antibiotic:** use the per-sample `time` column (subjects D, E, F have 56,
  52, 54 samples) without phase averaging. This appears to be a visit number,
  not days (the study spanned about ten months), so label it "Sample number".
  Phases are no longer shown by color. Phase boundaries differ by subject
  (2nd Cp is samples 40-44 for D, 37-41 for E), so give ranges per subject.
- Retake the vignettes' static screenshots and revise the text that describes
  them.

Update the README, `man/`, NEWS and the version (0.1.0).

## Verification

- R tests: unaligned input has no filled records; value order matches the PCA
  points; duplicate averaging; input shuffling changes nothing; adapter
  cases and errors.
- Parity: for complete aligned data, node values match the old output, and
  PCA scores match up to sign.
- JS tests (`node:test`) for series building and hover picking.
- Browser check of all four color modes with unaligned data, including a
  single-visit subject.

## Left to the builder

Payload field names, color bar layout, tick formatting, file organization.
