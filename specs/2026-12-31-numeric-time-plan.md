# Numeric, Unaligned Time Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** phylotime accepts numeric, per-subject sampling times and shows only measured samples, colored on a continuous scale.

**Architecture:** R replaces the subjects x OTUs x times array with one record per measured (subject, time) and sends that sample table to the widget. `phylotime-js` builds series from the table, uses linear time scales and a viridis color bar, and is rebuilt into `inst/htmlwidgets/`.

**Tech Stack:** R (htmlwidgets, testthat), d3 7.8.5, esbuild, `node:test`, chromote.

**Spec:** `specs/2026-12-31-numeric-time-design.md`

## Global Constraints

- Do not edit `phylobar` or `phylobar-js`. Pin `phylobar-js` to `73c0f20911ee83ad38a6d14abfba7e7831e51929`.
- No zero-filled or interpolated value is presented or selectable as a measurement.
- `timepoint` is numeric, finite, no `NA`.
- No time-series brush, binning, imputation, date input, or `docs/` rebuild.
- New CSS classes start with `phylotime-`; SVG gradient ids are unique per widget.
- Commit on branch `numerical-time` in both `.` and `phylotime-js/`. Do not push.
- R is indented 4 spaces; JS 2 spaces.

## Review Focus

- Times that differ only by floating error (`0.3`, `0.1 + 0.2`): two records with distinct `sample_id`s. (Task 3)
- One record, or fewer than two varying taxa: a readable error, not a `prcomp` failure. (Task 3)
- One subject, or one time for everyone: the widget still draws. (Tasks 4, 5)
- `time_breaks` outside the data range or crowded together: outside ones are not drawn, labels do not overlap. (Task 4)
- Large times such as `2024.5`: ticks show `2024.5`, not `2,024.5`. (Task 4)

---

### Task 1: `time_from_labels()`

**Files:** Create `R/time.R`, `tests/testthat/test-time.R`. Modify `NAMESPACE` and `man/` (roxygen), `_pkgdown.yml` (reference list).

**Interfaces:**
- Produces: `time_from_labels(labels, levels = NULL)` returning an unnamed numeric vector.

- [ ] **Step 1: Write the failing tests**

```r
test_that("labels with a shared prefix are parsed", {
    expect_equal(time_from_labels(c("Day0", "Day4", "Day7")), c(0, 4, 7))
    expect_equal(time_from_labels(c("T-1", "T2")), c(-1, 2))
    expect_equal(time_from_labels(c("12", "1.5")), c(12, 1.5))
    expect_equal(time_from_labels(c(3, 1)), c(3, 1))
})

test_that("levels map labels by name or by position", {
    expect_equal(time_from_labels(c("b", "a"), c(a = 2, b = 10)), c(10, 2))
    expect_equal(
        time_from_labels(factor(c("1st WPC", "Pre Cp")),
                         c("Pre Cp", "1st Cp", "1st WPC")),
        c(3, 1)
    )
})

test_that("ambiguous or unknown labels are errors", {
    expect_error(time_from_labels(c("1st Cp", "1st WPC")), "levels")
    expect_error(time_from_labels(c("Day1", "Week1")), "prefix")
    expect_error(time_from_labels(c("Day1", "12")), "prefix")
    expect_error(time_from_labels(c("a", "z"), c("a")), "z")
    expect_error(time_from_labels(c("Day1", NA)), "NA")
})
```

- [ ] **Step 2: Run** `Rscript -e 'devtools::test(filter="time")'`. Expected: FAIL, function not found.
- [ ] **Step 3: Implement.** With `levels = NULL`, each label must match `^([A-Za-z_. ]*?)(-?[0-9]+(\.[0-9]+)?)$` (`perl = TRUE`); group 1, trimmed of spaces, `_` and `.`, is the prefix and must be identical across labels. Export with roxygen docs.
- [ ] **Step 4: Run** `Rscript -e 'devtools::document(); devtools::test()'`. Expected: all pass.
- [ ] **Step 5: Commit** `feat: add time_from_labels() adapter`

### Task 2: Reproducible JavaScript build

**Files:** Modify `phylotime-js/package.json`; create `phylotime-js/package-lock.json`.

**Interfaces:**
- Produces: `npm run gbuild` writes `../inst/htmlwidgets/phylotime-R.min.js`; `npm test` runs `node --test test/`.

- [ ] **Step 1:** `git -C phylotime-js switch -c numerical-time`
- [ ] **Step 2:** Pin `"phylobar": "github:mkdiro-O/phylobar-js#73c0f20911ee83ad38a6d14abfba7e7831e51929"`, run `npm install`.
- [ ] **Step 3:** With source untouched, run `npm run build -- --minify --outfile=dist/baseline.js` and `cmp dist/baseline.js ../inst/htmlwidgets/phylotime-R.min.js`. If they differ, compare both after formatting with `npx prettier`. Differences in bundled `phylobar` or `d3` behavior mean **stop and report**. Delete `dist/baseline.js`.
- [ ] **Step 4:** Set the `gbuild` copy target to `../inst/htmlwidgets/`, add the `test` script, run `npm run gbuild`, confirm `git -C .. diff --stat` shows at most the bundle.
- [ ] **Step 5: Commit** in each repository: `build: pin phylobar-js and fix bundle path`

### Task 3: One record per measured sample (R)

The widget does not render between this task and Task 5.

**Files:** Modify `R/array_utils.R` (replace all three functions; rename to `R/samples.R`), `R/pca.R`, `R/tree_data.R`, `R/phylotime.R`. Rename `test-array_utils.R` to `test-samples.R`; update the other three test files.

**Interfaces:**
- Produces:
  - `build_samples(x, subject_id, timepoint)` returns `list(mat, subject, time)`: `mat` is records x OTUs; order is subject first appearance, then time ascending.
  - `run_pca(mat)` returns `list(scores, var_pct)`.
  - `build_pca_data(samples, subject_groups, pca_result)`, where `subject_groups` is named by subject. Points: `sample_id, x, y, subject, timepoint, group`.
  - `phylotime_tree_data(taxonomy, mat)`, `phylo_to_tree_data(tree, mat)`.
  - `phylotime(..., time_breaks = NULL)`, placed after `time_label`.
  - Payload: `tree_data`, `pca_data`, `samples = list(subject, time)`, `subjects`, `time_range = c(min, max)`, `time_breaks = list(value, label)` or `NULL`, `groups`, `palette`, `color_mode`, `opts`. Wrap `samples$*`, `subjects` and `time_breaks$*` in `I()` so length-1 stays an array.

- [ ] **Step 1: Write the failing tests** in `test-samples.R`

```r
x <- matrix(c(1, 2, 3, 4, 5, 6, 7, 8), nrow = 4,
            dimnames = list(NULL, c("A", "B")))

test_that("only measured records exist, ordered by subject then time", {
    s <- phylotime:::build_samples(x, c("S2", "S1", "S2", "S2"), c(9, 4, 2, 9))
    expect_equal(s$subject, c("S2", "S2", "S1"))
    expect_equal(s$time, c(2, 9, 4))
    expect_equal(unname(s$mat[, "A"]), c(3, 2.5, 2))
})

test_that("input row order does not change the time order", {
    id <- c("S1", "S1", "S2", "S2")
    tm <- c(1, 5, 2, 3)
    o <- c(2, 1, 4, 3)
    expect_equal(phylotime:::build_samples(x[o, ], id[o], tm[o]),
                 phylotime:::build_samples(x, id, tm))
})
```

and in `test-phylotime.R` (the `random_inputs` helper now yields numeric times):

```r
test_that("text timepoints point to the adapter", {
    d <- random_inputs()
    expect_error(phylotime(d$x, d$taxonomy, d$subject_id,
                           paste0("T", d$timepoint)), "time_from_labels")
})

test_that("tree values follow the PCA point order", {
    d <- random_inputs(n_subjects = 3, n_times = 3)
    keep <- -c(2, 7)
    w <- phylotime(d$x[keep, ], d$taxonomy, d$subject_id[keep],
                   d$timepoint[keep])
    expect_equal(nrow(w$x$pca_data$points), 7)
    expect_length(w$x$tree_data$value, 7)
    expect_equal(as.vector(w$x$samples$time), w$x$pca_data$points$timepoint)
})

test_that("nearly equal times stay distinct", {
    d <- random_inputs()
    w <- phylotime(d$x, d$taxonomy, c("S1", "S1", "S2", "S2"),
                   c(0.3, 0.1 + 0.2, 1, 2))
    expect_false(anyDuplicated(w$x$pca_data$points$sample_id) > 0)
})

test_that("too little data is a readable error", {
    d <- random_inputs()
    expect_error(phylotime(d$x, d$taxonomy, rep("S1", 4), rep(1, 4)),
                 "at least")
})
```

Also assert errors for `NA`/`Inf` timepoints and unnamed `time_breaks`. Change the expected payload fields from `time_labels` to `samples`, `time_range`, `time_breaks`.

- [ ] **Step 2: Parity fixture.** Before changing source, save from the current code, for a complete aligned `random_inputs(4, 8, 3)`, the root tree `value` and `pca_data$points` to `tests/testthat/fixtures/aligned.rds`. Add a test that the new output, called with times `1:3`, has the same root values and the same PCA `x`/`y` up to sign, after ordering points by subject and time.
- [ ] **Step 3: Run** `Rscript -e 'devtools::test()'`. Expected: the new tests FAIL.
- [ ] **Step 4: Implement** the interfaces above. Coerce `subject_id` to character, group records by exact values (`match()` on unique subjects and times), make `sample_id` as `subject_time` passed through `make.unique()`. Require 2 records and 2 varying taxa. Update the `@details` and examples in the roxygen docs.
- [ ] **Step 5: Run** `Rscript -e 'devtools::document(); devtools::test()'`. Expected: all pass.
- [ ] **Step 6: Commit** `feat!: keep one record per measured sample`

### Task 4: Series, hover and time scales (JS)

**Files:** Create `phylotime-js/lib/series.js`, `phylotime-js/lib/time.js`, `phylotime-js/test/series.test.js`, `phylotime-js/test/time.test.js`.

**Interfaces:**
- Produces:
  - `build_series(values, samples, filterSubjects)` with `samples = {subject, time}` returns `[{subject, values: [{timepoint, y}]}]`.
  - `find_closest(mx, my, pixSeries, threshold)` with `pixSeries = [{subject, pts: [[x, y]]}]` returns a subject or `null`.
  - `time_domain([lo, hi], pad = 0.03)`; `time_color([lo, hi])` returns `t => color` (viridis).
  - `format_time(t)` returns a string without thousands separators.
  - `tick_values(range, breaks)` returns `[{value, label}]`; `thin_ticks(ticks, scale, minGap)` drops any tick closer than `minGap` px to the last kept one.

- [ ] **Step 1: Write the failing tests**

```js
const samples = { subject: ["a", "a", "b"], time: [0, 9, 4] };
assert.deepEqual(build_series([1, 2, 3], samples), [
  { subject: "a", values: [{ timepoint: 0, y: 1 }, { timepoint: 9, y: 2 }] },
  { subject: "b", values: [{ timepoint: 4, y: 3 }] }]);
assert.equal(build_series([1, 2, 3], samples, new Set(["b"])).length, 1);

const px = [{ subject: "a", pts: [[0, 0], [100, 0]] },
            { subject: "b", pts: [[50, 30]] }];
assert.equal(find_closest(50, 2, px, 40), "b");   // on a's line, far from a's dots
assert.equal(find_closest(2, 2, px, 40), "a");
assert.equal(find_closest(50, 90, px, 40), null);

assert.deepEqual(time_domain([5, 5]), [4, 6]);
assert.equal(format_time(2024.5), "2024.5");
assert.deepEqual(tick_values([0, 10], { value: [0, 5, 99], label: ["x", "y", "z"] })
  .map(d => d.label), ["x", "y"]);
assert.deepEqual(thin_ticks([{ value: 0 }, { value: 1 }, { value: 20 }], v => v, 12)
  .map(d => d.value), [0, 20]);
```

- [ ] **Step 2: Run** `npm test`. Expected: FAIL, modules not found.
- [ ] **Step 3: Implement** the two modules, without DOM access. `tick_values` without breaks uses `d3.ticks(lo, hi, 5)`.
- [ ] **Step 4: Run** `npm test`. Expected: PASS.
- [ ] **Step 5: Commit** `feat: measured-point series and time scales`

### Task 5: Charts, color bar and widget

**Files:** Create `phylotime-js/lib/colorbar.js`. Modify `lib/ts_chart.js`, `ts_lines.js`, `ts_scales.js`, `ts_axes.js`, `pca_chart.js`, `pca_scales.js`, `pca_drawing.js`, `color.js`, `inst/htmlwidgets/phylotime.js`; rebuild the bundle.

**Interfaces:**
- Consumes: Task 3 payload, Task 4 functions.
- Produces:
  - `draw_color_bar(g, {range, breaks, title, height})`, with a gradient id from a module counter.
  - `create_abundance_timesearcher({..., samples, timeRange, timeBreaks})`, replacing `days`.
  - `init_pca(el, pcaData, {..., timeRange, timeBreaks})`.

- [ ] **Step 1: Time series.** `scaleLinear` x over `time_domain(timeRange)`, ticks from `tick_values`/`thin_ticks`, `curveLinear`, series and hover from `series.js`. Color bar replaces the day list; the brush-group and tree-node legends stay. Hint text: "Hover a point to" / "see subject ID".
- [ ] **Step 2: PCA.** Fill from `time_color`; shape by group only, circles otherwise; color bar above the group legend (bar height 110 px so both fit in 300 px). Hidden in `"scatter brush"` and `"tree"` modes, as now.
- [ ] **Step 3: Widget.** Pass `x.samples`, `x.time_range`, `x.time_breaks` to both charts. Remove `build_color_scale` and `DEFAULT_PALETTE`.
- [ ] **Step 4: Run** `npm test && npm run gbuild`. Expected: PASS and an updated bundle. `grep -rn "days" lib/` returns nothing.
- [ ] **Step 5: Commit** in each repository: `feat: linear time axis and continuous time color`

### Task 6: Browser check

**Files:** Create `tests/browser/check.R`.

- [ ] **Step 1:** No Chromium browser is installed. Get one outside the repo with `npx @puppeteer/browsers install chrome-headless-shell@stable --path <temp dir>` and set `CHROMOTE_CHROME`.
- [ ] **Step 2:** Script: save widgets to a temp dir for the four `color` modes with unaligned data (include a single-visit subject and `time_breaks`), one with a single subject, one with a single time, and one HTML page holding a phylotime and a phylobar widget (install phylobar into a temp library if absent). Drive hover, Space and PCA drags through chromote; save screenshots.
- [ ] **Step 3: Run** `Rscript tests/browser/check.R`. Expected: no console errors; dot count equals the number of selected records; each widget has its trees and SVGs. Read every screenshot for overlap and hover behavior.
- [ ] **Step 4: Commit** `test: browser check for unaligned data`

### Task 7: Examples and docs

**Files:** Modify `vignettes/{getting_started,hfhs,abt}.Rmd`, `vignettes/Figures/*.png`, `README.Rmd`, `README.md`, `NEWS.md`, `DESCRIPTION` (0.1.0).

- [ ] **Step 1: Getting started.** Wrap the labels in `time_from_labels()`; add a small example where subjects have different times; document numeric input and `time_breaks`.
- [ ] **Step 2: HFHS.** `timepoint = time_from_labels(timepoint)`. It needs `LUPINE`: `remotes::install_github("SarithaKodikara/LUPINE")`.
- [ ] **Step 3: Antibiotic.** Replace the averaging loop with `x <- t(rel[otu_names, sd$sample_id])`, `subject_id = as.character(sd$ind)`, `timepoint = sd$time`, `time_label = "Sample number"`. Add a table of each phase's sample range per subject. Recompute every number and claim in the text, including the OTU filter's output.
- [ ] **Step 4:** Retake the four screenshots with the Task 6 browser; rewrite captions and the README's Limitations and color sections; add NEWS noting the text-`timepoint` break.
- [ ] **Step 5: Run** `Rscript -e 'devtools::install(); for (f in list.files("vignettes", "Rmd$", full.names = TRUE)) rmarkdown::render(f, output_dir = tempdir())'` and `Rscript -e 'devtools::check()'`. Expected: all render with chunks evaluated; no errors or new warnings.
- [ ] **Step 6: Commit** `docs: numeric time in vignettes and README; 0.1.0`
