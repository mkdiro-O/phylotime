# Convert timepoint labels to numbers

[`phylotime()`](https://mkdiro-o.github.io/phylotime/reference/phylotime.md)
needs numeric sampling times. This converts labels such as `"Day4"` or
ordered phase names into numbers.

## Usage

``` r
time_from_labels(labels, levels = NULL)
```

## Arguments

- labels:

  Character vector or factor of timepoint labels, one per sample.
  Numeric input is returned unchanged.

- levels:

  How to translate the labels:

  - `NULL` (default): each label is a number with an optional word
    before it, such as `"12"`, `"Day4"`, or `"T-1"`.

  - A named numeric vector: each label is looked up by name.

  - A character vector: each label becomes its position in the vector.

## Value

A numeric vector the same length as `labels`.

## Examples

``` r
time_from_labels(c("Day0", "Day4", "Day7"))
#> [1] 0 4 7
time_from_labels(c("Post", "Pre"), levels = c("Pre", "Post"))
#> [1] 2 1
time_from_labels(c("Post", "Pre"), levels = c(Pre = 0, Post = 30))
#> [1] 30  0
```
