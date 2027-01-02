#' Convert timepoint labels to numbers
#'
#' \code{phylotime()} needs numeric sampling times. This converts labels such
#' as \code{"Day4"} or ordered phase names into numbers.
#'
#' @param labels Character vector or factor of timepoint labels, one per
#'   sample. Numeric input is returned unchanged.
#' @param levels How to translate the labels:
#'   \itemize{
#'     \item \code{NULL} (default): each label is a number with an optional
#'       word before it, such as \code{"12"}, \code{"Day4"}, or \code{"T-1"}.
#'     \item A named numeric vector: each label is looked up by name.
#'     \item A character vector: each label becomes its position in the vector.
#'   }
#'
#' @return A numeric vector the same length as \code{labels}.
#' @examples
#' time_from_labels(c("Day0", "Day4", "Day7"))
#' time_from_labels(c("Post", "Pre"), levels = c("Pre", "Post"))
#' time_from_labels(c("Post", "Pre"), levels = c(Pre = 0, Post = 30))
#' @export
time_from_labels <- function(labels, levels = NULL) {
    if (is.null(levels) && is.numeric(labels)) return(as.numeric(labels))
    labels <- as.character(labels)
    if (anyNA(labels)) stop("labels must not contain NA", call. = FALSE)

    if (is.null(levels)) {
        parse_labels(labels)
    } else {
        lookup_labels(labels, levels)
    }
}

# Read the number that ends each label, such as the 4 in "Day4".
parse_labels <- function(labels) {
    pattern <- "^([A-Za-z_. ]*?)(-?[0-9]+(\\.[0-9]+)?)$"
    bad <- unique(labels[!grepl(pattern, labels, perl = TRUE)])
    if (length(bad) > 0) {
        stop("Cannot read a number from: ", toString(bad),
             ". Give their order or values in `levels`.", call. = FALSE)
    }
    as.numeric(sub(pattern, "\\2", labels, perl = TRUE))
}

# Find each label in `levels`, a named numeric vector or an ordering of labels.
lookup_labels <- function(labels, levels) {
    if (!is.numeric(levels)) {
        levels <- stats::setNames(seq_along(levels), levels)
    }
    unknown <- setdiff(labels, names(levels))
    if (length(unknown) > 0) {
        stop("Labels not in `levels`: ", toString(unknown), call. = FALSE)
    }
    as.numeric(levels[labels])
}
