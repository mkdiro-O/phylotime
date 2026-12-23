#' Validate phylotime inputs
#' @noRd
check_inputs <- function(x, taxonomy, subject_id, timepoint, group) {
    stopifnot(
        "x must be a matrix" = is.matrix(x),
        "length(subject_id) must equal nrow(x)" =
            length(subject_id) == nrow(x),
        "length(timepoint) must equal nrow(x)" =
            length(timepoint) == nrow(x)
    )
    if (!is.null(group)) {
        stopifnot(
            "length(group) must equal nrow(x)" = length(group) == nrow(x)
        )
    }

    if (inherits(taxonomy, "phylo")) {
        stopifnot(
            "tree tip.label must match colnames(x)" =
                all(colnames(x) %in% taxonomy$tip.label)
        )
    } else {
        stopifnot(
            "taxonomy must be a matrix, data.frame, or phylo object" =
                is.matrix(taxonomy) || is.data.frame(taxonomy),
            "taxonomy rownames must match colnames(x)" =
                all(colnames(x) %in% rownames(taxonomy))
        )
        # Ensure taxonomy is a character matrix aligned to x columns
        taxonomy <- as.matrix(taxonomy[colnames(x), , drop = FALSE])
    }

    list(x = x, taxonomy = taxonomy)
}

#' Interactive Longitudinal Microbiome Visualization
#'
#' Creates an interactive visualization combining a phylobar tree, PCA scatter
#' plot, and timesearcher line plot for exploring longitudinal microbiome data.
#'
#' @param x A numeric matrix of abundances (samples x OTUs). Column names
#'   should match either the rownames of \code{taxonomy} (if a matrix/data.frame)
#'   or the tip labels of \code{taxonomy} (if a \code{phylo} object).
#' @param taxonomy Either a taxonomy table or a tree object:
#'   \itemize{
#'     \item A matrix or data.frame of taxonomy classifications. Rows are OTUs
#'       (rownames must match \code{colnames(x)}). Columns are taxonomy ranks
#'       from broadest (e.g. Kingdom) to most specific (e.g. Species). Use
#'       \code{NA} or empty strings for missing ranks.
#'     \item An object of class \code{phylo} (from the \pkg{ape} package). Tip
#'       labels must match \code{colnames(x)}. Internal node labels are used as
#'       node names in the tree; if absent, defaults are generated.
#'   }
#' @param subject_id Character vector of subject IDs, one per row of \code{x}.
#' @param timepoint Character vector of timepoint labels, one per row of
#'   \code{x}.
#' @param group Optional character vector of group labels, one per row of
#'   \code{x}.
#' @param color Color mode for linking the PCA and timesearcher.
#'   \code{NULL} (default) uses the original gray-line behavior.
#'   \code{"scatter brush"} assigns a distinct color to each PCA brush box and
#'   colors timesearcher lines to match.
#'   \code{"tree"} allows locking multiple tree nodes with different colors.
#'   \code{"timepoint"} colors dots by timepoint.
#' @param palette Character vector of colors for the tree visualization.
#' @param width Widget width in pixels. \code{NULL} for auto-sizing.
#' @param height Widget height in pixels. \code{NULL} for auto-sizing.
#' @param tree_width Width of the tree panel in pixels. Defaults to 350.
#' @param tree_height Height of the tree panel in pixels. Defaults to 200.
#' @param time_label Label for the time axis in the PCA legend. Defaults to
#'   \code{"Time"}.
#' @param element_id Optional HTML element ID.
#' @details
#' Samples that share a subject and timepoint are averaged. Timepoints are
#' shown in the order they first appear in \code{timepoint}, so sort the
#' samples by time (or make sure the earliest timepoint comes first) before
#' calling \code{phylotime()}.
#'
#' Every subject should be sampled at every timepoint. Missing
#' subject-timepoint combinations are filled with zeros, so they appear as
#' drops to zero in the time series and as extra points in the PCA. Remove
#' such subjects or timepoints beforehand.
#'
#' \code{x} is used as given. Because sequencing depth usually varies between
#' samples, convert counts to relative abundances (e.g.,
#' \code{x / rowSums(x)}) first so that abundances are comparable.
#'
#' @return An \code{htmlwidget} object.
#' @examples
#' \dontrun{
#' # Using a taxonomy matrix
#' x <- matrix(rpois(40, 5), nrow = 4,
#'             dimnames = list(NULL, paste0("OTU", 1:10)))
#' taxonomy <- matrix(c(rep("Bacteria", 10), rep("Firmicutes", 10)),
#'                    nrow = 10, dimnames = list(paste0("OTU", 1:10),
#'                    c("Kingdom", "Phylum")))
#' phylotime(x, taxonomy,
#'   subject_id = c("S1", "S1", "S2", "S2"),
#'   timepoint = c("T1", "T2", "T1", "T2")
#' )
#'
#' # Using a phylo tree (requires ape)
#' library(ape)
#' tree <- rtree(10)
#' x <- matrix(rpois(40, 5), nrow = 4, dimnames = list(NULL, tree$tip.label))
#' phylotime(x, tree,
#'   subject_id = c("S1", "S1", "S2", "S2"),
#'   timepoint = c("T1", "T2", "T1", "T2")
#' )
#' }
#' @importFrom htmlwidgets createWidget sizingPolicy
#' @export
phylotime <- function(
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
) {
    if (is.null(palette)) {
        palette <- c(
            "#9c7bbaff", "#6eb8acff", "#ce7b7bff",
            "#7b9cc4ff", "#c47ba0ff", "#e1d07eff"
        )
    }

    if (!is.null(color)) {
        color <- match.arg(color, c("scatter brush", "tree", "timepoint"))
    }

    checked <- check_inputs(x, taxonomy, subject_id, timepoint, group)
    x <- checked$x
    taxonomy <- checked$taxonomy

    subjects <- unique(subject_id)
    time_labels <- unique(timepoint)

    if (!is.null(group)) {
        subj_group <- group[match(subjects, subject_id)]
    } else {
        subj_group <- rep("all", length(subjects))
    }

    arr <- build_array(x, subject_id, timepoint, subjects, time_labels)

    # Build tree from either a phylo object or a taxonomy matrix
    if (inherits(taxonomy, "phylo")) {
        tree_json <- phylo_to_tree_data(taxonomy, arr)
    } else {
        tree_json <- phylotime_tree_data(taxonomy, arr)
    }

    pca_result <- run_pca(arr)
    pca_data <- build_pca_data(subjects, time_labels, subj_group, pca_result)

    group_info <- split(subjects, subj_group)

    # Compute a default height that fits the layout:
    #   Left column: tree SVG + PCA SVG stacked vertically
    #   Right column: timesearcher SVG (full height)
    #   Height = max(left column, timesearcher) + chrome
    if (is.null(height)) {
        tree_svg_h <- tree_height + 120L
        pca_svg_h  <- 300L
        ts_svg_h   <- 380L
        left_h     <- tree_svg_h + pca_svg_h + 16L  # 16px gap
        height     <- max(left_h, ts_svg_h) + 60L
    }

    createWidget(
        name = "phylotime",
        x = list(
            tree_data = tree_json,
            pca_data = pca_data,
            subjects = subjects,
            time_labels = time_labels,
            groups = group_info,
            palette = palette,
            color_mode = color,
            opts = list(
                tree_width = tree_width,
                tree_height = tree_height,
                time_label = time_label
            )
        ),
        width = width,
        height = height,
        package = "phylotime",
        elementId = element_id,
        # Fill the text column in R Markdown instead of the 7in figure width;
        # the panels need ~750px before they stack into one column.
        sizingPolicy = sizingPolicy(
            knitr.defaultWidth = "100%",
            knitr.figure = FALSE
        )
    )
}
