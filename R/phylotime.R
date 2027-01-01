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
#' @param timepoint Numeric vector of sampling times, one per row of
#'   \code{x}. Subjects may be sampled at different times. Use
#'   \code{\link{time_from_labels}} to convert labels such as \code{"Day4"}.
#' @param group Optional vector of group labels, one per row of \code{x},
#'   shown as point shapes in the PCA and time series. A subject's group may
#'   change over time,
#'   such as a treatment phase.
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
#' @param time_breaks Optional named numeric vector. The names are shown
#'   instead of numbers at these times on the time axis and color bar.
#' @param group_label Heading for the groups in the PCA legend. Defaults to
#'   \code{"Group"}.
#' @param element_id Optional HTML element ID.
#' @details
#' Samples that share a subject and time are averaged. Only measured samples
#' are shown: each subject's line joins its own sampling times, and the PCA has
#' one point per subject and time.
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
#'   timepoint = c(0, 7, 0, 10)
#' )
#'
#' # Using a phylo tree (requires ape)
#' library(ape)
#' tree <- rtree(10)
#' x <- matrix(rpois(40, 5), nrow = 4, dimnames = list(NULL, tree$tip.label))
#' phylotime(x, tree,
#'   subject_id = c("S1", "S1", "S2", "S2"),
#'   timepoint = time_from_labels(c("Day0", "Day7", "Day0", "Day7"))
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
    time_breaks = NULL,
    group_label = "Group",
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

    if (!is.numeric(timepoint) || !all(is.finite(timepoint))) {
        stop("timepoint must be numeric with no missing values. ",
             "Convert labels with time_from_labels().", call. = FALSE)
    }
    if (!is.null(time_breaks)) {
        stopifnot(
            "time_breaks must be a named numeric vector" =
                is.numeric(time_breaks) && !is.null(names(time_breaks))
        )
        time_breaks <- list(
            value = I(as.numeric(unname(time_breaks))),
            label = I(names(time_breaks))
        )
    }

    checked <- check_inputs(x, taxonomy, subject_id, timepoint, group)
    x <- checked$x
    taxonomy <- checked$taxonomy

    subject_id <- as.character(subject_id)
    subjects <- unique(subject_id)

    if (is.null(group)) group <- rep("all", nrow(x))
    samples <- build_samples(x, subject_id, timepoint, group)

    # Build tree from either a phylo object or a taxonomy matrix
    if (inherits(taxonomy, "phylo")) {
        tree_json <- phylo_to_tree_data(taxonomy, samples$mat)
    } else {
        tree_json <- phylotime_tree_data(taxonomy, samples$mat)
    }

    pca_result <- run_pca(samples$mat)
    pca_data <- build_pca_data(samples, pca_result)

    # Subjects by cohort, used in the PCA title. Groups that change over time
    # are not cohorts, so none are listed.
    changes <- any(tapply(
        samples$group, samples$subject, function(g) length(unique(g)) > 1
    ))
    group_info <- if (changes) {
        structure(list(), names = character(0))
    } else {
        split(subjects, group[match(subjects, subject_id)])
    }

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
            samples = list(
                subject = I(samples$subject), time = I(samples$time),
                group = I(samples$group)
            ),
            subjects = I(subjects),
            time_range = range(samples$time),
            time_breaks = time_breaks,
            groups = group_info,
            palette = palette,
            color_mode = color,
            opts = list(
                tree_width = tree_width,
                tree_height = tree_height,
                time_label = time_label,
                group_label = group_label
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
