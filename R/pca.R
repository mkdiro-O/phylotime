#' Run PCA on the measured samples
#'
#' Removes zero-variance columns and runs scaled PCA.
#'
#' @param mat Numeric matrix (records x OTUs).
#' @return A list with:
#'   \item{scores}{n x 2 matrix of PC1 and PC2 scores.}
#'   \item{var_pct}{Length-2 numeric with percent variance explained.}
#' @importFrom stats prcomp var
#' @noRd
run_pca <- function(mat) {
    keep <- apply(mat, 2, var) > 0
    mat <- mat[, keep]
    pca <- prcomp(mat, scale. = TRUE)
    var_pct <- round(100 * pca$sdev^2 / sum(pca$sdev^2), 2)
    list(scores = pca$x[, 1:2], var_pct = var_pct[1:2])
}

#' Build PCA data for the JavaScript visualization
#'
#' @param samples List with \code{subject} and \code{time}, one element per
#'   record, as returned by \code{build_samples}.
#' @param subject_groups Character vector of group assignments named by
#'   subject.
#' @param pca_result List returned by \code{run_pca}.
#' @return A list with \code{var_explained} and \code{points} (data.frame).
#' @noRd
build_pca_data <- function(samples, subject_groups, pca_result) {
    points <- data.frame(
        sample_id = paste0(samples$subject, "_", samples$time),
        x = round(unname(pca_result$scores[, 1]), 4),
        y = round(unname(pca_result$scores[, 2]), 4),
        subject = samples$subject,
        timepoint = samples$time,
        group = as.character(unname(subject_groups[samples$subject])),
        stringsAsFactors = FALSE
    )

    list(
        var_explained = list(
            PC1 = pca_result$var_pct[1], PC2 = pca_result$var_pct[2]
        ),
        points = points
    )
}
