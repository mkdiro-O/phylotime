#' Reduce the input to one record per measured sample
#'
#' Averages rows that share a subject and time. No record is created for a
#' time at which a subject was not sampled.
#'
#' @param x Numeric matrix of abundances (samples x OTUs).
#' @param subject_id Vector of subject IDs, length == nrow(x).
#' @param timepoint Numeric vector of sampling times, length == nrow(x).
#' @return A list with \code{mat} (records x OTUs), \code{subject} and
#'   \code{time}. Records are ordered by the subject's first appearance, then
#'   by time.
#' @noRd
build_samples <- function(x, subject_id, timepoint) {
    subject_id <- as.character(subject_id)
    subjects <- unique(subject_id)
    times <- sort(unique(timepoint))
    n_times <- length(times)

    key <- (match(subject_id, subjects) - 1) * n_times +
        match(timepoint, times)
    keys <- sort(unique(key))

    mat <- rowsum(x, key) / tabulate(match(key, keys))
    rownames(mat) <- NULL

    list(
        mat = mat,
        subject = subjects[(keys - 1) %/% n_times + 1],
        time = as.numeric(times[(keys - 1) %% n_times + 1])
    )
}
