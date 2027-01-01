# ── Helper ──
random_pca_input <- function(n_subjects = 3, n_otus = 5, n_times = 2, seed = 42) {
    set.seed(seed)
    n <- n_subjects * n_times
    mat <- matrix(abs(rnorm(n * n_otus, mean = 10, sd = 5)), nrow = n,
                  dimnames = list(NULL, paste0("OTU", seq_len(n_otus))))
    subjects <- paste0("S", seq_len(n_subjects))
    list(mat = mat, subjects = subjects,
         subject = rep(subjects, each = n_times),
         time = rep(seq_len(n_times), n_subjects))
}

# ── run_pca ──

test_that("run_pca returns correct dimensions for any input size", {
    for (ns in c(2, 5, 10)) {
        for (nt in c(1, 3)) {
            d <- random_pca_input(n_subjects = ns, n_otus = 8, n_times = nt,
                                  seed = ns * 10 + nt)
            result <- phylotime:::run_pca(d$mat)
            expect_equal(ncol(result$scores), 2)
            expect_equal(nrow(result$scores), ns * nt)
        }
    }
})

test_that("run_pca variance percentages are valid", {
    d <- random_pca_input(n_subjects = 5, n_otus = 10, n_times = 3)
    result <- phylotime:::run_pca(d$mat)
    expect_true(all(result$var_pct >= 0))
    expect_true(sum(result$var_pct) <= 100)
    expect_equal(length(result$var_pct), 2)
})

test_that("run_pca drops zero-variance columns", {
    set.seed(42)
    mat <- cbind(OTU1 = abs(rnorm(6, 10, 5)), OTU2 = abs(rnorm(6, 10, 5)),
                 OTU3 = 5)
    result <- phylotime:::run_pca(mat)
    expect_equal(nrow(result$scores), 6)
    expect_equal(ncol(result$scores), 2)
})

test_that("run_pca is deterministic", {
    d <- random_pca_input()
    result1 <- phylotime:::run_pca(d$mat)
    result2 <- phylotime:::run_pca(d$mat)
    expect_identical(result1$scores, result2$scores)
    expect_identical(result1$var_pct, result2$var_pct)
})

# ── build_pca_data ──

pca_points <- function(d, groups) {
    d$group <- groups[match(d$subject, d$subjects)]
    phylotime:::build_pca_data(d, phylotime:::run_pca(d$mat))
}

test_that("build_pca_data has one point per record", {
    d <- random_pca_input(n_subjects = 4, n_otus = 6, n_times = 3)
    pca_data <- pca_points(d, c("A", "B", "A", "B"))
    pts <- pca_data$points
    expect_equal(nrow(pts), 12)
    expect_named(pts, c("sample_id", "x", "y", "subject", "timepoint", "group"))
    expect_named(pca_data$var_explained, c("PC1", "PC2"))
    expect_equal(pts$subject, d$subject)
    expect_equal(pts$timepoint, d$time)
})

test_that("build_pca_data assigns groups and ids by record", {
    d <- random_pca_input(n_subjects = 4, n_otus = 6, n_times = 2)
    pts <- pca_points(d, c("A", "A", "B", "B"))$points
    expect_true(all(pts$group[pts$subject %in% c("S1", "S2")] == "A"))
    expect_true(all(pts$group[pts$subject %in% c("S3", "S4")] == "B"))
    expect_equal(pts$sample_id, paste0(d$subject, "_", d$time))
})
