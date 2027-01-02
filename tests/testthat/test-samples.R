x <- matrix(c(1, 2, 3, 4, 5, 6, 7, 8), nrow = 4,
            dimnames = list(NULL, c("A", "B")))

test_that("only measured records exist, ordered by subject then time", {
    s <- phylotime:::build_samples(x, c("S2", "S1", "S2", "S2"), c(9, 4, 2, 9))
    expect_equal(s$subject, c("S2", "S2", "S1"))
    expect_equal(s$time, c(2, 9, 4))
    expect_equal(unname(s$mat[, "A"]), c(3, 2.5, 2))
    expect_equal(colnames(s$mat), c("A", "B"))
})

test_that("input row order does not change the time order", {
    id <- c("S1", "S1", "S2", "S2")
    tm <- c(1, 5, 2, 3)
    o <- c(2, 1, 4, 3)
    expect_equal(phylotime:::build_samples(x[o, ], id[o], tm[o]),
                 phylotime:::build_samples(x, id, tm))
})

test_that("each record keeps its own sample's group", {
    s <- phylotime:::build_samples(x, c("S1", "S1", "S2", "S2"), c(5, 1, 1, 5),
                                   c("post", "pre", "pre", "post"))
    expect_equal(s$group, c("pre", "post", "pre", "post"))
})
