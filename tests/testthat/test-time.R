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
    expect_error(time_from_labels(c("a", "z"), c("a")), "z")
    expect_error(time_from_labels(c("Day1", NA)), "NA")
})

test_that("the adapter is exported", {
    expect_true("time_from_labels" %in% getNamespaceExports("phylotime"))
})
