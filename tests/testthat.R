if (requireNamespace("testthat", quietly = TRUE) &&
    requireNamespace("DVHmetrics", quietly = TRUE)) {
    library(testthat)
    library(DVHmetrics)
    test_check("DVHmetrics")
}
