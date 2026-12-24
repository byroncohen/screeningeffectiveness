test_that("load_networks saves once and reloads networks identical to build_networks()", {
  path <- tempfile(fileext = ".rds")
  a <- load_networks(path); expect_true(file.exists(path)); b <- load_networks(path)
  expect_identical(a, b); expect_length(a, 10)
  dense <- build_networks()
  for (k in 1:10) expect_identical(as.matrix(a[[k]]) + 0, unname(dense[[k]]) + 0)
})
