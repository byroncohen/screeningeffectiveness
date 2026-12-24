# Figure 1 (model schematic) is drawn in Python by analysis/fig_model.py.
test_that("fig_model.py draws Figure 1 as a 400-dpi PNG about 7.3 x 3.7 inches", {
  py <- Sys.which("python3")
  skip_if(py == "", "python3 not found")
  skip_if(system2(py, c("-c", shQuote("import matplotlib")), stdout = FALSE, stderr = FALSE) != 0, "matplotlib not installed")
  out <- tempfile(fileext = ".png")
  status <- system2(py, c(shQuote(file.path("..", "..", "analysis", "fig_model.py")), shQuote(out)), stdout = FALSE, stderr = FALSE)
  expect_equal(status, 0L)
  expect_true(file.exists(out))
  b <- as.integer(readBin(out, "raw", 24))
  w <- sum(b[17:20] * 256^(3:0)); h <- sum(b[21:24] * 256^(3:0))
  expect_true(w > 2800 && w < 3050, info = paste("width", w))
  expect_true(h > 1400 && h < 1560, info = paste("height", h))
})
