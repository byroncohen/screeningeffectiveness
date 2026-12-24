# Review fixes: run records, code fingerprint, RNG pinning, process-specific temp files.
d3 <- function() make_design(read.csv("../oracle/par_tab_original.csv"), c(0.02, 0.09))[1:2, ]

test_that("run_block keeps one meta file per session and never overwrites an earlier one", {
  od <- tempfile(); nets <- build_networks(1001); options(lai.code_dir = normalizePath("../../R"))
  run_block(d3(), "m", od, nsim = 2L, networks = nets)
  Sys.sleep(1.1); run_block(d3(), "m", od, nsim = 2L, networks = nets)       # nothing left to run
  mf <- sort(list.files(file.path(od, "m"), "^_meta_.*\\.rds$", full.names = TRUE))
  expect_length(mf, 2)
  expect_false(is.na(readRDS(mf[1])$end)); expect_equal(readRDS(mf[1])$n_todo_at_start, 2)
})
test_that("scenario files carry run_info: code fingerprint, RNG kind, settings", {
  od <- tempfile(); nets <- build_networks(1001); options(lai.code_dir = normalizePath("../../R"))
  run_block(d3(), "f", od, nsim = 2L, networks = nets)
  ri <- attr(readRDS(file.path(od, "f", "scn_0001.rds")), "run_info")
  expect_equal(nchar(ri$code_md5), 32); expect_equal(ri$rng[1:3], c("Mersenne-Twister", "Inversion", "Rejection"))
  expect_equal(ri$nsim, 2L); expect_equal(ri$fixes, fixes_all())
})
test_that("resume refuses to mix results from a different code version or settings", {
  od <- tempfile(); nets <- build_networks(1001); options(lai.code_dir = normalizePath("../../R"))
  run_block(d3()[1, ], "v", od, nsim = 2L, networks = nets)
  writeLines("0123456789abcdef0123456789abcdef", file.path(od, "v", "_fingerprint.txt"))
  expect_error(run_block(d3(), "v", od, nsim = 2L, networks = nets), "different code version or settings")
})
test_that("results do not depend on the session's RNG kind", {
  d <- d3(); nets <- build_networks(1001)
  old <- RNGkind(); on.exit(do.call(RNGkind, as.list(old)), add = TRUE)
  a <- run_scenario(d[1, ], nets, nsim = 3L)
  suppressWarnings(RNGkind("L'Ecuyer-CMRG", "Box-Muller", "Rounding"))
  b <- suppressWarnings(run_scenario(d[1, ], nets, nsim = 3L))
  expect_identical(a, b); expect_equal(RNGkind()[1], "L'Ecuyer-CMRG")   # caller's RNG kind restored
})
test_that("atomic write: process-specific temp name, failed rename stops", {
  expect_error(safe_rename(tempfile(), tempfile()), "could not rename")
  od <- tempfile(); dir.create(od); nets <- build_networks(1001)
  args <- list(nsim = 2L, placement = "random", t_max = 100L, fixes = fixes_all(), overrides = list(), code_md5 = "x")
  fn <- run_scenario_to_file(d3()[1, ], od, nets, args)
  expect_true(file.exists(fn)); expect_length(list.files(od, "\\.tmp$"), 0)
  expect_match(tmp_name(fn), paste0("\\.", Sys.getpid(), "\\.tmp$"))
})
test_that("code fingerprint ignores comments, blank lines and spacing, but not code", {
  src <- normalizePath("../../R"); cd <- tempfile(); dir.create(cd)
  file.copy(list.files(src, "\\.R$", full.names = TRUE), cd)
  before <- code_fingerprint(cd)
  f <- file.path(cd, "model.R"); x <- readLines(f)
  x <- c("# a new explanatory header line", "", x)                   # whole-line comment and blank line
  i <- grep("^sim_lai <- function", x)
  x[i + 1] <- paste0(x[i + 1], "   # a trailing comment")            # comment at the end of a code line
  x[i + 1] <- sub("<-", " <-  ", x[i + 1], fixed = TRUE)              # extra spaces
  writeLines(x, f)
  expect_identical(code_fingerprint(cd), before)
  writeLines(sub("sigma*0.8)", "sigma*0.9)", x, fixed = TRUE), f)       # a real code change
  expect_false(identical(code_fingerprint(cd), before))
  writeLines(sub('"legacy"', '"legacy2"', x, fixed = TRUE), f)         # a changed string
  expect_false(identical(code_fingerprint(cd), before))
})
