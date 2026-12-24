test_that("run_scenario: seeds, network rotation, placement", {
  d <- make_design(read.csv("../oracle/par_tab_original.csv"), c(0.02, 0.09)); nets <- build_networks(1001:1003)
  r <- run_scenario(d[5, ], nets, nsim = 6L)
  expect_equal(r$run, 1:6); expect_equal(r$network_id, c(1, 2, 3, 1, 2, 3)); expect_equal(unique(r$scenario_id), 5)
  r2 <- run_scenario(d[5, ], nets, nsim = 6L); expect_identical(r, r2)
  h <- run_scenario(d[5, ], nets, nsim = 3L, placement = "hub"); expect_true(all(h$placement == "hub"))
})
test_that("run_block writes, resumes, ignores stale tmp, and works with a PSOCK cluster", {
  d <- make_design(read.csv("../oracle/par_tab_original.csv"), c(0.02, 0.09))[1:3, ]; od <- tempfile()
  nets <- build_networks(1001:1002)
  options(lai.code_dir = normalizePath("../../R"))
  run_block(d, "t", od, nsim = 4L, networks = nets, cores = 2L)
  f <- list.files(file.path(od, "t"), "^scn_.*\\.rds$", full.names = TRUE); expect_length(f, 3)
  mt <- file.mtime(f); file.remove(f[3]); writeLines("partial", sub("\\.rds$", ".rds.tmp", f[3]))
  Sys.sleep(1.1); run_block(d, "t", od, nsim = 4L, networks = nets, cores = 1L)
  expect_equal(file.mtime(f[1:2]), mt[1:2]); expect_true(file.exists(f[3]))
  expect_length(list.files(file.path(od, "t"), "\\.tmp$"), 0)
  all <- collect_block(od, "t"); expect_equal(nrow(all), 12); expect_gte(length(list.files(file.path(od, "t"), "^_meta_.*\\.rds$")), 2)
})
test_that("sim_lai gives identical results for dense and pre-sparsified networks", {
  net <- build_networks(1001)[[1]]; sp <- Matrix::Matrix(net, sparse = TRUE); p <- p_base(); p$tau <- 0.04
  for (j in 1:5) { set.seed(j); lw <- sample_lw(1000L); a <- sim_lai(net, p, lw = lw)
                   set.seed(j); lw <- sample_lw(1000L); b <- sim_lai(sp, p, lw = lw)
                   expect_identical(a, b) }
})
