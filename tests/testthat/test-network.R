test_that("ba_network matches original BarabasiAlbert for the seed-1234 network", {
  ex <- parse("../oracle/orig_script2.R")
  for (e in ex) if (is.call(e) && deparse(e[[1]]) %in% c("=","<-") && identical(deparse(e[[2]]), "BarabasiAlbert")) eval(e)
  set.seed(1234); a <- unclass(BarabasiAlbert(1000, 4))
  set.seed(1234); b <- ba_network(1000L, 4L)
  expect_identical(unname(a + 0), unname(b + 0))
})
test_that("build_networks is reproducible, symmetric, mean degree ~8", {
  n1 <- build_networks(1001:1002); n2 <- build_networks(1001:1002)
  expect_identical(n1, n2)
  for (m in n1) { expect_true(isSymmetric(unname(m))); expect_equal(mean(rowSums(m)), 7.982, tolerance = 1e-3) }
  expect_false(identical(n1[[1]], n1[[2]]))
})
test_that("random lab workers have population-average degree", {
  net <- build_networks(1001)[[1]]; deg <- rowSums(net); set.seed(7)
  lw_mean <- mean(replicate(500, mean(deg[sample_lw(1000L)])))
  expect_lt(abs(lw_mean - mean(deg)), 0.5)
  set.seed(3); x <- sample_lw(1000L); expect_length(unique(x), 20); expect_true(all(x %in% 1:1000))
})
