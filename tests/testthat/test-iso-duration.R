# Isolation must not change total infectious time: natural history is drawn first, isolation
# only moves people into the isolated copy of the state they end the day in (review Important #1).
test_that("total infectious time is 11.3 d with heavy isolation (within 0.3 d, n = 8000)", {
  ring <- function(N) { m <- matrix(0L, N, N); for (i in 1:N) { m[i, i %% N + 1] <- 1L; m[i %% N + 1, i] <- 1L }; m }
  net <- Matrix::Matrix(ring(25), sparse = TRUE); p <- p_base(); p$tau <- 0; p$thetaL <- 1; p$piL <- 0.5
  for (pa in c(0, 1)) { p$pA <- pa
    it <- mean(vapply(1:8000, function(j) { set.seed(j); s <- sim_lai(net, p, fixes = fixes_all()); s$PT_notiso + s$PT_iso }, numeric(1)))
    expect_lt(abs(it - 11.3), 0.3, label = paste0("mean infectious days (pA=", pa, ") = ", round(it, 3))) }
})
