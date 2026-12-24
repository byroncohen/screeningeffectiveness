test_that("legacy mode is seed-for-seed identical to fast_sim (= original TripleSEIIIRiso2)", {
  source("../oracle/fast_sim_legacy.R", local = TRUE)
  pt <- read.csv("../oracle/par_tab_original.csv")
  set.seed(1234); net <- ba_network(1000L, 4L)
  cols <- c("SL","SG","ENL","ENG","ENISO","IPL","IPG","IPISO","IAL","IAG","ISL","ISG","ISISO","EVISO","LWEVINF","GPEVINF","R")
  for (i in c(399, 522, 542, 204, 518, 58)) {
    p <- as.list(pt[i, ]); p$pA <- NA
    for (j in 1:12) {
      set.seed(j); o <- do.call(fast_sim, c(list(CM = net), p[intersect(names(p), names(formals(fast_sim)))]))
      set.seed(j); n <- sim_lai(net, p, lw = 1:20, fixes = fixes_none())
      expect_identical(unlist(o[1, cols]), unlist(n[1, cols]), info = paste(i, j))
      expect_identical(o$PTinfectiousnotiso, n$PT_notiso); expect_identical(o$PTinfectiousiso, n$PT_iso)
      expect_equal(n$IAISO, 0)
    }
  }
})
