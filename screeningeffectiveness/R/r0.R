# Reproduction numbers by generation tracking, and calibration of tau to a target R0 range
# (R0 = index case's secondary infections, no testing or isolation).
#
# Uses the same daily transmission and progression process as sim_lai(fixes_all()) with no
# testing and no isolation: exposed -> (presymptomatic -> symptomatic | asymptomatic) -> recovered.
# Each new case's infector is drawn among its infectious neighbours that day, weighted by their
# infectiousness (with psi = zeta = 1 this is uniform), and generation = infector's + 1.
#
# Used for Methods "Transmissibility and R0", Supplementary Table S1 and Figure S1.

# One outbreak, followed until every case in generations 0 to `gens` has recovered.
#   CM  contact network (N x N 0/1 matrix); p  parameters (tau, epsilonL, pA, delta, gamma, ...)
#   lw  lab-worker nodes; the index case is one of them
# Returns one row per generation g = 0..gens: number of cases and their mean number of
# secondary infections. Generation 0 is the index case, so its mean_secondary is R0 for this run.
r0_generations <- function(CM, p, lw, gens = 3L, t_max = 365L) {
  CM <- unclass(CM); N <- nrow(CM)
  CMs <- Matrix::Matrix(CM, sparse = TRUE)
  st <- rep("S", N)                       # S, E, P, A, Y (symptomatic), R
  gen <- rep(NA_integer_, N); sec <- integer(N)   # generation of each case; secondary infections it caused
  idx <- lw[sample(seq_along(lw), size = 1)]
  st[idx] <- "E"; gen[idx] <- 0L
  # Stop once everyone infected in generations 0..gens has recovered (their counts are final).
  done <- function() { k <- which(!is.na(gen) & gen <= gens); all(st[k] == "R") }
  t <- 1L
  while (t < t_max && !done()) {
    t <- t + 1L
    # Infection, as in equation (1), with no isolation.
    infw <- (st == "P") * p$psi + (st == "Y") + (st == "A") * p$zeta
    Ninf <- as.vector(CMs %*% infw)
    pinf <- 1 - (1 - p$tau)^Ninf
    newinf <- which(st == "S" & runif(N) < pinf)
    for (i in newinf) {                   # assign infector among infectious neighbours
      nb <- which(CM[i, ] > 0 & infw > 0)
      w <- infw[nb]
      inf_by <- if (length(nb) == 1L) nb else sample(nb, 1L, prob = w)
      sec[inf_by] <- sec[inf_by] + 1L
      gen[i] <- gen[inf_by] + 1L
    }
    # progression (from start-of-day states)
    # E -> A (prob epsilonL * pA) or P (epsilonL * (1 - pA)); P -> Y (delta); Y -> R (gamma); A -> R (gammaIA)
    E <- which(st == "E"); P <- which(st == "P"); Y <- which(st == "Y"); A <- which(st == "A")
    exitE <- E[runif(length(E)) < p$epsilonL]
    toA <- exitE[runif(length(exitE)) < p$pA]
    toP <- setdiff(exitE, toA)
    PtoY <- P[runif(length(P)) < p$delta]
    YtoR <- Y[runif(length(Y)) < p$gamma]
    AtoR <- A[runif(length(A)) < p$gammaIA]
    st[toA] <- "A"; st[toP] <- "P"; st[PtoY] <- "Y"; st[YtoR] <- "R"; st[AtoR] <- "R"
    st[newinf] <- "E"
  }
  out <- lapply(0:gens, function(g) {
    k <- which(!is.na(gen) & gen == g)
    data.frame(gen = g, n_cases = length(k),
               mean_secondary = if (length(k)) mean(sec[k]) else NA_real_)
  })
  do.call(rbind, out)
}

# For each tau on tau_grid, simulate n_index outbreaks (seed j, network ((j-1) mod K) + 1) and
# estimate R0 = mean secondary infections of the index case (R_index, with its standard error),
# and, for reference, the mean over generations 1-3 (R_gen13). Then find the tau values whose
# R0 equals each target (1.2 and 4), which set the design's tau range.
# Returns list(table = one row per tau, tau_range = c(tau for R0 1.2, tau for R0 4),
#              R_of_tau = smooth increasing function tau -> R0).
calibrate_tau <- function(networks, p, tau_grid, n_index = 200L, target = c(1.2, 4), cores = 1L, gens = 3L) {
  N <- nrow(networks[[1]])
  one_tau <- function(tau) {
    pp <- p; pp$tau <- tau
    g <- do.call(rbind, lapply(seq_len(n_index), function(j) {
      set.seed(j)
      net <- networks[[((j - 1L) %% length(networks)) + 1L]]
      r <- r0_generations(net, pp, lw = sample_lw(N), gens = gens)
      r$sum_secondary <- ifelse(r$n_cases > 0, r$mean_secondary * r$n_cases, 0)
      r
    }))
    g0 <- g[g$gen == 0, ]; g13 <- g[g$gen %in% 1:3, ]   # R_gen13 is NA when gens = 0
    row <- data.frame(tau = tau, R_index = mean(g0$mean_secondary),
               R_index_se = stats::sd(g0$mean_secondary) / sqrt(nrow(g0)),
               R_gen13 = if (nrow(g13)) sum(g13$sum_secondary) / max(1, sum(g13$n_cases)) else NA_real_,
               n = sum(g13$n_cases))
    # Per-generation means, so the pooled R_gen13 above can be read by generation. The pooled
    # value is case-weighted, and because case counts grow geometrically the later generations
    # carry most of its weight, so the breakdown is what shows amplification and depletion.
    gens_tab <- do.call(rbind, lapply(sort(unique(g$gen)), function(gg) {
      s <- g[g$gen == gg, ]; nn <- sum(s$n_cases)
      data.frame(tau = tau, gen = gg, n_cases = nn, cases_per_outbreak = nn / n_index,
                 mean_secondary = if (nn > 0) sum(s$sum_secondary) / nn else NA_real_)
    }))
    list(row = row, gens = gens_tab)
  }
  res <- if (cores > 1L) parallel::mclapply(tau_grid, one_tau, mc.cores = cores)
         else lapply(tau_grid, one_tau)
  tab <- do.call(rbind, lapply(res, `[[`, "row"))
  gen_tab <- do.call(rbind, lapply(res, `[[`, "gens"))
  # Calibrate on the index case's secondary count (R_index): monotone in tau, unaffected by
  # susceptible depletion. R_gen13 falls at high tau in a 1,000-node network (well-connected
  # nodes are infected by generation 3), so it is reported but not inverted.
  # Smooth the estimates into an increasing curve: isotonic regression, then a monotone spline.
  Rfit <- stats::isoreg(tab$tau, tab$R_index)$yf          # guard against Monte Carlo wiggles
  f <- stats::splinefun(tab$tau, Rfit, method = "monoH.FC")
  # inv(R): the tau at which the curve equals R (NA if R is outside the simulated range).
  inv <- function(R) {
    if (R < min(Rfit) || R > max(Rfit)) return(NA_real_)
    stats::uniroot(function(x) f(x) - R, range(tab$tau))$root
  }
  list(table = tab, gen_table = gen_tab, tau_range = vapply(target, inv, numeric(1)), R_of_tau = f)
}
