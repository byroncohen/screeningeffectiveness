# Fast re-implementation of TripleSEIIIRiso2 (Paper 3, Paper3_Main_script_*.R).
# Design goal: SAME model, SAME random-number calls in the SAME order, so that for a
# given set.seed(j) it returns results identical to the original function.
#  - per-person rmultinom() is only called for people with a nonzero count
#    (zero-size draws consume no random numbers in R, so the stream is unchanged)
#  - state is held in plain numeric vectors; only per-day totals are stored
#    (the original grows 17 data frames with cbind() every day)
#  - escalation logic, transition probabilities and flow order are copied verbatim.

fast_sim <- function(CM, tau, epsilonL, thetaL, delta, gamma, piL, thetaG, omegaG, chiG, piG,
                     epsilonIS, gammaIS, epsilonIA, gammaIA, iota, psi, zeta, sigma, mu, nu,
                     isolationdelay, InfTime_share_PS) {
  CM <- unclass(CM)
  N <- nrow(CM)
  CMs <- if (isTRUE(getOption("fast_sparse", TRUE))) Matrix::Matrix(CM, sparse = TRUE) else NULL; NL <- 20; NG <- N - NL
  z <- numeric(N)
  SL <- c(rep(1, NL), rep(0, NG)); SG <- c(rep(0, NL), rep(1, NG))
  ENL <- z; IPL <- z; ISL <- z; ENG <- z; IPG <- z; ISG <- z
  ENISO <- z; IPISO <- z; ISISO <- z; IAL <- z; IAG <- z
  EVISO <- z; LWEVINF <- z; GPEVINF <- z; R <- z
  ENL1 <- sample(1:NL, size = 1); ENL[ENL1] <- 1; SL[ENL1] <- 0
  freq <- thetaL

  comps <- c("SL","SG","ENL","ENG","ENISO","IPL","IPG","IPISO","IAL","IAG","ISL","ISG","ISISO",
             "EVISO","LWEVINF","GPEVINF","R")
  tot <- matrix(0, nrow = 100, ncol = length(comps), dimnames = list(NULL, comps))
  record <- function(t) tot[t, ] <<- c(sum(SL),sum(SG),sum(ENL),sum(ENG),sum(ENISO),sum(IPL),sum(IPG),
                                       sum(IPISO),sum(IAL),sum(IAG),sum(ISL),sum(ISG),sum(ISISO),
                                       sum(EVISO),sum(LWEVINF),sum(GPEVINF),sum(R))
  record(1)

  # multinomial split of a count vector, calling rmultinom only where count > 0 (same order as sapply)
  split4 <- function(cnt, prob) {
    out <- matrix(0, 4, N)
    for (x in which(cnt != 0)) out[, x] <- rmultinom(1, cnt[x], prob = prob)
    out
  }

  t <- 1
  EVISO_prev <- 0   # original checks sum(EVISO[, t-1]) = column t-1, i.e. the PREVIOUS day (one-day lag)
  while (t < 100) {
    sEV <- if (t == 1) 0 else EVISO_prev
    if (t == 1 | sEV == 0) {
      # parameters unchanged
    } else if (sEV > 0 & sEV < 10) {
      thetaL <- 1
    } else {
      chiG <- 1/7; thetaL <- 1
    }
    t <- t + 1

    infw <- (ISL + IPL*psi + ISG + IPG*psi + IAL*zeta + IAG*zeta + IPISO*iota + ISISO*iota)
    Ninfneighbors <- if (is.null(CMs)) CM %*% infw else as.vector(CMs %*% infw)
    if (FALSE) Ninfneighbors <- CM %*% (ISL + IPL*psi + ISG + IPG*psi + IAL*zeta + IAG*zeta + IPISO*iota + ISISO*iota)
    pinfL <- 1 - (1 - tau)^Ninfneighbors
    pinfG <- 1 - (1 - tau)^Ninfneighbors

    newENL <- rbinom(N, SL, pinfL)
    newENG <- rbinom(N, SG, pinfG)

    ENLtoENISO <- 1/(1/(thetaL*sigma*mu) + isolationdelay)
    ENLtoIPL   <- (1 - ENLtoENISO)*epsilonL
    ENLtoIAL   <- (1 - ENLtoENISO)*(1 - epsilonL)*epsilonIA
    ENLstay    <- (1 - ENLtoENISO)*(1 - epsilonL)*(1 - epsilonIA)
    lENL <- split4(ENL, c(ENLstay, ENLtoIPL, ENLtoIAL, ENLtoENISO))
    newIPL <- lENL[2, ]; newIALfromENL <- lENL[3, ]; newENISOfromENL <- lENL[4, ]

    ENGtoENISO <- 1/(1/(thetaG*sigma*mu) + isolationdelay)
    ENGtoIPG   <- (1 - ENGtoENISO)*epsilonL
    ENGtoIAG   <- (1 - ENGtoENISO)*(1 - epsilonL)*epsilonIA
    ENGstay    <- (1 - ENGtoENISO)*(1 - epsilonL)*(1 - epsilonIA)
    lENG <- split4(ENG, c(ENGstay, ENGtoIPG, ENGtoIAG, ENGtoENISO))
    newIPG <- lENG[2, ]; newIAGfromENG <- lENG[3, ]; newENISOfromENG <- lENG[4, ]

    newIPISOfromENISO <- rbinom(N, ENISO, epsilonIS)
    newIPISOfromIPL   <- rbinom(N, IPL, 1/(1/(thetaL*sigma*nu) + isolationdelay))
    newISL            <- rbinom(N, IPL*(1 - newIPISOfromIPL), delta)
    newIPISOfromIPG   <- rbinom(N, IPG, 1/(1/(omegaG*sigma*nu) + isolationdelay))
    newISG            <- rbinom(N, IPG*(1 - newIPISOfromIPG), delta)
    newISISOfromIPISO <- rbinom(N, IPISO, delta)
    newISISOfromISL   <- rbinom(N, ISL, 1/(1/(thetaL*sigma*(1 - piL) + piL) + isolationdelay))
    newRecoveredfromISL <- rbinom(N, ISL*(1 - newISISOfromISL), gamma)
    newISISOfromISG   <- rbinom(N, ISG, 1/(1/(chiG*sigma*(1 - piG) + piG) + isolationdelay))
    newRecoveredfromISG <- rbinom(N, ISG*(1 - newISISOfromISG), gamma)
    newISISOfromIAL   <- rbinom(N, IAL, thetaL*sigma*0.8)
    newRecoveredfromIAL <- rbinom(N, IAL*(1 - newISISOfromIAL), gammaIA)
    newRecoveredfromIAG <- rbinom(N, IAG, gammaIA)
    newRecoveredfromISISO <- rbinom(N, ISISO, gammaIS)

    newIsolatedAll <- newENISOfromENL + newENISOfromENG + newIPISOfromIPL + newIPISOfromIPG +
                      newISISOfromISL + newISISOfromIAL + newISISOfromISG

    nSL <- SL - newENL; nSG <- SG - newENG
    nENL <- ENL + newENL - newIPL - newENISOfromENL - newIALfromENL
    nENG <- ENG + newENG - newIPG - newENISOfromENG - newIAGfromENG
    nENISO <- ENISO + newENISOfromENL + newENISOfromENG - newIPISOfromENISO
    nIPL <- IPL + newIPL - newISL - newIPISOfromIPL
    nIPG <- IPG + newIPG - newISG - newIPISOfromIPG
    nIPISO <- IPISO + newIPISOfromIPL + newIPISOfromIPG + newIPISOfromENISO - newISISOfromIPISO
    nISL <- ISL + newISL - newRecoveredfromISL - newISISOfromISL
    nISG <- ISG + newISG - newRecoveredfromISG - newISISOfromISG
    nIAL <- IAL + newIALfromENL - newRecoveredfromIAL - newISISOfromIAL
    nIAG <- IAG + newIAGfromENG - newRecoveredfromIAG
    nISISO <- ISISO + newISISOfromISL + newISISOfromISG + newISISOfromIAL + newISISOfromIPISO - newRecoveredfromISISO
    EVISO_prev <- sum(EVISO)          # day t-1 total, read at the next loop check
    EVISO <- EVISO + newIsolatedAll
    LWEVINF <- LWEVINF + newENL; GPEVINF <- GPEVINF + newENG
    R <- R + newRecoveredfromISL + newRecoveredfromISG + newRecoveredfromISISO + newRecoveredfromIAL + newRecoveredfromIAG
    SL <- nSL; SG <- nSG; ENL <- nENL; ENG <- nENG; ENISO <- nENISO; IPL <- nIPL; IPG <- nIPG
    IPISO <- nIPISO; ISL <- nISL; ISG <- nISG; IAL <- nIAL; IAG <- nIAG; ISISO <- nISISO
    record(t)
  }
  summarize_tot(tot, freq, sigma, isolationdelay)
}

# Same summary quantities as summary.TripleSEIIIRiso, reported at Time == 100 (the minianalyticdf row)
summarize_tot <- function(tot, freq, sigma, isolationdelay) {
  d <- as.data.frame(tot)
  Ninf_notiso <- d$IPL + d$IPG + d$IAL + d$IAG + d$ISL + d$ISG
  Ninf_iso <- d$IPISO + d$ISISO
  last <- d[100, ]
  out <- data.frame(last, freq = freq, sigma = sigma, isolationdelay = isolationdelay,
    Outbreak100 = as.integer(max(d$R) >= 100), Outbreak50 = as.integer(max(d$R) >= 50),
    Outbreak10 = as.integer(max(d$R) >= 10), Outbreak20 = as.integer(last$R >= 20),
    everinfected = max(d$R),
    peakNinfected = max(d$ENL + d$ENG + d$ENISO + d$IPL + d$IPG + d$IPISO + d$IAL + d$IAG + d$ISL + d$ISG + d$ISISO),
    peakNinfectiousnotiso = max(Ninf_notiso),
    shareinfectedisolated = max(d$EVISO)/max(d$R),
    PTinfectiousnotiso = sum(Ninf_notiso), PTinfectiousiso = sum(Ninf_iso))
  out$PTallinfectious <- out$PTinfectiousiso + out$PTinfectiousnotiso
  out$shareinfectiousPTiso <- out$PTinfectiousiso / out$PTallinfectious
  out
}
