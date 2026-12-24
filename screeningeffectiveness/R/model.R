# LAI screening model: individual-level discrete-time SEIR on a contact network.
#
# sim_lai() starts from fast_sim(), the validated fast re-implementation of the original
# TripleSEIIIRiso2 (Paper3_Main_script_*.R). Each correction in the revision design (§5) has
# its own switch in `fixes`. With fixes_none() and lw = 1:20 the function makes exactly the
# same random-number calls in the same order as the original, so results are identical
# seed for seed (tests/testthat/test-model-legacy.R).
#
# HOW TO READ THIS FILE
# One call of sim_lai() is one simulation run: 1,000 people on one contact network, one
# laboratory worker infected on day 1, followed for t_max = 100 days. Each loop iteration is one
# day and follows the daily order in the Methods ("Testing, isolation and escalation"):
#   (1) escalation: lab testing becomes daily once a positive has been confirmed;
#   (2) new infections from equation (1), using start-of-day states;
#   (3) natural-history transitions for every infected person, isolated or not;
#   (4) isolation of people who were not isolated, by self-isolation or a positive test;
#   (5) confirmed positives are counted (they drive step 1 on later days).
#
# NAMING KEY for the compartment vectors. Each is a vector of length N (one entry per person,
# 0 or 1), so e.g. ISL[i] == 1 means person i is a symptomatic, non-isolated lab worker.
#   First letters (health state):  S  susceptible          EN  exposed (infected, not yet infectious)
#                                  IP infectious, presymptomatic   IS  infectious, symptomatic
#                                  IA infectious, asymptomatic     R   recovered
#   Last letters (group):          L  laboratory worker    G   community member ("general population")
#                                  ISO isolated (lab workers and community members together)
#   Cumulative counters:           EVISO   isolation events so far ("ever isolated")
#                                  LWEVINF lab workers infected so far (the index case not counted)
#                                  GPEVINF community members infected so far
# Flow variables are named new<TO>from<FROM>, e.g. newIPISOfromIPL = presymptomatic lab workers
# isolated today, who stay presymptomatic but now in isolation.
#
# PARAMETER KEY (p is one row of the scenario design; values in R/design.R and Table 1):
#   tau      per-contact daily transmission probability (equation 1)
#   epsilonL daily probability that an exposed person becomes infectious (0.19)
#   pA       asymptomatic share: probability of becoming asymptomatic on becoming infectious
#   delta    daily probability presymptomatic -> symptomatic, 1/(11.3 s)
#   gamma    daily recovery probability when symptomatic, 1/(11.3 (1 - s))
#   gammaIA  daily recovery probability when asymptomatic, 1/11.3
#   thetaL   daily probability that a lab worker is tested, f/7 for f tests per week
#   sigma    peak test sensitivity (0.75), reached in the symptomatic stage
#   mu, nu   test-sensitivity multipliers in the exposed (0.15) and presymptomatic (0.48)
#            stages; the asymptomatic multiplier 0.8 is written directly in the code
#   isolationdelay  mean delay d from a positive test to isolation (1 day)
#   piL, piG daily self-isolation probability of symptomatic lab workers / community members
#   chiG     daily probability that a symptomatic community member is tested clinically
#   thetaG, omegaG  routine testing of exposed / presymptomatic community members: 0 (none)
#   iota     relative infectiousness of isolated people (0.2)
#   psi, zeta relative infectiousness of presymptomatic / asymptomatic people (both 1)
#   epsilonIS, gammaIS, epsilonIA  used only by the uncorrected (legacy) code paths
#
# A test-driven isolation uses equation (2) of the Methods: daily probability
#   q = 1 / (1/(thetaL * sigma * m) + isolationdelay)
# i.e. the mean time to a positive test, 1/(thetaL*sigma*m), plus the delay, turned back into a
# daily probability. This expression appears below once for each stage, with m = mu, nu, 0.8 or 1.

# The six corrections, each with its own switch. fixes_none() is the original model;
# fixes_all() is the revised model used for every result in the paper.
#   trigger      "legacy": escalation counted every isolation (self-isolations too);
#                "confirmed": it counts only confirmed positive tests.
#   lag          TRUE: escalation read the previous day's count (a one-day lag on top of the
#                usual next-day start); FALSE: testing becomes daily the day after a positive.
#   self_iso     "combined": self-isolation and test isolation of symptomatic people were one
#                merged probability that also waited for the test delay; "separate": they are
#                drawn one after the other, and self-isolation has no delay.
#   latent_split FALSE: exposed people left by two competing exits (epsilonL and epsilonIA);
#                TRUE: one exit at epsilonL, then asymptomatic with probability pA. Fix (a).
#   asym_delay   TRUE: test isolation of asymptomatic people also has the isolation delay. Fix (b).
#   iso_history  TRUE: natural history first, then isolation, so isolation never changes how long
#                anyone is infectious; adds the isolated-asymptomatic state IAISO. Fix (c).
fixes_none <- function() list(trigger = "legacy", lag = TRUE, self_iso = "combined",
                              latent_split = FALSE, asym_delay = FALSE, iso_history = FALSE)
fixes_all  <- function() list(trigger = "confirmed", lag = FALSE, self_iso = "separate",
                              latent_split = TRUE, asym_delay = TRUE, iso_history = TRUE)

# Compartment names, in the column order of the daily totals matrix `tot`.
COMPS <- c("SL","SG","ENL","ENG","ENISO","IPL","IPG","IPISO","IAL","IAG","ISL","ISG","ISISO",
           "IAISO","EVISO","LWEVINF","GPEVINF","R")
# Groups of compartments used by summarize_run():
INFECTED <- c("ENL","ENG","ENISO","IPL","IPG","IPISO","IAL","IAG","ISL","ISG","ISISO","IAISO")  # infected, any stage
INF_NOTISO <- c("IPL","IPG","IAL","IAG","ISL","ISG")   # infectious and not isolated
INF_ISO <- c("IPISO","ISISO","IAISO")                  # infectious and isolated

# One simulation run.
#   CM     contact network: N x N 0/1 matrix, CM[i, j] = 1 if i and j are contacts (c_ij in eq. 1)
#   p      parameter list (one scenario; see PARAMETER KEY above)
#   lw     row numbers of the 20 laboratory workers in CM (drawn at random by run_scenario())
#   fixes  which corrections to apply (fixes_all() for the paper)
#   t_max  number of days, counting day 1 (the starting state)
#   daily  TRUE also returns the day-by-day totals (used by tests and checks)
# Returns a one-row data frame of outcomes (see summarize_run() below).
sim_lai <- function(CM, p, lw = 1:20, fixes = fixes_all(), t_max = 100L, daily = FALSE) {
  # ---- Setup: network, parameters, starting state ----
  # Accept a dense 0/1 matrix or a pre-built sparse Matrix (identical results; saves conversion time)
  CMs <- if (inherits(CM, "sparseMatrix")) CM else Matrix::Matrix(unclass(CM), sparse = TRUE)
  N <- nrow(CMs)
  # Copy each parameter into a local variable with the same name (see PARAMETER KEY).
  tau <- p$tau; epsilonL <- p$epsilonL; thetaL <- p$thetaL; delta <- p$delta; gamma <- p$gamma
  piL <- p$piL; thetaG <- p$thetaG; omegaG <- p$omegaG; chiG <- p$chiG; piG <- p$piG
  epsilonIS <- p$epsilonIS; gammaIS <- p$gammaIS; epsilonIA <- p$epsilonIA; gammaIA <- p$gammaIA
  iota <- p$iota; psi <- p$psi; zeta <- p$zeta; sigma <- p$sigma; mu <- p$mu; nu <- p$nu
  isolationdelay <- p$isolationdelay
  pA <- p$pA
  confirmed <- identical(fixes$trigger, "confirmed")
  separate <- identical(fixes$self_iso, "separate")

  # Everyone starts susceptible: lab workers in SL, everyone else in SG. All other states empty.
  z <- numeric(N)
  SL <- z; SL[lw] <- 1
  SG <- 1 - SL
  ENL <- z; IPL <- z; ISL <- z; ENG <- z; IPG <- z; ISG <- z
  ENISO <- z; IPISO <- z; ISISO <- z; IAISO <- z; IAL <- z; IAG <- z
  EVISO <- z; LWEVINF <- z; GPEVINF <- z; R <- z
  # The index case (the LAI): one lab worker, chosen at random, starts exposed.
  idx <- lw[sample(seq_along(lw), size = 1)]          # same draw as original sample(1:NL, 1)
  ENL[idx] <- 1; SL[idx] <- 0
  index_degree <- sum(CMs[idx, ])                      # the index case's number of contacts

  # Daily records: totals per compartment (one row per day), cumulative confirmed positives,
  # and the lab testing probability and community clinical-testing probability in force.
  tot <- matrix(0, nrow = t_max, ncol = length(COMPS), dimnames = list(NULL, COMPS))
  cum_pos_t <- numeric(t_max); thetaL_t <- numeric(t_max); chiG_t <- numeric(t_max)
  # record(t) stores the number of people in each compartment on day t.
  record <- function(t) tot[t, ] <<- c(sum(SL),sum(SG),sum(ENL),sum(ENG),sum(ENISO),sum(IPL),sum(IPG),
                                       sum(IPISO),sum(IAL),sum(IAG),sum(ISL),sum(ISG),sum(ISISO),
                                       sum(IAISO),sum(EVISO),sum(LWEVINF),sum(GPEVINF),sum(R))
  record(1); thetaL_t[1] <- thetaL; chiG_t[1] <- chiG

  # multinomial split, calling rmultinom only where count > 0 (keeps the original RNG stream)
  # (used only by the legacy ordering: splits each person in `cnt` into one of 4 outcomes
  # with probabilities `prob`; returns a 4 x N matrix of 0/1)
  split4 <- function(cnt, prob) {
    out <- matrix(0, 4, N)
    for (x in which(cnt != 0)) out[, x] <- rmultinom(1, cnt[x], prob = prob)
    out
  }

  count <- 0; count_prev <- 0     # escalation trigger count (legacy: sum(EVISO))
  t <- 1
  # ---- Daily loop: each pass simulates the next day, t = 2, ..., t_max ----
  while (t < t_max) {
    # ---- Step (1) escalation check (legacy: previous day's count -> one-day lag) ----
    # sEV = the trigger count through yesterday (with lag = TRUE: through the day before): confirmed
    # positives in the revised model, isolation events in the legacy one.
    # 0 positives: no change. 1-9: every lab worker is tested daily (thetaL = 1).
    # 10 or more: also weekly clinical testing of symptomatic community members (chiG = 1/7).
    # The count never falls, so once raised these probabilities stay raised.
    sEV <- if (t == 1) 0 else if (isTRUE(fixes$lag)) count_prev else count
    if (t == 1 | sEV == 0) {
    } else if (sEV > 0 & sEV < 10) {
      thetaL <- 1
    } else {
      chiG <- 1/7; thetaL <- 1
    }
    t <- t + 1
    thetaL_t[t] <- thetaL; chiG_t[t] <- chiG

    # ---- Step (2) new infections, equation (1) ----
    # infw[j] = w_j, person j's infectiousness weight: 1 if infectious and not isolated (psi and
    # zeta are 1), iota = 0.2 if infectious and isolated, 0 otherwise (susceptible, exposed,
    # recovered). Ninfneighbors[i] = n_i = sum over contacts j of c_ij * w_j.
    infw <- (ISL + IPL*psi + ISG + IPG*psi + IAL*zeta + IAG*zeta + IPISO*iota + ISISO*iota + IAISO*iota)
    Ninfneighbors <- as.vector(CMs %*% infw)
    # lambda_i = 1 - (1 - tau)^n_i: the person escapes each (weighted) infectious contact with
    # probability 1 - tau.
    # (Lab workers and community members have the same formula; two names kept from the original.)
    pinfL <- 1 - (1 - tau)^Ninfneighbors
    pinfG <- 1 - (1 - tau)^Ninfneighbors

    # Draw today's new infections among susceptible lab workers and community members (0/1 each).
    # They enter the exposed state at the end of the day (state update below).
    newENL <- rbinom(N, SL, pinfL)
    newENG <- rbinom(N, SG, pinfG)

    # ---- Steps (3) and (4): progression, recovery and isolation ----
    # Flows that exist only in the history-first ordering (zero otherwise)
    newIPISOfromENL <- z; newIAISOfromENL <- z; newIPISOfromENG <- z; newIAISOfromENG <- z
    newISISOfromIPL <- z; newISISOfromIPG <- z
    if (isTRUE(fixes$iso_history)) {
      # ===== Revised ordering, used for the paper (fixes_all()) =====
      # FIX (c), natural history first: everyone progresses/recovers with the same daily
      # probabilities whether or not they are isolated that day; an independent isolation draw
      # (test or self) then moves a person into the isolated copy of the state they END the day
      # in. Isolation therefore never lengthens or shortens anyone's infectious period.
      # (Compartments are individual-level 0/1 vectors, so products route each person.)
      # For example, newIPL <- xL$toP * (1 - isoEL) is 1 only for a person who became
      # presymptomatic today AND was not isolated today.

      # Progression out of the exposed state. Returns, for each person, whether they stay
      # exposed (stay), become presymptomatic (toP) or become asymptomatic (toA) today.
      exposed_split <- function(E) {
        if (isTRUE(fixes$latent_split)) {
          # Fix (a): leave the exposed state with probability epsilonL; then asymptomatic with
          # probability pA, otherwise presymptomatic.
          ex <- rbinom(N, E, epsilonL); toA <- rbinom(N, ex, pA); toP <- ex - toA
        } else {
          # Original: presymptomatic with probability epsilonL, else asymptomatic with epsilonIA.
          toP <- rbinom(N, E, epsilonL); toA <- rbinom(N, E - toP, epsilonIA)
        }
        list(stay = E - toP - toA, toP = toP, toA = toA)
      }
      # Exposed lab workers: progression, then an independent test-isolation draw at the
      # exposed-stage sensitivity (m = mu, equation 2). Each person goes to the isolated copy of
      # the state they reached (ENISO, IPISO or IAISO) if isolated, otherwise stays non-isolated.
      xL <- exposed_split(ENL); isoEL <- rbinom(N, ENL, 1/(1/(thetaL*sigma*mu) + isolationdelay))
      newIPL <- xL$toP * (1 - isoEL); newIALfromENL <- xL$toA * (1 - isoEL)
      newENISOfromENL <- xL$stay * isoEL; newIPISOfromENL <- xL$toP * isoEL; newIAISOfromENL <- xL$toA * isoEL
      # Exposed community members: same steps. thetaG = 0 (no routine testing in the community),
      # so the isolation probability is 0 and isoEG is always 0.
      xG <- exposed_split(ENG); isoEG <- rbinom(N, ENG, 1/(1/(thetaG*sigma*mu) + isolationdelay))
      newIPG <- xG$toP * (1 - isoEG); newIAGfromENG <- xG$toA * (1 - isoEG)
      newENISOfromENG <- xG$stay * isoEG; newIPISOfromENG <- xG$toP * isoEG; newIAISOfromENG <- xG$toA * isoEG

      # Isolated exposed people progress exactly as non-isolated ones do (epsilonL, then pA).
      exitENISO <- rbinom(N, ENISO, epsilonL)
      newIAISOfromENISO <- rbinom(N, exitENISO, pA)
      newIPISOfromENISO <- exitENISO - newIAISOfromENISO

      # Presymptomatic lab workers: symptom onset with probability delta (toSL), then an independent
      # test-isolation draw at the presymptomatic sensitivity (m = nu). Isolated people go to ISISO
      # if they became symptomatic today, otherwise to IPISO.
      toSL <- rbinom(N, IPL, delta); isoPL <- rbinom(N, IPL, 1/(1/(thetaL*sigma*nu) + isolationdelay))
      newISL <- toSL * (1 - isoPL); newISISOfromIPL <- toSL * isoPL; newIPISOfromIPL <- (IPL - toSL) * isoPL
      # Presymptomatic community members: same; omegaG = 0, so never isolated at this stage.
      toSG <- rbinom(N, IPG, delta); isoPG <- rbinom(N, IPG, 1/(1/(omegaG*sigma*nu) + isolationdelay))
      newISG <- toSG * (1 - isoPG); newISISOfromIPG <- toSG * isoPG; newIPISOfromIPG <- (IPG - toSG) * isoPG
      # Isolated presymptomatic people develop symptoms at the same rate.
      newISISOfromIPISO <- rbinom(N, IPISO, delta)

      # Symptomatic people: recovery first (gamma). remL / remG = those still symptomatic, who
      # can then be isolated.
      newRecoveredfromISL <- rbinom(N, ISL, gamma); remL <- ISL - newRecoveredfromISL
      newRecoveredfromISG <- rbinom(N, ISG, gamma); remG <- ISG - newRecoveredfromISG
      if (separate) {
        # Lab workers: self-isolate with probability piL (no delay); if not, isolated by a positive
        # test (m = 1). Community members: self-isolate with piG; if not, a clinical test (chiG).
        selfISL <- rbinom(N, remL, piL); testISL <- rbinom(N, remL - selfISL, 1/(1/(thetaL*sigma) + isolationdelay))
        newISISOfromISL <- selfISL + testISL
        selfISG <- rbinom(N, remG, piG); testISG <- rbinom(N, remG - selfISG, 1/(1/(chiG*sigma) + isolationdelay))
        newISISOfromISG <- selfISG + testISG
      } else {
        # Original: self-isolation and testing merged into one probability, with the test delay.
        newISISOfromISL <- rbinom(N, remL, 1/(1/(thetaL*sigma*(1 - piL) + piL) + isolationdelay))
        newISISOfromISG <- rbinom(N, remG, 1/(1/(chiG*sigma*(1 - piG) + piG) + isolationdelay))
      }
      # FIX (b): asymptomatic test route with the isolation delay
      # Asymptomatic lab workers: recovery first (gammaIA); those still infectious may be isolated
      # by a positive test (m = 0.8) into IAISO. They have no symptoms, so no self-isolation.
      pIALtest <- if (isTRUE(fixes$asym_delay)) 1/(1/(thetaL*sigma*0.8) + isolationdelay) else thetaL*sigma*0.8
      newRecoveredfromIAL <- rbinom(N, IAL, gammaIA)
      newIAISOfromIAL <- rbinom(N, IAL - newRecoveredfromIAL, pIALtest); newISISOfromIAL <- z
      # Asymptomatic community members are never tested or isolated; they only recover.
      newRecoveredfromIAG <- rbinom(N, IAG, gammaIA)
      # Isolated people recover at the same rates as non-isolated ones (gamma, gammaIA).
      newRecoveredfromISISO <- rbinom(N, ISISO, gamma)
      newRecoveredfromIAISO <- rbinom(N, IAISO, gammaIA)
    } else {
      # ===== Original ordering (fixes_none() and the legacy tests) =====
      # Isolation competes with progression: an isolated person does not progress that day, and
      # isolated people follow their own rates (epsilonIS, gammaIS), so isolation changed how long
      # people were infectious. Kept only to reproduce the original code exactly.
      # Exposed lab workers: one 4-way draw: stay, -> IPL, -> IAL, or -> ENISO (isolated).
      ENLtoENISO <- 1/(1/(thetaL*sigma*mu) + isolationdelay)
      if (isTRUE(fixes$latent_split)) {
        # FIX (a): one exit rate from exposed (epsilonL); asymptomatic with probability pA
        ENLtoIPL <- (1 - ENLtoENISO)*epsilonL*(1 - pA)
        ENLtoIAL <- (1 - ENLtoENISO)*epsilonL*pA
        ENLstay  <- (1 - ENLtoENISO)*(1 - epsilonL)
      } else {
        ENLtoIPL   <- (1 - ENLtoENISO)*epsilonL
        ENLtoIAL   <- (1 - ENLtoENISO)*(1 - epsilonL)*epsilonIA
        ENLstay    <- (1 - ENLtoENISO)*(1 - epsilonL)*(1 - epsilonIA)
      }
      lENL <- split4(ENL, c(ENLstay, ENLtoIPL, ENLtoIAL, ENLtoENISO))
      newIPL <- lENL[2, ]; newIALfromENL <- lENL[3, ]; newENISOfromENL <- lENL[4, ]

      # Exposed community members: the same 4-way draw (thetaG = 0, so no isolation).
      ENGtoENISO <- 1/(1/(thetaG*sigma*mu) + isolationdelay)
      if (isTRUE(fixes$latent_split)) {
        ENGtoIPG <- (1 - ENGtoENISO)*epsilonL*(1 - pA)
        ENGtoIAG <- (1 - ENGtoENISO)*epsilonL*pA
        ENGstay  <- (1 - ENGtoENISO)*(1 - epsilonL)
      } else {
        ENGtoIPG   <- (1 - ENGtoENISO)*epsilonL
        ENGtoIAG   <- (1 - ENGtoENISO)*(1 - epsilonL)*epsilonIA
        ENGstay    <- (1 - ENGtoENISO)*(1 - epsilonL)*(1 - epsilonIA)
      }
      lENG <- split4(ENG, c(ENGstay, ENGtoIPG, ENGtoIAG, ENGtoENISO))
      newIPG <- lENG[2, ]; newIAGfromENG <- lENG[3, ]; newENISOfromENG <- lENG[4, ]

      # Isolated exposed -> isolated presymptomatic only (rate epsilonIS; no isolated-asymptomatic state).
      newIPISOfromENISO <- rbinom(N, ENISO, epsilonIS)
      newIAISOfromENISO <- z
      # Presymptomatic: isolation is drawn first; only those not isolated can develop symptoms.
      newIPISOfromIPL   <- rbinom(N, IPL, 1/(1/(thetaL*sigma*nu) + isolationdelay))
      newISL            <- rbinom(N, IPL*(1 - newIPISOfromIPL), delta)
      newIPISOfromIPG   <- rbinom(N, IPG, 1/(1/(omegaG*sigma*nu) + isolationdelay))
      newISG            <- rbinom(N, IPG*(1 - newIPISOfromIPG), delta)
      newISISOfromIPISO <- rbinom(N, IPISO, delta)
      # Symptomatic: isolation first, then recovery among those not isolated.
      if (separate) {
        # Separate competing flows: self-isolation first (no test-result delay),
        # then test-driven isolation among the rest, then recovery among the rest.
        selfISL <- rbinom(N, ISL, piL)
        testISL <- rbinom(N, ISL - selfISL, 1/(1/(thetaL*sigma) + isolationdelay))
        newISISOfromISL <- selfISL + testISL
        newRecoveredfromISL <- rbinom(N, ISL - newISISOfromISL, gamma)
        selfISG <- rbinom(N, ISG, piG)
        testISG <- rbinom(N, ISG - selfISG, 1/(1/(chiG*sigma) + isolationdelay))
        newISISOfromISG <- selfISG + testISG
        newRecoveredfromISG <- rbinom(N, ISG - newISISOfromISG, gamma)
      } else {
        newISISOfromISL   <- rbinom(N, ISL, 1/(1/(thetaL*sigma*(1 - piL) + piL) + isolationdelay))
        newRecoveredfromISL <- rbinom(N, ISL*(1 - newISISOfromISL), gamma)
        newISISOfromISG   <- rbinom(N, ISG, 1/(1/(chiG*sigma*(1 - piG) + piG) + isolationdelay))
        newRecoveredfromISG <- rbinom(N, ISG*(1 - newISISOfromISG), gamma)
      }
      # FIX (b): asymptomatic test route gets the same isolation delay as every other route
      # (in the original ordering, detected asymptomatic lab workers went to ISISO)
      pIALtest <- if (isTRUE(fixes$asym_delay)) 1/(1/(thetaL*sigma*0.8) + isolationdelay) else thetaL*sigma*0.8
      newISISOfromIAL   <- rbinom(N, IAL, pIALtest)
      newRecoveredfromIAL <- rbinom(N, IAL*(1 - newISISOfromIAL), gammaIA)
      newRecoveredfromIAG <- rbinom(N, IAG, gammaIA)
      newRecoveredfromISISO <- rbinom(N, ISISO, gammaIS)    # isolated symptomatic recover at gammaIS
      newRecoveredfromIAISO <- z; newIAISOfromIAL <- z
    }
    # ---- Step (5) count today's confirmed positives (revised trigger only) ----
    if (confirmed) {
      # Escalation trigger = confirmed positives: test-driven isolations + community clinical
      # positives + lab-worker self-isolators confirmed by a test (sensitivity sigma).
      if (!separate) {   # attribute combined isolations to test vs self by rate share
        aL <- thetaL*sigma*(1 - piL); aG <- chiG*sigma*(1 - piG)
        testISL <- rbinom(N, newISISOfromISL, if (aL + piL > 0) aL/(aL + piL) else 0)
        selfISL <- newISISOfromISL - testISL
        testISG <- rbinom(N, newISISOfromISG, if (aG + piG > 0) aG/(aG + piG) else 0)
      }
      # Lab workers isolated by a routine test at any stage (exposed, presymptomatic, symptomatic,
      # asymptomatic), community members isolated after a clinical test (testISG; the exposed and
      # presymptomatic community routes are always 0), and each self-isolating lab worker
      # confirmed by an occupational-health test with probability sigma.
      newPos <- sum(newENISOfromENL) + sum(newIPISOfromENL) + sum(newIAISOfromENL) +
                sum(newIPISOfromIPL) + sum(newISISOfromIPL) + sum(newISISOfromIAL) + sum(newIAISOfromIAL) +
                sum(testISL) + sum(newENISOfromENG) + sum(newIPISOfromENG) + sum(newIAISOfromENG) +
                sum(newIPISOfromIPG) + sum(newISISOfromIPG) + sum(testISG) +
                rbinom(1, sum(selfISL), sigma)
    }

    # Every isolation event today, per person (self-isolation included). The legacy trigger
    # counted the running total of these (EVISO).
    newIsolatedAll <- newENISOfromENL + newENISOfromENG + newIPISOfromIPL + newIPISOfromIPG +
                      newISISOfromISL + newISISOfromIAL + newISISOfromISG + newIAISOfromIAL +
                      newIPISOfromENL + newIAISOfromENL + newIPISOfromENG + newIAISOfromENG +
                      newISISOfromIPL + newISISOfromIPG

    # ---- End of day: update every compartment from the start-of-day state ----
    # New value = old value + flows in - flows out. All flows above were drawn from the
    # start-of-day states, so the order of these lines does not matter.
    nSL <- SL - newENL; nSG <- SG - newENG
    nENL <- ENL + newENL - newIPL - newENISOfromENL - newIALfromENL - newIPISOfromENL - newIAISOfromENL
    nENG <- ENG + newENG - newIPG - newENISOfromENG - newIAGfromENG - newIPISOfromENG - newIAISOfromENG
    nENISO <- ENISO + newENISOfromENL + newENISOfromENG - newIPISOfromENISO - newIAISOfromENISO
    nIPL <- IPL + newIPL - newISL - newIPISOfromIPL - newISISOfromIPL
    nIPG <- IPG + newIPG - newISG - newIPISOfromIPG - newISISOfromIPG
    nIPISO <- IPISO + newIPISOfromIPL + newIPISOfromIPG + newIPISOfromENISO + newIPISOfromENL + newIPISOfromENG - newISISOfromIPISO
    nISL <- ISL + newISL - newRecoveredfromISL - newISISOfromISL
    nISG <- ISG + newISG - newRecoveredfromISG - newISISOfromISG
    nIAL <- IAL + newIALfromENL - newRecoveredfromIAL - newISISOfromIAL - newIAISOfromIAL
    nIAG <- IAG + newIAGfromENG - newRecoveredfromIAG
    nISISO <- ISISO + newISISOfromISL + newISISOfromISG + newISISOfromIAL + newISISOfromIPISO + newISISOfromIPL +
              newISISOfromIPG - newRecoveredfromISISO
    nIAISO <- IAISO + newIAISOfromENISO + newIAISOfromIAL + newIAISOfromENL + newIAISOfromENG - newRecoveredfromIAISO
    # Cumulative counters (never decrease).
    EVISO <- EVISO + newIsolatedAll
    LWEVINF <- LWEVINF + newENL; GPEVINF <- GPEVINF + newENG
    R <- R + newRecoveredfromISL + newRecoveredfromISG + newRecoveredfromISISO + newRecoveredfromIAL + newRecoveredfromIAG +
         newRecoveredfromIAISO
    SL <- nSL; SG <- nSG; ENL <- nENL; ENG <- nENG; ENISO <- nENISO; IPL <- nIPL; IPG <- nIPG
    IPISO <- nIPISO; ISL <- nISL; ISG <- nISG; IAL <- nIAL; IAG <- nIAG; ISISO <- nISISO; IAISO <- nIAISO

    # Update the escalation count read by step (1) on later days: cumulative confirmed positives
    # (revised), or cumulative isolation events (legacy). count_prev keeps yesterday's value.
    count_prev <- count
    count <- if (confirmed) count + newPos else sum(EVISO)
    cum_pos_t[t] <- count
    record(t)
  }
  summarize_run(tot, cum_pos_t, thetaL_t, chiG_t, index_degree, daily)
}

# One-row summary of a run (definitions in plan Task 2 "Exact definitions").
# Columns: the day-t_max total of every compartment, then
#   cum_inf          cumulative infections, index case included (the outcome: an outbreak is
#                    cum_inf >= 50)
#   active_end       people still infected (any stage, isolated or not) on the last day
#   any_secondary    at least one onward infection
#   any_community    at least one community member infected
#   cum_pos          confirmed positives by the last day
#   first_pos_day    day of the first confirmed positive (NA if none)
#   escalation_day   first day of daily lab testing triggered by a positive (NA if never)
#   peak_inf, peak_inf_notiso  largest daily number infected / infectious and not isolated
#   PT_notiso, PT_iso          person-days infectious and not isolated / infectious and isolated
#   index_degree     the index case's number of contacts
summarize_run <- function(tot, cum_pos_t, thetaL_t, chiG_t, index_degree, daily) {
  t_max <- nrow(tot)
  last <- tot[t_max, ]
  inf_tot <- rowSums(tot[, INFECTED, drop = FALSE])     # infected on each day
  notiso <- rowSums(tot[, INF_NOTISO, drop = FALSE])    # infectious, not isolated, each day
  iso <- rowSums(tot[, INF_ISO, drop = FALSE])          # infectious, isolated, each day
  first_pos <- which(cum_pos_t > 0)[1]
  # Escalation day: first day with thetaL = 1 (daily testing) and a positive on an earlier day.
  esc <- which(thetaL_t == 1 & c(0, head(cum_pos_t, -1)) > 0)[1]
  # 1 (the index case) + every new infection among lab workers and community members.
  cum_inf <- 1 + last[["LWEVINF"]] + last[["GPEVINF"]]
  s <- data.frame(as.list(last),
    cum_inf = cum_inf, active_end = inf_tot[t_max], any_secondary = cum_inf > 1,
    any_community = last[["GPEVINF"]] > 0, cum_pos = cum_pos_t[t_max],
    first_pos_day = if (is.na(first_pos)) NA_integer_ else first_pos,
    escalation_day = if (is.na(esc)) NA_integer_ else esc,
    peak_inf = max(inf_tot), peak_inf_notiso = max(notiso),
    PT_notiso = sum(notiso), PT_iso = sum(iso), index_degree = index_degree)
  if (!daily) return(s)
  list(summary = s, daily = data.frame(day = seq_len(t_max), tot, cum_pos = cum_pos_t,
                                       thetaL_t = thetaL_t, chiG_t = chiG_t))
}
