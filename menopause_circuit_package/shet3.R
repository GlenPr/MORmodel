## ===========================================================================
## shet3 with the quadratic quasi-steady-state (QSS) AMH
##
##   N = (k/2) (-1 + sqrt(1 + 4 z)),   z = p S / (k rn)
##   lnamh = m(t) + log N
##
## The removal rate depends on time and on follicle count:
##   lnrn(t, lns) = logrn + logrnt * t + logrns * lns
##
##
## ODE parameter vector: logp, k (= lnk), logn, b01..bNb, logrn, logrnt, logrns   (Np = nb + 6)
## Full parameter vector: ODE parameters, then logloc, logsc, amhsc
##
## With amhGain = d lnamh / d lnz = (1 + 1/Q) / 2,  Q = sqrt(1 + 4 z), and
##   amhGainLns = d lnamh / d lns = amhGain * (1 - logrns)
## the derivatives are
##   d lnamh / d lns    =  amhGainLns
##   d lnamh / d lnp    =  amhGain           (explicit)
##   d lnamh / d lnk    =  1 - amhGain       (explicit)
##   d lnamh / d logrn  = -amhGain           (explicit)
##   d lnamh / d logrnt = -amhGain * t       (explicit)
##   d lnamh / d logrns = -amhGain * lns     (explicit)
## amhGain runs from 1 (small z) to 1/2 (large z, the old N ~ S^1/2 limit).
##
## deltaRise: optional last entry of the full vector (after amhsc); menarcheRise = hyperPar[1] + deltaRise.
##   Vectors without it (length Np + 3, the old layout) still work everywhere: deltaRise = 0.
##   The ODE sees c(ODE parameters, deltaRise), so deltaRise is par[[nb + 7]] inside ode.shet3.
##   d lnamh / d deltaRise = menarcheShape(t) = plogis((t - tcp) / menarcheScale) - 1  (explicit)
## ===========================================================================


DynamicPar.shet3 = function(par, nb)
{
  ## the parameters the ODE sees: the Np = nb + 6 ODE parameters, then deltaRise (0 if par predates it)
  Np = nb + 6
  if (length(par) == Np + 1) return(par)
  deltaRise = if (length(par) >= Np + 4) unname(par[[Np + 4]]) else 0
  c(par[1:Np], deltaRise = deltaRise)
}


OutputGradient.shet3 = function(dynamicAndInnerGradient, amhscGradient, Np, fullGrad, includeDeltaRise)
{
  ## the losses accumulate gradients in the order (ODE parameters, deltaRise, logloc, logsc), or only
  ## (logloc, logsc) when fullGrad = FALSE; this returns them in full-vector order, with amhsc and
  ## deltaRise in place (deltaRise dropped for an old-layout parameter vector)
  if (fullGrad) {
    g = dynamicAndInnerGradient
    out = c(g[1:Np], g[Np + 2], g[Np + 3], amhscGradient, g[Np + 1])
  } else {
    out = c(rep(NA_real_, Np), dynamicAndInnerGradient, amhscGradient, NA_real_)
  }
  if (includeDeltaRise) out else out[1:(Np + 3)]
}


## log(N / k) and amhGain, written so there is no cancellation when z is small and no
## overflow when z is large. Equal to log(-1 + sqrt(1 + 4 z)) - log(2) exactly:
##   log(Q - 1) = log(4) + lnz - log(Q + 1)
QssLogAmh = function(lnz) {
  logQ = 0.5 * ifelse(lnz > 0, lnz + log(4 + exp(-lnz)), log1p(4 * exp(lnz)))
  list(logNoverK = log(2) + lnz - (logQ + log1p(exp(-logQ))),   # log(1 + Q) = logQ + log1p(1/Q)
       amhGain   = 0.5 * (1 + exp(-logQ)))
}

ode.shet3 = function(t, state, par, basisFunctions,hyperPar=c(log(5),15,log(3))) {
  
  nb = length(basisFunctions)
  
  #parameters in gradient
  lnp = par[[1]]
  p  = exp(lnp)
  lnk=     par[[2]]
  n  = exp(par[[3]]) #should be ~2
  
  
  #parameters not in gradient
  menarcheScale= exp(hyperPar[[3]]) #should be ~ 2
  tcp          =     hyperPar[[2]]  #should be ~12.5 #may be later
  #menarche rise: hyperparameter plus deltaRise (in the gradient; par[[nb + 7]], 0 if par predates it)
  deltaRise    = if (length(par) >= nb + 7) par[[nb + 7]] else 0
  menarcheRise = hyperPar[[1]] + deltaRise #should be ~5x = log(5) = 1.61
  menarcheShape = stats::plogis((t - tcp) / menarcheScale) - 1   # d lnamh / d menarcheRise, in (-1, 0)
  
  r = 0
  for (i in seq_len(nb)) r = r + par[[i + 3]] * basisFunctions[[i]](t)
  
  #removal rate with time and follicle dependence (after basis functions for compatibility with shet)
  rnTimeSlope     = par[[3+nb+2]]
  rnFollicleSlope = par[[3+nb+3]]
  lnrn = par[[3+nb+1]] + rnTimeSlope*t + rnFollicleSlope*state[["lns"]]
  
  #quadratic solution of QSS:
  #lnamh = m(t) + lnk - log(2) + log(-1 + sqrt(1 + 4 exp(lnp + lns - lnk - lnrn)))  (same value, stable form below)
  lnz     = lnp + state[["lns"]] - lnk - lnrn
  qss     = QssLogAmh(lnz)
  amhGain    = qss$amhGain                                        # d lnamh / d lnz
  amhGainLns = amhGain * (1 - rnFollicleSlope)                    # d lnamh / d lns (lnrn depends on lns)
  lnn = lnk + qss$logNoverK
  lnamh   = menarcheRise * menarcheShape + lnk + qss$logNoverK
  #N ~ S^1/2 approximation #OLD
  #lnamh = menarcheRise * (stats::plogis((t - tcp) / menarcheScale) - 1) + state[["lns"]]/2
  
  amhfb   = stats::plogis(-n * (lnamh - lnk))    
  lnamhfb = stats::plogis(-n * (lnamh - lnk),log.p = T)    
  #damhfb = stats::dlogis(-n * (lnamh - lnk))     #underflow problem past age ~65
  pdamhfb = exp(lnp+stats::dlogis(-n * (lnamh - lnk),log=T))  
  
  dlns     = -exp(r) - p * amhfb
  dfdlnamh = n * pdamhfb                          # df/dlnamh
  dfdlns   = dfdlnamh * amhGainLns                # df/dlns
  
  gr = c(
    dfdlns * state[["lnsp"]] - exp(lnp+lnamhfb) + dfdlnamh * amhGain,   #d/dlnp (lnamh now depends on lnp)
    dfdlns * state[["lnsk"]] - dfdlnamh * amhGain,                      #d/dlnk (= -n pd + dfdlnamh (1 - amhGain))
    dfdlns * state[["lnsn"]] + (n) * (lnamh - lnk) * pdamhfb            #d/dlnn
  )
  
  for (i in seq_len(nb)) {
    gr[i + 3] = dfdlns * state[[sprintf("lnsb%02d", i)]] - exp(r) * basisFunctions[[i]](t)
  }
  gr[nb + 4] = dfdlns * state[["lnsrn0"]] - dfdlnamh * amhGain             #d/dlogrn
  gr[nb + 5] = dfdlns * state[["lnsrn1"]] - dfdlnamh * amhGain * t         #d/dlogrnt
  gr[nb + 6] = dfdlns * state[["lnsrn2"]] - dfdlnamh * amhGain * state[["lns"]] #d/dlogrns
  #d/ddeltaRise, only when the caller carries that sensitivity state (lnamh depends on it explicitly via menarcheShape)
  if ("lnsrise" %in% names(state)) gr[nb + 7] = dfdlns * state[["lnsrise"]] + dfdlnamh * menarcheShape
  
  
  aging_rate=exp(r+state[["lns"]])
  ln_feedback_rate=log(p)+lnamhfb+state[["lns"]]
  feedback_rate=exp(ln_feedback_rate)
  list(c(dlns,aging=aging_rate,feedback=feedback_rate, gr),aging_rate=aging_rate,feedback_rate=feedback_rate,
       ln_feedback_rate=ln_feedback_rate,lnamh=lnamh,r=r,amhgain=amhGain,amhgainlns=amhGainLns,lnrn=lnrn,lnn=lnn)
}


ode_hybrid_grad.shet3 = function(par,
                                 lns,            # data: log(s) observations, aligned with `age`
                                 age,            # data
                                 tmRef,          # matrix/data.frame with columns "t" and "s" (s = survival prob in [0,1])
                                 basisFunctions,
                                 hdata    = agg0,       # hormone data
                                 lns0     = 12.7,       # mean initial condition, not fitted
                                 lns0sd   = 0.5,        # sd of initial condition across women, not fitted
                                 hyperPar = c(log(5), 15,log(3)),
                                 ageCol   = "RIDAGEYR",
                                 lnamhCol = "LBXAMH",   # must already be log(AMH)
                                 lnLOD    = log(0.02),  # AMH detection limit (log scale)
                                 beta     = 0.75,       # softness of the detection floor
                                 w        = c(1, 1, 1),
                                 gridSize = 9,          # quadrature nodes; keep FIXED across iterations
                                 nobs     = NULL,       # per-age observation counts -> WLS weights
                                 huber    = Inf,        # delta on the lns residual; Inf = plain squares
                                 rtol = 1e-8, atol = 1e-8,
                                 epsilon  = 1e-6,       # floor on survival; keeps lns/S finite and smooth
                                 sim      = NULL,       # output of Sim.shet3 at par[1:Np]; NULL = simulate here
                                 fullGrad = TRUE,       # FALSE: only logloc, logsc, amhsc gradient (rest NA)
                                 conditionalMean=TRUE #fit to conditional mean p(lns|not meno)
)
{
  ## Heterogeneity: lns0 ~ N(lns0, lns0sd^2), integrated with Gauss-Hermite quadrature.
  ## Each node q gives a trajectory lns_q(t) and survival sm_q(t). Population quantities:
  ##   survival        Shat(t)  = sum_q wq sm_q(t)
  ##   observed AMH    Hhat(t)  = sum_q wq Detection(lnamh_q(t) + amhsc)
  ##   follicles       c*(t)    = E[lns | not meno]
  ##                              ode_mse_grad; reduces to it exactly when gridSize = 1)
  ## Follicle residuals are weighted by Shat, as in ode_mse_grad.
  ##
  ## Loss terms:
  ##   w[1]: (Huber-)weighted squared error on lns
  ##   w[2]: binomial deviance of tmRef survival probabilities vs Shat
  ##         dev = 2 [ s log(s/Shat) + (1-s) log((1-s)/(1-Shat)) ]  >= 0, = 0 at perfect fit
  ##         log Shat and log(1 - Shat) are computed by log-sum-exp over nodes, so the
  ##         term is exact for s in {0, 1} and never needs epsilon.
  ##   w[3]: squared error on observed log AMH
  
  #drop NAs from hdata
  hdata = hdata[!is.na(hdata[, lnamhCol]) & !is.na(hdata[, ageCol]), , drop = FALSE]
  
  nb = length(basisFunctions)
  Np = nb + 6                                   # ODE parameters (incl. logrn, logrnt, logrns)
  stopifnot(length(par) %in% (Np + 3:4))        # deltaRise (last) optional: absent = 0
  stopifnot(length(lns) == length(age))
  stopifnot(all(c("t", "s") %in% colnames(tmRef)))
  stopifnot(all(tmRef[, "s"] >= 0 & tmRef[, "s"] <= 1))
  
  npar     = length(par)
  includeDeltaRise = npar == Np + 4
  iIn      = Np + 1:3                           # logloc, logsc, amhsc
  parNames = c("logp", "k", "logn", sprintf("b%02d", seq_len(nb)), "logrn", "logrnt", "logrns", "logloc", "logsc", "amhsc",
               if (includeDeltaRise) "deltaRise")
  fail     = list(objective = 1e6, gradient = setNames(rep(0, npar), parNames))
  
  nA = length(age); nM = nrow(tmRef); nH = nrow(hdata); nR = nA + nM + nH
  iA = seq_len(nA); iM = nA + seq_len(nM)
  
  ## ---- simulation: supplied, or computed here ----
  if (is.null(sim)) {
    sim = Sim.shet3(par, age = age, tmRef = tmRef, basisFunctions = basisFunctions,
                    hdata = hdata, lns0 = lns0, lns0sd = lns0sd, hyperPar = hyperPar,
                    ageCol = ageCol, lnamhCol = lnamhCol, gridSize = gridSize,
                    rtol = rtol, atol = atol)
    if (is.null(sim)) return(fail)
  } else {
    if (!isTRUE(all.equal(unname(sim$odePar), unname(DynamicPar.shet3(par, nb)), tolerance = 0)))
      stop("sim was computed at different ODE parameters (or deltaRise) than par")
    if (sim$nA != nA || sim$nM != nM || sim$nH != nH || sim$gridSize != gridSize ||
        sim$lns0 != lns0 || sim$lns0sd != lns0sd)
      stop("sim does not match the data, gridSize, lns0 or lns0sd passed here")
  }
  nodeData = sim$nodeData
  wq       = sim$wq
  
  ## fixed per-age WLS weights (multiply the model-dependent survival weight)
  nu = if (is.null(nobs)) rep(1, nA) else nobs / mean(nobs)
  
  L = exp(par[Np + 1]); S = exp(par[Np + 2]); amhsc = par[Np + 3]
  nc = if (fullGrad) Np + 3 else 2              # columns of the D* matrices: ODE params, deltaRise, logloc, logsc (amhsc apart)
  
  ## ---- accumulate population quantities over nodes ----
  Shat = numeric(nR); DShat = matrix(0, nR, nc)     # population survival
  A    = numeric(nR); DA    = matrix(0, nR, nc)     # numerator of c*
  Hhat = numeric(nH); DHhat = matrix(0, nH, nc)     # population observed log AMH
  DHc  = numeric(nH)                                # d Hhat / d amhsc
  lnsMeanUncond  = numeric(nR); DlnsMeanUncond = matrix(0, nR, nc)  # E[lns], all women
  
  ## per-node pieces for the log-scale survival deviance (tmRef rows only)
  G   = sim$gridSize
  lp1 = matrix(0, G, nM); lp0 = matrix(0, G, nM)    # log(wq sm_q), log(wq (1 - sm_q))
  sm1 = matrix(0, G, nM); sm0 = matrix(0, G, nM)    # sm_q, 1 - sm_q (each computed accurately)
  DxM = vector("list", G)                           # d x_q / d theta, nM x nc
  
  for (q in seq_len(sim$gridSize)) {
    nd = nodeData[[q]]
    
    x   = (nd$y - L) / S
    sm  = stats::plogis(x)                      # Pr(surviving menopause) at this node
    d   = stats::dlogis(x)
    dLS = cbind(-d * L / S,                     # log loc
                -d * (nd$y - L) / S)            # log sc
    if (fullGrad) {
      Dsm = cbind(nd$Sm * (d / S), dLS)         # d sm / d theta
      SX  = cbind(nd$Slns,     0, 0)            # d lns_q / d theta, padded
      SXH = cbind(nd$SlnamhH,  0, 0)            # d lnamh_q / d theta at hdata ages, padded
    } else {
      Dsm = dLS
      SX  = 0; SXH = 0                          # lns and lnamh do not depend on loc/sc
    }
    
    Shat  = Shat  + wq[q] * sm
    DShat = DShat + wq[q] * Dsm
    
    ## log-scale survival at the tmRef rows. Dx is taken directly (not Dsm / d),
    ## so nothing breaks when dlogis underflows in the tails.
    xM       = x[iM]
    lp1[q, ] = log(wq[q]) + stats::plogis(xM, log.p = TRUE)
    lp0[q, ] = log(wq[q]) + stats::plogis(xM, lower.tail = FALSE, log.p = TRUE)
    sm1[q, ] = stats::plogis(xM)
    sm0[q, ] = stats::plogis(xM, lower.tail = FALSE)
    DxM[[q]] = if (fullGrad) {
      cbind(nd$Sm[iM, , drop = FALSE] / S, -L / S, -(nd$y[iM] - L) / S)
    } else {
      cbind(rep(-L / S, nM), -(nd$y[iM] - L) / S)
    }
    
    ## numerator of the conditional mean
    
    ps = sm + epsilon
    A  = A  + wq[q] * ps * nd$lnsq
    DA = DA + wq[q] * (Dsm * nd$lnsq + ps * SX)
    
    
    ## AMH with detection limit, applied per woman before averaging
    ## lnamh = m(t) + lnk + log(N/k)(lnp + lns - lnk - lnrn(t, lns)), m(t) parameter-free;
    ## its full theta-derivative comes from Sim.shet3 (SlnamhH)
    xH    = nd$lnamhH + amhsc
    gH    = DetectionGrad(xH, lnLOD = lnLOD, beta = beta)
    Hhat  = Hhat  + wq[q] * Detection(xH, lnLOD = lnLOD, beta = beta)
    DHhat = DHhat + wq[q] * gH * SXH
    DHc   = DHc   + wq[q] * gH
    
    lnsMeanUncond  = lnsMeanUncond  + wq[q] * nd$lnsq
    DlnsMeanUncond = DlnsMeanUncond + wq[q] * SX
  }
  
  ## ---- conditional mean of lns given NOT menopausal ----
  ## c* = A / W with W = Shat + epsilon (sum(wq) = 1), so dc* = (dA - c* dW) / W
  W      = Shat + epsilon
  cstar  = A / W
  Dcstar = (DA - cstar * DShat) / W
  
  ## ---- residuals and objective ----
  if (conditionalMean) {
    follicleModelMean  = cstar[iA]
    DfollicleModelMean = Dcstar[iA, , drop = FALSE]
    follicleWeight     = nu * W[iA]
    DfollicleWeight    = nu * DShat[iA, , drop = FALSE]
  } else {
    follicleModelMean  = lnsMeanUncond[iA]
    DfollicleModelMean = DlnsMeanUncond[iA, , drop = FALSE]
    follicleWeight     = nu
    DfollicleWeight    = matrix(0, nA, nc)
  }
  rA = lns - follicleModelMean
  rH = hdata[, lnamhCol] - Hhat
  
  ## Huber on the lns residual: keeps the gradient finite when the fit is far off
  a    = abs(rA)
  rho  = ifelse(a <= huber, rA^2,   2 * huber * a - huber^2)
  rhop = ifelse(a <= huber, 2 * rA, 2 * huber * sign(rA))      # d rho / d rA
  
  ## ---- survival: binomial deviance of tmRef probabilities, on the log scale ----
  ## log Shat = logsumexp_q log(wq sm_q), log(1 - Shat) = logsumexp_q log(wq (1 - sm_q)).
  ## Gradients are node-posterior-weighted averages of d log sm_q and d log(1 - sm_q):
  ##   d log Shat       = sum_q r1_q (1 - sm_q) dx_q,   r1_q = wq sm_q / Shat
  ##   d log(1 - Shat)  = -sum_q r0_q sm_q dx_q,        r0_q = wq (1 - sm_q) / (1 - Shat)
  ## x log(x) with the convention 0 * log(0) = 0 handles s = 0 or s = 1 exactly.
  xlogx  = function(x) ifelse(x > 0, x * log(x), 0)
  lse    = function(M) { m = apply(M, 2, max); m + log(colSums(exp(sweep(M, 2, m)))) }
  sRef   = as.numeric(tmRef[, "s"])
  logS   = lse(lp1)
  log1mS = lse(lp0)
  r1     = exp(sweep(lp1, 2, logS))             # G x nM, columns sum to 1
  r0     = exp(sweep(lp0, 2, log1mS))
  DlogS  = matrix(0, nM, nc); Dlog1mS = matrix(0, nM, nc)
  for (q in seq_len(G)) {
    DlogS   = DlogS   + (r1[q, ] * sm0[q, ]) * DxM[[q]]
    Dlog1mS = Dlog1mS - (r0[q, ] * sm1[q, ]) * DxM[[q]]
  }
  devM = 2 * (xlogx(sRef) + xlogx(1 - sRef) - sRef * logS - (1 - sRef) * log1mS)
  DdevM = -2 * (sRef * DlogS + (1 - sRef) * Dlog1mS)   # nM x nc
  
  e  = w[1] * mean(follicleWeight * rho) + w[2] * mean(devM) + w[3] * mean(rH^2)
  
  
  ## ---- gradient (vector * matrix recycles down rows, so each row is scaled) ----
  gr = w[1] * colMeans(rho * DfollicleWeight - follicleWeight * rhop * DfollicleModelMean) +
    w[2] * colMeans(DdevM) +
    w[3] * colMeans(-2 * rH * DHhat)
  ## amhsc enters only the AMH term; reorder to full-vector order (ODE components NA when !fullGrad)
  gr = OutputGradient.shet3(gr, w[3] * mean(-2 * rH * DHc), Np, fullGrad, includeDeltaRise)
  names(gr) = parNames
  
  list(objective = e, gradient = gr)
}



## ===========================================================================
## Individual-level likelihood for shet3 (same structure as ode_lik_grad.di)
##
## Three data sources, summed as independent terms (a composite likelihood: the time-to-event and
## AMH rows may be the same women, but their correlation through lns0 is ignored):
##   lns : log follicle counts, one row per woman (different women from the other two sources)
##         lns_i ~ N( mu(a_i), V(a_i) + sigmaLns^2 ),  mu = E[lns | not menopausal at a_i]  (conditionalMean = TRUE),
##         V = Var[lns | not menopausal at a_i], the between-woman (lns0) variance (lns_cond_sd^2 in Predict.shet3)
##   tte : menopause time-to-event, (t_i, status_i)
##         status 0, censored at t_i:                         log S(t_i)
##         status 1, menopause reported in whole years at t_i: log[ S(t_i) - S(t_i + eventWidth) ]
##   amh : observed log AMH at age a_i (rows with missing AMH are dropped beforehand)
##         lnamh_i ~ N( H(a_i), VH(a_i) + sigmaAmh^2 ),  H = E[ Detection(lnamh + amhsc) ]  (unconditional),
##         VH = its between-woman variance (lnamh_obs_sd^2 in Predict.shet3)
## S, mu, V, H and VH average over the Gauss-Hermite nodes of the initial condition lns0.
## includeSpread = FALSE drops V and VH (the old mean-only likelihood).
##
## Noise: sigmaLns / sigmaAmh default to 0.15 / 0.3 (dnoise and amhnoise in BIC.di);
##        NULL -> profiled out (the joint MLE), recomputed at every evaluation; a number -> held fixed.
## Weights: per-row weights, normalized to mean 1 within each data source (PrepLikData.shet3);
##          w = c(lns, tte, amh) multiplies whole components.
## The objective is a negative log-likelihood summed over rows (not a mean).
## LogSumExpColumns and DiffPlogis are identical to the copies in the di code, so sourcing both files is safe.
## ===========================================================================


LogSumExpColumns = function(logMatrix)
{
  columnMax = apply(logMatrix, 2, max)
  columnMax + log(colSums(exp(sweep(logMatrix, 2, columnMax))))
}


DiffPlogis = function(xStart, xEnd)
{
  ## plogis(xStart) - plogis(xEnd), without cancellation when both are close to 1
  bothPositive = pmin(xStart, xEnd) > 0
  ifelse(bothPositive,
         stats::plogis(-xEnd) - stats::plogis(-xStart),
         stats::plogis(xStart) - stats::plogis(xEnd))
}


LikTimes.shet3 = function(likData, eventWidth = 1)
{
  ## every time the likelihood evaluates the model at
  c(likData$lnsAge,
    likData$tteTime,
    likData$tteTime[likData$tteStatus == 1] + eventWidth,
    likData$amhAge)
}


PrepLikData.shet3 = function(data = NULL,        # lns data, one row per woman
                             ttedata = NULL,     # time-to-event data
                             hdata = NULL,       # AMH data
                             lnsAgeCol = "age", folliclesCol = "follicles", lnsWeightCol = NULL,
                             tCol = "stop", statusCol = "status", tteWeightCol = NULL,
                             ageCol = "RIDAGEYR", lnamhCol = "LBXAMH",   # lnamhCol must already be log(AMH)
                             amhWeightCol = NULL,
                             ageRange = c(-Inf, Inf),                    # AMH rows only
                             verbose = TRUE)
{
  ## Pulls the columns each likelihood component needs and drops rows missing anything that
  ## component needs. Each component is filtered separately, so a row with missing AMH still counts
  ## for the time-to-event term. Weights are normalized to mean 1 within each component.
  GetWeights = function(frame, weightCol) if (is.null(weightCol)) rep(1, nrow(frame)) else as.numeric(frame[, weightCol])
  Report = function(label, kept, total) if (verbose) message(sprintf("%s: using %d of %d rows", label, kept, total))
  likData = list()
  
  if (!is.null(data) && nrow(data) > 0)
  {
    ages         = as.numeric(data[, lnsAgeCol])
    follicles    = as.numeric(data[, folliclesCol])
    weightValues = GetWeights(data, lnsWeightCol)
    keep = !is.na(ages) & !is.na(follicles) & !is.na(weightValues) & weightValues > 0
    nonPositive = keep & follicles <= 0
    if (any(nonPositive)) warning(sum(nonPositive), " follicle counts <= 0 dropped (log undefined)")
    keep = keep & follicles > 0
    Report("lns", sum(keep), length(keep))
    if (any(keep))
    {
      likData$lnsAge     = ages[keep]
      likData$lnsObs     = log(follicles[keep])
      likData$lnsWeights = weightValues[keep] / mean(weightValues[keep])
    }
  }
  
  if (!is.null(ttedata) && nrow(ttedata) > 0)
  {
    times        = as.numeric(ttedata[, tCol])
    status       = as.numeric(ttedata[, statusCol])
    weightValues = GetWeights(ttedata, tteWeightCol)
    keep = !is.na(times) & !is.na(status) & !is.na(weightValues) & weightValues > 0
    if (any(!status[keep] %in% c(0, 1))) stop("status must be 0 (censored) or 1 (menopause)")
    Report("time-to-event", sum(keep), length(keep))
    if (any(keep))
    {
      likData$tteTime    = times[keep]
      likData$tteStatus  = status[keep]
      likData$tteWeights = weightValues[keep] / mean(weightValues[keep])
    }
  }
  
  if (!is.null(hdata) && nrow(hdata) > 0)
  {
    ages         = as.numeric(hdata[, ageCol])
    lnamhValues  = as.numeric(hdata[, lnamhCol])
    weightValues = GetWeights(hdata, amhWeightCol)
    keep = !is.na(ages) & !is.na(lnamhValues) & !is.na(weightValues) & weightValues > 0 &
      ages >= ageRange[1] & ages <= ageRange[2]
    Report("AMH", sum(keep), length(keep))
    if (any(keep))
    {
      likData$amhAge     = ages[keep]
      likData$amhObs     = lnamhValues[keep]
      likData$amhWeights = weightValues[keep] / mean(weightValues[keep])
    }
  }
  likData
}


SimAtTimes.shet3 = function(par,            # ODE parameters (first Np of the full vector are used)
                            times,          # any times; each unique time is solved for once
                            basisFunctions,
                            lns0     = 12.7,
                            lns0sd   = 0.5,
                            hyperPar = c(log(5), 15, log(3)),
                            gridSize = 9,
                            rtol = 1e-8,
                            atol = 1e-8,
                            mc.cores = 1)
{
  ## Like Sim.shet3, but at an arbitrary set of times, stored once per unique time.
  ## Per node: lns, ln feedback rate y, lnamh, and their sensitivities to the ODE parameters.
  ## Returns NULL (with a warning) if the solver fails.
  nb = length(basisFunctions)
  Np = nb + 6
  stopifnot(length(par) >= Np, all(is.finite(times)), all(times >= 0))
  odePar = DynamicPar.shet3(par, nb)                # c(ODE parameters, deltaRise): Np + 1 entries
  
  gq    = statmod::gauss.quad.prob(gridSize, "normal", mu = lns0, sigma = lns0sd)
  nodes = gq$nodes
  wq    = gq$weights
  
  state0 = c(lns = NA_real_, aging_total = 0, feedback_total = 0, lnsp = 0, lnsk = 0, lnsn = 0)
  for (i in seq_len(nb)) state0[[sprintf("lnsb%02d", i)]] = 0
  state0[c("lnsrn0", "lnsrn1", "lnsrn2", "lnsrise")] = 0
  sensCols = c("lnsp", "lnsk", "lnsn", sprintf("lnsb%02d", seq_len(nb)), "lnsrn0", "lnsrn1", "lnsrn2", "lnsrise")   # same order as odePar
  
  uniqueTimes = sort(unique(times))
  odeTimes    = sort(unique(c(0, uniqueTimes)))     # the ODE must start at 0
  rowsOut     = match(uniqueTimes, odeTimes)
  
  lnk = odePar[2]; n = exp(odePar[3])
  menarcheShape = stats::plogis((uniqueTimes - hyperPar[[2]]) / exp(hyperPar[[3]])) - 1   # d lnamh / d deltaRise
  
  SolveNode = function(nodeLns)
  {
    st = state0; st[["lns"]] = nodeLns
    out = try(deSolve::ode(y = st, times = odeTimes, func = ode.shet3, parms = odePar,
                           basisFunctions = basisFunctions, hyperPar = hyperPar,
                           rtol = rtol, atol = atol), silent = TRUE)
    if (inherits(out, "try-error")) { warning("ode failed: ", conditionMessage(attr(out, "condition"))); return(NULL) }
    if (nrow(out) < length(odeTimes) || anyNA(out)) { warning("ode did not reach all times"); return(NULL) }
    out
  }
  out = if (mc.cores > 1) parallel::mclapply(nodes, SolveNode, mc.cores = mc.cores) else lapply(nodes, SolveNode)
  
  nodeData = vector("list", gridSize)
  for (q in seq_len(gridSize))
  {
    if (is.null(out[[q]]) || inherits(out[[q]], "try-error")) { warning("ode failed at node ", q); return(NULL) }
    yh   = out[[q]][rowsOut, , drop = FALSE]
    Slns = yh[, sensCols, drop = FALSE]
    
    ## d lnamh / d theta: through lns (amhGainLns * Slns) plus the explicit terms
    ##   lnp: +amhGain,  lnk: +(1 - amhGain),
    ##   logrn: -amhGain,  logrnt: -amhGain * t,  logrns: -amhGain * lns
    amhGain    = yh[, "amhgain"]
    amhGainLns = yh[, "amhgainlns"]
    Slnamh = Slns * amhGainLns
    Slnamh[, 1]      = Slnamh[, 1]      + amhGain
    Slnamh[, 2]      = Slnamh[, 2]      + 1 - amhGain
    Slnamh[, Np - 2] = Slnamh[, Np - 2] - amhGain
    Slnamh[, Np - 1] = Slnamh[, Np - 1] - amhGain * uniqueTimes
    Slnamh[, Np]     = Slnamh[, Np]     - amhGain * yh[, "lns"]
    Slnamh[, Np + 1] = Slnamh[, Np + 1] + menarcheShape          # deltaRise (explicit); Sm picks it up via Slnamh
    
    ## d ln_feedback_rate / d theta:  y = lnp + log sigma(u) + lns,  u = -n (lnamh - lnk)
    u   = -n * (yh[, "lnamh"] - lnk)
    qfb = stats::plogis(-u)                       # d log sigma(u) / du
    Sm  = Slns - qfb * n * Slnamh                 # via lns and lnamh
    Sm[, 1] = Sm[, 1] + 1                         # log p (direct)
    Sm[, 2] = Sm[, 2] + qfb * n                   # lnk (direct, in u)
    Sm[, 3] = Sm[, 3] + qfb * u                   # log n
    
    nodeData[[q]] = list(lnsq   = unname(yh[, "lns"]),
                         y      = unname(yh[, "ln_feedback_rate"]),
                         lnamh  = unname(yh[, "lnamh"]),
                         Slns   = unname(Slns),
                         Sm     = unname(Sm),
                         Slnamh = unname(Slnamh))
  }
  
  list(odePar = odePar, times = uniqueTimes, nodeData = nodeData, wq = wq, nodes = nodes,
       gridSize = gridSize, lns0 = lns0, lns0sd = lns0sd)
}


ode_lik_grad.shet3 = function(par,
                              basisFunctions,
                              lnsAge = NULL, lnsObs = NULL, lnsWeights = NULL,          # lns data (log follicles)
                              tteTime = NULL, tteStatus = NULL, tteWeights = NULL,      # time-to-event data
                              amhAge = NULL, amhObs = NULL, amhWeights = NULL,          # AMH data (log)
                              lns0     = 12.7,
                              lns0sd   = 0.5,
                              hyperPar = c(log(5), 15, log(3)),
                              lnLOD    = log(0.02),   # AMH detection limit (log scale)
                              beta     = 0.75,        # softness of the detection floor
                              w        = c(1, 1, 1),  # component weights: lns, tte, amh
                              sigmaLns = 0.15,        # follicle-count noise (dnoise in BIC.di); NULL = estimate
                              sigmaAmh = 0.3,         # AMH noise (amhnoise in BIC.di, de Kat 2016); NULL = estimate
                              eventWidth = 1,         # menopause age reported in whole years: event in [t, t + eventWidth)
                              gridSize = 9,
                              rtol = 1e-8, atol = 1e-8,
                              epsilon  = 1e-6,        # floor in the conditional mean
                              sim      = NULL,        # output of SimAtTimes.shet3 at par; NULL = simulate here
                              fullGrad = TRUE,        # FALSE: only logloc, logsc, amhsc gradient (rest NA)
                              conditionalMean = TRUE, # lns mean conditional on not being menopausal
                              includeSpread = TRUE,   # variance = model's between-woman variance at that age + sigma^2
                              mc.cores = 1)
{
  ## Negative log-likelihood and its gradient; see the block comment above.
  ## Returns objective (weighted sum), gradient, components (unweighted, per data source),
  ## sigma (estimated or fixed noise sd per source) and n (rows per source).
  nb = length(basisFunctions)
  Np = nb + 6
  stopifnot(length(par) %in% (Np + 3:4))           # deltaRise (last) optional: absent = 0
  includeDeltaRise = length(par) == Np + 4
  parNames = c("logp", "k", "logn", sprintf("b%02d", seq_len(nb)), "logrn", "logrnt", "logrns", "logloc", "logsc", "amhsc",
               if (includeDeltaRise) "deltaRise")
  
  nLns = length(lnsObs); nTte = length(tteTime); nAmh = length(amhObs)
  if (nLns > 0 && is.null(lnsWeights)) lnsWeights = rep(1, nLns)
  if (nTte > 0 && is.null(tteWeights)) tteWeights = rep(1, nTte)
  if (nAmh > 0 && is.null(amhWeights)) amhWeights = rep(1, nAmh)
  stopifnot(length(lnsAge) == nLns, length(lnsWeights) == nLns,
            length(tteStatus) == nTte, length(tteWeights) == nTte,
            length(amhAge) == nAmh, length(amhWeights) == nAmh,
            !anyNA(lnsAge), !anyNA(lnsObs), !anyNA(tteTime), !anyNA(tteStatus), !anyNA(amhAge), !anyNA(amhObs))
  
  nPerComponent = c(lns = nLns, tte = nTte, amh = nAmh)
  fail = list(objective = 1e15, gradient = setNames(rep(0, length(par)), parNames),
              components = c(lns = NA_real_, tte = NA_real_, amh = NA_real_),
              sigma = c(lns = NA_real_, amh = NA_real_), n = nPerComponent)
  
  ## ---- simulation: supplied, or computed here ----
  neededTimes = LikTimes.shet3(list(lnsAge = lnsAge, tteTime = tteTime, tteStatus = tteStatus, amhAge = amhAge), eventWidth)
  if (is.null(sim)) {
    sim = SimAtTimes.shet3(par, neededTimes, basisFunctions, lns0 = lns0, lns0sd = lns0sd, hyperPar = hyperPar,
                           gridSize = gridSize, rtol = rtol, atol = atol, mc.cores = mc.cores)
    if (is.null(sim)) return(fail)
  } else {
    if (!isTRUE(all.equal(unname(sim$odePar), unname(DynamicPar.shet3(par, nb)), tolerance = 0)))
      stop("sim was computed at different ODE parameters (or deltaRise) than par")
    if (sim$gridSize != gridSize || sim$lns0 != lns0 || sim$lns0sd != lns0sd)
      stop("sim does not match the gridSize, lns0 or lns0sd passed here")
  }
  TimeIndex = function(timeValues)
  {
    timeRows = match(timeValues, sim$times)
    if (anyNA(timeRows)) stop("sim does not contain all the times this loss needs")
    timeRows
  }
  
  L = exp(par[Np + 1]); S = exp(par[Np + 2]); amhsc = par[Np + 3]
  nc = if (fullGrad) Np + 3 else 2              # gradient columns: ODE params + deltaRise + logloc + logsc (amhsc handled apart)
  nU = length(sim$times); G = sim$gridSize; wq = sim$wq
  
  isEvent = tteStatus == 1
  eventTimesUnique = unique(tteTime[isEvent])
  nE = length(eventTimesUnique)
  jEventStart = TimeIndex(eventTimesUnique)
  jEventEnd   = TimeIndex(eventTimesUnique + eventWidth)
  
  ## ---- accumulate over nodes, at the unique times ----
  W0 = numeric(nU); DW0 = matrix(0, nU, nc)                       # sum_q wq (sm + eps) = Shat + eps
  A  = numeric(nU); DA  = matrix(0, nU, nc)                       # lns weighted by (sm + eps)
  B  = numeric(nU); DB  = matrix(0, nU, nc)                       # lns^2 weighted by (sm + eps)
  Mu = numeric(nU); DMu = matrix(0, nU, nc)                       # unconditional mean lns
  M2 = numeric(nU); DM2 = matrix(0, nU, nc)                       # unconditional mean lns^2
  Hu = numeric(nU); DHu = matrix(0, nU, nc); DHuc = numeric(nU)   # mean observed AMH (c: d / d amhsc)
  H2 = numeric(nU); DH2 = matrix(0, nU, nc); DH2c = numeric(nU)   # mean observed AMH^2
  logWeightedSurvival = matrix(0, G, nU)                          # log(wq sm_q), for log S by log-sum-exp
  oneMinusSurvival    = matrix(0, G, nU)                          # 1 - sm_q
  DxList = vector("list", G)                                      # d x_q / d theta
  P  = numeric(nE); DP = matrix(0, nE, nc)                        # S(t) - S(t + eventWidth) at event times
  
  for (q in seq_len(G)) {
    nd  = sim$nodeData[[q]]
    x   = (nd$y - L) / S
    sm  = stats::plogis(x)                                        # Pr(not yet menopausal) at this node
    smc = stats::plogis(x, lower.tail = FALSE)                    # 1 - sm, computed accurately
    d   = stats::dlogis(x)
    Dx  = if (fullGrad) cbind(nd$Sm / S, -L / S, -(nd$y - L) / S) else cbind(rep(-L / S, nU), -(nd$y - L) / S)
    Dsm = d * Dx
    SX  = if (fullGrad) cbind(nd$Slns,   0, 0) else 0             # d lns / d theta, padded
    SXH = if (fullGrad) cbind(nd$Slnamh, 0, 0) else 0             # d lnamh / d theta, padded
    
    W0  = W0  + wq[q] * (sm + epsilon)
    DW0 = DW0 + wq[q] * Dsm
    A   = A   + wq[q] * (sm + epsilon) * nd$lnsq
    DA  = DA  + wq[q] * (Dsm * nd$lnsq + (sm + epsilon) * SX)
    B   = B   + wq[q] * (sm + epsilon) * nd$lnsq^2
    DB  = DB  + wq[q] * (Dsm * nd$lnsq^2 + (sm + epsilon) * 2 * nd$lnsq * SX)
    Mu  = Mu  + wq[q] * nd$lnsq
    DMu = DMu + wq[q] * SX
    M2  = M2  + wq[q] * nd$lnsq^2
    DM2 = DM2 + wq[q] * 2 * nd$lnsq * SX
    
    xH       = nd$lnamh + amhsc
    detected = Detection(xH, lnLOD = lnLOD, beta = beta)
    gH       = DetectionGrad(xH, lnLOD = lnLOD, beta = beta)
    Hu   = Hu   + wq[q] * detected
    DHu  = DHu  + wq[q] * gH * SXH
    DHuc = DHuc + wq[q] * gH
    H2   = H2   + wq[q] * detected^2
    DH2  = DH2  + wq[q] * 2 * detected * gH * SXH
    DH2c = DH2c + wq[q] * 2 * detected * gH
    
    logWeightedSurvival[q, ] = log(wq[q]) + stats::plogis(x, log.p = TRUE)
    oneMinusSurvival[q, ]    = smc
    DxList[[q]]              = Dx
    
    if (nE > 0) {
      P  = P  + wq[q] * DiffPlogis(x[jEventStart], x[jEventEnd])
      DP = DP + wq[q] * (Dsm[jEventStart, , drop = FALSE] - Dsm[jEventEnd, , drop = FALSE])
    }
  }
  
  ## Gaussian negative log-likelihood for one component, each row ~ N(mean_i, spread_i + sigma^2):
  ## spread_i = model's between-woman variance at that age, sigma = measurement noise.
  ## Dmean, Dspread: d / d theta (rows x nc); DmeanAmhsc, DspreadAmhsc: d / d amhsc.
  ## sigmaFixed = NULL: sigma^2 is profiled out (closed form when there is no spread term, otherwise a 1-D
  ## optimization); the gradient in theta is the same in both cases (envelope theorem).
  GaussianNll = function(residuals, rowWeights, Dmean, DmeanAmhsc, spread, Dspread, DspreadAmhsc, sigmaFixed)
  {
    NllAtSigma2 = function(sigma2) {
      totalVariance = spread + sigma2
      sum(rowWeights * (0.5 * log(2 * pi * totalVariance) + residuals^2 / (2 * totalVariance)))
    }
    if (!is.null(sigmaFixed)) {
      sigma2 = sigmaFixed^2
    } else if (all(spread == 0)) {
      sigma2 = sum(rowWeights * residuals^2) / sum(rowWeights)
    } else {
      sigma2 = exp(stats::optimize(function(logSigma2) NllAtSigma2(exp(logSigma2)), c(-20, 5), tol = 1e-12)$minimum)
    }
    totalVariance = spread + sigma2
    dNlldMean   = -rowWeights * residuals / totalVariance
    dNlldSpread = 0.5 * rowWeights * (1 / totalVariance - residuals^2 / totalVariance^2)
    list(nll       = NllAtSigma2(sigma2),
         sigma     = sqrt(sigma2),
         grad      = colSums(dNlldMean * Dmean) + colSums(dNlldSpread * Dspread),
         gradAmhsc = if (is.null(DmeanAmhsc)) 0 else sum(dNlldMean * DmeanAmhsc) + sum(dNlldSpread * DspreadAmhsc))
  }
  spreadFloor = 1e-5   # added to the between-woman variance, as in Predict.shet3's lnamh_obs_sd
  
  ## ---- lns: conditional (or unconditional) mean ----
  nllLns = 0; gradLns = numeric(nc); sigmaLnsOut = NA_real_
  if (nLns > 0) {
    if (conditionalMean) {
      lnsMean   = A / W0
      DlnsMean  = (DA - lnsMean * DW0) / W0
      lnsMean2  = B / W0                                   # E[lns^2 | not menopausal]
      DlnsMean2 = (DB - lnsMean2 * DW0) / W0
    } else {
      lnsMean   = Mu
      DlnsMean  = DMu
      lnsMean2  = M2
      DlnsMean2 = DM2
    }
    if (includeSpread) {
      lnsSpread  = lnsMean2 - lnsMean^2 + spreadFloor      # = lns_cond_sd^2 (or lns_sd^2) in Predict.shet3
      DlnsSpread = DlnsMean2 - 2 * lnsMean * DlnsMean
    } else {
      lnsSpread  = numeric(nU)
      DlnsSpread = matrix(0, nU, nc)
    }
    rowIndex = TimeIndex(lnsAge)
    lnsPart  = GaussianNll(lnsObs - lnsMean[rowIndex], lnsWeights, DlnsMean[rowIndex, , drop = FALSE], NULL,
                           lnsSpread[rowIndex], DlnsSpread[rowIndex, , drop = FALSE], NULL, sigmaLns)
    nllLns = lnsPart$nll; gradLns = lnsPart$grad; sigmaLnsOut = lnsPart$sigma
  }
  
  ## ---- time to event ----
  nllTte = 0; gradTte = numeric(nc)
  if (nTte > 0) {
    if (any(!isEvent)) {
      ## censored: log S(t) by log-sum-exp over nodes; d log S = sum_q r_q (1 - sm_q) dx_q, r_q = wq sm_q / S
      logS = LogSumExpColumns(logWeightedSurvival)
      nodePosterior = exp(sweep(logWeightedSurvival, 2, logS))
      DlogS = matrix(0, nU, nc)
      for (q in seq_len(G)) DlogS = DlogS + (nodePosterior[q, ] * oneMinusSurvival[q, ]) * DxList[[q]]
      rowIndex = TimeIndex(tteTime[!isEvent])
      rowWeights = tteWeights[!isEvent]
      nllTte  = nllTte  - sum(rowWeights * logS[rowIndex])
      gradTte = gradTte - colSums(rowWeights * DlogS[rowIndex, , drop = FALSE])
    }
    if (nE > 0) {
      ## events: log[S(t) - S(t + eventWidth)]; floored so a non-decreasing S does not give log(0)
      tinyProbability = 1e-300
      Pfloored = pmax(P, tinyProbability)
      DlogP = DP / Pfloored
      DlogP[P <= tinyProbability, ] = 0
      rowIndex = match(tteTime[isEvent], eventTimesUnique)
      rowWeights = tteWeights[isEvent]
      nllTte  = nllTte  - sum(rowWeights * log(Pfloored[rowIndex]))
      gradTte = gradTte - colSums(rowWeights * DlogP[rowIndex, , drop = FALSE])
    }
  }
  
  ## ---- AMH: mean and spread over all women at that age ----
  nllAmh = 0; gradAmh = numeric(nc); gradAmhsc = 0; sigmaAmhOut = NA_real_
  if (nAmh > 0) {
    if (includeSpread) {
      amhSpread   = H2 - Hu^2 + spreadFloor                # = lnamh_obs_sd^2 in Predict.shet3
      DamhSpread  = DH2 - 2 * Hu * DHu
      DamhSpreadc = DH2c - 2 * Hu * DHuc
    } else {
      amhSpread   = numeric(nU)
      DamhSpread  = matrix(0, nU, nc)
      DamhSpreadc = numeric(nU)
    }
    rowIndex = TimeIndex(amhAge)
    amhPart  = GaussianNll(amhObs - Hu[rowIndex], amhWeights, DHu[rowIndex, , drop = FALSE], DHuc[rowIndex],
                           amhSpread[rowIndex], DamhSpread[rowIndex, , drop = FALSE], DamhSpreadc[rowIndex], sigmaAmh)
    nllAmh = amhPart$nll; gradAmh = amhPart$grad; gradAmhsc = amhPart$gradAmhsc; sigmaAmhOut = amhPart$sigma
  }
  
  ## ---- combine ----
  components = c(lns = nllLns, tte = nllTte, amh = nllAmh)
  objective  = sum(w * components)
  gr = w[1] * gradLns + w[2] * gradTte + w[3] * gradAmh
  ## amhsc enters only the AMH term; reorder to full-vector order (ODE components NA when !fullGrad)
  gr = OutputGradient.shet3(gr, w[3] * gradAmhsc, Np, fullGrad, includeDeltaRise)
  names(gr) = parNames
  if (!is.finite(objective) || any(!is.finite(gr[!is.na(gr)]))) return(fail)
  
  list(objective = objective, gradient = gr, components = components,
       sigma = c(lns = sigmaLnsOut, amh = sigmaAmhOut), n = nPerComponent)
}




Predict.shet3 = function(
    par,                 # full parameter vector (ODE params incl. logrn, logloc, logsc, amhsc)
    basisFunctions,
    fit=NULL,
    lns0     = 12.7,     # mean initial condition
    lns0sd   = 0.5,      # sd of initial condition across women
    gridSize = 9,        # quadrature nodes (use the same value as the fit)
    times    = seq(0, 65, by = 0.5), #problem: menopause does sometimes happen after age 65 but ode will crash...
    slopeLag = round(1/mean(diff(times))),
    hyperPar = c(log(5), 15,log(3)),
    lnLOD    = log(0.02),  # AMH detection limit (log scale)
    beta     = 0.75,       # softness of the detection floor
    epsilon  = 1e-6,
    rtol = 1e-8, atol = 1e-8,
    mc.cores = 1,
    Nsamp=1e3, #internal for computing survival stats
    tooph=Inf,
    oophKill=log(2)
)
{
  ## Population predictions from a fitted parameter vector, computed the same way as in
  ## ode_mse_grad.shet3. Returns
  ##   pop    : one row per time -- the curves the fit compares to data, plus a few extras
  ##   byNode : one row per time and quadrature node (long format, for plotting individual trajectories)
  
  library(KernSmooth)
  
  if(!is.null(fit))
  {
    par = fit[["par"]]
    basisFunctions = fit[["basisFunctions"]]
    lns0   = fit[["lns0"]]
    lns0sd = fit[["lns0sd"]]
    hyperPar = fit[["lossArgs"]][["hyperPar"]]
  } else if (is.null(par) | is.null(basisFunctions)) stop("You must provide par + basisFunctions or a fit")
  
  nb = length(basisFunctions)
  Np = nb + 6                         # ODE parameters (incl. logrn, logrnt, logrns)
  stopifnot(length(par) %in% (Np + 3:4))   # deltaRise (last) optional: absent = 0
  odePar = DynamicPar.shet3(par, nb)       # what the ODE sees: c(ODE parameters, deltaRise)
  
  ## ---- parameters ----
  lnp   = par[1];  p = exp(lnp)
  lnk   = par[2]
  n     = exp(par[3])
  L     = exp(par[Np + 1])            # menopause location (on ln feedback rate)
  S     = exp(par[Np + 2])            # menopause scale
  amhsc = par[Np + 3]                 # AMH offset (log scale)
  rnTimeSlope     = par[Np - 1]       # logrnt
  rnFollicleSlope = par[Np]           # logrns
  menarcheScale= exp(hyperPar[[3]])
  menarcheRise = hyperPar[[1]] + odePar[[Np + 1]]   # hyperparameter + deltaRise
  tcp          = hyperPar[[2]]
  
  ## ---- quadrature over the initial condition ----
  gq    = statmod::gauss.quad.prob(gridSize, "normal", mu = lns0, sigma = lns0sd)
  nodes = gq$nodes
  wq    = gq$weights                  # sum(wq) = 1
  
  ## ---- solve the ODE at each node ----
  state0 = c(lns = NA_real_, aging_total = 0, feedback_total = 0, lnsp = 0, lnsk = 0, lnsn = 0)
  for (i in seq_len(nb)) state0[[sprintf("lnsb%02d", i)]] = 0
  state0[c("lnsrn0", "lnsrn1", "lnsrn2")] = 0
  
  times    = sort(unique(times))
  odeTimes = sort(unique(c(0, times)))  # the ODE must start at 0
  
  if(tooph < 1e3) #allow oophorectomy
  {
    odeTimes = sort(unique(c(0, times,tooph)))
    
    SurgeryEvent <- function(t, state, par,...) {
      state["lns"] <- state["lns"] - oophKill
      return(state)
    }
    
    
    solveNode = function(q) {
      st = state0
      st[["lns"]] = nodes[q]
      out = try(deSolve::ode(y = st, times = odeTimes, func = ode.shet3,
                             parms = odePar, basisFunctions = basisFunctions,
                             hyperPar = hyperPar, rtol = rtol, atol = atol,
                             events = list(func = SurgeryEvent,time = tooph)),
                silent = TRUE)
      if (inherits(out, "try-error"))    return(NULL)
      if (nrow(out) < length(odeTimes))  return(NULL)
      if (anyNA(out))                    return(NULL)
      return(out[match(times, odeTimes), , drop = FALSE])
    }
    
  } else
  {
    solveNode = function(q) {
      st = state0
      st[["lns"]] = nodes[q]
      out = try(deSolve::ode(y = st, times = odeTimes, func = ode.shet3,
                             parms = odePar, basisFunctions = basisFunctions,
                             hyperPar = hyperPar, rtol = rtol, atol = atol),
                silent = TRUE)
      if (inherits(out, "try-error"))    return(NULL)
      if (nrow(out) < length(odeTimes))  return(NULL)
      if (anyNA(out))                    return(NULL)
      
      return(out[match(times, odeTimes), , drop = FALSE])
    }
  }
  
  
  if (mc.cores > 1) {
    nodeOut = parallel::mclapply(seq_len(gridSize), solveNode, mc.cores = mc.cores)
  } else if(mc.cores <0) #debug mode
  {
    print('debug mode')
    nodeOut=solveNode(1)
    print(inherits(nodeOut, "try-error"))
    return(nodeOut)
  }
  else {
    nodeOut = lapply(seq_len(gridSize), solveNode)
  }
  failed = vapply(nodeOut, function(z) is.null(z) || inherits(z, "try-error"), logical(1))
  if (any(failed)) stop("ode failed at node(s) ", paste(which(failed), collapse = ", "),
                        " (lns0 = ", paste(round(nodes[failed], 2), collapse = ", "), ")")
  
  ## ---- per-node quantities, averaged over nodes ----
  nT = length(times)
  surv      = numeric(nT)   # Pr(not yet menopausal)
  menoDens  = numeric(nT)   # density of age at menopause, -d surv / dt
  lnsMean   = numeric(nT)   # unconditional mean log follicles
  lns2      = numeric(nT)   # E[lns^2]
  condNum   = numeric(nT)   # numerator of the conditional mean
  condNum2  = numeric(nT)   # numerator of the conditional mean of lns2
  amhObs    = numeric(nT)   # mean observed log AMH (with detection limit)
  amhObs2    = numeric(nT)
  amhTrue   = numeric(nT)   # mean log AMH without detection limit
  amhObsMeno = numeric(nT) #| meno
  amhTrueMeno = numeric(nT)
  amhObsNoMeno = numeric(nT) #| not meno
  amhTrueNoMeno = numeric(nT)
  amhDetectable = numeric(nT) #binary: is amh detectable i.e. above lod?
  rawAMH    = numeric(nT) #straight from the cow
  agingMean = numeric(nT)   # mean follicle loss rate from aging
  fbMean    = numeric(nT)   # mean follicle loss rate from feedback
  loss_ratio = numeric(nT) #ratio of aging/fb
  agingPer = numeric(nT)   # mean follicle loss rate from aging per S
  fbPer    = numeric(nT)   # mean follicle loss rate from feedback per S
  agingTotal = numeric(nT)   #  mean total follicle loss rate from aging
  fbTotal    = numeric(nT)   # mean total follicle loss rate from feedback
  t1       = numeric(nT)
  t5       = numeric(nT)
  t10       = numeric(nT)
  t50       = numeric(nT)
  t25       = numeric(nT)
  t75       = numeric(nT)
  t90       = numeric(nT)
  t95       = numeric(nT)
  t99       = numeric(nT)
  steepness = numeric(nT)
  poi       = numeric(nT) #menopause before age 40
  eorp      = numeric(nT) #before age 45
  earlym    = numeric(nT) #age 40-45
  normalm   = numeric(nT) #age 45-54
  latem     = numeric(nT) #age 55+
  tmave     = numeric(nT)
  tmsd      = numeric(nT)
  tmcv      = numeric(nT)
  tmicv     = numeric(nT)
  lnamhSlope = numeric(nT)
  ddtlnamh   = numeric(nT)
  ddtlnamhobs   = numeric(nT)
  directList = list()
  directVars=c("lnrn","lnn") #put whatever you want here that uses same naming in ode.shet as here
  for (dv in directVars) directList[[dv]] = numeric(nT)
  byNode    = vector("list", gridSize)
  
  for (q in seq_len(gridSize)) {
    out     = nodeOut[[q]]
    lns     = out[, "lns"]
    lnamh   = out[, "lnamh"]
    y       = out[, "ln_feedback_rate"]
    r       = out[, "r"]
    amhGain = out[, "amhgain"]                  # d lnamh / d lnz
    
    
    ## survival at this node
    x  = (y - L) / S
    sm = stats::plogis(x)
    #tmsamp = sample(out[,"time"],size=Nsamp,replace=Nsamp > nrow(out),prob=stats::dlogis(x))
    if(all(sm>=.99))
    {
      tmsamp = rep(NA_real_,100)
      status = tmsamp
    } else
    {
      #app = approxfun(x=sm,y=out[,"time"],yleft=1,yright=NA)
      app = approxfun(x = sm, y = out[, "time"], yleft = NA, yright = out[1, "time"], ties = mean)
      tmsamp = app(runif(Nsamp,0,1))
      status=1*(!is.na(tmsamp))
      tmsamp[status==0] = out[nrow(out),"time"]+1e-6
      #tmdf[[q]] = data.frame(q=q,w=wq[q],tm=tmsamp,lns0=nodes[q],status=status) 
      #I can't sample properly from this for some reason I don't understand, I guess there's a wq conversion
      
    }
    
    ## d sm / dt by the chain rule (exact, no finite differences):
    ##   y = ln p + log sigma(u) + lns,  u = -n (lnamh - lnk),
    ##   lnamh = m(t) + lnk + log(N/k)(lnz),  lnz = lnp + lns - lnk - lnrn(t, lns),  d lnamh / d lnz = amhGain
    ##   d lnz / dt = (1 - logrns) d lns / dt - logrnt
    u        = -n * (lnamh - lnk)
    dlnsdt   = -exp(r) - p * stats::plogis(u)
    dmdt     = menarcheRise * stats::dlogis((times - tcp) / menarcheScale) / menarcheScale
    dlnzdt   = (1 - rnFollicleSlope) * dlnsdt - rnTimeSlope
    dlnamhdt = dmdt + amhGain * dlnzdt
    dudt     = -n * dlnamhdt
    dydt     = stats::plogis(-u) * dudt + dlnsdt
    dsmdt    = stats::dlogis(x) / S * dydt
    
    surv      = surv     + wq[q] * sm
    menoDens  = menoDens - wq[q] * dsmdt
    lnsMean   = lnsMean  + wq[q] * lns
    lns2      = lns2     + wq[q] * lns^2
    condNum   = condNum  + wq[q] * ( (sm + epsilon) * lns )
    condNum2  = condNum2 + wq[q] * ( (sm + epsilon) * lns^2 )
    
    rawAMH        = rawAMH       + wq[q] * lnamh
    amhObs        = amhObs        + wq[q] * Detection(lnamh + amhsc, lnLOD = lnLOD, beta = beta)
    amhObs2        = amhObs2      + wq[q] * Detection(lnamh + amhsc, lnLOD = lnLOD, beta = beta)^2
    amhTrue       = amhTrue       + wq[q] * (lnamh + amhsc)
    amhObsMeno    = amhObsMeno    + wq[q] * ( (1-sm + epsilon) * Detection(lnamh + amhsc, lnLOD = lnLOD, beta = beta) )
    amhTrueMeno   = amhTrueMeno   + wq[q] * ( (1-sm + epsilon) * (lnamh + amhsc) )
    amhObsNoMeno  = amhObsNoMeno  + wq[q] * ( (sm + epsilon) * Detection(lnamh + amhsc, lnLOD = lnLOD, beta = beta) )
    amhTrueNoMeno = amhTrueNoMeno + wq[q] * ( (sm + epsilon) * (lnamh + amhsc) )
    
    agingMean  = agingMean + wq[q] * exp(r + lns)
    fbMean     = fbMean    + wq[q] * exp(y)
    loss_ratio = loss_ratio + wq[q] * exp(r+lns-y)
    agingPer   = agingPer + wq[q] * exp(r)
    fbPer      = fbPer + wq[q] * exp(y-lns)
    agingTotal = agingTotal + wq[q] * out[,"aging_total"]
    fbTotal    = fbTotal    + wq[q] * out[,"feedback_total"]
    
    t1n  = unname(out[which.min(abs(sm-(1-.01))),"time"])
    t5n  = unname(out[which.min(abs(sm-(1-.05))),"time"])
    t10n = unname(out[which.min(abs(sm-(1-.1))),"time"])
    t25n = unname(out[which.min(abs(sm-(1-.25))),"time"])
    t50n = unname(out[which.min(abs(sm-(1-.5))),"time"])
    t75n = unname(out[which.min(abs(sm-(1-.75))),"time"])
    t90n = unname(out[which.min(abs(sm-(1-.90))),"time"])
    t95n = unname(out[which.min(abs(sm-(1-.95))),"time"])
    t99n = unname(out[which.min(abs(sm-(1-.99))),"time"])
    t50       = t50 + wq[q] * t50n
    t25       = t25 + wq[q] * t25n
    t75       = t75 + wq[q] * t75n
    t1       = t1 + wq[q] * t1n 
    t5       = t5 + wq[q] * t5n 
    t10      = t10 + wq[q] * t10n 
    t90       = t90 + wq[q] * t90n
    t95       = t95 + wq[q] * t95n
    t99       = t99 + wq[q] * t99n
    steepness = steepness+ wq[q] * t50n/(t25n-t75n)
    
    #tmaven = mean(tmsamp)
    #tmave = tmave + wq[q] * tmaven
    tmaven = tryCatch(unname(summary(survfit(Surv(tmsamp,status)~1), rmean = rmeanMax)$table["rmean"]),error=function(e){return(NA)})
    tmave = tmave + wq[q] * tmaven
    tmsdn = sd(tmsamp)
    tmsd  = tmsd  + wq[q] * tmsdn
    tmcv  = tmcv  + wq[q] * tmsdn/tmaven
    tmicv = tmicv  + wq[q] * tmaven/tmsdn
    
    poin      = 1-sm[which.min(abs(out[,"time"]-40))]
    eorpn     = 1-sm[which.min(abs(out[,"time"]-45))]
    #earlyn    = 1-sm[which.min(abs(out[,"time"]-45))] #idk why I did this, replaced it now
    #normaln   = 1-sm[which.min(abs(out[,"time"]-55))]
    earlyn    = sm[which.min(abs(out[,"time"]-40))]-sm[which.min(abs(out[,"time"]-45))]
    normaln   = sm[which.min(abs(out[,"time"]-45))]-sm[which.min(abs(out[,"time"]-55))]
    laten     = sm[which.min(abs(out[,"time"]-55))]
    poi       = poi + wq[q] * poin
    eorp      = eorp + wq[q] * eorpn
    earlym    = earlym + wq[q] * (earlyn-poin)
    normalm   = normalm + wq[q] * (normaln-earlyn)
    latem     = latem + wq[q] * laten
    
    ddtlnamhn = locpoly(x=times,y=lnamh,drv=1,bandwidth=.5)
    ddtlnamhn = approxfun(x=ddtlnamhn$x,y=ddtlnamhn$y)(times)
    ddtlnamh  = ddtlnamh + wq[q] * ddtlnamhn
    
    ddtlnamhobsn = locpoly(x=times,y=amhObs,drv=1,bandwidth=.5)
    ddtlnamhobsn = approxfun(x=ddtlnamhobsn$x,y=ddtlnamhobsn$y)(times)
    ddtlnamhobs  = ddtlnamhobs + wq[q] * ddtlnamhobsn
    
    #lnamhSlopen = locpoly(x=times,y=lnamh,drv=1,degree = 1,bandwidth=1/sqrt(12)) #1/sqrt(12) ~ 1 year
    #lnamhSlopen = approxfun(x=lnamhSlopen$x,y=lnamhSlopen$y)(times)
    lnamhSlopen = c(diff(lnamh,lag=slopeLag)/diff(times,lag=slopeLag),rep(NA,slopeLag))
    lnamhSlope  = lnamhSlope + wq[q] * lnamhSlopen
    
    
    byNode[[q]] = data.frame(t = times, node = q, lns0 = nodes[q], weight = wq[q],
                             lns = lns, surv = sm, lnamh = lnamh + amhsc,raw_amh=lnamh,
                             amh_gain = amhGain, lnrn = out[, "lnrn"],
                             r = r, lnamhSlope=lnamhSlopen,ddtlnamh=ddtlnamhn,ddtlnamhobs=ddtlnamhobsn,
                             aging_rate = exp(r + lns), feedback_rate = exp(y),
                             loss_ratio = exp(r + lns-y),
                             aging_rate_per_s = exp(r), feedback_rate_per_s =  exp(y-lns),
                             agingTotal = out[,"aging_total"], fbTotal= out[,"feedback_total"],
                             poi=poin,eorp=eorpn,earlym=earlyn-poin,normalm=normaln-earlyn,latem=laten,
                             t25=t25n,t50=t50n,t75=t75n,steepness=t50n/(t25n-t75n),
                             t1=t1n,t5=t5n,t10=t10n,t90=t90n,t95=t95n,t99=t99n,
                             tm=tmaven,tmsd=tmsdn,tmcv=tmsdn/tmaven,tmicv=tmaven/tmsdn
    )
    
    for (dv in directVars) 
    {
      directList[[dv]] = directList[[dv]] + wq[q]*out[, dv]
      byNode[[q]][,dv] = out[, dv]
    }
  }
  
  lns_cond = condNum / (surv + epsilon)
  lns_cond2 = condNum2 / (surv + epsilon)
  amhObsMeno = amhObsMeno / (1-surv + epsilon)
  amhTrueMeno = amhTrueMeno / (1-surv + epsilon)
  amhObsNoMeno = amhObsNoMeno / (surv + epsilon)
  amhTrueNoMeno = amhTrueNoMeno / (surv + epsilon)
  pop = data.frame(t              = times,
                   surv           = surv,                     # compared to tmRef[, "s"]
                   meno_density   = menoDens,
                   lns_cond       = lns_cond, # compared to log(follicles)
                   lns_cond_sd    = sqrt(lns_cond2-lns_cond^2),
                   lns_mean       = lnsMean,
                   lns_sd         = sqrt(lns2-lnsMean^2),
                   lnamh_obs      = amhObs,                   # compared to log(AMH) data
                   lnamh_obs_sd   = sqrt(amhObs2-amhObs^2 + 1e-5), #add small number to prevent nan
                   lnamh_true     = amhTrue,
                   raw_amh        = rawAMH,
                   lnamhSlope = lnamhSlope,ddtlnamh=ddtlnamh,ddtlnamhobs=ddtlnamhobs,
                   lnamhObsMeno=amhObsMeno,lnamhTrueMeno=amhTrueMeno,
                   lnamhObsNoMeno=amhObsNoMeno,lnamhTrueNoMeno=amhTrueNoMeno,
                   r=r,
                   aging_rate     = agingMean,
                   feedback_rate  = fbMean,
                   loss_ratio=loss_ratio,
                   aging_rate_per_s     = agingPer,
                   feedback_rate_per_s  = fbPer,
                   agingTotal = agingTotal,
                   fbTotal = fbTotal,
                   poi=poi,eorp=eorp,earlym=earlym,normalm=normalm,latem=latem,
                   t25=t25,t50=t50,t75=t75,steepness=steepness,
                   t1=t1,t5=t5,t10=t10,t90=t90,t95=t95,t99=t99,
                   tm=tmave,tmsd=tmsd,tmcv=tmcv,tmicv=tmicv
  )
  for (dv in directVars) 
  {
    pop[,dv] = directList[[dv]]
  }
  
  list(pop = pop, byNode = do.call(rbind, byNode), par = par,
       lns0 = lns0, lns0sd = lns0sd, gridSize = gridSize)
}



Fit.shet3 = function(data,                 # lns data, one row per woman (columns lnsAgeCol, folliclesCol)
                     tmRef = NULL,         # hybrid loss only: aggregate survival curve, columns "t" and "s"
                     hdata,                # AMH data (columns ageCol, lnamhCol); rows with missing AMH are dropped
                     ttedata = hdata,      # likelihood only: time-to-event data (columns tCol, statusCol); may be hdata itself
                     lossType = c("hybrid","likelihood"),  # likelihood: individual data (ode_lik_grad.shet3); hybrid: aggregate (ode_hybrid_grad.shet3)
                     lnsAgeCol = "age", folliclesCol = "follicles", lnsWeightCol = NULL,
                     tCol = "stop", statusCol = "status", tteWeightCol = NULL,
                     amhWeightCol = NULL,
                     eventWidth = 1,       #menopause ages reported in whole years: event in [t, t + eventWidth)
                     sigmaLns = 0.15,      #noise sd of log follicles (dnoise in BIC.di); NULL = estimate (profiled MLE)
                     sigmaAmh = 0.3,       #noise sd of log AMH (amhnoise in BIC.di, de Kat 2016); NULL = estimate (profiled MLE)
                     includeSpread = TRUE, #likelihood variance = model's between-woman variance + noise^2, as in BIC.di
                     testData = NULL,      #optional test set: list(data=, ttedata=, hdata=) [likelihood] or list(data=, tmRef=, hdata=) [hybrid]
                     reportBIC = TRUE,     #likelihood only
                     lns0=12.7,
                     lns0sd=.5,
                     gridSize=9,
                     #basis = "poly",
                     basis = "spline",
                     hyperPar=c(log(5),15,log(3)), #menarche effect size, age
                     Nb = NULL, #number of basis functions #default depends on type
                     optimizer= c("NLOPT_GN_MLSL","NLOPT_LD_MMA"), #outer: ODE parameters
                     print_level=0,
                     maxeval=c(2e2,1e2),
                     weights=NULL, #component weights: log(follicles), menopause, AMH; NULL = c(1,1,1) for likelihood, c(1,10,1) for hybrid
                     ret="default",
                     includePred=TRUE,
                     fixHill=TRUE,
                     fixRise=TRUE,      #lock deltaRise at 0 (menarcheRise = hyperPar[1]) unless fixedPar says otherwise
                     deltaRiseBound=3,  #bounds -/+ this on deltaRise if lb/ub lack it; start 0
                     fixedPar=NULL, #names or names + values
                     par0=NULL, #default from PrepBasisFunctions
                     lb=NULL,   #default from PrepBasisFunctions
                     ub=NULL,
                     logrnStart=NULL,   #start for logrn if par0 lacks it; NULL = logp + k (matches old S^1/2 limit)
                     logrnHalfWidth=10, #bounds logrnStart -/+ this, if lb/ub lack logrn
                     logrntBound=0.2,   #bounds -/+ this on logrnt (per year) if lb/ub lack it; start 0
                     logrnsBound=0.9,   #bounds -/+ this on logrns (per unit lns) if lb/ub lack it; start 0
                     basisPar=NULL, #parameters for PrepBasisFunctions
                     innerOpt=TRUE, #nested: optimize logloc, logsc, amhsc for each simulation
                     innerOptimizer="NLOPT_LD_LBFGS",
                     innerMaxeval=200,
                     checkDerivatives=FALSE,
                     huber=Inf, # hybrid only: delta on the lns residual; Inf = plain squares
                     nobs=NULL, #hybrid only: per-age observation counts -> WLS weights
                     ageCol="RIDAGEYR",
                     lnamhCol="LBXAMH", #must already be log(AMH)
                     ageRange=c(20,60), #for hdata (AMH rows)
                     lnLOD=log(0.02),
                     beta=0.75,
                     rtol=1e-8,
                     atol=1e-8,
                     lossFunction=NULL, #NULL = ode_lik_grad.shet3 (likelihood) or ode_hybrid_grad.shet3 (hybrid)
                     conditionalMean=TRUE, #fit to conditional mean E[lns | not meno]
                     mc.cores=1 #for simulation #no reason to go past gridSize
)
{
  #NLOPT_LD_LBFGS #should be better for smooth problems
  #NLOPT_LD_MMA #should be better for sharp discontinuities
  
  force(ttedata)   #its default is the unfiltered hdata, so evaluate it before hdata is filtered below
  lossType = match.arg(lossType)
  if (is.null(weights)) weights = if (lossType == "likelihood") c(1, 1, 1) else c(1, 10, 1)
  if (is.null(lossFunction)) lossFunction = if (lossType == "likelihood") ode_lik_grad.shet3 else ode_hybrid_grad.shet3
  if (lossType == "hybrid" && is.null(tmRef)) stop("lossType = 'hybrid' needs tmRef")
  failObjective = 1e15   #returned when a simulation fails; above any real negative log-likelihood
  
  hdataAll = hdata
  hdata = hdata[!is.na(hdata[, lnamhCol]) & !is.na(hdata[, ageCol]), , drop = FALSE]
  hdata = hdata[hdata[,ageCol] >= ageRange[1] & hdata[,ageCol] <= ageRange[2],,drop=FALSE]
  
  
  bfArgs = list(basis=basis, includePar0=TRUE,basisPar=basisPar)
  if(!is.null(Nb)) bfArgs$Nb = Nb
  bf = do.call(PrepBasisFunctions, bfArgs)
  basisFunctions = bf[["basisFunctions"]]
  
  nb   = length(basisFunctions)
  Np   = nb + 6                  #ODE parameters (outer), incl. logrn, logrnt, logrns
  npar = Np + 4                  #+ logloc, logsc, amhsc (inner) + deltaRise (outer, last)
  iOde = c(1:Np, Np + 4)         #outer: what the ODE sees, c(ODE parameters, deltaRise)
  iIn  = Np + 1:3
  parNames = c("logp", "k", "logn", sprintf("b%02d", seq_len(nb)), "logrn", "logrnt", "logrns", "logloc", "logsc", "amhsc", "deltaRise")
  
  #starting values and bounds
  if(is.null(par0)) par0 = bf[["par0"]]
  if(is.null(lb))   lb   = bf[["lb"]]
  if(is.null(ub))   ub   = bf[["ub"]]
  if(is.null(lb) || is.null(ub)) stop("supply lb and ub (PrepBasisFunctions did not return them)")
  
  ## fill in parameters missing from older layouts:
  ##   length npar - 4: logp, k, logn, b.., logloc, logsc               (PrepBasisFunctions, no amhsc)
  ##   length npar - 3: logp, k, logn, b.., logloc, logsc, amhsc        (PrepBasisFunctions)
  ##   length npar - 2: logp, k, logn, b.., logrn, logloc, logsc, amhsc (a shet2 parameter vector)
  ##   length npar - 1: everything but deltaRise                        (the layout before deltaRise)
  if(is.null(logrnStart)) logrnStart = unname(par0[1] + par0[2])
  AddMissingPar = function(v, rnValues, amhscValue, deltaRiseValue)
  {
    v = unname(v)
    oldNpar = npar - 1          #the layout before deltaRise
    if(length(v) == oldNpar - 4) v = c(v, amhscValue)
    if(length(v) == oldNpar - 3) v = append(v, rnValues, after = Np - 3)
    if(length(v) == oldNpar - 2) v = append(v, rnValues[2:3], after = Np - 2)
    if(length(v) == oldNpar)     v = c(v, deltaRiseValue)
    v
  }
  par0 = AddMissingPar(par0, c(logrnStart, 0, 0), 0, 0)
  lb   = AddMissingPar(lb,   c(logrnStart - logrnHalfWidth, -logrntBound, -logrnsBound), -6, -deltaRiseBound)
  ub   = AddMissingPar(ub,   c(logrnStart + logrnHalfWidth,  logrntBound,  logrnsBound),  6,  deltaRiseBound)
  stopifnot(length(par0) == npar, length(lb) == npar, length(ub) == npar)
  names(par0) = names(lb) = names(ub) = parNames
  
  
  ## ---- fixed parameters ----
  ## par0 holds the fixed values; the optimizers only ever see the free ones
  if(is.character(fixedPar)) fixedPar = par0[fixedPar]                  #names only -> par0 values
  if(fixHill && !("logn" %in% names(fixedPar))) fixedPar = c(fixedPar, logn = unname(par0["logn"]))
  if(fixRise && !("deltaRise" %in% names(fixedPar))) fixedPar = c(fixedPar, deltaRise = 0) #menarcheRise = hyperPar[1]
  unknown = setdiff(names(fixedPar), parNames)
  if(length(unknown) > 0) stop("unknown fixed parameter(s): ", paste(unknown, collapse=", "))
  par0[names(fixedPar)] = fixedPar
  
  isFixed = parNames %in% names(fixedPar)
  freeOde = iOde[!isFixed[iOde]]     #outer optimizer works on these
  freeIn  = iIn[!isFixed[iIn]]       #inner optimizer works on these
  
  
  bad = !isFixed & (par0 < lb | par0 > ub)
  if(any(bad))
  {
    print(data.frame(lb=lb,par0=par0,ub=ub,toosmall = par0 < lb,toobig = par0 > ub))
    stop("par0 outside [lb, ub]")
  }
  
  ## build full vectors from free values (fixed entries come from par0)
  ## (freeOde and freeIn index the full vector; th = c(ODE parameters, deltaRise) is what simulate() takes)
  odeFromFree = function(x) { p = unname(par0); p[freeOde] = x; p[iOde] }                        #length Np + 1
  parFromInner = function(th, ip) { p = unname(par0); p[iOde] = th; p[freeIn] = ip; p }          #length npar
  
  
  opts = list(algorithm = optimizer[1],xtol_rel = 1e-8,maxeval = maxeval[1],print_level=print_level,check_derivatives=F) 
  if(length(optimizer)>1)
  {
    opts = list( algorithm = optimizer[1],maxeval = maxeval[1],xtol_rel = 1e-8,print_level=print_level,
                 local_opts = list(algorithm = optimizer[2],xtol_rel = 1e-8,maxeval = maxeval[2]) ) 
  }
  innerOpts = list(algorithm = innerOptimizer, xtol_rel = 1e-10, ftol_rel = 1e-12, maxeval = innerMaxeval)
  
  #everything LOSS needs besides par and sim
  if (lossType == "likelihood")
  {
    PrepData = function(lnsFrame, tteFrame, amhFrame)
      PrepLikData.shet3(data = lnsFrame, ttedata = tteFrame, hdata = amhFrame,
                        lnsAgeCol = lnsAgeCol, folliclesCol = folliclesCol, lnsWeightCol = lnsWeightCol,
                        tCol = tCol, statusCol = statusCol, tteWeightCol = tteWeightCol,
                        ageCol = ageCol, lnamhCol = lnamhCol, amhWeightCol = amhWeightCol,
                        ageRange = ageRange)
    likData   = PrepData(data, ttedata, hdataAll)
    modelArgs = list(basisFunctions = basisFunctions, lns0 = lns0, lns0sd = lns0sd, hyperPar = hyperPar,
                     lnLOD = lnLOD, beta = beta, w = weights, eventWidth = eventWidth,
                     gridSize = gridSize, rtol = rtol, atol = atol, epsilon = 1e-6,
                     conditionalMean = conditionalMean, includeSpread = includeSpread, mc.cores = mc.cores)
    lossArgs  = c(likData, modelArgs, list(sigmaLns = sigmaLns, sigmaAmh = sigmaAmh))
    neededTimes = LikTimes.shet3(likData, eventWidth)
    simArgs   = list(times = neededTimes)
    simulate  = function(th) SimAtTimes.shet3(th, neededTimes, basisFunctions, lns0 = lns0, lns0sd = lns0sd,
                                              hyperPar = hyperPar, gridSize = gridSize, rtol = rtol, atol = atol,
                                              mc.cores = mc.cores)
  } else {
    lossArgs = list(lns=log(data[,"follicles"]), #data
                    age=data[,"age"], #data
                    tmRef=tmRef, #menopause times & probs
                    basisFunctions=basisFunctions,
                    hdata=hdata, #hormone data (AMH)
                    lns0=lns0,
                    lns0sd=lns0sd,
                    hyperPar=hyperPar,
                    ageCol=ageCol,
                    lnamhCol=lnamhCol,
                    lnLOD=lnLOD,
                    beta=beta,
                    w=weights,
                    gridSize=gridSize,
                    nobs=nobs,
                    huber=huber,
                    rtol=rtol,
                    atol=atol,
                    epsilon=1e-6,
                    conditionalMean=conditionalMean
    )
    simArgs = c(lossArgs[c("age","tmRef","basisFunctions","hdata","lns0","lns0sd","hyperPar",
                           "ageCol","lnamhCol","gridSize","rtol","atol")],mc.cores=mc.cores)
    simulate = function(th) do.call(Sim.shet3, c(list(par = th), simArgs))
  }
  
  loss     = function(par, sim = NULL, fullGrad = TRUE) do.call(lossFunction, c(list(par = par, sim = sim, fullGrad = fullGrad), lossArgs))
  
  ## ---- inner problem: logloc, logsc, amhsc for one fixed simulation (no ODE solves) ----
  innerLower = unname(lb[freeIn])    #free inner parameters only
  innerUpper = unname(ub[freeIn])
  innerState = new.env()               #warm start: last inner optimum
  innerState$par = unname(par0[freeIn])
  
  fitInner = function(th, sim)
  {
    #nothing to optimize, everything fixed
    if(length(freeIn) == 0)
      return(list(solution = numeric(0), status = 1,
                  objective = loss(parFromInner(th, numeric(0)), sim, fullGrad = FALSE)$objective))
    
    f = function(ip) {
      ev = loss(parFromInner(th, ip), sim, fullGrad = FALSE)                     #fit free par
      list(objective = ev$objective, gradient = unname(ev$gradient[freeIn]))    #fit free par
    }
    
    #start from the last optimum and from par0; keep the best
    starts = unique(list(innerState$par, unname(par0[freeIn]))) #fit free only
    best = NULL
    for(s0 in starts)
    {
      s0 = pmin(pmax(s0, innerLower), innerUpper)
      o  = try(nloptr::nloptr(x0 = s0, eval_f = f, lb = innerLower, ub = innerUpper, opts = innerOpts), silent = TRUE)
      if(!inherits(o, "try-error") && is.finite(o$objective) && (is.null(best) || o$objective < best$objective)) best = o
    }
    return(best)
  }
  
  ## ---- outer objective ----
  if(innerOpt)
  {
    #profile over the inner parameters; by the envelope theorem the gradient w.r.t. the
    #ODE parameters is the partial gradient at the inner optimum
    outer_f = function(x)
    {
      failOut = list(objective = failObjective, gradient = rep(0, length(x)))
      th  = odeFromFree(x) #use only free parameters                                                       
      sim = simulate(th)
      if(is.null(sim)) return(failOut)
      ib = fitInner(th, sim)
      if(is.null(ib)) { warning("inner optimization failed"); return(failOut) }
      innerState$par = ib$solution
      ev = loss(parFromInner(th, ib$solution), sim, fullGrad = TRUE)             #free par only
      list(objective = ev$objective, gradient = unname(ev$gradient[freeOde]))    #free par only
    }
    free = freeOde #free par only
  } else {
    free = c(freeOde, freeIn) #free par only
    outer_f = function(x)
    {
      p = unname(par0); p[free] = x                                              #free par only
      ev = loss(p)
      list(objective = ev$objective, gradient = unname(ev$gradient[free]))       #free par only
    }
  }
  x0 = unname(par0[free]); lbO = unname(lb[free]); ubO = unname(ub[free])   #free par
  
  print("fitting...")
  if(maxeval[1] < 0) #debug mode
  {
    print("debug mode")
    return(outer_f(x0))
  }
  else op = nloptr::nloptr(x0 = x0, eval_f = outer_f, lb = lbO, ub = ubO, opts = opts)
  
  if(ret=="op") return(op)
  
  ## ---- final evaluation at the solution ----
  if(innerOpt)
  {
    th  = odeFromFree(op$solution)                                               #free par only
    sim = simulate(th)
    if(is.null(sim)) stop("simulation failed at the solution")
    ib  = fitInner(th, sim)
    if(is.null(ib)) stop("inner optimization failed at the solution")
    par = setNames(parFromInner(th, ib$solution), parNames)                      #free par only
    if(ib$status < 0) warning("inner optimizer returned status ", ib$status, " at the solution")
    atBound = abs(par[freeIn] - lb[freeIn]) < 1e-6 | abs(par[freeIn] - ub[freeIn]) < 1e-6
    if(any(atBound)) warning("inner parameter(s) at bound: ", paste(parNames[freeIn][atBound], collapse=", "))
    finalEval = loss(par, sim)
  } else {
    par = setNames(unname(par0), parNames); par[free] = op$solution              #free par only
    finalEval = loss(par)
  }
  objective = finalEval$objective
  
  ## ---- loss report ----
  ## likelihood: total = what was minimized (weighted negative log-likelihood);
  ## components = unweighted negative log-likelihood per data source; sigma = noise sd used (estimated or given)
  lossReport = list(total = objective)
  if (lossType == "likelihood")
  {
    sigmaEstimated = c(lns = is.null(sigmaLns), amh = is.null(sigmaAmh)) & finalEval$n[c("lns", "amh")] > 0
    nFreeParameters = length(freeOde) + length(freeIn) + sum(sigmaEstimated)
    lossReport = list(total              = objective,
                      components         = finalEval$components,
                      weightedComponents = weights * finalEval$components,
                      perObservation     = finalEval$components / pmax(finalEval$n, 1),
                      sigma              = finalEval$sigma,
                      sigmaEstimated     = sigmaEstimated,
                      n                  = finalEval$n,
                      nFreeParameters    = nFreeParameters)
    if (reportBIC)
    {
      ## BIC from the unweighted likelihood; row weights enter as a pseudo-likelihood
      lossReport$BIC = 2 * sum(finalEval$components) + nFreeParameters * log(sum(finalEval$n))
      if (any(weights != 1)) warning("BIC uses the unweighted likelihood, but the fit used component weights != 1, so it is not the maximum-likelihood fit")
    }
  } else if (reportBIC) message("BIC is only reported for lossType = 'likelihood'")
  
  ## ---- optional test set, at the fitted parameters ----
  testReport = NULL
  if (!is.null(testData))
  {
    if (lossType == "likelihood")
    {
      testTte = if (is.null(testData$ttedata)) testData$hdata else testData$ttedata
      testLik = PrepData(testData$data, testTte, testData$hdata)
      ## noise held at the training estimates, so the test loss measures out-of-sample fit only
      TrainingSigma = function(given, estimated) if (!is.na(estimated)) unname(estimated) else given
      testArgs = c(testLik, modelArgs,
                   list(sigmaLns = TrainingSigma(sigmaLns, finalEval$sigma[["lns"]]),
                        sigmaAmh = TrainingSigma(sigmaAmh, finalEval$sigma[["amh"]])))
      testEval = do.call(lossFunction, c(list(par = par, sim = NULL, fullGrad = FALSE), testArgs))
      testReport = list(total              = testEval$objective,
                        components         = testEval$components,
                        weightedComponents = weights * testEval$components,
                        perObservation     = testEval$components / pmax(testEval$n, 1),
                        n                  = testEval$n)
    } else {
      testHdata = testData$hdata[!is.na(testData$hdata[, lnamhCol]) & !is.na(testData$hdata[, ageCol]), , drop = FALSE]
      testHdata = testHdata[testHdata[, ageCol] >= ageRange[1] & testHdata[, ageCol] <= ageRange[2], , drop = FALSE]
      testArgs = lossArgs
      testArgs$lns   = log(testData$data[, "follicles"])
      testArgs$age   = testData$data[, "age"]
      testArgs$tmRef = testData$tmRef
      testArgs$hdata = testHdata
      testArgs["nobs"] = list(NULL)
      testEval = do.call(lossFunction, c(list(par = par, sim = NULL, fullGrad = FALSE), testArgs))
      testReport = list(total = testEval$objective)
    }
  }
  
  res = list(par=par,objective=objective,loss=lossReport,test=testReport,lossType=lossType,
             pr=NULL,op=op,lns0=lns0,lns0sd=lns0sd,basisFunctions=basisFunctions,
             gridSize=gridSize,par0=par0,lb=lb,ub=ub,innerOpt=innerOpt,
             lossArgs=lossArgs,simArgs=simArgs,lossFunction=lossFunction,
             profile=outer_f)
  
  if(includePred) 
  {
    res[["pr"]] = Predict.shet3(fit=res)
  }
  
  return(res) #profile(th): profiled objective & gradient in the ODE parameters (useful for checks)
}



Sim.shet3 = function(par,            # ODE parameters (first Np of the full vector are used, incl. logrn)
                     age,            # data
                     tmRef,          # matrix with columns "t" and "s"
                     basisFunctions,
                     hdata    = agg0,       # hormone data
                     lns0     = 12.7,       # mean initial condition, not fitted
                     lns0sd   = 0.5,        # sd of initial condition across women, not fitted
                     hyperPar = c(log(5), 15,log(3)),
                     ageCol   = "RIDAGEYR",
                     lnamhCol = "LBXAMH",
                     gridSize = 9,          # quadrature nodes; keep FIXED across iterations
                     rtol = 1e-8, 
                     atol = 1e-8,
                     mc.cores=1,
                     tooph=Inf #time of SINGLE oophorectomy
)
{
  ## Solves the ODE at every quadrature node and keeps what ode_mse_grad.shet3 needs.
  ## Nothing here depends on logloc, logsc or amhsc, so one simulation can be reused
  ## for any values of those. Returns NULL (with a warning) if the solver fails.
  
  #drop NAs from hdata (same rule as ode_mse_grad.shet3, so rows line up)
  hdata = hdata[!is.na(hdata[, lnamhCol]) & !is.na(hdata[, ageCol]), , drop = FALSE]
  
  nb = length(basisFunctions)
  Np = nb + 6                                   # ODE parameters (incl. logrn, logrnt, logrns)
  stopifnot(length(par) >= Np)
  odePar = DynamicPar.shet3(par, nb)            # c(ODE parameters, deltaRise): Np + 1 entries
  
  gq    = statmod::gauss.quad.prob(gridSize, "normal", mu = lns0, sigma = lns0sd)
  nodes = gq$nodes
  wq    = gq$weights                            # sum(wq * f(nodes)) = E[f]; sum(wq) = 1
  
  state0 = c(lns = NA_real_, aging_total = 0, feedback_total = 0, lnsp = 0, lnsk = 0, lnsn = 0)
  for (i in seq_len(nb)) state0[[sprintf("lnsb%02d", i)]] = 0
  state0[c("lnsrn0", "lnsrn1", "lnsrn2", "lnsrise")] = 0
  sensCols = c("lnsp", "lnsk", "lnsn", sprintf("lnsb%02d", seq_len(nb)), "lnsrn0", "lnsrn1", "lnsrn2", "lnsrise")   # same order as odePar
  
  tt       = c(0, age, tmRef[, "t"], hdata[, ageCol])
  times    = sort(unique(tt))
  timeInds = match(tt, times)
  
  nA = length(age); nM = nrow(tmRef); nH = nrow(hdata)
  iH = nA + nM + seq_len(nH)
  
  lnk = odePar[2]; n = exp(odePar[3])
  
  if(tooph < 1e3) #you will have an oophorectomy
  {
    SurgeryEvent <- function(t, state, par) {
      state["lns"] <- state["lns"] - log(2)
      return(state)
    }
    FUN = function(nodeLns)
    {
      
      st = state0; st[["lns"]] = nodeLns
      out = try(deSolve::ode(y = st, times = times, func = ode.shet3,
                             parms = odePar, basisFunctions = basisFunctions,
                             hyperPar = hyperPar, rtol = rtol, atol = atol,
                             events = list(func = SurgeryEvent,time = tooph)),
                silent = TRUE)
      
      if (inherits(out, "try-error")) {
        warning("ode failed: ", conditionMessage(attr(out, "condition")))
        return(NULL)
      }
      if (nrow(out) < length(times) || anyNA(out)) {
        warning("ode did not reach all times at node ")
        return(NULL)
      }
      return(out)
    }
  } else
  {
    
    FUN = function(nodeLns)
    {
      st = state0; st[["lns"]] = nodeLns
      out = try(deSolve::ode(y = st, times = times, func = ode.shet3,
                             parms = odePar, basisFunctions = basisFunctions,
                             hyperPar = hyperPar, rtol = rtol, atol = atol),
                silent = TRUE)
      
      if (inherits(out, "try-error")) {
        warning("ode failed: ", conditionMessage(attr(out, "condition")))
        return(NULL)
      }
      if (nrow(out) < length(times) || anyNA(out)) {
        warning("ode did not reach all times at node ")
        return(NULL)
      }
      return(out)
    }
  }
  
  
  if(mc.cores>1)
  {
    library(parallel)
    out = mclapply(nodes,FUN,mc.cores=mc.cores)
  } else
  {
    out = lapply(nodes,FUN)
  }
  
  
  nodeData = vector("list", gridSize)
  for (q in seq_len(gridSize)) {
    if(is.null(out[[q]]))
    {
      warning("ode failed at node ", q)
      return(NULL)
    }
    yh   = out[[q]][timeInds[-1], -1, drop = FALSE]  # rows: age, tmRef t, hdata age
    Slns = yh[, sensCols, drop = FALSE]         # d lns_q / d(ODE params)
    
    ## d lnamh / d theta: through lns (amhGainLns * Slns) plus the explicit terms
    ##   lnp: +amhGain,  lnk: +(1 - amhGain),
    ##   logrn: -amhGain,  logrnt: -amhGain * t,  logrns: -amhGain * lns
    amhGain    = yh[, "amhgain"]
    amhGainLns = yh[, "amhgainlns"]
    rowTimes   = out[[q]][timeInds[-1], "time"]
    Slnamh  = Slns * amhGainLns
    Slnamh[, 1]      = Slnamh[, 1]      + amhGain
    Slnamh[, 2]      = Slnamh[, 2]      + 1 - amhGain
    Slnamh[, Np - 2] = Slnamh[, Np - 2] - amhGain
    Slnamh[, Np - 1] = Slnamh[, Np - 1] - amhGain * rowTimes
    Slnamh[, Np]     = Slnamh[, Np]     - amhGain * yh[, "lns"]
    Slnamh[, Np + 1] = Slnamh[, Np + 1] + stats::plogis((rowTimes - hyperPar[[2]]) / exp(hyperPar[[3]])) - 1   # deltaRise (explicit)
    
    ## d ln_feedback_rate / d theta (ODE params only)
    ##   y = lnp + log sigma(u) + lns,  u = -n (lnamh - lnk)
    u   = -n * (yh[, "lnamh"] - lnk)
    qfb = stats::plogis(-u)                     # d log(sigma(u)) / du
    Sm  = Slns - qfb * n * Slnamh               # via lns and lnamh
    Sm[, 1] = Sm[, 1] + 1                       # log p (direct)
    Sm[, 2] = Sm[, 2] + qfb * n                 # lnk (direct, in u)
    Sm[, 3] = Sm[, 3] + qfb * u                 # log n
    
    nodeData[[q]] = list(lnsq    = yh[, "lns"],
                         y       = yh[, "ln_feedback_rate"],
                         Slns    = Slns,
                         Sm      = Sm,
                         lnamhH  = yh[iH, "lnamh"],
                         SlnamhH = Slnamh[iH, , drop = FALSE])
  }
  rm(out)
  
  list(odePar = odePar, nodeData = nodeData, wq = wq, nodes = nodes,
       nA = nA, nM = nM, nH = nH, gridSize = gridSize, lns0 = lns0, lns0sd = lns0sd)
}