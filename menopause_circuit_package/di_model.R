#dormant-inhibiting model

## Parameter layout
##   full vector: logp, k, logn, b01..bNb, logrn, logrnt, logrns, menoloc, logsc, amhsc, deltaRise
##                (Np = nb + 6 ODE parameters, then 3 inner parameters, then deltaRise).
##                Vectors without deltaRise (length Np + 3, the old layout) still work everywhere: deltaRise = 0.
##   the ODE sees: c(ODE parameters, deltaRise), so deltaRise is par[[nb + 7]] inside ode.di,
##                and menarcheRise = hyperPar[[1]] + deltaRise.

#library(nnet) #needed for multinom

DynamicPar.di = function(par, nb)
{
  ## the parameters the ODE sees: the Np = nb + 6 ODE parameters, then deltaRise (0 if par predates it)
  Np = nb + 6
  if (length(par) == Np + 1) return(par)
  deltaRise = if (length(par) >= Np + 4) unname(par[[Np + 4]]) else 0
  c(par[1:Np], deltaRise = deltaRise)
}


OutputGradient.di = function(dynamicAndInnerGradient, amhscGradient, Np, fullGrad, includeDeltaRise)
{
  ## the losses accumulate gradients in the order (ODE parameters, deltaRise, menoloc, logsc), or only
  ## (menoloc, logsc) when fullGrad = FALSE; this returns them in full-vector order, with amhsc and
  ## deltaRise in place (deltaRise dropped for an old-layout parameter vector)
  if (fullGrad) {
    g = dynamicAndInnerGradient
    out = c(g[1:Np], g[Np + 2], g[Np + 3], amhscGradient, g[Np + 1])
  } else {
    out = c(rep(NA_real_, Np), dynamicAndInnerGradient, amhscGradient, NA_real_)
  }
  if (includeDeltaRise) out else out[1:(Np + 3)]
}


ode.di = function(t, state, par, basisFunctions,hyperPar=c(log(2),14,log(1.4))) {
  
  nb = length(basisFunctions)
  
  #parameters in gradient
  lnp = par[[1]]
  p  = exp(lnp)
  lnk=     par[[2]]
  n  = exp(par[[3]]) #should be ~1
  
  
  #parameters not in gradient
  menarcheScale= exp(hyperPar[[3]]) #should be ~ 2
  tcp          =     hyperPar[[2]]  #should be ~12.5 #may be later
  #menarche rise: hyperparameter plus deltaRise (in the gradient; par[[nb + 7]], 0 if par predates it)
  deltaRise    = if (length(par) >= nb + 7) par[[nb + 7]] else 0
  menarcheRise = hyperPar[[1]] + deltaRise #should be ~5x = log(5) = 1.61
  
  #-lnmenarche goes menarcheRise -> 0 over time
  menarcheShape = stats::plogis((t - tcp) / menarcheScale) - 1   # d lnmenarche / d menarcheRise, in (-1, 0)
  lnmenarche = menarcheRise * menarcheShape # -menarcheRise < lnmenarche < 0
  
  #menarche acts through the feedback threshold: lnk(t) = lnk - lnmenarche(t) >= lnk (higher before menarche)
  #d lnk(t) / d lnk = 1, so the lnk gradient formula below is unchanged; d lnk(t) / d deltaRise = -menarcheShape
  lnk = lnk - lnmenarche
  
  r = 0
  for (i in seq_len(nb)) r = r + par[[i + 3]] * basisFunctions[[i]](t)
  
  #removal rate with time and follicle dependence (after basis functions for compatibility with shet)
  rnTimeSlope     = par[[3+nb+2]]
  rnFollicleSlope = par[[3+nb+3]]
  lnrn = par[[3+nb+1]] + rnTimeSlope*t/10 + rnFollicleSlope*state[["lns"]]   #rnTimeSlope is per decade
  
  #feedback depends on follicles (with menarche modulation); AMH is only an observable
  #menarche term is by inverting feedback for lnamh
  ## fb = sigma(u), u = -n (lns - lnk(t)); AMH still gets exp(+lnmenarche) <= 1
  u          = -n * (state[["lns"]] - lnk)
  lnfb = stats::plogis(u, log.p = T)
  fb   = exp(lnfb)
  pfb  = exp(lnp + stats::dlogis(u, log = T))   # p dlogis(u); log form avoids underflow late in life
  
  #observable: 
  #lnmenarche here makes no sense to me but it fits (why doesn't it cancel out?)
  #note the SN model gives ~sqrt(lnmenarche) dependence (AMH goes down, N goes up)
  #so why not log(2)/2???? (the log(2) comes from a separate experiment)
  #CLAUDE PLEASE PROPAGATE THIS CHANGE THROUHOUT (add lnp)
  lnamh = lnmenarche+stats::plogis(u, log.p = T)+state[["lns"]]-lnrn+lnp
  #lnamh = stats::plogis(u, log.p = T)+state[["lns"]]-lnrn #notably worse
  ##### TO DO ADD p to AMH OR FIGURE OUT WHY NOT #######3
  
  dlns   = -exp(r) - p * fb
  dfdlns = n * pfb                                  # df/dlns  (du/dlns = -n)
  
  ## sensitivities: d(lns_theta)/dt = dfdlns * lns_theta + explicit d f / d theta
  ## lnrn does not enter the dynamics, so the rn sensitivities stay 0 (lnrn only shifts the observable)
  gr = c(
    dfdlns * state[["lnsp"]] - exp(lnp + lnfb),                     #d/dlogp
    dfdlns * state[["lnsk"]] - n * pfb,                             #d/dlnk   (du/dlnk = n)
    dfdlns * state[["lnsn"]] + n * (state[["lns"]] - lnk) * pfb     #d/dlogn  (du/dlogn = u)
  )
  
  for (i in seq_len(nb)) {
    gr[i + 3] = dfdlns * state[[sprintf("lnsb%02d", i)]] - exp(r) * basisFunctions[[i]](t)
  }
  gr[nb + 4] = dfdlns * state[["lnsrn0"]]               #d/dlogrn
  gr[nb + 5] = dfdlns * state[["lnsrn1"]]               #d/dlogrnt
  gr[nb + 6] = dfdlns * state[["lnsrn2"]]               #d/dlogrns
  #d/ddeltaRise, only when the caller carries that sensitivity state: du/ddeltaRise = -n * menarcheShape
  if ("lnsrise" %in% names(state)) gr[nb + 7] = dfdlns * state[["lnsrise"]] + n * pfb * menarcheShape
  
  
  ln_aging_rate_per_s    = r
  ln_aging_rate          = ln_aging_rate_per_s+state[["lns"]]
  aging_rate             = exp(ln_aging_rate)
  ln_feedback_rate_per_s = lnp+lnfb
  ln_feedback_rate       = ln_feedback_rate_per_s+state[["lns"]]
  feedback_rate          = exp(ln_feedback_rate)
  ln_loss_ratio          = ln_aging_rate-ln_feedback_rate
  #total_rate             = aging_rate+feedback_rate
  ln_total_rate          = log(aging_rate+feedback_rate)
  #total_rate_per_s       = aging_rate_per_s+feedback_rate_per_s
  ln_total_rate_per_s    = log(exp(ln_aging_rate_per_s)+exp(ln_feedback_rate_per_s))
  
  dlnmenarchedt = menarcheRise * stats::dlogis((t - tcp) / menarcheScale) / menarcheScale
  dudt     = -n * (dlns + dlnmenarchedt)
  dydt     = stats::plogis(-u) * dudt + dlns
  
  
  
  list(c(dlns,aging=aging_rate,feedback=feedback_rate, gr),aging_rate=aging_rate,feedback_rate=feedback_rate,
       ln_aging_rate=ln_aging_rate,ln_aging_rate_per_s=ln_aging_rate_per_s,ln_feedback_rate_per_s=ln_feedback_rate_per_s,
       ln_loss_ratio=ln_loss_ratio,ln_total_rate=ln_total_rate,ln_total_rate_per_s=ln_total_rate_per_s,
       ln_feedback_rate=ln_feedback_rate,lnamh=lnamh,r=r,lnmenarche=lnmenarche,lnrn=lnrn,dydt=dydt)
}


ode.int.di = function(t, state, par, basisFunctions,
                      intStart=0,intStop=1e4,intPar=rep(0,10),intBPar=rep(0,100),
                      hyperPar=c(log(2),14,log(1.4))) {
  
  nb = length(basisFunctions)
  
  
  intervene = 1*(t >= intStart & t < intStop)
  lnp = par[[1]]+intPar[[1]]*intervene
  p      = exp(lnp) #dp
  lnk    = par[[2]]+intPar[[2]]*intervene #dlnk
  n      = exp(par[[3]]+intPar[[3]]*intervene) #dn
  rs     = (intPar[[4]]*intervene) #*(abs(intPar[[5]]) > 1e-8) #kill s
  tshifted = t - intPar[[5]]*intervene #shift time for basis
  #tscaled     = tshifted*(1+intPar[[6]]*intervene) #scale time for basis
  tscaled     = tshifted*exp(intPar[[6]]*intervene) #scale time for basis
  
  #parameters not in gradient
  menarcheScale= exp(hyperPar[[3]]) #should be ~ 2
  deltaRise    = if (length(par) >= nb + 7) par[[nb + 7]] else 0   # as in ode.di
  menarcheRise = hyperPar[[1]] + deltaRise #should be ~5x = log(5) = 1.61
  tcp          =     hyperPar[[2]]  #should be ~12.5 #may be later
  
  r = 0
  #for (i in seq_len(nb)) r = r + par[[i + 3]] * basisFunctions[[i]](t)
  for (i in seq_len(nb)) r = r + (par[[i + 3]] + intBPar[[i]]*intervene) * basisFunctions[[i]](tscaled)
  
  
  #removal rate with time and follicle dependence (after basis functions for compatibility with shet)
  rnTimeSlope     = par[[3+nb+2]]
  rnFollicleSlope = par[[3+nb+3]]
  lnrn = par[[3+nb+1]] + intPar[[7]]*intervene + rnTimeSlope*t/10 + rnFollicleSlope*state[["lns"]]   #rnTimeSlope is per decade
  
  #feedback depends on follicles (with menarche modulation); AMH is only an observable
  #menarche term is by inverting feedback for lnamh
  ## menarche acts through the feedback threshold, as in ode.di: lnk(t) = lnk - lnmenarche(t)
  dlnamh = intPar[[8]]*intervene
  lnmenarche = menarcheRise * (stats::plogis((t - tcp) / menarcheScale) - 1)
  lnk= lnk - lnmenarche - dlnamh
  u          = -n * (state[["lns"]] - lnk )
  lnfb = stats::plogis(u, log.p = T)
  fb   = exp(lnfb)
  pfb  = exp(lnp + stats::dlogis(u, log = T))   # p dlogis(u); log form avoids underflow late in life
  
  #observable:
  #CLAUDE PLEASE PROPAGATE THIS CHANGE THROUHOUT (add lnp)
  lnamh = dlnamh+lnmenarche+stats::plogis(u, log.p = T)+state[["lns"]]-lnrn+lnp
  #lnamh = lnamh+intPar[[1]]*intervene #TO DO ADD p to AMH OR FIGURE OUT WHY NOT
  
  dlns   = -exp(r) - p * fb - rs
  dfdlns = n * pfb                                  # df/dlns  (du/dlns = -n)
  
  #don't bother computing gradient (one zero per sensitivity state: everything after lns, aging_total, feedback_total)
  gr = rep(0, length(state) - 3)
  
  
  ln_aging_rate_per_s    = r
  ln_aging_rate          = ln_aging_rate_per_s+state[["lns"]]
  aging_rate             = exp(ln_aging_rate)
  ln_feedback_rate_per_s = lnp+lnfb
  ln_feedback_rate       = ln_feedback_rate_per_s+state[["lns"]]
  feedback_rate          = exp(ln_feedback_rate)
  ln_loss_ratio          = ln_aging_rate-ln_feedback_rate
  #total_rate             = aging_rate+feedback_rate
  ln_total_rate          = log(aging_rate+feedback_rate)
  #total_rate_per_s       = aging_rate_per_s+feedback_rate_per_s
  ln_total_rate_per_s    = log(exp(ln_aging_rate_per_s)+exp(ln_feedback_rate_per_s))
  
  dlnmenarchedt = menarcheRise * stats::dlogis((t - tcp) / menarcheScale) / menarcheScale
  dudt     = -n * (dlns + dlnmenarchedt)
  dydt     = stats::plogis(-u) * dudt + dlns
  
  list(c(dlns,aging=aging_rate,feedback=feedback_rate, gr),aging_rate=aging_rate,feedback_rate=feedback_rate,
       ln_aging_rate=ln_aging_rate,ln_aging_rate_per_s=ln_aging_rate_per_s,ln_feedback_rate_per_s=ln_feedback_rate_per_s,
       ln_loss_ratio=ln_loss_ratio,ln_total_rate=ln_total_rate,ln_total_rate_per_s=ln_total_rate_per_s,
       ln_feedback_rate=ln_feedback_rate,lnamh=lnamh,r=r,lnmenarche=lnmenarche,lnrn=lnrn,dydt=dydt)
}


ode_hybrid_grad.di = function(par,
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
                              sim      = NULL,       # output of Sim.di at par[1:Np]; NULL = simulate here
                              fullGrad = TRUE,       # FALSE: only menoloc, logsc, amhsc gradient (rest NA)
                              conditionalMean=TRUE, #fit to conditional mean p(lns|not meno)
                              retType="all", #set to loss to get loss+weights
                              t0=0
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
  iIn      = Np + 1:3                           # menoloc, logsc, amhsc
  parNames = c("logp", "k", "logn", sprintf("b%02d", seq_len(nb)), "logrn", "logrnt", "logrns", "menoloc", "logsc", "amhsc",
               if (includeDeltaRise) "deltaRise")
  fail     = list(objective = 1e6, gradient = setNames(rep(0, npar), parNames))
  
  nA = length(age); nM = nrow(tmRef); nH = nrow(hdata); nR = nA + nM + nH
  iA = seq_len(nA); iM = nA + seq_len(nM)
  
  ## ---- simulation: supplied, or computed here ----
  if (is.null(sim)) {
    sim = Sim.di(par, age = age, tmRef = tmRef, basisFunctions = basisFunctions,
                 hdata = hdata, lns0 = lns0, lns0sd = lns0sd, hyperPar = hyperPar,
                 ageCol = ageCol, lnamhCol = lnamhCol, gridSize = gridSize,
                 rtol = rtol, atol = atol,t0=t0)
    if (is.null(sim)) return(fail)
  } else {
    if (!isTRUE(all.equal(unname(sim$odePar), unname(DynamicPar.di(par, nb)), tolerance = 1e-4)))
    {
      print("supplied par:")
      print(DynamicPar.di(par, nb))
      print("sim par:")
      print(sim$odePar)
      stop("sim was computed at different ODE parameters than par[1:Np]") 
    }
    if (sim$nA != nA || sim$nM != nM || sim$nH != nH || sim$gridSize != gridSize ||
        sim$lns0 != lns0 || sim$lns0sd != lns0sd)
      stop("sim does not match the data, gridSize, lns0 or lns0sd passed here")
  }
  nodeData = sim$nodeData
  wq       = sim$wq
  
  ## fixed per-age WLS weights (multiply the model-dependent survival weight)
  nu = if (is.null(nobs)) rep(1, nA) else nobs / mean(nobs)
  
  L = par[Np + 1]; S = exp(par[Np + 2]); amhsc = par[Np + 3]   # L may be negative
  nc = if (fullGrad) Np + 3 else 2              # columns of the D* matrices: ODE params, deltaRise, menoloc, logsc (amhsc apart)
  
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
    dLS = cbind(-d / S,                         # menoloc (L itself, so dx/dL = -1/S)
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
      cbind(nd$Sm[iM, , drop = FALSE] / S, -1 / S, -(nd$y[iM] - L) / S)
    } else {
      cbind(rep(-1 / S, nM), -(nd$y[iM] - L) / S)
    }
    
    ## numerator of the conditional mean
    
    ps = sm + epsilon
    A  = A  + wq[q] * ps * nd$lnsq
    DA = DA + wq[q] * (Dsm * nd$lnsq + ps * SX)
    
    
    ## AMH with detection limit, applied per woman before averaging
    ## lnamh = lnmenarche(t) + log sigma(u) + lns - lnrn(t, lns) + lnp, u = -n (lns - lnk + lnmenarche(t));
    ## its full theta-derivative comes from Sim.di (SlnamhH)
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
  
  
  if(grepl("comp",tolower(retType)))
  {
    e  = c(mean(follicleWeight * rho), mean(devM), mean(rH^2))
    return(list(w=w,e=e))
  } else if (grepl("loss",tolower(retType)))
  {
    return( w[1] * mean(follicleWeight * rho) + w[2] * mean(devM) + w[3] * mean(rH^2) )
  }
  
  e  = w[1] * mean(follicleWeight * rho) + w[2] * mean(devM) + w[3] * mean(rH^2)
  
  
  ## ---- gradient (vector * matrix recycles down rows, so each row is scaled) ----
  gr = w[1] * colMeans(rho * DfollicleWeight - follicleWeight * rhop * DfollicleModelMean) +
    w[2] * colMeans(DdevM) +
    w[3] * colMeans(-2 * rH * DHhat)
  ## amhsc enters only the AMH term; reorder to full-vector order (ODE components NA when !fullGrad)
  gr = OutputGradient.di(gr, w[3] * mean(-2 * rH * DHc), Np, fullGrad, includeDeltaRise)
  names(gr) = parNames
  
  list(objective = e, gradient = gr)
}



## ===========================================================================
## Individual-level likelihood for the di model
##
## Three data sources, summed as independent terms (a composite likelihood: the time-to-event and
## AMH rows may be the same women, but their correlation through lns0 is ignored):
##   lns : log follicle counts, one row per woman (different women from the other two sources)
##         lns_i ~ N( mu(a_i), v(a_i) + sigmaLns^2 ),  mu = E[lns | not menopausal at a_i]  (conditionalMean = TRUE),
##         v = Var[lns | not menopausal at a_i] across women (lns_cond_sd^2 in Predict.di)
##   tte : menopause time-to-event, (t_i, status_i)
##         status 0, censored at t_i:                         log S(t_i)
##         status 1, menopause reported in whole years at t_i: log[ S(t_i) - S(t_i + eventWidth) ]
##   amh : observed log AMH at age a_i (rows with missing AMH are dropped beforehand)
##         lnamh_i ~ N( H(a_i), vH(a_i) + sigmaAmh^2 ),  H = E[ Detection(lnamh + amhsc) ]  (unconditional),
##         vH = its variance across women (lnamh_obs_sd^2 in Predict.di)
## S, mu, v, H and vH average over the Gauss-Hermite nodes of the initial condition lns0; v and vH include the
## same 1e-5 as Predict.di. includeSpread = FALSE drops v and vH (variance = sigma^2 only).
##
## Noise: defaults are BIC.di's literature values (sigmaLns = 0.15, sigmaAmh = 0.3), held fixed.
##        NULL -> estimated at every evaluation (the joint MLE; 1-D optimization when the spread is included).
## Weights: per-row weights, normalized to mean 1 within each data source (PrepLikData.di);
##          w = c(lns, tte, amh) multiplies whole components.
## The objective is a negative log-likelihood summed over rows (not a mean).
## ===========================================================================


LogSumExpColumns = function(logMatrix)
{
  ## log(colSums(exp(logMatrix))) without overflow; a column that is all -Inf gives -Inf
  columnMax = apply(logMatrix, 2, max)
  finiteMax = ifelse(is.finite(columnMax), columnMax, 0)
  ifelse(is.finite(columnMax), finiteMax + log(colSums(exp(sweep(logMatrix, 2, finiteMax)))), -Inf)
}


LogDiffPlogis = function(xStart, xEnd)
{
  ## log[plogis(xStart) - plogis(xEnd)] for xStart > xEnd, stable for any magnitudes:
  ##   plogis(a) - plogis(b) = plogis(a) plogis(-b) (1 - exp(-(a - b)))
  ## -Inf where xStart <= xEnd (no probability in the interval)
  gap = xStart - xEnd
  ifelse(gap > 0,
         stats::plogis(xStart, log.p = TRUE) + stats::plogis(-xEnd, log.p = TRUE) + log(-expm1(-pmax(gap, 1e-300))),
         -Inf)
}


DiffPlogis = function(xStart, xEnd)
{
  ## plogis(xStart) - plogis(xEnd), without cancellation when both are close to 1
  bothPositive = pmin(xStart, xEnd) > 0
  ifelse(bothPositive,
         stats::plogis(-xEnd) - stats::plogis(-xStart),
         stats::plogis(xStart) - stats::plogis(xEnd))
}


LikTimes.di = function(likData, eventWidth = 1)
{
  ## every time the likelihood evaluates the model at
  c(likData$lnsAge,
    likData$tteTime,
    likData$tteTime[likData$tteStatus == 1] + eventWidth,
    likData$amhAge)
}


PrepLikData.di = function(data = NULL,        # lns data, one row per woman
                          ttedata = NULL,     # time-to-event data
                          hdata = NULL,       # AMH data
                          lnsAgeCol = "age", folliclesCol = "follicles", lnsWeightCol = NULL,
                          tCol = "t", statusCol = "status", tteWeightCol = NULL,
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
    keep =!is.na(ages) & !is.na(lnamhValues) & !is.na(weightValues) & weightValues > 0 &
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


SimAtTimes.di = function(par,            # ODE parameters (first Np of the full vector are used)
                         times,          # any times; each unique time is solved for once
                         basisFunctions,
                         lns0     = 12.7,
                         lns0sd   = 0.5,
                         hyperPar = c(log(5), 15, log(3)),
                         gridSize = 9,
                         rtol = 1e-8,
                         atol = 1e-8,
                         t0=0,
                         mc.cores = 1)
{
  ## Like Sim.di, but at an arbitrary set of times, stored once per unique time.
  ## Per node: lns, ln feedback rate y, lnamh, and their sensitivities to the ODE parameters.
  ## Returns NULL (with a warning) if the solver fails.
  nb = length(basisFunctions)
  Np = nb + 6
  stopifnot(length(par) >= Np, all(is.finite(times)), all(times >= 0))
  odePar = DynamicPar.di(par, nb)                   # c(ODE parameters, deltaRise): Np + 1 entries
  
  gq    = statmod::gauss.quad.prob(gridSize, "normal", mu = lns0, sigma = lns0sd)
  nodes = gq$nodes
  wq    = gq$weights
  
  state0 = c(lns = NA_real_, aging_total = 0, feedback_total = 0, lnsp = 0, lnsk = 0, lnsn = 0)
  for (i in seq_len(nb)) state0[[sprintf("lnsb%02d", i)]] = 0
  state0[c("lnsrn0", "lnsrn1", "lnsrn2", "lnsrise")] = 0
  sensCols = c("lnsp", "lnsk", "lnsn", sprintf("lnsb%02d", seq_len(nb)), "lnsrn0", "lnsrn1", "lnsrn2", "lnsrise")   # same order as odePar
  
  uniqueTimes = sort(unique(times))
  odeTimes    = sort(unique(c(t0, uniqueTimes)))     # the ODE must start at 0
  rowsOut     = match(uniqueTimes, odeTimes)
  
  lnk = odePar[2]; n = exp(odePar[3])
  rnFollicleSlope = odePar[Np]                      # logrns
  menarcheShape = stats::plogis((uniqueTimes - hyperPar[[2]]) / exp(hyperPar[[3]])) - 1   # d lnmenarche / d deltaRise
  
  SolveNode = function(nodeLns)
  {
    st = state0; st[["lns"]] = nodeLns
    out = try(deSolve::ode(y = st, times = odeTimes, func = ode.di, parms = odePar,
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
    u    = -n * (yh[, "lns"] - lnk + yh[, "lnmenarche"])   # u = -n (lns - lnk(t)), lnk(t) = lnk - lnmenarche(t)
    qfb  = stats::plogis(-u)                       # d log sigma(u) / du
    
    ## d ln_feedback_rate / d theta:  y = lnp + log sigma(u) + lns  (lnmenarche is parameter-free)
    Sm = Slns * (1 - qfb * n)
    Sm[, 1] = Sm[, 1] + 1                          # log p
    Sm[, 2] = Sm[, 2] + qfb * n                    # lnk
    Sm[, 3] = Sm[, 3] + qfb * u                    # log n
    Sm[, Np + 1] = Sm[, Np + 1] - qfb * n * menarcheShape   # deltaRise: du/ddeltaRise = -n * menarcheShape
    
    ## d lnamh / d theta:  lnamh = lnmenarche(t) + log sigma(u) + lns - lnrn + lnp
    Slnamh = Slns * (1 - qfb * n - rnFollicleSlope)
    Slnamh[, 1]      = Slnamh[, 1]      + 1                  # log p (direct)
    Slnamh[, 2]      = Slnamh[, 2]      + qfb * n            # lnk
    Slnamh[, 3]      = Slnamh[, 3]      + qfb * u            # log n
    Slnamh[, Np - 2] = Slnamh[, Np - 2] - 1                  # logrn
    Slnamh[, Np - 1] = Slnamh[, Np - 1] - uniqueTimes / 10   # logrnt (per decade)
    Slnamh[, Np]     = Slnamh[, Np]     - yh[, "lns"]        # logrns
    Slnamh[, Np + 1] = Slnamh[, Np + 1] + menarcheShape * (1 - qfb * n)   # deltaRise (via lnmenarche and u)
    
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


ode_lik_grad.di = function(par,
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
                           epsilon  = 1e-6,        # floor in the conditional means
                           sim      = NULL,        # output of SimAtTimes.di at par[1:Np]; NULL = simulate here
                           fullGrad = TRUE,        # FALSE: only menoloc, logsc, amhsc gradient (rest NA)
                           conditionalMean = TRUE, # lns mean conditional on not being menopausal
                           includeSpread = TRUE,   # variance = model's between-woman variance at that age + sigma^2
                           mc.cores = 1,
                           retType="all", #set to loss to get loss+weights
                           t0=0
)
{
  ## Negative log-likelihood and its gradient; see the block comment above.
  ## Returns objective (weighted sum), gradient, components (unweighted, per data source),
  ## sigma (estimated or fixed noise sd per source) and n (rows per source).
  nb = length(basisFunctions)
  Np = nb + 6
  stopifnot(length(par) %in% (Np + 3:4))           # deltaRise (last) optional: absent = 0
  includeDeltaRise = length(par) == Np + 4
  parNames = c("logp", "k", "logn", sprintf("b%02d", seq_len(nb)), "logrn", "logrnt", "logrns", "menoloc", "logsc", "amhsc",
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
  neededTimes = LikTimes.di(list(lnsAge = lnsAge, tteTime = tteTime, tteStatus = tteStatus, amhAge = amhAge), eventWidth)
  if (is.null(sim)) {
    sim = SimAtTimes.di(par, neededTimes, basisFunctions, lns0 = lns0, lns0sd = lns0sd, hyperPar = hyperPar,
                        gridSize = gridSize, rtol = rtol, atol = atol, mc.cores = mc.cores,t0=t0)
    if (is.null(sim)) return(fail)
  } else {
    if (!isTRUE(all.equal(unname(sim$odePar), unname(DynamicPar.di(par, nb)), tolerance = 0)))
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
  
  L = par[Np + 1]; S = exp(par[Np + 2]); amhsc = par[Np + 3]   # L may be negative
  nc = if (fullGrad) Np + 3 else 2              # gradient columns: ODE params + deltaRise + menoloc + logsc (amhsc handled apart)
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
  logWeightedInterval = matrix(-Inf, G, nE)                       # log(wq [sm_q(t) - sm_q(t + eventWidth)])
  DlogIntervalList    = vector("list", G)                         # d log[sm_q(t) - sm_q(t + eventWidth)] / d theta
  
  for (q in seq_len(G)) {
    nd  = sim$nodeData[[q]]
    x   = (nd$y - L) / S
    sm  = stats::plogis(x)                                        # Pr(not yet menopausal) at this node
    smc = stats::plogis(x, lower.tail = FALSE)                    # 1 - sm, computed accurately
    d   = stats::dlogis(x)
    Dx  = if (fullGrad) cbind(nd$Sm / S, -1 / S, -(nd$y - L) / S) else cbind(rep(-1 / S, nU), -(nd$y - L) / S)
    Dsm = d * Dx
    SX  = if (fullGrad) cbind(nd$Slns,   0, 0) else 0             # d lns / d theta, padded
    SXH = if (fullGrad) cbind(nd$Slnamh, 0, 0) else 0             # d lnamh / d theta, padded
    
    W0  = W0  + wq[q] * (sm + epsilon)
    DW0 = DW0 + wq[q] * Dsm
    A  = A   + wq[q] * (sm + epsilon) * nd$lnsq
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
      ## log[sm(a) - sm(b)] = log sigma(xa) + log sigma(-xb) + log(1 - exp(-(xa - xb)));
      ## its gradient: sigma(-xa) dxa - sigma(xb) dxb + (dxa - dxb) / expm1(xa - xb)
      xStart = x[jEventStart]; xEnd = x[jEventEnd]
      gap = xStart - xEnd
      logWeightedInterval[q, ] = log(wq[q]) + LogDiffPlogis(xStart, xEnd)
      DxStart = Dx[jEventStart, , drop = FALSE]; DxEnd = Dx[jEventEnd, , drop = FALSE]
      inverseExpm1 = ifelse(gap > 0, 1 / expm1(pmax(gap, 1e-300)), 0)
      DlogIntervalList[[q]] = stats::plogis(-xStart) * DxStart - stats::plogis(xEnd) * DxEnd +
        inverseExpm1 * (DxStart - DxEnd)
    }
  }
  
  ## Gaussian negative log-likelihood for one component, each row ~ N(mean_i, spread_i + sigma^2):
  ## spread_i = model's between-woman variance at that age (as in BIC.di's sdCol), sigma = measurement noise.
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
  spreadFloor = 1e-5   # added to the between-woman variance, as in Predict.di's lns_cond_sd and lnamh_obs_sd
  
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
      lnsSpread  = lnsMean2 - lnsMean^2 + spreadFloor      # = lns_cond_sd^2 (or lns_sd^2) in Predict.di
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
      ## events: log[S(t) - S(t + eventWidth)] by log-sum-exp over nodes, so it never underflows;
      ## d log P = sum_q r_q d log P_q, r_q = wq P_q / P. Only if survival does not fall over the
      ## interval at any node (P = 0) is log P floored at log(1e-300), with zero gradient.
      logP = LogSumExpColumns(logWeightedInterval)
      DlogP = matrix(0, nE, nc)
      hasProbability = is.finite(logP)
      if (any(hasProbability)) {
        nodePosterior = exp(sweep(logWeightedInterval[, hasProbability, drop = FALSE], 2, logP[hasProbability]))
        for (q in seq_len(G))
          DlogP[hasProbability, ] = DlogP[hasProbability, , drop = FALSE] +
            nodePosterior[q, ] * DlogIntervalList[[q]][hasProbability, , drop = FALSE]
      }
      logP[!hasProbability] = log(1e-300)
      rowIndex = match(tteTime[isEvent], eventTimesUnique)
      rowWeights = tteWeights[isEvent]
      nllTte  = nllTte  - sum(rowWeights * logP[rowIndex])
      gradTte = gradTte - colSums(rowWeights * DlogP[rowIndex, , drop = FALSE])
    }
  }
  
  ## ---- AMH: mean and spread over all women at that age ----
  nllAmh = 0; gradAmh = numeric(nc); gradAmhsc = 0; sigmaAmhOut = NA_real_
  if (nAmh > 0) {
    if (includeSpread) {
      amhSpread   = H2 - Hu^2 + spreadFloor                # = lnamh_obs_sd^2 in Predict.di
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
  
  
  if(grepl("comp",tolower(retType)))
  {
    e  = c(lns = nllLns, tte = nllTte, amh = nllAmh)
    return(list(w=w,e=e))
  } else if (grepl("loss",tolower(retType)))
  {
    components = c(lns = nllLns, tte = nllTte, amh = nllAmh)
    return( sum(w * components) )
  }
  
  ## ---- combine ----
  components = c(lns = nllLns, tte = nllTte, amh = nllAmh)
  objective  = sum(w * components)
  gr = w[1] * gradLns + w[2] * gradTte + w[3] * gradAmh
  ## amhsc enters only the AMH term; reorder to full-vector order (ODE components NA when !fullGrad)
  gr = OutputGradient.di(gr, w[3] * gradAmhsc, Np, fullGrad, includeDeltaRise)
  names(gr) = parNames
  if (!is.finite(objective) || any(!is.finite(gr[!is.na(gr)]))) return(fail)
  
  list(objective = objective, gradient = gr, components = components,
       sigma = c(lns = sigmaLnsOut, amh = sigmaAmhOut), n = nPerComponent)
}




Predict.di = function(
    par,                 # full parameter vector (ODE params incl. logrn, menoloc, logsc, amhsc)
    basisFunctions,
    fit=NULL,
    lns0     = 12.7,     # mean initial condition
    lns0sd   = 0.5,      # sd of initial condition across women
    gridSize = 9,        # quadrature nodes (use the same value as the fit)
    times    = seq(0, 75, by = 0.5), #must be at least 75 or else you'll sometimes get very late menopause not counted in tmdf
    slopeLag = round(1/mean(diff(times))),
    hyperPar = c(0*log(2), 14,log(1.4)),
    lnLOD    = log(0.02),  # AMH detection limit (log scale)
    beta     = 0.75,       # softness of the detection floor
    epsilon  = 1e-6,
    rtol = 1e-8, atol = 1e-8,
    mc.cores = 1,
    Nsamp=1e3, #internal for computing survival stats
    RAND=NULL, #random numbers from 0 to 1
    tooph=Inf,
    oophKill=log(2),
    intPar=NULL,
    intStart=0,
    intStop=1e4,
    intBPar = NULL,
    intEvent=NULL,
    intEventPar=c(20,log(2)), #time and par
    t0=0,
    rmeanMax=max(c(75,times))
)
{
  ## Population predictions from a fitted parameter vector, computed the same way as in
  ## ode_mse_grad.di. Returns
  ##   pop    : one row per time -- the curves the fit compares to data, plus a few extras
  ##   byNode : one row per time and quadrature node (long format, for plotting individual trajectories)
  
  library(KernSmooth)
  
  updateRAND=is.null(RAND)
  
  
  interventions = !is.null(intPar) | !is.null(intBPar) | !is.null(intEvent)
  EventFunc=NULL
  eventTime=numeric()
  if(interventions)
  {
    #default values:
    if(is.null(intPar)) intPar=rep(0,10)
    if(is.null(intBPar)) intBPar=rep(0,100)
    
    eventTime=c(intStart,intStop)
    EventFunc=function(t,state,par,...)
    {
      #does nothing, just there to get times to trigger
      return(state)
    }
  }
  
  if(!is.null(intEvent))
  {
    if(interventions) #both types of interventions
    {
      eventTime=sort(c(intStart,intStop,intEventPar[1]))
      performEvent=TRUE
      if(tolower(intEvent)=="sdeath")
      {
        
        EventFunc <- function(t, state, par,...) {
          #kill event:
          #print("event triggered")
          if(any(abs(t - intEventPar[1]) < 1e-8)) state["lns"] <- state["lns"] - intEventPar[2]
          #otherwise just check state
          return(state)
        }
      }
    } else #kill only
    {
      eventTime=intEventPar[1]
      performEvent=TRUE
      if(tolower(intEvent)=="sdeath")
      {
        
        EventFunc <- function(t, state, par,...) {
          #pick event type:
          #print("event triggered")
          state["lns"] <- state["lns"] - intEventPar[2]
          return(state)
        }
      }
    }
    
  }
  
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
  odePar = DynamicPar.di(par, nb)          # what the ODE sees: c(ODE parameters, deltaRise)
  
  ## ---- parameters ----
  lnp   = par[1];  p = exp(lnp)
  lnk   = par[2]
  n     = exp(par[3])
  L     = par[Np + 1]                 # menopause location (on ln feedback rate); may be negative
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
  #odeTimes = sort(unique(c(t0, times)))  # the ODE must start at 0
  eventTime = sort(eventTime[eventTime >= t0 & eventTime <= max(times)])
  odeTimes = sort(unique(c(t0, times, eventTime))) #idk about this...
  
  if(!all(times >= t0)) stop("must have all times >= t0")
  
  if(interventions)
  {
    #if(is.null(EventFunc))  events = NULL
    #else events = list(func = EventFunc,time = eventTime)
    events = list(func = EventFunc,time = eventTime) #update: should always trigger to make sure intStart and intStop are seen
    solveNode = function(q) {
      st = state0
      st[["lns"]] = nodes[q]
      out = try(deSolve::ode(y = st, times = odeTimes, func = ode.int.di,
                             parms = odePar, basisFunctions = basisFunctions,
                             intStart = intStart, intStop = intStop, 
                             intPar = intPar, intBPar = intBPar,
                             hyperPar = hyperPar, rtol = rtol, atol = atol,
                             events = events),
                silent = TRUE)
      if (inherits(out, "try-error"))    return(NULL)
      if (nrow(out) < length(odeTimes))  return(NULL)
      if (anyNA(out))                    return(NULL)
      return(out[match(times, out[,"time"]), , drop = FALSE])
    }
  }
  else if(tooph < 1e3) #allow oophorectomy
  {
    odeTimes = sort(unique(c(0, times,tooph)))
    
    SurgeryEvent <- function(t, state, par,...) {
      state["lns"] <- state["lns"] - oophKill
      return(state)
    }
    
    
    solveNode = function(q) {
      st = state0
      st[["lns"]] = nodes[q]
      out = try(deSolve::ode(y = st, times = odeTimes, func = ode.di,
                             parms = odePar, basisFunctions = basisFunctions,
                             hyperPar = hyperPar, rtol = rtol, atol = atol,
                             events = list(func = SurgeryEvent,time = tooph)),
                silent = TRUE)
      if (inherits(out, "try-error"))    return(NULL)
      if (nrow(out) < length(odeTimes))  return(NULL)
      if (anyNA(out))                    return(NULL)
      return(out[match(times, out[,"time"]), , drop = FALSE])
    }
    
  } else
  {
    
    solveNode = function(q) {
      #print("par:")
      #print(par)
      st = state0
      st[["lns"]] = nodes[q]
      out = deSolve::ode(y = st, times = odeTimes, func = ode.di,
                             parms = odePar, basisFunctions = basisFunctions,
                             hyperPar = hyperPar, rtol = rtol, atol = atol) #debug
      
      out = try(deSolve::ode(y = st, times = odeTimes, func = ode.di,
                             parms = odePar, basisFunctions = basisFunctions,
                             hyperPar = hyperPar, rtol = rtol, atol = atol),
                silent = TRUE)
      if (inherits(out, "try-error"))    return(NULL)
      if (nrow(out) < length(odeTimes))  return(NULL)
      if (anyNA(out))                    return(NULL)
      
      return(out[match(times, out[,"time"]), , drop = FALSE])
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
  amhTrue2   = numeric(nT)  
  amhObsMeno = numeric(nT) #| meno
  amhTrueMeno = numeric(nT)
  amhObsNoMeno = numeric(nT) #| not meno
  amhTrueNoMeno = numeric(nT)
  rawAMH    = numeric(nT) #straight from the cow
  agingMean = numeric(nT)   # mean follicle loss rate from aging
  fbMean    = numeric(nT)   # mean follicle loss rate from feedback
  loss_ratio = numeric(nT) #ratio of aging/fb
  agingPer = numeric(nT)   # mean follicle loss rate from aging per S
  fbPer    = numeric(nT)   # mean follicle loss rate from feedback per S
  agingTotal = numeric(nT)   #  mean total follicle loss rate from aging
  fbTotal    = numeric(nT)   # mean total follicle loss rate from feedback
  lnagingTotal = numeric(nT)   #  mean total follicle loss rate from aging
  lnfbTotal    = numeric(nT)   # mean total follicle loss rate from feedback
  lnTotal     = numeric(nT)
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
  amhDetectable = numeric(nT) #binary: is amh detectable i.e. above lod?
  lnamhSlope = numeric(nT) #1 year slope (approx from claude)
  ddtlnamh   = numeric(nT) #derivative
  ddtlnamhobs   = numeric(nT) #derivative
  directList = list()
  directVars=c("lnrn","ln_feedback_rate","ln_feedback_rate_per_s",
               "ln_aging_rate","ln_aging_rate_per_s","ln_loss_ratio",
               "ln_total_rate","ln_total_rate_per_s"
               ) #put whatever you want here that uses same naming in ode.di as here
  for (dv in directVars) directList[[dv]] = numeric(nT)
  byNode    = vector("list", gridSize)
  
  tmdf = list()
  
  for (q in seq_len(gridSize)) {
    out     = nodeOut[[q]]
    lns     = out[, "lns"]
    lnamh   = out[, "lnamh"]
    y       = out[, "ln_feedback_rate"]
    r       = out[, "r"]
    lnmenarche = out[, "lnmenarche"]            # menarche shift: feedback threshold is lnk - lnmenarche
    
    
    ## survival at this node
    x  = (y - L) / S
    sm = stats::plogis(x)
    #print(sum(is.na(y))) #if you get NAs check S
    #idk about this... won't very high lns have age menopause > max(out[,'time']) ?
    #prob=stats::dlogis(x)
    #prob=c(1-sm[1],-diff(sm),sm[length(sm)])
    #print(prob)
    #tmsamp = sample(c(0,out[,"time"]+runif(nrow(out),0,dt),out[nrow(out),"time"]+1),size=Nsamp,replace=Nsamp > nrow(out),prob=prob)
    #status = 1*(tmsamp < out[nrow(out),"time"]+1e-4)
    #print(sm)
    if(all(sm>=.99))
    {
      tmsamp = rep(NA_real_,100)
      status = tmsamp
    } else
    {
      #app = approxfun(x=sm,y=out[,"time"],yleft=1,yright=NA)
      app = approxfun(x = sm, y = out[, "time"], yleft = NA, yright = out[1, "time"], ties = mean)
      if(updateRAND) RAND = runif(Nsamp,0,1)
      tmsamp = app(RAND)
      status=1*(!is.na(tmsamp))
      tmsamp[status==0] = out[nrow(out),"time"]+1e-6
      #tmdf[[q]] = data.frame(q=q,w=wq[q],tm=tmsamp,lns0=nodes[q],status=status) 
      #I can't sample properly from this for some reason I don't understand, I guess there's a wq conversion
      
    }
    
    ## d sm / dt by the chain rule (exact, no finite differences):
    ##   y = ln p + log sigma(u) + lns,  u = -n (lns - lnk + lnmenarche(t))
    #moved to ode.di
    #u        = -n * (lns - lnk + lnmenarche) 
    #dlnsdt   = -exp(r) - p * stats::plogis(u)
    #dlnmenarchedt = menarcheRise * stats::dlogis((times - tcp) / menarcheScale) / menarcheScale
    #dudt     = -n * (dlnsdt + dlnmenarchedt)
    #dydt     = stats::plogis(-u) * dudt + dlnsdt
    #dsmdt    = stats::dlogis(x) / S * dydt
    dydt = out[, "dydt"]
    dsmdt = stats::dlogis(x) / S * dydt
    
    surv      = surv     + wq[q] * sm
    menoDens  = menoDens - wq[q] * dsmdt
    lnsMean   = lnsMean  + wq[q] * lns
    lns2      = lns2     + wq[q] * lns^2
    condNum   = condNum  + wq[q] * ( (sm + epsilon) * lns )
    condNum2  = condNum2 + wq[q] * ( (sm + epsilon) * lns^2 )
    
    rawAMH        = rawAMH       + wq[q] * lnamh
    amhObs        = amhObs        + wq[q] * Detection(lnamh + amhsc, lnLOD = lnLOD, beta = beta)
    amhObs2       = amhObs2       + wq[q] * Detection(lnamh + amhsc, lnLOD = lnLOD, beta = beta)^2
    amhTrue       = amhTrue       + wq[q] * (lnamh + amhsc)
    amhTrue2      = amhTrue2       + wq[q] * (lnamh + amhsc)^2
    amhObsMeno    = amhObsMeno    + wq[q] * ( (1-sm + epsilon) * Detection(lnamh + amhsc, lnLOD = lnLOD, beta = beta) )
    amhTrueMeno   = amhTrueMeno   + wq[q] * ( (1-sm + epsilon) * (lnamh + amhsc) )
    amhObsNoMeno  = amhObsNoMeno  + wq[q] * ( (sm + epsilon) * Detection(lnamh + amhsc, lnLOD = lnLOD, beta = beta) )
    amhTrueNoMeno = amhTrueNoMeno + wq[q] * ( (sm + epsilon) * (lnamh + amhsc) )
    amhDetectable = amhDetectable + wq[q] * (lnamh + amhsc > lnLOD)
    
    agingMean  = agingMean + wq[q] * exp(r + lns)
    fbMean     = fbMean    + wq[q] * exp(y)
    loss_ratio = loss_ratio + wq[q] * exp(r+lns-y)
    agingPer   = agingPer + wq[q] * exp(r)
    fbPer      = fbPer + wq[q] * exp(y-lns)
    agingTotal = agingTotal + wq[q] * out[,"aging_total"]
    fbTotal    = fbTotal    + wq[q] * out[,"feedback_total"]
    lnagingTotal = lnagingTotal + wq[q] * log(out[,"aging_total"])
    lnfbTotal    = lnfbTotal    + wq[q] * log(out[,"feedback_total"])
    lnTotal     = lnTotal       + wq[q] * (out[,"aging_total"]+out[,"feedback_total"])
    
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
    t1        = t1 + wq[q] * t1n
    t5        = t5 + wq[q] * t5n
    t10       = t10 + wq[q] * t10n
    t90       = t90 + wq[q] * t90n
    t95       = t95 + wq[q] * t95n
    t99       = t99 + wq[q] * t99n
    steepness = steepness+ wq[q] * t50n/(t25n-t75n)
    
    
    #tmaven = tryCatch(unname(summary(survfit(Surv(tmsamp,status)~1), rmean = rmeanMax)$table["rmean"]),error=function(e){return(NA)})
    #quiet version: (otherwise you get an annoying warning that doesn't really matter, you get NA regardless)
    tmaven = if(all(is.na(status))) NA else tryCatch(unname(summary(survfit(Surv(tmsamp,status)~1), rmean = rmeanMax)$table["rmean"]),error=function(e){return(NA)})
    tmave = tmave + wq[q] * tmaven
    tmsdn = sd(tmsamp)
    tmsd  = tmsd  + wq[q] * tmsdn
    tmcv  = tmcv  + wq[q] * tmsdn/tmaven
    tmicv = tmicv  + wq[q] * tmaven/tmsdn
    
    
    poin      = 1-sm[which.min(abs(out[,"time"]-40))]
    eorpn     = 1-sm[which.min(abs(out[,"time"]-45))]
    earlyn    = sm[which.min(abs(out[,"time"]-40))]-sm[which.min(abs(out[,"time"]-45))]
    normaln   = sm[which.min(abs(out[,"time"]-45))]-sm[which.min(abs(out[,"time"]-55))]
    #earlyn    = 1-sm[which.min(abs(out[,"time"]-45))] #idk why I had this? changed it
    #normaln   = 1-sm[which.min(abs(out[,"time"]-55))]
    laten     = sm[which.min(abs(out[,"time"]-55))]
    poi       = poi + wq[q] * poin
    eorp      = eorp + wq[q] * eorpn
    earlym    = earlym + wq[q] * earlyn
    normalm   = normalm + wq[q] * normaln 
    #earlym    = earlym + wq[q] * (earlyn-poin) #WHY???
    #normalm   = normalm + wq[q] * (normaln-earlyn) #WHY???
    latem     = latem + wq[q] * laten
    
    ddtlnamhn = locpoly(x=times,y=lnamh,drv=1,bandwidth=.5)
    ddtlnamhn = approxfun(x=ddtlnamhn$x,y=ddtlnamhn$y)(times)
    ddtlnamh  = ddtlnamh + wq[q] * ddtlnamhn
    
    #ddtlnamhobsn = locpoly(x=times,y=amhObs,drv=1,bandwidth=.5)
    lnamh_observed_this_node = Detection(lnamh + amhsc, lnLOD = lnLOD, beta = beta)
    ddtlnamhobsn = locpoly(x = times, y = lnamh_observed_this_node, drv = 1, bandwidth = .5)
    ddtlnamhobsn = approxfun(x=ddtlnamhobsn$x,y=ddtlnamhobsn$y)(times)
    ddtlnamhobs  = ddtlnamhobs + wq[q] * ddtlnamhobsn
    
    
    
    
    #lnamhSlopen = locpoly(x=times,y=lnamh,drv=1,degree = 1,bandwidth=1/sqrt(12)) #1/sqrt(12) ~ 1 year
    #lnamhSlopen = approxfun(x=lnamhSlopen$x,y=lnamhSlopen$y)(times)
    lnamhSlopen = c(diff(lnamh,lag=slopeLag)/diff(times,lag=slopeLag),rep(NA,slopeLag))
    lnamhSlope  = lnamhSlope + wq[q] * lnamhSlopen
    
    
    byNode[[q]] = data.frame(t = times, node = q, lns0 = nodes[q], weight = wq[q],
                             lns = lns, surv = sm, lnamh = lnamh + amhsc,raw_amh=lnamh,
                             lnmenarche = lnmenarche,
                             r = r, lnamhSlope=lnamhSlopen,ddtlnamh=ddtlnamhn,ddtlnamhobs=ddtlnamhobsn,
                             aging_rate = exp(r + lns), feedback_rate = exp(y),
                             loss_ratio = exp(r + lns-y),
                             aging_rate_per_s = exp(r), feedback_rate_per_s =  exp(y-lns),
                             agingTotal   = out[,"aging_total"], fbTotal= out[,"feedback_total"],
                             lnagingTotal = log(out[,"aging_total"]), lnfbTotal= log(out[,"feedback_total"]),
                             lnTotal=log(out[,"aging_total"]+out[,"feedback_total"]),
                             poi=poin,eorp=eorpn,earlym=earlyn,normalm=normaln,latem=laten,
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
                   lns_cond_sd    = sqrt(lns_cond2-lns_cond^2+1e-5),
                   lns_mean       = lnsMean,
                   lns_sd         = sqrt(lns2-lnsMean^2),
                   lnamh_obs      = amhObs,                   # compared to log(AMH) data
                   lnamh_obs_sd   = sqrt(amhObs2-amhObs^2+1e-5), #avoid NaNs
                   lnamh_true     = amhTrue,
                   lnamh_true_sd  = sqrt(amhTrue2-amhTrue^2+1e-5), #avoid NaNs
                   raw_amh        = rawAMH,
                   amhDetectable = amhDetectable,
                   lnamhSlope = lnamhSlope,ddtlnamh=ddtlnamh,ddtlnamhobs=ddtlnamhobs,
                   lnamhObsMeno=amhObsMeno,lnamhTrueMeno=amhTrueMeno,
                   lnamhObsNoMeno=amhObsNoMeno,lnamhTrueNoMeno=amhTrueNoMeno,
                   #r=r, #unsafe, use aging_rate or better yet exp(ln_aging_rate)
                   aging_rate     = agingMean,
                   feedback_rate  = fbMean,
                   loss_ratio=loss_ratio,
                   aging_rate_per_s     = agingPer,
                   feedback_rate_per_s  = fbPer,
                   agingTotal = agingTotal,
                   fbTotal = fbTotal,
                   lnagingTotal=lnagingTotal,
                   lnfbTotal=lnfbTotal,
                   lnTotal=lnTotal,
                   poi=poi,eorp=eorp,earlym=earlym,normalm=normalm,latem=latem,
                   t25=t25,t50=t50,t75=t75,steepness=steepness,
                   t1=t1,t5=t5,t10=t10,t90=t90,t95=t95,t99=t99,
                   tm=tmave,tmsd=tmsd,tmcv=tmcv,tmicv=tmicv
  )
  for (dv in directVars) 
  {
    pop[,dv] = directList[[dv]]
  }
  #tmdf=do.call(rbind,tmdf)
  
  list(pop = pop, byNode = do.call(rbind, byNode), par = par,
       lns0 = lns0, lns0sd = lns0sd, gridSize = gridSize)
}



Fit.di = function(data,                 # lns data, one row per woman (columns lnsAgeCol, folliclesCol)
                  tmRef = NULL,         # hybrid loss only: aggregate survival curve, columns "t" and "s"
                  hdata,                # AMH data (columns ageCol, lnamhCol); rows with missing AMH are dropped
                  ttedata = hdata,      # likelihood only: time-to-event data (columns tCol, statusCol); may be hdata itself
                  lossType = c("likelihood", "hybrid"),  # likelihood: individual data (ode_lik_grad.di); hybrid: aggregate (ode_hybrid_grad.di)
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
                  hyperPar=c(0,14,log(1.4)), #menarche effect size, age
                  Nb = NULL, #number of basis functions #default depends on type
                  optimizer= c("NLOPT_GN_MLSL","NLOPT_LD_MMA"), #outer: ODE parameters
                  print_level=0,
                  maxeval=c(2e2,1e2),
                  weights=NULL, #component weights: log(follicles), menopause, AMH; NULL = c(1,1,1) for likelihood, c(1,10,1) for hybrid
                  ret="default",
                  includePred=TRUE,
                  fixHill=TRUE,
                  fixR0=TRUE,
                  fixRise=TRUE,      #lock deltaRise at 0 (menarcheRise = hyperPar[1]) unless fixedPar says otherwise
                  deltaRiseBound=3,  #bounds -/+ this on deltaRise if lb/ub lack it; start 0
                  #fixedPar=NULL, #names or names + values
                  fixedPar=c(logn=log(1),logrn=log(100),logrnt=0,logrns=0),
                  par0=NULL, #default from PrepBasisFunctions
                  lb=NULL,   #default from PrepBasisFunctions
                  ub=NULL,
                  logrnStart=NULL,   #start for logrn if par0 lacks it; NULL = logp + k
                  logrnHalfWidth=10, #bounds logrnStart -/+ this, if lb/ub lack logrn
                  logrntBound=2,     #bounds -/+ this on logrnt (per decade) if lb/ub lack it; start 0
                  logrnsBound=0.9,   #bounds -/+ this on logrns (per unit lns) if lb/ub lack it; start 0
                  basisPar=NULL, #parameters for PrepBasisFunctions
                  innerOpt=TRUE, #nested: optimize menoloc, logsc, amhsc for each simulation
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
                  t0=0, #when to start ode
                  lossFunction=NULL, #NULL = ode_lik_grad.di (likelihood) or ode_hybrid_grad.di (hybrid)
                  conditionalMean=TRUE, #fit to conditional mean E[lns | not meno]
                  mc.cores=1 #for simulation #no reason to go past gridSize
)
{
  #NLOPT_LD_LBFGS #should be better for smooth problems
  #NLOPT_LD_MMA #should be better for sharp discontinuities
  
  force(ttedata)   #its default is the unfiltered hdata, so evaluate it before hdata is filtered below
  lossType = match.arg(lossType)
  if (is.null(weights)) weights = if (lossType == "likelihood") c(1, 1, 1) else c(1, 10, 1)
  if (is.null(lossFunction)) lossFunction = if (lossType == "likelihood") ode_lik_grad.di else ode_hybrid_grad.di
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
  npar = Np + 4                  #+ menoloc, logsc, amhsc (inner) + deltaRise (outer, last)
  iOde = c(1:Np, Np + 4)         #outer: what the ODE sees, c(ODE parameters, deltaRise)
  iIn  = Np + 1:3
  parNames = c("logp", "k", "logn", sprintf("b%02d", seq_len(nb)), "logrn", "logrnt", "logrns", "menoloc", "logsc", "amhsc", "deltaRise")
  
  #starting values and bounds
  if(is.null(par0)) par0 = bf[["par0"]]
  if(is.null(lb))   lb   = bf[["lb"]]
  if(is.null(ub))   ub   = bf[["ub"]]
  if(is.null(lb) || is.null(ub)) stop("supply lb and ub (PrepBasisFunctions did not return them)")
  
  ## fill in parameters missing from older layouts:
  ##   length npar - 4: logp, k, logn, b.., menoloc, logsc               (PrepBasisFunctions, no amhsc)
  ##   length npar - 3: logp, k, logn, b.., menoloc, logsc, amhsc        (PrepBasisFunctions)
  ##   length npar - 2: logp, k, logn, b.., logrn, menoloc, logsc, amhsc (a shet2 parameter vector)
  ##   length npar - 1: everything but deltaRise                         (the layout before deltaRise)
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
  if(fixHill && !("logn" %in% names(fixedPar))) fixedPar = c(fixedPar, logn = log(1))
  if(fixR0 && !("logrn" %in% names(fixedPar))) fixedPar = c(fixedPar, logrn = log(100)) #~10 per cycle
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
      PrepLikData.di(data = lnsFrame, ttedata = tteFrame, hdata = amhFrame,
                     lnsAgeCol = lnsAgeCol, folliclesCol = folliclesCol, lnsWeightCol = lnsWeightCol,
                     tCol = tCol, statusCol = statusCol, tteWeightCol = tteWeightCol,
                     ageCol = ageCol, lnamhCol = lnamhCol, amhWeightCol = amhWeightCol,
                     ageRange = ageRange)
    likData   = PrepData(data, ttedata, hdataAll)
    modelArgs = list(basisFunctions = basisFunctions, lns0 = lns0, lns0sd = lns0sd, hyperPar = hyperPar,
                     lnLOD = lnLOD, beta = beta, w = weights, eventWidth = eventWidth,
                     gridSize = gridSize, rtol = rtol, atol = atol, t0=t0,epsilon = 1e-6,
                     conditionalMean = conditionalMean, includeSpread = includeSpread, mc.cores = mc.cores) #added t0 here
    lossArgs  = c(likData, modelArgs, list(sigmaLns = sigmaLns, sigmaAmh = sigmaAmh))
    neededTimes = LikTimes.di(likData, eventWidth)
    simArgs   = list(times = neededTimes)
    simulate  = function(th) SimAtTimes.di(th, neededTimes, basisFunctions, lns0 = lns0, lns0sd = lns0sd,
                                           hyperPar = hyperPar, gridSize = gridSize, rtol = rtol, atol = atol,
                                           mc.cores = mc.cores)
  } else {
    #sent to loss function:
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
                    conditionalMean=conditionalMean,
                    retType="all",
                    t0=t0
    )
    simArgs = c(lossArgs[c("age","tmRef","basisFunctions","hdata","lns0","lns0sd","hyperPar",
                           "ageCol","lnamhCol","gridSize","rtol","atol","t0")],mc.cores=mc.cores)
    simulate = function(th) do.call(Sim.di, c(list(par = th), simArgs))
  }
  
  loss     = function(par, sim = NULL, fullGrad = TRUE) do.call(lossFunction, c(list(par = par, sim = sim, fullGrad = fullGrad), lossArgs))
  
  ## ---- inner problem: menoloc, logsc, amhsc for one fixed simulation (no ODE solves) ----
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
      print("test")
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
    res[["pr"]] = tryCatch(Predict.di(fit=res),error=function(e){NULL})
  }
  
  return(res) #profile(th): profiled objective & gradient in the ODE parameters (useful for checks)
}



Sim.di = function(par,            # ODE parameters (first Np of the full vector are used, incl. logrn)
                  age,            # data age (wallace)
                  tmRef,          # matrix with columns "t" and "s"
                  basisFunctions,
                  hdata    = agg0,       # hormone data
                  lns0     = 12.7,       # mean initial condition, not fitted
                  lns0sd   = 0.5,        # sd of initial condition across women, not fitted
                  hyperPar = c(log(2),14,log(1.4)),
                  ageCol   = "RIDAGEYR",
                  lnamhCol = "LBXAMH",
                  gridSize = 9,          # quadrature nodes; keep FIXED across iterations
                  rtol = 1e-8, 
                  atol = 1e-8,
                  mc.cores=1,
                  t0=0, #when to start simulation
                  tooph=Inf, #time of SINGLE oophorectomy
                  oophKill=log(2),
                  intPar=NULL,
                  intStart=0,
                  intStop=1e4,
                  intBPar = NULL,
                  intEvent=NULL,
                  intEventPar=c(20,log(2)) #time and par
)
{
  ## Solves the ODE at every quadrature node and keeps what ode_mse_grad.di needs.
  ## Nothing here depends on menoloc, logsc or amhsc, so one simulation can be reused
  ## for any values of those. Returns NULL (with a warning) if the solver fails.
  
  interventions=FALSE
  if(!is.null(intPar) | !is.null(intBPar))
  {
    interventions=TRUE
    #default values:
    if(is.null(intPar)) intPar=rep(0,10)
    if(is.null(intBPar)) intBPar=rep(0,100)
  }
  EventFunc=NULL
  if(!is.null(intEvent))
  {
    eventTime=intEventPar[1]
    performEvent=TRUE
    if(tolower(intEvent)=="sdeath")
    {
      
      EventFunc <- function(t, state, par,...) {
        state["lns"] <- state["lns"] - intEventPar[2]
        return(state)
      }
    }
  }
  
  #drop NAs from hdata (same rule as ode_mse_grad.di, so rows line up)
  hdata = hdata[!is.na(hdata[, lnamhCol]) & !is.na(hdata[, ageCol]), , drop = FALSE]
  
  nb = length(basisFunctions)
  Np = nb + 6                                   # ODE parameters (incl. logrn, logrnt, logrns)
  stopifnot(length(par) >= Np)
  odePar = DynamicPar.di(par, nb)               # c(ODE parameters, deltaRise): Np + 1 entries
  
  gq    = statmod::gauss.quad.prob(gridSize, "normal", mu = lns0, sigma = lns0sd)
  nodes = gq$nodes
  wq    = gq$weights                            # sum(wq * f(nodes)) = E[f]; sum(wq) = 1
  
  state0 = c(lns = NA_real_, aging_total = 0, feedback_total = 0, lnsp = 0, lnsk = 0, lnsn = 0)
  for (i in seq_len(nb)) state0[[sprintf("lnsb%02d", i)]] = 0
  state0[c("lnsrn0", "lnsrn1", "lnsrn2", "lnsrise")] = 0
  sensCols = c("lnsp", "lnsk", "lnsn", sprintf("lnsb%02d", seq_len(nb)), "lnsrn0", "lnsrn1", "lnsrn2", "lnsrise")   # same order as odePar
  
  tt       = c(t0, age, tmRef[, "t"], hdata[, ageCol])
  times    = sort(unique(tt))
  timeInds = match(tt, times)
  
  if(any(times < t0-1e-6)) stop("all times must be >= t0")
  if(tooph < t0-1e-6) stop("tooph must be >= t0")
  
  nA = length(age); nM = nrow(tmRef); nH = nrow(hdata)
  iH = nA + nM + seq_len(nH)
  
  lnk = odePar[2]; n = exp(odePar[3])
  rnFollicleSlope = odePar[Np]                  # logrns
  
  if(interventions) #added by Glen
  {
    if(is.null(EventFunc))  events = NULL
    else events = list(func = EventFunc,time = eventTime)
    FUN = function(nodeLns) {
      st = state0
      st[["lns"]] = nodeLns
      out = try(deSolve::ode(y = st, times = times, func = ode.int.di,
                             parms = odePar, basisFunctions = basisFunctions,
                             hyperPar = hyperPar, rtol = rtol, atol = atol,
                             intStart = intStart, intStop = intStop, 
                             intPar = intPar, intBPar = intBPar,
                             events = events),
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
  else if(tooph < 1e3) #you will have an oophorectomy
  {
    SurgeryEvent <- function(t, state, par) {
      state["lns"] <- state["lns"] - oophKill
      return(state)
    }
    FUN = function(nodeLns)
    {
      
      st = state0; st[["lns"]] = nodeLns
      out = try(deSolve::ode(y = st, times = times, func = ode.di,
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
      out = try(deSolve::ode(y = st, times = times, func = ode.di,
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
    #print(str(out[[q]]))
    yh   = out[[q]][timeInds[-1], -1, drop = FALSE]  # rows: age, tmRef t, hdata age
    Slns = yh[, sensCols, drop = FALSE]         # d lns_q / d(ODE params)
    
    ## u = -n (lns - lnk(t)), lnk(t) = lnk - lnmenarche(t);  d log sigma(u) / du = plogis(-u)
    ## lnmenarche = (hyperPar[1] + deltaRise) * menarcheShape(t): only deltaRise enters it
    u   = -n * (yh[, "lns"] - lnk + yh[, "lnmenarche"])
    qfb = stats::plogis(-u)
    rowTimes = out[[q]][timeInds[-1], "time"]
    menarcheShape = stats::plogis((rowTimes - hyperPar[[2]]) / exp(hyperPar[[3]])) - 1   # d lnmenarche / d deltaRise
    
    ## d ln_feedback_rate / d theta (ODE params, then deltaRise)
    ##   y = lnp + log sigma(u) + lns
    Sm  = Slns * (1 - qfb * n)                  # via lns
    Sm[, 1] = Sm[, 1] + 1                       # log p (direct)
    Sm[, 2] = Sm[, 2] + qfb * n                 # lnk (direct, in u)
    Sm[, 3] = Sm[, 3] + qfb * u                 # log n (direct, in u)
    Sm[, Np + 1] = Sm[, Np + 1] - qfb * n * menarcheShape   # deltaRise (direct, in u)
    
    ## d lnamh / d theta
    ##   lnamh = lnmenarche(t) + log sigma(u) + lns - lnrn + lnp,  lnrn = logrn + logrnt t + logrns lns
    Slnamh = Slns * (1 - qfb * n - rnFollicleSlope)   # via lns
    Slnamh[, 1]      = Slnamh[, 1]      + 1                 # log p (direct)
    Slnamh[, 2]      = Slnamh[, 2]      + qfb * n           # lnk
    Slnamh[, 3]      = Slnamh[, 3]      + qfb * u           # log n
    Slnamh[, Np - 2] = Slnamh[, Np - 2] - 1                 # logrn
    Slnamh[, Np - 1] = Slnamh[, Np - 1] - rowTimes / 10     # logrnt (per decade, matches t/10 in ode.di)
    Slnamh[, Np]     = Slnamh[, Np]     - yh[, "lns"]       # logrns
    Slnamh[, Np + 1] = Slnamh[, Np + 1] + menarcheShape * (1 - qfb * n)   # deltaRise (in lnmenarche and u)
    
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

BIC.di = function(pr=NULL, #prediction dataframe (population-level)
                  npar=NULL,
                  fit=NULL, #not very helpful...
                  data=NULL,
                  hdata=NULL,
                  ttedata=NULL,
                  testData=NULL, #list(data,hdata,ttedata)
                  prTest=pr,
                  ageRange=NULL, #ages to use
                  dnoise=0.15, #from paper
                  amhnoise=0.3, #from de Kat, claude made this suggestion
                  time_tolerance=.25, #for matching times between data and prediction
                  refNpar=npar,
                  refbic=rep(NA,3),
                  refll=rep(NA,3),
                  weights=c(1,1,1))
{
  #de Kat, A. C. et al. Back to the basics of ovarian aging: a population-based study on longitudinal anti-Müllerian hormone decline. BMC Med. 14, 151 (2016).
  
  
  #  if(tolower(linfo[[i]][["basis"]])=="gompertz") npar = npar-1 #alpha is fixed
  #if(grepl("3",linfo[[i]][["basis"]])) npar = npar-1 #k is fixed
  #if(grepl("di",linfo[[i]][["basis"]])) npar = npar-1 #r is fixed
  
  #if(is.null(npar))  npar = sum( abs(par)> 1e-6 ,na.rm=T)-1 #assume n is fixed
  
  if(!is.null(fit)) #not that helpful
  {
    if(is.null(pr)) pr = fit[["pr"]][[1]]
    if(is.null(npar)) npar = abs(fit$par0-fit$par) > 1e-6
  }
  
  if(is.null(ageRange))
  {
    ageRange = list(data=c(0,Inf),
                    ttedata=c(0,Inf),
                    hdata=c(0,50) #avoid floor
    )
  }
  if(is.null(ageRange[["data"]])) ageRange[["data"]]=c(0,Inf)
  if(is.null(ageRange[["ttedata"]])) ageRange[["ttedata"]]=c(0,Inf)
  if(is.null(ageRange[["hdata"]])) ageRange[["hdata"]]=c(0,50)
  
  df = data.frame(name=c("d","tm","amh"),w=weights,std=NA,noise=NA,bic=NA,ll=NA,n=NA,testll=NA,testbic=NA,testn=NA)
  rownames(df)=df[,"name"]
  
  df[,"refbic"]=refbic
  df[,"refll"]=refll
  
  
  if(!is.null(data))
  {
    logi= data[,"age"] >= ageRange[["data"]][1] & data[,"age"] <= ageRange[["data"]][2]
    b = GaussBIC(t=data[logi,"age"],x=log(data[logi,"follicles"]),
                 pred=pr,tCol="t",muCol="lns_cond",sdCol="lns_cond_sd",
                 k=npar,time_tolerance = time_tolerance,noise=dnoise,ret="all")
    df["d","bic"] = b[["bic"]]
    df["d","ll"] = -.5*b[["minus_two_log_likelihood"]]
    df["d","noise"] = dnoise
    df["d","n"] = b[["n"]]
  }
  if(!is.null(testData[["data"]]))
  {
    logi= testData[["data"]][,"age"] >= ageRange[["data"]][1] & testData[["data"]][,"age"] <= ageRange[["data"]][2] 
    b = GaussBIC(t=testData[["data"]][logi,"age"],x=log(testData[["data"]][logi,"follicles"]),
                 pred=prTest,tCol="t",muCol="lns_cond",sdCol="lns_cond_sd",
                 k=npar,time_tolerance = time_tolerance,noise=dnoise,ret="all")
    df["d","testbic"] = b[["bic"]]
    df["d","testll"] = -.5*b[["minus_two_log_likelihood"]]
    df["d","testn"] = b[["n"]]
  }
  
  if(!is.null(ttedata))
  {
    logi= ttedata[,"stop"] >= ageRange[["ttedata"]][1] & ttedata[,"stop"] <= ageRange[["ttedata"]][2] 
    b = SurvBIC(ttedata[logi,"stop"],event_indicator=ttedata[logi,"status"],
                pred=pr,k=npar,
                tCol="t",sCol="surv",ret="all",time_tolerance = time_tolerance)
    df["tm","bic"] = b[["bic"]]
    df["tm","ll"] = -.5*b[["minus_two_log_likelihood"]]
    df["tm","noise"] = NA
    df["tm","n"] = b[["n"]] #events
  }
  if(!is.null(testData[["ttedata"]]))
  {
    logi= testData[["ttedata"]][,"stop"] >= ageRange[["ttedata"]][1] & testData[["ttedata"]][,"stop"] <= ageRange[["ttedata"]][2] 
    b = SurvBIC(testData[["ttedata"]][logi,"stop"],event_indicator=testData[["ttedata"]][logi,"status"],
                pred=prTest,k=npar,
                tCol="t",sCol="surv",ret="all",time_tolerance = time_tolerance)
    df["tm","testbic"] = b[["bic"]]
    df["tm","testll"] = -.5*b[["minus_two_log_likelihood"]]
    df["tm","testn"] = b[["n"]] #events
  }
  
  if(!is.null(hdata))
  {
    logi= hdata[,"RIDAGEYR"]>= ageRange[["hdata"]][1] & hdata[,"RIDAGEYR"] <= ageRange[["hdata"]][2] & !is.na(hdata[,"LBXAMH"])
    
    b = GaussBIC(t=hdata[logi,"RIDAGEYR"],x=hdata[logi,"LBXAMH"],
                 pred=pr,tCol="t",muCol="lnamh_obs",sdCol="lnamh_obs_sd",
                 k=npar,time_tolerance = time_tolerance,noise=amhnoise,ret="all"
    )
    df["amh","bic"] = b[["bic"]]
    df["amh","ll"] = -.5*b[["minus_two_log_likelihood"]]
    df["amh","noise"] = amhnoise
    df["amh","n"] = b[["n"]]
  }
  if(!is.null(testData[["hdata"]]))
  {
    logi= testData[["hdata"]][,"RIDAGEYR"]>= ageRange[["hdata"]][1] & 
      testData[["hdata"]][,"RIDAGEYR"] <= ageRange[["hdata"]][2] & 
      !is.na(testData[["hdata"]][,"LBXAMH"])
    
    b = GaussBIC(t=testData[["hdata"]][logi,"RIDAGEYR"],x=testData[["hdata"]][logi,"LBXAMH"],
                 pred=prTest,tCol="t",muCol="lnamh_obs",sdCol="lnamh_obs_sd",
                 k=npar,time_tolerance = time_tolerance,noise=amhnoise,ret="all"
    )
    df["amh","testbic"] = b[["bic"]]
    df["amh","testll"] = -.5*b[["minus_two_log_likelihood"]]
    df["amh","testn"] = b[["n"]]
  }
  
  df[,"dbic"] = df[,"bic"]-df[,"refbic"]
  df[,"dll"]  = df[,"ll"]-df[,"refll"]
  
  #pooling
  wlogi = df[,"w"] > 1e-6 & !is.na(df[,"ll"])
  df[,"fullbic"] = sum(-2*df[wlogi,"ll"]*df[wlogi,"w"])+npar*log(sum(df[wlogi,"n"]))
  
  wlogi = df[,"w"] > 1e-6 & !is.na(df[,"dll"])
  df[,"fulldbic"] = sum(-2*df[wlogi,"dll"]*df[wlogi,"w"])+(npar-refNpar)*log(sum(df[wlogi,"n"]))
  
  return(df)
}


RestrictedFit.di = function(indVary,
                            data,
                            hdata,
                            ttedata, #survival data, stop, status
                            par0,
                            testData=NULL, #list(data=,ttedata=,hdata=)
                            npar=NULL, #for bic
                            basis="linear",
                            lns0=12.7,lns0sd=sqrt(0.478^2-0.15^2),
                            maxeval=c(1e2),
                            lossType=c("hybrid","likelihood"), #likelihood: individual data (ode_lik_grad.di); hybrid: aggregate (ode_hybrid_grad.di)
                            weights=NULL, #NULL = c(1,1,1) for likelihood, c(1e-3,1e2,1) for hybrid
                            ageRange=c(20,60),
                            bicWeights=weights,
                            gridSize=21,
                            intStart=0, #time to swap parameters
                            hyperPar=c(log(2),14,log(1.4))
)
{
  #fits to a subset of variables
  
  #note: acts on non-aggregated data for hdata  
  
  lossType = match.arg(lossType)
  
  sf=survfit(Surv(ttedata[,"stop"],event=ttedata[,"status"])~1)
  tmRef=data.frame(t=sf$time,s=sf$surv)
  
  testDataHybrid=NULL
  if(!is.null(testData))
  {
    testDataHybrid[["data"]] = testData[["data"]]
    testDataHybrid[["hdata"]] = testData[["hdata"]]
    if(!is.null(testData[["ttedata"]]))
    {
      sftest=survfit(Surv(testData[["ttedata"]][,"stop"],event=testData[["ttedata"]][,"status"])~1)
      testDataHybrid[["tmRef"]] = data.frame(t=sftest$time,s=sftest$surv)
    }
    
  }
  
  #gradient based optimizer if possible, otherwise pass to QuickFit.di
  gradBased=TRUE
  if(intStart >=1e-3) gradBased=FALSE
  if(any(indVary < 0)) gradBased=FALSE
  if(is.null(weights)) weights = if(lossType=="likelihood") c(1,1,1) else c(1e-3,1e2,1)
  if(gradBased)
  {
    FitFun = function(p,fixedPar,maxeval)
    {
      return(Fit.di(data,
                    tmRef=tmRef, #hybrid only
                    hdata=hdata,
                    ttedata=ttedata, #likelihood only
                    lns0=lns0,lns0sd = lns0sd,
                    testData=if(lossType=="likelihood") testData else testDataHybrid,
                    par0=p,lb=p-5,ub=p+5,
                    fixHill=F,
                    #fixR0=F,
                    fixRise=!("deltaRise" %in% names(par0)[indVary]), #free only if varied (absent from par0 = locked at 0)
                    fixedPar=fixedPar,
                    basis=basis,
                    optimizer = c("NLOPT_LD_MMA"),maxeval=maxeval,
                    w=weights, #weight on wallace is prior
                    hyperPar=hyperPar, 
                    ageRange=ageRange, #for hdata  
                    lossType=lossType,
                    conditionalMean=TRUE, #fit to E[lns] or E[lns | not meno]?
                    gridSize = gridSize,mc.cores=1,
                    includePred=TRUE
      ))
    }
  } else
  {
    return(QuickFit.di(indVary=indVary,
                       data=data,
                       hdata=hdata,
                       ttedata=ttedata, #survival data, stop, status
                       par0=par0,
                       lb=rep(-5,length(par0)),
                       ub=rep(5,length(par0)),
                       testData=testData, #list(data=,ttedata=,hdata=)
                       npar=npar, #for bic
                       basis=basis,
                       lns0=lns0,lns0sd=lns0sd,
                       lossType=lossType,
                       weights=weights,
                       bicWeights=bicWeights,
                       ageRange=ageRange, #likelihood only: AMH rows
                       gridSize=gridSize,
                       intStart=intStart, #time to swap parameters
                       hyperPar=hyperPar,
                       optimizer= c("NLOPT_GN_DIRECT_L"),
                       print_level=0,
                       maxeval=maxeval
    )
    )
  }
  
  
  basisFunctions=PrepBasisFunctions(basis)
  p = par0
  
  
  
  if(is.null(npar))  
  {
    npar = sum( abs(p)> 1e-6 ,na.rm=T)-1 #assume log(n)=0, and r are fixed
    if(tolower(basis)=="gompertz") npar = npar-1 #alpha is fixed
  }
  
  
  #baseline performance
  pr0 = Predict.di(par0,basisFunctions=basisFunctions,gridSize=gridSize,
                   lns0=lns0,lns0sd=lns0sd,hyperPar=hyperPar)
  bdf0 = BIC.di(pr0[[1]],npar=npar,data=data,hdata=hdata,ttedata=ttedata,
                refbic=NA,refNpar=NA,refll=NA,weights=bicWeights)
  
  #fit
  fixedPar = par0
  fixedPar = fixedPar[setdiff(names(par0),names(par0)[indVary])]
  if(maxeval < 0) #debug mode
  {
    fit = FitFun(p=p,fixedPar=fixedPar,maxeval=10)
  } else
  {
    fit = tryCatch(FitFun(p=p,fixedPar=fixedPar,maxeval=maxeval),error=function(e){return(NULL)})
  }
  #if(!is.null(testData)) #just use pr from fit, should be same age range
  #{
  #  prTest = Predict.di(par0,basisFunctions=basisFunctions,gridSize=gridSize,
  #                   lns0=lns0,lns0sd=lns0sd,hyperPar=hyperPar)
  #}
  #BIC:
  if(is.null(fit))
  {
    warning("fit failed")
    bdf=NULL
  }
  else   bdf = BIC.di(fit[["pr"]][[1]],npar=npar+length(indVary),data=data,hdata=hdata,
                      ttedata=ttedata,
                      testData=testData,prTest=fit[["pr"]][[1]],
                      refbic=bdf0[,"bic"],refNpar=npar,refll=bdf0[,"ll"],weights=bicWeights)
  
  
  return(list(df=bdf,par=fit[["par"]],fit=fit,pr0=pr0,bdf0=bdf0,pr=fit[["pr"]],lossType=lossType))
}

RestrictedFit.di.old = function(indVary,
                            data,
                            hdata,
                            ttedata, #survival data, stop, status
                            par0,
                            testData=NULL, #list(data=,tmRef=,hdata=)
                            npar=NULL, #for bic
                            basis="linear",
                            lns0=12.7,lns0sd=sqrt(0.478^2-0.15^2),
                            maxeval=c(1e2),
                            weights=c(1e-3,1e2,1),
                            ageRange=c(20,60),
                            bicWeights=weights,
                            gridSize=21,
                            intStart=0, #time to swap parameters
                            hyperPar=c(log(2),14,log(1.4))
)
{
  #fits to a subset of variables
  
  #note: acts on non-aggregated data for hdata  
  
  sf=survfit(Surv(ttedata[,"stop"],event=ttedata[,"status"])~1)
  tmRef=data.frame(t=sf$time,s=sf$surv)
  
  testDataHybrid=NULL
  if(!is.null(testData))
  {
    testDataHybrid[["data"]] = testData[["data"]]
    testDataHybrid[["hdata"]] = testData[["hdata"]]
    if(!is.null(testData[["ttedata"]]))
    {
      sftest=survfit(Surv(testData[["ttedata"]][,"stop"],event=testData[["ttedata"]][,"status"])~1)
      testDataHybrid[["tmRef"]] = data.frame(t=sftest$time,s=sftest$surv)
    }
    
  }
  
  #gradient based optimizer if possible, otherwise pass to QuickFit.di
  gradBased=TRUE
  if(intStart >=1e-3) gradBased=FALSE
  if(any(indVary < 0)) gradBased=FALSE
  if(gradBased)
  {
    FitFun = function(p,fixedPar,maxeval)
    {
      return(Fit.di(data,
                    tmRef=tmRef,
                    hdata=hdata,
                    ttedata=ttedata,
                    lns0=lns0,lns0sd = lns0sd,
                    testData=testDataHybrid,
                    par0=p,lb=p-5,ub=p+5,
                    fixHill=F,
                    #fixR0=F,
                    fixRise=!("deltaRise" %in% names(par0)[indVary]), #free only if varied (absent from par0 = locked at 0)
                    fixedPar=fixedPar,
                    basis=basis,
                    optimizer = c("NLOPT_LD_MMA"),maxeval=maxeval,
                    w=weights, #weight on wallace is prior
                    hyperPar=hyperPar, 
                    ageRange=ageRange, #for hdata  
                    lossType="hybrid",
                    conditionalMean=TRUE, #fit to E[lns] or E[lns | not meno]?
                    gridSize = gridSize,mc.cores=1,
                    includePred=TRUE
      ))
    }
  } else
  {
    return(QuickFit.di(indVary=indVary,
                       data=data,
                       hdata=hdata,
                       ttedata=ttedata, #survival data, stop, status
                       par0=par0,
                       lb=rep(-5,length(par0)),
                       ub=rep(5,length(par0)),
                       testData=testData, #list(data=,tmRef=,hdata=)
                       npar=npar, #for bic
                       basis=basis,
                       lns0=lns0,lns0sd=lns0sd,
                       weights=weights,
                       bicWeights=bicWeights,
                       gridSize=gridSize,
                       intStart=intStart, #time to swap parameters
                       hyperPar=hyperPar,
                       lossFunction=ode_hybrid_grad.di,
                       optimizer= c("NLOPT_GN_DIRECT_L"),
                       print_level=0,
                       maxeval=maxeval
    )
    )
  }
  
  
  basisFunctions=PrepBasisFunctions(basis)
  p = par0
  
  
  
  if(is.null(npar))  
  {
    npar = sum( abs(p)> 1e-6 ,na.rm=T)-1 #assume log(n)=0, and r are fixed
    if(tolower(basis)=="gompertz") npar = npar-1 #alpha is fixed
  }
  
  
  #baseline performance
  pr0 = Predict.di(par0,basisFunctions=basisFunctions,gridSize=gridSize,
                   lns0=lns0,lns0sd=lns0sd,hyperPar=hyperPar)
  bdf0 = BIC.di(pr0[[1]],npar=npar,data=data,hdata=hdata,ttedata=ttedata,
                refbic=NA,refNpar=NA,refll=NA,weights=bicWeights)
  
  #fit
  fixedPar = par0
  fixedPar = fixedPar[setdiff(names(par0),names(par0)[indVary])]
  if(maxeval < 0) #debug mode
  {
    fit = FitFun(p=p,fixedPar=fixedPar,maxeval=10)
  } else
  {
    fit = tryCatch(FitFun(p=p,fixedPar=fixedPar,maxeval=maxeval),error=function(e){return(NULL)})
  }
  #if(!is.null(testData)) #just use pr from fit, should be same age range
  #{
  #  prTest = Predict.di(par0,basisFunctions=basisFunctions,gridSize=gridSize,
  #                   lns0=lns0,lns0sd=lns0sd,hyperPar=hyperPar)
  #}
  #BIC:
  if(is.null(fit))
  {
    warning("fit failed")
    bdf=NULL
  }
  else   bdf = BIC.di(fit[["pr"]][[1]],npar=npar+length(indVary),data=data,hdata=hdata,
                      ttedata=ttedata,
                      testData=testData,prTest=fit[["pr"]][[1]],
                      refbic=bdf0[,"bic"],refNpar=npar,refll=bdf0[,"ll"],weights=bicWeights)
  
  
  return(list(df=bdf,par=fit[["par"]],fit=fit,pr0=pr0,bdf0=bdf0,pr=fit[["pr"]]))
}


QuickFit.di = function(indVary,
                       data,
                       hdata,
                       ttedata, #survival data, stop, status
                       par0,
                       lb=rep(-5,length(par0)),
                       ub=rep(5,length(par0)),
                       testData=NULL, #list(data=,ttedata=,hdata=)
                       npar=NULL, #for bic
                       basis="linear",
                       lns0=12.7,lns0sd=sqrt(0.478^2-0.15^2),
                       lossType=c("hybrid","likelihood"), #likelihood: individual data (ode_lik_grad.di); hybrid: aggregate (ode_hybrid_grad.di)
                       weights=NULL, #NULL = c(1,1,1) for likelihood, c(1e-3,1e2,1) for hybrid
                       bicWeights=weights,
                       ageRange=c(-Inf,Inf), #likelihood only: AMH rows
                       gridSize=21,
                       intStart=0, #time to swap parameters
                       hyperPar=c(log(2),14,log(1.4)),
                       lossFunction=NULL, #NULL = ode_lik_grad.di (likelihood) or ode_hybrid_grad.di (hybrid)
                       #optimizer= c("NLOPT_GN_DIRECT_L"),
                       optimizer= c("NLOPT_LN_BOBYQA"),
                       print_level=0,
                       maxeval=c(2e2)
)
{
  #to do: finish me,
  #optimizers: #no derivatives allowed
  #NLOPT_LN_BOBYQA
  #NLOPT_LN_AUGLAG
  #NLOPT_LN_NELDERMEAD
  #NLOPT_GN_DIRECT_L #L: locally biased
  
  #notes:
  #to vary s0, set any indVary < 0
  lossType = match.arg(lossType)
  if(is.null(weights)) weights = if(lossType=="likelihood") c(1,1,1) else c(1e-3,1e2,1)
  if(is.null(lossFunction)) lossFunction = if(lossType=="likelihood") ode_lik_grad.di else ode_hybrid_grad.di
  
  basisFunctions=PrepBasisFunctions(basis)
  
  if(is.null(npar))  
  {
    npar = sum( abs(par0)> 1e-6 ,na.rm=T)-1 #assume log(n)=0, and r are fixed
    if(tolower(basis)=="gompertz") npar = npar-1 #alpha is fixed
  }
  
  sf=survfit(Surv(ttedata[,"stop"],event=ttedata[,"status"])~1)
  tmRef=data.frame(t=sf$time,s=sf$surv)
  
  if(lossType=="likelihood")
  {
    likData = PrepLikData.di(data=data,ttedata=ttedata,hdata=hdata,
                             tCol="stop",statusCol="status",ageRange=ageRange)
    #Sim.di handles interventions; solve it at every time the likelihood needs
    #(passed as both age and hdata ages, so lns, y and lnamh come out at the same times)
    likTimes      = sort(unique(LikTimes.di(likData)))
    likTimesFrame = data.frame(RIDAGEYR=likTimes,LBXAMH=0)
    emptyTmRef    = data.frame(t=numeric(0),s=numeric(0))
  }
  
  varyS0=FALSE
  if(any(indVary < 0))
  {
    print("varying s0")
    varyS0 = TRUE
    indVary=indVary[indVary>0]
  }
  
  Obj = function(par)
  {
    intPar=rep(0,20)
    intPar[indVary]=par[seq_along(indVary)]
    dlns0=0
    if(varyS0) dlns0 = par[length(indVary)+1]
    if(lossType=="likelihood")
    {
      sim = Sim.di(par=par0,basisFunctions=basisFunctions,gridSize=gridSize,
                   age=likTimes,hdata=likTimesFrame,tmRef=emptyTmRef,
                   intStart=intStart,intStop=1e4,intPar=intPar,
                   lns0=lns0+dlns0,lns0sd=lns0sd,hyperPar=hyperPar)
      if (is.null(sim)) return(1e10)
      #reshape to the SimAtTimes.di layout; no sensitivities needed since the loss is called with fullGrad=FALSE
      iTimes = seq_along(likTimes)
      sim = list(odePar=sim$odePar,times=likTimes,wq=sim$wq,nodes=sim$nodes,
                 gridSize=sim$gridSize,lns0=sim$lns0,lns0sd=sim$lns0sd,
                 nodeData=lapply(sim$nodeData,function(nd) list(lnsq=unname(nd$lnsq[iTimes]),
                                                                y=unname(nd$y[iTimes]),
                                                                lnamh=unname(nd$lnamhH))))
      e = do.call(lossFunction,c(list(par=par0,
                                      sim=sim,
                                      w=weights,
                                      basisFunctions=basisFunctions,gridSize=gridSize,
                                      lns0=lns0+dlns0,lns0sd=lns0sd,hyperPar=hyperPar,
                                      fullGrad=FALSE,
                                      retType="loss"),
                                 likData))
      if(!is.finite(e)) return(1e10)
      return(e)
    }
    sim = Sim.di(par=par0,basisFunctions=basisFunctions,gridSize=gridSize,
                 age=data[,"age"],hdata=hdata,tmRef=tmRef,
                 intStart=intStart,intStop=1e4,intPar=intPar,
                 lns0=lns0+dlns0,lns0sd=lns0sd,hyperPar=hyperPar)
    if (is.null(sim)) return(1e10)
    #e = lossFunction(pr[[1]],ret="loss")
    e = lossFunction(par=par0,
                     sim=sim,
                     w=weights,
                     lns=log(data[,"follicles"]),age=data[,"age"],tmRef=tmRef,hdata=hdata,
                     basisFunctions=basisFunctions,gridSize=gridSize,
                     lns0=lns0+dlns0,lns0sd=lns0sd,hyperPar=hyperPar,
                     ret="loss")
    return(e)
  }
  
  #baseline performance
  pr0 = Predict.di(par0,basisFunctions=basisFunctions,gridSize=gridSize,
                   lns0=lns0,lns0sd=lns0sd,hyperPar=hyperPar)
  bdf0 = BIC.di(pr0[[1]],npar=npar,data=data,hdata=hdata,ttedata=ttedata,
                refbic=NA,refNpar=NA,refll=NA,weights=bicWeights)
  
  #fit
  p0=rep(0,length(par0))[indVary]
  lb=lb[indVary]
  ub=ub[indVary]
  if(varyS0) 
  {
    p0=c(p0,0)
    lb=c(lb,-3)
    ub=c(ub,3)
  }
  #print(p0)
  #print(lb)
  #print(ub)
  if(maxeval < 0) #debug mode
  {
    op  = nloptr::nloptr(x0 = p0, eval_f = Obj, lb = lb, ub = ub, 
                         opts = list(maxeval=10,print_level=print_level,algorithm=optimizer))
  } else
  {
    op  = tryCatch(nloptr::nloptr(x0 = p0, eval_f = Obj, lb = lb, ub = ub, 
                                  opts = list(maxeval=maxeval,print_level=print_level,algorithm=optimizer)),
                   error=function(e){return(NULL)})
  }
  
  intPar=NULL
  dlns0=NA
  if(is.null(op))
  {
    warning("fit failed")
    bdf=NULL
    pr=NULL
  }
  else   
  {
    par=par0
    intPar=rep(0,20)
    intPar[indVary]=op$solution[seq_along(indVary)]
    dlns0=0
    if(varyS0) dlns0=op$solution[length(op$solution)]
    pr  = Predict.di(par0,basisFunctions=basisFunctions,gridSize=gridSize,
                     intStart=intStart,intStop=1e4,intPar=intPar,
                     lns0=lns0+dlns0,lns0sd=lns0sd,hyperPar=hyperPar)
    bdf = BIC.di(pr[[1]],npar=npar+length(indVary)+1*varyS0,data=data,hdata=hdata,
                 ttedata=ttedata,
                 testData=testData,prTest=pr[[1]],
                 refbic=bdf0[,"bic"],refNpar=npar,refll=bdf0[,"ll"],weights=bicWeights)
  }
  
  return(list(df=bdf,par=par0,intPar=intPar,op=op,pr0=pr0,bdf0=bdf0,pr=pr,dlns0=dlns0,lossType=lossType))
}

QuickFit.di.old = function(indVary,
                       data,
                       hdata,
                       ttedata, #survival data, stop, status
                       par0,
                       lb=rep(-5,length(par0)),
                       ub=rep(5,length(par0)),
                       testData=NULL, #list(data=,tmRef=,hdata=)
                       npar=NULL, #for bic
                       basis="linear",
                       lns0=12.7,lns0sd=sqrt(0.478^2-0.15^2),
                       weights=c(1e-3,1e2,1),
                       bicWeights=weights,
                       gridSize=21,
                       intStart=0, #time to swap parameters
                       hyperPar=c(log(2),14,log(1.4)),
                       lossFunction=ode_hybrid_grad.di,
                       #optimizer= c("NLOPT_GN_DIRECT_L"),
                       optimizer= c("NLOPT_LN_BOBYQA"),
                       print_level=0,
                       maxeval=c(2e2)
)
{
  #to do: finish me,
  #optimizers: #no derivatives allowed
  #NLOPT_LN_BOBYQA
  #NLOPT_LN_AUGLAG
  #NLOPT_LN_NELDERMEAD
  #NLOPT_GN_DIRECT_L #L: locally biased
  
  #notes:
  #to vary s0, set any indVary < 0
  basisFunctions=PrepBasisFunctions(basis)
  
  if(is.null(npar))  
  {
    npar = sum( abs(par0)> 1e-6 ,na.rm=T)-1 #assume log(n)=0, and r are fixed
    if(tolower(basis)=="gompertz") npar = npar-1 #alpha is fixed
  }
  
  sf=survfit(Surv(ttedata[,"stop"],event=ttedata[,"status"])~1)
  tmRef=data.frame(t=sf$time,s=sf$surv)
  
  varyS0=FALSE
  if(any(indVary < 0))
  {
    print("varying s0")
    varyS0 = TRUE
    indVary=indVary[indVary>0]
  }
  
  Obj = function(par)
  {
    intPar=rep(0,20)
    intPar[indVary]=par[seq_along(indVary)]
    dlns0=0
    if(varyS0) dlns0 = par[length(indVary)+1]
    sim = Sim.di(par=par0,basisFunctions=basisFunctions,gridSize=gridSize,
                 age=data[,"age"],hdata=hdata,tmRef=tmRef,
                 intStart=intStart,intStop=1e4,intPar=intPar,
                 lns0=lns0+dlns0,lns0sd=lns0sd,hyperPar=hyperPar)
    if (is.null(sim)) return(1e10)
    #e = lossFunction(pr[[1]],ret="loss")
    e = lossFunction(par=par0,
                     sim=sim,
                     w=weights,
                     lns=log(data[,"follicles"]),age=data[,"age"],tmRef=tmRef,hdata=hdata,
                     basisFunctions=basisFunctions,gridSize=gridSize,
                     lns0=lns0+dlns0,lns0sd=lns0sd,hyperPar=hyperPar,
                     ret="loss")
    return(e)
  }
  
  #baseline performance
  pr0 = Predict.di(par0,basisFunctions=basisFunctions,gridSize=gridSize,
                   lns0=lns0,lns0sd=lns0sd,hyperPar=hyperPar)
  bdf0 = BIC.di(pr0[[1]],npar=npar,data=data,hdata=hdata,ttedata=ttedata,
                refbic=NA,refNpar=NA,refll=NA,weights=bicWeights)
  
  #fit
  p0=rep(0,length(par0))[indVary]
  lb=lb[indVary]
  ub=ub[indVary]
  if(varyS0) 
  {
    p0=c(p0,0)
    lb=c(lb,-3)
    ub=c(ub,3)
  }
  #print(p0)
  #print(lb)
  #print(ub)
  if(maxeval < 0) #debug mode
  {
    op  = nloptr::nloptr(x0 = p0, eval_f = Obj, lb = lb, ub = ub, 
                         opts = list(maxeval=10,print_level=print_level,algorithm=optimizer))
  } else
  {
    op  = tryCatch(nloptr::nloptr(x0 = p0, eval_f = Obj, lb = lb, ub = ub, 
                                  opts = list(maxeval=maxeval,print_level=print_level,algorithm=optimizer)),
                   error=function(e){return(NULL)})
  }
  
  intPar=NULL
  dlns0=NA
  if(is.null(op))
  {
    warning("fit failed")
    bdf=NULL
    pr=NULL
  }
  else   
  {
    par=par0
    intPar=rep(0,20)
    intPar[indVary]=op$solution[seq_along(indVary)]
    dlns0=0
    if(varyS0) dlns0=op$solution[length(op$solution)]
    pr  = Predict.di(par0,basisFunctions=basisFunctions,gridSize=gridSize,
                     intStart=intStart,intStop=1e4,intPar=intPar,
                     lns0=lns0+dlns0,lns0sd=lns0sd,hyperPar=hyperPar)
    bdf = BIC.di(pr[[1]],npar=npar+length(indVary)+1*varyS0,data=data,hdata=hdata,
                 ttedata=ttedata,
                 testData=testData,prTest=pr[[1]],
                 refbic=bdf0[,"bic"],refNpar=npar,refll=bdf0[,"ll"],weights=bicWeights)
  }
  
  return(list(df=bdf,par=par0,intPar=intPar,op=op,pr0=pr0,bdf0=bdf0,pr=pr,dlns0=dlns0))
}


InterventionSearch.di = function(refPar,
                                 basisFunctions,
                                 lns0,
                                 lns0sd,
                                 hyperPar=c(0*log(2),14,log(1.4)),
                                 gridSize=101,
                                 #gridSize=21,
                                 mc.cores=1,
                                 RAND=NULL,
                                 #times=seq(0,85,by=1),
                                 times=seq(0,150,by=.5),
                                 n=2e4, #number of draws to take for menopause timing
                                 intInfo="default", #data.frame with start, stop, and parameter names
                                 refInfo=NULL,
                                 rmeanMax=max(c(75, times)),
                                 lnLOD=log(.02),
                                 refLnLOD=lnLOD, #reference group lod can differ
                                 reflns0=lns0,
                                 reflns0sd=lns0sd,
                                 delta=seq(-2,2,length=21), #superceded by intInfo
                                 intStarts=seq(0,40,by=5), #superceded by intInfo
                                 intDurations=c(10,1e4), #superceded by intInfo
                                 defaultStop=1e4,  #superceded by intInfo
                                 amhSampleTimes=seq(0,50,by=5), 
                                 amhObsWindow=c(20,50), #only average over this window
                                 saveAtIterations=FALSE,
                                 rootName="intervention_search_di",
                                 outputDir="/home/glen/postdoc/menopause_circuit",
                                 saveInfoCols=c("start","stop","npar",
                                                sprintf("par%02d",1:3),sprintf("delta%02d",1:3),sprintf("isB%02d",1:3),
                                                "refnpar","refstart","refstop",
                                                sprintf("refpar%02d",1:3),sprintf("refdelta%02d",1:3),sprintf("refisB%02d",1:3))
)
{
  #computes statistics for all kinds of interventions
  
  if(is.character(intInfo))
  {
    if(tolower(intInfo)=="default")
    {
      p=c("lns0","skill","lnp","lnk","n","rs","tscaled","lnrn","damh","b01","b02")
      
      intInfo = data.frame(expand.grid(start=intStarts,duration=intDurations,par01=p,delta01=delta,npar=1))
      #intInfo[,"stop"] = defaultStop
      intInfo[,"stop"] = intInfo[,"start"]+intInfo[,"duration"]
      intInfo[intInfo[,"stop"]>5e3,"stop"] = 1e4 #pool/equate late times for factoring
      for (i in 2:3)
      {
        intInfo[,sprintf("par%02d",i)] = NA
        intInfo[,sprintf("delta%02d",i)]=NA
        intInfo[,sprintf("isB%02d",i)]=NA
      }
      
      for (i in 1:nrow(intInfo)) 
      {
        intInfo[i,"isB01"] = grepl("b",intInfo[i,"par01"])
      }
      
    }
  }
  if(is.null(refInfo))
  {
    intInfo[,"refnpar"]=0
    intInfo[,"refstart"]=NA
    intInfo[,"refstop"]=defaultStop
    intInfo[,"refpar01"]=NA
    intInfo[,"refdelta01"]=NA
    intInfo[,"refisB01"]=NA
    
    for (i in 2:3)
    {
      intInfo[,sprintf("refpar%02d",i)] = NA
      intInfo[,sprintf("refdelta%02d",i)]=NA
      intInfo[,sprintf("refisB%02d",i)]=NA
    }
  } else
  {
    intInfo[,sprintf("ref%s",colnames(refInfo))]=refInfo
  }
  saveInfoCols = intersect(saveInfoCols,colnames(intInfo))
  
  if(is.null(RAND))  RAND = runif(n,0,1)
  
  #check for warnings
  if(intInfo[1,"npar"] == 1)
  {
    if(!is.na(intInfo[1,"par02"]))
    {
      if(!(intInfo[1,"par02"]=="")) warning("Ignoring par02 ***check that you set npar correctly***")
    }
  }
  
  
  pnames = c("lnp","lnk","n","rs","tshifted","tscaled","lnrn","damh")
  bnames = sprintf("b%02d",1:length(basisFunctions))
  
  funPar = list(refPar=refPar,basisFunctions=basisFunctions,hyperPar=hyperPar,
                lns0=lns0,lns0sd=lns0sd,reflns0=reflns0,reflns0sd=reflns0sd,
                gridSize=gridSize,mc.cores=mc.cores,times=times,n=n,
                intInfo=intInfo,
                pnames=pnames,
                lnLOD=lnLOD,refLnLOD=refLnLOD
  )
  
  prsub=list()
  for (kk in 1:nrow(intInfo))
  {
    
    intStart=intInfo[kk,"start"]
    intStop =intInfo[kk,"stop"]
    
    
    #reference intervention
    p=rep(0,length(pnames))
    names(p)=pnames
    bp=rep(0,length(bnames))
    names(bp)=bnames
    dlns0 = 0
    skill = 0
    event=NULL
    npar = intInfo[kk,"refnpar"]
    dHyperPar=c(0,0,0)
    if(npar>0)
    {
      
      for (ii in seq_len(npar))
      {
        iip = as.character(intInfo[kk,sprintf("refpar%02d",ii)]) #factors bad :(
        iid = intInfo[kk,sprintf("refdelta%02d",ii)]
        iib = intInfo[kk,sprintf("refisB%02d",ii)]
        #special cases:
        if("lns0"==tolower(iip)) #endowment
        {
          dlns0 = iid
        } else if ("skill"==tolower(iip)) 
        {
          skill = iid
          event="sdeath"

        } else if("rs"==tolower(iip)) #rs -> exp(delta) = always removal
        {
          p[iip]=exp(iid-log(20))
        } else if("tcp"==tolower(iip)) #~menarche timing
        {
          dHyperPar[2]=iid
        } else if(iib) #is basis par
        {
          if(iip=="b02") #alpha #should be same as exp(ln(alpha)+delta) = alpha*exp(delta) = alpha + alpha*(exp(delta)-1)
          {
            bp[iip]= (exp(iid)-1)*refPar[["b02"]]
          }
          else
          {
            bp[iip]=iid
          }
        }
        else p[iip]=iid
      }
    }
    #print("ref:")
    #print(dlns0)
    
    
    
    
    ref = Predict.di(par=refPar,lns0 = reflns0+dlns0, lns0sd = reflns0sd, 
                     basisFunctions = basisFunctions,times=times,
                     hyperPar = hyperPar+dHyperPar,
                     intPar=p,intStart=intStart,intStop=intStop,intBPar = bp,
                     intEvent=event,intEventPar=c(intStart,skill),
                     lnLOD=refLnLOD,Nsamp=n,RAND=RAND,
                     gridSize = gridSize,mc.cores=mc.cores)[["pop"]]
    
    ref[,"amh_after_int_start"] = ref[which(ref[,"t"] > intStart+.001)[1],"lnamh_obs"]
    if(intStop < max(ref[,"t"])) 
    {
      ref[,"amh_after_int"] = ref[which(ref[,"t"] > intStop+.001)[1],"lnamh_obs"]
      ref[,"amh_at_stop"]   = ref[which(ref[,"t"] > intStop-.001)[1],"lnamh_obs"]
    } else  
    {
      ref[,"amh_after_int"] = NA
      ref[,"amh_at_stop"] = NA
    }
    ref[,"amht50"] = min(subset(ref,amhDetectable < .5)[,"t"])
    ref[,"amht05"] = min(subset(ref,amhDetectable < .05)[,"t"])
    ref[,"amht25"] = min(subset(ref,amhDetectable < .25)[,"t"])
    ref[,"amht75"] = min(subset(ref,amhDetectable < .75)[,"t"])
    ref[,"amht95"] = min(subset(ref,amhDetectable < .95)[,"t"])
    
    #loss of S
    if(intStart > ref[1,"t"])
    {
      ind = max(which((ref[,"t"] < intStart-.001)))
      ref[,"lns_cond_before_int"] = ref[ind,"lns_cond"]
      ref[,"lns_mean_before_int"] = ref[ind,"lns_mean"]
    } else
    {
      ref[,"lns_cond_before_int"] = NA
      ref[,"lns_mean_before_int"] = NA
    }
    
    if(intStop < max(ref[,"t"]))
    {
      ref[,"lns_cond_after_int"] = ref[which((ref[,"t"] > intStop+.001))[1],"lns_cond"]
      ref[,"lns_mean_after_int"] = ref[which((ref[,"t"] > intStop+.001))[1],"lns_mean"]
      ref[,"lns_mean_at_stop"] = ref[which((ref[,"t"] > intStop-.001))[1],"lns_mean"]
    } else  
    {
      ref[,"lns_cond_after_int"] = NA
      ref[,"lns_mean_after_int"] = NA
      ref[,"lns_mean_at_stop"] = NA
    }
    
    ref[,"dlns_mean_int_vs_self"] = ref[,"lns_mean_at_stop"]-ref[,"lns_mean_before_int"]
    
    #amh slope features
    ref[,"amhslope_age20"] = ref[which.min(abs(ref[,"t"]-20)),"lnamhSlope"]
    ref[,"amhslope_age30"] = ref[which.min(abs(ref[,"t"]-30)),"lnamhSlope"]
    ref[,"amhslope_age40"] = ref[which.min(abs(ref[,"t"]-40)),"lnamhSlope"]
    
    ref[,"aveamhslope_20to30"] = mean(ref[ref[,"t"] >= 20 & ref[,"t"] <= 30,"lnamhSlope"],na.rm=T)
    ref[,"aveamhslope_30to40"] = mean(ref[ref[,"t"] >= 30 & ref[,"t"] <= 40,"lnamhSlope"],na.rm=T)
    
    #AMH std features
    ref[,"peak_amhsd"]  = max(ref[,"lnamh_obs_sd"],na.rm=T)
    ref[,"tpeak_amhsd"] = ref[which.max(ref[,"lnamh_obs_sd"]),"t"]
    ref[,"amhsd_age20"] = ref[which.min(abs(ref[,"t"]-20)),"lnamh_obs_sd"]
    ref[,"amhsd_age30"] = ref[which.min(abs(ref[,"t"]-30)),"lnamh_obs_sd"]
    ref[,"amhsd_age40"] = ref[which.min(abs(ref[,"t"]-40)),"lnamh_obs_sd"]
    ref[,"aveamhsd_20to30"] = mean(ref[ref[,"t"] >= 20 & ref[,"t"] <= 30,"lnamh_obs_sd"],na.rm=T)
    ref[,"aveamhsd_30to40"] = mean(ref[ref[,"t"] >= 30 & ref[,"t"] <= 40,"lnamh_obs_sd"],na.rm=T)
    
    #absolute AMH features
    for(jj in seq_along(amhSampleTimes))
    {
      ref[,sprintf("amhslope_age%02d",amhSampleTimes[jj])] = ref[which.min(abs(ref[,"t"]-amhSampleTimes[jj])),"lnamhSlope"]
      ref[,sprintf("amhsd_age%02d",amhSampleTimes[jj])] =ref[which.min(abs(ref[,"t"]-amhSampleTimes[jj])),"lnamh_obs_sd"]
      ref[,sprintf("amh_age%02d",amhSampleTimes[jj])] = ref[which.min(abs(ref[,"t"]-amhSampleTimes[jj])),"lnamh_obs"]
      ref[,sprintf("amh_true_age%02d",amhSampleTimes[jj])] = ref[which.min(abs(ref[,"t"]-amhSampleTimes[jj])),"lnamh_true"]
      ref[,sprintf("amhsd_true_age%02d",amhSampleTimes[jj])] =ref[which.min(abs(ref[,"t"]-amhSampleTimes[jj])),"lnamh_true_sd"]
      
    }
    #ref[,"amh_age10"] = ref[which.min(abs(ref[,"t"]-10)),"lnamh_obs"]
    #ref[,"amh_age20"] = ref[which.min(abs(ref[,"t"]-20)),"lnamh_obs"]
    #ref[,"amh_age30"] = ref[which.min(abs(ref[,"t"]-30)),"lnamh_obs"]
    #ref[,"amh_age40"] = ref[which.min(abs(ref[,"t"]-40)),"lnamh_obs"]
    #ref[,"amh_age50"] = ref[which.min(abs(ref[,"t"]-50)),"lnamh_obs"]
    
    #draw random sample from predicted curve
    app = approxfun(y=ref[,"t"],x=ref[,"surv"],yleft=NA,yright=min(ref[,'t']),ties = mean)
    tmref = app(RAND)
    statusref = 1*(!is.na(tmref)) 
    tmref[statusref==0] = max(times)
    
    statusrefpoi  = 1*(tmref <= 40 & statusref==1)
    tmrefpoi      = pmin(40,tmref)
    statusrefeorp = 1*(tmref <= 45  & statusref==1)
    tmrefeorp     = pmin(45,tmref)
    
    statusrefafter52 = 1*(tmref >= 52  & statusref==1)
    statusreflate    = 1*(tmref >= 55  & statusref==1)
    
    
    smref = ref[,"surv"]
    tref=ref[,"t"]
    
    #post-intervention menopause times:
    logi = ref[,"t"] > intStop+1e-4
    if(sum(logi) > 2)
    {
      app = approxfun(y=ref[logi,"t"],x=ref[logi,"surv"]/ref[logi,"surv"][1],yleft=NA,yright=min(ref[logi,'t']),ties = mean)
      tmrefpost = app(RAND)
      statusrefpost = 1*(!is.na(tmrefpost)) 
      tmrefpost[statusrefpost==0] = max(ref[logi,"t"])
      ref[,"posttm"] = if(all(is.na(statusrefpost))) NA else tryCatch(unname(summary(survfit(Surv(tmrefpost,statusrefpost)~1), rmean = rmeanMax)$table["rmean"]),error=function(e){return(NA)})
      ref[,"postt50"] = if(all(is.na(statusrefpost))) NA else tryCatch(unname(median(Surv(tmrefpost,statusrefpost))[[1]]),error=function(e){return(NA)})
      
    } else
    {
      ref[,"posttm"]=NA
      ref[,"postt50"]=NA
    }

    
    #end reference
    
    
    
    p=rep(0,length(pnames))
    names(p)=pnames
    bp=rep(0,length(bnames))
    names(bp)=bnames
    dlns0 = 0
    skill = 0
    event=NULL
    npar = intInfo[kk,"npar"]
    dHyperPar=c(0,0,0)
    #print(npar)
    for (ii in seq_len(npar))
    {
      iip = as.character(intInfo[kk,sprintf("par%02d",ii)]) #drops factoring :(
      iid = intInfo[kk,sprintf("delta%02d",ii)]
      iib = intInfo[kk,sprintf("isB%02d",ii)]
      #print(iip)
      #print(iid)
      #print(iib)
      if(iip=="") warning(sprintf("par%02d not found, skipping...",ii))
      #special cases:
      if("lns0"==tolower(iip)) #endowment
      {
        dlns0 = iid
      } else if ("skill"==tolower(iip)) 
      {
        skill = iid
        event="sdeath"
        #print('sdeath')
      } else if("rs"==tolower(iip)) #rs -> exp(delta) = always removal
      {
        p[iip]=exp(iid-log(20))
      } else if("tcp"==tolower(iip)) #~menarche timing
      {
        dHyperPar[2]=iid
      } else if(iib) #is basis par
      {
        if(iip=="b02") #alpha #should be same as exp(ln(alpha)+delta) = alpha*exp(delta) = alpha + alpha*(exp(delta)-1)
        {
          bp[iip]= (exp(iid)-1)*refPar[["b02"]]
        }
        else
        {
          bp[iip]=iid
        }
      }
      else p[iip]=iid
    }
    
    #print(intInfo[kk,])
    #print("p:")
    #print(p)
    #print("bp:")
    #print(bp)
    #print(dlns0)
    
    temp = tryCatch(Predict.di(par=refPar,lns0 = lns0+dlns0, lns0sd = lns0sd, 
                               basisFunctions = basisFunctions,times=times,
                               intPar=p,intStart=intStart,intStop=intStop,intBPar = bp,
                               intEvent=event,intEventPar=c(intStart,skill),
                               hyperPar = hyperPar+dHyperPar,
                               lnLOD=lnLOD,Nsamp=n,RAND=RAND,
                               gridSize = gridSize,mc.cores=mc.cores),error=function(e){return(NULL)})
    if(is.null(temp))
    {
      prsub[[kk]]=ref*NA
      prsub[[kk]][,"t"]=ref[,"t"]
      prsub[[kk]][,"success"]=FALSE
    } else
    {
      prsub[[kk]]=temp[["pop"]]
      prsub[[kk]][,"success"]=TRUE
    }
    
    prsub[[kk]][,"index"]=kk
    
    prsub[[kk]][,saveInfoCols] = intInfo[kk,saveInfoCols]
    
    prsub[[kk]][,"intStart"]=intStart
    prsub[[kk]][,"intStop"]=intStop
    prsub[[kk]][,"dt50"] = prsub[[kk]][,"t50"]-ref[1,"t50"]
    prsub[[kk]][,"dtave"] = prsub[[kk]][,"tm"]-ref[1,"tm"]
    prsub[[kk]][,sprintf("%sref",colnames(ref))] = ref
    
    
    #time when X% of people drop below AMH threshold
    prsub[[kk]][,"amht50"] = min(subset(prsub[[kk]],amhDetectable < .5)[,"t"])
    prsub[[kk]][,"amht05"] = min(subset(prsub[[kk]],amhDetectable < .05)[,"t"])
    prsub[[kk]][,"amht25"] = min(subset(prsub[[kk]],amhDetectable < .25)[,"t"])
    prsub[[kk]][,"amht75"] = min(subset(prsub[[kk]],amhDetectable < .75)[,"t"])
    prsub[[kk]][,"amht95"] = min(subset(prsub[[kk]],amhDetectable < .95)[,"t"])
    
    prsub[[kk]][,"amh_after_int_start"] = prsub[[kk]][which(prsub[[kk]][,"t"] > intStart+.001)[1],"lnamh_obs"]
    if(intStop < max(prsub[[kk]][,"t"])) 
    {
      prsub[[kk]][,"amh_after_int"] = prsub[[kk]][which(prsub[[kk]][,"t"] > intStop+.001)[1],"lnamh_obs"]
      prsub[[kk]][,"amh_at_stop"] = prsub[[kk]][which(prsub[[kk]][,"t"] > intStop-.001)[1],"lnamh_obs"]
    }
    else  
    {
      prsub[[kk]][,"amh_after_int"] = NA
      prsub[[kk]][,"amh_at_stop"] = NA
    }
    
    #AMH std features
    prsub[[kk]][,"peak_amhsd"]      = max(prsub[[kk]][,"lnamh_obs_sd"],na.rm=T)
    prsub[[kk]][,"tpeak_amhsd"]     = prsub[[kk]][which.max(prsub[[kk]][,"lnamh_obs_sd"]),"t"]
    prsub[[kk]][,"amhsd_age20"]     = prsub[[kk]][which.min(abs(prsub[[kk]][,"t"]-20)),"lnamh_obs_sd"]
    prsub[[kk]][,"amhsd_age30"]     = prsub[[kk]][which.min(abs(prsub[[kk]][,"t"]-30)),"lnamh_obs_sd"]
    prsub[[kk]][,"amhsd_age40"]     = prsub[[kk]][which.min(abs(prsub[[kk]][,"t"]-40)),"lnamh_obs_sd"]
    prsub[[kk]][,"aveamhsd_20to30"] = mean(prsub[[kk]][prsub[[kk]][,"t"] >= 20 & prsub[[kk]][,"t"] <= 30,"lnamh_obs_sd"],na.rm=T)
    prsub[[kk]][,"aveamhsd_30to40"] = mean(prsub[[kk]][prsub[[kk]][,"t"] >= 30 & prsub[[kk]][,"t"] <= 40,"lnamh_obs_sd"],na.rm=T)
    
    #loss of S
    if(intStart > prsub[[kk]][1,"t"])
    {
      ind = max(which((prsub[[kk]][,"t"] < intStart-.001)))
      prsub[[kk]][,"lns_cond_before_int"] = prsub[[kk]][ind,"lns_cond"]
      prsub[[kk]][,"lns_mean_before_int"] = prsub[[kk]][ind,"lns_mean"]
    } else
    {
      prsub[[kk]][,"lns_cond_before_int"] = NA
      prsub[[kk]][,"lns_mean_before_int"] = NA
    }
    
    if(intStop < max(prsub[[kk]][,"t"])) 
    {
      prsub[[kk]][,"lns_cond_after_int"] = prsub[[kk]][which((prsub[[kk]][,"t"] > intStop+.001))[1],"lns_cond"]
      prsub[[kk]][,"lns_mean_after_int"] = prsub[[kk]][which((prsub[[kk]][,"t"] > intStop+.001))[1],"lns_mean"]
      prsub[[kk]][,"lns_mean_at_stop"] = prsub[[kk]][which((prsub[[kk]][,"t"] > intStop-.001))[1],"lns_mean"]
    } else
    {
      prsub[[kk]][,"lns_cond_after_int"] = NA
      prsub[[kk]][,"lns_mean_after_int"] = NA
      prsub[[kk]][,"lns_mean_at_stop"] = NA
    }
    
    prsub[[kk]][,"dlns_mean_int_vs_self"] = prsub[[kk]][,"lns_mean_at_stop"]-prsub[[kk]][,"lns_mean_before_int"]
    prsub[[kk]][,"dlns_mean_at_stop"] = prsub[[kk]][,"lns_mean_at_stop"]-ref[,"lns_mean_at_stop"]
    
    prsub[[kk]][,"dlns_cond_before_int"] = prsub[[kk]][,"lns_cond_before_int"]-ref[,"lns_cond_before_int"]
    prsub[[kk]][,"dlns_mean_before_int"] = prsub[[kk]][,"lns_mean_before_int"]-ref[,"lns_mean_before_int"]
    prsub[[kk]][,"dlns_cond_after_int"] = prsub[[kk]][,"lns_cond_after_int"]-ref[,"lns_cond_after_int"]
    prsub[[kk]][,"dlns_mean_after_int"] = prsub[[kk]][,"lns_mean_after_int"]-ref[,"lns_mean_after_int"]
    
    
    #amh slope features
    prsub[[kk]][,"amhslope_age20"] = prsub[[kk]][which.min(abs(prsub[[kk]][,"t"]-20)),"lnamhSlope"]
    prsub[[kk]][,"amhslope_age30"] = prsub[[kk]][which.min(abs(prsub[[kk]][,"t"]-30)),"lnamhSlope"]
    prsub[[kk]][,"amhslope_age40"] = prsub[[kk]][which.min(abs(prsub[[kk]][,"t"]-40)),"lnamhSlope"]
    
    prsub[[kk]][,"aveamhslope_20to30"] = mean(prsub[[kk]][prsub[[kk]][,"t"] >= 20 & prsub[[kk]][,"t"] <= 30,"lnamhSlope"],na.rm=T)
    prsub[[kk]][,"aveamhslope_30to40"] = mean(prsub[[kk]][prsub[[kk]][,"t"] >= 30 & prsub[[kk]][,"t"] <= 40,"lnamhSlope"],na.rm=T)
    
    #absolute AMH features
    for(jj in seq_along(amhSampleTimes))
    {
      prsub[[kk]][,sprintf("amhslope_age%02d",amhSampleTimes[jj])] = prsub[[kk]][which.min(abs(prsub[[kk]][,"t"]-amhSampleTimes[jj])),"lnamhSlope"]
      prsub[[kk]][,sprintf("amhsd_age%02d",amhSampleTimes[jj])]    = prsub[[kk]][which.min(abs(prsub[[kk]][,"t"]-amhSampleTimes[jj])),"lnamh_obs_sd"]
      prsub[[kk]][,sprintf("amh_age%02d",amhSampleTimes[jj])]      = prsub[[kk]][which.min(abs(prsub[[kk]][,"t"]-amhSampleTimes[jj])),"lnamh_obs"]
      
      prsub[[kk]][,sprintf("amh_true_age%02d",amhSampleTimes[jj])]      = prsub[[kk]][which.min(abs(prsub[[kk]][,"t"]-amhSampleTimes[jj])),"lnamh_true"]
      prsub[[kk]][,sprintf("amhsd_true_age%02d",amhSampleTimes[jj])]    = prsub[[kk]][which.min(abs(prsub[[kk]][,"t"]-amhSampleTimes[jj])),"lnamh_true_sd"]
      
      
      prsub[[kk]][,sprintf("dlnamh_age%02d",amhSampleTimes[jj])]   = prsub[[kk]][,sprintf("amh_age%02d",amhSampleTimes[jj])]-prsub[[kk]][,sprintf("amh_age%02dref",amhSampleTimes[jj])]
      prsub[[kk]][,sprintf("dlnamhsd_age%02d",amhSampleTimes[jj])]   = prsub[[kk]][,sprintf("amhsd_age%02d",amhSampleTimes[jj])]-prsub[[kk]][,sprintf("amhsd_age%02dref",amhSampleTimes[jj])]
      prsub[[kk]][,sprintf("dlnamh_true_age%02d",amhSampleTimes[jj])]   = prsub[[kk]][,sprintf("amh_true_age%02d",amhSampleTimes[jj])]-prsub[[kk]][,sprintf("amh_true_age%02dref",amhSampleTimes[jj])]
      prsub[[kk]][,sprintf("dlnamhsd_true_age%02d",amhSampleTimes[jj])]   = prsub[[kk]][,sprintf("amhsd_true_age%02d",amhSampleTimes[jj])]-prsub[[kk]][,sprintf("amhsd_true_age%02dref",amhSampleTimes[jj])]
      
    }
    
    #relative risk
    prsub[[kk]][,"poirr"]      = prsub[[kk]][,"poi"]/prsub[[kk]][,"poiref"]
    prsub[[kk]][,"earlyrr"]    = prsub[[kk]][,"earlym"]/prsub[[kk]][,"earlymref"]
    prsub[[kk]][,"normalrr"]   = prsub[[kk]][,"normalm"]/prsub[[kk]][,"normalmref"]
    prsub[[kk]][,"laterr"]     = prsub[[kk]][,"latem"]/prsub[[kk]][,"latemref"]
    
    #odds ratio
    prsub[[kk]][,"poior"]      = (prsub[[kk]][,"poi"]/(1 - prsub[[kk]][,"poi"])) / (prsub[[kk]][,"poiref"]/(1 - prsub[[kk]][,"poiref"]))
    prsub[[kk]][,"earlyor"]      = (prsub[[kk]][,"earlym"]/(1 - prsub[[kk]][,"earlym"])) / (prsub[[kk]][,"earlymref"]/(1 - prsub[[kk]][,"earlymref"]))
    prsub[[kk]][,"normalor"]      = (prsub[[kk]][,"normalm"]/(1 - prsub[[kk]][,"normalm"])) / (prsub[[kk]][,"normalmref"]/(1 - prsub[[kk]][,"normalmref"]))
    prsub[[kk]][,"lateor"]      = (prsub[[kk]][,"latem"]/(1 - prsub[[kk]][,"latem"])) / (prsub[[kk]][,"latemref"]/(1 - prsub[[kk]][,"latemref"]))
    
    #rel steepness
    prsub[[kk]][,"tmicvrel"]  = prsub[[kk]][,"tmicv"]/prsub[[kk]][,"tmicvref"]
    
    #absolute AMH features
    prsub[[kk]][,"amh_age10"] = prsub[[kk]][which.min(abs(prsub[[kk]][,"t"]-10)),"lnamh_obs"]
    prsub[[kk]][,"amh_age20"] = prsub[[kk]][which.min(abs(prsub[[kk]][,"t"]-20)),"lnamh_obs"]
    prsub[[kk]][,"amh_age30"] = prsub[[kk]][which.min(abs(prsub[[kk]][,"t"]-30)),"lnamh_obs"]
    prsub[[kk]][,"amh_age40"] = prsub[[kk]][which.min(abs(prsub[[kk]][,"t"]-40)),"lnamh_obs"]
    prsub[[kk]][,"amh_age50"] = prsub[[kk]][which.min(abs(prsub[[kk]][,"t"]-50)),"lnamh_obs"]
    
    #change in amh
    prsub[[kk]][,"dlnamh_after_int_start"] = prsub[[kk]][,"amh_after_int_start"]-prsub[[kk]][,"amh_after_int_startref"]
    prsub[[kk]][,"dlnamh_after_int"] = prsub[[kk]][,"amh_after_int"]-prsub[[kk]][,"amh_after_intref"]
    prsub[[kk]][,"dlnamh_at_stop"] = prsub[[kk]][,"amh_at_stop"]-prsub[[kk]][,"amh_at_stopref"]

    logi = prsub[[kk]][,"t"] >= amhObsWindow[1] & prsub[[kk]][,"t"] <= amhObsWindow[2]
    prsub[[kk]][,"dlnamh_ave"]       = mean(prsub[[kk]][logi,"lnamh_obs"]-ref[logi,"lnamh_obs"],na.rm=T)
    
    #draw random sample from predicted curve
    if(prsub[[kk]][1,"success"])
    {
      app = approxfun(y=prsub[[kk]][,"t"],x=prsub[[kk]][,"surv"],yleft=NA,yright=min(prsub[[kk]][,"t"]),ties = mean)
      tm = app(RAND)
      status= 1*(!is.na(tm)) 
      tm[status==0] = max(times)
      
      #post-intervention menopause times:
      logi = prsub[[kk]][,"t"] > intStop+1e-4
      if(sum(logi) > 2)
      {
        app = approxfun(y=prsub[[kk]][logi,"t"],x=prsub[[kk]][logi,"surv"]/prsub[[kk]][logi,"surv"][1],yleft=NA,yright=min(prsub[[kk]][logi,'t']),ties = mean)
        tmpost = app(RAND)
        statuspost = 1*(!is.na(tmpost)) 
        tmpost[statuspost==0] = max(prsub[[kk]][logi,"t"])
        prsub[[kk]][,"posttm"] = if(all(is.na(statuspost))) NA else tryCatch(unname(summary(survfit(Surv(tmpost,statuspost)~1), rmean = rmeanMax)$table["rmean"]),error=function(e){return(NA)})
        prsub[[kk]][,"postt50"] = if(all(is.na(statuspost))) NA else tryCatch(unname(median(Surv(tmpost,statuspost))[[1]]),error=function(e){return(NA)})
      } else
      {
        prsub[[kk]][,"posttm"]  = NA
        prsub[[kk]][,"postt50"] = NA
      }
      
    } else
    {
      tm = rep(NA,n)
      status = rep(NA,n)
      
      prsub[[kk]][,"posttm"] = NA
      prsub[[kk]][,"postt50"] = NA
    }
    

    
    #age-adjusted amh - it's the same (is that right? we ARE comparing same age so... I think so?)
    fitMe=FALSE
    if(prsub[[kk]][1,"success"] & fitMe) #only attempt if we actually have data
    {
      logi = prsub[[kk]][,"t"] >= amhObsWindow[1] & prsub[[kk]][,"t"] <= amhObsWindow[2]
      dftemp = data.frame(lnamh=c(prsub[[kk]][logi,"lnamh_obs"],ref[logi,"lnamh_obs"]),
                          t=c(prsub[[kk]][logi,"t"],ref[logi,"t"]),
                          label=c(rep("case",nrow(prsub[[kk]][logi,])),rep("control",nrow(ref[logi,])))
      )
      dftemp[,"label"] = factor(dftemp[,"label"],c("control","case"))
      mod = tryCatch(gam(lnamh~s(t,k=4)+label,data=dftemp),error=function(e){return(NULL)})
      print(coef(mod))
      if(!is.null(mod)) prsub[[kk]][,"dlnamh_ave_adj"]       = coef(mod)["labelcase"]
      else prsub[[kk]][,"dlnamh_ave_adj"]= NA
    } else
    {
      prsub[[kk]][,"dlnamh_ave_adj"] = NA
    }
    
    
    #HRs
    if(prsub[[kk]][1,"success"]) #only attempt if we actually have data
    {
    sv2 = Surv(c(tm,tmref),c(status,statusref))
    label = c(rep("case",length(tm)),rep("control",length(tmref)))
    label = factor(label,c("control","case"))
    m = coxph(sv2~label)
    C = summary(m)$coefficients
    #print(head(C))
    prsub[[kk]][,"hr"]       = exp(C["labelcase","coef"])
    prsub[[kk]][,"lnhr"]     = C["labelcase","coef"]
    
    #poi
    statuspoi = 1*(tm <= 40 & status==1)
    tmpoi = pmin(40,tm)
    sv2 = Surv(c(tmpoi,tmrefpoi),c(statuspoi,statusrefpoi))
    m = coxph(sv2~label)
    C = summary(m)$coefficients
    prsub[[kk]][,"poihr"]    = exp(C["labelcase","coef"])
    prsub[[kk]][,"poilnhr"]  = C["labelcase","coef"]
    
    #early or poi
    statuseorp = 1*(tm <= 45  & status==1)
    tmeorp = pmin(45,tm)
    sv2 = Surv(c(tmeorp,tmrefeorp),c(statuseorp,statusrefeorp))
    m = coxph(sv2~label)
    C = summary(m)$coefficients
    prsub[[kk]][,"eorphr"]    = exp(C["labelcase","coef"])
    prsub[[kk]][,"eorplnhr"]  = C["labelcase","coef"]
    
    #after 52
    statusafter52 = 1*(tm >= 52  & status==1)
    sv2 = Surv(c(tm,tmref),c(statusafter52,statusrefafter52))
    m = coxph(sv2~label)
    C = summary(m)$coefficients
    prsub[[kk]][,"after52hr"]    = exp(C["labelcase","coef"])
    prsub[[kk]][,"after52lnhr"]  = C["labelcase","coef"]
    
    #late (after 55)
    statuslate = 1*(tm >= 55  & status==1)
    sv2 = Surv(c(tm,tmref),c(statuslate,statusreflate))
    m = coxph(sv2~label)
    C = summary(m)$coefficients
    prsub[[kk]][,"latehr"]    = exp(C["labelcase","coef"])
    prsub[[kk]][,"latelnhr"]  = C["labelcase","coef"]
    
    #after 52 odds ratio
    statusafter52 = 1*(tm >= 52  & status==1)
    m = glm(st~label,data=data.frame(label=label,st=c(statusafter52,statusrefafter52)),family=binomial)
    C = summary(m)$coefficients
    prsub[[kk]][,"after52or"]    = exp(C["labelcase","Estimate"])
    prsub[[kk]][,"after52lnor"]  = C["labelcase","Estimate"]
    } else #predict failed
    {
      prsub[[kk]][,"hr"]       = NA
      prsub[[kk]][,"lnhr"]     = NA
      
      prsub[[kk]][,"poihr"]    = NA
      prsub[[kk]][,"poilnhr"]  = NA
      
      prsub[[kk]][,"eorphr"]    = NA
      prsub[[kk]][,"eorplnhr"]  = NA
      
      prsub[[kk]][,"after52hr"]    = NA
      prsub[[kk]][,"after52lnhr"]  = NA
      
      prsub[[kk]][,"latehr"]    = NA
      prsub[[kk]][,"latelnhr"]  = NA
      
      prsub[[kk]][,"after52or"]    = NA
      prsub[[kk]][,"after52lnor"]  = NA
    }
    
    #multinomial result (Zhu's RRR)
    multinomial_fit=NULL
    if(prsub[[kk]][1,"success"]) #only attempt if we actually have data
    {
      menopause_age_combined = c(tm, tmref)
      menopause_observed     = c(status == 1, statusref == 1)
      menopause_category = cut(menopause_age_combined,
                             breaks = c(-Inf, 40, 45, 50, 52, Inf),
                             labels = c("<40", "40-44", "45-49", "50-51", ">=52"),
                             right  = FALSE)                      # bins are [a, b)
      menopause_category = relevel(menopause_category, ref = "50-51")
      
      multinomial_fit = tryCatch(multinom(menopause_category ~ label,
                               data   = subset(data.frame(menopause_category = menopause_category,
                                                   label              = label),!is.na(menopause_category)),
                               subset = menopause_observed,
                               trace  = FALSE),error=function(e){return(NULL)})
    }
    if(is.null(multinomial_fit))
    {
      prsub[[kk]][,"rrrpoi"]      = NA
      prsub[[kk]][,"lnrrrpoi"]    = NA
      prsub[[kk]][,"rrr4044"]     = NA
      prsub[[kk]][,"lnrrr4044"]   = NA
      prsub[[kk]][,"rrr4549"]     = NA
      prsub[[kk]][,"lnrrr4549"]   = NA
      prsub[[kk]][,"rrr52plus"]   = NA
      prsub[[kk]][,"lnrrr52plus"] = NA
    } else
    {
      log_rrr_by_category    = coef(multinomial_fit)[, "labelcase"]
      log_rrr_se_by_category = summary(multinomial_fit)$standard.errors[, "labelcase"]
      
      prsub[[kk]][,"rrrpoi"]      = exp(log_rrr_by_category["<40"])
      prsub[[kk]][,"lnrrrpoi"]    = log_rrr_by_category["<40"]
      prsub[[kk]][,"rrr4044"]     = exp(log_rrr_by_category["40-44"])
      prsub[[kk]][,"lnrrr4044"]   = log_rrr_by_category["40-44"]
      prsub[[kk]][,"rrr4549"]     = exp(log_rrr_by_category["45-49"])
      prsub[[kk]][,"lnrrr4549"]   = log_rrr_by_category["45-49"]
      prsub[[kk]][,"rrr52plus"]   = exp(log_rrr_by_category[">=52"])
      prsub[[kk]][,"lnrrr52plus"] = log_rrr_by_category[">=52"]
    }

    
  }
  prInt=do.call(rbind,prsub)
  
  
  return(list(prInt=prInt,par=funPar))
}




InterventionSearch.di.old = function(refPar,
                                     basisFunctions,
                                     lns0,
                                     lns0sd,
                                     hyperPar=c(log(2),14,log(1.4)),
                                     gridSize=101,
                                     #gridSize=21,
                                     mc.cores=1,
                                     #times=seq(0,85,by=1),
                                     times=seq(0,150,by=.5),
                                     n=2e4, #number of draws to take for menopause timing
                                     intStarts=seq(0,45,by=5),
                                     intStops=rep(1e4,length(intStarts)),
                                     delta = seq(-2,2,length=21),
                                     intPar = list(lns0=-1,skill=-2,lnp=1,lnk=2,n=3,rs=4,tscaled=6,lnk_and_tscaled=c(2,6),lnrn=7,damh=8),
                                     intBPar = list(b01=1,b02=2),
                                     amhSampleTimes=seq(0,50,by=5), #TO DO: ADD THIS FUNCTIONALITY
                                     includePlots=FALSE,
                                     saveAtIterations=FALSE,
                                     refIntPar = NULL,
                                     refIntBPar = NULL,
                                     refDelta=0,
                                     rootName="intervention_search_di",
                                     xlim=c(0,65),
                                     outputDir="/home/glen/postdoc/menopause_circuit"
)
{
  #computes statistics for all kinds of interventions
  
  funPar = list(refPar=refPar,basisFunctions=basisFunctions,hyperPar=hyperPar,
                lns0=lns0,lns0sd=lns0sd,
                gridSize=gridSize,mc.cores=mc.cores,times=times,n=n,
                intStarts=intStarts,intStops=intStops,delta=delta,
                intPar=intPar,intBPar=intBPar,
                refIntPar=refIntPar,refIntBPar=refIntBPar,refDelta=refDelta
  )
  
  
  bParInt = c(rep(F,length(intPar)),rep(T,length(intBPar)))
  intPar = c(intPar,intBPar)
  
  
  
  refBParInt=FALSE
  if(!is.null(refIntPar) & !is.null(refIntBPar)) stop("Currently can't handle simulataneous int and BInt")
  else if(!is.null(refIntPar)) #reference intervenes on standard par
  {
    refBParInt = FALSE
    if(is.list(refIntPar)) stop("refIntPar should be vector of single intervention")
  }
  else if(!is.null(refIntBPar))  #reference intervenes on basis par
  {
    refBParInt = TRUE
    refIntPar=refIntBPar
    if(is.list(refIntBPar)) stop("refIntBPar should be vector of single intervention")
  }
  
  
  
  
  
  prInt=list()
  lg=list()
  lgm=list()
  lga=list()
  lgr=list()
  for (kk in 1:length(intStarts))
  {
    
    intStart=intStarts[kk]
    intStop=intStops[kk]
    
    
    #reference intervention
    p=rep(0,20)
    bp=p
    dlns0 = 0
    skill=0
    event=NULL
    for (ii in seq_along(refIntPar))
    {
      #special cases:
      if(refIntPar[ii] < 0) #endowment
      {
        if(refIntPar[ii] == -1) dlns0 = refDelta
        else if (refIntPar[ii] == -2) 
        {
          skill = refDelta
          event="sdeath"
        }
      } else if(refIntPar[ii] == 4) #rs -> exp(delta) = always removal
      {
        p[refIntPar[ii]]=exp(refDelta-log(20))
      } else if(refBParInt) 
      {
        if(refIntPar[ii]==2) #alpha #should be same as exp(ln(alpha)+delta) = alpha*exp(delta) = alpha + alpha*(exp(delta)-1)
        {
          bp[refIntPar[ii]]= (exp(refDelta)-1)*refPar[["b02"]]
        }
        else
        {
          bp[refIntPar[ii]]=refDelta
        }
      }
      else p[refIntPar[ii]]=refDelta
    }
    
    
    
    ref = Predict.di(par=refPar,lns0 = lns0+dlns0, lns0sd = lns0sd, 
                     basisFunctions = basisFunctions,times=times,
                     hyperPar = hyperPar,
                     intPar=p,intStart=intStart,intStop=intStop,intBPar = bp,
                     intEvent=event,intEventPar=c(intStart,skill),
                     gridSize = gridSize,mc.cores=mc.cores)[["pop"]]
    
    ref[,"amh_after_int_start"] = ref[which(ref[,"t"] > intStart+.001)[1],"lnamh_obs"]
    if(intStop < max(ref[,"t"])) 
    {
      ref[,"amh_after_int"] = ref[which(ref[,"t"] > intStop+.001)[1],"lnamh_obs"]
      ref[,"amh_at_stop"] = ref[which(ref[,"t"] > intStop-.001)[1],"lnamh_obs"]
    } else  
    {
      ref[,"amh_after_int"] = NA
      ref[,"amh_at_stop"] = NA
    }
    ref[,"amht50"] = min(subset(ref,amhDetectable < .5)[,"t"])
    ref[,"amht05"] = min(subset(ref,amhDetectable < .05)[,"t"])
    ref[,"amht25"] = min(subset(ref,amhDetectable < .25)[,"t"])
    ref[,"amht75"] = min(subset(ref,amhDetectable < .75)[,"t"])
    ref[,"amht95"] = min(subset(ref,amhDetectable < .95)[,"t"])
    
    #loss of S
    if(intStart > ref[1,"t"])
    {
      ind = max(which((ref[,"t"] < intStart-.001)))
      ref[,"lns_cond_before_int"] = ref[ind,"lns_cond"]
      ref[,"lns_mean_before_int"] = ref[ind,"lns_mean"]
    } else
    {
      ref[,"lns_cond_before_int"] = NA
      ref[,"lns_mean_before_int"] = NA
    }
    
    if(intStop < max(ref[,"t"]))
    {
      ref[,"lns_cond_after_int"] = ref[which((ref[,"t"] > intStop+.001))[1],"lns_cond"]
      ref[,"lns_mean_after_int"] = ref[which((ref[,"t"] > intStop+.001))[1],"lns_mean"]
      ref[,"lns_mean_at_stop"] = ref[which((ref[,"t"] > intStop-.001))[1],"lns_mean"]
    } else  
    {
      ref[,"lns_cond_after_int"] = NA
      ref[,"lns_mean_after_int"] = NA
      ref[,"lns_mean_at_stop"] = NA
    }
    
    ref[,"dlns_mean_int_vs_self"] = ref[,"lns_mean_at_stop"]-ref[,"lns_mean_before_int"]
    
    #amh slope features
    ref[,"amhslope_age20"] = ref[which.min(abs(ref[,"t"]-20)),"lnamhSlope"]
    ref[,"amhslope_age30"] = ref[which.min(abs(ref[,"t"]-30)),"lnamhSlope"]
    ref[,"amhslope_age40"] = ref[which.min(abs(ref[,"t"]-40)),"lnamhSlope"]
    
    ref[,"aveamhslope_20to30"] = mean(ref[ref[,"t"] >= 20 & ref[,"t"] <= 30,"lnamhSlope"],na.rm=T)
    ref[,"aveamhslope_30to40"] = mean(ref[ref[,"t"] >= 30 & ref[,"t"] <= 40,"lnamhSlope"],na.rm=T)
    
    #AMH std features
    ref[,"peak_amhsd"]  = max(ref[,"lnamh_obs_sd"],na.rm=T)
    ref[,"tpeak_amhsd"] = ref[which.max(ref[,"lnamh_obs_sd"]),"t"]
    ref[,"amhsd_age20"] = ref[which.min(abs(ref[,"t"]-20)),"lnamh_obs_sd"]
    ref[,"amhsd_age30"] = ref[which.min(abs(ref[,"t"]-30)),"lnamh_obs_sd"]
    ref[,"amhsd_age40"] = ref[which.min(abs(ref[,"t"]-40)),"lnamh_obs_sd"]
    ref[,"aveamhsd_20to30"] = mean(ref[ref[,"t"] >= 20 & ref[,"t"] <= 30,"lnamh_obs_sd"],na.rm=T)
    ref[,"aveamhsd_30to40"] = mean(ref[ref[,"t"] >= 30 & ref[,"t"] <= 40,"lnamh_obs_sd"],na.rm=T)
    
    #absolute AMH features
    for(jj in seq_along(amhSampleTimes))
    {
      ref[,sprintf("amhslope_age%02d",amhSampleTimes[jj])] = ref[which.min(abs(ref[,"t"]-amhSampleTimes[jj])),"lnamhSlope"]
      ref[,sprintf("amhsd_age%02d",amhSampleTimes[jj])] =ref[which.min(abs(ref[,"t"]-amhSampleTimes[jj])),"lnamh_obs_sd"]
      ref[,sprintf("amh_age%02d",amhSampleTimes[jj])] = ref[which.min(abs(ref[,"t"]-amhSampleTimes[jj])),"lnamh_obs"]
    }
    #ref[,"amh_age10"] = ref[which.min(abs(ref[,"t"]-10)),"lnamh_obs"]
    #ref[,"amh_age20"] = ref[which.min(abs(ref[,"t"]-20)),"lnamh_obs"]
    #ref[,"amh_age30"] = ref[which.min(abs(ref[,"t"]-30)),"lnamh_obs"]
    #ref[,"amh_age40"] = ref[which.min(abs(ref[,"t"]-40)),"lnamh_obs"]
    #ref[,"amh_age50"] = ref[which.min(abs(ref[,"t"]-50)),"lnamh_obs"]
    
    #draw random sample from predicted curve
    app = approxfun(y=ref[,"t"],x=ref[,"surv"],yleft=NA,yright=min(ref[,'t']),ties = mean)
    tmref = app(runif(n,0,1))
    statusref= 1*(!is.na(tmref)) 
    tmref[statusref==0] = max(times)
    
    statusrefpoi = 1*(tmref <= 40 & statusref==1)
    tmrefpoi = pmin(40,tmref)
    statusrefeorp = 1*(tmref <= 45  & statusref==1)
    tmrefeorp = pmin(45,tmref)
    
    statusrefafter52 = 1*(tmref >= 52  & statusref==1)
    statusreflate = 1*(tmref >= 55  & statusref==1)
    
    
    smref = ref[,"surv"]
    tref=ref[,"t"]
    
    #end reference
    
    
    pr = list()
    g = list()
    gm=list()
    ga=list()
    gr=list()
    for (i in seq_along(intPar))
    {
      prsub=list()
      
      
      
      for (j in seq_along(delta))
      {
        p=rep(0,20)
        bp=p
        dlns0 = 0
        skill=0
        event=NULL
        for (ii in seq_along(intPar[[i]]))
        {
          #special cases:
          if(intPar[[i]][ii] < 0) #endowment
          {
            if(intPar[[i]][ii] == -1) dlns0 = delta[j] 
            else if (intPar[[i]][ii] == -2) 
            {
              skill = delta[j] 
              event="sdeath"
            }
          } else if(intPar[[i]][ii] == 4) #rs -> exp(delta) = always removal
          {
            p[intPar[[i]][ii]]=exp(delta[j]-log(20))
          } else if(bParInt[i]) 
          {
            if(intPar[[i]][ii]==2) #alpha #should be same as exp(ln(alpha)+delta) = alpha*exp(delta) = alpha + alpha*(exp(delta)-1)
            {
              bp[intPar[[i]][ii]]= (exp(delta[j])-1)*refPar[["b02"]]
            }
            else
            {
              bp[intPar[[i]][ii]]=delta[j] 
            }
          }
          else p[intPar[[i]][ii]]=delta[j]
        }
        
        temp = tryCatch(Predict.di(par=refPar,lns0 = lns0+dlns0, lns0sd = lns0sd, 
                                   basisFunctions = basisFunctions,times=times,
                                   intPar=p,intStart=intStart,intStop=intStop,intBPar = bp,
                                   intEvent=event,intEventPar=c(intStart,skill),
                                   hyperPar = hyperPar,
                                   gridSize = gridSize,mc.cores=mc.cores),error=function(e){return(NULL)})
        if(is.null(temp))
        {
          prsub[[j]]=ref*NA
          prsub[[j]][,"t"]=ref[,"t"]
          prsub[[j]][,"success"]=FALSE
        } else
        {
          prsub[[j]]=temp[["pop"]]
          prsub[[j]][,"success"]=TRUE
        }
        prsub[[j]][,"delta"] = round(delta[j],2)
        prsub[[j]][,"scale"] = round(exp(delta[j]),2)
        prsub[[j]][,"intPar"] = names(intPar)[i]
        prsub[[j]][,"dt50"] = prsub[[j]][,"t50"]-ref[1,"t50"]
        prsub[[j]][,"dtave"] = prsub[[j]][,"tm"]-ref[1,"tm"]
        prsub[[j]][,sprintf("%sref",colnames(ref))] = ref
        
        
        #time when X% of people drop below AMH threshold
        prsub[[j]][,"amht50"] = min(subset(prsub[[j]],amhDetectable < .5)[,"t"])
        prsub[[j]][,"amht05"] = min(subset(prsub[[j]],amhDetectable < .05)[,"t"])
        prsub[[j]][,"amht25"] = min(subset(prsub[[j]],amhDetectable < .25)[,"t"])
        prsub[[j]][,"amht75"] = min(subset(prsub[[j]],amhDetectable < .75)[,"t"])
        prsub[[j]][,"amht95"] = min(subset(prsub[[j]],amhDetectable < .95)[,"t"])
        
        prsub[[j]][,"amh_after_int_start"] = prsub[[j]][which(prsub[[j]][,"t"] > intStart+.001)[1],"lnamh_obs"]
        if(intStop < max(prsub[[j]][,"t"])) 
        {
          prsub[[j]][,"amh_after_int"] = prsub[[j]][which(prsub[[j]][,"t"] > intStop+.001)[1],"lnamh_obs"]
          prsub[[j]][,"amh_at_stop"] = prsub[[j]][which(prsub[[j]][,"t"] > intStop-.001)[1],"lnamh_obs"]
        }
        else  
        {
          prsub[[j]][,"amh_after_int"] = NA
          prsub[[j]][,"amh_at_stop"] = NA
        }
        
        #AMH std features
        prsub[[j]][,"peak_amhsd"]      = max(prsub[[j]][,"lnamh_obs_sd"],na.rm=T)
        prsub[[j]][,"tpeak_amhsd"]     = prsub[[j]][which.max(prsub[[j]][,"lnamh_obs_sd"]),"t"]
        prsub[[j]][,"amhsd_age20"]     = prsub[[j]][which.min(abs(prsub[[j]][,"t"]-20)),"lnamh_obs_sd"]
        prsub[[j]][,"amhsd_age30"]     = prsub[[j]][which.min(abs(prsub[[j]][,"t"]-30)),"lnamh_obs_sd"]
        prsub[[j]][,"amhsd_age40"]     = prsub[[j]][which.min(abs(prsub[[j]][,"t"]-40)),"lnamh_obs_sd"]
        prsub[[j]][,"aveamhsd_20to30"] = mean(prsub[[j]][prsub[[j]][,"t"] >= 20 & prsub[[j]][,"t"] <= 30,"lnamh_obs_sd"],na.rm=T)
        prsub[[j]][,"aveamhsd_30to40"] = mean(prsub[[j]][prsub[[j]][,"t"] >= 30 & prsub[[j]][,"t"] <= 40,"lnamh_obs_sd"],na.rm=T)
        
        #loss of S
        if(intStart > prsub[[j]][1,"t"])
        {
          ind = max(which((prsub[[j]][,"t"] < intStart-.001)))
          prsub[[j]][,"lns_cond_before_int"] = prsub[[j]][ind,"lns_cond"]
          prsub[[j]][,"lns_mean_before_int"] = prsub[[j]][ind,"lns_mean"]
        } else
        {
          prsub[[j]][,"lns_cond_before_int"] = NA
          prsub[[j]][,"lns_mean_before_int"] = NA
        }
        
        if(intStop < max(prsub[[j]][,"t"])) 
        {
          prsub[[j]][,"lns_cond_after_int"] = prsub[[j]][which((prsub[[j]][,"t"] > intStop+.001))[1],"lns_cond"]
          prsub[[j]][,"lns_mean_after_int"] = prsub[[j]][which((prsub[[j]][,"t"] > intStop+.001))[1],"lns_mean"]
          prsub[[j]][,"lns_mean_at_stop"] = prsub[[j]][which((prsub[[j]][,"t"] > intStop-.001))[1],"lns_mean"]
        } else
        {
          prsub[[j]][,"lns_cond_after_int"] = NA
          prsub[[j]][,"lns_mean_after_int"] = NA
          prsub[[j]][,"lns_mean_at_stop"] = NA
        }
        
        prsub[[j]][,"dlns_mean_int_vs_self"] = prsub[[j]][,"lns_mean_at_stop"]-prsub[[j]][,"lns_mean_before_int"]
        prsub[[j]][,"dlns_mean_at_stop"] = prsub[[j]][,"lns_mean_at_stop"]-ref[,"lns_mean_at_stop"]
        
        prsub[[j]][,"dlns_cond_before_int"] = prsub[[j]][,"lns_cond_before_int"]-ref[,"lns_cond_before_int"]
        prsub[[j]][,"dlns_mean_before_int"] = prsub[[j]][,"lns_mean_before_int"]-ref[,"lns_mean_before_int"]
        prsub[[j]][,"dlns_cond_after_int"] = prsub[[j]][,"lns_cond_after_int"]-ref[,"lns_cond_after_int"]
        prsub[[j]][,"dlns_mean_after_int"] = prsub[[j]][,"lns_mean_after_int"]-ref[,"lns_mean_after_int"]
        
        
        #amh slope features
        prsub[[j]][,"amhslope_age20"] = prsub[[j]][which.min(abs(prsub[[j]][,"t"]-20)),"lnamhSlope"]
        prsub[[j]][,"amhslope_age30"] = prsub[[j]][which.min(abs(prsub[[j]][,"t"]-30)),"lnamhSlope"]
        prsub[[j]][,"amhslope_age40"] = prsub[[j]][which.min(abs(prsub[[j]][,"t"]-40)),"lnamhSlope"]
        
        prsub[[j]][,"aveamhslope_20to30"] = mean(prsub[[j]][prsub[[j]][,"t"] >= 20 & prsub[[j]][,"t"] <= 30,"lnamhSlope"],na.rm=T)
        prsub[[j]][,"aveamhslope_30to40"] = mean(prsub[[j]][prsub[[j]][,"t"] >= 30 & prsub[[j]][,"t"] <= 40,"lnamhSlope"],na.rm=T)
        
        #absolute AMH features
        for(jj in seq_along(amhSampleTimes))
        {
          prsub[[j]][,sprintf("amhslope_age%02d",amhSampleTimes[jj])] = prsub[[j]][which.min(abs(prsub[[j]][,"t"]-amhSampleTimes[jj])),"lnamhSlope"]
          prsub[[j]][,sprintf("amhsd_age%02d",amhSampleTimes[jj])]    = prsub[[j]][which.min(abs(prsub[[j]][,"t"]-amhSampleTimes[jj])),"lnamh_obs_sd"]
          prsub[[j]][,sprintf("amh_age%02d",amhSampleTimes[jj])]      = prsub[[j]][which.min(abs(prsub[[j]][,"t"]-amhSampleTimes[jj])),"lnamh_obs"]
        }
        
        #relative risk
        prsub[[j]][,"poirr"]      = prsub[[j]][,"poi"]/prsub[[j]][,"poiref"]
        prsub[[j]][,"earlyrr"]    = prsub[[j]][,"earlym"]/prsub[[j]][,"earlymref"]
        prsub[[j]][,"normalrr"]   = prsub[[j]][,"normalm"]/prsub[[j]][,"normalmref"]
        prsub[[j]][,"laterr"]     = prsub[[j]][,"latem"]/prsub[[j]][,"latemref"]
        
        #odds ratio
        prsub[[j]][,"poior"]      = (prsub[[j]][,"poi"]/(1 - prsub[[j]][,"poi"])) / (prsub[[j]][,"poiref"]/(1 - prsub[[j]][,"poiref"]))
        prsub[[j]][,"earlyor"]      = (prsub[[j]][,"earlym"]/(1 - prsub[[j]][,"earlym"])) / (prsub[[j]][,"earlymref"]/(1 - prsub[[j]][,"earlymref"]))
        prsub[[j]][,"normalor"]      = (prsub[[j]][,"normalm"]/(1 - prsub[[j]][,"normalm"])) / (prsub[[j]][,"normalmref"]/(1 - prsub[[j]][,"normalmref"]))
        prsub[[j]][,"lateor"]      = (prsub[[j]][,"latem"]/(1 - prsub[[j]][,"latem"])) / (prsub[[j]][,"latemref"]/(1 - prsub[[j]][,"latemref"]))
        
        #rel steepness
        prsub[[j]][,"tmicvrel"]  = prsub[[j]][,"tmicv"]/prsub[[j]][,"tmicvref"]
        
        #absolute AMH features
        prsub[[j]][,"amh_age10"] = prsub[[j]][which.min(abs(prsub[[j]][,"t"]-10)),"lnamh_obs"]
        prsub[[j]][,"amh_age20"] = prsub[[j]][which.min(abs(prsub[[j]][,"t"]-20)),"lnamh_obs"]
        prsub[[j]][,"amh_age30"] = prsub[[j]][which.min(abs(prsub[[j]][,"t"]-30)),"lnamh_obs"]
        prsub[[j]][,"amh_age40"] = prsub[[j]][which.min(abs(prsub[[j]][,"t"]-40)),"lnamh_obs"]
        prsub[[j]][,"amh_age50"] = prsub[[j]][which.min(abs(prsub[[j]][,"t"]-50)),"lnamh_obs"]
        
        #change in amh
        prsub[[j]][,"dlnamh_after_int_start"] = prsub[[j]][,"amh_after_int_start"]-prsub[[j]][,"amh_after_int_startref"]
        prsub[[j]][,"dlnamh_after_int"] = prsub[[j]][,"amh_after_int"]-prsub[[j]][,"amh_after_intref"]
        prsub[[j]][,"dlnamh_at_stop"] = prsub[[j]][,"amh_at_stop"]-prsub[[j]][,"amh_at_stopref"]
        prsub[[j]][,"dlnamh_age10"]     = prsub[[j]][,"amh_age10"]-prsub[[j]][,"amh_age10ref"]
        prsub[[j]][,"dlnamh_age20"]     = prsub[[j]][,"amh_age20"]-prsub[[j]][,"amh_age20ref"]
        prsub[[j]][,"dlnamh_age30"]     = prsub[[j]][,"amh_age30"]-prsub[[j]][,"amh_age30ref"]
        prsub[[j]][,"dlnamh_age40"]     = prsub[[j]][,"amh_age40"]-prsub[[j]][,"amh_age40ref"]
        prsub[[j]][,"dlnamh_age50"]     = prsub[[j]][,"amh_age50"]-prsub[[j]][,"amh_age50ref"]
        
        prsub[[j]][,"dlnamh_ave"]       = mean(prsub[[j]][,"lnamh_obs"]-ref[,"lnamh_obs"],na.rm=T)
        
        #draw random sample from predicted curve
        if(prsub[[j]][1,"success"])
        {
          app = approxfun(y=prsub[[j]][,"t"],x=prsub[[j]][,"surv"],yleft=NA,yright=min(prsub[[j]][,"t"]),ties = mean)
          tm = app(runif(n,0,1))
          status= 1*(!is.na(tm)) 
          tm[status==0] = max(times)
        } else
        {
          tm = rep(NA,n)
          status = rep(NA,n)
        }
        
        
        
        #HRs
        sv2 = Surv(c(tm,tmref),c(status,statusref))
        label = c(rep("case",length(tm)),rep("control",length(tmref)))
        label = factor(label,c("control","case"))
        m = coxph(sv2~label)
        C = summary(m)$coefficients
        #print(head(C))
        prsub[[j]][,"hr"]       = exp(C["labelcase","coef"])
        prsub[[j]][,"lnhr"]     = C["labelcase","coef"]
        
        #poi
        statuspoi = 1*(tm <= 40 & status==1)
        tmpoi = pmin(40,tm)
        sv2 = Surv(c(tmpoi,tmrefpoi),c(statuspoi,statusrefpoi))
        m = coxph(sv2~label)
        C = summary(m)$coefficients
        prsub[[j]][,"poihr"]    = exp(C["labelcase","coef"])
        prsub[[j]][,"poilnhr"]  = C["labelcase","coef"]
        
        #early or poi
        statuseorp = 1*(tm <= 45  & status==1)
        tmeorp = pmin(45,tm)
        sv2 = Surv(c(tmeorp,tmrefeorp),c(statuseorp,statusrefeorp))
        m = coxph(sv2~label)
        C = summary(m)$coefficients
        prsub[[j]][,"eorphr"]    = exp(C["labelcase","coef"])
        prsub[[j]][,"eorplnhr"]  = C["labelcase","coef"]
        
        #after 52
        statusafter52 = 1*(tm >= 52  & status==1)
        sv2 = Surv(c(tm,tmref),c(statusafter52,statusrefafter52))
        m = coxph(sv2~label)
        C = summary(m)$coefficients
        prsub[[j]][,"after52hr"]    = exp(C["labelcase","coef"])
        prsub[[j]][,"after52lnhr"]  = C["labelcase","coef"]
        
        #late (after 55)
        statuslate = 1*(tm >= 55  & status==1)
        sv2 = Surv(c(tm,tmref),c(statuslate,statusreflate))
        m = coxph(sv2~label)
        C = summary(m)$coefficients
        prsub[[j]][,"latehr"]    = exp(C["labelcase","coef"])
        prsub[[j]][,"latelnhr"]  = C["labelcase","coef"]
      }
      
      prsub = do.call(rbind,prsub)
      
      if(includePlots)
      {
        g[[i]] = ggplot(subset(prsub, t>= xlim[1] & t<=xlim[2]),aes(x=t,y=exp(lns_mean),colour=factor(scale)))+
          geom_line()+
          geom_line(data=subset(ref, t>= xlim[1] & t<=xlim[2]),colour="black")+
          scico::scale_colour_scico_d(palette='roma')+
          scale_y_log10(limits=c(10,NA))+annotation_logticks(sides='l')+
          labs(x="Age",y="Non-growing follicles",title=names(intPar)[i],colour="")+
          theme_minimal(base_size=16)
        
        gm[[i]] = ggplot(subset(prsub, t>= xlim[1] & t<=xlim[2]),aes(x=t,y=surv,colour=factor(scale)))+
          geom_line()+
          geom_line(data=subset(ref, t>= xlim[1] & t<=xlim[2]),colour="black")+
          scico::scale_colour_scico_d(palette='roma')+
          labs(x="Age",y="Menopause-free Survival",title=names(intPar)[i],colour="")+
          theme_minimal(base_size=16)
        
        ga[[i]] = ggplot(subset(prsub, t>= xlim[1] & t<=xlim[2]),aes(x=t,y=exp(lnamh_true),colour=factor(scale)))+
          geom_line()+
          geom_line(data=subset(ref, t>= xlim[1] & t<=xlim[2]),colour="black")+
          scico::scale_colour_scico_d(palette='roma')+
          scale_y_log10(limits=c(1,NA))+annotation_logticks(sides='l')+
          labs(x="Age",y="AMH",title=names(intPar)[i],colour="")+
          theme_minimal(base_size=16)
        
        gr[[i]] = ggplot(subset(prsub, t>= xlim[1] & t<=xlim[2]),aes(x=t,y=loss_ratio,colour=factor(scale)))+
          geom_line()+
          geom_line(data=subset(ref, t>= xlim[1] & t<=xlim[2]),colour="black")+
          scico::scale_colour_scico_d(palette='roma')+
          scale_y_log10(limits=c(1e-2,100))+annotation_logticks(sides='l')+
          labs(x="Age",y="Aging loss / Feedback loss",title=names(intPar)[i],colour="")+
          theme_minimal(base_size=16)
      }
      
      pr[[i]] = prsub
    }
    pr = do.call(rbind,pr)
    prInt[[kk]]=pr
    prInt[[kk]][,"intStart"]=intStart
    prInt[[kk]][,"intStop"]=intStop
    
    
    if(includePlots)
    {
      library(cowplot)
      gleg = ggdraw(get_legend(g[[1]]))
      for (i in 1:length(g)) g[[i]] = g[[i]]+theme(legend.position="none")
      g[[length(g)+1]] = gleg
      
      nrow=ceiling(sqrt(length(g)))
      ncol=1
      while(nrow*ncol < length(g)) ncol=ncol+1
      
      lg[[kk]] = marrangeGrob(g,nrow=nrow,ncol=ncol,top=NULL)
      
      gleg = ggdraw(get_legend(gm[[1]]))
      for (i in 1:length(gm)) gm[[i]] = gm[[i]]+theme(legend.position="none")
      gm[[length(gm)+1]] = gleg
      
      lgm[[kk]] = marrangeGrob(gm,nrow=nrow,ncol=ncol,top=NULL)
      
      gleg = ggdraw(get_legend(ga[[1]]))
      for (i in 1:length(ga)) ga[[i]] = ga[[i]]+theme(legend.position="none")
      ga[[length(ga)+1]] = gleg
      
      lga[[kk]] = marrangeGrob(ga,nrow=nrow,ncol=ncol,top=NULL)
      
      
      gleg = ggdraw(get_legend(gr[[1]]))
      for (i in 1:length(gr)) gr[[i]] = gr[[i]]+theme(legend.position="none")
      gr[[length(gr)+1]] = gleg
      
      lgr[[kk]] = marrangeGrob(gr,nrow=nrow,ncol=ncol,top=NULL)
    }
    
    
    
    if(saveAtIterations)
    {
      write.csv(pr,sprintf("%s/results/%s_parameter_tuning_age%.0f.csv",outputDir,rootName,intStart),row.names=F)
    }
  }
  prInt=do.call(rbind,prInt)
  
  
  return(list(prInt=prInt,par=funPar,lg=lg,lgm=lgm,lga=lga,lgr=lgr))
}

## Calibration checks for Predict.di population predictions against individual data.
## pop = Predict.di(...)$pop  (or fit$pr$pop)

ReducedChiSquared.di = function(pop, data, hdata,
                                follicleNoise = 0.15,    # dnoise in BIC.di (use fit$loss$sigma["lns"] if estimated)
                                amhNoise      = 0.3,     # amhnoise in BIC.di (use fit$loss$sigma["amh"] if estimated)
                                amhAgeRange   = c(0, 50))# as BIC.di: avoids the detection floor
{
  ## standardized residual z = (y - E[y | age]) / sqrt(between-woman var + noise^2); mean z^2 ~ 1 if calibrated
  ## lns_cond_sd and lnamh_obs_sd are between-woman spread only, so the measurement noise is added here
  StandardizedResiduals = function(ages, observed, meanColumn, sdColumn, noise)
  {
    predictedMean = approx(pop$t, pop[[meanColumn]], xout = ages)$y
    predictedSd   = approx(pop$t, pop[[sdColumn]],   xout = ages)$y
    (observed - predictedMean) / sqrt(predictedSd^2 + noise^2)
  }
  follicleResiduals = StandardizedResiduals(data$age, log(data$follicles), "lns_cond", "lns_cond_sd", follicleNoise)
  amhRows = !is.na(hdata$LBXAMH) & hdata$RIDAGEYR >= amhAgeRange[1] & hdata$RIDAGEYR <= amhAgeRange[2]
  amhResiduals = StandardizedResiduals(hdata$RIDAGEYR[amhRows], hdata$LBXAMH[amhRows], "lnamh_obs", "lnamh_obs_sd", amhNoise)
  
  Summarize = function(z) c(reducedChiSquared = mean(z^2, na.rm = TRUE), meanResidual = mean(z, na.rm = TRUE), n = sum(!is.na(z)))
  rbind(follicles = Summarize(follicleResiduals), amh = Summarize(amhResiduals))
}


MenopauseQuantileResiduals.di = function(pop, ttedata, eventWidth = 1)
{
  ## randomized quantile residuals (Dunn & Smyth 1996, "Randomized Quantile Residuals", doi:10.1080/10618600.1996.10474708)
  ## u = F(age at menopause) is Uniform(0,1) if the predicted distribution is right; z = qnorm(u) is then N(0,1)
  ## events reported in whole years: u ~ U(F(t), F(t + eventWidth)); censored at t: u ~ U(F(t), 1)
  CumulativeMenopause = function(age) 1 - approx(pop$t, pop$surv, xout = age, rule = 2)$y
  lowerProbability = CumulativeMenopause(ttedata$stop)
  upperProbability = ifelse(ttedata$status == 1, CumulativeMenopause(ttedata$stop + eventWidth), 1)
  quantileResidual = qnorm(runif(nrow(ttedata), lowerProbability, upperProbability))
  c(reducedChiSquared = mean(quantileResidual^2), meanResidual = mean(quantileResidual), n = length(quantileResidual))
}


NodeQuantileResiduals.di = function(byNode, data, hdata,
                                    follicleNoise = 0.15, amhNoise = 0.3,
                                    lnLOD = log(0.02), beta = 0.75,     # as in Predict.di
                                    epsilon = 1e-6,                     # as in Predict.di's conditional mean
                                    amhAgeRange = c(0, 50))
{
  ## byNode = Predict.di(...)$byNode. Uses the full node mixture, not just its mean and sd:
  ## u_i = P(Y <= y_i | age_i) = sum_q w_q Phi((y_i - mu_q(age_i)) / noise) / sum_q w_q,  z_i = qnorm(u_i) ~ N(0,1)
  ## follicles: nodes weighted by w_q (sm_q + epsilon), i.e. conditional on not menopausal (lns_cond)
  ## AMH: nodes weighted by w_q, mean Detection(lnamh_q + amhsc) (lnamh_obs); byNode$lnamh already includes amhsc
  nodeList = split(byNode, byNode$node)
  QuantileResiduals = function(ages, observed, NodeMean, NodeWeight, noise)
  {
    cumulativeProbability = 0; totalWeight = 0
    for (nodeFrame in nodeList)
    {
      weightAtAges = nodeFrame$weight[1] * NodeWeight(nodeFrame, ages)
      cumulativeProbability = cumulativeProbability + weightAtAges * pnorm(observed, NodeMean(nodeFrame, ages), noise)
      totalWeight = totalWeight + weightAtAges
    }
    qnorm(cumulativeProbability / totalWeight)
  }
  InterpolateColumn = function(nodeFrame, column, ages) approx(nodeFrame$t, nodeFrame[[column]], xout = ages)$y
  
  follicleResiduals = QuantileResiduals(data$age, log(data$follicles),
                                        function(nodeFrame, ages) InterpolateColumn(nodeFrame, "lns", ages),
                                        function(nodeFrame, ages) InterpolateColumn(nodeFrame, "surv", ages) + epsilon,
                                        follicleNoise)
  amhRows = !is.na(hdata$LBXAMH) & hdata$RIDAGEYR >= amhAgeRange[1] & hdata$RIDAGEYR <= amhAgeRange[2]
  amhResiduals = QuantileResiduals(hdata$RIDAGEYR[amhRows], (hdata$LBXAMH[amhRows]),
                                   function(nodeFrame, ages) Detection(InterpolateColumn(nodeFrame, "lnamh", ages), lnLOD = lnLOD, beta = beta),
                                   function(nodeFrame, ages) 1,
                                   amhNoise)
  
  Summarize = function(z) c(reducedChiSquared = mean(z^2, na.rm = TRUE), meanResidual = mean(z, na.rm = TRUE), n = sum(!is.na(z)))
  rbind(follicles = Summarize(follicleResiduals), amh = Summarize(amhResiduals))
}