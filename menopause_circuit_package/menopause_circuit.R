library(deSolve)
library(statmod) #gq = gauss.quad.prob(gridSize,"normal",mu=0,sigma=1)
library(nloptr)
library(survival)
library(parallel)
library(KernSmooth) #locpoly for derivatives



#anovulation: menstruation without ovulation (no corpus luteum)
#   O’Connor, K. A. et al. Progesterone and ovulation across stages of the transition to menopause. Menopause 16, 1178–1187 (2009).
gReferenceAnovulation = data.frame(
  age=c(27.11,30.1,32.77,34.57,36.04,37.48,38.83,42.26,41.38,40.31,43.34,44.01,45.25,44.77,45.77,47.24,46.37,47.72,48.92,46.92,48.2,48.48,49.32,49.6,50.59,51.67,50.11,51.11,53.7,55.42,52.43),
  prob=c(0.119,0.0198,0,0.0198,0.0602,0.0198,0.041,0,0.0588,0.1204,0.0397,0.0198,0.0404,0.0807,0.0992,0.0999,0.2381,0.2395,0.2388,0.1792,0.1792,0.2005,0.1594,0.1608,0.1799,0.1991,0.2983,0.3804,0.4782,0.3995,0.4208)
)

#nhanes_menopause_distribution.csv
  #this is everybody in NHANES< including hysterectomies
gReferenceSurvivalCurveNHANESALL = data.frame(
  t = 0:65,
  s = c(1.000000e+00, 9.999713e-01, 9.999370e-01, 9.998962e-01, 9.998476e-01, 9.997897e-01, 9.997207e-01, 9.996386e-01, 9.995407e-01, 9.994241e-01,
  9.992852e-01, 9.991198e-01, 9.989227e-01, 9.986880e-01, 9.984084e-01, 9.980754e-01, 9.976789e-01, 9.972067e-01, 9.966444e-01, 9.959749e-01,
  9.951779e-01, 9.942292e-01, 9.931002e-01, 9.917568e-01, 9.901586e-01, 9.882580e-01, 9.859985e-01, 9.833133e-01, 9.801239e-01, 9.763376e-01,
  9.718458e-01, 9.665215e-01, 9.602163e-01, 9.527583e-01, 9.439487e-01, 9.335595e-01, 9.213314e-01, 9.069722e-01, 8.901570e-01, 8.705306e-01,
  8.477125e-01, 8.213073e-01, 7.909207e-01, 7.561833e-01, 7.167845e-01, 6.725168e-01, 6.233325e-01, 5.694095e-01, 5.112227e-01, 4.496111e-01,
  3.858257e-01, 3.215364e-01, 2.587741e-01, 1.997857e-01, 1.467937e-01, 1.016799e-01, 6.565177e-02, 3.898534e-02, 2.095282e-02, 9.999576e-03,
  4.142323e-03, 1.449657e-03, 4.149829e-04, 9.350637e-05, 1.584184e-05, 1.910838e-06),
  h = c(2.630177e-05, 3.133490e-05, 3.733117e-05, 4.447490e-05, 5.298565e-05, 6.312503e-05, 7.520469e-05, 8.959592e-05, 1.067411e-04, 1.271671e-04,
        1.515019e-04, 1.804935e-04, 2.150328e-04, 2.561817e-04, 3.052048e-04, 3.636091e-04, 4.331896e-04, 5.160851e-04, 6.148436e-04, 7.325006e-04,
        8.726725e-04, 1.039668e-03, 1.238620e-03, 1.475643e-03, 1.758023e-03, 2.094440e-03, 2.495233e-03, 2.972723e-03, 3.541586e-03, 4.219307e-03,
        5.026717e-03, 5.988634e-03, 7.134624e-03, 8.499911e-03, 1.012646e-02, 1.206427e-02, 1.437290e-02, 1.712331e-02, 2.040004e-02, 2.430381e-02,
        2.895460e-02, 3.449538e-02, 4.109644e-02, 4.896069e-02, 5.832985e-02, 6.949190e-02, 8.278992e-02, 9.863267e-02, 1.175071e-01, 1.399934e-01,
        1.667826e-01, 1.986983e-01, 2.367213e-01, 2.820205e-01, 3.359882e-01, 4.002832e-01, 4.768817e-01, 5.681381e-01, 6.768575e-01, 8.063815e-01,
        9.606914e-01, 1.144530e+00, 1.363548e+00, 1.624478e+00, 1.935339e+00, 2.305688e+00),
  lower=NA,
  upper=NA
)

#natural menopause only #excludes hysterectomies 
gReferenceSurvivalCurveNHANES  = data.frame(
  t = c(15,19,20,22,23,24,25,26,27,28,29,30,31,32,33,34,35,36,37,38,39,40,41,42,43,44,45,46,47,48,49,50,51,52,53,54,55,56,57,58,59,60),
  s = c(0.99974,0.99923,0.99872,0.99847,0.99834,0.99808,0.9977,0.99732,0.99681,0.99655,0.99617,0.99131,0.99042,0.98824,0.98658,0.98492,0.97661,0.97125,0.9669,0.95578,0.94518,0.90722,0.89904,0.87131,0.8515,0.83348,0.7554,0.7278,0.68486,0.623,0.56677,0.39527,0.34837,0.25827,0.20792,0.16652,0.08,0.05546,0.0377,0.02109,0.01061,0),
  h=NA,
  lower=c(0.99939,0.99862,0.99793,0.9976,0.99744,0.99711,0.99664,0.99617,0.99556,0.99525,0.9948,0.98926,0.98826,0.98586,0.98404,0.98222,0.97327,0.96755,0.96295,0.95124,0.94015,0.90081,0.89239,0.86392,0.84366,0.82527,0.74594,0.718,0.67464,0.61236,0.5559,0.38459,0.33797,0.24876,0.19912,0.15846,0.07421,0.05062,0.03371,0.01813,0.00856,NA),
  upper=c(1,0.99985,0.99951,0.99933,0.99924,0.99905,0.99876,0.99846,0.99806,0.99785,0.99754,0.99337,0.99258,0.99063,0.98913,0.98762,0.97997,0.97496,0.97087,0.96035,0.95023,0.91367,0.90574,0.87876,0.85942,0.84178,0.76498,0.73772,0.69523,0.63383,0.57786,0.40625,0.35909,0.26816,0.21711,0.17498,0.08624,0.06077,0.04217,0.02452,0.01314,NA)
)

#reference hormone levels
#t=0 was ovulation, I added 14 days (t0); t < t0 is follicular phase
gReferenceE2 = data.frame(
  t0=14,
  t = c(-1.0,  0.0,  1.0,  2.0,  3.0, 4.1,  5.0,  6.1,  7.0,  8.1,  9.1, 10.0, 11.1, 12.0, 13.1, 14.1, 15.0, 16.0, 16.9, 18.0, 18.9, 20.0, 21.0, 22.0, 23.0,
        24.1, 25.0, 26.0, 27.0, 28.1),
  e2 = c(0.97, 1.03, 0.92, 0.85, 0.85, 0.97, 1.05, 1.10, 1.36, 1.44, 1.77, 2.44, 3.21, 4.33, 6.26, 4.49, 2.08, 1.77, 2.15, 2.69, 2.97, 3.23, 3.72, 3.31, 3.36,
        3.33, 2.31, 2.10, 1.18, 1.03)
)

#reference inhibinb
#t=0 was ovulation, I added 14 days (t0); t < t0 is follicular phase
#    Wunder, D. M., Bersinger, N. A., Yared, M., Kretschmer, R. & Birkhäuser, M. H. Statistically significant changes of antimüllerian hormone and inhibin levels during the physiologic menstrual cycle in reproductive age women. Fertil. Steril. 89, 927–933 (2008).
gReferenceInhb = data.frame(
  t0=14,
  t=c(-1.5,  0.5,  2.5,  4.5,  6.5,  8.5,  9.9, 11.0, 12.0, 13.0, 13.9, 15.0, 16.0, 17.0, 18.0, 19.4, 21.5, 23.5, 25.5, 28.0),
  inhb=c(50.9, 57.0, 63.0, 76.7, 83.1, 80.1, 73.9, 63.0, 68.7, 57.0, 77.9, 93.6, 59.4, 35.7, 21.2, 21.4, 13.8, 16.9, 17.2, 22.8)
)

#from lancet paper
#Collaborative Group on Hormonal Factors in Breast Cancer. Menarche, menopause, and breast cancer risk: individual participant meta-analysis, including 118 964 women with breast cancer from 117 epidemiological studies. Lancet Oncol. 13, 1141–1151 (2012).
gReferenceSurvivalCurve = data.frame(t=c(35.00000, 35.02256, 36.01534, 37.03069, 38.02347, 39.01624, 40.05415, 40.05415,
                                                  41.02437, 42.03971, 43.03249, 44.02527, 45.04061, 46.01083, 47.00361, 48.01895,
                                                  49.01173, 50.00451, 51.01986, 52.03520, 53.02798, 54.02076, 55.03610, 56.05144,
                                                  57.04422, 58.01444, 59.05235, 60.00000, 61.00000),
                                      s=c(1.000000000, 0.994511526, 0.992316086, 0.989023052, 0.983534578, 0.968166834,
                                                0.936333667, 0.936333667, 0.929747515, 0.895718993, 0.879253571, 0.861690470,
                                                0.815587238, 0.784851833, 0.698133926, 0.632272238, 0.574094379, 0.436882527,
                                                0.344676188, 0.216245887, 0.156970350, 0.111964858, 0.058177817, 0.030735446,
                                                0.020856197, 0.013172325, 0.010976948, 0.007683851, 0.000000000)
)

#Bull, J. R. et al. Real-world menstrual cycle characteristics of more than 600,000 menstrual cycles. NPJ Digit. Med. 2, 83 (2019).
gReferenceFollicularTime = data.frame(age=c(19, 20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 30, 31, 32, 33, 34, 35, 36, 37, 38, 39, 40, 41, 42, 43, 44, 45),
                                      tf=c(18.0, 18.1, 18.4, 18.1, 18.0, 18.0, 18.0, 17.8, 17.7, 17.5, 17.3, 17.2, 17.0, 16.8, 16.5,
                                           16.3, 16.1, 15.9, 15.5, 15.5, 15.3, 15.0, 14.9, 14.8,14.7, 14.6, 14.6),
                                      tl=12.3 #approx luteal time
                                      )
gReferenceFollicularTime[,"tp"] = gReferenceFollicularTime[,"tl"]+gReferenceFollicularTime[,"tf"] #total period time

#    Ferrell, R. J. et al. Hypoestrogenic ‘inactive phases’ at the start of the menstrual cycle: changes with age and reproductive stage, and relationship to follicular depletion. Fertil. Steril. 98, 1246-53.e1–3 (2012).
gInactivePhase = data.frame(t=c(0.0,  0.3,  0.5,  1.0,  1.5,  2.5,  3.2, 4.4,  5.4,  6.4,  7.5,  8.5,  9.7, 10.6, 11.4, 12.3, 13.2, 14.2,
                                0.0,  0.3,  0.6,  1.0,  1.4,  1.9,  2.6, 3.4,  4.0,  4.7,  5.5,  6.4,  7.5,  8.5,  9.6, 10.6, 11.7, 12.8,
                                13.7, 14.7,  0.0,  0.3,  0.5,  1.0,  1.5,  2.4,  3.1,  3.9,  4.4,  5.1,  5.9,  6.7, 7.4,  8.5,  9.5, 10.5,
                                11.6, 12.7, 13.8, 14.7,  0.0,  0.4,  1.0,  1.5,  2.5,  3.2,  3.7,  4.2,  4.8,  5.5,  6.4,  7.3,  8.5,  9.5,
                                10.5, 11.7, 12.7, 13.8, 14.7),
                            p=c(1.00, 0.88, 0.77, 0.69, 0.63, 0.59, 0.50, 0.42, 0.32, 0.25, 0.20, 0.19, 0.17, 0.16, 0.15, 0.14, 0.13, 0.13,
                                1.00, 0.88, 0.78, 0.69, 0.62, 0.55, 0.47, 0.38, 0.29, 0.22, 0.15, 0.11, 0.09, 0.06, 0.06, 0.04, 0.04, 0.04,
                                0.04, 0.03, 1.00, 0.88, 0.77, 0.69, 0.63, 0.56, 0.50, 0.39, 0.31, 0.24, 0.17, 0.12, 0.08, 0.05, 0.02, 0.01,
                                0.01, 0.00, 0.00, 0.00, 1.00, 0.88, 0.77, 0.70, 0.65, 0.57, 0.50, 0.40, 0.31, 0.23, 0.13, 0.07, 0.02, 0.01, 
                                0.01, 0.00, 0.00, 0.00, 0.00),
                            stage=c("50+", "50+", "50+", "50+", "50+", "50+", "50+", "50+", "50+", "50+", "50+", "50+", "50+", "50+", "50+",
                                    "50+", "50+", "50+", "45-49", "45-49", "45-49", "45-49", "45-49", "45-49", "45-49", "45-49", "45-49", 
                                    "45-49", "45-49", "45-49","45-49", "45-49", "45-49", "45-49", "45-49", "45-49", "45-49", "45-49", "40-44",
                                    "40-44", "40-44", "40-44", "40-44", "40-44", "40-44", "40-44", "40-44", "40-44", "40-44", "40-44", "40-44",
                                    "40-44", "40-44", "40-44", "40-44", "40-44", "40-44", "40-44", "<40",   "<40", "<40",   "<40",   "<40",   
                                    "<40",   "<40",   "<40",   "<40",   "<40",   "<40",   "<40",   "<40",   "<40",   "<40",   "<40",   "<40",
                                    "<40",   "<40" ),
                            ageLow=c(rep(49.9,18),rep(44.9,20),rep(39.9,20),rep(34.9,19)), #exclusive, same default as cut
                            ageHigh=c(rep(55,18),rep(49.9,20),rep(44.9,20),rep(39.9,19) ) #inclusive, same default as cut
           )

#O’Connor, K. A., Holman, D. J. & Wood, J. W. Menstrual cycle variability and the perimenopause. Am. J. Hum. Biol. 13, 465–478 (2001).
gWaitingTimeQuantiles = data.frame(t=c(-9.3, -8.5, -7.2, -4.1, -1.3, -0.1, -9.1, -7.3, -4.4, -2.6, -0.1, -9.1, -7.4, -4.0, -1.3, -0.4, -5.8, -9.2,
                                       -7.7, -3.9, -1.9, -1.3, -6.0, -9.1, -8.0, -5.0, -3.5, -6.5),
                                   days=c(16.5, 15.5, 16.5, 11.6, 9.9, 12.0, 21.8, 22.3, 20.6, 18.4, 19.1, 25.9, 25.6, 25.7, 28.4, 33.6, 25.4, 29.6,
                                          29.6, 33.1, 56.1, 85.7, 30.6, 45.7, 41.7, 73.2, 82.5, 45.2),
                                   q=c(0.01, 0.01, 0.01, 0.01, 0.01, 0.01, 0.10, 0.10, 0.10, 0.10, 0.10, 0.50, 0.50, 0.50, 0.50, 0.50, 0.50, 
                                       0.90, 0.90, 0.90, 0.90, 0.90, 0.90, 0.99, 0.99, 0.99, 0.99, 0.99)
                                     )

MakeS = function(df,maxAge=65,noise=1)
{
  stop = df[,"age_menopause"]
  status = df[,"menopause"]
  stop[!is.na(status) & status==0] = df[!is.na(status) & status==0,"RIDAGEYR"]
  if(noise >0) stop = stop+rnorm(length(stop),0,noise)*(status)
  stop[ifelse(is.na(status==0 & stop >= maxAge),F,status==0 & stop >= maxAge)] = NA #assume these are errors
  s = Surv(stop,status)
  return(s)
}

Sigmoid <- function(x) 
{
  ifelse(x >= 0,
         1 / (1 + exp(-x)),
         exp(x) / (1 + exp(x)))
}

FindMatchInd = function(x,y,dropOutOfRange=T)
{
  if(dropOutOfRange)
  {
    i=which.min(abs(x-y))
    i[x < min(y)]=NA
    i[x > max(y)]=NA
    return(i)
  }
  else return(which.min(abs(x-y)))
}

LMScaleWaitingModelByAge = function(sim, #WaitingModel$sim
                                targetAgg, #aggregated data
                                v = c("e2","fsh","lng","amh"),
                                logScale=!(grepl("ln",v)),
                                ageCol="t",
                                vtarget = c("LBXEST","LBXFSH","LBXLUH","LBXAMH"),
                                targetAgeCol="RIDAGEYR",
                                nsim=100, #max number to fit with
                                ageLimits=c(20,60),
                                includeIntercept=TRUE #probably unfair but good for now #I don't really care about this if model gets rest
)
{
  #assumes sim = a*obs + noise
  #estimates a and noise using aggregated values
  
  ids = 1:nrow(sim)
  if(nsim < length(ids)) nsim = sample(ids,nsim)
  
  #age cuts
  targetAgg = targetAgg[targetAgg[,targetAgeCol] >= ageLimits[1] & targetAgg[,targetAgeCol] <= ageLimits[2], ]
  
  dt = c(diff(targetAgg[,targetAgeCol])/2,median(diff(targetAgg[,targetAgeCol])/2))
  
  mdf = data.frame(age=c(sim[ids,ageCol,]))
  for (j in 1:length(v))
  {
    mdf[,v[j]] = c(sim[ids,v[j],])
    if(logScale[j]) mdf[,v[j]] = log(mdf[,v[j]])
  }
  
  

  
  cuts = c(targetAgg[1,targetAgeCol]-dt[1],targetAgg[,targetAgeCol]+dt)
  agg = aggregate(mdf[,v,drop=F],by=list(ageCut=cut(mdf[,"age"],cuts)),mean,na.rm=T,drop=F)
  agg[,sprintf("%ssd",v)] = aggregate(mdf[,v,drop=F],by=list(ageCut=cut(mdf[,"age"],cuts)),sd,na.rm=T,drop=F)[,v]
  
  #return(list(agg=agg,agg0=targetAgg))
  
  
  a = rep(1,length(v)) #scale
  b = rep(0,length(v)) #intercept
  s = numeric(length(v)) #noise strength
  simup=sim
  for (i in 1:length(vtarget))
  {
    x = agg[,v[i]]
    y = targetAgg[,vtarget[i]]

    print(v[i])
    
    if(includeIntercept)
    {
      if(logScale[i]) mod = lm(y~x)
      else mod = lm(y~x)
      a[i] = coef(mod)["x"]
      b[i] = coef(mod)["(Intercept)"]
    } else
    {
      if(logScale[i]) 
      {
        mod = lm(I(y-x)~1)
        a[i] = 1
        b[i] = coef(mod)["(Intercept)"]
      }
      else 
      {
        mod = lm(y~x-1)
        a[i] = coef(mod)["x"]
        b[i] = 0
      }
    }
    #print(mod)
    
    #s[i] = sqrt(mean(targetAgg[,sprintf("%ssd",vtarget[i])]^2)+sd(targetAgg[,sprintf("%ssd",vtarget[i])])^2-sd(x*a[i])^2)
    s[i] = sqrt( median(targetAgg[,sprintf("%ssd",vtarget[i])]^2,na.rm=T)-median(agg[,sprintf("%ssd",v[i])]*a[i],na.rm=T)^2 )
    #now update:
    if(logScale[i]) 
    {
      #print(a[i])
      #print(b[i])
      #print(v[i])
      simup[,v[i],] = exp(b[i]+a[i]*log(sim[,v[i],])+rnorm(nrow(sim)*dim(sim)[3],0,s[i]) )
    }
    else simup[,v[i],] = b[i]+a[i]*sim[,v[i],]+rnorm(nrow(sim)*dim(sim)[3],0,s[i])
  }
  

  results = list(sim=simup,a=a,s=s,b=b)
  return(results)
}

CorWaitingModelByAge = function(m, #WaitingModel
                               targetAgg, #aggregated data
                               v = c("e2","fsh","lng"),
                               vnoise=rep(0,length(v)),
                               logScale=!(grepl("ln",v)),
                               ageCol="t",
                               vtarget = c("LBXEST","LBXFSH","LBXLUH"),
                               targetAgeCol="RIDAGEYR",
                               w="default", #weights
                               nsim=100, #max number to fit with
                               ageLimits=c(20,60),
                               #minN=2,
                               ipnoise=1/3, #1/average time from start of period to min E2 cut
                               corMethod="spearman"
)
{
  #correlation across features
  
  ids = 1:nrow(m$sim)
  if(nsim < length(ids)) nsim = sample(ids,nsim)
  
  #age cuts
  targetAgg = targetAgg[targetAgg[,targetAgeCol] >= ageLimits[1] & targetAgg[,targetAgeCol] <= ageLimits[2], ]
  
  dt = c(diff(targetAgg[,targetAgeCol])/2,median(diff(targetAgg[,targetAgeCol])/2))
  
  mdf = data.frame(age=c(m$sim[ids,ageCol,]))
  for (j in 1:length(v))
  {
    mdf[,v[j]] = c(m$sim[ids,v[j],])
    if(logScale[j]) mdf[,v[j]] = log(mdf[,v[j]])
    if(vnoise[j] > 1e-7) mdf[,v[j]] = mdf[,v[j]] + rnorm(nrow(mdf),0,vnoise[j])
  }
  
  
  if(is.character(w))
  {
    w = c(rep(1/length(vtarget),length(vtarget)),
          1, #follicular drop
          1, #waiting time
          1,1,1 #inactive phase, Q50, Q10 and Q90
    )
    w=w/sum(w)
  }
  

  cuts = c(targetAgg[1,targetAgeCol]-dt[1],targetAgg[,targetAgeCol]+dt)
  agg = aggregate(mdf[,v,drop=F],by=list(ageCut=cut(mdf[,"age"],cuts)),mean,na.rm=T,drop=F)

  d = 0
  k = 2
  for (i in 1:length(vtarget))
  {

    d = d+w[i]*cor(agg[,v[i]],targetAgg[,vtarget[i]],use='pairwise.complete',method=corMethod)
    #print(d)
  }
  i=i+1

  #timing info
  plotdf = subset( m$tc, status==1 & id %in% ids) #period+wait
  #plotdf = subset( m$t, status==1 & state==1 & id %in% ids) #period
  plotdf[,"days"] = 365.25*plotdf[,"t"]
  plotdf[,"t"]  = round(plotdf[,"age"]-plotdf[,"tm"]) #place holder
  
  
  plotdf <- plotdf %>%
    group_by(id) %>%
    arrange(age, .by_group = TRUE) %>%
    mutate(days_next = lead(days)) %>%
    ungroup() %>% as.data.frame()
  
  #follicular drop
  #follicular phase timing
  plotdf[,"tf"]=plotdf[,"days"]-m$par$gLutealLength
  #mod = lm(tf~age,subset(plotdf,age>=min(gReferenceFollicularTime[,"age"]) & age <= max(gReferenceFollicularTime[,"age"])))
  #pr = predict(mod,gReferenceFollicularTime)
  dt = median(diff(gReferenceFollicularTime[,"age"]))/2
  cuts = c(min(gReferenceFollicularTime[,"age"])-dt,gReferenceFollicularTime[,"age"]+dt)
  agg = aggregate(plotdf[,"tf",drop=F],by=list(ageCut=cut(plotdf[,"age"],cuts)),drop=F,mean,na.rm=T)
  
  #print(agg)
  #print(w)
  #print(i)
  d = d+w[i]*cor(agg[,"tf"],gReferenceFollicularTime[,"tf"],use='pairwise.complete',method=corMethod)
  i=i+1
  #print(d)
  
  #inactive phase
  plotdf = subset( m$t, status==1 & state==0 & id %in% ids) #waiting
  plotdf[,"ti"] = 365.25*plotdf[,"t"]
  

  #inactive phase
  warning("to do: update inactive phase so it includes more features, not just median by age")
  plotdf = subset( m$t, status==1 & state==0 & id %in% ids) #waiting
  plotdf[,"ti"] = 365.25*plotdf[,"t"]
  #cuts = unique(sort(c(gInactivePhase[,"ageLow"],gInactivePhase[,"ageHigh"])))
  #agg = aggregate(plotdf[,"ti",drop=F],by=list(tCut=cut(plotdf[,"age"],cuts)),drop=F,median,na.rm=T)
  lowCuts = sort(unique(gInactivePhase[,"ageLow"]))
  highCuts = sort(unique(gInactivePhase[,"ageHigh"]))
  tmed = numeric(length(lowCuts))
  tmedtarget=tmed
  for (j in 1:length(lowCuts))
  {
    logi = plotdf[,"age"] > lowCuts[j] & plotdf[,"age"] <= highCuts[j]
    tmed[j] = median(plotdf[logi,"ti"],na.rm=T)
    
    logi = round(gInactivePhase[,"ageLow"],1)==round(lowCuts[j],1) & round(gInactivePhase[,"ageHigh"],1)==round(highCuts[j],1) 
    temp = gInactivePhase[logi,]
    tmedtarget[j] = temp[which.min(abs(temp[,"p"]-0.50)),"t"] #closest to median
  }
  
  #d = d+w[i]*cor(tmed,tmedtarget,use='pairwise.complete',method=corMethod) #############EXCLUDED#############
  i=i+1
  
  #waiting time
  #slow and annoying
  #gWaitingTimeQuantiles
  plotdf = subset( m$tc, status==1) #period+wait
  plotdf[,"tc"] = 365.25*plotdf[,"t"]
  plotdf[,"t"] = plotdf[,"age"]-plotdf[,"tm"]
  #Q50
  gQ50=subset(gWaitingTimeQuantiles,round(q,2)==0.50)
  dt = median(diff(gQ50[,"t"]))/2
  cuts = c(min(gQ50[,"t"])-dt,gQ50[,"t"]+dt)
  agg = aggregate(plotdf[,"tc",drop=F],by=list(ageCut=cut(plotdf[,"t"],cuts)),drop=F,median,na.rm=T)
  d = d+w[i]*cor(agg[,"tc"],gQ50[,"days"],use='pairwise.complete',method=corMethod)
  i=i+1
  #Q10
  gQ=subset(gWaitingTimeQuantiles,round(q,2)==0.10)
  dt = median(diff(gQ[,"t"]))/2
  cuts = c(min(gQ[,"t"])-dt,gQ[,"t"]+dt)
  agg = aggregate(plotdf[,"tc",drop=F],by=list(ageCut=cut(plotdf[,"t"],cuts)),drop=F,quantile,probs=.1,na.rm=T)
  d = d+w[i]*cor(agg[,"tc"],gQ[,"days"],use='pairwise.complete',method=corMethod)
  i=i+1
  #Q90
  gQ=subset(gWaitingTimeQuantiles,round(q,2)==0.90)
  dt = median(diff(gQ[,"t"]))/2
  cuts = c(min(gQ[,"t"])-dt,gQ[,"t"]+dt)
  agg = aggregate(plotdf[,"tc",drop=F],by=list(ageCut=cut(plotdf[,"t"],cuts)),drop=F,quantile,probs=.9,na.rm=T)
  d = d+w[i]*cor(agg[,"tc"],gQ[,"days"],use='pairwise.complete',method=corMethod)
  i=i+1
  
  
  return(c(d))
}


KLWaitingModelByAge = function(m, #WaitingModel
                               targetAgg, #aggregated data
                               v = c("e2","fsh","lng"),
                               vnoise=rep(0,length(v)),
                               logScale=!(grepl("ln",v)),
                               ageCol="t",
                               vtarget = c("LBXEST","LBXFSH","LBXLUH"),
                               targetAgeCol="RIDAGEYR",
                               includeCor=TRUE,
                               w="default", #weights
                               nsim=100, #max number to fit with
                               ageLimits=c(20,60),
                               minN=5,
                               ipnoise=1/3, #1/average time from start of period to min E2 cut
                               missingCor=NA_real_
                              )
{
#kl divergence distance
  
  ids = 1:nrow(m$sim)
  if(nsim < length(ids)) nsim = sample(ids,nsim)
  
  #age cuts
  targetAgg = targetAgg[targetAgg[,targetAgeCol] >= ageLimits[1] & targetAgg[,targetAgeCol] <= ageLimits[2], ]
  
  dt = c(diff(targetAgg[,targetAgeCol])/2,median(diff(targetAgg[,targetAgeCol])/2))
  
  mdf = data.frame(age=c(m$sim[ids,ageCol,]))
  for (j in 1:length(v))
  {
    mdf[,v[j]] = c(m$sim[ids,v[j],])
    if(logScale[j]) mdf[,v[j]] = log(mdf[,v[j]])
    if(vnoise[j] > 1e-7) mdf[,v[j]] = mdf[,v[j]] + rnorm(nrow(mdf),0,vnoise[j])
  }
  
  
  if(is.character(w))
  {
    w = c(rep(1,nrow(targetAgg))/nrow(targetAgg),
          1, #follicular drop
          1, #waiting time
          1 #inactive phase
          )
  }
  
  d = 0
  k = 2
  for (i in 1:nrow(targetAgg))
  {
    target_age = targetAgg[i,targetAgeCol]
    
    logi = mdf[,"age"] >= target_age[i]-dt & mdf[,"age"] <= target_age+dt[i]
    logi[is.na(logi)] = F
    
    
    if(sum(logi) < minN) next
    #print(target_age[i])
    #print(sum(logi))
    #print(i)
    
    
    #make target correlation matrix
    if(includeCor)
    {
      sigma_target = diag(1,length(vtarget),length(vtarget))
      for (i in 1:length(vtarget))
      {
        for (j in 1:length(vtarget))
        {
          #print(sprintf("cor_%s_%s",vtarget[i],vtarget[j]))
          if(i==j) sigma_target[i,j] = agg0[i,sprintf("%ssd",vtarget[i])]^2
          else     
          {
            rho=missingCor
            #check both orderings
            nm = sprintf("cor_%s_%s",vtarget[i],vtarget[j])
            if(nm%in%colnames(agg0)) rho = agg0[i,nm]
            nm = sprintf("cor_%s_%s",vtarget[j],vtarget[i]) 
            if(nm%in%colnames(agg0)) rho = agg0[i,nm]
            sigma_target[i,j] = rho*agg0[i,sprintf("%ssd",vtarget[i])]*agg0[i,sprintf("%ssd",vtarget[j])]
          }
        }
      }
    } else
    {
      sigma_target = diag(1,length(vtarget),length(vtarget))
    }
    
    Q = solve(cov(mdf[,v,drop=F],use='pairwise.complete'))

    
    mu = apply(mdf[,v,drop=F],2,mean,na.rm=T)
    mu_target = targetAgg[i,vtarget]
    
    
    print(Q)
    print(mu)
    print(mu_target)
    
    log_det = determinant(Q,logarithm = TRUE)
    log_det_target = determinant(sigma_target,logarithm = TRUE)
    d = d+w[i]*0.5*( sum(diag(Q%*%sigma_target))+t(mu-mu_target)%*%Q%*%(mu-mu_target)-k-
                       log_det$sign*log_det$modulus-log_det_target$sign*log_det_target$modulus)
    
  }
  i=i+1

  #timing info
  plotdf = subset( m$tc, status==1 & id %in% ids) #period+wait
  #plotdf = subset( m$t, status==1 & state==1 & id %in% ids) #period
  plotdf[,"days"] = 365.25*plotdf[,"t"]
  plotdf[,"t"]  = round(plotdf[,"age"]-plotdf[,"tm"]) #place holder
  

  plotdf <- plotdf %>%
    group_by(id) %>%
    arrange(age, .by_group = TRUE) %>%
    mutate(days_next = lead(days)) %>%
    ungroup() %>% as.data.frame()
  
  #follicular drop
  #follicular phase timing
  plotdf[,"tf"]=plotdf[,"days"]-m$par$gLutealLength
  #mod = lm(tf~age,subset(plotdf,age>=min(gReferenceFollicularTime[,"age"]) & age <= max(gReferenceFollicularTime[,"age"])))
  #pr = predict(mod,gReferenceFollicularTime)
  dt = median(diff(gReferenceFollicularTime[,"age"]))/2
  cuts = c(min(gReferenceFollicularTime[,"age"])-dt,gReferenceFollicularTime[,"age"]+dt)
  agg = aggregate(plotdf[,"tf",drop=F],by=list(ageCut=cut(plotdf[,"age"],cuts)),drop=F,mean,na.rm=T)
  
  d = d+w[i]*0.5*sum((agg[,"tf"]-gReferenceFollicularTime[,"tf"])^2)
  i=i+1
  
  #inactive phase
  plotdf = subset( m$t, status==1 & state==0 & id %in% ids) #waiting
  plotdf[,"ti"] = 365.25*plotdf[,"t"]
  #cuts = unique(sort(c(gInactivePhase[,"ageLow"],gInactivePhase[,"ageHigh"])))
  #agg = aggregate(plotdf[,"ti",drop=F],by=list(tCut=cut(plotdf[,"age"],cuts)),drop=F,median,na.rm=T)
  lowCuts = sort(unique(gInactivePhase[,"ageLow"]))
  highCuts = sort(unique(gInactivePhase[,"ageHigh"]))
  tmed = numeric(length(lowCuts))
  tmedtarget=tmed
  for (j in 1:length(lowCuts))
  {
    logi = plotdf[,"age"] > lowCuts & plotdf[,"age"] <= highCuts
    tmed[j] = median(plotdf[logi,"ti"],na.rm=T)
    
    logi = round(gInactivePhase[,"ageLow"],1)==round(lowCuts[j],1) & round(gInactivePhase[,"ageHigh"],1)==round(highCuts[j],1) 
    temp = gInactivePhase[logi,]
    tmedtarget[j] = temp[which.min(abs(temp[,"p"]-0.50)),"t"] #closest to median
  }
  
  d = d+w[i]*0.5*sum((tmed-gInactivePhaseSurv[,"t"])^2)
  i=i+1
  
  #waiting time
    #slow and annoying
  
  return(c(d))
}

KLE2FSHByAge = function(e2, #sim, linear scale
                        fsh,
                        age,
                        e2noise=0, #measurement noise
                        fshnoise=0,#measurement noise
                        target_e2,
                        target_fsh,
                        target_e2sd,
                        target_fshsd,
                        target_cor,
                        target_age,
                        minN=2,
                        w=rep(1,length(target_age)),
                        logScale=TRUE)
{
  #target is already aggregated
  #data are not (e2,fsh,age)
  #KLE2FSHByAge(c(sim[,"e2",]),c(sim[,"fsh",]),age=c(sim[,"t",]),target_e2=agg0[,"LBXEST"],target_fsh=agg0[,"LBXFSH"],target_e2sd=agg0[,"LBXESTsd"],target_fshsd=agg0[,"LBXFSHsd"],target_cor=agg0[,"cor_LBXEST_LBXFSH"],target_age=agg0[,"RIDAGEYR"])
  
  #quite slow
  
  dt = c(diff(target_age)/2,median(diff(target_age)/2))

  if(logScale)
  {
    e2=log(e2)
    fsh=log(fsh)
  }
  
  e2 = e2+rnorm(length(e2),0,e2noise)
  fsh = fsh+rnorm(length(fsh),0,fshnoise)
  
  d = 0
  k = 2
  for (i in 1:length(target_e2))
  {

    
    logi = age >= target_age[i]-dt[i] & age <= target_age[i]+dt[i]
    logi[is.na(logi)] = F
    
    if(sum(logi) < minN) next
    #print(target_age[i])
    #print(sum(logi))
    #print(i)
    
    Q = solve(cov(data.frame(e2=e2[logi],fsh=fsh[logi]),use='pairwise.complete'))
    sigma_target = matrix(c(1,target_cor[i],target_cor[i],1),nrow=2,ncol=2,byrow=TRUE)*outer(c(target_e2sd[i],target_fshsd[i]),c(target_e2sd[i],target_fshsd[i]))
    
    
    mu = c(mean(e2[logi],na.rm=T),mean(fsh[logi],na.rm=T))
    mu_target = c(target_e2[i],target_fsh[i])
    
    #print(Q)
    #print(mu)
    #print(mu_target)
    
    log_det = determinant(Q,logarithm = TRUE)
    log_det_target = determinant(sigma_target,logarithm = TRUE)
    d = d+w[i]*0.5*( sum(diag(Q%*%sigma_target))+t(mu-mu_target)%*%Q%*%(mu-mu_target)-k-
                       log_det$sign*log_det$modulus-log_det_target$sign*log_det_target$modulus)
    
  }
  
  return(c(d))
  
}

KLE2FSHByAgeFast = function(e2, #sim, linear scale
                        fsh,
                        age,
                        e2noise=0, #measurement noise
                        fshnoise=0,#measurement noise
                        target_e2,
                        target_fsh,
                        target_e2sd,
                        target_fshsd,
                        target_cor,
                        target_age,
                        minN=2,
                        w=rep(1,length(target_age)),
                        logScale=TRUE)
{
  #converted from KLE2FSHByAge by chatgpt
  #values are strongly correlated with KLE2FSHByAge but slightly different
  
  #target is already aggregated
  #data are not (e2,fsh,age)
  #KLE2FSHByAge(c(sim[,"e2",]),c(sim[,"fsh",]),age=c(sim[,"t",]),target_e2=agg0[,"LBXEST"],target_fsh=agg0[,"LBXFSH"],target_e2sd=agg0[,"LBXESTsd"],target_fshsd=agg0[,"LBXFSHsd"],target_cor=agg0[,"cor_LBXEST_LBXFSH"],target_age=agg0[,"RIDAGEYR"])
  

  m <- length(target_e2)
  
  # Same age windows as original
  dd <- diff(target_age) / 2
  dt <- c(dd, median(dd))
  
  if (logScale) {
    e2  <- log(e2)
    fsh <- log(fsh)
  }
  
  # Keep same RNG behavior/order as original
  e2  <- e2  + rnorm(length(e2),  0, e2noise)
  fsh <- fsh + rnorm(length(fsh), 0, fshnoise)
  
  # ------------------------------------------------------------
  # Sort once by age.
  # NA ages were excluded by the original logical indexing.
  # ------------------------------------------------------------
  ord <- order(age, na.last = NA)
  
  a <- age[ord]
  x <- e2[ord]
  y <- fsh[ord]
  
  n <- length(a)
  
  if (n == 0L)
    return(0)
  
  # ------------------------------------------------------------
  # Protect cumulative sums from Inf/-Inf.
  # NA/NaN are treated as missing, as in cov(...,
  # use = "pairwise.complete").
  # ------------------------------------------------------------
  badx <- !is.na(x) & !is.finite(x)
  bady <- !is.na(y) & !is.finite(y)
  
  okx <- !is.na(x) & is.finite(x)
  oky <- !is.na(y) & is.finite(y)
  okxy <- okx & oky
  
  x0 <- x
  y0 <- y
  
  x0[!okx] <- 0
  y0[!oky] <- 0
  
  # ------------------------------------------------------------
  # Prefix sums for marginal means/variances
  # ------------------------------------------------------------
  N_x  <- c(0, cumsum(okx))
  S_x  <- c(0, cumsum(x0))
  S_x2 <- c(0, cumsum(x0 * x0))
  
  N_y  <- c(0, cumsum(oky))
  S_y  <- c(0, cumsum(y0))
  S_y2 <- c(0, cumsum(y0 * y0))
  
  # ------------------------------------------------------------
  # Prefix sums for pairwise covariance
  # Important: cov(..., use="pairwise.complete") uses only
  # observations where BOTH variables are present for cov(x,y).
  # ------------------------------------------------------------
  xp <- x0
  yp <- y0
  
  xp[!okxy] <- 0
  yp[!okxy] <- 0
  
  N_xy  <- c(0, cumsum(okxy))
  S_xp  <- c(0, cumsum(xp))
  S_yp  <- c(0, cumsum(yp))
  S_xy  <- c(0, cumsum(xp * yp))
  
  # Used only to detect Inf/-Inf in evaluated windows
  N_bad <- c(0, cumsum(badx | bady))
  
  # ------------------------------------------------------------
  # Locate all age windows at once
  # L = number of observations strictly below lower bound
  # R = number of observations <= upper bound
  # ------------------------------------------------------------
  lo <- target_age - dt
  hi <- target_age + dt
  
  good_bounds <- !is.na(lo) & !is.na(hi)
  
  L <- integer(m)
  R <- integer(m)
  
  L[good_bounds] <- findInterval(
    lo[good_bounds],
    a,
    left.open = TRUE
  )
  
  R[good_bounds] <- findInterval(
    hi[good_bounds],
    a
  )
  
  n_age <- R - L
  
  use <- good_bounds & n_age >= minN & R >= L
  
  ii <- which(use)
  
  if (!length(ii))
    return(0)
  
  l <- L[ii]
  r <- R[ii]
  
  # Prefix-sum extraction helper
  rng <- function(z)
    z[r + 1L] - z[l + 1L]
  
  # Non-finite transformed values make the covariance undefined
  if (any(rng(N_bad) > 0)) {
    stop(
      "Non-finite e2/fsh values occur in an evaluated age window."
    )
  }
  
  # ------------------------------------------------------------
  # Window statistics
  # ------------------------------------------------------------
  nx <- rng(N_x)
  ny <- rng(N_y)
  np <- rng(N_xy)
  
  sx  <- rng(S_x)
  sy  <- rng(S_y)
  sx2 <- rng(S_x2)
  sy2 <- rng(S_y2)
  
  sxp <- rng(S_xp)
  syp <- rng(S_yp)
  sxy <- rng(S_xy)
  
  # Same marginal means as mean(..., na.rm=TRUE)
  mux <- sx / nx
  muy <- sy / ny
  
  # Same sample variances as cov()
  v11 <- (sx2 - sx * sx / nx) / (nx - 1)
  v22 <- (sy2 - sy * sy / ny) / (ny - 1)
  
  # Pairwise-complete sample covariance
  v12 <- (sxy - sxp * syp / np) / (np - 1)
  
  # ------------------------------------------------------------
  # Inverse of a 2x2 covariance matrix analytically
  #
  # solve([a b; b d]) =
  #   1/(ad-b^2) [d -b; -b a]
  # ------------------------------------------------------------
  detV <- v11 * v22 - v12 * v12
  
  q11 <-  v22 / detV
  q22 <-  v11 / detV
  q12 <- -v12 / detV
  
  # ------------------------------------------------------------
  # Target covariance matrices, also analytically
  # ------------------------------------------------------------
  t11 <- target_e2sd[ii]^2
  t22 <- target_fshsd[ii]^2
  t12 <- target_cor[ii] *
    target_e2sd[ii] *
    target_fshsd[ii]
  
  detT <- t11 * t22 - t12 * t12
  
  # determinant() in the original returns
  # sign(det) * log(abs(det))
  signed_logdet <- function(z) {
    ifelse(
      z >= 0,
      log(abs(z)),
      -log(abs(z))
    )
  }
  
  # det(Q) = 1 / det(V)
  logdetQ <- signed_logdet(1 / detV)
  logdetT <- signed_logdet(detT)
  
  # ------------------------------------------------------------
  # trace(Q %*% sigma_target)
  # ------------------------------------------------------------
  trace_term <-
    q11 * t11 +
    2 * q12 * t12 +
    q22 * t22
  
  # ------------------------------------------------------------
  # (mu - mu_target)' Q (mu - mu_target)
  # ------------------------------------------------------------
  dx <- mux - target_e2[ii]
  dy <- muy - target_fsh[ii]
  
  mahal <-
    q11 * dx^2 +
    2 * q12 * dx * dy +
    q22 * dy^2
  
  # k = 2
  val <- 0.5 * w[ii] * (
    trace_term +
      mahal -
      2 -
      logdetQ -
      logdetT
  )
  
  return(c(sum(val)))
 
  
}

CCF <- function(xmat, ymat = NULL, lags = 0:10,dt=1) {
  
  # If no Y supplied, calculate autocorrelation
  if (is.null(ymat)) {
    ymat <- xmat
  }
  
  if (!all(dim(xmat) == dim(ymat))) {
    stop("xmat and ymat must have the same dimensions")
  }
  
  n_time <- ncol(xmat)
  
  out <- sapply(lags, function(k) {
    
    x_all <- c()
    y_all <- c()
    
    for (i in 1:nrow(xmat)) {
      
      x <- xmat[i, ]
      y <- ymat[i, ]
      
      # Center within individual
      x <- x - mean(x, na.rm = TRUE)
      y <- y - mean(y, na.rm = TRUE)
      
      if (k == 0) {
        
        a <- x
        b <- y
        
      } else if (k > 0) {
        
        # Positive lag:
        # correlate X(t) with Y(t + k)
        a <- x[1:(n_time - k)]
        b <- y[(1 + k):n_time]
        
      } else {
        
        # Negative lag:
        # correlate X(t + |k|) with Y(t)
        kk <- abs(k)
        
        a <- x[(1 + kk):n_time]
        b <- y[1:(n_time - kk)]
      }
      
      ok <- complete.cases(a, b)
      
      x_all <- c(x_all, a[ok])
      y_all <- c(y_all, b[ok])
    }
    
    if (length(x_all) < 3) {
      return(NA_real_)
    }
    
    cor(x_all, y_all)
  })
  
  
  data.frame(
    t=lags*dt,
    lag = lags,
    cor = out,
    lower = NA,
    upper = NA
  )
}

CCFboot <- function(xmat,
                          ymat = NULL,
                          lags = 0:10,
                          nboot = 1000,
                          conf = 0.95,
                    dt=1) {
  
  # Autocorrelation if Y is not supplied
  is_auto <- is.null(ymat)
  
  if (is_auto) {
    ymat <- xmat
  }
  
  if (!all(dim(xmat) == dim(ymat))) {
    stop("xmat and ymat must have the same dimensions")
  }
  
  # Observed correlation
  cor_obs <- CCF(
    xmat = xmat,
    ymat = ymat,
    lags = lags,
    dt=dt
  )[,"cor"]
  
  # Bootstrap whole individuals
  boot_cor <- replicate(nboot, {
    
    ids <- sample(
      seq_len(nrow(xmat)),
      size = nrow(xmat),
      replace = TRUE
    )
    
    CCF(
      xmat = xmat[ids, , drop = FALSE],
      ymat = ymat[ids, , drop = FALSE],
      lags = lags,
      dt=dt
    )[,"cor"]
  })
  
  alpha <- (1 - conf) / 2
  
  lower <- apply(
    boot_cor,
    1,
    quantile,
    probs = alpha,
    na.rm = TRUE
  )
  
  upper <- apply(
    boot_cor,
    1,
    quantile,
    probs = 1 - alpha,
    na.rm = TRUE
  )
  
  data.frame(
    t = lags*dt,
    lag = lags,
    cor = cor_obs,
    lower = lower,
    upper = upper
  )
}

GaussBIC = function(t, #obs time
                    x, #obs value
                    pred,
                    k, #number_of_parameters
                    tCol="t",
                    muCol="lns_cond",
                    sdCol="lns_cond_sd",
                    noise=0,
                    time_tolerance = 0.5, #sqrt(.Machine$double.eps),
                    include_constants = FALSE,
                    #na.rm=T,
                    ret="bic") 
{
  # BIC for a model that predicts both a mean and a variance at each time point.
  # Observations are matched to the nearest predicted time (within time_tolerance),
  # so several observations (e.g. different individuals) can share one prediction.
  #
  # BIC = sum_i [ log(sigma_i^2) + (y_i - mu_i)^2 / sigma_i^2 ] + k * log(n)
  # (the constant n * log(2*pi) is dropped unless include_constants = TRUE)
  
  if(length(k)<1) stop("missing number of parameters")
  
  observed_value = x
  predicted_time = pred[,tCol]
  predicted_mean = pred[,muCol]
  predicted_variance = pred[,sdCol]^2 + noise^2
  
  stopifnot(length(t) == length(observed_value),
            length(predicted_time) == length(predicted_mean),
            length(predicted_time) == length(predicted_variance),
            length(predicted_time) >= 1)
  
  if (any(predicted_variance <= 0, na.rm = TRUE)) {
    stop("All predicted variances must be strictly positive.")
  }
  
  #if(na.rm)
  #{
  ##  logi = !is.na(t) & !is.na(observed_value)
  #  t = t[logi]
  #  observed_value = observed_value[logi]
  #}
  
  
  # --- match each observation to the nearest predicted time ---
  prediction_order       <- order(predicted_time)
  sorted_predicted_time  <- predicted_time[prediction_order]
  
  if (length(sorted_predicted_time) == 1) {
    nearest_sorted_index <- rep(1L, length(t))
  } else {
    left_index  <- findInterval(t, sorted_predicted_time, all.inside = TRUE)
    right_index <- left_index + 1L
    distance_to_left  <- abs(t - sorted_predicted_time[left_index])
    distance_to_right <- abs(t - sorted_predicted_time[right_index])
    nearest_sorted_index <- ifelse(distance_to_right < distance_to_left, right_index, left_index)
  }
  
  matched_prediction_index <- prediction_order[nearest_sorted_index]
  time_mismatch <- abs(t - predicted_time[matched_prediction_index])
  
  is_matched <- time_mismatch <= time_tolerance &
    !is.na(observed_value) &
    !is.na(predicted_mean[matched_prediction_index]) &
    !is.na(predicted_variance[matched_prediction_index])
  
  number_dropped <- sum(!is_matched)
  if (number_dropped > 0) {
    
    warning(sprintf("%.0f observation(s) had no prediction within time_tolerance 
            (or had NA values) and were dropped (NAs: %.0f).",number_dropped,sum(is.na(observed_value))))
  }
  
  matched_observed_value     <- observed_value[is_matched]
  matched_predicted_mean     <- predicted_mean[matched_prediction_index[is_matched]]
  matched_predicted_variance <- predicted_variance[matched_prediction_index[is_matched]]
  number_of_observations     <- length(matched_observed_value)
  
  if (number_of_observations == 0) stop("No observations could be matched to predictions.")
  
  # --- likelihood and BIC ---
  squared_residual <- (matched_observed_value - matched_predicted_mean)^2
  minus_two_log_likelihood <- sum(log(matched_predicted_variance) +
                                    squared_residual / matched_predicted_variance)
  if (include_constants) {
    minus_two_log_likelihood <- minus_two_log_likelihood + number_of_observations * log(2 * pi)
  }
  
  bayesian_information_criterion <- minus_two_log_likelihood +
    k * log(number_of_observations)
  print(k)
  print(bayesian_information_criterion)
  if(tolower(ret)=="all")
  {
    return(list(bic                      = bayesian_information_criterion,
           minus_two_log_likelihood = minus_two_log_likelihood,
           n   = number_of_observations,
           number_dropped           = number_dropped,
           mean_standardized_squared_residual =
             mean(squared_residual / matched_predicted_variance))  # ~1 if spread is right)
    )
  }
  else return(bayesian_information_criterion)

}


SurvBIC = function(event_time,
                    event_indicator,
                    pred,
                    k, #number_of_parameters
                    tCol="t",
                    sCol="surv", #survival
                    hCol=NULL, #hazard col
                                 time_tolerance = 0.5, #sqrt(.Machine$double.eps),
                                 interpolate = FALSE,
                    #na.rm=T,
                    ret="bic") 
  {
  # BIC for a time-to-event model that predicts the hazard h(t) and survival S(t)
  # on a time grid. Each subject's event/censoring time is matched to the grid,
  # either by nearest grid time (within time_tolerance) or by interpolation.
  #
  # Right-censored log-likelihood:
  #   loglik = sum_i [ delta_i * log h(t_i) + log S(t_i) ]
  # BIC = -2 * loglik + k * log(n),  n = number of subjects
  #
  # The returned minus_two_log_likelihood can be added to the one from
  # compute_gaussian_bic() to form a joint BIC (count shared parameters once).
  
  predicted_time = pred[,tCol]
  predicted_survival = pred[,sCol]
  if(is.null(hCol))
  {
    #dx = locpoly(x=predict_time,y=predicted_survival,drv=1,bandwidth=0.5)
    #predicted_hazard = -approxfun(dx$x,y=dx$y)(predicted_time) / predicted_survival
    dx = splinefun(predicted_time, log(predicted_survival), method = "monoH.FC")
    predicted_hazard    = pmax(-dx(predicted_time, deriv = 1), 1e-6)
  }
  
  #if(na.rm)
  #{
  #  logi = !is.na(event_time) & !is.na(event_indicator)
  #  event_time = event_time[logi]
  #  event_indicator = event_indicator[logi]
  #}
   
  
  stopifnot(length(event_time) == length(event_indicator),
            length(predicted_time) == length(predicted_hazard),
            length(predicted_time) == length(predicted_survival),
            length(predicted_time) >= 1,
            all(event_indicator %in% c(0, 1, NA)))
  
  if (any(predicted_hazard < 0, na.rm = TRUE)) stop("Predicted hazards must be non-negative.")
  if (any(predicted_survival < 0 | predicted_survival > 1.001, na.rm = TRUE)) {
    stop("Predicted survival must lie in (0, 1].")
  }
  
  # --- get h(t_i) and S(t_i) for each subject ---
  if (interpolate) {
    # linear in hazard and in log-survival (cumulative hazard); NA outside the grid
    matched_hazard  <- approx(predicted_time, predicted_hazard, xout = event_time, rule = 1)$y
    matched_log_survival <- approx(predicted_time, log(predicted_survival),
                                   xout = event_time, rule = 1)$y
    is_within_grid <- !is.na(matched_hazard) & !is.na(matched_log_survival)
  } else {
    prediction_order      <- order(predicted_time)
    sorted_predicted_time <- predicted_time[prediction_order]
    
    if (length(sorted_predicted_time) == 1) {
      nearest_sorted_index <- rep(1L, length(event_time))
    } else {
      left_index  <- findInterval(event_time, sorted_predicted_time, all.inside = TRUE)
      right_index <- left_index + 1L
      distance_to_left  <- abs(event_time - sorted_predicted_time[left_index])
      distance_to_right <- abs(event_time - sorted_predicted_time[right_index])
      nearest_sorted_index <- ifelse(distance_to_right < distance_to_left, right_index, left_index)
    }
    
    matched_prediction_index <- prediction_order[nearest_sorted_index]
    time_mismatch        <- abs(event_time - predicted_time[matched_prediction_index])
    matched_hazard       <- predicted_hazard[matched_prediction_index]
    matched_log_survival <- log(predicted_survival[matched_prediction_index])
    is_within_grid       <- time_mismatch <= time_tolerance &
      !is.na(matched_hazard) & !is.na(matched_log_survival)
  }
  
  is_matched <- is_within_grid & !is.na(event_time) & !is.na(event_indicator)
  
  number_dropped <- sum(!is_matched)
  if (number_dropped > 0) {
    warning(number_dropped, " subject(s) had no prediction at their event/censoring time ",
            "(or had NA values) and were dropped.")
  }
  
  matched_event_indicator <- event_indicator[is_matched]
  matched_hazard          <- matched_hazard[is_matched]
  matched_log_survival    <- matched_log_survival[is_matched]
  number_of_subjects      <- length(matched_event_indicator)
  
  if (number_of_subjects == 0) stop("No subjects could be matched to predictions.")
  if (any(matched_event_indicator == 1 & matched_hazard == 0)) {
    stop("A subject had an event where the predicted hazard is zero (log-likelihood = -Inf).")
  }
  
  # --- likelihood and BIC ---
  # log(h) only enters for events; avoid log(0) for censored subjects
  log_hazard_term <- ifelse(matched_event_indicator == 1, log(matched_hazard), 0)
  log_likelihood  <- sum(log_hazard_term + matched_log_survival)
  minus_two_log_likelihood <- -2 * log_likelihood
  
  #bayesian_information_criterion <- minus_two_log_likelihood +
  #  k * log(number_of_subjects) #claude choice, folded when I asked him about it
  

  
  observed_number_of_events <- sum(matched_event_indicator)
  expected_number_of_events <- sum(-matched_log_survival)  # sum of cumulative hazards
  
  bayesian_information_criterion <- minus_two_log_likelihood +
    k * log(observed_number_of_events)

  if(tolower(ret)=="all")
  {
    return(  list(bic                       = bayesian_information_criterion,
                  minus_two_log_likelihood  = minus_two_log_likelihood,
                  number_of_subjects        = number_of_subjects,
                  n          = observed_number_of_events,
                  number_dropped            = number_dropped,
                  observed_to_expected_events =
                    observed_number_of_events / expected_number_of_events)  # ~1 if calibrated
    )  # ~1 if spread is right)
  }
  else return(bayesian_information_criterion)
}

# --- example ---
# true_hazard   <- 0.1
# latent_time   <- rexp(300, true_hazard)
# censor_time   <- runif(300, 0, 20)
# event_time      <- pmin(latent_time, censor_time)
# event_indicator <- as.integer(latent_time <= censor_time)
# predicted_time     <- seq(0, 25, by = 0.1)
# predicted_hazard   <- rep(true_hazard, length(predicted_time))
# predicted_survival <- exp(-true_hazard * predicted_time)
# compute_survival_bic(event_time, event_indicator,
#                      predicted_time, predicted_hazard, predicted_survival,
#                      number_of_parameters = 1, interpolate = TRUE)

GenBinModels = function(m,
                     menoCut = log(1000),
                     menoCutVar = "lnS")
{
  #predictive models to predict menopause 
  
  #to do: add noise models  
}

GenPlots = function(m,
                    menoCut = log(50), #1.5*28/365.25,
                    menoCutSD = 2,
                    menoCutVar = "lnS", #waitTime
                    menoCutDir = -1L, #-1 or 1
                    ipnoise=1/3, #1/<average time between start of follicular and E2 rise>
                    aggFile=sprintf("%s/data/nhanes_menopause_stats.csv","/home/glen/postdoc/menopause_circuit/"),
                    ipFile=sprintf("%s/data/waiting_times.csv","/home/glen/postdoc/menopause_circuit/"),
                    wtFile=sprintf("%s/data/waiting_times_quantiles.csv","/home/glen/postdoc/menopause_circuit/"),
                    Nobs = 1e2, #number of individuals to plot with
                    acfLags=0:30,
                    times = NULL, #time indices to use
                    autoScale=TRUE
                    )
{
  #for WaitingModel, m
  
  library(GGally)
  library(scico)
  
  Q10 = function(x,na.rm=T){return(quantile(x,probs=.1,na.rm=T))}
  Q90 = function(x,na.rm=T){return(quantile(x,probs=.9,na.rm=T))}
  Q01 = function(x,na.rm=T){return(quantile(x,probs=.01,na.rm=T))}
  Q99 = function(x,na.rm=T){return(quantile(x,probs=.99,na.rm=T))}
  
  agg0 = read.csv(aggFile) #log scale
  agg0[,"age"] = agg0[,"RIDAGEYR"]
  agg0=subset(agg0,age>=20)
  
  sim = m$sim
  dt = median(sim[,"t",-1]-sim[,"t",-dim(sim)[3]],na.rm=T)*12
  
  Nobs = pmin(nrow(sim),Nobs)
  ids = sample(1:nrow(sim),Nobs)
  
  t = apply(sim[,"t",],2,median,na.rm=T)
  times = which(t >= 20 & t <= 30)
  
  if(!is.na(menoCutSD))
  {
    menoCut = menoCut+rnorm(nrow(sim),0,menoCutSD)
  }
  
  ind = 1
  g = list()

  pr = rbind(data.frame(gReferenceSurvivalCurveNHANES,group="healthy data"),
             data.frame(gReferenceSurvivalCurveNHANESALL,group="all data"))
  
  g[["s0"]] = ggsurv(survfit(Surv(m$lmp)~1),order.legend=F,plot.cens = F)+
    #geom_line(data=pr,aes(x=t,y=s),col='blue')+
    geom_line(data=pr,aes(x=t,y=s,color=group))+
    #scale_x_continuous(limits=c(0,30))+
    #theme(legend.position = "none")+
    labs(x="Age",y="Menopause Survival",title="FMP from LMP")
  ind=ind+1

  #what if we put a cutoff on the waiting time?
  plotdf = list()
  start = rep(0,nrow(sim))
  stop  = apply(sim[,"t",],1,max,na.rm=T)
  status = rep(0,nrow(sim))
  for (k in 1:dim(sim)[3])
  {
    plotdf[[k]] = data.frame(sim[,c("t",menoCutVar),k])
    plotdf[[k]][,"id"] = 1:nrow(sim)
    #check for crossing
    if(menoCutDir < 0) plotdf[[k]][,"menoCut"] = plotdf[[k]][,menoCutVar] < menoCut
    else plotdf[[k]][,"menoCut"] = plotdf[[k]][,menoCutVar] > menoCut
    if(k>1)
    {
      logi = plotdf[[k]][,"menoCut"] & !plotdf[[k-1]][,"menoCut"]
      logi[is.na(logi)]=F
      stop[logi] = plotdf[[k]][logi,"t"]
      status[logi]=1
    } else
    {
      logi = plotdf[[k]][,"menoCut"]
      logi[is.na(logi)]=F
      stop[logi] = plotdf[[k]][logi,"t"]
      status[logi]=1
    }
  }
  tm = stop

  g[["s"]] = ggsurv(survfit(Surv(start,stop,status)~1),order.legend=F,plot.cens = F)+
    #geom_line(data=pr,aes(x=t,y=s),col='blue')+
    geom_line(data=pr,aes(x=t,y=s,color=group))+
    #scale_x_continuous(limits=c(0,30))+
    #theme(legend.position = "none")+
    labs(x="Age",y="Menopause Survival",title=sprintf("FMP from %s",menoCutVar))
  ind=ind+1
  
  #waiting time / inactive phase
  ip = read.csv(ipFile)

  plotdf = subset( m$t, status==1 & state==0) #waiting
  plotdf[,"days"] = 365.25*plotdf[,"t"]
  
  #STRAW +10 stuff

  


  g[["ip0"]] = ggplot(subset(plotdf,days < 365),aes(x=round(age),y=days))+stat_summary(fun=median)+labs(x="Age (years)",y="Waiting time (days)",title="Inactive phase (no E2 rise)") # can use to find appropriate cutoff
  ind=ind+1
  
  agec=cut(plotdf[,"age"],seq(35,55,by=5))
  g[["ip"]] = ggsurv(survfit(Surv(plotdf[,"days"]+rexp(nrow(plotdf),ipnoise))~agec),order.legend=F,plot.cens = F)+
    scico::scale_color_scico_d(palette = "roma")+
    geom_point(data=ip,aes(x=t,y=p,shape=stage),inherit.aes=F)+
    scale_x_continuous(limits=c(0,30))+
    #theme(legend.position = "none")+
    labs(x="Days",y="Survival",title="Inactive phase (no E2 rise)")+
    theme(legend.position=c(.8,.8))
  ind=ind+1
  

  
  #period time 
  x = read.csv(wtFile)
  
  #menopauseAge = NA*sim[,"t",]
  #for (k in 1:ncol(menopauseAge)) menopauseAge[,k] = lmp
  
  plotdf = subset( m$tc, status==1) #period+wait
  #plotdf = subset( m$t, status==1 & state==1) #period
  plotdf[,"days"] = 365.25*plotdf[,"t"]
  #plotdf[,"tm"] = 50
  #plotdf[,"tm"]  = plotdf[,"lmp"] #we use S now
  #plotdf[,"tm"] = tm[plotdf[,"id"]]
  plotdf[,"t"]  = round(plotdf[,"age"]-plotdf[,"tm"]) #place holder
  
  plotdf <- plotdf %>%
    group_by(id) %>%
    arrange(age, .by_group = TRUE) %>%
    mutate(days_next = lead(days)) %>%
    ungroup() %>% as.data.frame()
  
  g[["tc"]] = ggplot(x,aes(x=t,y=days,colour=ordered(q)))+
    geom_line()+
    stat_summary(data=plotdf,fun=median,lty=1,col='black',geom='line')+
    stat_summary(data=plotdf,fun=Q10,lty=2,col='black',geom='line')+
    stat_summary(data=plotdf,fun=Q90,lty=2,col='black',geom='line')+
    scico::scale_color_scico_d(palette='roma')+
    scale_x_continuous(limits=c(-10,1))+
    scale_y_log10(limits=c(8,1e2))+annotation_logticks(sides='l')+
    labs(x="t",y="Total time (wait+period)")
  ind=ind+1

  #follicular phase timing
  plotdf[,"tf"]=plotdf[,"days"]-m$par$gLutealLength
  g[["tf"]] = ggplot(subset(plotdf,age>=20 & age <= 50),aes(x=age,y=tf))+
    stat_summary(aes(x=round(age)))+
    geom_smooth(data=gReferenceFollicularTime,aes(x=age,y=tf),col='blue')+
    scico::scale_color_scico_d(palette='roma')+
    #scale_x_continuous(limits=c(-10,1))+
    #scale_y_log10(limits=c(8,1e2))+annotation_logticks(sides='l')+
    labs(x="t",y="Total time - tl (wait+period)")
  
  #consecutive periods
  g[["tctc"]] = ggplot(subset(plotdf,id%in%ids),aes(x=days,y=days_next,colour=cut(t,seq(-20,0,by=2))))+
    geom_point(position = position_jitter(width = .1,height=.1),size=.1)+
    geom_smooth(method='lm')+
    scico::scale_color_scico_d(palette='roma')+
    scale_x_log10(limits=c(NA,NA))+scale_y_log10(limits=c(NA,NA))+annotation_logticks(sides='bl')+
    labs(x="Cycle length",y=sprintf("Next Cycle length"))
  ind=ind+1
  
  #7 day difference
  g[["7d"]] = ggplot(plotdf,aes(x=round(age),y=1*(days_next-days >= 7)))+
    stat_summary()+
    scico::scale_color_scico_d(palette = "roma")+
    #scale_x_continuous(limits=c(0,30))+
    #theme(legend.position = "none")+
    labs(x="Age (years)",y="7 days difference")
  ind=ind+1
  
  g[["7dt"]] = ggplot(plotdf,aes(x=round(t),y=1*(days_next-days >= 7)))+
    stat_summary()+
    scico::scale_color_scico_d(palette = "roma")+
    scale_x_continuous(limits=c(-15,NA))+
    #theme(legend.position = "none")+
    labs(x="t (years)",y="7 days difference")
  ind=ind+1
  
  #60 day no period i.e. tc >= 60
  g[["60d"]] = ggplot(plotdf,aes(x=round(age),y=1*(days >= 60)))+
    stat_summary()+
    scico::scale_color_scico_d(palette = "roma")+
    #scale_x_continuous(limits=c(0,30))+
    #theme(legend.position = "none")+
    labs(x="Age (years)",y="60 days no menstruation")
  ind=ind+1
  
  g[["60dt"]] = ggplot(plotdf,aes(x=round(age-lmp),y=1*(days >= 60)))+
    stat_summary()+
    scico::scale_color_scico_d(palette = "roma")+
    scale_x_continuous(limits=c(-15,NA))+
    #theme(legend.position = "none")+
    labs(x="t (years)",y="60 days no menstruation")
  ind=ind+1
  
  
  rm(plotdf)
  #period lengths
  plotdf = subset( m$t, status==1 & state==1) #period
  plotdf[,"days"] = 365.25*plotdf[,"t"]
  #plotdf[,"tm"] = 50
  #plotdf[,"tm"]  = plotdf[,"lmp"]
  #plotdf[,"tm"] = tm[plotdf[,"id"]] #now builtin
  plotdf[,"t"]  = round(plotdf[,"age"]-plotdf[,"tm"]) #place holder
  
  
  
  g[["tp"]] = ggplot(x,aes(x=t,y=days,colour=ordered(q)))+
    geom_line()+
    stat_summary(data=plotdf,fun=median,lty=1,col='black',geom='line')+
    stat_summary(data=plotdf,fun=Q10,lty=2,col='black',geom='line')+
    stat_summary(data=plotdf,fun=Q90,lty=2,col='black',geom='line')+
    scico::scale_color_scico_d(palette='roma')+
    scale_x_continuous(limits=c(-10,1))+
    scale_y_log10(limits=c(8,1e2))+annotation_logticks(sides='l')+
    labs(x="t",y="Period length")
  ind=ind+1
  
  #period length correlations
  library(dplyr)
  plotdf = subset(plotdf,id%in%ids)
  plotdf <- plotdf %>%
    group_by(id) %>%
    arrange(t, .by_group = TRUE) %>%
    mutate(days_next = lead(days)) %>%
    ungroup() %>% as.data.frame()
  

  g[["tptp0"]] = ggplot(plotdf,aes(x=days,y=days_next,colour=age))+
    geom_point(position = position_jitter(width = .1,height=.1))+
    geom_smooth(method='lm',color='black')+
    scico::scale_color_scico(palette='roma')+
    #scale_x_log10(limits=c(NA,NA))+scale_y_log10(limits=c(NA,NA))+annotation_logticks(sides='bl')+
    labs(x="Period length",y=sprintf("Next period length"))+
    theme(legend.position="none")
  ind=ind+1
  
  g[["tptp"]] = ggplot(plotdf,aes(x=days,y=days_next,colour=cut(age,seq(min(age),max(age),by=5))))+
    geom_point(position = position_jitter(width = .1,height=.1),size=.1)+
    geom_smooth(method='lm')+
    scico::scale_color_scico_d(palette='roma')+
    #scale_x_log10(limits=c(NA,NA))+scale_y_log10(limits=c(NA,NA))+annotation_logticks(sides='bl')+
    labs(x="Period length",y=sprintf("Next period length"))+
    theme(legend.position="none")
  ind=ind+1


  
  
  #ACF
  a = CCFboot(exp(sim[ids,"lng",times]),dt=dt,lags=acfLags,nboot=100)
  g[["acf0"]] = ggplot(a,aes(x=t,y=cor,ymin=lower,ymax=upper))+
    geom_line()+
    geom_ribbon(alpha=.2)+
    scico::scale_color_scico(palette='roma')+
    labs(x="Lag (months)",y="ACF(G)")
  ind=ind+1

  age = apply(sim[,"t",],2,median,na.rm=T)
  ageCut = cut(age,seq(min(age),max(age),by=5))
  a = list()
  for (i in 1:length(levels(ageCut)))
  {
    logi = ageCut==levels(ageCut)[i]
    a[[i]] = CCF(exp(sim[ids,"lng",logi]),dt=dt,lags=acfLags)
    a[[i]][,"age"] = mean(age[logi],na.rm=T)
  }
  a=do.call(rbind,a)
  
  g[["acf"]] = ggplot(a,aes(x=t,y=cor,colour=age))+
    geom_line(aes(group=age))+
    scico::scale_color_scico(palette='roma')+
    labs(x="Lag (months)",y="ACF(G)")
  ind=ind+1
  
  ttm = sim[,"t",]
  for (k in 1:ncol(ttm)) ttm[,k] = ttm[,k]-tm
  ttm = apply(ttm,2,median,na.rm=T)
  tCut = cut(ttm,seq(-20,1,by=2))
  a = list()
  for (i in 1:length(levels(tCut)))
  {
    logi = tCut==levels(tCut)[i]
    a[[i]] = CCF(exp(sim[ids,"lng",logi]),dt=dt,lags=acfLags)
    a[[i]][,"ttm"] = mean(ttm[logi],na.rm=T)
  }
  a=do.call(rbind,a)
  
  g[["acft"]] = ggplot(a,aes(x=t,y=cor,colour=ttm))+
    geom_line(aes(group=ttm))+
    scico::scale_color_scico(palette='roma')+
    labs(x="Lag (months)",y="ACF(G)")
  ind=ind+1
  
  #e2
  age = apply(sim[,"t",],2,median,na.rm=T)
  ageCut = cut(age,seq(min(age),max(age),by=5))
  a = list()
  for (i in 1:length(levels(ageCut)))
  {
    logi = ageCut==levels(ageCut)[i]
    a[[i]] = CCF(sim[ids,"e2",logi],dt=dt,lags=acfLags)
    a[[i]][,"age"] = mean(age[logi],na.rm=T)
  }
  a=do.call(rbind,a)
  
  g[["acfe2"]] = ggplot(a,aes(x=t,y=cor,colour=age))+
    geom_line(aes(group=age))+
    scico::scale_color_scico(palette='roma')+
    labs(x="Lag (months)",y="ACF(E2)")
  ind=ind+1
  
  if(autoScale)
  {
    sim = LMScaleWaitingModelByAge(sim,agg0)
    #print(sim[["a"]])
    #print(sim[["s"]])
    sim = sim[["sim"]]
    #print(dim(sim))
  }
  
  #fluctuations
  plotdf = data.frame(age=c(sim[ids,"t",-dim(sim)[3]]),
                      period= c(sim[ids,"period",-dim(sim)[3]]),
                      period_next= c(sim[ids,"period",-1]),
                      G= c(exp(sim[ids,"lng",-dim(sim)[3]])),
                      G_next= c(exp(sim[ids,"lng",-1])),
                      e2= c(sim[ids,"e2",-dim(sim)[3]]),
                      e2_next= c(sim[ids,"e2",-1]),
                      fsh= c(sim[ids,"fsh",-dim(sim)[3]]),
                      fsh_next= c(sim[ids,"fsh",-1])
  )
plotdf=subset(plotdf,age>5)
    
  #G fluctuations
  g[["gg"]] = ggplot(plotdf,aes(x=G,y=G_next,colour=age))+
    geom_point()+
    scico::scale_color_scico(palette='roma')
  ind=ind+1
  
  g[["e2e2"]] = ggplot(plotdf,aes(x=e2,y=e2_next,colour=age))+
    geom_point()+
    scico::scale_color_scico(palette='roma')
  ind=ind+1
  
  g[["ff"]] = ggplot(plotdf,aes(x=fsh,y=fsh_next,colour=age))+
    geom_point()+
    scico::scale_color_scico(palette='roma')
  ind=ind+1
  
  g[["fe2"]] = ggplot(plotdf,aes(x=fsh,y=e2_next,colour=age))+
    geom_point()+
    scico::scale_color_scico(palette='roma')
  ind=ind+1
  
  
  g[["ge2"]] = ggplot(plotdf,aes(x=G,y=e2_next,colour=age))+
    geom_point()+
    scico::scale_color_scico(palette='roma')
  ind=ind+1
  
  #flat correlations
  plotdf = list()
  for (k in 1:dim(sim)[3])
  {
    plotdf[[k]] = data.frame(sim[ids,,k])
  }
  plotdf=do.call(rbind,plotdf)
  
  #return(plotdf)
  
  g[["cor"]] =TilePlot(cor(plotdf,use='pairwise.complete'),addText=TRUE,digits=1)
  g[["spcor"]] =TilePlot(cor(plotdf,use='pairwise.complete',method='spearman'),addText=TRUE,digits=1)
  
  #correlates for S - between individuals #makes no sense to do this
  #v = setdiff(colnames(sim),c("lnS"))
  #plotdf = list()
  #for (k in 1:dim(sim)[3])
  #{
  #  rho = numeric(length(v))
  #  for (j in 1:length(v))
  #  {
  #    rho[j] = cor(sim[,"lnS",k],sim[,v[j],k],use='pairwise.complete',method='spearman')
  #  }
  #  plotdf[[k]] = data.frame(age=mean(sim[,"t",k],na.rm=T),rho=rho,var=v,timepoint=k)
  #}
  #plotdf=do.call(rbind,plotdf)
  #library(ggrepel)
  #g[["cor"]] = ggplot(plotdf,aes(x=age,y=rho,colour=var))+
  #  geom_line()+
  #  geom_text_repel(data=plotdf[plotdf[,"timepoint"]==10,],aes(label=var),show.legend=F)+
  #  theme_minimal()+
  #  theme(legend.position=c(.2,.8),
  #        legend.title=element_blank())
  #ind=ind+1
  
  #population scale results
  rho = list()
  rho[["cor_e2_fsh"]] = numeric(dim(sim)[3])
  rho[["cor_lng_fsh"]] = numeric(dim(sim)[3])
  rho[["cor_amh_e2"]] = numeric(dim(sim)[3])
  rho[["cor_amh_fsh"]] = numeric(dim(sim)[3])
  for (k in 1:dim(sim)[3]) 
  {
    rho[["cor_e2_fsh"]][k]  = cor(sim[,"e2",k],sim[,"fsh",k],use='pairwise.complete')
    rho[["cor_lng_fsh"]][k] = cor(sim[,"lng",k],sim[,"fsh",k],use='pairwise.complete')
    rho[["cor_amh_e2"]][k]  = cor(sim[,"amh",k],sim[,"e2",k],use='pairwise.complete')
    rho[["cor_amh_fsh"]][k] = cor(sim[,"amh",k],sim[,"fsh",k],use='pairwise.complete')
  }
  plotdf = data.frame(t=apply(sim[,"t",],2,mean,na.rm=T),
                      period= apply(sim[,"period",],2,mean,na.rm=T),
                      lng   = apply(sim[,"lng",],2,mean,na.rm=T),
                      lngmed   = apply(sim[,"lng",],2,median,na.rm=T),
                      lngsd = apply(sim[,"lng",],2,sd,na.rm=T),
                      e2    = apply(log(sim[,"e2",]),2,mean,na.rm=T),
                      e2sd  = apply(log(sim[,"e2",]),2,sd,na.rm=T),
                      e2q99 = apply(log(sim[,"e2",]),2,quantile,na.rm=T,probs=.99),
                      e2q01 = apply(log(sim[,"e2",]),2,quantile,na.rm=T,probs=.01),
                      e2q75 = apply(log(sim[,"e2",]),2,quantile,na.rm=T,probs=.75),
                      e2q25 = apply(log(sim[,"e2",]),2,quantile,na.rm=T,probs=.25),
                      fsh   = apply(log(sim[,"fsh",]),2,mean,na.rm=T),
                      fshsd = apply(log(sim[,"fsh",]),2,sd,na.rm=T),
                      amh   = apply(log(sim[,"amh",]),2,mean,na.rm=T),
                      amhsd = apply(log(sim[,"amh",]),2,sd,na.rm=T),
                      lnS   = apply(sim[,"lnS",],2,mean,na.rm=T),
                      inhb  =  apply(sim[,"inhb",],2,mean,na.rm=T),
                      cor_e2_fsh = rho[["cor_e2_fsh"]],
                      cor_lng_fsh = rho[["cor_lng_fsh"]],
                      cor_amh_e2 = rho[["cor_amh_e2"]],
                      cor_amh_fsh = rho[["cor_amh_fsh"]]
  )
  plotdf = subset(plotdf,t > 1)

    
  

  g[["p"]] = ggplot(plotdf,aes(x=t,y=period))+
    #geom_point()+
    stat_summary(aes(x=round(t)))+
    scale_x_continuous(limits=c(NA,NA))
  ind=ind+1
  
  g[["lng"]] = ggplot(plotdf,aes(x=t,y=lngmed))+
    #geom_point()+
    stat_summary(aes(x=round(t)))+
    #geom_point(data=agg0,aes(x=RIDAGEYR,y=(LBXLUHmed)/3-2/3),col="blue",pch=2)+
    geom_point(data=agg0,aes(x=RIDAGEYR,y=(LBXLUHmed)),col="blue",pch=2)+
    scale_x_continuous(limits=c(NA,NA))
  ind=ind+1
  
  g[["g"]] = ggplot(plotdf,aes(x=t,y=exp(lng)))+
    #geom_point()+
    stat_summary(aes(x=round(t)))+
    scale_x_continuous(limits=c(NA,NA))
  ind=ind+1
  
  g[["lngsd"]] = ggplot(plotdf,aes(x=t,y=lngsd))+
    #geom_point()+
    stat_summary(aes(x=round(t)))+
    #geom_point(data=agg0,aes(x=RIDAGEYR,y=(LBXLUHmad)/10),col="blue",pch=2)+
    geom_point(data=agg0,aes(x=RIDAGEYR,y=(LBXLUHmad)),col="blue",pch=2)+
    scale_x_continuous(limits=c(NA,NA))
  ind=ind+1
  
  g[["e2"]] = ggplot(plotdf,aes(x=t,y=e2))+
    #geom_point()+
    stat_summary(aes(x=round(t)))+
    #geom_pointrange(data=agg0,aes(x=RIDAGEYR,y=(LBXEST)-4.5,ymin=(LBXEST-LBXESTse)-4.5,ymax=(LBXEST+LBXESTse)-4.5),col="blue",pch=2)+
    geom_pointrange(data=agg0,aes(x=RIDAGEYR,y=(LBXEST),ymin=(LBXEST-LBXESTse),ymax=(LBXEST+LBXESTse)),col="blue",pch=2)+
    scale_x_continuous(limits=c(NA,NA))+
    labs(x="Age",y="ln(e2)")
  ind=ind+1
  
  g[["e2sd"]] = ggplot(plotdf,aes(x=t,y=e2sd))+
    #geom_point()+
    stat_summary(aes(x=round(t)))+
    #geom_point(data=agg0,aes(x=RIDAGEYR,y=LBXESTsd/1.5),col="blue",pch=2)+
    geom_point(data=agg0,aes(x=RIDAGEYR,y=LBXESTsd),col="blue",pch=2)+
    scale_x_continuous(limits=c(NA,NA))
  ind=ind+1
  
  g[["e2q01"]] = ggplot(plotdf,aes(x=t,y=e2q01))+
    #geom_point()+
    stat_summary(aes(x=round(t)))+
    scale_x_continuous(limits=c(NA,NA))
  ind=ind+1
  
  g[["e2q99"]] = ggplot(plotdf,aes(x=t,y=e2q99))+
    #geom_point()+
    stat_summary(aes(x=round(t)))+
    scale_x_continuous(limits=c(NA,NA))
  ind=ind+1
  
  g[["e2q25"]] = ggplot(plotdf,aes(x=t,y=e2q25))+
    #geom_point()+
    stat_summary(aes(x=round(t)))+
    scale_x_continuous(limits=c(NA,NA))
  ind=ind+1
  
  g[["e2q75"]] = ggplot(plotdf,aes(x=t,y=e2q75))+
    #geom_point()+
    stat_summary(aes(x=round(t)))+
    scale_x_continuous(limits=c(NA,NA))
  ind=ind+1
  
  g[["f"]] = ggplot(plotdf,aes(x=t,y=fsh))+
    #geom_point()+
    stat_summary(aes(x=round(t)))+
    geom_pointrange(data=agg0,aes(x=RIDAGEYR,y=(LBXFSH),ymin=(LBXFSH-LBXFSHse),ymax=(LBXFSH+LBXFSHse)),col="blue",pch=2)+
    #geom_pointrange(data=agg0,aes(x=RIDAGEYR,y=(LBXFSH)-1.25,ymin=(LBXFSH-LBXFSHse)-1.25,ymax=(LBXFSH+LBXFSHse)-1.25),col="blue",pch=2)+
    scale_x_continuous(limits=c(NA,NA))+
    labs(x="Age",y="ln(FSH)")
  ind=ind+1
  
  g[["fsd"]] = ggplot(plotdf,aes(x=t,y=fshsd))+
    #geom_point()+
    stat_summary(aes(x=round(t)))+
    geom_point(data=agg0,aes(x=RIDAGEYR,y=LBXFSHsd),col="blue",pch=2)+
    scale_x_continuous(limits=c(NA,NA))
  ind=ind+1
  
  g[["amh"]] = ggplot(plotdf,aes(x=t,y=amh))+
    #geom_point()+
    stat_summary(aes(x=round(t)))+
    geom_pointrange(data=agg0,aes(x=RIDAGEYR,y=(LBXAMH),ymin=(LBXAMH-LBXAMHse),ymax=(LBXAMH+LBXAMHse)),col="blue",pch=2)+
    scale_x_continuous(limits=c(NA,NA))+
    labs(x="Age",y="ln(AMH b)")
  ind=ind+1

  g[["amhsd"]] = ggplot(plotdf,aes(x=t,y=amhsd))+
    #geom_point()+
    stat_summary(aes(x=round(t)))+
    geom_point(data=agg0,aes(x=RIDAGEYR,y=LBXAMHsd),col="blue",pch=2)+
    scale_x_continuous(limits=c(NA,NA))
  ind=ind+1
  
  g[["e2f"]] = ggplot(plotdf,aes(x=t,y=cor_e2_fsh))+
    #geom_point()+
    stat_summary(aes(x=round(t)))+
    geom_smooth(col="black")+
    geom_point(data=agg0,aes(x=RIDAGEYR,y=cor_LBXEST_LBXFSH),col="blue",pch=2)+
    geom_smooth(data=agg0,aes(x=RIDAGEYR,y=cor_LBXEST_LBXFSH),col="blue",pch=2)+
    scale_x_continuous(limits=c(NA,NA))
  ind=ind+1
  
  g[["lngf"]] = ggplot(plotdf,aes(x=t,y=cor_lng_fsh))+
    #geom_point()+
    stat_summary(aes(x=round(t)))+
    geom_smooth(col="black")+
    geom_point(data=agg0,aes(x=RIDAGEYR,y=cor_LBXLUH_LBXFSH),col="blue",pch=2)+
    geom_smooth(data=agg0,aes(x=RIDAGEYR,y=cor_LBXLUH_LBXFSH),col="blue",pch=2)+
    scale_x_continuous(limits=c(NA,NA))
  ind=ind+1
  
  g[["amhe2"]] = ggplot(plotdf,aes(x=t,y=cor_amh_e2))+
    #geom_point()+
    stat_summary(aes(x=round(t)))+
    geom_smooth(col="black")+
    geom_point(data=agg0,aes(x=RIDAGEYR,y=cor_LBXAMH_LBXEST),col="blue",pch=2)+
    geom_smooth(data=agg0,aes(x=RIDAGEYR,y=cor_LBXAMH_LBXEST),col="blue",pch=2)+
    scale_x_continuous(limits=c(NA,NA))
  ind=ind+1
  
  g[["amhf"]] = ggplot(plotdf,aes(x=t,y=cor_amh_fsh))+
    #geom_point()+
    stat_summary(aes(x=round(t)))+
    geom_smooth(col="black")+
    geom_point(data=agg0,aes(x=RIDAGEYR,y=cor_LBXAMH_LBXFSH),col="blue",pch=2)+
    geom_smooth(data=agg0,aes(x=RIDAGEYR,y=cor_LBXAMH_LBXFSH),col="blue",pch=2)+
    scale_x_continuous(limits=c(NA,NA))
  ind=ind+1
  
  return(g)
}

WaitingModel = function(n = 1e3,
                        tmax = 70,
                        #waitingPar = c(8,.05),
                        sPar=c(12.7,0.5),
                        lnSRate=0,#-4.5, #rate of S recruitment (waiting time)
                        agingPar=c(.089,.01),
                        #a_e2 = 1/15, #adrenal E2 production
                        a_e2=NA, #fix for unit e2
                        b_e2 = 1-1/15, #period e2
                        mu = 1/60*365.25, #G growth rate /year
                        #kg = 1.5, #carry capacity of G
                        kg=NA, #fix for unit G
                        pg = 3, #production rate of G
                        a_inhb = 2,#10, #coupling of inhibin to fsh
                        fsh_scale = a_inhb+1, #make FSH ~ 1 to start
                        gLutealLength=12.25, #14, #Bull 2019
                        gFollicularLength=18, #14, #Bull 2019 #starts at 18 at age 25 and shrinks from there
                        randomizePhase=TRUE,
                        dt = .1/365.25, #units: years #shortening may be an issue with timing esp waiting time (this might be the min)
                        nt = ceiling(tmax/dt),
                        dtSave = 1/4, #snapshot interval, years
                        PeriodTimeFun = "default", #supply function of tp and g or tell it to use built-in
                        periodTimePar=3,
                        PeriodE2Fun = "default", #accepts t, g #t is state timer (t=0 means start of follicular)
                        InhibinBFun = "default",
                        AMHFun      = "default", #purely exists for observation
                        minInhB = exp(-4), #production during waiting time
                        minAMH  = exp(-4), #production during waiting time
                        LnSFun="default"
                        )
{
  #known problems:
    #1. dt sets the minimum waiting time
  
  #known limitations:
    #if menopause is coupled to S instead of waiting time then the correlation between fluctuations and menopause is broken and only approx (via heterogeneity)
  
  #to do:
    #fix the way you pick waiting time. currently it is always minimum dt
      #you should sample tw instead right at the end of the previous period
    #consider adding luteal phase to get a real menopause #I don't think so, that's a more complex model
      #but how to couple to waiting time? it's natural in stochastic model but not here... would require antral selection and growth
        #probably not for this model, it's supposed to be a toy
  
  #waiting time should be stuck in early follicular phase: e.g. subtract waiting time from stateTime
    #Ferrell, R. J. et al. Hypoestrogenic ‘inactive phases’ at the start of the menstrual cycle: changes with age and reproductive stage, and relationship to follicular depletion. Fertil. Steril. 98, 1246-53.e1–3 (2012).
  
  
  #observation only:
    #amh
  #actually related to model performance:
    #e2, fsh, G, 
  
  warning("Needs a rethink - the feedbacks need to be on the steadystate, e.g. fsh goes up with age and so does e2 (across the period)")
  
  if(!is.function(PeriodE2Fun))
  {
    if(grepl("stereo",PeriodE2Fun)) #stereotyped
    {
      spE2=splinefun(gReferenceE2[-1,"t"],y=gReferenceE2[-1,"e2"]/mean(gReferenceE2[-1,"e2"]),method="periodic")
      PeriodE2Fun = function(t,g,periodLength)
      {
        return(spE2(t)*g)
      }
    } else if(grepl("nog",PeriodE2Fun))
    {
      PeriodE2Fun = function(t,g,periodLength)
      {
        return(a_e2+b_e2)
      }
    }  else
    {
      PeriodE2Fun = function(tp,g,periodLength)
      {
        return(a_e2+b_e2*g)
      }
    }
  }
  
  if(!is.function(PeriodTimeFun))
  {
    if(grepl("nog",PeriodTimeFun))
    {
      PeriodTimeFun = function(tf,tl,g,f)
      {
        return(tf+tl)
      }
    } else if (grepl("g",PeriodTimeFun)) #g-driven shortening
    {
      PeriodTimeFun = function(tf,tl,g,f)
      {
        return(tf/g+tl) #note:has hidden parameters on g
      }
    }    else #FSH-driven shortening #should be this since inhibin is driving it (I think)
    {
      #Klein, N. A. et al. Reproductive aging: accelerated ovarian follicular development associated with a monotropic follicle-stimulating hormone rise in normal older women. J. Clin. Endocrinol. Metab. 81, 1038–1045 (1996).
      
      PeriodTimeFun = function(tf,tl,g,f) 
      {
        return(tf*(1+1/periodTimePar)/(1+f/periodTimePar)+tl) #note:has hidden parameters on f
        #return(tf/(f)+tl) #note:has hidden parameters on f
      }
    }
  }
  
  if(!is.function(InhibinBFun))
  {
    if(grepl("stereo",InhibinBFun)) #stereotyped
    {
      spInhb = splinefun(gReferenceInhb[-1,"t"],y=gReferenceInhb[-1,"inhb"]/mean(gReferenceInhb[-1,"inhb"]),method="periodic")
      InhibinBFun = function(t,lnS)
      {
        return(exp(0.55061*(lnS-sPar[1]) + log(spInhb(t))))
        
      }
    } else
    {
      InhibinBFun = function(t,lnS)
      {
        #return(exp(-5.34989+0.55061*lnS)) #matches AMH
        return(exp(0.55061*(lnS-sPar[1]))) #1 at age 0
      }
    }

  }
  
  if(!is.function(AMHFun))
  {
    if(grepl("stereo",AMHFun)) #stereotyped
    {
      warning("***to do AMH FUN, currently using inhibin***")
      spAMH = splinefun(gReferenceInhb[-1,"t"],y=gReferenceInhb[-1,"inhb"]/mean(gReferenceInhb[-1,"inhb"]),method="periodic")
      AMHFun = function(t,lnS)
      {
        return(exp(0.55061*(lnS-sPar[1]) + log(spAMH(t))))
        
      }
    } else
    {
      AMHFun = function(t,lnS)
      {
        #return(exp(-5.34989+0.55061*lnS)) #matches AMH
        return(exp(0.55061*(lnS-sPar[1]))) #1 at age 0
      }
    }
    
  }
  
  
  if(!is.function(LnSFun))
  {
    LnSFun = function(age,lnS0,agingRate)
    {
      return(lnS0-11.5e-2*(exp(agingRate*age)-1))
    }
  }
  
  
  #lnlambda0 = waitingPar[1] + rnorm(n,0,waitingPar[2]) #randomize the number of S #log mean: 12.7, log sd: 0.5
  lnS0 = sPar[1]+rnorm(n,0,sPar[2])
  agingRate = agingPar[1]+rnorm(n,0,agingPar[2])

  ids = 1:n
    
  #fix par?
  if(is.na(a_e2)) #forces steady-state x_2 = 1 when tau=0
  {
    a_e2 = 1-b_e2
  }
  if(is.na(kg)) #forces steady-state G = 1 when tau=0
  {
    kg = pg/(pg-a_e2-b_e2) #typically pg/(pg-1)
    #print(kg)
    if(kg < 0) stop("kg must be > 0")
  }
  if(is.na(fsh_scale))
  {
    fsh_scale = a_inhb+1
  }
  
  
  par = list(sPar = sPar,
            agingPar=agingPar,
            a_e2= a_e2,
            b_e2 = b_e2,
            mu = mu,
            kg=kg, #fix for unit G
            pg = pg, #production rate of G
            gFollicularLength=gFollicularLength,
            gLutealLength=gLutealLength,
            randomizePhase=randomizePhase,
            periodTimePar=periodTimePar,
            dt = dt,
            nt = nt
  )
    
  #---- storage control -------------------------------------------------------
  thin   = max(1L, as.integer(round(dtSave/dt))) #steps between snapshots
  nSave  = 1L + (nt - 1L) %/% thin               #number of snapshots kept
  #---------------------------------------------------------------------------
  
  #current state only, overwritten in place each step
  cols = c("t","lnS","e2","fsh","lng","inhb","amh","period","stateTime","cycleTime","waitTime")
  state = matrix(NA_real_, nrow = n, ncol = length(cols))
  colnames(state) = cols
  #we save the last complete value of the timer

  
  #thinned output
  sim   = array(NA_real_, dim = c(n,ncol(state),nSave))
  colnames(sim) = colnames(state)
  saveT = rep(NA_real_, nSave)                   #time of each stored slice
  
  lnkg = log(5)
  state[,"t"]      = 0
  state[,"lnS"]    = LnSFun(0,lnS0,agingRate)
  state[,"e2"]     = 1
  state[,"inhb"]    = InhibinBFun(0,state[,"lnS"]) #inhibin B
  state[,"amh"]     = AMHFun(0,state[,"lnS"]) #AMH
  state[,"lng"]    = 0
  state[,"fsh"]    =  fsh_scale*exp(state[,"lng"])/(state[,"e2"]+a_inhb*state[,"inhb"]) 
  state[,"period"] = 1
  #stateTimer: state timer
  #cycleTimer: complete cycle timer #includes waiting time
  #waitTimer: waiting time timer 
  stateTimer  = rep(0,n)
  cycleTimer = rep(0,n)
  waitTimer = rep(NA_real_,n) #we start in period
  if(randomizePhase)
  {
    periodLength = PeriodTimeFun(tf=gFollicularLength,tl=gLutealLength,g=exp(state[,"lng"]),f=state[,"fsh"]) #shorter periods when G big because more LH
    stateTimer = runif(n,0,periodLength/365.25) #randomize phase
    cycleTimer = stateTimer
  }

  
  iSave = 1L
  sim[,,iSave] = state
  saveT[iSave]  = state[1,"t"]
  
  lmp = rep(0.0,n) #last menstrual period
  
  menopause = rep(F,n)
  
  stateTimes  = list()
  stateStatus = list()
  stateTypes  = list()
  stateAge    = list()
  stateID    = list()
  stateIndex = 1
  
  cycleTimes  = list()
  cycleStatus = list()
  cycleAge    = list()
  cycleID    = list()
  cycleIndex  = 1
  
  for (i in 2:nt)
  {
    #state variables
    g = exp(state[,"lng"])
    state[,"lnS"] = LnSFun(state[,"t"],lnS0,agingRate)
    state[,"inhb"] = minInhB + #assume waiting time inhibin is 0 (no antral follicles) #InhibinBFun(1,state[,"lnS"])*(state[,"period"] < .5)
                     InhibinBFun(stateTimer,state[,"lnS"])*(state[,"period"] > .5) #inhibin B 
    state[,"amh"] = minAMH + #assume waiting time AMH is 0  (no antral follicles)
      AMHFun(stateTimer,state[,"lnS"])*(state[,"period"] > .5) #AMH
    
    #check for state transitions 0: waiting, 1: period
    #check for see if they failed to 'survive' getting a period (i.e. they get period)
    #trans are people that will now get period i.e. die i.e. waiting time was < dt
    noLogi = state[,"period"] < .5
    trans = rep(F,n)
    
    #transition models for waiting -> period
    #curve(12.7-11.5e-2*(exp(0.089*x)-1),add=T,col='blue',lwd=2)
    #pSurvive = exp(-dt*exp(lnlambda0[noLogi]-11.5e-2*(exp(agingRate[noLogi]*state[noLogi,"t"])-1)))
    pSurvive = exp(-dt*exp(state[noLogi,"lnS"]+lnSRate))
    trans[noLogi] = runif(sum(noLogi)) > pSurvive
    #if I have a sum of exponentials then the distribution is roughly log-normal
    #e.g. antral follicle gets recruited then grows to reach trigger for E2 secretion = 2 steps
    #if we have lots it goes to a normal distribution N(sum 1/rate,sqrt(sum 1/rate^2))
    #  ageRisk = exp(-lnlambda0[noLogi]+11.5e-2*(exp(agingRate[noLogi]*state[noLogi,"t"])-1))
    #trans[rnorm(sum(noLogi),ageRisk,ageRisk) < dt] = TRUE #NAs #bigger variance makes effect smaller (because ~1/2 are < 0)
    #trans[rnorm(sum(noLogi),ageRisk,gPeriodLength/365.25) < dt] = TRUE  #basically deterministic
    #trans[rpois(sum(noLogi),25.4+209*ageRisk)-25.4 < dt] = TRUE  #from fits in swan folder, period_length.Rmd #looks good
    
    Ntrans=sum(trans)
    if(Ntrans>0)
    {
      lmp[trans] = state[trans,"t"]
      #waiting over, store then reset timer:
      stateAge[[stateIndex]]    = state[trans,"t"]
      stateStatus[[stateIndex]] = rep(1,rep(Ntrans))
      stateTypes[[stateIndex]]  = rep(0,rep(Ntrans))
      stateTimes[[stateIndex]]  = stateTimer[trans]
      stateID[[stateIndex]]     = ids[trans]
      stateIndex = stateIndex +1
      
      state[trans,"stateTime"] = stateTimer[trans]
      stateTimer[trans]=0
      state[trans,"waitTime"]  = waitTimer[trans]
      waitTimer[trans]=NA_real_ #period starts, waiting stops
      state[trans,"period"] = 1 #gets period
      rm(trans)
    }

    

    periodLength = PeriodTimeFun(tf=gFollicularLength,tl=gLutealLength,g=g,f=state[,"fsh"]) #shorter periods when G big because more LH
    
    #check to see if their period ended
    yesLogi = state[,"period"] > .5
    trans = yesLogi & stateTimer >= periodLength/365.25
    #period over, store then reset timers:
    Ntrans=sum(trans)
    if(Ntrans>0)
    {
      stateAge[[stateIndex]]    = state[trans,"t"]
      stateStatus[[stateIndex]] = rep(1,rep(Ntrans))
      stateTypes[[stateIndex]]  = rep(1,rep(Ntrans))
      stateTimes[[stateIndex]]  = stateTimer[trans]
      stateID[[stateIndex]]     = ids[trans]
      stateIndex = stateIndex +1

      cycleAge[[cycleIndex]]    = state[trans,"t"]
      cycleStatus[[cycleIndex]] = rep(1,rep(Ntrans))
      cycleTimes[[cycleIndex]]  = cycleTimer[trans]
      cycleID[[cycleIndex]]     = ids[trans]
      cycleIndex = cycleIndex +1
      
      state[trans,"stateTime"] = stateTimer[trans]
      state[trans,"cycleTime"] = cycleTimer[trans]
      stateTimer[trans]=0
      cycleTimer[trans]=0 #period over
      waitTimer[trans]=0 #period over, waiting starts
      state[trans,"period"] = 0
    }

    rm(trans)
    
    #stepper
    #state[,"e2"]   = a_e2 + b_e2*(state[,"period"] > .5)*g #/kg
    state[,"e2"]   = a_e2*(state[,"period"] < .5) + PeriodE2Fun(stateTimer,g=g,periodLength)*(state[,"period"] > .5)
    state[,"fsh"]  = fsh_scale*g/(state[,"e2"]+a_inhb*state[,"inhb"]) 
    state[,"lng"]  = state[,"lng"] + mu*(pg/state[,"e2"]*(1-g/kg)-1)*dt
    
    
    stateTimer  = stateTimer+dt
    cycleTimer  = cycleTimer+dt
    waitTimer  = waitTimer+dt
    state[,"t"] = state[,"t"]+dt
    
    #periodic storage
    if ((i - 1L) %% thin == 0L)
    {
      iSave = iSave + 1L
      sim[,,iSave] = state
      saveT[iSave]  = state[1,"t"]
    }
  }
  
  #make sure the final step is kept even if nt is not on a snapshot boundary
  if ((nt - 1L) %% thin != 0L)
  {
    sim   = array(c(sim, state), dim = c(n,ncol(sim),nSave+1L),
                  dimnames = list(NULL, colnames(state), NULL))
    saveT = c(saveT, state[1,"t"])
  }

  stateIndex = stateIndex +1
  stateAge[[stateIndex]]    = state[,"t"]
  stateStatus[[stateIndex]] = rep(0,length(stateTimer))
  stateTypes[[stateIndex]]  = state[,"period"]
  stateTimes[[stateIndex]]  = stateTimer
  stateID[[stateIndex]]     = ids
  stateAge=do.call(c,stateAge)
  stateStatus=do.call(c,stateStatus)
  stateTypes=do.call(c,stateTypes)
  stateTimes=do.call(c,stateTimes)
  stateID=do.call(c,stateID)
  
  tdf = data.frame(id=stateID,state=stateTypes,age=stateAge,t=stateTimes,status=stateStatus)
  tdf[,"lmp"] = lmp[tdf[,"id"]]

  cycleIndex = cycleIndex +1
  cycleAge[[cycleIndex]]    = state[,"t"]
  cycleStatus[[cycleIndex]] = rep(0,n)
  cycleTimes[[cycleIndex]]  = cycleTimer
  cycleID[[cycleIndex]]     = ids
  cycleAge=do.call(c,cycleAge)
  cycleStatus=do.call(c,cycleStatus)
  cycleTimes=do.call(c,cycleTimes)
  cycleID=do.call(c,cycleID)
  
  tc =  data.frame(id=cycleID,age=cycleAge,t=cycleTimes,status=cycleStatus)
  tc[,"lmp"] = lmp[tc[,"id"]]
  
  #add expected menopause timing
  threshold = rnorm(n,log(50),2)
  tm = 1/agingRate*log(1+(lnS0-threshold)/11.5e-2)
  tdf[,"tm"] = tm[tdf[,"id"]]
  tc[,"tm"]  = tm[tc[,"id"]]
  
  
  results = list(state=state,sim=sim,lmp=lmp,saveT=saveT,t=tdf,tc=tc,tm=tm,
                 PeriodTimeFun=PeriodTimeFun,PeriodE2Fun=PeriodE2Fun,InhibinBFun=InhibinBFun,LnSFun=LnSFun,
                 par=par)
  return(results)
}

STFT = function(df,tcol="t",xcol="e2",tcuts=seq(-10,0,by=1),seglength=28*5,center=TRUE,scale=FALSE,...)
{
  library(bspec)
  x = df[,xcol]
  t = df[,tcol]
  tcut=cut(t,tcuts,include.lowest=TRUE)
  df = list()
  success=rep(F,length(levels(tcut)))
  for (j in 1:length(levels(tcut)))
  {
    logi = tcut==levels(tcut)[j]
    logi[is.na(logi)]=FALSE

    if(sum(logi)<2) 
    {
      next
    }
    xmu=0
    xsd=1
    if(center) xmu = mean(x[logi],na.rm=T)
    if(scale) xsd= sd(x[logi],na.rm=T)
      
    p = welchPSD((x[logi]-xmu)/xsd,seglength=seglength,...)
    df[[j]] = data.frame(t=mean(t[logi],na.rm=T),tcut=levels(tcut)[j],f=p$frequency,p=p$power)
    success=TRUE
  }
  if(sum(success)==0) 
  {
    warning("all fits failed")
    return(data.frame(t=NA,tcut=NA,f=NA,p=NA))
  }
  df = do.call(rbind,df[success])
  
  return(df)

}

KLMatchScales = function(df,
                         v,
                         dftarget,
                         vtarget,
                         ageColTarget,
                         p0=NULL,
                         lb=NULL,
                         ub=NULL,
                         ageCol="age",logScale=TRUE,bins=seq(20,55,by=5),
                         maxeval=1e3,
                         optimizer="NLOPT_LN_NELDERMEAD", #NLOPT_GN_DIRECT
                         injectNoise=FALSE, #inject a little noise to deal with lower detection limit
                         injectNoiseSTD=1e-3,
                         verbose=FALSE
                         )
{
  #stop("needs work")
  if(length(v)!=1) stop("|v|>1 not supported yet")
  if(injectNoise)
  {
    if(logScale)
    {
      dftarget[,vtarget] = exp(log(dftarget[,vtarget]) + rnorm(nrow(dftarget),0,injectNoiseSTD))
    }
    else dftarget[,vtarget] = dftarget[,vtarget] + rnorm(nrow(dftarget),0,injectNoiseSTD)
  }
  tstats = BinStats(dftarget,cols= vtarget,tVar=ageColTarget,
                             bins=bins,logScale = logScale,standardize=FALSE,
                             computeQ=TRUE)
  
  if(is.null(p0))
  {
    p0 = numeric(2)
    p0[1] = median(dftarget[,vtarget],na.rm=T)/median(df[,v],na.rm=T)
    p0[2] = min(dftarget[,vtarget],na.rm=T)
    #p0[2] = quantile(dftarget[,vtarget],na.rm=T,probs=.02)
    if(verbose)
    {
      print("p0:")
      print(p0)
    }
  }
  if(is.null(lb)) lb=p0-10
  if(is.null(ub)) ub=p0+10
  
  if(verbose) print(tstats)
  
  temp = df
  
  klobj = function(par)
  {
    par = exp(par)
    temp[,v] = pmax(par[2],par[1]*df[,v])

    
    stats = tryCatch(BinStats(temp,cols= v,tVar=ageCol,
                               bins=bins,logScale = logScale,standardize=FALSE,
                               computeQ=TRUE),error=function(e){return(NULL)})
    #print(stats[[1]])
    if(is.null(stats)) 
    {
      warning("stats failed")
      return(1e20)
    }
    

    d = KLByAge(mu=stats[["mu"]],Q=stats[["Q"]],mu_target=tstats[["mu"]],sigma_target=tstats[["C"]],
                 w=tstats[["aveAge"]][,"n"])
    if(is.na(d)) 
    {
      warning("NA cov")
      return(1e20)
    }
    
    return(d)
  }
  
  #print(klobj(p0))
  
  op = nloptr::nloptr(
    x0 = p0,
    eval_f = klobj,
    lb=lb,ub=ub,
    opts = list(algorithm = optimizer,xtol_rel = 1e-4,maxeval = maxeval,print_level=0)
  )
  if(verbose) print(op)
  return(exp(op$solution))
}



KLMatchScales2 = function(df,
                         v,
                         dftarget,
                         vtarget,
                         ageColTarget,
                         p0=NULL,
                         lb=NULL,
                         ub=NULL,
                         ageCol="age",logScale=TRUE,bins=seq(20,55,by=5),
                         maxeval=1e3,
                         optimizer="NLOPT_LN_NELDERMEAD", #NLOPT_GN_DIRECT
                         injectNoise=FALSE, #inject a little noise to deal with lower detection limit
                         injectNoiseSTD=1e-3,
                         verbose=FALSE
)
{
  #stop("needs work")
  if(length(v)!=1) stop("|v|>1 not supported yet")
  if(injectNoise)
  {
    if(logScale)
    {
      dftarget[,vtarget] = exp(log(dftarget[,vtarget]) + rnorm(nrow(dftarget),0,injectNoiseSTD))
    }
    else dftarget[,vtarget] = dftarget[,vtarget] + rnorm(nrow(dftarget),0,injectNoiseSTD)
  }
  tstats = BinStats(dftarget,cols= vtarget,tVar=ageColTarget,
                    bins=bins,logScale = logScale,standardize=FALSE,
                    computeQ=TRUE)
  
  if(is.null(p0))
  {
    p0 = numeric(2)
    p0[1] = median(dftarget[,vtarget],na.rm=T)/median(df[,v],na.rm=T)
    p0[2] = min(dftarget[,vtarget],na.rm=T)
    #p0[2] = quantile(dftarget[,vtarget],na.rm=T,probs=.02)
    if(verbose)
    {
      print("p0:")
      print(p0)
    }
  }
  if(is.null(lb)) lb=p0-10
  if(is.null(ub)) ub=p0+10
  
  if(verbose) print(tstats)
  
  temp = df
  
  klobj = function(par)
  {
    par = exp(par)
    temp[,v] = par[1]*df[,v]+par[2]
    
    
    stats = tryCatch(BinStats(temp,cols= v,tVar=ageCol,
                              bins=bins,logScale = logScale,standardize=FALSE,
                              computeQ=TRUE),error=function(e){return(NULL)})
    #print(stats[[1]])
    if(is.null(stats)) 
    {
      warning("stats failed")
      return(1e20)
    }
    
    
    d = KLByAge(mu=stats[["mu"]],Q=stats[["Q"]],mu_target=tstats[["mu"]],sigma_target=tstats[["C"]],
                w=tstats[["aveAge"]][,"n"])
    if(is.na(d)) 
    {
      warning("NA cov")
      return(1e20)
    }
    
    return(d)
  }
  
  #print(klobj(p0))
  
  op = nloptr::nloptr(
    x0 = p0,
    eval_f = klobj,
    lb=lb,ub=ub,
    opts = list(algorithm = optimizer,xtol_rel = 1e-4,maxeval = maxeval,print_level=0)
  )
  if(verbose) print(op)
  return(exp(op$solution))
}

MatchMedianObjGrad=function(par,y,ytarget,w=rep(1,length(y)),type="limited")
{
  #print(y)
  par = exp(par)
  if(type=="linear")
  {
    yhat = par[1]*y+par[2]
  } else
  {
    yhat = pmax(par[1]*y,par[2])
  }

  
  if(any(is.na(yhat)) | any(yhat<0)) return(list(objective=1e20,gradient=rep(0,length(par))))
  e=sum(w*(log(yhat)-log(ytarget))^2)
  gr=numeric(2)
  gr[1]=sum(2*w*(log(yhat)-log(ytarget))*y/yhat)
  gr[2]=sum(2*w*(log(yhat)-log(ytarget))/yhat)
  
  return(list(objective=e,gradient=gr))
}
MatchMedians = function(df,
                        targetdf,
                        v,vtarget,
                        p0=c(1,.01),
                        lb=p0-100,
                        ub=p0+100,
                        bins=seq(20,70,by=5),
                        type="hinge"
)
{
  if(length(v)>1) stop("|v|=1")
  
  mu = BinStats(df,cols= v,tVar="age",meanFun=median,
                bins=bins,logScale = F,standardize=FALSE,refRange=c(20,40),
                computeC=F,computeQ=F)
  mu[[1]] =do.call(rbind,mu[[1]])
  mutarget=BinStats(targetdf,cols= vtarget,tVar="RIDAGEYR",meanFun=median,
                    bins=bins,logScale = F,standardize=FALSE,refRange=c(20,40),
                    computeC=F,computeQ=F)
  mutarget[[1]]=do.call(rbind,mutarget[[1]])
  
  fit=nloptr(p0,eval_f=MatchMedianObjGrad,lb=lb,ub=ub,type=type,
             y=mu[[1]][,1],ytarget=mutarget[[1]][,1],w=mu[["aveAge"]][,"n"]+mutarget[["aveAge"]][,"n"],
             opts = list(algorithm = "NLOPT_LD_TNEWTON",check_derivatives=F,xtol_rel = 1e-4,maxeval = 3e2,print_level=0))
  return(exp(fit$solution))
}

MatchQuantiles= function(df,
                         targetdf,
                         v,vtarget,
                         probs=seq(.85,.95,by=.05),
                         ageCol="age",
                         ageColTarget="RIDAGEYR",
                         ageRange=c(20,70)
                         #lowerLimit=-Inf
)
{
  df = df[df[,ageCol] >= ageRange[1] & df[,ageCol] <= ageRange[2],]
  targetdf = targetdf[targetdf[,ageColTarget] >= ageRange[1] & targetdf[,ageColTarget] <= ageRange[2],]
  q = quantile(df[,v],probs=probs,na.rm=T)
  targetq = quantile(targetdf[,vtarget],probs=probs,na.rm=T)
  fit = lm(targetq~q-1)
  return(coef(fit))
}


MatchMeanObjGrad=function(par,df,ytarget,v,bins,w=rep(1,length(ytarget)),type="limit")
{
  #print(y)
  par = exp(par)
  if(type=="linear")
  {
    df[,v] = par[1]*df[,v]+par[2]
  } else
  {
    df[,v] = pmax(par[1]*df[,v],par[2])
  }
  

  
  
  mu = BinStats(df,cols= v,tVar="age",meanFun=mean,
                bins=bins,logScale = TRUE,standardize=FALSE,refRange=c(20,40),
                computeC=F,computeQ=F)
  yhat=do.call(rbind,mu[[1]])[,1]
  
  if(any(is.na(yhat)) | any(yhat<0)) return(list(objective=1e20,gradient=rep(0,length(par))))
  e=sum(w*((yhat)-(ytarget))^2)
  gr=numeric(2)
  gr[1]=sum(2*w*((yhat)-(ytarget))*df[,v]*exp(-yhat))
  gr[2]=sum(2*w*((yhat)-(ytarget))*exp(-yhat))
  
  
  return(list(objective=e,gradient=gr))
}
MatchMeans = function(df,
                        targetdf,
                        v,vtarget,
                        p0=c(1,.01),
                        lb=p0-100,
                        ub=p0+100,
                        bins=seq(20,70,by=5),
                      type="hinge"
)
{
  if(length(v)>1) stop("|v|=1")
  

  mutarget=BinStats(targetdf,cols= vtarget,tVar="RIDAGEYR",meanFun=mean,
                    bins=bins,logScale = TRUE,standardize=FALSE,refRange=c(20,40),
                    computeC=F,computeQ=F)
  mutarget[[1]]=do.call(rbind,mutarget[[1]])
  
  fit=nloptr(p0,eval_f=MatchMeanObjGrad,lb=lb,ub=ub,type=type,
             df=df,v=v,bins=bins,ytarget=mutarget[[1]][,1],w=mutarget[["aveAge"]][,"n"],
             opts = list(algorithm = "NLOPT_LD_TNEWTON",check_derivatives=F,xtol_rel = 1e-4,maxeval = 3e2,print_level=0))
  return(exp(fit$solution))
}

MatchKDEObj=function(par,yCut,k,type="min",logScale=FALSE)
{
  #kernel log-likelihood
  #print(y)
  par = exp(par)

  
  l = 0
  for (j in 1:length(k))
  {
    
    if(type=="linear")
    {
      yhat = par[1]*yCut[[j]]+par[2]
    } else
    {
      yhat = pmax(par[1]*yCut[[j]],par[2])
    }
    if(logScale) yhat=log(yhat)
    #print(k[[j]](yhat))
    l = l + sum(k[[j]](yhat))
  }

  
  return(-l)
}

MatchKDE = function(df,
                      targetdf,
                      v,vtarget,
                      p0=c(1,.01),
                      lb=p0-10,
                      ub=p0+10,
                    ageCol="age",
                    ageColTarget="RIDAGEYR",
                    bins=seq(20,55,by=5),
                    logScale=TRUE,
                    epsilon=1e-6,
                    naValue=epsilon,
                    type="hinge"
                    #lowerLimit=-Inf
)
{
  #2d -> slide by age into 1d
  
  ageCut=cut(targetdf[,ageColTarget],bins,include.lowest=TRUE)
  targetdf[,"y"] = targetdf[,vtarget]
  if(logScale) targetdf[,"y"] = log(targetdf[,"y"])
  
  #slice up by agecuts
  yCut = list()
  dfAgeCut=cut(df[,ageCol],bins,include.lowest=TRUE)
  for (j in 1:length(levels(dfAgeCut)))
  {
    logi = dfAgeCut==levels(dfAgeCut)[j]
    logi[is.na(logi)]=F
    yCut[[j]] = df[logi,v]
    yCut[[j]][is.na(yCut[[j]])] = naValue
    #if(logScale) yCut[[j]] = log(yCut[[j]])
  }

  k = list()
  for (j in 1:length(levels(ageCut)))
  {
    logi = ageCut==levels(ageCut)[j]
    logi[is.na(logi)]=F
    ytest = targetdf[logi,"y"]
    ytest = ytest[!is.na(ytest)]
    w = sum(!is.na(ytest))
    if(sum(logi,na.rm=T)<2)
    {
      app = approxfun(x = c(0,1), y = log(epsilon*w), rule = 2)
    }
    else 
    {
      d = density(ytest)
      app = approxfun(x = d$x, y = log(d$y+epsilon)+log(w), rule = 2)
    }
    k[[j]] = app
  }

#return(yCut)
  
  #return(list(k,yCut))
  
  fit=nloptr(p0,eval_f=MatchKDEObj,lb=lb,ub=ub,
             yCut=yCut,k=k,type=type,logScale=logScale,
             opts = list(algorithm = "NLOPT_GN_DIRECT",check_derivatives=F,xtol_rel = 1e-4,maxeval = 1e2,print_level=0))
  return(exp(fit$solution))
}

FitMarkovL1Obj = function(par,
                          data,
                          wstats,
                          dstats,
                          dbins=seq(20,55,by=5),
                          sbins=seq(0,55,by=5),
                          lutealTarget=data.frame(k=0:2,pr=c(15,12,1)/28),
                          lutealFun="flat",
                          hardLutealCut=10, #
                          hardLuteal=FALSE,  #optional hard cutoff for luteal phase
                          Nsim=100,
                          state0 = c(3e5,100,20,0,10),
                          gompertz=.089/365,
                          w=rep(1,4),
                          fixedSeed=T,seed=1234,
                          MatchMethod="quant",
                          standardizeStats=FALSE,
                          XMortality=F,
                          probs = seq(.05,.95,length=11),
                          ret="d",
                          twindow=c(0,365.25*70),
                          dt0=28,innerMultiplier = dt0, #per cycle #standard
                          hill=3,
                          bg=2,
                          mu=1/20,
                          menoGrid=c(0,seq(40,55,by=5)), #test values for binning (diff)
                          menoPrior=.01, #add to menopause distribution to avoid 0s
                          matchFun="hinge",
                          verbose=FALSE
                          )
{
  par=exp(par)
  #print(par)
  if(fixedSeed) set.seed(seed)
  msim = tryCatch(MarkovL(N=Nsim,
                 state0 = state0,
                 p=par[1:2],
                 k=par[3],
                 r=par[4:5],
                 h=c(par[6],gompertz),
                 lE2=par[7],
                 ovulation=par[8], #e2 threshold for ovulation
                 #kg=1,
                 mu=mu,bg=bg,kg=par[15], #some values of bg won't give post menopause surge
                 hill=hill,
                 k13=par[9],k14=par[10], #x1=GnRH; e2 and p4 feedbacks
                 k23=par[11],k25=par[12], #x2=FSH; e2 and inhibin A feedbacks
                 dhea=par[13], adrenalp4 = par[14],
                 n1e2=par[16], #n1 secretion of e2 (permits n2->dominant follicle)
                 lIQR = 1, #days
                 lt50 = 13, #days
                 lutealFun=lutealFun,
                 twindow=twindow,
                 XMortality=XMortality,
                 dt0=dt0,innerMultiplier = innerMultiplier #per cycle #standard
  ),error=function(e){return(NULL)})
  
  #print(msim$cells[1,"s",1:10])
  #print(str(msim$h))
  
  if(is.null(msim))
  {
    warning("simulation failed")
    if(ret=="allpar") 
    {
      r = c(ds=1e20,dd=1e20,dl=1e20,dm=1e20,1,0,1,0,1,0,1,0)
      names(r)=c("ds","dd","dl","dm","amh","amh_min","e2","e2_min","fsh","fsh_min","p4","p4_min")
      return(r)
    } else if(ret=="everything") 
    {
      r = c(ds=1e20,dd=1e20,dl=1e20,dm=1e20,1,0,1,0,1,0,1,0)
      names(r)=c("ds","dd","dl","dm","amh","amh_min","e2","e2_min","fsh","fsh_min","p4","p4_min")
      return(list(r=r,w=w,msim=NULL,mdf=NULL,msstats=NULL,mstats=NULL))
    }
    else return(3e20)
  }
  
  mdf = UnwrapMarkovL(msim)
  mdf[,"age"] = mdf[,"age"]/365.25
  #print(subset(mdf,id==1)[1:10,"s"])
  
  if(grepl("med",MatchMethod))
  {
    pamh=MatchMedians(mdf,data,v="amh",vtarget="LBXAMH",p0=log(c(.02,.02)),bins=seq(20,70,by=5),type=matchFun) 
    pe2=MatchMedians(mdf,data,v="e2",vtarget="LBXEST",p0=log(c(10,1)),bins=seq(20,70,by=5),type=matchFun) 
    pfsh=MatchMedians(mdf,data,v="fsh",vtarget="LBXFSH",p0=log(c(10,1)),bins=seq(20,70,by=5),type=matchFun) 
    pp4=MatchMedians(mdf,data,v="p4",vtarget="LBXPG4",p0=log(c(3,7)),bins=seq(20,70,by=5),type=matchFun) 
    
    if(matchFun=="linear")
    {
      mdf[,"amh"] = pamh[1]*mdf[,"amh"]+pamh[2]
      mdf[,"e2"]  = pe2[1]*mdf[,"e2"]  +pe2[2]
      mdf[,"fsh"] = pfsh[1]*mdf[,"fsh"]+pfsh[2]
      mdf[,"p4"]  = pp4[1]*mdf[,"p4"]  +pp4[2] 
    } else
    {
      mdf[,"amh"] = pmax(pamh[1]*mdf[,"amh"],pamh[2])
      mdf[,"e2"]  = pmax(pe2[1]*mdf[,"e2"]  ,pe2[2])
      mdf[,"fsh"] = pmax(pfsh[1]*mdf[,"fsh"],pfsh[2])
      mdf[,"p4"]  = pmax(pp4[1]*mdf[,"p4"]  ,pp4[2])
    }

  }  else if (grepl("quant",MatchMethod))
  {
    if(matchFun!="linear") warning("matchFun ignored, always linear for quantiles")
    pamh=MatchQuantiles(df=mdf,targetdf=data,v="amh",vtarget="LBXAMH",probs=probs) 
    pamh = c(pamh,.02)
    pe2=MatchQuantiles(df=mdf,targetdf=data,v="e2",vtarget="LBXEST",probs=probs)  
    pe2 = c(pe2,1.22)
    pfsh=MatchQuantiles(df=mdf,targetdf=data,v="fsh",vtarget="LBXFSH",probs=probs) 
    pfsh = c(pfsh,0.21)
    pp4=MatchQuantiles(df=mdf,targetdf=data,v="p4",vtarget="LBXPG4",probs=probs)  
    pp4 = c(pp4,0.608)
    
    mdf[,"amh"] = pamh[1]*mdf[,"amh"]+pamh[2]
    mdf[,"e2"]  = pe2[1]*mdf[,"e2"]  +pe2[2]
    mdf[,"fsh"] = pfsh[1]*mdf[,"fsh"]+pfsh[2]
    mdf[,"p4"]  = pp4[1]*mdf[,"p4"]  +pp4[2] 

  } else if (grepl("kde",MatchMethod))
  {
    pamh=MatchKDE(df=mdf,targetdf=data,v="amh",vtarget="LBXAMH",logScale=T,p0=log(c(.02,.02)),lb=log(c(.02/20,.02)),ub=log(c(0.02*10,.02)),type=matchFun) 
    pe2=MatchKDE(df=mdf,targetdf=data,v="e2",vtarget="LBXEST",logScale=T,p0=log(c(10,1.22)),lb=log(c(1,1.22)),ub=log(c(10*10,1.22)),type=matchFun) 
    pfsh=MatchKDE(df=mdf,targetdf=data,v="fsh",vtarget="LBXFSH",logScale=T,p0=log(c(10,.21)),lb=log(c(1,.21)),ub=log(c(10*10,.21)),type=matchFun) 
    pp4=MatchKDE(df=mdf,targetdf=data,v="p4",vtarget="LBXPG4",logScale=T,p0=log(c(3,7)),lb=log(c(3/10,7)),ub=log(c(3*10,7)),type=matchFun) 

    if(matchFun=="linear")
    {
      mdf[,"amh"] = pamh[1]*mdf[,"amh"]+pamh[2]
      mdf[,"e2"]  = pe2[1]*mdf[,"e2"]  +pe2[2]
      mdf[,"fsh"] = pfsh[1]*mdf[,"fsh"]+pfsh[2]
      mdf[,"p4"]  = pp4[1]*mdf[,"p4"]  +pp4[2] 
    } else
    {
      mdf[,"amh"] = pmax(pamh[1]*mdf[,"amh"],pamh[2])
      mdf[,"e2"]  = pmax(pe2[1]*mdf[,"e2"]  ,pe2[2])
      mdf[,"fsh"] = pmax(pfsh[1]*mdf[,"fsh"],pfsh[2])
      mdf[,"p4"]  = pmax(pp4[1]*mdf[,"p4"]  ,pp4[2])
    }
  } else
  {
    stop(sprintf("MatchMethod %s not recognized",MatchMethod))
  }
  
  #print(pamh)
  #print(pe2)
  #print(pfsh)
  #print(pp4)
  
  
  
  
  mdf[,"s"] = mdf[,"s"]+1
  msstats = tryCatch(BinStats(mdf,cols= c("s"),tVar="age",
                              bins=sbins,logScale = TRUE,standardize=FALSE,
                              computeQ=TRUE),error=function(e){return(NULL)})
  
  
  if(is.null(msstats)) 
  {
    warning("msstats failed")
    ds = 1e20
  } else
  {
    ds = KLByAge(mu=msstats[["mu"]],Q=msstats[["Q"]],mu_target=wstats[["mu"]],sigma_target=wstats[["C"]],
                 w=wstats[["aveAge"]][,"n"]/sum(wstats[["aveAge"]][,"n"]))
  }
  
  
  
  if(is.na(ds) | is.nan(ds)) 
  {
    warning("NA s")
    ds = 1e20
  }
  #if(any(mdf[mdf[,"age"] < 10,"s] < 10,na.rm=T)) #not sure if I want this to prevent collapse
  #{
  #  warning("tiny s")
  #  ds = 1e20
  #}
  
  mstats = tryCatch(BinStats(mdf,cols= c("amh","e2","fsh","p4"),tVar="age",
                             bins=dbins,logScale = TRUE,standardize=standardizeStats,refRange=c(20,40),
                             computeQ=TRUE),error=function(e){return(NULL)})
  
  #dd=1e20
  if(is.null(mstats)) 
  {
    warning("mstats failed")
    dd = 1e20
  } else
  {
    dd = KLByAge(mu=mstats[["mu"]],Q=mstats[["Q"]],mu_target=dstats[["mu"]],sigma_target=dstats[["C"]],
                 w=dstats[["aveAge"]][,"n"]/sum(dstats[["aveAge"]][,"n"]))
  }
  
  if(is.na(dd)) 
  {
    warning("NA cov")
    dd = 1e20
  }
  
  #luteal phase
  l=msim[["cells"]][,"l",]
  for (i in 1:nrow(l)) 
  {
    #l[i,msim[["age"]][i,]>msim[["event"]][i,1]] = NA #drop post-menopause ages (could cause issues...)
    l[i,msim[["age"]][i,]<20*365.25] = NA #drop early ages
    l[i,msim[["age"]][i,]>40*365.25] = NA #drop post-menopause
  }
  
  proposed = numeric(nrow(lutealTarget))
  for(i in 1:nrow(lutealTarget))
  {
    proposed[i] = mean(l==lutealTarget[i,1],na.rm=T)
  }
  proposed[nrow(lutealTarget)] = mean(l>=lutealTarget[nrow(lutealTarget),1],na.rm=T)
  #print(proposed)
  #print(lutealTarget)
  dl = DiscreteKL(proposed,target=lutealTarget[,2]/sum(lutealTarget[,2]),epsilon=1e-10) #can be Inf
  #dl = DiscreteKL(target=proposed,proposed=c(15,12,1,.1)/28,epsilon=1e-10)
  #print(dl)
  if(is.na(dl) | dl >1e20) 
  {
    warning("NA dl")
    dl = 1e20
  }
  if(hardLuteal) #optional hard cutoff for luteal phase
  {
    if(any(l > hardLutealCut,na.rm=T))
    {
    warning("huge l")
    dl = 1e20
    }
  }
  
  #menopause onset
    #note: this isn't quite right, should be a difference 
  sf = survfit(Surv(msim$event[,1]/365.25)~1)
  if(length(sf$surv) < 2)
  {
    warning("pr surv failed")
    dm = 1e20
  } else
  {
    prop   = -diff(approxfun(sf$time,y=sf$surv,yleft=1,yright=0)(menoGrid))
    target = -diff(approxfun(gReferenceSurvivalCurve[,"t"],y=gReferenceSurvivalCurve[,"s"],yleft=1,yright=0)(menoGrid))
    target = target+menoPrior #probably not super accurate since I did it by hand
    prop = prop+menoPrior #just in case
    prop = prop/sum(prop)
    target = target/sum(target)
    #print(prop)
    #print(target)
    dm = DiscreteKL(prop,target=target,epsilon=1e-10)
  }

  if(is.na(dm) | dm >1e20) 
  {
    warning("NA pr(menopause)")
    dm = 1e20
  }

  if(verbose)
  {
    print(sprintf("ds/dn = %.0f",w[1]/w[2]*ds/dd))
    print(sprintf("dl/dn = %.0f",w[3]/w[2]*dl/dd))
    print(sprintf("dm/dn = %.0f",w[4]/w[2]*dm/dd)) 
  }
  if(ret=="allpar") 
  {
    r = c(ds=ds,dd=dd,dl=dl,dm=dm,pamh,pe2,pfsh,pp4)
    names(r)=c("ds","dd","dl","dm","amh","amh_min","e2","e2_min","fsh","fsh_min","p4","p4_min")
    return(r)
  } else if(ret=="everything") 
  {
    r = c(ds=ds,dd=dd,dl=dl,dm=dm,pamh,pe2,pfsh,pp4)
    names(r)=c("ds","dd","dl","dm","amh","amh_min","e2","e2_min","fsh","fsh_min","p4","p4_min")
    return(list(r=r,w=w,msim=msim,mdf=mdf,msstats=msstats,mstats=mstats))
  }
  else return(w[1]*ds+w[2]*dd+w[3]*dl+w[4]*dm)
}

FitMarkovL1 = function(data,
                       Nsim=100,
                       state0 = c(3e5,100,20,0,10), #last index can't be 0
                       hetero=TRUE,
                       shuffle=FALSE,replace=TRUE,
                       fixedSeed=TRUE, #for Obj, not for shuffle
                       MatchMethod="quantile", #for Obj
                       matchFun="hinge",
                       lutealFun="flat",
                       hardLutealCut=10,
                       hardLuteal=FALSE,
                       mmprobs=seq(.05,.95,length=11), #for Obj
                       par0=NULL,
                       lb=NULL,
                       ub=NULL,
                       wallace = read.csv("/home/glen/postdoc/menopause/data/follicles_wallace.csv"),
                       optimizer="NLOPT_GN_ISRES",
                       maxeval=1e2,
                       mc.cores=1, #used by ga
                       popSize=20, #used by ga
                       keepBest=TRUE, #used by ga #keep best score at each iteration?
                       run=pmax(20,maxeval/5), #used by ga
                       w=c(1e-2,1e-5,1,1), #weights for S vs lab tests 
                       standardizeStats=FALSE,
                       dbins=seq(20,60,by=5),
                       sbins=seq(0,50,by=5),
                       XMortality=FALSE, #Gompertz or X driven removal
                       gompertz=NULL, #Gompertz slope or tc for X
                       lutealTarget=data.frame(k=0:2,pr=c(15,12,1)/28), #last one is k+
                       addPlots=TRUE,
                       freeze=NULL, #sn,n1n2,feedback (fb) and/or luteal (l)
                       thawList = list(c(1,3:4,6),c(1:5),c(9:13,15:16),c(7:8,14),c(9:13,15:16),c(1:5),c(1,3:4,6)), #if optimizer[1] = pw
                       fix=c(rep(F,15),T), #parameters to fix
                       randType="uniform" #used if optimizer[1]=="random"
                       )
{
  #optimzer options:
    #if optimizer[1] == 'pw' will do piecewise
    #checks for optimizer[1] == 
      #ga: genetic algorithm
      #de: DEoptim
      #random: random parameter values
    #if length(optimizer)>1 will do multilevel nloptr (assuming optimizer[1] not recognized)
  
  #x1: gnrh
  #x2: fsh
  #x3: e2
  #x4: p4
  #x5: inha
  #x6: amh
  #sn_layer = c(1,3:4,6) #S and N1
  #n1n2_layer = c(1:5) #N1 and N2 without feedback
  #feedback_layer = c(9:13,15:16) #feedback for N1->N2 (G and fsh)
  #luteal_layer = c(7:8,14) #luteal phase and ovulation
  #variables related to S:
    #par[1] = p1
    #par[6] = h[1]
  #indirectly:
    #par[1] = p1 ?
    #par[3] = k
  #variables related to N1 and amh:
    #par[1] = p1
    #par[2] = p2 
    #par[3] = k
    #par[4] = r1
  #variables related to G and fsh:
    #par[9] = k13
    #par[10] = k23
    #par[11] = k23
    #par[12] = k25
    #par[15] = kg
  #variables related to N2 and e2:
    #par[2] = p2
    #par[5] = r2
    #par[13] = dhea e2
    #par[7] = luteal phase E2
    #par[16] = n1 E2 aromatization
  #variables related to luteal phase and p4 & inhibin:
    #par[7] = luteal phase E2
    #par[8] = ovulation threshold for e2
    #par[14] = adrenalp4  
  
  if(length(fix)!=16) stop("|fix| must be 16")

  if(!is.null(freeze))
  {
    if("sn"%in%tolower(freeze)) #S and N1
    {
      print("Freezing S-N layer")
      fix[c(1,3:4,6)]=TRUE 
    }
    if("n1n2"%in%tolower(freeze)) #N1 and N2 without feedback
    {
      print("Freezing N1-N2 layer")
      fix[c(1:5)]=TRUE
    }
    if("feedback"%in%tolower(freeze) | "fb"%in%tolower(freeze)) #feedback for N1->N2 (G and fsh and all ks)
    {
      print("Freezing feedback layer")
      fix[c(9:13,15:16)]=TRUE 
    }
    if("luteal"%in%tolower(freeze) | "l"%in%tolower(freeze))  #luteal phase and ovulation
    {
      print("Freezing luteal layer")
      fix[c(7:8,14)]=TRUE 
    }
  }

  #if(!all(!fix)) warning("Fix seems buggy... crashed for ga")
  
  if(all(fix)) warning("all variables are fixed")
  
  
  if(shuffle)
  {
    data   = data[sample(1:nrow(data),nrow(data),replace=replace),]
    wallace = wallace[sample(1:nrow(wallace),nrow(wallace),replace=replace),]
  }

  if(hetero)
  {
    n1 = state0[2]
    n2 = state0[3]
    l  = state0[4]
    invg = state0[5]
    
    state0 = matrix(NA_integer_,nrow=Nsim,ncol=5)
    colnames(state0)=c("s","n1","n2","l","invg")
    state0[,"s"] = round(exp(rnorm(nrow(state0),12.65,.61))) 
    #mean(log(subset(wallace, age < .1)[,"s"])) = 12.65
    #sd(log(subset(wallace, age < .1)[,"s"])) = .61
    
    state0[,"n1"]=n1
    state0[,"n2"]=n2
    state0[,"l"]=l
    state0[,"invg"]=invg
    
  } else state0 = c(3e5,100,20,0,10)
  
  if(is.null(par0))
  {

    par0=rep(0,14)
    par0[1]=log(.0016)
    par0[3]=log(50)
    par0[4:5]=log(c(.1,.01))
    par0[6]=log(1e-5)
    par0[7]=log(0.01) #lE2
    par0[8]=log(1) #ovulation
    par0[9]=log(1) #k13
    par0[10]=log(1)
    par0[11]=log(1) #k23 #e2->fsh
    par0[12]=log(.1) #k25
    par0[13]=log(.08) #dhea
    par0[14]=log(.01) #adrenal p4
    par0[15]=log(.1) #kg
    par0[16]=log(1e-6) #n1 secretion of E2
    
    
    if(XMortality)
    {
      par0[6]=log(1.25e-3)
    }
  }
  if(XMortality)
  {
    if(is.null(gompertz)) gompertz=110*365.25
  }
  if(is.null(gompertz)) gompertz=0.089/365.25
  
  if(is.null(lb)) lb = par0-10
  if(is.null(ub)) ub = par0+10



  dstats = BinStats(data,cols= c("LBXAMH","LBXEST","LBXFSH","LBXPG4"),tVar="RIDAGEYR",
                    bins=dbins,logScale = TRUE,standardize=standardizeStats,refRange=c(20,40),
                    computeQ=TRUE)
  
  wstats = BinStats(wallace,cols=c("follicles"),tVar="age",bins=sbins,
                    computeQ=TRUE,logScale=TRUE,standardize=FALSE)

  Obj = function(par,ret="d",fixMe=fix)
  {
    p2 = par0
    p2[!fixMe]=par
    #print(p2)
    return(FitMarkovL1Obj(p2,data=data,wstats=wstats,dstats=dstats,w=w,fixedSeed=fixedSeed,
                          state0=state0,Nsim=Nsim,XMortality=XMortality,
                          sbins=sbins,dbins=dbins,matchFun=matchFun,gompertz=gompertz,
                          hardLutealCut=hardLutealCut,hardLuteal=hardLuteal,lutealFun=lutealFun,
                          lutealTarget=lutealTarget, standardizeStats=standardizeStats,
                          MatchMethod=MatchMethod,probs = mmprobs,ret=ret))
  }
  
  if(tolower(optimizer[1])=="debug")
  {
    p = par0[!fix]
    return(Obj(p) )
  } else if(optimizer[1] == "pw" | optimizer[1]=="piecewise")
  {
    #go front to back then back to front:
    #thawList = list(c(1,3:4,6),c(1:5),c(9:13,15:16),c(7:8,14),c(9:13,15:16),c(1:5),c(1,3:4,6))
    #back to front:
    #thawList = list(c(7:8,14),c(9:13,15:16),c(1:5),c(1,3:4,6))
    #front to back:
    #thawList = list(c(1,3:4,6),c(1:5),c(9:13,15:16),c(7:8,14))
    
    opts=NULL
    useGA=FALSE
    if(tolower(optimizer[2])=="ga" | tolower(optimizer[2])=="ge" | tolower(optimizer[2])=="g")
    {
      library(GA)
      useGA=TRUE
    } else #nloptr
    {
      opts = list(algorithm = optimizer[2],xtol_rel = 1e-6,maxeval = maxeval,print_level=3)
      if(length(optimizer)>2)
      {
        opts = list( algorithm = optimizer[2],maxeval = maxeval[1],xtol_rel = 1e-6,
                     local_opts = list(algorithm = optimizer[3],xtol_rel = 1e-6,maxeval = maxeval[2]) ) 
      }
      
    }
    
    if(mc.cores==1) mc.cores=FALSE #no parallel (not sure if ga does this automatically but I am so whatever)
    

    par = par0
    op = list()
    lpar = list()
    for (jj in 1:length(thawList))
    {
      print(sprintf("iter %.0f/%.0f",jj,length(thawList)))
      thawMe = thawList[[jj]]
      fixMe  = !thawMe
      if(useGA)
      {
        p = par0[thawMe]
        suggestions=matrix(p,nrow=1,ncol=length(p))
        
        
        op[[jj]] = ga(
          type = "real-valued",
          fitness = function(theta) {
            -Obj(theta,ret="d",fixMe=fixMe)   # GA maximizes, so negate your loss/KL objective
          },
          lower = lb[thawMe],
          upper = ub[thawMe],
          popSize = popSize, #major burden
          maxiter = maxeval, 
          run = run, #max run without improvement before stop
          seed = 1,
          suggestions=suggestions,
          parallel=mc.cores, #luck favours the bold
          keepBest = keepBest,
          monitor=T #spammy for large maxiter
        )
        
        par[thawMe] = op[[jj]]@solution[1,]
      } else
      {
        op[[jj]] = nloptr::nloptr(
          x0 = par[thawList[[jj]]],
          eval_f = Obj,
          lb=lb[thawList[[jj]]],ub=ub[thawList[[jj]]],
          ret="d",
          fixMe=fixMe,
          opts=opts
        )
        par[thawList[[jj]]] = op[[jj]]$solution
      }

      lpar[[jj]] = par
    }
    op[["lpar"]] = lpar
    
    par = exp(par)
  }
  else if(tolower(optimizer[1])=="rand"|tolower(optimizer[1])=="random")
  {
    #random search for parameters
    
    Npar= length(par0)
    op = matrix(NA,nrow=maxeval,ncol=Npar+4+8)
    colnames(op)=c(sprintf("par%02d",1:Npar),"ds","dd","dl","dm",
                   "amh","amhmin","e2","e2min","fsh","fshmin","p4","p4min")
    for (j in 1:Npar)
    {
      if(fix[j])
      {
        op[,j]=par0[j]
      } else
      {
        if(randType=="nrv") op[,j] = p[j]+rnorm(nrow(op),0,5) #gauss centered at initial guess
        else op[,j] = runif(nrow(op),lb[j],ub[j]) #uniform
        op[1,j] = par0[j] #for reference
      }

    }

    #now we reset fix since we're done with it
    fix = rep(T,length(par0))
    
    if(mc.cores>1)
    {
      cl = makeCluster(mc.cores, type = "PSOCK")
      on.exit({
        try(stopCluster(cl), silent = TRUE)
      }, add = TRUE)
      
      clusterExport(
        cl,
        varlist = c("KLByAge","DiscreteKL","Obj","state0","MarkovL","Nsim","survfit","Surv",
                    "UnwrapMarkovL","BinStats","tryCatch","FitMarkovL1Obj","par0","fix",
                    "gReferenceSurvivalCurve",
                    "MatchQuantiles","MatchMedians","standardizeStats"),
        envir = environment()
      )

        out <- parApply(cl, op[,1:Npar], MARGIN = 1, FUN = Obj,
                        ret="all")
        op[,"ds"]    =out[1,]
        op[,"dd"]    =out[2,]
        op[,"dl"]    =out[3,]
        op[,"dm"]    =out[4,]
        op[,"amh"]   =out[5,]
        op[,"amhmin"]=out[6,]
        op[,"e2"]    =out[7,]
        op[,"e2min"] =out[8,]
        op[,"fsh"]   =out[9,]
        op[,"fshmin"]=out[10,]
        op[,"p4"]    =out[11,]
        op[,"p4min"] =out[12,]
        
        
        sc = w[1]*op[,"ds"]+w[2]*op[,"dd"]+w[3]*op[,"dl"]+w[4]*op[,"dm"]
        sc[is.na(sc)]=1e20
        bestInd = which.min(sc)
        par = exp(op[bestInd,1:Npar])
      
      stopCluster(cl)
    } else
    {
      out = apply(op[,1:Npar], MARGIN=1, FUN=Obj,ret="allpar")

      op[,"ds"]    =out[1,]
      op[,"dd"]    =out[2,]
      op[,"dl"]    =out[3,]
      op[,"dm"]    =out[4,]
      op[,"amh"]   =out[5,]
      op[,"amhmin"]=out[6,]
      op[,"e2"]    =out[7,]
      op[,"e2min"] =out[8,]
      op[,"fsh"]   =out[9,]
      op[,"fshmin"]=out[10,]
      op[,"p4"]    =out[11,]
      op[,"p4min"] =out[12,]
      

      sc = w[1]*op[,"ds"]+w[2]*op[,"dd"]+w[3]*op[,"dl"]+w[4]*op[,"dm"]
      sc[is.na(sc)]=1e20
      bestInd = which.min(sc)
      par = exp(op[bestInd,1:Npar])
    }
     
  } else if(tolower(optimizer[1])=="deoptim" | tolower(optimizer[1])=="de")
  {
    library(DEoptim)

    p = par0[!fix]

    initpop = matrix(
      rnorm(popSize*length(p),
            mean = rep(p, each = popSize),
            sd = 1),
      nrow = popSize,
      ncol = length(p)
    )
    
    if(mc.cores==1)
    {
      op = DEoptim(
        fn=Obj,
        lower = lb[!fix],
        upper = ub[!fix],
        control = DEoptim.control(
          NP = popSize,
          itermax = maxeval,
          initialpop = initpop,
          storepopfrom = 1 #store info
        )
      )
    }
    else
    {
      #cl = makeCluster(mc.cores, type = "PSOCK")
      cl = makeCluster(mc.cores, type = "PSOCK")
      on.exit({
        try(stopCluster(cl), silent = TRUE)
      }, add = TRUE)
      
      # IMPORTANT: ensure cluster is visible in current environment explicitly
      assign("cl", cl, envir = environment())
      
      clusterExport(
        cl, #,"Obj"
        varlist = c("KLByAge","DiscreteKL","state0","MarkovL","Nsim","survfit","Surv",
                    "UnwrapMarkovL","BinStats","tryCatch","FitMarkovL1Obj","par0","fix",
                    "gReferenceSurvivalCurve",
                    "MatchQuantiles","MatchMedians","standardizeStats"),
        envir = environment()
      )
      
      setDefaultCluster(cl) #idk seems to have fixed it (???) #nope

      ctrl = DEoptim.control(
        NP = popSize,
        itermax = maxeval,
        initialpop = initpop,
        storepopfrom = 1, #store info
        #parallelType=1 #crashes
        #parallelType=2 #only uses 1 core!
        parallelType = "parallel",
        cluster = cl
      )
      
      op = DEoptim(
        fn = Obj,
        lower = lb[!fix],
        upper = ub[!fix],
        control = ctrl
      )
      print("done")
      #stopCluster(cl) #already have on.exit
    }

    
    par=exp(par0)
    par[!fix] = exp(op$optim$bestmem)
  } else if(tolower(optimizer[1])=="pso" | tolower(optimizer[1])=="ps")
  {
    warning("pso unvalidated")
    library(pso)
    
    fit <- psoptim(
      par = par0[!fix],
      fn = Obj,
      lower = lb[!fix],
      upper = ub[!fix]
    )
    
    suggestions=matrix(p,nrow=1,ncol=length(p))
    
    if(mc.cores==1) mc.cores=FALSE #no parallel (not sure if ga does this automatically but I am so whatever)
    
    op = DEoptim(
      objective = function(theta) {
        -Obj(theta,ret="d",fixMe=fix)   # GA maximizes, so negate your loss/KL objective
      },
      lower = lb[!fix],
      upper = ub[!fix],
      control = DEoptim.control(
        NP = popSize,
        itermax = maxeval,
        storepopfrom = 1 #store info
      )
    )
    
    par=exp(par0)
    par[!fix] = exp(op@solution[1,])
  }
  else if(tolower(optimizer[1])=="ga" | tolower(optimizer[1])=="ge" | tolower(optimizer[1])=="g")
  {
    library(GA)
    p = par0[!fix]
    
    
    suggestions=matrix(p,nrow=1,ncol=length(p))
    
    if(mc.cores==1) mc.cores=FALSE #no parallel (not sure if ga does this automatically but I am so whatever)
    
    op <- ga(
      type = "real-valued",
      fitness = function(theta) {
        -Obj(theta,ret="d",fixMe=fix)   # GA maximizes, so negate your loss/KL objective
      },
      lower = lb[!fix],
      upper = ub[!fix],
      popSize = popSize, #major burden
      maxiter = maxeval, 
      run = run, #max run without improvement before stop
      seed = 1,
      suggestions=suggestions,
      parallel=mc.cores, #luck favours the bold
      keepBest = keepBest,
      monitor=T #spammy for large maxiter
    )

    par=exp(par0)
    par[!fix] = exp(op@solution[1,])
  } else
  {
    #NLOPT_GN_MLSL_LDS + neldermead #gets stuck
    #NLOPT_GN_ISRES  #works gets good solution
    #NLOPT_GN_ESCH   #works gets good solution
    #NLOPT_GN_DIRECT #works gets good solution
    #NLOPT_GN_DIRECT + neldermead #works but not that much better than just GN_direct
    #NLOPT_LN_COBYLA #gets stuck in a poor fit
    #NLOPT_LN_PRAXIS #gets stuck in a poor fit
    #NLOPT_LN_NELDERMEAD #gets stuck, but relatively good vs other LN
    opts = list(algorithm = optimizer,xtol_rel = 1e-6,maxeval = maxeval,print_level=3) 
    if(length(optimizer)>1)
    {
      opts = list( algorithm = optimizer[1],maxeval = maxeval[1],xtol_rel = 1e-6,
                  local_opts = list(algorithm = optimizer[2],xtol_rel = 1e-6,maxeval = maxeval[2]) ) 
    }
    op = nloptr::nloptr(
      x0 = par0[!fix],
      eval_f = Obj,
      lb=lb[!fix],ub=ub[!fix],
      ret="d",
      fixMe=fix,
      opts=opts
    )
    
    #can also try full optimizer then local
    #print(op)
    
    
    par=exp(par0)
    par[!fix] = exp(op$solution)
  }

  #print(par0)
  #print(fix)
  #print(par)
  obj = Obj(log(par),ret="everything",fixMe=rep(F,length(par)))
  
  msim=obj[["msim"]]
  mdf=obj[["mdf"]]
  


  g = list()
  if(addPlots)
  {
    g[["s"]]=ggplot(mdf,aes(x=age,y=s))+
      #stat_summary(col='blue')+
      geom_line(aes(group=id),col='blue')+
      geom_point(data=wallace,aes(x=age,y=follicles),size=1)+
      scale_y_log10()+annotation_logticks(sides='l')
   
    logi = mdf[,"age"] > 20 
    logi[is.na(logi)]=F
    g[["amh"]]=ggplot(mdf[logi,],aes(x=age,y=amh))+
      #stat_summary(col='blue')+
      #geom_point(col='blue')+
      geom_line(aes(group=id),col='blue')+
      geom_point(data=data,aes(x=RIDAGEYR,y=LBXAMH),size=1)+
      scale_y_log10()+annotation_logticks(sides='l')
    
    
    g[["fsh"]]=ggplot(mdf[logi,],aes(x=age,y=fsh))+
      #stat_summary(col='blue')+
      geom_point(col='blue')+
      geom_point(data=data,aes(x=RIDAGEYR,y=LBXFSH),size=1)+
      scale_y_log10()+annotation_logticks(sides='l')
    
    
    
    g[["e2"]]=ggplot(mdf[logi,],aes(x=age,y=e2))+
      #stat_summary(col='blue')+
      geom_point(col='blue')+
      geom_point(data=data,aes(x=RIDAGEYR,y=LBXEST),size=1)+
      scale_y_log10()+annotation_logticks(sides='l')
    
    g[["p4"]]=ggplot(mdf[logi,],aes(x=age,y=p4))+
      #stat_summary(col='blue')+
      geom_point(col='blue')+
      geom_point(data=data,aes(x=RIDAGEYR,y=LBXPG4),size=1)+
      scale_y_log10()+annotation_logticks(sides='l')
    
    g[["l"]]=ggplot(data.frame(x=msim$cells[,"l",][msim[["age"]]/365.25 > 20 & msim[["age"]]/365.25 < 40]),
                    aes(x=x))+
      geom_histogram(aes(y = after_stat(count / sum(count))), bins = 30)+
      geom_hline(yintercept=12/28,lty=2)+
      geom_hline(yintercept=1/28,lty=3)+
      labs(y="Luteal eggs")
    
    sf = survfit(Surv(msim$event[,1]/365.25)~1)
    g[["tm"]]=ggplot(data.frame(t=sf$time,s=sf$surv,lower=sf$lower,upper=sf$upper),aes(x=t,y=s,ymin=upper,ymax=upper))+
      #geom_vline(xintercept=50,lty=2)+
      #geom_vline(xintercept=45,lty=3)+
      #geom_vline(xintercept=55,lty=3)+
      geom_line(colour='blue')+
      geom_line(aes(y=lower),lty=2,colour='blue')+
      geom_line(aes(y=upper),lty=2,colour='blue')+
      geom_ribbon(colour=NA,alpha=.2,colour='blue')+
      geom_line(data=gReferenceSurvivalCurve,aes(x=t,y=s),inherit.aes=F)
    
  }
  
  return(list(par=par,mdf=mdf,msim=msim,op=op,g=g,obj=obj,fix=fix,par0=par0,w=w,mmprobs=mmprobs))
}

MarkovL = function(N=1000, #number of individuals
                   state0=c(3e5,0,0,1,0.1), #initial state #vector of states or matrix of N x states
                   p=c(0.0016,.01), 
                   k=c(100),
                   r=c(0.012,.01), 
                   h=c(1e-5,0.089/365), #Gompertz hazard for state0
                   k23=1,k25=1,k27=10, #pituitary binding #k27 is big for backwards compatibility
                   k13=1,k14=1, #hypothalamus binding
                   n1e2=0, #how much E2 the n1 cells make
                   lE2=1, #how much E2 luteal phase makes
                   bg=2,kg=.1,mu=1/20,
                   hill=2, #hill coefficient (n)
                   fsh0=k23,
                   dhea=.1, #from dhea #should be ~30% of max
                   adrenalp4=.1, #from adrenal
                   ovulation=.18, #E2 threshold for ovulation
                   XMortality=FALSE, #removal driven by gompertz or X
                   lIQR = 1, #days
                   lt50 = 13, #days
                   t0=0, #where you start from
                   twindow=c(0,365.25*80), #window to use for conversion to uniform sampling data
                   dt0=28, #timesteps to use for conversion to uniform sampling (to look like wave data); doesn't affect base sim #needs to be pretty small
                   innerMultiplier=28, #runs inner loop for dt of step size dt/innerMultiplier -> these data are not saved (except survival)
                   lutealFun = "flat" #logistic or flat
)
{
  #to do:
    #add option to skip output from first few years of measurements (twindow might already do that)
  
  #uses discrete sampling
  #assumes no intermediate events between time points dt
  #so dt should be small!
  # only saves a portion of the data
  
  #structure:
  #one-way markov
  #each cell type can transition to death or the next stage
  #each cell secretes hormones according to hpar
  
  #kij is carrying capacity for xj as it affects xj, xi=Hill(xj/kij)
  
  #hormones:
    #x1: GnRH
    #x2: FSH
    #x3: e2
    #x4: p4
    #x5: inhibin a
    #x6: amh
    #x7: inhibin b #defaults to doing nothing for backwards compatibility
  
  
   
  if(lutealFun=="uniform" | lutealFun=="flat")
  {
    LutealFun = function(t)
    {
      return(rep(1,length(t)))
    }
  } else
  {
    print("logistic luteal fun")
    LutealFun = function(t) 
    {
      #good for P4, ok for E2
      #logistic equation with Gompertz removal, see luteal_phase_dynamics.Rmd
      #dn/dt = p*n*(1-n/k)-r*exp(b*t)*n
      return(exp(3+0.59*t-2*(exp(0.13*t)-1)-3.7))
    }
  }

  
  
  #check states make sense
  matrixStart = F
  if(!is.null(dim(state0)))
  {
    matrixStart=T
    state0 = as.matrix(state0) #in case was supplied as dataframe
    Nst = ncol(state0)
  } else Nst = length(state0)
  if(length(t0) != 1 & length(t0) != N) stop("t0 must be length 1 or N")
  if(length(t0)==1) t0 = rep(t0,N)
  
  if(Nst!=5) stop("initial state should be length 5 (e.g. dormant follicles, primary, secreting, luteal and inverse gonadotroph population)")
  
  times = seq(twindow[1],twindow[2],by=dt0)
  waveAge = array(NA,dim=c(N,length(times))) #age at each sampling wave 
  waveAge[,1] = times[1]+t0
  cdata = array(NA_integer_,dim=c(N,Nst+1,length(times))) 
  colnames(cdata)=c("s","n1","n2","l","invg","dead")
  #print(dim(cdata))
  #print(dim(state0))
  #initialize
  if(matrixStart) cdata[,-(Nst+1),1] = state0
  else for (j in 1:length(state0)) cdata[,j,1] = state0[j]
  cdata[,"dead",1]=0
  
  #hormones
  hdata = array(NA_integer_,dim=c(N,7,length(times))) 
  colnames(hdata)=c("gnrh","fsh","e2","p4","inha","amh","inhb")
  
  hdata[,"p4",1]     = cdata[,"l",1]
  hdata[,"inha",1]   = cdata[,"l",1]
  hdata[,"fsh",1]    = fsh0
  hdata[,"e2",1]     = cdata[,"n2",1]*hdata[,"fsh",1] + dhea
  hdata[,"gnrh",1]   = 1/(1+hdata[,"e2",1]/k13)/(1+hdata[,"p4",1]/k14)
  hdata[,"amh",1]    = cdata[,"n1",1]
  hdata[,"inhb",1]   = cdata[,"n1",1]

  #time to event
  lastEvent = matrix(0,nrow=N,ncol=1)
  colnames(lastEvent) = c("l")
  #eventCount = matrix(0,nrow=N,ncol=1)
  #colnames(eventCount) = c("l")
  
  lGompertz = log(log(4)/log(4/3))/lIQR
  lHazard   = lGompertz*log(2)/(exp(lt50*lGompertz)-1)
  
  for (kk in 2:length(times))
  {
    #print(kk)
    #print(sum(is.na(cdata[,,kk-1])))
    waveAge[,kk] = times[kk]+t0
    
    #forward carry
    cdata[,,kk] = cdata[,,kk-1]
    hdata[,,kk] = hdata[,,kk-1]
    
    #note: multi-events not allowed
    if(innerMultiplier >= 1) #changed to >= not 100% sure this is right
    {
      currentWave  = cdata[,,kk]
      previousWave = currentWave
      currentHormones  = hdata[,,kk]
      previousHormones = currentHormones
      #print(currentWave) #debug
      dt = (times[kk]-times[kk-1])/innerMultiplier
      for (i in 1:innerMultiplier)
      {
        tprev = times[kk-1]+t0+dt*(i-1)
        tcur = tprev+dt
        tl = tcur-lastEvent[,"l"]
        
        #sync with previous wave
        previousWave = currentWave
        previousHormones = currentHormones
        
        
        
        #update hormones
        #progesterone
        currentHormones[,"p4"]  = currentWave[,"l"]*LutealFun(tl)+adrenalp4
        #inhibin A
        currentHormones[,"inha"]  = currentWave[,"l"]
        #fsh x2
        #to do: verify this math
        warning("fsh math wrong, needs to consider n")
        smalln2 = currentWave[,"n2"] < .1
        currentHormones[,"fsh"]  = k23/2/currentWave[,"n2"]*
          (-(1+dhea)+sqrt((1+dhea)^2+4*currentWave[,"n2"]/k23/currentWave[,"invg"]/(1+currentHormones[,"inha"]/k25)))
        currentHormones[smalln2,"fsh"] = 1/currentWave[smalln2,"invg"]/(1+dhea)/(1+currentHormones[smalln2,"inha"]/k25)
        #E2 x3
        currentHormones[,"e2"]   = currentWave[,"n2"]*currentHormones[,"fsh"] + dhea+lE2*LutealFun(tl)*currentWave[,"l"]+n1e2*currentWave[,"n1"]*currentHormones[,"fsh"]
        #GnRH x1
        currentHormones[,"gnrh"] = 1/(1+currentHormones[,"e2"]/k13)/(1+currentHormones[,"p4"]/k14)
        #amh
        currentHormones[,"amh"]  = currentWave[,"n1"]
        #amh
        currentHormones[,"inhb"] = currentWave[,"n1"] #scale doesn't matter
        
        #print(currentWave)
        
        #########0 state deaths, S########
        #ds  = -p1/(1+(x4/k)^hill)*s-r(t)*s
        #new - check for deaths in 0 state
        if(XMortality) #r(t)= h[1]/kappa*X=h[1]/2*t/(h[2]-t) #kappa=.5, h[2]~=110 years = 110*365.25 days, h[1]~9e-4
        {
          X = (tcur/(h[2]-tcur)/2)
          X[X < 0] = 1e3 #in case tcut > h[2]
          pr = 1.0-exp(-h[1]*X*dt) #1-S #approximate integral but should be nearly exact; bigger error is from steady-state X
        }else #r(t)=h[1]*exp(h[2]*t)
        {
            pr = 1.0-exp(-h[1]/h[2]*exp(h[2]*tcur)*(1-exp(-h[2]*dt))) #1-S
        }
        pr = pmax(0,pmin(1,pr))
        currentWave[,"s"] = currentWave[,"s"]-rbinom(previousWave[,"s"],size=pmax(0,previousWave[,"s"]),prob=pr) 
        
        
        #######N1 state transitions############
        # dn1 =  p1/(1+(x4/k)^hill)*s-r1*n1-p2*x2*n1
        #check for deaths in N1 state
        pr = 1.0-exp(-r[1]*dt) #1-S
        pr = pmax(0,pmin(1,pr))
        deaths = rbinom(previousWave[,"n1"],size=pmax(0,previousWave[,"n1"]),prob=pr)
        
        #check for transitions from S->N1
        #p1/(1+(x4/k)^hill)*s
        pr = 1.0-exp(-p[1]/(1+(previousHormones[,"amh"]/k[1])^hill)*dt) #1-S
        pr = pmax(0,pmin(1,pr))
        #print(S)
        
        
        transitions = rbinom(previousWave[,"s"],size=pmax(0,previousWave[,"s"]),prob=pr)
        
        currentWave[,"s"]       = pmax(0, currentWave[,"s"] - transitions)
        currentWave[,"n1"]      = pmax(0, currentWave[,"n1"] + transitions - deaths)
        currentWave[,"dead"]    = currentWave[,"dead"] + deaths
        
        #check for negatives
        currentWave[currentWave[,"s"] < 0,"s"] = 0
        currentWave[currentWave[,"n1"] < 0,"n1"] = 0
        
        ########N2 state transitions#############
        #dn2 = p2*x2*n1-r2*n2  
        pr = 1.0-exp(-r[2]*dt) #1-S
        pr = pmax(0,pmin(1,pr))
        deaths = rbinom(previousWave[,"n2"],size=pmax(0,previousWave[,"n2"]),prob=pr)
        
        #check for transitions from N1->N2
        #p2*x2*n1
        pr = 1.0-exp(-p[2]*previousHormones[,"fsh"]*dt) #1-S
        pr = pmax(0,pmin(1,pr))
        #print(S)
        
        
        transitions = rbinom(previousWave[,"n1"],size=pmax(0,previousWave[,"n1"]),prob=pr)
        
        currentWave[,"n1"]      = pmax(0, currentWave[,"n1"] - transitions)
        currentWave[,"n2"]      = pmax(0, currentWave[,"n2"] + transitions - deaths)
        currentWave[,"dead"]    = currentWave[,"dead"] + deaths
        
        #check for negatives
        currentWave[currentWave[,"n1"] < 0,"n1"] = 0
        currentWave[currentWave[,"n2"] < 0,"n2"] = 0
        
        ########luteal phase transitions#############
        #dl =
        pr = 1.0-exp(-lHazard/lGompertz*exp(lGompertz*(tl))*(1-exp(-lGompertz*dt))) #1-S
        pr = pmax(0,pmin(1,pr))
        deaths = rbinom(previousWave[,"l"],size=pmax(0L,previousWave[,"l"]),prob=pr)
        
        #check for transitions from N2->L
        #p2*x2*n1
        pr = 1.0-exp(-dt/(1+(ovulation/previousHormones[,"e2"])^5)) #1-S
        pr = pmax(0,pmin(1,pr))
        #print(S)
        
        
        transitions = rbinom(previousWave[,"n2"],size=pmax(0L,previousWave[,"n2"]),prob=pr)
        transLogi = transitions > 0.1
        
        currentWave[,"n2"]      = pmax(0, currentWave[,"n2"] - transitions)
        currentWave[,"l"]      = pmax(0, currentWave[,"l"] + transitions - deaths)
        currentWave[,"dead"]    = currentWave[,"dead"] + deaths
      
        #eventCount[,"l"] = eventCount[,"l"]+ transitions
        
        #kill all n2 when luteal phase starts?
        currentWave[transLogi,"n2"] = 0 #yes
        
        #save luteal timing
        lastEvent[transLogi,"l"] = tcur[transLogi]
        
        #check for negatives
        currentWave[currentWave[,"n2"] < 0,"n2"] = 0
        currentWave[currentWave[,"l"] < 0,"l"] = 0
        
        ############## gonadotrope size update #############
        #dg = mu*g*(bg*x1*(1-g/kg)-1)
        #u = invg
        #u(t) = u(t0)*exp(-(p-r)*dt)+p/k*(1-exp(-(p-r)*dt))/(p-r)
        #p=mu*b_g*x1 
        #mu = r
        #k = k_g
        #print(currentHormones[,"gnrh"])
        smalla = abs(dt*bg*currentHormones[,"gnrh"]-1) < 1e-3
        currentWave[,"invg"] = previousWave[,"invg"]*exp(-mu*(bg*currentHormones[,"gnrh"]-1)*dt)+
          bg*currentHormones[,"gnrh"]/(kg*(bg*currentHormones[,"gnrh"]-1))*
          (1-exp(-mu*(bg*currentHormones[,"gnrh"]-1)*dt))
        currentWave[smalla,"invg"] = previousWave[smalla,"invg"]*(1-mu*(bg*currentHormones[smalla,"gnrh"]-1)*dt)+
          mu*bg*currentHormones[smalla,"gnrh"]/kg*dt
        
      }
    }
    
    cdata[,,kk] = currentWave
    hdata[,,kk] = currentHormones
  }
  
  
  
  l = list()
  
  l[["cells"]]    = cdata
  l[["h"]]        = hdata
  l[["age"]]      = waveAge
  l[["event"]]     = lastEvent
  #l[["count"]]     = eventCount
  return(l)
}


UnwrapMarkovL = function(sim,cells=c("s","n1","n2","l","invg"),hormones=c("e2","fsh","amh","p4","inha","gnrh"),events="l")
{
  #converts to dataframe
  mdf = list()
  mdf = data.frame(age=c(sim$age),id=c(outer(1:nrow(sim$age),rep(1,ncol(sim$age)))))
  if(length(cells)>0)
  {
    for (j in 1:length(cells)) mdf[,cells[j]] = c(sim$cells[,cells[j],])
  }
  if(length(hormones)>0)
  {
    for (j in 1:length(hormones)) mdf[,hormones[j]] = c(sim$h[,hormones[j],])
  }
  if(length(events)>0)
  {
    for (j in 1:length(events)) mdf[,sprintf("t%s",events[j])] = c(outer(sim$event[,events[j]],rep(1,ncol(sim$age))))
  }
  return(mdf)
}

BinStats = function(df,
                    cols, #columns to bin
                    tVar="age", #time variable to create strata
                    bins=seq(20,70,by=10),
                    computeC=TRUE,
                    computeQ=FALSE,
                    meanFun=mean,
                    logScale=TRUE,
                    standardize=FALSE,
                    refRange=c(20,40)
)
{
  if(logScale)
  {
    for (j in 1:length(cols)) df[,cols[j]] = log(df[,cols[j]])
  }
  if(standardize)
  {
    for (j in 1:length(cols)) 
    {
      logi = df[,tVar]>=refRange[1] & df[,tVar] <= refRange[2]
      
      df[,cols[j]] = (df[,cols[j]]-mean(df[logi,cols[j]],na.rm=T))/sd(df[logi,cols[j]],na.rm=T)
    }
  }
  ageCut = cut(df[,tVar],bins,include.lowest=TRUE)
  mu = list()
  C  = list()
  Q  = list()
  aveAge = data.frame(aggregate(df[,tVar],by=list(ageCut),meanFun,na.rm=T,drop=F))
  colnames(aveAge)=c("ageCut","age")
  aveAge[,"n"]=NA_real_
  for(i in 1:length(levels(ageCut)))
  {
    logi = ageCut==levels(ageCut)[i]
    temp = df[logi,cols,drop=F]
    #drop any variables with insufficient data? not sure... maybe do this later to deal with AMH
    aveAge[i,"n"] = sum(!is.na(temp))
    mu[[i]] = apply(temp,2,meanFun,na.rm=T)
    if(computeC) C[[i]]=cov(temp,use='pairwise.complete')
    if(computeQ)
    {
      Q[[i]] = solve( C[[i]] )
    }
  }
  
  return(list(mu=mu,C=C,Q=Q,aveAge=aveAge))
}

GaussKL1D = function(mu,sigma2,mu_target,sigma2_target)
{
  d =  0.5*( (sigma2_target/sigma2)+(mu-mu_target)*(mu-mu_target)/sigma2-1+log(sigma2/sigma2_target) )
  return(d)
}

KLByAge = function(mu,Q,mu_target,sigma_target,w=rep(1,length(mu_target)))
{
  #excludeNA - to do (I think you need C -> Q to do this)
  #should be lists of different times
  #target = 0 
  #test   = 1
    #notation (wiki): D(target || proposed)
  #D = 0.5*( trace(Q1%*%sigma0)+(mu1-mu0)%*%Q1%*%(mu1-mu0)-k+log(det(sigma1)/det(sigma0)) )
    #log(det(sigma1))=-log(det(Q1))
    #D = 0.5*( trace(Q1%*%sigma0)+(mu1-mu0)%*%Q1%*%(mu1-mu0)-k-log(det(Q1))-log(det(sigma0)) )
  
  d = 0
  k = length(mu[[1]])
  for (i in 1:length(mu))
  {
    log_det = determinant(Q[[i]],logarithm = TRUE)
    log_det_target = determinant(sigma_target[[i]],logarithm = TRUE)
    d = d+w[i]*0.5*( sum(diag(Q[[i]]%*%sigma_target[[i]]))+t(mu[[i]]-mu_target[[i]])%*%Q[[i]]%*%(mu[[i]]-mu_target[[i]])-k-
                       log_det$sign*log_det$modulus-log_det_target$sign*log_det_target$modulus)
    
  }
  
  return(c(d))
}

DiscreteKL = function(proposed,target,na.rm=T,epsilon=1e-8)
{    
  #notation (wiki): D(target || proposed)
  if(na.rm)
  {
    logi = !is.na(target)
    target = target[logi]
    proposed = proposed[logi]
  }
  #drop zeros
  logi = target > epsilon
  target = target[logi]
  proposed = proposed[logi]
  d = 0
  d = sum( target*(log(target)-log(proposed)) )
  
  return(d)
}

#LMByAge = function(mu,mu_target,w=rep(1,length(mu_target)))
#{
#  m = lm(mu_target~mu,weights=w)
#  
#  return(m)
#}

Softplus = function(x)
{
  ifelse(x > 0, x + log1p(exp(-x)), log1p(exp(x)))
}

ComputeWeights = function(muz,
                          sdz,
                          gridSize=10 #for quadrature
)
{
  w = matrix(NA,nrow=length(muz),gridSize) #weights
  n = w #nodes
  for (i in 1:nrow(w))
  {
    gq = gauss.quad.prob(gridSize,"normal",mu=muz[i],sigma=sdz[i])
    w[i,] = gq$weights
    n[i,] = gq$nodes
  }
  
  return(list(w=w,n=n))
}



ELogLikSNG = function(
                      amh,
                      lns,#follicle trajectories
                      Ezamh, #per amh 
                      Ezamhstd, 
                      Ezlns, #per lns
                      Ezlnsstd, 
                      Eamh, #for amh
                      Eamhstd, #for amh
                      Elns, #for lns
                      Elnsstd, #for lns
                      sdamh,
                      sdlns,
                      zmu0=NULL,
                      zstd0=NULL,
                      na.rm=F
                      
)
{
  #expected log-likelihood objective function
  #z = log(s) #definition
  
  stop("to do")
  
  if(is.null(EEzEz0cov)) EEzcov = EstimateNoiseZCon.LG(A=A,Sigma=Sigma,SigmaZ=SigmaZ)
  
  if(is.null(zmu0))
  {
    zmu0 = mean(Ez,na.rm=na.rm)
  }
  if(is.null(zstd0))
  {
    zstd0 = sqrt( mean(Ezstd,na.rm=na.rm)^2+sd(Ez,na.rm=na.rm)^2 ) #I think so...
  }
  

  #prior penalties
  #l = -0.5*sum( Ezstd^2+Ez^2+zmu^2+zstd0^2-2*Ez*zmu0, na.rm=na.rm)/zstd0^2
  llns = -0.5*sum( Ezlnsstd^2+Ezlns^2+zmu^2+zstd0^2-2*Ezlns*zmu0, na.rm=na.rm)/zstd0^2 #do I really need this one?
  lamh = -0.5*sum( Ezamhstd^2+Ezamh^2+zmu^2+zstd0^2-2*Ezamh*zmu0, na.rm=na.rm)/zstd0^2
  
  #log(s) term
  #l = l-0.5*sum(Elnsstd^2+Elns^2+lns^2-2*Elns*lns, na.rm=na.rm)/sdlns^2
  llns = llns-0.5*(Elnsstd^2+Elns^2+lns^2-2*Elns*lns)/sdlns^2
  
  #amh term
  #l = l-0.5*sum(Eamhstd^2+Eamh^2+amh^2-2*Eamh*amh, na.rm=na.rm)/sdamh^2
  lamh = lamh-0.5*(Eamhstd^2+Eamh^2+amh^2-2*Eamh*amh)/sdamh^2
  
  return(list(llns,lamh))
}

ELNSNGLogLikGrad.gpt <- function(par,
                             lns,
                             lnamh,
                             indlns,
                             indamh,
                             t,
                             tnodup,
                             dupinds,
                             state0 = c(lns = NA, lnn = log(100)),
                             gq,
                             sdamh,
                             sdlns,
                             mus0,
                             stds0,
                             wlns = NULL,
                             wlnamh = NULL,
                             computeGrad = TRUE,
                             ode_extra = list()) {
  
  if (length(par) < 8L) {
    stop("par must have length at least 8.")
  }
  
  grad_names <- c(
    "dsp", "dsk", "dsr", "dsh", "dsa", "dshill",
    "dnp", "dnk", "dnr", "dnh", "dna", "dnhill"
  )
  
  for (nm in grad_names) {
    if (!nm %in% names(state0)) {
      state0[nm] <- 0
    }
  }
  
  K <- length(gq[["nodes"]])
  state_names <- names(state0)
  sim_names <- c(state_names, "lnamh")
  
  simArray <- array(
    NA_real_,
    dim = c(K, length(t), length(sim_names)),
    dimnames = list(NULL, NULL, sim_names)
  )
  
  for (kk in seq_len(K)) {
    
    state <- state0
    state["lns"] <- mus0 + stds0 * gq[["nodes"]][kk]
    
    out <- matrix(
      rep(state, each = length(tnodup)),
      nrow = length(tnodup),
      ncol = length(state),
      dimnames = list(NULL, state_names)
    )
    
    ode_args <- c(
      list(
        y = state,
        times = tnodup,
        func = LNSNGWGrad,
        parms = exp(par[1:6])
      ),
      ode_extra
    )
    
    out0 <- tryCatch(
      do.call(deSolve::ode, ode_args),
      error = function(e) NULL
    )
    
    if (is.null(out0)) {
      warning("ODE failure.")
      
      if (computeGrad) {
        return(list(
          objective = 1e20,
          gradient = rep(0, length(par)),
          failed = TRUE
        ))
      } else {
        return(list(
          llns = matrix(-Inf, nrow = length(lns), ncol = K),
          llamh = matrix(-Inf, nrow = length(lnamh), ncol = K),
          sim = simArray,
          failed = TRUE
        ))
      }
    }
    
    out0 <- as.matrix(out0)
    
    if (!all(state_names %in% colnames(out0))) {
      warning("ODE output is missing one or more state variables.")
      
      if (computeGrad) {
        return(list(
          objective = 1e20,
          gradient = rep(0, length(par)),
          failed = TRUE
        ))
      } else {
        return(list(
          llns = matrix(-Inf, nrow = length(lns), ncol = K),
          llamh = matrix(-Inf, nrow = length(lnamh), ncol = K),
          sim = simArray,
          failed = TRUE
        ))
      }
    }
    
    if ("time" %in% colnames(out0)) {
      time_idx <- match(out0[, "time"], tnodup)
    } else {
      time_idx <- seq_len(nrow(out0))
    }
    
    for (nm in state_names) {
      ok <- !is.na(time_idx) & !is.na(out0[, nm])
      out[time_idx[ok], nm] <- out0[ok, nm]
    }
    
    for (nm in state_names) {
      simArray[kk, , nm] <- out[dupinds, nm]
    }
    
    eta <- out[dupinds, "lnn"] + par[7]
    b <- par[8]
    
    m <- pmax(eta, b)
    
    simArray[kk, , "lnamh"] <-
      m + log(exp(eta - m) + exp(b - m))
  }
  
  llns <- matrix(NA_real_, nrow = length(lns), ncol = K)
  llamh <- matrix(NA_real_, nrow = length(lnamh), ncol = K)
  
  for (jj in seq_len(K)) {
    
    if (length(lns) > 0L) {
      llns[, jj] <- dnorm(
        lns,
        mean = simArray[jj, indlns, "lns"],
        sd = sdlns,
        log = TRUE
      )
    }
    
    if (length(lnamh) > 0L) {
      llamh[, jj] <- dnorm(
        lnamh,
        mean = simArray[jj, indamh, "lnamh"],
        sd = sdamh,
        log = TRUE
      )
    }
  }
  
  if (!computeGrad) {
    return(list(
      llns = llns,
      llamh = llamh,
      sim = simArray,
      failed = FALSE
    ))
  }
  
  if (is.null(wlns) || is.null(wlnamh)) {
    stop("For computeGrad = TRUE, fixed E-step weights wlns and wlnamh must be supplied.")
  }
  
  ll <- sum(wlns * llns, na.rm = TRUE) +
    sum(wlnamh * llamh, na.rm = TRUE)
  
  gr <- rep(0, length(par))
  
  for (jj in seq_len(K)) {
    
    if (length(lns) > 0L) {
      
      resid_s <- simArray[jj, indlns, "lns"] - lns
      pred_s <- simArray[jj, indlns, "lns"]
      
      dmu_s <- list(
        p    = simArray[jj, indlns, "dsp"]    * exp(-pred_s) * exp(par[1]),
        k    = simArray[jj, indlns, "dsk"]    * exp(-pred_s) * exp(par[2]),
        r    = simArray[jj, indlns, "dsr"]    * exp(-pred_s) * exp(par[3]),
        h    = simArray[jj, indlns, "dsh"]    * exp(-pred_s) * exp(par[4]),
        a    = simArray[jj, indlns, "dsa"]    * exp(-pred_s) * exp(par[5]),
        hill = simArray[jj, indlns, "dshill"] * exp(-pred_s) * exp(par[6])
      )
      
      gr[1] <- gr[1] + sum(
        -(resid_s / sdlns^2) * dmu_s$p * wlns[, jj],
        na.rm = TRUE
      )
      
      gr[2] <- gr[2] + sum(
        -(resid_s / sdlns^2) * dmu_s$k * wlns[, jj],
        na.rm = TRUE
      )
      
      gr[3] <- gr[3] + sum(
        -(resid_s / sdlns^2) * dmu_s$r * wlns[, jj],
        na.rm = TRUE
      )
      
      gr[4] <- gr[4] + sum(
        -(resid_s / sdlns^2) * dmu_s$h * wlns[, jj],
        na.rm = TRUE
      )
      
      gr[5] <- gr[5] + sum(
        -(resid_s / sdlns^2) * dmu_s$a * wlns[, jj],
        na.rm = TRUE
      )
      
      gr[6] <- gr[6] + sum(
        -(resid_s / sdlns^2) * dmu_s$hill * wlns[, jj],
        na.rm = TRUE
      )
    }
    
    if (length(lnamh) > 0L) {
      
      resid_amh <- simArray[jj, indamh, "lnamh"] - lnamh
      pred_amh <- simArray[jj, indamh, "lnamh"]
      
      apr <- exp(pred_amh)
      
      dmu_amh <- list(
        p    = simArray[jj, indamh, "dnp"]    / apr * exp(par[7]) * exp(par[1]),
        k    = simArray[jj, indamh, "dnk"]    / apr * exp(par[7]) * exp(par[2]),
        r    = simArray[jj, indamh, "dnr"]    / apr * exp(par[7]) * exp(par[3]),
        h    = simArray[jj, indamh, "dnh"]    / apr * exp(par[7]) * exp(par[4]),
        a    = simArray[jj, indamh, "dna"]    / apr * exp(par[7]) * exp(par[5]),
        hill = simArray[jj, indamh, "dnhill"] / apr * exp(par[7]) * exp(par[6])
      )
      
      gr[1] <- gr[1] + sum(
        -(resid_amh / sdamh^2) * dmu_amh$p * wlnamh[, jj],
        na.rm = TRUE
      )
      
      gr[2] <- gr[2] + sum(
        -(resid_amh / sdamh^2) * dmu_amh$k * wlnamh[, jj],
        na.rm = TRUE
      )
      
      gr[3] <- gr[3] + sum(
        -(resid_amh / sdamh^2) * dmu_amh$r * wlnamh[, jj],
        na.rm = TRUE
      )
      
      gr[4] <- gr[4] + sum(
        -(resid_amh / sdamh^2) * dmu_amh$h * wlnamh[, jj],
        na.rm = TRUE
      )
      
      gr[5] <- gr[5] + sum(
        -(resid_amh / sdamh^2) * dmu_amh$a * wlnamh[, jj],
        na.rm = TRUE
      )
      
      gr[6] <- gr[6] + sum(
        -(resid_amh / sdamh^2) * dmu_amh$hill * wlnamh[, jj],
        na.rm = TRUE
      )
      
      gr[7] <- gr[7] + sum(
        -(resid_amh / sdamh^2) *
          exp(par[7] + simArray[jj, indamh, "lnn"] - pred_amh) *
          wlnamh[, jj],
        na.rm = TRUE
      )
      
      gr[8] <- gr[8] + sum(
        -(resid_amh / sdamh^2) *
          exp(par[8] - pred_amh) *
          wlnamh[, jj],
        na.rm = TRUE
      )
    }
  }
  
  list(
    objective = -ll,
    gradient = -gr,
    failed = FALSE
  )
}

row_log_sum_exp <- function(x) {
  if (nrow(x) == 0L) return(numeric(0))
  
  m <- apply(x, 1, max, na.rm = TRUE)
  bad <- !is.finite(m)
  m[bad] <- 0
  
  y <- sweep(x, 1, m, "-")
  out <- m + log(rowSums(exp(y), na.rm = TRUE))
  out[bad] <- -Inf
  out
}

normalize_log_rows <- function(logw) {
  if (nrow(logw) == 0L) return(logw)
  
  den <- row_log_sum_exp(logw)
  w <- exp(sweep(logw, 1, den, "-"))
  w[!is.finite(w)] <- 0
  w
}

extract_sim_matrix <- function(sim, ind, varname) {
  K <- dim(sim)[1]
  
  if (length(ind) == 0L) {
    return(matrix(numeric(0), nrow = 0L, ncol = K))
  }
  
  out <- matrix(NA_real_, nrow = length(ind), ncol = K)
  
  for (kk in seq_len(K)) {
    out[, kk] <- sim[kk, ind, varname]
  }
  
  out
}

EMFitSNG.gpt <- function(amh,
                     tamh,
                     lns,
                     tlns,
                     lnn0 = log(100),
                     maxiter = 5,
                     par = log(c(p=.0016,k=1e2,r=.02,h=1.5e-5,a=.089/365.25,hill=2,amh_slope=.1,amh_intercept=.1)),
                     lb=NULL,
                     ub=NULL,
                     gqGridSize = 10,
                     updatePrior = FALSE,
                     optimizer = "NLOPT_LD_LBFGS",
                     mstepMaxEval = 500,
                     xtol_rel = 1e-8,
                     par_tol = 1e-6,
                     amhAlreadyLogged = FALSE,
                     dfCorrection = FALSE,
                     min_sd = 1e-6,
                     ode_extra = list()) {
  
  if (!requireNamespace("statmod", quietly = TRUE)) {
    stop("Package 'statmod' is required for gauss.quad.prob().")
  }
  
  if (!requireNamespace("deSolve", quietly = TRUE)) {
    stop("Package 'deSolve' is required for ode().")
  }
  
  if (!requireNamespace("nloptr", quietly = TRUE)) {
    stop("Package 'nloptr' is required for nloptr().")
  }
  
  amh <- as.numeric(amh)
  tamh <- as.numeric(tamh)
  lns <- as.numeric(lns)
  tlns <- as.numeric(tlns)
  
  if (amhAlreadyLogged) {
    lnamh <- amh
    keep_amh <- is.finite(lnamh) & is.finite(tamh)
  } else {
    keep_amh <- is.finite(amh) & amh > 0 & is.finite(tamh)
    lnamh <- rep(NA_real_, length(amh))
    lnamh[keep_amh] <- log(amh[keep_amh])
  }
  
  keep_lns <- is.finite(lns) & is.finite(tlns)
  
  lnamh <- lnamh[keep_amh]
  tamh <- tamh[keep_amh]
  
  lns <- lns[keep_lns]
  tlns <- tlns[keep_lns]
  
  Namh <- length(lnamh)
  Nlns <- length(lns)
  
  if (Namh == 0L && Nlns == 0L) {
    stop("No usable AMH or lns observations.")
  }
  
  t_unsorted <- c(0, tamh, tlns)
  
  kind_unsorted <- c(
    "init",
    rep("amh", length(tamh)),
    rep("lns", length(tlns))
  )
  
  obs_id_unsorted <- c(
    NA_integer_,
    seq_along(tamh),
    seq_along(tlns)
  )
  
  ord <- order(t_unsorted)
  
  t <- t_unsorted[ord]
  kind <- kind_unsorted[ord]
  obs_id <- obs_id_unsorted[ord]
  
  indamh <- which(kind == "amh")
  indlns <- which(kind == "lns")
  
  lnamh_work <- lnamh[obs_id[indamh]]
  lns_work <- lns[obs_id[indlns]]
  
  dup <- duplicated(t)
  tnodup <- t[!dup]
  dupinds <- match(t, tnodup)
  
  early <- is.finite(lns) & is.finite(tlns) & tlns < 1
  
  mus0 <- mean(lns[early], na.rm = TRUE)
  if (!is.finite(mus0)) {
    mus0 <- mean(lns, na.rm = TRUE)
  }
  if (!is.finite(mus0)) {
    mus0 <- 0
  }
  
  stds0 <- sd(lns[early], na.rm = TRUE)
  if (!is.finite(stds0) || stds0 <= 0) {
    stds0 <- sd(lns, na.rm = TRUE)
  }
  if (!is.finite(stds0) || stds0 <= 0) {
    stds0 <- 1
  }
  
  sdlns <- sd(lns_work, na.rm = TRUE)
  if (!is.finite(sdlns) || sdlns <= 0) {
    sdlns <- 1
  }
  
  sdamh <- sd(lnamh_work, na.rm = TRUE)
  if (!is.finite(sdamh) || sdamh <= 0) {
    sdamh <- 1
  }
  
  gq <- statmod::gauss.quad.prob(
    gqGridSize,
    dist = "normal",
    mu = 0,
    sigma = 1
  )
  
  log_gq_weights <- log(gq[["weights"]])
  
  par <- as.numeric(par)
  
  if (length(par) != 8L) {
    warning("par should have length 8. Padding or truncating to length 8.")
    par <- c(par, rep(0, 8))[1:8]
  }
  
  names(par) <- c(
    "p", "k", "r", "h", "a", "hill",
    "amh_slope", "amh_intercept"
  )
  
  state0 <- c(
    lns = NA_real_,
    lnn = lnn0
  )
  
  history <- data.frame(
    iter = integer(0),
    obsll_lns = numeric(0),
    obsll_amh = numeric(0),
    obsll_total = numeric(0),
    Q = numeric(0),
    sdlns = numeric(0),
    sdamh = numeric(0),
    mus0 = numeric(0),
    stds0 = numeric(0),
    par_delta = numeric(0),
    nloptr_status = integer(0)
  )
  
  final_fit <- NULL
  wlns <- NULL
  wlnamh <- NULL
  sim <- NULL
  
  for (iter in seq_len(maxiter)) {
    
    par_old <- par
    
    estep <- ELNSNGLogLikGrad.gpt(
      par = par,
      lns = lns_work,
      lnamh = lnamh_work,
      indlns = indlns,
      indamh = indamh,
      t = t,
      tnodup = tnodup,
      dupinds = dupinds,
      state0 = state0,
      gq = gq,
      sdamh = sdamh,
      sdlns = sdlns,
      mus0 = mus0,
      stds0 = stds0,
      computeGrad = FALSE,
      ode_extra = ode_extra
    )
    
    if (isTRUE(estep$failed)) {
      stop("ODE failure during E-step.")
    }
    
    logwlns <- sweep(estep$llns, 2, log_gq_weights, "+")
    logwlnamh <- sweep(estep$llamh, 2, log_gq_weights, "+")
    
    wlns <- normalize_log_rows(logwlns)
    wlnamh <- normalize_log_rows(logwlnamh)
    
    obsll_lns <- sum(row_log_sum_exp(logwlns), na.rm = TRUE)
    obsll_amh <- sum(row_log_sum_exp(logwlnamh), na.rm = TRUE)
    obsll_total <- obsll_lns + obsll_amh
    
    eval_f <- function(p) {
      ELNSNGLogLikGrad.gpt(
        par = p,
        lns = lns_work,
        lnamh = lnamh_work,
        indlns = indlns,
        indamh = indamh,
        t = t,
        tnodup = tnodup,
        dupinds = dupinds,
        state0 = state0,
        gq = gq,
        sdamh = sdamh,
        sdlns = sdlns,
        mus0 = mus0,
        stds0 = stds0,
        wlns = wlns,
        wlnamh = wlnamh,
        computeGrad = TRUE,
        ode_extra = ode_extra
      )
    }
    
    fit <- nloptr::nloptr(
      x0 = par,
      eval_f = eval_f,
      opts = list(
        algorithm = optimizer,
        xtol_rel = xtol_rel,
        maxeval = mstepMaxEval
      )
    )
    
    final_fit <- fit
    par <- fit$solution
    names(par) <- names(par_old)
    
    mstep_sim <- ELNSNGLogLikGrad.gpt(
      par = par,
      lns = lns_work,
      lnamh = lnamh_work,
      indlns = indlns,
      indamh = indamh,
      t = t,
      tnodup = tnodup,
      dupinds = dupinds,
      state0 = state0,
      gq = gq,
      sdamh = sdamh,
      sdlns = sdlns,
      mus0 = mus0,
      stds0 = stds0,
      computeGrad = FALSE,
      ode_extra = ode_extra
    )
    
    sim <- mstep_sim$sim
    
    mu_lns <- extract_sim_matrix(sim, indlns, "lns")
    mu_amh <- extract_sim_matrix(sim, indamh, "lnamh")
    
    if (Nlns > 0L) {
      rss_lns <- sum(
        wlns * (mu_lns - lns_work)^2,
        na.rm = TRUE
      )
      
      den_lns <- if (dfCorrection) max(Nlns - 1L, 1L) else Nlns
      
      sdlns <- sqrt(max(rss_lns / den_lns, min_sd^2))
    }
    
    if (Namh > 0L) {
      rss_amh <- sum(
        wlnamh * (mu_amh - lnamh_work)^2,
        na.rm = TRUE
      )
      
      den_amh <- if (dfCorrection) max(Namh - 1L, 1L) else Namh
      
      sdamh <- sqrt(max(rss_amh / den_amh, min_sd^2))
    }
    
    if (updatePrior) {
      
      Ez <- numeric(0)
      Ez2 <- numeric(0)
      
      if (Nlns > 0L) {
        Ez <- c(Ez, as.numeric(wlns %*% gq[["nodes"]]))
        Ez2 <- c(Ez2, as.numeric(wlns %*% (gq[["nodes"]]^2)))
      }
      
      if (Namh > 0L) {
        Ez <- c(Ez, as.numeric(wlnamh %*% gq[["nodes"]]))
        Ez2 <- c(Ez2, as.numeric(wlnamh %*% (gq[["nodes"]]^2)))
      }
      
      if (length(Ez) > 0L) {
        ES0 <- mus0 + stds0 * Ez
        
        ES02 <- mus0^2 +
          2 * mus0 * stds0 * Ez +
          stds0^2 * Ez2
        
        mus0_new <- mean(ES0, na.rm = TRUE)
        stds0_new <- sqrt(max(mean(ES02, na.rm = TRUE) - mus0_new^2, min_sd^2))
        
        if (is.finite(mus0_new)) {
          mus0 <- mus0_new
        }
        
        if (is.finite(stds0_new) && stds0_new > 0) {
          stds0 <- stds0_new
        }
      }
    }
    
    par_delta <- max(abs(par - par_old), na.rm = TRUE)
    
    history <- rbind(
      history,
      data.frame(
        iter = iter,
        obsll_lns = obsll_lns,
        obsll_amh = obsll_amh,
        obsll_total = obsll_total,
        Q = -fit$objective,
        sdlns = sdlns,
        sdamh = sdamh,
        mus0 = mus0,
        stds0 = stds0,
        par_delta = par_delta,
        nloptr_status = fit$status
      )
    )
    
    if (is.finite(par_delta) && par_delta < par_tol) {
      break
    }
  }
  
  final_estep <- ELNSNGLogLikGrad.gpt(
    par = par,
    lns = lns_work,
    lnamh = lnamh_work,
    indlns = indlns,
    indamh = indamh,
    t = t,
    tnodup = tnodup,
    dupinds = dupinds,
    state0 = state0,
    gq = gq,
    sdamh = sdamh,
    sdlns = sdlns,
    mus0 = mus0,
    stds0 = stds0,
    computeGrad = FALSE,
    ode_extra = ode_extra
  )
  
  final_logwlns <- sweep(final_estep$llns, 2, log_gq_weights, "+")
  final_logwlnamh <- sweep(final_estep$llamh, 2, log_gq_weights, "+")
  
  final_wlns <- normalize_log_rows(final_logwlns)
  final_wlnamh <- normalize_log_rows(final_logwlnamh)
  
  list(
    par = par,
    sdlns = sdlns,
    sdamh = sdamh,
    mus0 = mus0,
    stds0 = stds0,
    wlns = final_wlns,
    wlnamh = final_wlnamh,
    sim = final_estep$sim,
    history = history,
    gq = gq,
    t = t,
    tnodup = tnodup,
    dupinds = dupinds,
    indlns = indlns,
    indamh = indamh,
    lns_used = lns_work,
    lnamh_used = lnamh_work,
    nloptr_fit = final_fit
  )
}

ELNSNGLogLikGrad = function(par,
                            lns,
                            lnamh,
                            indlns,
                            indamh,
                            t,
                            tnodup,
                            dupinds,
                            state0=c(lns=NA, lnn=log(100)),
                            gq, # N(0,1)
                            sdamh,
                            sdlns,
                            mus0,
                            stds0,
                            wlns,
                            wlnamh,
                            computeGrad=TRUE)
{
  # Add the gradient states
  grad_states = c(dsp=0, dsk=0, dsr=0, dsh=0, dsa=0, dshill=0,
                  dnp=0, dnk=0, dnr=0, dnh=0, dna=0, dnhill=0)
  state0 = c(state0, grad_states)
  
  simArray = array(NA, dim=c(length(gq[["nodes"]]), length(t), length(state0)+1))
  # Fix: Use names(state0), not the numeric values of state0
  dimnames(simArray)[[3]] = c(names(state0), "lnamh") 
  
  for (kk in 1:length(gq[["nodes"]]))
  {
    state = state0
    state["lns"] = mus0 + stds0 * gq[["nodes"]][kk]
    
    # Fix: Removed nloptr config list from ode() arguments. 
    # Used deSolve standard rtol/atol for high precision.
    out0 = deSolve::ode(y = state, times = tnodup, func = LNSNGWGrad, parms = exp(par[1:6]),
                        rtol = 1e-10, atol = 1e-10)
    
    if(is.null(out0) || nrow(out0) != length(tnodup)) 
    {
      warning("ODE failure")
      return(list(objective=1e20, gradient=rep(0, length(par)))) 
    }
    
    # Fix: Directly map out0 into simArray using dupinds (bypassing the undefined 'out' matrix)
    for (n in names(state0)) 
    {
      simArray[kk, , n] = out0[dupinds, n]
    }
    # Calculate log AMH
    simArray[kk, , "lnamh"] = log( exp(out0[dupinds, "lnn"] + par[7]) + exp(par[8]) )
  }
  
  # Log-likelihood
  llns = matrix(NA, nrow=length(lns), ncol=length(gq[["nodes"]]))
  llamh = matrix(NA, nrow=length(lnamh), ncol=length(gq[["nodes"]]))
  
  #notes:
    #SHOULD z_i be here? it may cancel
  for (jj in 1:length(gq[["nodes"]]))
  {
    # We omit the normalization constant for optimization stability, but keep the variance scaling
    llns[, jj]  = -0.5 * (simArray[jj, indlns, "lns"] - lns)^2 / sdlns^2
    llamh[, jj] = -0.5 * (simArray[jj, indamh, "lnamh"] - lnamh)^2 / sdamh^2 
  }
  
  if(!computeGrad)
  {
    return(list(llns=llns, llamh=llamh, sim=simArray))
  }
  
  ll = sum(wlns * llns) + sum(wlnamh * llamh)
  
  # Gradient
  gr = array(0, dim=c(8, length(t), length(gq[["nodes"]]))) # Initialize with 0 instead of NA
  
  for (jj in 1:length(gq[["nodes"]]))
  {
    # Pre-calculate common terms for this node to keep the chain rule clean
    res_lns = simArray[jj, indlns, "lns"] - lns
    res_amh = simArray[jj, indamh, "lnamh"] - lnamh
    #sim_AMH = exp(simArray[jj, indamh, "lnamh"])
    
    # Fix: Included the 1/sd^2 factors from the derivative of the Gaussian LL
    fact_lns = -(res_lns / sdlns^2) * wlns[, jj]
    fact_amh = -(res_amh / sdamh^2) * wlnamh[, jj]
    
    # p (par[1])
    gr[1, indlns, jj] = fact_lns * simArray[jj, indlns, "dsp"] * exp(par[1])
    gr[1, indamh, jj] = fact_amh * simArray[jj, indamh, "dnp"] * exp(par[7] + simArray[jj, indamh, "lnn"] - simArray[jj, indamh, "lnamh"]) * exp(par[1])
    
    # k (par[2])
    gr[2, indlns, jj] = fact_lns * simArray[jj, indlns, "dsk"] * exp(par[2])
    gr[2, indamh, jj] = fact_amh * simArray[jj, indamh, "dnk"]  * exp(par[7] + simArray[jj, indamh, "lnn"] - simArray[jj, indamh, "lnamh"]) * exp(par[2])
    
    # r (par[3])
    gr[3, indlns, jj] = fact_lns * simArray[jj, indlns, "dsr"] * exp(par[3])
    gr[3, indamh, jj] = fact_amh * simArray[jj, indamh, "dnr"] * exp(par[7] + simArray[jj, indamh, "lnn"] - simArray[jj, indamh, "lnamh"]) * exp(par[3])
    
    # h (par[4])
    gr[4, indlns, jj] = fact_lns * simArray[jj, indlns, "dsh"] * exp(par[4])
    gr[4, indamh, jj] = fact_amh * simArray[jj, indamh, "dnh"] * exp(par[7] + simArray[jj, indamh, "lnn"] - simArray[jj, indamh, "lnamh"]) * exp(par[4])
    
    # a (Gompertz) (par[5])
    gr[5, indlns, jj] = fact_lns * simArray[jj, indlns, "dsa"] * exp(par[5])
    gr[5, indamh, jj] = fact_amh * simArray[jj, indamh, "dna"] * exp(par[7] + simArray[jj, indamh, "lnn"] - simArray[jj, indamh, "lnamh"]) * exp(par[5])
    
    # hill (par[6])
    gr[6, indlns, jj] = fact_lns * simArray[jj, indlns, "dshill"] * exp(par[6])
    gr[6, indamh, jj] = fact_amh * simArray[jj, indamh, "dnhill"] * exp(par[7] + simArray[jj, indamh, "lnn"] - simArray[jj, indamh, "lnamh"]) * exp(par[6])
    
    # amh_slope (par[7])
    gr[7, indamh, jj] = fact_amh * exp(par[7] + simArray[jj, indamh, "lnn"] - simArray[jj, indamh, "lnamh"])
    
    # amh_intercept (par[8])
    gr[8, indamh, jj] = fact_amh * exp(par[8] - simArray[jj, indamh, "lnamh"])
  }
  
  # Sum gradients across observations and nodes
  gr_final = apply(gr, 1, sum, na.rm=TRUE)
  
  # Return negative LL and negative Gradient for minimization (nloptr minimizes by default)
  return(list(objective = -ll, gradient = -gr_final))
}



EMFitSNG = function(amh,
                    tamh,
                    lns, # follicle trajectories
                    tlns,
                    id_amh=sprintf("pt%02d",1:length(amh)),
                    id_lns=sprintf("pt%02d",1:length(lns)),
                    lnn0=log(100), 
                    maxiter=5,
                    par=log(c(p=.0016,k=1e2,r=.02,h=1.5e-5,a=.089/365.25,hill=2,amh_slope=.003,amh_intercept=0.02)), # Make sure this matches the 8 parameters expected
                    lb=NULL, #rep(-Inf,length(par)),
                    ub=NULL, #rep(Inf,length(par)),
                    gqGridSize=10,
                    updatePrior=FALSE,
                    optimizer="NLOPT_LD_LBFGS",
                    check_derivatives=FALSE
)
{

  tdf = data.frame(t=c(0,tamh,tlns),amh=NA,lns=NA)
  tdf[1:length(amh)+1,"amh"]    = amh
  tdf[1:length(amh)+1,"id_amh"] = id_amh
  tdf[1:length(lns)+length(amh)+1,"lns"]    = lns
  tdf[1:length(lns)+length(amh)+1,"id_lns"] = id_lns
  tdf[,"has_amh"] = !is.na(tdf[,"amh"])
  tdf[,"has_lns"] = !is.na(tdf[,"lns"])
  tdf = tdf[sort.list(tdf[,"t"]),]
  t = tdf[,"t"]
  
  print("trange:")
  print(range(t/365.25,na.rm=T))
    
  dup = duplicated(t)
  tdf[,"dup"]   = dup
  tdf[,"nodup"] = !dup
  tnodup = t[!dup]
  dupinds = match(t, tnodup)
  tdf[,"dupinds"] = dupinds
  
  indlns = which(tdf[,"has_lns"])
  indamh = which(tdf[,"has_amh"])
  amh    = tdf[indamh,"amh"]
  lns    = tdf[indlns,"lns"]
  
  # Initialize prior estimates
  mus0  = mean(lns[tlns < 365.25], na.rm=TRUE)
  stds0 = sd(lns[tlns < 365.25], na.rm=TRUE)
  
  Namh = sum(!is.na(amh))
  pamh = 1 
  Nlns = sum(!is.na(lns))
  plns = 1 
  
  # Initialize variance estimates
  sdlns = sd(lns, na.rm=TRUE)
  sdamh = sd(amh, na.rm=TRUE)
  
  gq = gauss.quad.prob(gqGridSize, "normal", mu=0, sigma=1)
  
  if(maxiter < 1) return(NA)
  
  for (i in 1:maxiter)
  {
    cat(sprintf("Starting EM Iteration %d...\n", i))
    
    # ---------------------------------------------------------
    # STEP 1 & 2: EXPECTATION (E-STEP)
    # ---------------------------------------------------------
    # Get unweighted log-likelihoods for the grid points
    ll_out = ELNSNGLogLikGrad(par=par, lns=lns, lnamh=amh, indlns=indlns, indamh=indamh, 
                              t=t, tnodup=tnodup, dupinds=dupinds, gq=gq, 
                              sdamh=sdamh, sdlns=sdlns, mus0=mus0, stds0=stds0,
                              wlns=NULL, wlnamh=NULL, computeGrad=FALSE)
    
    wlns = ll_out$llns
    wlnamh = ll_out$llamh
    
    # Log-sum-exp trick to prevent underflow
    maxlns = apply(wlns, 1, max, na.rm=TRUE)
    maxamh = apply(wlnamh, 1, max, na.rm=TRUE)
    
    wlns = exp(sweep(wlns, 1, maxlns, "-"))
    wlnamh = exp(sweep(wlnamh, 1, maxamh, "-"))
    
    # Normalize weights so they sum to 1 for each individual
    normlns = apply(wlns, 1, sum, na.rm=TRUE)
    normamh = apply(wlnamh, 1, sum, na.rm=TRUE)
    
    wlns = sweep(wlns, 1, normlns, "/")
    wlnamh = sweep(wlnamh, 1, normamh, "/")
    
    # ---------------------------------------------------------
    # STEP 3: MAXIMIZATION (M-STEP) 
    # ---------------------------------------------------------
    # Create the objective closure for nloptr
    obj_fun = function(p) {
      res = ELNSNGLogLikGrad(par=p, lns=lns, lnamh=amh, indlns=indlns, indamh=indamh, 
                             t=t, tnodup=tnodup, dupinds=dupinds, gq=gq, 
                             sdamh=sdamh, sdlns=sdlns, mus0=mus0, stds0=stds0,
                             wlns=wlns, wlnamh=wlnamh, computeGrad=TRUE)
      # nloptr expects a list with objective and gradient
      return(list("objective" = res$objective, "gradient" = res$gradient))
    }
    
    # Run optimization
    fit = nloptr(x0 = par, eval_f = obj_fun, lb=lb,ub=ub,
                 opts = list("algorithm" = optimizer, "xtol_rel" = 1e-6, "maxeval" = 1000, check_derivatives = check_derivatives))
    
    par = fit$solution # Update our parameters
    print(fit)
    
    # ---------------------------------------------------------
    # STEP 4: UPDATE VARIANCES
    # ---------------------------------------------------------
    # Run a forward pass with the NEW parameters to get updated simulations
    ll_new = ELNSNGLogLikGrad(par=par, lns=lns, lnamh=amh, indlns=indlns, indamh=indamh, 
                              t=t, tnodup=tnodup, dupinds=dupinds, gq=gq, 
                              sdamh=sdamh, sdlns=sdlns, mus0=mus0, stds0=stds0,
                              wlns=wlns, wlnamh=wlnamh, computeGrad=FALSE)
    
    simArray_new = ll_new$sim
    
    # Calculate expected sum of squared residuals using the E-step weights
    var_lns = 0
    for(jj in 1:gqGridSize) {
      res_lns = simArray_new[jj, indlns, "lns"] - lns
      var_lns = var_lns + sum(wlns[, jj] * res_lns^2, na.rm=TRUE)
    }
    sdlns = sqrt(var_lns / max(1, (Nlns - plns))) 
    
    var_amh = 0
    for(jj in 1:gqGridSize) {
      res_amh = simArray_new[jj, indamh, "lnamh"] - amh
      var_amh = var_amh + sum(wlnamh[, jj] * res_amh^2, na.rm=TRUE)
    }
    sdamh = sqrt(var_amh / max(1, (Namh - pamh)))
    
    # ---------------------------------------------------------
    # STEP 5: UPDATE PRIOR (Optional)
    # ---------------------------------------------------------
    if(updatePrior)
    {
      # Calculate the posterior expectation of S0 and S0^2 for each individual
      # Actual S0 mapped from nodes: S0_j = mus0 + stds0 * z_j
      E_S0_ind = numeric(length(lns))
      E_S0_sq_ind = numeric(length(lns))
      
      for (jj in 1:gqGridSize) {
        S0_node = mus0 + stds0 * gq[["nodes"]][jj]
        E_S0_ind = E_S0_ind + (wlns[, jj] * S0_node)
        E_S0_sq_ind = E_S0_sq_ind + (wlns[, jj] * (S0_node^2))
      }
      
      # Update Population parameters based on the combined posterior
      mus0 = mean(E_S0_ind, na.rm=TRUE)
      # Var(S0) = E[S0^2] - (E[S0])^2
      stds0 = sqrt(max(0.0001, mean(E_S0_sq_ind, na.rm=TRUE) - mus0^2))
    }
  }
  
  rownames(wlns) = subset(tdf,has_lns)[,"id_lns"]
  rownames(wlnamh) = subset(tdf,has_amh)[,"id_amh"]
  
  return(list(
    par = par,
    sdlns = sdlns,
    sdamh = sdamh,
    mus0 = mus0,
    stds0 = stds0,
    ll = ll_new,
    wlns = wlns,
    wlnamh = wlnamh,
    sim = simArray_new,
    data=tdf,
    t=tdf[,"t"],
    gq=gq,
    fit=fit
  ))        
}



ELNSNGLogLikGrad2 = function(par,
                             lns,
                             lnamh,
                             menoStatus,
                             amhStatus, # below detectable
                             indlns,
                             ind, # all non-follicles
                             t,
                             tnodup,
                             dupinds,
                             state0 = c(lns=NA, lnn=log(100)),
                             gq, # N(0,1)
                             sdamh,
                             sdlns,
                             mus0,
                             stds0,
                             wlns,
                             wlnamh, # renamed from 'w' to match the call in EM step
                             lowerLimit=-3.911,
                             binWeight = 1, # multiples binary contributions to likelihood
                             computeGrad = TRUE)
{
  # includes menopause and observation limit for amh
  
  # Add the gradient states
  grad_states = c(dsp=0, dsk=0, dsr=0, dsh=0, dsa=0, dshill=0,
                  dnp=0, dnk=0, dnr=0, dnh=0, dna=0, dnhill=0)
  state0 = c(state0, grad_states)
  
  simArray = array(NA, dim=c(length(gq[["nodes"]]), length(t), length(state0)+3))
  dimnames(simArray)[[3]] = c(names(state0), "lnamh","etalowamh","etameno") 
  
  for (kk in 1:length(gq[["nodes"]]))
  {
    state = state0
    state["lns"] = mus0 + stds0 * gq[["nodes"]][kk]
    
    if (any(!is.finite(state))) {
      warning("Non-finite initial state passed to LSODA")
      return(list(objective = 1e20, gradient = rep(0, length(par))))
    }
    
    # ODE solve
    out0 = deSolve::ode(y = state, times = tnodup, func = LNSNGWGrad, parms = exp(par[1:6]),
                        rtol = 1e-7, atol = 1e-7)

    
    if(is.null(out0) || nrow(out0) != length(tnodup)) 
    {
      warning("ODE failure")
      return(list(objective=1e20, gradient=rep(0, length(par)))) 
    }
    
    for (n in names(state0)) 
    {
      simArray[kk, , n] = out0[dupinds, n]
    }
    
    # Calculate other observables
    simArray[kk, , "lnamh"] = log( exp(out0[dupinds, "lnn"] + par[7]) + exp(par[8]) )
    
    # linear predictors for binary outcomes
    simArray[kk, , "etameno"]   = par[9]  - par[10] * out0[dupinds, "lns"]
    #not sure what to do here:
    simArray[kk, , "etalowamh"] = par[11] - par[12] * simArray[kk, , "lnamh"] 
    #simArray[kk, , "etalowamh"] =  10*(-simArray[kk, , "lnamh"]+lowerLimit) #par[12]=10, par[11]=10*lowerLimit
    
  }
  
  # Log-likelihood
  llns = matrix(NA, nrow=length(lns), ncol=length(gq[["nodes"]]))
  llamh = matrix(NA, nrow=length(ind), ncol=length(gq[["nodes"]]))
  llamhStatus = matrix(NA, nrow=length(ind), ncol=length(gq[["nodes"]]))
  llmenoStatus = matrix(NA, nrow=length(ind), ncol=length(gq[["nodes"]]))
  
  for (jj in 1:length(gq[["nodes"]]))
  {
    # Gaussian LL (unweighted for E-step)
    llns[, jj]  = -0.5 * (simArray[jj, indlns, "lns"] - lns)^2 / sdlns^2
    llamh[, jj] = -0.5 * (simArray[jj, ind, "lnamh"] - lnamh)^2 / sdamh^2 
    
    # Binary Logistic LL 
    llamhStatus[,jj]  = amhStatus * simArray[jj, ind, "etalowamh"] - Softplus(simArray[jj, ind, "etalowamh"])
    llmenoStatus[,jj] = menoStatus * simArray[jj, ind, "etameno"] - Softplus(simArray[jj, ind, "etameno"])
  }
  
  # drop unknown observations:
  llamh[is.na(llamh)]             = 0
  llamhStatus[is.na(amhStatus)]   = 0
  llmenoStatus[is.na(menoStatus)] = 0
  
  if(!computeGrad)
  {
    return(list(llns=llns, llamh=llamh, llamhStatus=llamhStatus, llmenoStatus=llmenoStatus, sim=simArray))
  }
  
  # Final Objective (Negative Log-Likelihood)
  ll = sum(wlns * llns) + sum(wlnamh * llamh) + binWeight * sum(wlnamh * llamhStatus) + binWeight * sum(wlnamh * llmenoStatus)
  
  # Gradient initialization
  gr = array(0, dim=c(12, length(t), length(gq[["nodes"]]))) 
  
  for (jj in 1:length(gq[["nodes"]]))
  {
    # Residuals
    res_lns = simArray[jj, indlns, "lns"] - lns
    res_amh = simArray[jj, ind, "lnamh"] - lnamh
    
    # Probabilities for logistic components
    prob_lowamh = plogis(simArray[jj, ind, "etalowamh"])
    prob_meno   = plogis(simArray[jj, ind, "etameno"])
    
    # Base factors for chain rule
    fact_lns = -(res_lns / sdlns^2) * wlns[, jj]
    fact_amh = -(res_amh / sdamh^2) * wlnamh[, jj]
    fact_amhStatus  = binWeight * wlnamh[, jj] * (amhStatus - prob_lowamh)
    fact_menoStatus = binWeight * wlnamh[, jj] * (menoStatus - prob_meno)
    
    # Clean up NAs safely so they don't break the gradient sum
    fact_lns[is.na(fact_lns)] = 0
    fact_amh[is.na(fact_amh)] = 0
    fact_amhStatus[is.na(fact_amhStatus)] = 0
    fact_menoStatus[is.na(fact_menoStatus)] = 0
    
    # --- Gradients for ODE params (1-6) ---
    # Need to account for their effects on lns/lnn, which in turn affect the continuous AND binary likelihoods!
    
    # p (par[1])
    gr[1, indlns, jj] = fact_lns * simArray[jj, indlns, "dsp"] * exp(par[1])
    gr[1, ind, jj] =  gr[1, ind, jj]+(fact_amh * simArray[jj, ind, "dnp"] * exp(par[7] + simArray[jj, ind, "lnn"] - simArray[jj, ind, "lnamh"]) * exp(par[1])) +
      (fact_menoStatus * (-par[10]) * simArray[jj, ind, "dsp"] * exp(par[1]))
      (fact_amhStatus * (-par[12]) * simArray[jj, ind, "dnp"] * exp(par[1])) 
    
    # k (par[2])
    gr[2, indlns, jj] = fact_lns * simArray[jj, indlns, "dsk"] * exp(par[2])
    gr[2, ind, jj] = gr[2, ind, jj]+(fact_amh * simArray[jj, ind, "dnk"]  * exp(par[7] + simArray[jj, ind, "lnn"] - simArray[jj, ind, "lnamh"]) * exp(par[2])) +
      (fact_menoStatus * (-par[10]) * simArray[jj, ind, "dsk"] * exp(par[2]))+
      (fact_amhStatus * (-par[12]) * simArray[jj, ind, "dnk"] * exp(par[2])) 
    
    # r (par[3])
    gr[3, indlns, jj] = fact_lns * simArray[jj, indlns, "dsr"] * exp(par[3])
    gr[3, ind, jj] = gr[3, ind, jj]+(fact_amh * simArray[jj, ind, "dnr"] * exp(par[7] + simArray[jj, ind, "lnn"] - simArray[jj, ind, "lnamh"]) * exp(par[3])) +
      (fact_menoStatus * (-par[10]) * simArray[jj, ind, "dsr"] * exp(par[3]))+
      (fact_amhStatus * (-par[12]) * simArray[jj, ind, "dnr"] * exp(par[3])) 
    
    # h (par[4])
    gr[4, indlns, jj] = fact_lns * simArray[jj, indlns, "dsh"] * exp(par[4])
    gr[4, ind, jj] = gr[4, ind, jj]+(fact_amh * simArray[jj, ind, "dnh"] * exp(par[7] + simArray[jj, ind, "lnn"] - simArray[jj, ind, "lnamh"]) * exp(par[4])) +
      (fact_menoStatus * (-par[10]) * simArray[jj, ind, "dsh"] * exp(par[4]))+
      (fact_amhStatus * (-par[12]) * simArray[jj, ind, "dnh"] * exp(par[4])) 
    
    # a (Gompertz) (par[5])
    gr[5, indlns, jj] = fact_lns * simArray[jj, indlns, "dsa"] * exp(par[5])
    gr[5, ind, jj] = gr[5, ind, jj]+(fact_amh * simArray[jj, ind, "dna"] * exp(par[7] + simArray[jj, ind, "lnn"] - simArray[jj, ind, "lnamh"]) * exp(par[5])) +
      (fact_menoStatus * (-par[10]) * simArray[jj, ind, "dsa"] * exp(par[5]))+
      (fact_amhStatus * (-par[12]) * simArray[jj, ind, "dna"] * exp(par[5]))
    
    # hill (par[6])
    gr[6, indlns, jj] = fact_lns * simArray[jj, indlns, "dshill"] * exp(par[6])
    gr[6, ind, jj] = gr[6, ind, jj]+(fact_amh * simArray[jj, ind, "dnhill"] * exp(par[7] + simArray[jj, ind, "lnn"] - simArray[jj, ind, "lnamh"]) * exp(par[6])) +
      (fact_menoStatus * (-par[10]) * simArray[jj, ind, "dshill"] * exp(par[6]))+
      (fact_amhStatus * (-par[12]) * simArray[jj, ind, "dnhill"] * exp(par[6]))
    
    # --- Gradients for Observation Model params (7-12) ---
    
    # amh_slope (par[7])
    gr[7, ind, jj] = fact_amh * exp(par[7] + simArray[jj, ind, "lnn"] - simArray[jj, ind, "lnamh"])
    
    # amh_intercept (par[8])
    gr[8, ind, jj] = fact_amh * exp(par[8] - simArray[jj, ind, "lnamh"])
    
    # meno_status_intercept (par[11])
    gr[9, ind, jj] = fact_menoStatus * 1
    
    # meno_status_slope (par[12])
    gr[10, ind, jj] = fact_menoStatus * (-simArray[jj, ind, "lns"])
    
    # amh_status_intercept (par[9])
    gr[11, ind, jj]  = fact_amhStatus * 1
    
    # amh_status_slope (par[10])
    gr[12, ind, jj] = fact_amhStatus * (-simArray[jj, ind, "lnn"])
  }
  
  # Sum gradients across observations and nodes
  gr_final = apply(gr, 1, sum, na.rm=TRUE)
  
  # Return negative LL and negative Gradient for minimization 
  return(list(objective = -ll, gradient = -gr_final))
}


EMFitSNG2 = function(df, # amh, menopause status and amh detection status (amh log scale, others are binary)
                     lns, # follicle trajectories
                     tlns,
                     id_df=sprintf("pt%02d", 1:nrow(df)),
                     id_lns=sprintf("pt%02d", 1:length(lns)),
                     tcol="time",
                     amhCol="LBXAMH",
                     amhStatusCol="amhStatus",
                     menoStatusCol="menopause",
                     lnn0=log(100), 
                     maxiter=5,
                     par=log(c(p=.0016,k=1e2,r=.02,h=1.5e-5,a=.089/365.25,hill=2,amh_slope=.003,amh_intercept=0.02,amh_status_intercept=exp(.1),amh_status_slope=1,meno_status_intercept=exp(.1),meno_status_slope=1)), 
                     lb=NULL, 
                     ub=NULL, 
                     gqGridSize=10,
                     updatePrior=FALSE,
                     optimizer="NLOPT_LD_LBFGS",
                     maxeval=1000,
                     lowerLimit=-3.911,
                     check_derivatives=FALSE)
{
  vcols = c(amhCol, amhStatusCol, menoStatusCol)
  
  #print(colnames(df))
  
  # ---------------------------------------------------------
  # Fix: Properly index the creation of the aggregated tdf 
  # ---------------------------------------------------------
  n_df <- nrow(df)
  n_lns <- length(lns)
  
  tdf = data.frame(t = c(0, df[,tcol], tlns), lns = NA)
  
  # Populate df rows
  tdf[, vcols] = NA
  tdf[2:(n_df + 1), vcols] = df[, vcols]
  tdf[, "id_df"] = NA
  tdf[2:(n_df + 1), "id_df"] = id_df
  tdf[, "has_df"] = FALSE
  tdf[2:(n_df + 1), "has_df"] = TRUE
  tdf[, "has_amh"] = FALSE
  tdf[2:(n_df + 1), "has_amh"] = TRUE
  
  # Populate lns rows
  tdf[(n_df + 2):(n_df + n_lns + 1), "lns"] = lns
  tdf[, "id_lns"] = NA
  tdf[(n_df + 2):(n_df + n_lns + 1), "id_lns"] = id_lns
  tdf[, "has_lns"] = FALSE
  tdf[(n_df + 2):(n_df + n_lns + 1), "has_lns"] = TRUE
  
  tdf = tdf[sort.list(tdf[,"t"]),]
  t = tdf[,"t"]
  
  print("trange:")
  print(range(t/365.25, na.rm=T))
  
  dup = duplicated(t)
  tdf[,"dup"]   = dup
  tdf[,"nodup"] = !dup
  tnodup = t[!dup]
  dupinds = match(t, tnodup)
  tdf[,"dupinds"] = dupinds
  
  indlns      = which(tdf[,"has_lns"])
  lns         = tdf[indlns,"lns"]
  ind         = which(tdf[,"has_df"])
  amh         = tdf[ind, amhCol]
  amhStatus   = tdf[ind, amhStatusCol]
  menoStatus  = tdf[ind, menoStatusCol]
  
  
  if (length(tnodup) < 2) stop("Need at least two unique finite time points")
  if (any(diff(tnodup) <= 0)) stop("tnodup is not strictly increasing")
  
  # Initialize prior estimates
  mus0  = mean(lns[tlns < 365.25], na.rm=TRUE)
  stds0 = sd(lns[tlns < 365.25], na.rm=TRUE)
  
  Namh = sum(!is.na(amh))
  pamh = 1 
  Nlns = sum(!is.na(lns))
  plns = 1 
  
  # Initialize variance estimates
  sdlns = sd(lns, na.rm=TRUE)
  sdamh = sd(amh, na.rm=TRUE)
  
  gq = gauss.quad.prob(gqGridSize, "normal", mu=0, sigma=1)
  
  if(maxiter < 1) return(NA)
  
  for (i in 1:maxiter)
  {
    cat(sprintf("Starting EM Iteration %d...\n", i))
    
    # ---------------------------------------------------------
    # STEP 1 & 2: EXPECTATION (E-STEP)
    # ---------------------------------------------------------
    ll_out = ELNSNGLogLikGrad2(par=par, lns=lns, lnamh=amh, amhStatus=amhStatus, menoStatus=menoStatus,
                               indlns=indlns, ind=ind, 
                               t=t, tnodup=tnodup, dupinds=dupinds, gq=gq, 
                               sdamh=sdamh, sdlns=sdlns, mus0=mus0, stds0=stds0,lowerLimit=lowerLimit,
                               wlns=NULL, wlnamh=NULL, computeGrad=FALSE)
    
    wlns = ll_out$llns
    wlnamh = ll_out$llamh
    
    # Log-sum-exp trick to prevent underflow
    maxlns = apply(wlns, 1, max, na.rm=TRUE)
    maxamh = apply(wlnamh, 1, max, na.rm=TRUE)
    
    wlns = exp(sweep(wlns, 1, maxlns, "-"))
    wlnamh = exp(sweep(wlnamh, 1, maxamh, "-"))
    
    # Normalize weights
    normlns = apply(wlns, 1, sum, na.rm=TRUE)
    normamh = apply(wlnamh, 1, sum, na.rm=TRUE)
    
    wlns = sweep(wlns, 1, normlns, "/")
    wlnamh = sweep(wlnamh, 1, normamh, "/")
    
    # ---------------------------------------------------------
    # STEP 3: MAXIMIZATION (M-STEP) 
    # ---------------------------------------------------------
    obj_fun = function(p) {
      res = ELNSNGLogLikGrad2(par=p, lns=lns, lnamh=amh, amhStatus=amhStatus, menoStatus=menoStatus,
                              indlns=indlns, ind=ind, 
                              t=t, tnodup=tnodup, dupinds=dupinds, gq=gq, 
                              sdamh=sdamh, sdlns=sdlns, mus0=mus0, stds0=stds0,lowerLimit=lowerLimit,
                              wlns=wlns, wlnamh=wlnamh, computeGrad=TRUE)
      return(list("objective" = res$objective, "gradient" = res$gradient))
    }
    
    fit = nloptr(x0 = par, eval_f = obj_fun, lb=lb, ub=ub,
                 opts = list("algorithm" = optimizer, "xtol_rel" = 1e-6, "maxeval" = maxeval, check_derivatives = check_derivatives))
    
    par = fit$solution 
    print(fit)
    
    # ---------------------------------------------------------
    # STEP 4: UPDATE VARIANCES
    # ---------------------------------------------------------
    ll_new = ELNSNGLogLikGrad2(par=par, lns=lns, lnamh=amh, amhStatus=amhStatus, menoStatus=menoStatus,
                               indlns=indlns, ind=ind, 
                               t=t, tnodup=tnodup, dupinds=dupinds, gq=gq, 
                               sdamh=sdamh, sdlns=sdlns, mus0=mus0, stds0=stds0,lowerLimit=lowerLimit,
                               wlns=wlns, wlnamh=wlnamh, computeGrad=FALSE)
    
    simArray_new = ll_new$sim
    
    var_lns = 0
    for(jj in 1:gqGridSize) {
      res_lns = simArray_new[jj, indlns, "lns"] - lns
      var_lns = var_lns + sum(wlns[, jj] * res_lns^2, na.rm=TRUE)
    }
    sdlns = sqrt(var_lns / max(1, (Nlns - plns))) 
    
    var_amh = 0
    for(jj in 1:gqGridSize) {
      # Fix: replaced indamh with ind 
      res_amh = simArray_new[jj, ind, "lnamh"] - amh
      var_amh = var_amh + sum(wlnamh[, jj] * res_amh^2, na.rm=TRUE)
    }
    sdamh = sqrt(var_amh / max(1, (Namh - pamh)))
    
    # ---------------------------------------------------------
    # STEP 5: UPDATE PRIOR (Optional)
    # ---------------------------------------------------------
    if(updatePrior)
    {
      E_S0_ind = numeric(length(lns))
      E_S0_sq_ind = numeric(length(lns))
      
      for (jj in 1:gqGridSize) {
        S0_node = mus0 + stds0 * gq[["nodes"]][jj]
        E_S0_ind = E_S0_ind + (wlns[, jj] * S0_node)
        E_S0_sq_ind = E_S0_sq_ind + (wlns[, jj] * (S0_node^2))
      }
      
      mus0 = mean(E_S0_ind, na.rm=TRUE)
      stds0 = sqrt(max(0.0001, mean(E_S0_sq_ind, na.rm=TRUE) - mus0^2))
    }
  }
  
  rownames(wlns) = subset(tdf, has_lns)[,"id_lns"]
  # Fix: replaced id_amh with id_df
  rownames(wlnamh) = subset(tdf, has_amh)[,"id_df"]
  
  return(list(
    par = par,
    sdlns = sdlns,
    sdamh = sdamh,
    mus0 = mus0,
    stds0 = stds0,
    ll = ll_new,
    wlns = wlns,
    wlnamh = wlnamh,
    sim = simArray_new,
    data=tdf,
    t=tdf[,"t"],
    gq=gq,
    fit=fit
  ))        
}



SNG = function(t, state, par) 
{
  p=par[1]
  k=par[2]
  r=par[3]
  h=par[4]
  a=par[5]
  hill=par[6]
  ds = -p/(1+(state[["n"]]/k)^hill)-h*exp(a*t)
  dn =  p/(1+(state[["n"]]/k)^hill)*state[["s"]]-r
  
  return(list(c(ds,dn)))
}

LNSNG = function(t, state, par) 
{
  p=par[1]
  k=par[2]
  r=par[3]
  h=par[4]
  a=par[5]
  hill=par[6]
  nk = state[["lnn"]]-log(k)
  hillFun=plogis(-hill*nk)
  ds = -p*hillFun-h*exp(a*t)
  dn =  p*hillFun*exp(state[["lns"]]-state[["lnn"]])-r
  
  return(list(c(ds,dn)))
}


SNGWGrad = function(t, state, par) 
{
  #to do: verify these
  
  p=par[1] #will include hill function instead
  k=par[2]
  r=par[3]
  h=par[4] #will include Gompertz term instead
  a=par[5]
  hill=par[6]
  
  nk = state[["n"]]/k
  hillFun=1/(1+(nk)^hill)

  ds = -p*hillFun*state[["s"]]-h*exp(a*t)*state[["s"]]
  dn =  p*hillFun*state[["s"]]-r*state[["n"]]
  
  gr = c(ds=ds,dn=dn)
  #gradient with respect to parameters
  #use chain rule: d yt /d theta = partial yt / partial theta + partial ty / partial y partial y / partial theta + cross-term
  dss = -p*hillFun-h*exp(a*t)
  dsn =  p*state[["s"]]*hillFun^2*hill*nk^(hill-1)/k
  gr["dsp"] = -state[["s"]]*hillFun    + dss*state[["dsp"]] + dsn*state[["dnp"]]
  gr["dsk"] = -p*hillFun^2*state[["s"]]*hill*state[["n"]]^hill*k^(-hill-1) + dss*state[["dsk"]] + dsn*state[["dnk"]]
  gr["dsr"] = dss*state[["dsr"]] + dsn*state[["dnr"]] #should be 0
  gr["dsh"] = -exp(a*t)*state[["s"]]   + dss*state[["dsh"]] + dsn*state[["dnh"]]
  gr["dsa"] = -t*h*exp(a*t)*state[["s"]] + dss*state[["dsa"]] + dsn*state[["dna"]]
  xlnx = ifelse(nk < 1e-6,0,nk*log(nk))
  gr["dshill"] = p*hillFun^2*state[["s"]]*(nk)^(hill-1)*xlnx + dss*state[["dshill"]] + dsn*state[["dnhill"]]
  

  dnn = -p*state[["s"]]*hillFun^2*hill*nk^(hill-1)/k-r
  dns =  p*hillFun
  gr["dnp"] = state[["s"]]*hillFun    + dnn*state[["dnp"]] + dns*state[["dsp"]]
  gr["dnk"] = p*hillFun^2*state[["s"]]*hill*state[["n"]]^hill*k^(-hill-1) + dnn*state[["dnk"]]  + dns*state[["dsk"]]
  gr["dnr"] = -state[["n"]]           + dnn*state[["dnr"]]  + dns*state[["dsr"]]
  gr["dnh"] = dnn*state[["dnh"]]  + dns*state[["dsh"]]  #should be 0
  gr["dna"] = dnn*state[["dna"]]  + dns*state[["dsa"]] #should be 0
  gr["dnhill"] = -p*hillFun^2*state[["s"]]*(nk)^(hill-1)*xlnx + dnn*state[["dnhill"]]  + dns*state[["dshill"]]
  
  return(list(gr))
}

LNSNGWGrad = function(t, state, par) 
{
  #ln scale model
  
  p=par[1] #will include hill function instead
  k=par[2]
  r=par[3]
  h=par[4] #will include Gompertz term instead
  a=par[5]
  hill=par[6]
  
  nk = state[["lnn"]]-log(k)
  hillFun=plogis(-hill*nk)
  
  #all s and n are log scale but dropping from naming because annoying
  ds = -p*hillFun-h*exp(a*t)
  dn =  p*hillFun*exp(state[["lns"]]-state[["lnn"]])-r
  
  gr = c(ds=ds,dn=dn)
  #gradient with respect to parameters
  #use chain rule: d yt /d theta = partial yt / partial theta + partial ty / partial y partial y / partial theta + cross-term
  #dss = 0 #dss = d/ds ds
  dsn = p*dlogis(-hill*nk)*hill
  gr["dsp"]    = -hillFun + dsn*state[["dnp"]]
  gr["dsk"]    = -p*dlogis(-hill*nk)*hill/k+dsn*state[["dnk"]]
  gr["dsr"]    = dsn*state[["dnr"]]
  gr["dsh"]    = -exp(a*t)+dsn*state[["dnh"]]
  gr["dsa"]    = -t*h*exp(a*t)+dsn*state[["dna"]]
  gr["dshill"] = p*dlogis(-hill*nk)*nk+dsn*state[["dnhill"]]
  
  dnn = -p*hillFun*exp(state[["lns"]]-state[["lnn"]])-p*dlogis(-hill*nk)*hill*exp(state[["lns"]]-state[["lnn"]])
  dns =  p*hillFun*exp(state[["lns"]]-state[["lnn"]])
  gr["dnp"]    = hillFun*exp(state[["lns"]]-state[["lnn"]]) + dnn*state[["dnp"]] + dns*state[["dsp"]]
  gr["dnk"]    = p*dlogis(-hill*nk)*hill/k*exp(state[["lns"]]-state[["lnn"]])+ dnn*state[["dnk"]] + dns*state[["dsk"]]
  gr["dnr"]    = -1.0+ dnn*state[["dnr"]] + dns*state[["dsr"]]
  gr["dnh"]    = dnn*state[["dnh"]] + dns*state[["dsh"]]
  gr["dna"]    = dnn*state[["dna"]] + dns*state[["dsa"]]
  gr["dnhill"] = -p*dlogis(-hill*nk)*nk*exp(state[["lns"]]-state[["lnn"]]) + dnn*state[["dnhill"]] + dns*state[["dshill"]]
  
  return(list(gr))
}

SNGMSEWGrad = function(par,s,amh,t,state0,epsilon=1e-5)
{
  #print("grad called")
  
  #MSE for SNG model
  out = data.frame(s=rep(state0["s"],length(t)))
  for (i in 1:length(state0)) out[,names(state0)[i]] = state0[i]
  
  #print(t)
  #print(state0)
  #print(exp(par[1:6]))
  #out0 = ode(y = state0, times = t, func = SNGWGrad, parms = exp(par[1:6]))
  out0 = tryCatch(ode(y = state0, times = t, func = SNGWGrad, parms = exp(par[1:6])),error=function(e){return(out)})
  
  #check for failed fits - default to initial value
  #out = data.frame(s=rep(state0["s"],length(s)),n=state0["n"])
  #out[!is.na(out0[,"s"]),"s"] = out0[!is.na(out0[,"s"]),"s"]
  #out[!is.na(out0[,"n"]),"n"] = out0[!is.na(out0[,"n"]),"n"]
  for (i in 1:length(state0)) 
  {
    out[which(!is.na(out0[,names(state0)[i]])),names(state0)[i]] = out0[!is.na(out0[,names(state0)[i]]),names(state0)[i]]
  }
 
  #print(head(out))
  #print(par)
  
  out[,"s"] = out[,"s"]+epsilon
  out[,"n"] = out[,"n"]+epsilon
  s = s + epsilon
  amh = amh+epsilon
  
  
  apr = exp(par[7])*out[,"n"]+exp(par[8])
  e = mean( (log(out[,"s"])-log(s))^2 ,na.rm=T) + mean( (log(apr)-log(amh))^2 ,na.rm=T)
  
  #print(log(s))
  #print(log(amh))
  #print(out)
  #print(dim(out))
  
  gr = numeric(8)
  #sim parameters
  gr[1] = mean( 2*(log(out[,"s"])-log(s))*out[,"dsp"]/out[,"s"] ,na.rm=T)*exp(par[1])+
          mean( 2*(log(apr)-log(amh))*out[,"dnp"]/apr*exp(par[7]) ,na.rm=T)*exp(par[1])
  gr[2] = mean( 2*(log(out[,"s"])-log(s))*out[,"dsk"]/out[,"s"] ,na.rm=T)*exp(par[2])+
          mean( 2*(log(apr)-log(amh))*out[,"dnk"]/apr*exp(par[7]) ,na.rm=T)*exp(par[2])
  gr[3] = mean( 2*(log(out[,"s"])-log(s))*out[,"dsr"]/out[,"s"] ,na.rm=T)*exp(par[3])+
          mean( 2*(log(apr)-log(amh))*out[,"dnr"]/apr*exp(par[7]) ,na.rm=T)*exp(par[3])
  gr[4] = mean( 2*(log(out[,"s"])-log(s))*out[,"dsh"]/out[,"s"] ,na.rm=T)*exp(par[4])+
          mean( 2*(log(apr)-log(amh))*out[,"dnh"]/apr*exp(par[7]) ,na.rm=T)*exp(par[4])
  gr[5] = mean( 2*(log(out[,"s"])-log(s))*out[,"dsa"]/out[,"s"] ,na.rm=T)*exp(par[5])+
          mean( 2*(log(apr)-log(amh))*out[,"dna"]/apr*exp(par[7]) ,na.rm=T)*exp(par[5])
  gr[6] = mean( 2*(log(out[,"s"])-log(s))*out[,"dshill"]/out[,"s"] ,na.rm=T)*exp(par[6])+
          mean( 2*(log(apr)-log(amh))*out[,"dnhill"]/apr*exp(par[7]) ,na.rm=T)*exp(par[6])
  
  #observation parameters for AMH ~ n
  gr[7] =  mean( 2*(log(apr)-log(amh))*out[,"n"]*exp(par[7])/apr ,na.rm=T)
  gr[8] =  mean( 2*(log(apr)-log(amh))*exp(par[8])/apr ,na.rm=T)
  
  #print(e)
  #print(gr)
  
  return(list(objective=e,gradient=gr))
}


LNSNGMSEWGrad = function(par,s,amh,t,state0,epsilon=1e-5)
{
  #print("grad called")
  
  #MSE for SNG model
  out = data.frame(lns=rep(state0["lns"],length(t)))
  for (i in 1:length(state0)) out[,names(state0)[i]] = state0[i]
  
  #print(t)
  #print(state0)
  #print(exp(par[1:6]))
  #out0 = ode(y = state0, times = t, func = LNSNGWGrad, parms = exp(par[1:6]))
  out0 = tryCatch(ode(y = state0, times = t, func = LNSNGWGrad, parms = exp(par[1:6])),error=function(e){NULL})
  
  
  if(is.null(out0) || nrow(out0) != nrow(out)) 
  {
    warning("ODE failure")
    return(list(objective=1e20, gradient=rep(0, length(par)))) 
  }
  
  #check for failed fits - default to initial value
  #out = data.frame(s=rep(state0["s"],length(s)),n=state0["n"])
  #out[!is.na(out0[,"s"]),"s"] = out0[!is.na(out0[,"s"]),"s"]
  #out[!is.na(out0[,"n"]),"n"] = out0[!is.na(out0[,"n"]),"n"]
  for (i in 1:length(state0)) 
  {
    out[which(!is.na(out0[,names(state0)[i]])),names(state0)[i]] = out0[!is.na(out0[,names(state0)[i]]),names(state0)[i]]
  }
  
  #print(head(out))
  #print(par)
  

  
  apr = exp(par[7]+out[,"lnn"])+exp(par[8])
  log_apr = log(apr)
  e = mean( (out[,"lns"]-log(s))^2 ,na.rm=T) + mean( (log_apr-log(amh))^2 ,na.rm=T)
  
  #print(log(s))
  #print(log(amh))
  #print(out)
  #print(dim(out))
  
  gr = numeric(8)
  #sim parameters
  gr[1] = mean( 2*(out[,"lns"]-log(s))*out[,"dsp"],na.rm=T)*exp(par[1])+
    mean( 2*(log_apr-log(amh))*out[,"dnp"]*exp(par[7]+out[,"lnn"]-log_apr) ,na.rm=T)*exp(par[1])
  gr[2] = mean( 2*(out[,"lns"]-log(s))*out[,"dsk"],na.rm=T)*exp(par[2])+
    mean( 2*(log_apr-log(amh))*out[,"dnk"]*exp(par[7]+out[,"lnn"]-log_apr) ,na.rm=T)*exp(par[2])
  gr[3] = mean( 2*(out[,"lns"]-log(s))*out[,"dsr"] ,na.rm=T)*exp(par[3])+
    mean( 2*(log_apr-log(amh))*out[,"dnr"]*exp(par[7]+out[,"lnn"]-log_apr) ,na.rm=T)*exp(par[3])
  gr[4] = mean( 2*(out[,"lns"]-log(s))*out[,"dsh"] ,na.rm=T)*exp(par[4])+
    mean( 2*(log_apr-log(amh))*out[,"dnh"]*exp(par[7]+out[,"lnn"]-log_apr) ,na.rm=T)*exp(par[4])
  gr[5] = mean( 2*(out[,"lns"]-log(s))*out[,"dsa"] ,na.rm=T)*exp(par[5])+
    mean( 2*(log_apr-log(amh))*out[,"dna"]*exp(par[7]+out[,"lnn"]-log_apr) ,na.rm=T)*exp(par[5])
  gr[6] = mean( 2*(out[,"lns"]-log(s))*out[,"dshill"] ,na.rm=T)*exp(par[6])+
    mean( 2*(log_apr-log(amh))*out[,"dnhill"]*exp(par[7]+out[,"lnn"]-log_apr) ,na.rm=T)*exp(par[6])
  
  #observation parameters for AMH ~ n
  gr[7] =  mean( 2*(log_apr-log(amh))*exp(par[7]+out[,"lnn"])/apr ,na.rm=T)
  gr[8] =  mean( 2*(log_apr-log(amh))*exp(par[8])/apr ,na.rm=T)
  
  #print(e)
  #print(gr)
  
  return(list(objective=e,gradient=gr))
}

SNGMSE = function(par,s,amh,t,state0)
{
  #MSE for SNG model
  
  out = ode(y = state0, times = t, func = SNG, parms = par)
  
  return( mean( (log(out[,"s"])-log(s))^2 ,na.rm=T) + mean( (log(exp(par[7])*out[,"n"]+exp(par[8]))-log(amh))^2 ,na.rm=T) )
}


FitSNG = function(s, #dormant follicles ('stem'cells)
                     amh, #amh
                     t, #time in **days**
                     par0 = log(c(p=.0016,k=1e2,r=.02,h=1.5e-5,a=.089/365.25,hill=2,amh_slope=.025,amh_intercept=.02)),
                     state0=c(lns=log(3e5),lnn=log(100)),
                     opts=list(algorithm = "NLOPT_LD_MMA",check_derivatives=TRUE,xtol_rel = 1e-10,ftol_rel = 1e-10, maxeval = 1e4),
                     lb=rep(-15,length(par0)),
                     ub=rep(7,length(par0))
)
{
  #NLOPT_LD_LBFGS #should be better for smooth problems
  #NLOPT_LD_MMA #should be better for sharp discontinuities
  
  #to do:
  #permit different times and lengths for s and amh
  #permit entirely blank amh and s
  #notes:
  #will currently crash if:
  #all values of s or amh are NA
  
  #add small error to time to ensure sorting (deSolve requires unique times!)
  t = t+rnorm(length(t),0,1/24) #1 hour
  #make sure data are sorted by time...
  l = sort.list(t)
  t=t[l]
  amh=amh[l]
  s=s[l]
  
  #add the gradient states
  state0["dsp"] = 0
  state0["dsk"] = 0
  state0["dsr"] = 0
  state0["dsh"] = 0
  state0["dsa"] = 0
  state0["dshill"] = 0
  state0["dnp"] = 0
  state0["dnk"] = 0
  state0["dnr"] = 0
  state0["dnh"] = 0
  state0["dna"] = 0
  state0["dnhill"] = 0
  
  library(nloptr)
  
  
  #return(SNGMSEWGrad(par0,s,amh,t,state0,epsilon=1e-4))
  
  op = nloptr(x0   = par0,
              eval_f = LNSNGMSEWGrad,
              opts = opts,
              s=s,
              amh=amh,
              t=t,
              state0 =state0,
              epsilon=1e-4,
              lb=lb,
              ub=ub
  )
  
  if(!is.null(names(par0))) names(op$solution) = names(par0)
  
  return(op)
  
}

FitSNGOld = function(s, #dormant follicles ('stem'cells)
                  amh, #amh
                  t, #time in **days**
                  par0 = log(c(p=.0016,k=1e2,r=.02,h=1.5e-5,a=.089/365.25,hill=2,amh_slope=.025,amh_intercept=.02)),
                  state0=c(s=3e5,n=100),
                  opts=list(algorithm = "NLOPT_LD_MMA",check_derivatives=TRUE,xtol_rel = 1e-10,ftol_rel = 1e-10, maxeval = 1e4),
                  lb=rep(-15,length(par0)),
                  ub=rep(7,length(par0))
                  )
{
  #NLOPT_LD_LBFGS #should be better for smooth problems
  #NLOPT_LD_MMA #should be better for sharp discontinuities
  
  #to do:
    #permit different times and lengths for s and amh
    #permit entirely blank amh and s
  #notes:
    #will currently crash if:
      #all values of s or amh are NA
  
  #add small error to time to ensure sorting (deSolve requires unique times!)
  t = t+rnorm(length(t),0,1/24) #1 hour
  #make sure data are sorted by time...
  l = sort.list(t)
  t=t[l]
  amh=amh[l]
  s=s[l]
  
  #add the gradient states
  state0["dsp"] = 0
  state0["dsk"] = 0
  state0["dsr"] = 0
  state0["dsh"] = 0
  state0["dsa"] = 0
  state0["dshill"] = 0
  state0["dnp"] = 0
  state0["dnk"] = 0
  state0["dnr"] = 0
  state0["dnh"] = 0
  state0["dna"] = 0
  state0["dnhill"] = 0
  
  library(nloptr)
  

  #return(SNGMSEWGrad(par0,s,amh,t,state0,epsilon=1e-4))

  op = nloptr(x0   = par0,
              eval_f = SNGMSEWGrad,
              opts = opts,
              s=s,
              amh=amh,
              t=t,
              state0 =state0,
              epsilon=1e-4,
              lb=lb,
              ub=ub
              )

  if(!is.null(names(par0))) names(op$solution) = names(par0)
  
  return(op)
  
}

SimSNG = function(par = c(p=.0016,k=1e2,r=.02,h=1.5e-5,a=.089/365.25,hill=2,amh_slope=.1,amh_intercept=.1),
                  t = seq(0,70*365.25,by=7),
                  state0=c(s=3e5,n=0),
                  opts=list(algorithm = "NLOPT_LD_MMA",check_derivatives=TRUE,xtol_rel = 1e-10,ftol_rel = 1e-10, maxeval = 1e4)
)
{
  sim = ode(y = state0, times = t, func = SNG, parms = par)
  sim=data.frame(sim)
  sim[,"amh"] = par[7]*sim[,"n"]+par[8]
  return(sim)
}

SimLNSNG = function(par = c(p=.0016,k=1e2,r=.02,h=1.5e-5,a=.089/365.25,hill=2,amh_slope=.1,amh_intercept=.1),
                  t = seq(0,70*365.25,by=7),
                  state0=c(lns=log(3e5),lnn=log(100)),
                  opts=list(algorithm = "NLOPT_LD_MMA",check_derivatives=TRUE,xtol_rel = 1e-10,ftol_rel = 1e-10, maxeval = 1e4)
)
{
  #uses log scale because safer
  sim = ode(y = state0, times = t, func = LNSNG, parms = par)
  sim=data.frame(sim)
  sim[,"amh"] = par[7]*exp(sim[,"lnn"])+par[8]
  return(sim)
}

SNGMSEWGradt = function(par,s,amh,t,sm,state0,epsilon=1e-5,tmNAValue=0,weights=rep(1,length(t)))
{
  #print("grad called")
  
  #MSE for SNG model
  #out = data.frame(s=rep(state0["s"],length(t)))
  #for (i in 1:length(state0)) out[,names(state0)[i]] = state0[i]
  out = data.frame(s=rep(0,length(t)))
  for (i in 1:length(state0)) out[,names(state0)[i]] = 0
  
  #print(t)
  #print(state0)
  #print(exp(par[1:6]))
  #out0 = ode(y = state0, times = t, func = SNGWGrad, parms = exp(par[1:6]))
  #out0 = tryCatch(ode(y = state0, times = t, func = SNGWGrad, parms = exp(par[1:6])),error=function(e){return(0*out)})
  out0 = tryCatch(ode(y = state0, times = t, func = SNGWGrad, parms = exp(par[1:6])),error=function(e){return(NULL)})
  
  if(is.null(out0))  #chatgpt recommended this over my approach
  {
    warning("failure")
    return(list(objective=1e20,gradient=rep(0,length(par)))) #failure
  }
  
  #print(out0)
  
  #check for failed fits - default to initial value
  #out = data.frame(s=rep(state0["s"],length(s)),n=state0["n"])
  #out[!is.na(out0[,"s"]),"s"] = out0[!is.na(out0[,"s"]),"s"]
  #out[!is.na(out0[,"n"]),"n"] = out0[!is.na(out0[,"n"]),"n"]
  for (i in 1:length(state0)) 
  {
    out[which(!is.na(out0[,names(state0)[i]])),names(state0)[i]] = out0[!is.na(out0[,names(state0)[i]]),names(state0)[i]]
  }
  
  #print(head(out))
  #print(par)
  
  out[,"s"] = out[,"s"]+epsilon
  out[,"n"] = out[,"n"]+epsilon
  s = s + epsilon
  amh = amh+epsilon
  
  
  apr = exp(par[7])*out[,"n"]+exp(par[8])
  e = mean( weights[1]*(log(out[,"s"])-log(s))^2 ,na.rm=T) + mean( weights[2]*(log(apr)-log(amh))^2 ,na.rm=T)
  
  #to do: swap out for a Gompertz
    #the issue here is that on log scale this spreads out too far and on linear scale you get negative thresholds
  xtm = (log(out[,"s"])-exp(par[9]))/exp(par[10])
  prtm= plogis(xtm)
  prtm[is.na(prtm)]=tmNAValue
  e = e + mean(weights[3]*(prtm-sm)^2,na.rm=T)
  
  #print("call")
  #print(mean( weights[1]*(log(out[,"s"])-log(s))^2 ,na.rm=T)/e)
  #print(mean( weights[2]*(log(apr)-log(amh))^2 ,na.rm=T)/e)
  #print(mean(weights[3]*(prtm-sm)^2,na.rm=T)/e)
  
  #print(log(s))
  #print(log(amh))
  #print(out)
  #print(dim(out))
  
  gr = numeric(10)
  #sim parameters
  #gr[1] = mean( 2*(log(out[,"s"])-log(s))*out[,"dsp"]/out[,"s"] ,na.rm=T)*exp(par[1])+
  #  mean( 2*(log(apr)-log(amh))*out[,"dnp"]/apr*exp(par[7]) ,na.rm=T)*exp(par[1])
  #gr[2] = mean( 2*(log(out[,"s"])-log(s))*out[,"dsk"]/out[,"s"] ,na.rm=T)*exp(par[2])+
  #  mean( 2*(log(apr)-log(amh))*out[,"dnk"]/apr*exp(par[7]) ,na.rm=T)*exp(par[2])
  #gr[3] = mean( 2*(log(out[,"s"])-log(s))*out[,"dsr"]/out[,"s"] ,na.rm=T)*exp(par[3])+
  #  mean( 2*(log(apr)-log(amh))*out[,"dnr"]/apr*exp(par[7]) ,na.rm=T)*exp(par[3])
  #gr[4] = mean( 2*(log(out[,"s"])-log(s))*out[,"dsh"]/out[,"s"] ,na.rm=T)*exp(par[4])+
  #  mean( 2*(log(apr)-log(amh))*out[,"dnh"]/apr*exp(par[7]) ,na.rm=T)*exp(par[4])
  #gr[5] = mean( 2*(log(out[,"s"])-log(s))*out[,"dsa"]/out[,"s"] ,na.rm=T)*exp(par[5])+
  #  mean( 2*(log(apr)-log(amh))*out[,"dna"]/apr*exp(par[7]) ,na.rm=T)*exp(par[5])
  #gr[6] = mean( 2*(log(out[,"s"])-log(s))*out[,"dshill"]/out[,"s"] ,na.rm=T)*exp(par[6])+
  #  mean( 2*(log(apr)-log(amh))*out[,"dnhill"]/apr*exp(par[7]) ,na.rm=T)*exp(par[6])
  
  #Gemini code
  # sim parameters (including S-error, AMH-error, and Threshold-error)
  gr[1] = mean( weights[1]*2*(log(out[,"s"])-log(s))*out[,"dsp"]/out[,"s"] ,na.rm=T)*exp(par[1])+
    mean( weights[2]*2*(log(apr)-log(amh))*out[,"dnp"]/apr*exp(par[7]) ,na.rm=T)*exp(par[1])+
    mean( weights[3]*2*(prtm-sm)*dlogis(xtm)*(1/exp(par[10]))*out[,"dsp"]/out[,"s"] ,na.rm=T)*exp(par[1])
  
  gr[2] = mean( weights[1]*2*(log(out[,"s"])-log(s))*out[,"dsk"]/out[,"s"] ,na.rm=T)*exp(par[2])+
    mean( weights[2]*2*(log(apr)-log(amh))*out[,"dnk"]/apr*exp(par[7]) ,na.rm=T)*exp(par[2])+
    mean( weights[3]*2*(prtm-sm)*dlogis(xtm)*(1/exp(par[10]))*out[,"dsk"]/out[,"s"] ,na.rm=T)*exp(par[2])
  
  gr[3] = mean( weights[1]*2*(log(out[,"s"])-log(s))*out[,"dsr"]/out[,"s"] ,na.rm=T)*exp(par[3])+
    mean( weights[2]*2*(log(apr)-log(amh))*out[,"dnr"]/apr*exp(par[7]) ,na.rm=T)*exp(par[3])+
    mean( weights[3]*2*(prtm-sm)*dlogis(xtm)*(1/exp(par[10]))*out[,"dsr"]/out[,"s"] ,na.rm=T)*exp(par[3])
  
  gr[4] = mean( weights[1]*2*(log(out[,"s"])-log(s))*out[,"dsh"]/out[,"s"] ,na.rm=T)*exp(par[4])+
    mean( weights[2]*2*(log(apr)-log(amh))*out[,"dnh"]/apr*exp(par[7]) ,na.rm=T)*exp(par[4])+
    mean( weights[3]*2*(prtm-sm)*dlogis(xtm)*(1/exp(par[10]))*out[,"dsh"]/out[,"s"] ,na.rm=T)*exp(par[4])
  
  gr[5] = mean( weights[1]*2*(log(out[,"s"])-log(s))*out[,"dsa"]/out[,"s"] ,na.rm=T)*exp(par[5])+
    mean( weights[2]*2*(log(apr)-log(amh))*out[,"dna"]/apr*exp(par[7]) ,na.rm=T)*exp(par[5])+
    mean( weights[3]*2*(prtm-sm)*dlogis(xtm)*(1/exp(par[10]))*out[,"dsa"]/out[,"s"] ,na.rm=T)*exp(par[5])
  
  gr[6] = mean( weights[1]*2*(log(out[,"s"])-log(s))*out[,"dshill"]/out[,"s"] ,na.rm=T)*exp(par[6])+
    mean( weights[2]*2*(log(apr)-log(amh))*out[,"dnhill"]/apr*exp(par[7]) ,na.rm=T)*exp(par[6])+
    mean( weights[3]*2*(prtm-sm)*dlogis(xtm)*(1/exp(par[10]))*out[,"dshill"]/out[,"s"] ,na.rm=T)*exp(par[6])
  
  #observation parameters for AMH ~ n
  gr[7] =  mean( weights[2]*2*(log(apr)-log(amh))*out[,"n"]*exp(par[7])/apr ,na.rm=T)
  gr[8] =  mean( weights[2]*2*(log(apr)-log(amh))*exp(par[8])/apr ,na.rm=T)
  
  #threshold model
  gr[9]  = mean( weights[3]*2*(prtm-sm)*dlogis(xtm)*(-exp(par[9]-par[10])),na.rm=T)
  gr[10] = mean( weights[3]*2*(prtm-sm)*dlogis(xtm)*(-xtm),na.rm=T)
  
  #print(e)
  #print(gr)
  
  return(list(objective=e,gradient=gr))
}



LNSNGMSEWGradt = function(par,s,amh,t,sm,state0,epsilon=1e-5,tmNAValue=0,weights=rep(1,length(t)))
{
  #print("grad called")
  
  #MSE for SNG model
  #out = data.frame(lns=rep(state0["s"],length(t)))
  #for (i in 1:length(state0)) out[,names(state0)[i]] = state0[i]
  out = data.frame(lns=rep(-10,length(t)))
  for (i in 1:length(state0)) out[,names(state0)[i]] = 0
  
  #print(t)
  #print(state0)
  #print(exp(par[1:6]))
  out0 = ode(y = state0, times = t, func = LNSNGWGrad, parms = exp(par[1:6]))
  #out0 = tryCatch(ode(y = state0, times = t, func = LNSNGWGrad, parms = exp(par[1:6])),error=function(e){return(0*out)})
  #out0 = tryCatch(ode(y = state0, times = t, func = LNSNGWGrad, parms = exp(par[1:6])),error=function(e){return(NULL)})
  
  if(is.null(out0) | nrow(out0) != length(t))  #chatgpt recommended this over my approach
  {
    warning("deSolve failure")
    return(list(objective=1e20,gradient=rep(0,length(par)))) #failure
  }
  
  #print(out0)
  
  #check for failed fits - default to initial value
  for (i in 1:length(state0)) 
  {
    out[which(!is.na(out0[,names(state0)[i]])),names(state0)[i]] = out0[!is.na(out0[,names(state0)[i]]),names(state0)[i]]
  }
  
  #print(head(out))
  #print(par)
  
  
  
  apr = exp(par[7]+out[,"lnn"])+exp(par[8])
  e = mean( weights[1]*(out[,"lns"]-log(s))^2 ,na.rm=T) + mean( weights[2]*(log(apr)-log(amh))^2 ,na.rm=T)
  
  #to do: swap out for a Gompertz
  #the issue here is that on log scale this spreads out too far and on linear scale you get negative thresholds
  xtm = (out[,"lns"]-exp(par[9]))/exp(par[10])
  prtm= plogis(xtm)
  prtm[is.na(prtm)]=tmNAValue
  e = e + mean(weights[3]*(prtm-sm)^2,na.rm=T)
  

  gr = numeric(10)

  
  #Gemini code
  # sim parameters (including S-error, AMH-error, and Threshold-error)
  gr[1] = mean( weights[1]*2*(out[,"lns"]-log(s))*out[,"dsp"] ,na.rm=T)*exp(par[1])+
    mean( weights[2]*2*(log(apr)-log(amh))*out[,"dnp"]/apr*exp(par[7]+out[,"lnn"]) ,na.rm=T)*exp(par[1])+
    mean( weights[3]*2*(prtm-sm)*dlogis(xtm)*(1/exp(par[10]))*out[,"dsp"] ,na.rm=T)*exp(par[1])
  
  gr[2] = mean( weights[1]*2*(out[,"lns"]-log(s))*out[,"dsk"] ,na.rm=T)*exp(par[2])+
    mean( weights[2]*2*(log(apr)-log(amh))*out[,"dnk"]/apr*exp(par[7]+out[,"lnn"]) ,na.rm=T)*exp(par[2])+
    mean( weights[3]*2*(prtm-sm)*dlogis(xtm)*(1/exp(par[10]))*out[,"dsk"] ,na.rm=T)*exp(par[2])
  
  gr[3] = mean( weights[1]*2*(out[,"lns"]-log(s))*out[,"dsr"] ,na.rm=T)*exp(par[3])+
    mean( weights[2]*2*(log(apr)-log(amh))*out[,"dnr"]/apr*exp(par[7]+out[,"lnn"]) ,na.rm=T)*exp(par[3])+
    mean( weights[3]*2*(prtm-sm)*dlogis(xtm)*(1/exp(par[10]))*out[,"dsr"] ,na.rm=T)*exp(par[3])
  
  gr[4] = mean( weights[1]*2*(out[,"lns"]-log(s))*out[,"dsh"] ,na.rm=T)*exp(par[4])+
    mean( weights[2]*2*(log(apr)-log(amh))*out[,"dnh"]/apr*exp(par[7]+out[,"lnn"]) ,na.rm=T)*exp(par[4])+
    mean( weights[3]*2*(prtm-sm)*dlogis(xtm)*(1/exp(par[10]))*out[,"dsh"] ,na.rm=T)*exp(par[4])
  
  gr[5] = mean( weights[1]*2*(out[,"lns"]-log(s))*out[,"dsa"] ,na.rm=T)*exp(par[5])+
    mean( weights[2]*2*(log(apr)-log(amh))*out[,"dna"]/apr*exp(par[7]+out[,"lnn"]) ,na.rm=T)*exp(par[5])+
    mean( weights[3]*2*(prtm-sm)*dlogis(xtm)*(1/exp(par[10]))*out[,"dsa"] ,na.rm=T)*exp(par[5])
  
  gr[6] = mean( weights[1]*2*(out[,"lns"]-log(s))*out[,"dshill"] ,na.rm=T)*exp(par[6])+
    mean( weights[2]*2*(log(apr)-log(amh))*out[,"dnhill"]/apr*exp(par[7]+out[,"lnn"]) ,na.rm=T)*exp(par[6])+
    mean( weights[3]*2*(prtm-sm)*dlogis(xtm)*(1/exp(par[10]))*out[,"dshill"] ,na.rm=T)*exp(par[6])
  
  #observation parameters for AMH ~ n
  gr[7] =  mean( weights[2]*2*(log(apr)-log(amh))*exp(par[7]+out[,"lnn"])/apr ,na.rm=T)
  gr[8] =  mean( weights[2]*2*(log(apr)-log(amh))*exp(par[8])/apr ,na.rm=T)
  
  #threshold model
  gr[9]  = mean( weights[3]*2*(prtm-sm)*dlogis(xtm)*(-exp(par[9]-par[10])),na.rm=T)
  gr[10] = mean( weights[3]*2*(prtm-sm)*dlogis(xtm)*(-xtm),na.rm=T)
  
  #print(e)
  #print(gr)
  
  return(list(objective=e,gradient=gr))
}


FitSNGt = function(s, #dormant follicles ('stem'cells)
                  amh, #amh
                  t, #time in **days**
                  sm, #menopause survival curve
                  #wm=1,
                  weights=rep(1,length(t)),
                  tmNAValue=0,
                  par0 = log(c(p=.0016,k=1e2,r=.02,h=1.5e-5,a=.089/365.25,hill=2,amh_slope=.025,amh_intercept=.02,eta=log(1e3),eta_width=log(100))),
                  #state0=c(s=3e5,n=100),
                  state0=c(lns=log(3e5),lnn=log(100)),
                  opts=list(algorithm = "NLOPT_LD_MMA",check_derivatives=TRUE,xtol_rel = 1e-10,ftol_rel = 1e-10, maxeval = 1e4),
                  lb=rep(-15,length(par0)),
                  ub=rep(7,length(par0))
)
{
  #include tm
  
  #NLOPT_LD_LBFGS #should be better for smooth problems
  #NLOPT_LD_MMA #should be better for sharp discontinuities
  
  #to do:
  #permit different times and lengths for s and amh
  #permit entirely blank amh and s
  #notes:
  #will currently crash if:
  #all values of s or amh are NA
  
  #add small error to time to ensure sorting (deSolve requires unique times!)
  t = t+rnorm(length(t),0,1/24) #1 hour
  #make sure data are sorted by time...
  l = sort.list(t)
  t=t[l]
  amh=amh[l]
  s=s[l]
  
  #add the gradient states
  state0["dsp"] = 0
  state0["dsk"] = 0
  state0["dsr"] = 0
  state0["dsh"] = 0
  state0["dsa"] = 0
  state0["dshill"] = 0
  state0["dnp"] = 0
  state0["dnk"] = 0
  state0["dnr"] = 0
  state0["dnh"] = 0
  state0["dna"] = 0
  state0["dnhill"] = 0
  
  library(nloptr)
  
  
  #return(SNGMSEWGrad(par0,s,amh,t,state0,epsilon=1e-4))
  
  op = nloptr(x0   = par0,
              #eval_f = SNGMSEWGradt,
              eval_f = LNSNGMSEWGradt,
              opts = opts,
              s=s,
              amh=amh,
              t=t,
              sm=sm,
              weights=weights,
              tmNAValue=tmNAValue,
              state0 =state0,
              epsilon=1e-4,
              lb=lb,
              ub=ub
  )
  
  if(!is.null(names(par0))) names(op$solution) = names(par0)
  
  return(op)
  
}

SimSNGt = function(par = c(p=.0016,k=1e2,r=.02,h=1.5e-5,a=.089/365.25,hill=2,amh_slope=.1,amh_intercept=.1,eta=1e3,eta_width=100),
                  t = seq(0,70*365.25,by=7),
                  state0=c(s=3e5,n=0),
                  opts=list(algorithm = "NLOPT_LD_MMA",check_derivatives=TRUE,xtol_rel = 1e-10,ftol_rel = 1e-10, maxeval = 1e4)
)
{
  sim = ode(y = state0, times = t, func = SNG, parms = par)
  sim=data.frame(sim)
  sim[,"amh"] = par[7]*sim[,"n"]+par[8]


  sim[,"sm"] = plogis((log(sim[,"s"])-par[9])/par[10])

  return(sim)
}

##SNF MODEL
ode.snf = function(t, state, par,weibull=FALSE,
                   #hyperPar=c(log(5),12.5)
                   hyperPar=c(0,1e3,log(3))
                   ) 
{
  #parameter constraints
    #q must be at least 1/28/fsh days and fsh~1 so q > 0.04, probably closer to 1
  

  
  #S has a real scale
  #N doesn't
  #f doesn't
  #note: all parameters are on the log scale to enforce positivity and promote grid search
  Npar=18
  p =           exp(par[[1]]+par[[1+Npar]]*(t >= par[[1+2*Npar]]))
  r =           exp(par[[2]]+par[[2+Npar]]*(t >= par[[2+2*Npar]]))
  h =           exp(par[[3]]+par[[3+Npar]]*(t >= par[[3+2*Npar]]))
  a =           exp(par[[4]]+par[[4+Npar]]*(t >= par[[4+2*Npar]]))
  hill =        exp(par[[5]]+par[[5+Npar]]*(t >= par[[5+2*Npar]]))
  lnkn =           (par[[6]]+par[[6+Npar]]*(t >= par[[6+2*Npar]]))
  hillf =       exp(par[[7]]+par[[7+Npar]]*(t >= par[[7+2*Npar]]))
  an =          exp(par[[8]]+par[[8+Npar]]*(t >= par[[8+2*Npar]]))
  df =          exp(par[[9]]+par[[9+Npar]]*(t >= par[[9+2*Npar]]))
  q =           exp(par[[10]]+par[[10+Npar]]*(t >= par[[10+2*Npar]]))
  lnnMeno =        (par[[11]]+par[[11+Npar]]*(t >= par[[11+2*Npar]])) #default 
  menoRate =    exp(par[[12]]+par[[12+Npar]]*(t >= par[[12+2*Npar]])) #default 
  lnk =            (par[[13]]+par[[13+Npar]]*(t >= par[[13+2*Npar]])) #default log(100)
  rs0 =         exp(par[[14]]+par[[14+Npar]]*(t >= par[[14+2*Npar]])) #age-independent loss of S #default 0
  rn0 =         exp(par[[15]]+par[[15+Npar]]*(t >= par[[15+2*Npar]])) #age-independent loss of N #default 0
  lnnAPeriod  =    (par[[16]]+par[[16+Npar]]*(t >= par[[16+2*Npar]])) #this can nail down scale of n #default 
  aperiodRate = exp(par[[17]]+par[[17+Npar]]*(t >= par[[17+2*Npar]])) #default
  df2         = exp(par[[18]]+par[[18+Npar]]*(t >= par[[18+2*Npar]])) #new
  
  #log-hazard age dependence
  lnhazardT  = t
  if(weibull) 
  {
    lnhazardT  = log(pmax(.1,t))
  }
  
  #update
  menarcheScale=exp(hyperPar[[3]]) #rate for menarche step
  menarcheRise = (hyperPar[[1]]) #should be ~exp(log(1)) = 1 #TODO CHECK THIS
  tcp          =     hyperPar[[2]]  #should be ~12.5
  
  #I include carrying capacities as part of the amh/inhb scales
  #menarche effect: n should produce less AMH/inhibin b because they don't grow (not enough fsh)
  lnamh = state[["lnn"]] + menarcheRise * (stats::plogis((t - tcp) / menarcheScale) - 1) 
  amh = exp(lnamh)
  #lnamh = state[["lnn"]] #for debug
  lninhb = state[["lnn"]] + menarcheRise * (stats::plogis((t - tcp) / menarcheScale) - 1) 
  
  #how fast you're making n
  lnNRate = log(p)-log(1+exp((lnamh-lnk)*hill))+state[["lns"]]
  
  #approx state of periods based on log(n) and random threshold
  #really this should go off of q*f*N since those are the recruited follicles
  #should this be a sigmoid or something else? e.g. exponential, pexp
  #menostate    = stats::plogis(-(lnFollicleRate-lnnMeno)/menoRate)
  menostate    = stats::plogis(-(lnNRate-lnnMeno)/menoRate) #I think it should be here, this is #missing menses
  
  #update: iterative FSH
  #how fast you're actually prepping follicles
  #problem: this depends on f and f depends on this
    #optimizer is abusing this
  #0th iteration:
  aperiodstate = stats::plogis(-(lnNRate-lnnMeno)/menoRate) #initial approx
  f  = (1+df*aperiodstate+df2*menostate)
  lnFollicleRate = log(q)+state[["lnn"]]-log(1+exp((state[["lnn"]]-lnkn)*hillf))+log(f)
  aperiodstate = stats::plogis(-(lnFollicleRate-lnnAPeriod)/aperiodRate) #anovulation (I think) #missing ovulation / dominant follicle
  #nth iteration:
  for (i in 1:5)
  {
    f  = (1+df*aperiodstate+df2*menostate)
    lnFollicleRate = log(q)+state[["lnn"]]-log(1+exp((state[["lnn"]]-lnkn)*hillf))+log(f)
    aperiodstate = stats::plogis(-(lnFollicleRate-lnnAPeriod)/aperiodRate) 
  }

  #lnp4 = log(q)-log(1+exp((state[["lnn"]]-lnkn)*hillf)) #speed only #drops very quickly
  lnp4 = log(q)-log(1+exp((state[["lnn"]]-lnkn)*hillf)) + log(1-aperiodstate) #speed times prob(ovulation) #looks great
  
  #fsh ~ inhibin A but NOT B:
    #Burger, H. G. et al. Serum inhibins A and B fall differentially as FSH rises in perimenopausal women. Clin. Endocrinol. (Oxf.) 48, 809–813 (1998).
    #ostensibly because inhibin B shortens follicular phase whereas inhibin A <-> short luteal (luteal FSH << follicular FSH)
  #f = 1/(1+exp((state[["lnn"]]-lnkn)*hillf))*(1+df*aperiodstate)
  #f = 1/(1+exp((state[["lnn"]]-lnkn)*hillf))*(1+df*menostate) #depends on inhibin b #doesn't fit
  #use one of these:
  #Hambridge, H. L. et al. The influence of sporadic anovulation on hormone levels in ovulatory cycles. Hum. Reprod. 28, 1687–1694 (2013).
    #E2 changes a lot, FSH changes a little after anovulatory cycle; FSH changes a lot for back to back anovulatory
  #f = (1+df*aperiodstate) #FSH ~ Inhibin B ~ anovulation #hard to get P4 to fit #this is known to be an effect (Hambridge 2013) but it is small
  #f = (1+df*menostate) #FSH ~ waiting time / skipped period #TOO LATE #this should be a huge effect
  #f  = (1+df*aperiodstate+df2*menostate) #maybe they both matter 

  
  
  #without menarche
  #dlns = -p/(1+exp((lnamh-lnk)*hill))-h*exp(a*lnhazardT)-rs0
  #qeff=q/(1+exp((state[["lnn"]]-lnkn)*hillf)) #I put it here to allow compensation
  #dlnn =  p/(1+exp((lnamh-lnk)*hill))*exp(state[["lns"]]-state[["lnn"]])-
  #        r*exp(an*lnhazardT)-qeff*f-rn0
  #update: menarche
  dlns = -p/(1+exp((lnamh-lnk)*hill))-h*exp(a*lnhazardT)-rs0
  qeff=q/(1+exp((state[["lnn"]]-lnkn)*hillf))* (stats::plogis((t - tcp) / menarcheScale) - 1)
  dlnn =  p/(1+exp((lnamh-lnk)*hill))*exp(state[["lns"]]-state[["lnn"]])-
          r*exp(an*lnhazardT)-qeff*f-rn0

  #counters
  dsdeath = h*exp(a*lnhazardT+state[["lns"]])
  dsremoval = rs0
  dnrecruit = exp(lnNRate)
  dndeath = r*exp(an*lnhazardT+state[["lnn"]])
  dfshloss = exp(lnFollicleRate)
  dnremoval = rn0
  
  
  names(f)=NULL
  names(menostate)=NULL
  names(amh)=NULL
  names(lninhb)=NULL
  names(aperiodstate)=NULL
  names(lnFollicleRate)=NULL
  res=list(c(dlns,dlnn,dsdeath,dsremoval,dnrecruit,dndeath,dfshloss,dnremoval),f=f,
           lnamh=lnamh,lninhb=lninhb,lnp4=lnp4,lnFollicleRate=lnFollicleRate,
           aperiodstate=aperiodstate,menostate=menostate,
           lnSDeathRate=log(h)+a*lnhazardT+state[["lns"]], #added
           lnNRate=lnNRate,lnNDeathRate=log(r)+an*lnhazardT+state[["lnn"]] #added
           )
  #names(res)[2]="f"
  return(res)
}


Plot.snf = function(s, #sim object
                    targetAgg=agg0,
                    targetS=wallace,
                    tmRef=gReferenceSurvivalCurveNHANES,
                    anRef=gReferenceAnovulation,
                    ret="grid",
                    epsilon=1e-6,
                    scontrol = NULL #optional control to compare to
                    )
{
  #notes:
    #don't compare to ALL nhanes survival curve, it doesn't make sense
      #because this includes hysterectomy that is NOT low S
  library(gridExtra)
  
  g = list()
  


  #P(anov | !meno) = P(anov,!meno)/P(!meno)
  #s[[1]][,"anov"] = (1-s[[1]][,"menostate"])*s[[1]][,"aperiodstate"] #not menopausal AND non-ovulatory (aperiodstate)
  s[[1]][,"aperiod_and_nomeno"] = (1-s[[1]][,"menostate"])*s[[1]][,"aperiodstate"] #not menopausal AND non-ovulatory (aperiodstate)
  
  
  
  v=c("lns","lnn","menostate","aperiodstate","aperiod_and_nomeno","f","age","lnamh","lnfsh","lnp4")
  aggs = aggregate(s[[1]][,v],by=list(ageCut=round(s[[1]][,"age"])),mean,na.rm=T,drop=F)
  aggs[,sprintf("%ssd",v)] = aggregate(s[[1]][,v],by=list(ageCut=round(s[[1]][,"age"])),sd,na.rm=T,drop=F)[,v]
  aggs[,sprintf("%shigh",v)] = aggregate(s[[1]][,v],by=list(ageCut=round(s[[1]][,"age"])),quantile,probs=pnorm(1),na.rm=T,drop=F)[,v]
  aggs[,sprintf("%slow",v)] = aggregate(s[[1]][,v],by=list(ageCut=round(s[[1]][,"age"])),quantile,probs=pnorm(-1),na.rm=T,drop=F)[,v]
  #aggs[,sprintf("%sse",v)] = aggregate(s[[1]][,v],by=list(ageCut=round(s[[1]][,"age"])),SEM,na.rm=T,drop=F)[,v]
  aggs[,"anov"] = ifelse(1-aggs[,"menostate"] < 1e-8, 1, aggs[,"aperiod_and_nomeno"]/(1-aggs[,"menostate"]))
  aggs[,"anovlow"] = NA
  aggs[,"anovhigh"] = NA
  

  if(!is.null(scontrol))
  {
    scontrol[[1]][,"aperiod_and_nomeno"] = (1-scontrol[[1]][,"menostate"])*scontrol[[1]][,"aperiodstate"] #not menopausal AND non-ovulatory (aperiodstate)
    
    aggc = aggregate(scontrol[[1]][,v],by=list(ageCut=round(scontrol[[1]][,"age"])),mean,na.rm=T,drop=F)
    aggc[,sprintf("%ssd",v)] = aggregate(scontrol[[1]][,v],by=list(ageCut=round(scontrol[[1]][,"age"])),sd,na.rm=T,drop=F)[,v]
    aggc[,sprintf("%shigh",v)] = aggregate(scontrol[[1]][,v],by=list(ageCut=round(scontrol[[1]][,"age"])),quantile,probs=pnorm(1),na.rm=T,drop=F)[,v]
    aggc[,sprintf("%slow",v)] = aggregate(scontrol[[1]][,v],by=list(ageCut=round(scontrol[[1]][,"age"])),quantile,probs=pnorm(-1),na.rm=T,drop=F)[,v]
    #aggc[,sprintf("%sse",v)] = aggregate(scontrol[[1]][,v],by=list(ageCut=round(scontrol[[1]][,"age"])),SEM,na.rm=T,drop=F)[,v]
    aggc[,"anov"] = ifelse(1-aggc[,"menostate"] < 1e-8, 1, aggc[,"aperiod_and_nomeno"]/(1-aggc[,"menostate"]))
    aggc[,"anovlow"] = NA
    aggc[,"anovhigh"] = NA
    
  }
  
  sf = survfit(Surv(s[[2]][,"tm"],event=s[[2]][,"status"])~1)
  plotdf = list()
  plotdf[[1]] = data.frame(t=sf$time,s=sf$surv,lower=sf$lower,upper=sf$upper,group="Sim")
  #plotdf[[1]] = data.frame(t=aggs[,"age"],s=1-aggs[,"menostate"],lower=1-aggs[,"menostate"]-aggs[,"menostatesd"],upper=1-aggs[,"menostate"]+aggs[,"menostatesd"],group="Sim")
  plotdf[[2]] = tmRef[,c("t","s","lower","upper")]
  plotdf[[2]][,"group"]="Reference"
  plotdf[[3]] = data.frame(t=aggs[,c("age")], s=1-aggs[,"menostate"])
  plotdf[[3]][,"lower"]=1-aggs[,"menostatehigh"]
  plotdf[[3]][,"upper"]=1-aggs[,"menostatelow"]
  plotdf[[3]][,"group"]="menostate"
  if(!is.null(scontrol))
  {
    sfc = survfit(Surv(scontrol[[2]][,"tm"],event=scontrol[[2]][,"status"])~1)
    plotdf[[4]] = data.frame(t=sfc$time,s=sfc$surv,lower=sfc$lower,upper=sfc$upper,group="Control")
    #plotdf[[4]] = data.frame(t=aggc[,c("age")], s=1-aggc[,"menostate"])
    #plotdf[[4]][,"lower"]=1-aggc[,"menostatehigh"]
    #plotdf[[4]][,"upper"]=1-aggc[,"menostatelow"]
    plotdf[[4]][,"group"]="Control"
    
    cols = c(Sim="blue",Reference="black",menostate="forestgreen",Control="orange2")
  } else   cols = c(Sim="blue",Reference="black",menostate="forestgreen")
  plotdf=do.call(rbind,plotdf)
  g[[1]] = ggplot(subset(plotdf,group!="Reference"),aes(x=t,y=s,ymin=lower,ymax=upper,colour=group,fill=group))+
    geom_point(data=subset(plotdf,group=="Reference"))+
    geom_line()+
    geom_ribbon(alpha=.3,colour=NA)+
    scale_colour_manual(values=cols)+
    scale_fill_manual(values=cols)+
    labs(x="Age",y="Menopause-free survival")+
    theme_minimal(base_size=14)+
    theme(legend.position=c(.3,.3),
          legend.title=element_blank())
  

  plotdf = list()
  plotdf[[1]] = aggs[,c("age"),drop=F]
  plotdf[[1]][,"prob"] = aggs[,"anov"]
  plotdf[[1]][,"lower"]=aggs[,"anovlow"]
  plotdf[[1]][,"upper"]=aggs[,"anovhigh"]
  plotdf[[1]][,"group"]="Sim"
  #plotdf[[1]] = data.frame(t=aggs[,"age"],s=1-aggs[,"menostate"],lower=1-aggs[,"menostate"]-aggs[,"menostatesd"],upper=1-aggs[,"menostate"]+aggs[,"menostatesd"],group="Sim")
  plotdf[[2]] = anRef[,c("age","prob")]
  plotdf[[2]][,"lower"] = NA
  plotdf[[2]][,"upper"] = NA
  plotdf[[2]][,"group"]="Reference"
  plotdf[[3]] = aggs[,c("age"),drop=F]
  plotdf[[3]][,"prob"] = aggs[,"menostate"]
  plotdf[[3]][,"lower"]=aggs[,"menostatelow"]*NA
  plotdf[[3]][,"upper"]=aggs[,"menostatehigh"]*NA
  plotdf[[3]][,"group"]="menostate"
  plotdf[[4]] = aggs[,c("age"),drop=F]
  plotdf[[4]][,"prob"] = aggs[,"aperiodstate"]
  plotdf[[4]][,"lower"]=aggs[,"aperiodstatelow"]*NA
  plotdf[[4]][,"upper"]=aggs[,"aperiodstatehigh"]*NA
  plotdf[[4]][,"group"]="aperiodstate"
  if(!is.null(scontrol))
  {
    plotdf[[5]] = aggc[,c("age"),drop=F]
    plotdf[[5]][,"prob"] = aggc[,"anov"]
    plotdf[[5]][,"lower"]=aggc[,"anovlow"]
    plotdf[[5]][,"upper"]=aggc[,"anovhigh"]
    plotdf[[5]][,"group"]="Control"
    
    cols = c(Sim="blue",Reference="black",menostate="forestgreen",aperiodstate="purple",Control="orange2")
  } else   cols = c(Sim="blue",Reference="black",menostate="forestgreen",aperiodstate="purple")
    
  plotdf=do.call(rbind,plotdf)
  
  #subset(plotdf,group=="Sim")
  g[[2]] = ggplot(subset(plotdf,group!="Reference"),aes(x=age,y=prob,ymin=lower,ymax=upper,colour=group,fill=group))+
    geom_point(data=subset(plotdf,group=="Reference"))+
    geom_smooth(data=subset(plotdf,group=="Reference"),se = F)+
    geom_line(size=1)+
    geom_ribbon(alpha=.3,colour=NA)+
    scale_colour_manual(values=cols)+
    scale_fill_manual(values=cols)+
    labs(x="Age",y="Anovulation")+
    theme_minimal(base_size=14)+
    theme(legend.position=c(.3,.8),
          legend.title=element_blank())
  
  
  #approximate mean E[lns|not meno]Pr(not meno) ~= E[lns], since E[lns|meno]~=0
  plotdf=list()
  plotdf[[1]] = aggs[,c("age","lns")]
  plotdf[[1]][,"lower"]=aggs[,"lnslow"]
  plotdf[[1]][,"upper"]=aggs[,"lnshigh"]
  plotdf[[1]][,"group"]="Actual"
  plotdf[[2]] = aggs[,c("age","lns")]
  plotdf[[2]][,"lns"] = plotdf[[2]][,"lns"]/(epsilon+1-aggs[,"menostate"])
  plotdf[[2]][,"lower"]=aggs[,"lnslow"]/(epsilon+1-aggs[,"menostatehigh"])
  plotdf[[2]][,"upper"]=aggs[,"lnshigh"]/(epsilon+1-aggs[,"menostatelow"])
  plotdf[[2]][,"group"]="Observed"
  plotdf[[3]] = data.frame(age=targetS[,"age"],lns=log(targetS[,"follicles"]),lower=NA,upper=NA,group="Reference")
  if(!is.null(scontrol))
  {
    plotdf[[4]] = aggc[,c("age","lns")]
    plotdf[[4]][,"lns"] = plotdf[[4]][,"lns"]/(epsilon+1-aggc[,"menostate"])
    plotdf[[4]][,"lower"]=aggc[,"lnslow"]/(epsilon+1-aggc[,"menostatehigh"])
    plotdf[[4]][,"upper"]=aggc[,"lnshigh"]/(epsilon+1-aggc[,"menostatelow"])
    plotdf[[4]][,"group"]="Control"
    
    cols = c(Observed="blue",Actual="forestgreen",Reference="black",Control="orange2")
  } else   cols = c(Observed="blue",Actual="forestgreen",Reference="black")
  
  plotdf=do.call(rbind,plotdf)
  
  #names(cols)=c("Sim","Wallace et al")
  g[[3]] = ggplot(subset(plotdf,group!="Reference"),aes(x=age,y=lns,ymin=lower,ymax=upper,colour=group,fill=group))+
    geom_point(data=subset(plotdf,group=="Reference"))+
    geom_line()+
    geom_ribbon(alpha=.3,colour=NA)+
    scale_colour_manual(values=cols)+
    scale_fill_manual(values=cols)+
    labs(x="Age",y="ln(S) (non-growing follicles)")+
    scale_y_continuous(limits=c(1,14))+
    theme_minimal(base_size=14)+
    theme(legend.position="none")
  

  plotdf=list()
  plotdf[[1]] = aggs[,c("age","lnamh","lnamhlow","lnamhhigh","lnfsh","lnfshlow","lnfshhigh","lnp4","lnp4low","lnp4high")]
  plotdf[[1]][,"group"]="Sim"
  plotdf[[2]] = data.frame(age=targetAgg[,"RIDAGEYR"],
                           lnamh=targetAgg[,"LBXAMH"],lnamhlow=targetAgg[,"LBXAMH"]-targetAgg[,"LBXAMHsd"],lnamhhigh=targetAgg[,"LBXAMH"]+targetAgg[,"LBXAMHsd"],
                           lnfsh=targetAgg[,"LBXFSH"],lnfshlow=targetAgg[,"LBXFSH"]-targetAgg[,"LBXFSHsd"],lnfshhigh=targetAgg[,"LBXFSH"]+targetAgg[,"LBXFSHsd"],
                           lnp4=targetAgg[,"LBXPG4"],lnp4low=targetAgg[,"LBXPG4"]-targetAgg[,"LBXPG4sd"],lnp4high=targetAgg[,"LBXPG4"]+targetAgg[,"LBXPG4sd"],
                           group="Reference")
  if(!is.null(scontrol))
  {
    plotdf[[3]] = aggc[,c("age","lnamh","lnamhlow","lnamhhigh","lnfsh","lnfshlow","lnfshhigh","lnp4","lnp4low","lnp4high")]
    plotdf[[3]][,"group"]="Control"
    
    cols = c(Sim="blue",Reference="black",Control="orange2")
  } else   cols = c(Sim="blue",Reference="black")
  
  
  plotdf=do.call(rbind,plotdf)
  
  #names(cols)=c("Sim","Wallace et al")
  g[[4]] = ggplot(subset(plotdf,group!="Reference"),aes(x=age,y=lnamh,ymin=lnamhlow,ymax=lnamhhigh,colour=group,fill=group))+
    geom_pointrange(data=subset(plotdf,group=="Reference"))+
    geom_line()+
    geom_ribbon(alpha=.3,colour=NA)+
    scale_colour_manual(values=cols)+
    scale_fill_manual(values=cols)+
    labs(x="Age",y="ln(AMH)")+
    theme_minimal(base_size=14)+
    theme(legend.position="none")
  
  g[[5]] = ggplot(subset(plotdf,group!="Reference"),aes(x=age,y=lnfsh,ymin=lnfshlow,ymax=lnfshhigh,colour=group,fill=group))+
    geom_pointrange(data=subset(plotdf,group=="Reference"))+
    geom_line()+
    geom_ribbon(alpha=.3,colour=NA)+
    scale_colour_manual(values=cols)+
    scale_fill_manual(values=cols)+
    labs(x="Age",y="ln(FSH)")+
    theme_minimal(base_size=14)+
    theme(legend.position="none")
  
  
  g[[6]] = ggplot(subset(plotdf,group!="Reference"),aes(x=age,y=lnp4,ymin=lnp4low,ymax=lnp4high,colour=group,fill=group))+
    geom_pointrange(data=subset(plotdf,group=="Reference"))+
    geom_line()+
    geom_ribbon(alpha=.3,colour=NA)+
    scale_colour_manual(values=cols)+
    scale_fill_manual(values=cols)+
    labs(x="Age",y="ln(P4)")+
    theme_minimal(base_size=14)+
    theme(legend.position="none")
  
  

  #return(g)
  
  if(grepl("list",tolower(ret)))
    {
       return(g)
  }
  else
  {
    nrow=2
    ncol=3
    return(marrangeGrob(g,nrow=nrow,ncol=ncol,top=NULL))
  }

}

RMSE.snf = function(s, #sim object 
                targetAgg, #aggregated data
                targetS=wallace, #wallace data
                v = c("lnamh","lnfsh","lnp4"),
                logScale=!(grepl("ln",v)),
                ageCol="age",
                lnsCol="lns",
                vtarget = c("LBXAMH","LBXFSH","LBXPG4"),
                targetAgeCol="RIDAGEYR",
                w="default", #weights
                nsim=100, #max number to fit with
                ageLimits=c(20,60),
                tmRef=gReferenceSurvivalCurveNHANES,
                anRef=gReferenceAnovulation,
                fitCond=TRUE #fit to p(lns| not meno)
)
{
  #correlation across features
  epsilon=1e-6
  
  #age cuts
  targetAgg = targetAgg[targetAgg[,targetAgeCol] >= ageLimits[1] & targetAgg[,targetAgeCol] <= ageLimits[2], ]
  
  
  
  dt = c(diff(targetAgg[,targetAgeCol])/2,median(diff(targetAgg[,targetAgeCol])/2))
  
  df=s[[1]]
  #log scale
  for (j in 1:length(v))
  {
    if(logScale[j]) df[,v[j]] = log(df[,v[j]])
  }
  
  
  if(is.character(w))
  {
    w = c(1, #menopause survival curve
          1, #lns
          1e-4, #anovulation #really hard to fit
          rep(1,length(vtarget)) #1/length(vtarget)
    )
    w=w/sum(w)
  }
  
  #we know each point is not menopausal because they are menstruating
  #P(anov | !meno) = P(anov,!meno)/P(!meno)
  #I think the 2x2 contigency table is the way to do this
  df[,"aperiod_and_nomeno"] = (1-df[,"menostate"])*df[,"aperiodstate"] #not menopausal AND non-ovulatory (aperiodstate)
  
  
  #print(colnames(df))
  
  cuts = c(targetAgg[1,targetAgeCol]-dt[1],targetAgg[,targetAgeCol]+dt)
  #print(colnames(df))
  agg = aggregate(df[,c(ageCol,lnsCol,"menostate","aperiod_and_nomeno",v),drop=F],by=list(ageCut=cut(df[,ageCol],cuts)),mean,na.rm=T,drop=F)
  agg[,"anov"] = ifelse(1-agg[,"menostate"] < 1e-8, 1, agg[,"aperiod_and_nomeno"]/(1-agg[,"menostate"]))
  agg[,"lns_cond"] = agg[,lnsCol]/(1-agg[,"menostate"]+epsilon) #approximate mean E[lns|not meno]Pr(not meno) ~= E[lns], since E[lns|meno]~=0
  
  #menopause
  #option 1. can be problematic due to pileup:
  #sf = survfit(Surv(s[[2]][,"tm"],event=s[[2]][,"status"])~1)
  #inds = do.call(c,lapply(tmRef[,"t"],FindMatchInd,y=sf$time,dropOutOfRange=FALSE))
  #d = w[1]*mean((sf$surv[inds]-tmRef[,"s"])^2,na.rm=T)
  #option 2.
  inds = do.call(c,lapply(tmRef[,"t"],FindMatchInd,y=agg[,"age"],dropOutOfRange=FALSE))
  d = w[1]*mean((1-agg[inds,"menostate"]-tmRef[,"s"])^2,na.rm=T)
  
  #S #E[ln(S) | not ovulatory]
  ## E[lns] ~= smeno * E[lns | not meno]  =>  E[lns | not meno] ~= lns / smeno
  #print(agg)
  inds = do.call(c,lapply(targetS[,"age"],FindMatchInd,y=agg[,ageCol],dropOutOfRange=TRUE))
  if(fitCond)
  {
    #d = d+w[2]*mean((agg[inds,lnsCol]-log(targetS[,"follicles"]))^2,na.rm=T)
    d = d+w[2]*mean((agg[inds,"lns_cond"]-log(targetS[,"follicles"]))^2,na.rm=T)    
  } else
  {
    d = d+w[2]*mean((agg[inds,lnsCol]-log(targetS[,"follicles"]))^2,na.rm=T) 
  }
  
  
  #anovulation
  inds = do.call(c,lapply(anRef[,"age"],FindMatchInd,y=agg[,ageCol],dropOutOfRange=TRUE))
  d = d+w[3]*mean((agg[inds,"anov"]-anRef[,"prob"])^2,na.rm=T)
  
  #NHANES
  for (i in 1:length(vtarget))
  {
    #print(targetAgg[,vtarget[i]])
    #print(agg[,v[i]])
    d = d+w[i+3]*mean((agg[,v[i]]-targetAgg[,vtarget[i]])^2,na.rm=T)
    #print(w[i+2])
    #print(d)
  }
  
  
  return(d)
}


HybridLoss.snf = function(s, #sim object 
                    targetAgg, #aggregated data
                    targetS=wallace, #wallace data
                    v = c("lnamh","lnfsh","lnp4"),
                    logScale=!(grepl("ln",v)),
                    ageCol="age",
                    lnsCol="lns",
                    vtarget = c("LBXAMH","LBXFSH","LBXPG4"),
                    targetAgeCol="RIDAGEYR",
                    w="default", #weights
                    nsim=100, #max number to fit with
                    ageLimits=c(20,60),
                    tmRef=gReferenceSurvivalCurveNHANES,
                    anRef=gReferenceAnovulation,
                    fitCond=TRUE #fit conditional p(lns|not meno)
)
{
  #MSE for everything except tmRef that uses quasibinomial (deviance)
  
  #correlation across features
  epsilon=1e-6
  
  #age cuts
  targetAgg = targetAgg[targetAgg[,targetAgeCol] >= ageLimits[1] & targetAgg[,targetAgeCol] <= ageLimits[2], ]
  
  
  
  dt = c(diff(targetAgg[,targetAgeCol])/2,median(diff(targetAgg[,targetAgeCol])/2))
  
  df=s[[1]]
  #log scale
  for (j in 1:length(v))
  {
    if(logScale[j]) df[,v[j]] = log(df[,v[j]])
  }
  
  
  if(is.character(w))
  {
    w = c(1, #menopause survival curve
          1, #lns
          1e-4, #anovulation #really hard to fit
          rep(1,length(vtarget)) #1/length(vtarget)
    )
    w=w/sum(w)
  }
  
  #we know each point is not menopausal because they are menstruating
  #P(anov | !meno) = P(anov,!meno)/P(!meno)
  #I think the 2x2 contigency table is the way to do this
  df[,"aperiod_and_nomeno"] = (1-df[,"menostate"])*df[,"aperiodstate"] #not menopausal AND non-ovulatory (aperiodstate)
  
  
  #print(colnames(df))
  
  cuts = c(targetAgg[1,targetAgeCol]-dt[1],targetAgg[,targetAgeCol]+dt)
  #print(colnames(df))
  agg = aggregate(df[,c(ageCol,lnsCol,"menostate","aperiod_and_nomeno",v),drop=F],by=list(ageCut=cut(df[,ageCol],cuts)),mean,na.rm=T,drop=F)
  agg[,"anov"] = ifelse(1-agg[,"menostate"] < 1e-8, 1, agg[,"aperiod_and_nomeno"]/(1-agg[,"menostate"]))
  agg[,"lns_cond"] = agg[,lnsCol]/(1-agg[,"menostate"]+epsilon) #approximate mean E[lns|not meno]Pr(not meno) ~= E[lns], since E[lns|meno]~=0
  
  #menopause
  #option 1. can be problematic due to pileup:
  #sf = survfit(Surv(s[[2]][,"tm"],event=s[[2]][,"status"])~1)
  #inds = do.call(c,lapply(tmRef[,"t"],FindMatchInd,y=sf$time,dropOutOfRange=FALSE))
  #d = w[1]*mean((sf$surv[inds]-tmRef[,"s"])^2,na.rm=T)
  #option 2.
  inds = do.call(c,lapply(tmRef[,"t"],FindMatchInd,y=agg[,"age"],dropOutOfRange=FALSE))
  #mse:
  #d = w[1]*mean((1-agg[inds,"menostate"]-tmRef[,"s"])^2,na.rm=T)
  #deviance:
  shat = pmax(epsilon,pmin(1-epsilon,1-agg[inds,"menostate"]))
  s    = pmax(epsilon,pmin(1-epsilon,tmRef[,"s"]))
  d = w[1]*2*mean(s*log(s/shat)+(1-s)*log((1-s)/(1-shat)),na.rm=T)
  
  #S #E[ln(S) | not ovulatory]
  ## E[lns] ~= smeno * E[lns | not meno]  =>  E[lns | not meno] ~= lns / smeno
  #print(agg)
  inds = do.call(c,lapply(targetS[,"age"],FindMatchInd,y=agg[,ageCol],dropOutOfRange=TRUE))
  if(fitCond)
  {
    #d = d+w[2]*mean((agg[inds,lnsCol]-log(targetS[,"follicles"]))^2,na.rm=T)
    d = d+w[2]*mean((agg[inds,"lns_cond"]-log(targetS[,"follicles"]))^2,na.rm=T)    
  } else
  {
    d = d+w[2]*mean((agg[inds,lnsCol]-log(targetS[,"follicles"]))^2,na.rm=T) 
  }

  
  #anovulation
  inds = do.call(c,lapply(anRef[,"age"],FindMatchInd,y=agg[,ageCol],dropOutOfRange=TRUE))
  prhat = pmax(epsilon,pmin(1-epsilon,agg[inds,"anov"]))
  pr    = pmax(epsilon,pmin(1-epsilon,anRef[,"prob"]))
  d = d+w[3]*2*mean(pr*log(pr/prhat)+(1-pr)*log((1-pr)/(1-prhat)),na.rm=T)
  #d = d +w[3]*mean((agg[inds,"anov"]-anRef[,"prob"])^2,na.rm=T)
  
  #NHANES
  for (i in 1:length(vtarget))
  {
    #print(targetAgg[,vtarget[i]])
    #print(agg[,v[i]])
    d = d+w[i+3]*mean((agg[,v[i]]-targetAgg[,vtarget[i]])^2,na.rm=T)
    #print(w[i+2])
    #print(d)
  }
  
  
  return(d)
}

ProbAgg = function(temp,v,cuts,ageCol="age",probCol="menostate",epsilon=1e-6)
{
  #epsilon prevents 0 weights (causes NaNs)
  #ChatGPT code
  #weighted average by probCol
  temp$ageCut <- cut(temp[[ageCol]], cuts)
  temp[,"w0"] <- pmin(1-epsilon,pmax(epsilon,temp[[probCol]])) 
  
  
  agg <- data.frame(ageCut = levels(temp$ageCut))
  #print(agg)
  
  v = unique(c(v,ageCol)) #always include age
  for (j in seq_along(v)) {
    
    #print(v[j])
    den = ifelse(is.na(temp[[v[j]]]), 0, temp[["w0"]])
    #print(den)
    tmp <- data.frame(
      ageCut = temp[["ageCut"]],
      num = temp[[v[j]]] * temp[["w0"]],
      den = den
    )
    
    #print(tmp)
    
    a <- aggregate(
      cbind(num, den) ~ ageCut,
      data = tmp,
      sum,
      na.rm = TRUE,
      drop = FALSE
    )
    
    agg[[v[j]]] <- a$num / a$den
  }
  #agg[is.na(agg[,ageCol]),ageCol] = agg[is.na(agg[,ageCol]),"ageCut"]
  #print(head(agg)) #debug
  return(agg)
}


RMSEByStatus.snf = function(s, #sim object 
                    targetAgg, #aggregated data by status
                    targetS=wallace, #wallace data
                    v = c("lnamh","lnfsh","lnp4"),
                    logScale=!(grepl("ln",v)),
                    ageCol="age",
                    lnsCol="lns",
                    vtarget = c("LBXAMH","LBXFSH","LBXPG4"),
                    weights = sprintf("%sweight",vtarget),
                    targetAgeCol="RIDAGEYR",
                    targetStatusCol="menopause",
                    w="default", #weights
                    nsim=100, #max number to fit with
                    ageLimits=c(20,60),
                    tmRef=gReferenceSurvivalCurveNHANES,
                    anRef=gReferenceAnovulation
)
{
  warning("PROBLEM: this only works with heterogeneity and even then not necessarily, need to think of another way to do this")
  
  
  #age cuts
  targetAgg = targetAgg[targetAgg[,targetAgeCol] >= ageLimits[1] & targetAgg[,targetAgeCol] <= ageLimits[2], ]
  
  
  
  dt = c(diff(targetAgg[,targetAgeCol])/2,median(diff(targetAgg[,targetAgeCol])/2))
  
  df=s[[1]]
  #log scale
  for (j in 1:length(v))
  {
    if(logScale[j]) df[,v[j]] = log(df[,v[j]])
  }
  
  
  if(is.character(w))
  {
    w = c(1, #menopause survival curve
          1, #lns
          1, #anovulation
          rep(1,length(vtarget)) #1/length(vtarget)
    )
    w=w/sum(w)
  }
  
  #we know each point is not menopausal because they are menstruating
  #P(anov | !meno) = P(anov,!meno)/P(!meno)
  #I think the 2x2 contigency table is the way to do this
  df[,"aperiod_and_nomeno"] = (1-df[,"menostate"])*df[,"aperiodstate"] #not menopausal AND non-ovulatory (aperiodstate)
  
  
  #print(colnames(df))
  
  cuts = c(targetAgg[1,targetAgeCol]-dt[1],targetAgg[,targetAgeCol]+dt)
  #print(colnames(df))
  agg = aggregate(df[,c(ageCol,lnsCol,"menostate","aperiod_and_nomeno",v),drop=F],by=list(ageCut=cut(df[,ageCol],cuts)),mean,na.rm=T,drop=F)
  agg[,"anov"] = ifelse(1-agg[,"menostate"] < 1e-8, 1, agg[,"aperiod_and_nomeno"]/(1-agg[,"menostate"]))
  
  #menopause
  #option 1. can be problematic due to pileup:
  #sf = survfit(Surv(s[[2]][,"tm"],event=s[[2]][,"status"])~1)
  #inds = do.call(c,lapply(tmRef[,"t"],FindMatchInd,y=sf$time,dropOutOfRange=FALSE))
  #d = w[1]*mean((sf$surv[inds]-tmRef[,"s"])^2,na.rm=T)
  #option 2.
  inds = do.call(c,lapply(tmRef[,"t"],FindMatchInd,y=agg[,"age"],dropOutOfRange=FALSE))
  d = w[1]*mean((1-agg[inds,"menostate"]-tmRef[,"s"])^2,na.rm=T)
  
  #S
  #print(agg)
  inds = do.call(c,lapply(targetS[,"age"],FindMatchInd,y=agg[,ageCol],dropOutOfRange=TRUE))
  d = d+w[2]*mean((agg[inds,lnsCol]-log(targetS[,"follicles"]))^2,na.rm=T)
  
  #anovulation
  inds = do.call(c,lapply(anRef[,"age"],FindMatchInd,y=agg[,ageCol],dropOutOfRange=TRUE))
  d = d+w[3]*mean((agg[inds,"anov"]-anRef[,"prob"])^2,na.rm=T)
  
  #NHANES
  df[,"notmenostate"] = 1-df[,"menostate"]
  agg0 = ProbAgg(temp = df[, c(ageCol, v, "notmenostate"), drop = FALSE],v=c(ageCol,"notmenostate",v),cuts=cuts,probCol="notmenostate")
  
  agg1 = ProbAgg(temp = df[, c(ageCol, v, "menostate"), drop = FALSE],v=c(ageCol,"menostate",v),cuts=cuts,probCol="menostate")
  

  
  status0 = targetAgg[,targetStatusCol] < .5
  status0[is.na(status0)]=F
  targetAgg0 = targetAgg[status0,,drop=F]
  inds = do.call(c,lapply(agg0[,ageCol],FindMatchInd,y=targetAgg0[,targetAgeCol],dropOutOfRange=TRUE))
  targetAgg0 = targetAgg0[inds,,drop=F]
  
  status1 = targetAgg[,targetStatusCol] > .5
  status1[is.na(status1)]=F
  targetAgg1 = targetAgg[status1,,drop=F]
  inds = do.call(c,lapply(agg1[,ageCol],FindMatchInd,y=targetAgg1[,targetAgeCol],dropOutOfRange=TRUE))
  targetAgg1 = targetAgg1[inds,,drop=F]
  for (i in 1:length(vtarget))
  {
    #print(vtarget[i])
    #print(targetAgg[,vtarget[i]])
    #print(agg[,v[i]])
    #print(targetAgg0[,vtarget[i]])
    #print(mean(targetAgg0[,weights[i]]*(agg0[,v[i]]-targetAgg0[,vtarget[i]])^2,na.rm=T))
    #print(w[i+3])
    d = d+w[i+3]*mean(targetAgg0[,weights[i]]*(agg0[,v[i]]-targetAgg0[,vtarget[i]])^2,na.rm=T)
    
    #print(targetAgg1[,vtarget[i]])
    #print(mean(targetAgg0[,weights[i]]*(agg1[,v[i]]-targetAgg1[,vtarget[i]])^2,na.rm=T))
    d = d+w[i+3]*mean(targetAgg1[,weights[i]]*(agg1[,v[i]]-targetAgg1[,vtarget[i]])^2,na.rm=T)
    #print(w[i+2])
    #print(d)
  }
  
  
  return(d)
}

Fit.snf = function(
                  targetAgg,
                  targetRef=gReferenceSurvivalCurveNHANES,
                  targetS=wallace,
                  timeScale=365.25,
                  t=seq(0,80*timeScale,by=timeScale/4),
                  nsim=1,
                  Ntm=200,
                  statePar0=c(lns=12.7,lnn=log(100),lnssd=.5,lnnsd=0),
                  lbStatePar0=c(statePar0[1:2]-1,.3,0),
                  ubStatePar0=c(statePar0[1:2]+1,1,1),
                  fixStatePar=rep(T,4),
                  obsPar0=c(amh=-5,fsh=1.5,p4=3),
                  lbObsPar0=obsPar0-2,
                  ubObsPar0=obsPar0+2,
                  fixObsPar=rep(T,length(obsPar0)),
                  dynPar0 = log(c(p=.0016,r=0.02,h=1.5e-5,a=.089/365.25,hill=2,kn=400,hillf=2,an=1e-10,
                              df=10,q=8e-3,nMeno=.15,menoRate=1.6,k=100,rs0=1e-10,rn0=1e-10,aPeriod=2,aPeriodRate=1.4,df2=1e-10)),
                  lbDynPar0 = dynPar0-2,
                  ubDynPar0 = dynPar0+2,
                  fixDynPar = c(p=F,r=F,h=F,a=T,hill=T,kn=F,hillf=T,an=T,
                                df=T,q=F,nMeno=T,menoRate=T,k=T,rs0=T,rn0=T,aPeriod=T,aPeriodRate=T,df2=T),
                  dDynPar0=rep(0,length(dynPar0)),
                  lbDDynPar0=rep(-2,length(dDynPar0)),
                  ubDDynPar0=rep(2,length(dDynPar0)),
                  fixDDynPar = rep(T,length(dDynPar0)),
                  tDynPar0 = rep(0,length(dynPar0)),
                  lbTDynPar0=rep(0,length(tDynPar0)),
                  ubTDynPar0=rep(60,length(tDynPar0)),
                  fixTDynPar = rep(T,length(tDynPar0)),
                  optimizer=c("NLOPT_GN_MLSL","NLOPT_LN_BOBYQA"), #NLOPT_GN_MLSL_LDS
                  maxeval=c(3e2,3e2),
                  rmseWeights=c(1,1,1,1,1,1),
                  includeSim=TRUE,
                  fixedSeed=TRUE,
                  weibull=FALSE,
                  hyperPar=c(0,1e4,log(3)),
                  lossFunction=RMSE.snf,
                  mc.cores=1
                  )
{
  #notes:
    #uses aggregated data, not by status
  
  #3 parameter types:
    #1. dynamical ode parameters
    #2. dynamical state parameters
    #3. observation parameters
  
  #optimizer="NLOPT_LN_NELDERMEAD"
  #optimizer="NLOPT_GN_ISRES"
  #optimizer="NLOPT_LN_COBYLA"
  #optimizer="NLOPT_LN_BOBYQA" #fast
  #optimizer=c("NLOPT_LD_AUGLAG","NLOPT_LN_BOBYQA")
  
  #globals
  Nstate=length(statePar0)
  Nobs=length(obsPar0)
  Ndyn=length(dynPar0)
  
  #figure out which parameters are fixed and which aren't
  defaultPar=c(statePar0,obsPar0,dynPar0,dDynPar0,tDynPar0)
  varyInds=which(!c(fixStatePar,fixObsPar,fixDynPar,fixDDynPar,fixTDynPar))
  
  Obj = function(par)
  {
    p = defaultPar
    p[varyInds]=par
    statePar=p[1:Nstate]
    obsPar  =p[1:Nobs+Nstate]
    dynPar  =p[1:Ndyn+Nobs+Nstate]
    dDynPar =p[1:Ndyn+Ndyn+Nobs+Nstate]
    tDynPar =p[1:Ndyn+2*Ndyn+Nobs+Nstate]
    st=c(lns=statePar[1],lnn=statePar[2],sdeath=0,sremoval=0,nrecruit=0,ndeath=0,fshloss=0,nremoval=0)
    names(st)=c("lns","lnn","sdeath","sremoval","nrecruit","ndeath","fshloss","nremoval")
    if(fixedSeed) set.seed(1234)
    s=tryCatch(Sim.snf(state0=st,
             par=dynPar,
             dpar=dDynPar,
             td=tDynPar,
             hetSD = c(statePar[3:4]),
             amhPar=obsPar[1],
             minAMH=-4,
             fshPar=obsPar[2],
             minP4=1,
             p4Par=obsPar[3],
             timeScale=timeScale,
             t = t,
             n=nsim,
             Ntm=Ntm,
             mc.cores=mc.cores,
             hyperPar=hyperPar,
             weibull=weibull
    ),error=function(e){return(NA)})
    #if(all(is.na(s)) | sum(!is.na(s[[1]][,"lns"])) < 3) return(1e10) #sim failed
    if(all(is.na(s))) return(1e10) #sim failed
    #s[[1]][,"lnamh"]=pmax(-4,s[[1]][,"lnn"]+obsPar[1])
    #s[[1]][,"lnfsh"]=log(s[[1]][,"f"])+obsPar[2]
    #s[[1]][,"lnp4"] =pmax(1,s[[1]][,"lnFollicleRate"]+obsPar[3])
    #print(colnames(s[[1]]))
    #print(head(s[[1]]))
    #print(head(s[[2]]))
    
    #set default values - in case ode silently failed
    s[[1]][is.na(s[[1]][,"lnamh"]),"lnamh"] = -1
    s[[1]][is.na(s[[1]][,"lnfsh"]),"lnfsh"] = -1
    s[[1]][is.na(s[[1]][,"lnp4"]),"lnp4"] = -1
    
    r = lossFunction(s,targetAgg = targetAgg,targetS = targetS,w=rmseWeights,tmRef = targetRef) 
    #r = RMSE.snf(s,targetAgg = targetAgg,targetS = targetS,w=rmseWeights,tmRef = targetRef) #fits mean #n=1
    #r = WassersteinByAge(s,targetAggQ = nhanesRefQ,w=c(1,1,1,1)) #fit quantiles #needs n>1 #looks good
    return(r)
  }
  

  opts = list(algorithm = optimizer,xtol_rel = 1e-6,maxeval = maxeval,print_level=0) 
  if(length(optimizer)>1)
  {
    opts = list( algorithm = optimizer[1],maxeval = maxeval[1],xtol_rel = 1e-6,
                 local_opts = list(algorithm = optimizer[2],xtol_rel = 1e-6,maxeval = maxeval[2]) ) 
  }
  
  par0=defaultPar[varyInds]
  lb=c(lbStatePar0,lbObsPar0,lbDynPar0,lbDDynPar0,lbTDynPar0)[varyInds]
  ub=c(ubStatePar0,ubObsPar0,ubDynPar0,ubDDynPar0,ubTDynPar0)[varyInds]
  #print(length(par0))
  #print(length(lb))
  #print(length(ub))
  #print(defaultPar)
  op = nloptr::nloptr(
    x0 = par0,
    eval_f = Obj,
    lb=lb,ub=ub,
    opts = opts
  )
  results = list(op=op)
  results$par = list(defaultPar=defaultPar,varyInds=varyInds,par0=par0,lb=lb,ub=ub)
  p=defaultPar
  p[varyInds]=op$solution
  statePar=p[1:Nstate]
  obsPar  =p[1:Nobs+Nstate]
  dynPar  =p[1:Ndyn+Nobs+Nstate]
  dDynPar =p[1:Ndyn+Nobs+Nstate+Ndyn]
  tDynPar =p[1:Ndyn+Nobs+Nstate+2*Ndyn]
  results$fitPar=list(statePar=statePar,obsPar=obsPar,dynPar=dynPar,
                      dDynPar=dDynPar,tDynPar=tDynPar,timeScale=timeScale,weibull=weibull)
  if(includeSim)
  {
    results$sim = tryCatch(Sim.snf(results),error=function(e){return(e)})
  }
  results$lossFunction=lossFunction
  results$hyperPar=hyperPar
  
  return(results)
}

Sim.snf = function(fit=NULL,
                   state0=c(lns=12.7,lnn=log(100),sdeath=0,sremoval=0,nrecruit=0,ndeath=0,fshloss=0,nremoval=0), 
                   #par = log(c(p=.0016,r=0.02,h=1.5e-5,a=.089/365.25,hill=2,kn=400,hillf=2,an=1e-10,
                   #                df=10,q=8e-3,nMeno=.15,menoRate=1.6,k=100,rs0=1e-10,rn0=1e-10,aPeriod=2,aPeriodRate=1.4)),
                   par = log(c(p=.0016,r=0.02,h=1.5e-5,a=.089/365.25,hill=2,kn=400,hillf=2,an=1e-10,
                                df=10,q=1e-2,nMeno=.001,menoRate=1,k=100,rs0=1e-10,rn0=1e-10,aPeriod=.01,aPeriodRate=1,df2=1e-10)),
                   dpar=rep(0,length(par)), #change in parameter
                   td=rep(0,length(par)), #age at which parameter changed
                   weibull=FALSE,
                   hyperPar=c(0,1e4,log(3)),#c(log(1),12.5)
                   timeScale=365.25,
                   t = seq(0,80*timeScale,by=timeScale),
                   n=100, #heterogeneity
                   hetSD = c(.5,0),
                   amhPar=-5,
                   minAMH=-4,
                   fshPar=1.5,
                   minP4=1,
                   p4Par=3,
                   Ntm=50+150*(n<1.01), #number of tm per sim
                   minAge=2, #drop data below this
                   dropOutOfRange=F, #for tm
                   mc.cores=1,
                   transformObs=TRUE, #automatically change observables using parameters
                   RAND=NULL #optional random number N(0,1)
)
{
  #notes:
  #you'll get pileup at min(t) and max(t) for tm because menostate doesn't go exactly [0,1]
  #set dropOutOfRange=TRUE to get an ad hoc fix

  if(!is.null(fit))
  {
    state0=c(fit$fitPar$statePar[1:2],rep(0,6))
    names(state0)=c("lns","lnn","sdeath","sremoval","nrecruit","ndeath","fshloss","nremoval")
    hetSD=fit$fitPar$statePar[3:4]
    amhPar=fit$fitPar$obsPar[1]
    fshPar=fit$fitPar$obsPar[2]
    p4Par=fit$fitPar$obsPar[3]
    par =fit$fitPar$dynPar
    dpar=fit$fitPar$dDynPar
    td  =fit$fitPar$tDynPar
    timeScale=fit$fitPar$timeScale
    weibull=fit$fitPar$weibull
    hyperPar=fit$hyperPar
  }

  if(is.null(RAND)) RAND =rnorm(n,0,1)
  
  if(mc.cores > 1 & n > 1)
  {
    #not fully validated but looks good
    #for some reason set.seed() isn't giving exactly the same results (???)
    library(parallel)
    l = list()
    l[[1]] = state0
    for (i in 2:n)
    {
      st =state0
      st[1] = RAND[i]*hetSD[1]+state0[1]
      st[2] = rnorm(1,state0[2],hetSD[2])
      l[[i]] = st
    }
    MCFUN = function(st0)
    {
      return(Sim.snf(state0=st0,
                      par=par,
                      dpar=dpar, #change in parameter
                      td=td, #age at which parameter changed
                      t = t, #spacing shouldn't matter
                      n=1, #heterogeneity
                      hetSD = hetSD, #lns,lnn,rmin #min to get some heterogeneity in timing
                      amhPar=amhPar,
                      minAMH=minAMH,
                      fshPar=fshPar,
                      p4Par=p4Par,
                      minP4=minP4,
                      Ntm=Ntm, #number of tm per sim
                      dropOutOfRange=dropOutOfRange,
                     transformObs=transformObs,
                     hyperPar=hyperPar,
                      mc.cores=1))
    }
    
    res = mclapply(l,MCFUN,mc.cores=mc.cores)
    out = list()
    tm = list()
    for (i in 1:length(res))
    {
      out[[i]] = res[[i]][[1]]
      tm[[i]]  = res[[i]][[2]]
    }
    out = do.call(rbind,out)
    tm = do.call(rbind,tm)
    
    return(list(df=out,tm=tm))
    #return("mc.cores > 1 not yet supported (to do using recursion!)")
  }
  
  st = state0
  out = ode(y = st, times = t, func = ode.snf, parms = c(par,dpar,td),weibull=weibull,hyperPar=hyperPar)
  out = data.frame(out)
  out[,"age"]=out[,"time"]/timeScale
  out[,"run"]=1
  out = subset(out,age >= minAge)

  
  tm = data.frame(lns0=as.numeric(st[1]),lnn0=as.numeric(st[2]),tm=rep(NA_real_,Ntm),run=1)
  tm[,"tm"] = out[do.call(c,lapply(runif(nrow(tm),0,1),FindMatchInd,y=out[,"menostate"],dropOutOfRange=dropOutOfRange)),"age"]
  tm[,"last_age"] = max(out[,"age"],na.rm=T)
  
  if(n<=1)
  {
    #add log amh/fsh
    if(transformObs)
    {
      out[,"lnamh"]=pmax(minAMH,out[,"lnamh"]+amhPar)
      out[,"lnfsh"]=log(out[,"f"])+fshPar
      #out[,"lnp4"] =pmax(minP4,out[,"lnFollicleRate"]+p4Par)
      out[,"lnp4"] =pmax(minP4,out[,"lnp4"]+p4Par)
    } else
    {
      out[,"lnfsh"] = log(out[,"f"])
    }

    
    #add censorship
    tm[,"status"] = 1*!is.na(tm[,"tm"])
    tm[is.na(tm[,"tm"]),"tm"] = tm[is.na(tm[,"tm"]),"last_age"]
    
    return(list(df=out,tm=tm))
  } else
  {
    tm  = list(tm)
    out = list(out)
    for (i in 2:n)
    {
      
      st[1] = RAND[i]*hetSD[1]+state0[1] #rnorm(1,state0[1],hetSD[1])
      st[2] = rnorm(1,state0[2],hetSD[2])
      out[[i]] = ode(y = st, times = t, func = ode.snf, parms = c(par,dpar,td),weibull=weibull,hyperPar=hyperPar)
      out[[i]] = data.frame(out[[i]])
      out[[i]][,"age"]=out[[i]][,"time"]/timeScale
      out[[i]][,"run"]=i
      out[[i]] = subset(out[[i]],age >= minAge)
      
      
      tm[[i]] = data.frame(lns0=as.numeric(st[1]),lnn0=as.numeric(st[2]),tm=rep(NA_real_,Ntm),run=i)
      tm[[i]][,"tm"] = out[[i]][do.call(c,lapply(runif(nrow(tm[[i]]),0,1),FindMatchInd,y=out[[i]][,"menostate"],dropOutOfRange=dropOutOfRange)),"age"]
      tm[[i]][,"last_age"] = max(out[[i]][,"age"],na.rm=T)
    }
    out = do.call(rbind,out)
    tm = do.call(rbind,tm)
    
    if(transformObs)
    {
      out[,"lnamh"]=pmax(minAMH,out[,"lnamh"]+amhPar)
      out[,"lnfsh"]=log(out[,"f"])+fshPar
      #out[,"lnp4"] =pmax(minP4,out[,"lnFollicleRate"]+p4Par)
      out[,"lnp4"] =pmax(minP4,out[,"lnp4"]+p4Par)
    } else {
      out[,"lnfsh"]=log(out[,"f"])
    }
    
    #add censorship
    tm[,"status"] = 1*!is.na(tm[,"tm"])
    tm[is.na(tm[,"tm"]),"tm"] = tm[is.na(tm[,"tm"]),"last_age"]
    
    return(list(df=out,tm=tm))
  }
  
}

###END SNF MODEL

###original SNF model - where FSH gets info fomr menopause, not missing period
ode.snf0 = function(t, state, par) 
{
  #S has a real scale
  #N doesn't
  #f doesn't
  #note: all parameters are on the log scale to enforce positivity and promote grid search
  Npar=15
  p=         exp(par[1]+par[1+Npar]*(t >= par[1+2*Npar]))
  r=         exp(par[2]+par[2+Npar]*(t >= par[2+2*Npar]))
  h=         exp(par[3]+par[3+Npar]*(t >= par[3+2*Npar]))
  a=         exp(par[4]+par[4+Npar]*(t >= par[4+2*Npar]))
  hill=      exp(par[5]+par[5+Npar]*(t >= par[5+2*Npar]))
  lnkn=         (par[6]+par[6+Npar]*(t >= par[6+2*Npar]))
  hillf=     exp(par[7]+par[7+Npar]*(t >= par[7+2*Npar]))
  an=        exp(par[8]+par[8+Npar]*(t >= par[8+2*Npar]))
  df=        exp(par[9]+par[9+Npar]*(t >= par[9+2*Npar]))
  q=         exp(par[10]+par[10+Npar]*(t >= par[10+2*Npar]))
  lnsMeno=      (par[11]+par[11+Npar]*(t >= par[11+2*Npar])) #default log(20)
  menoRate=  exp(par[12]+par[12+Npar]*(t >= par[12+2*Npar])) #default 2
  lnk =         (par[13]+par[13+Npar]*(t >= par[13+2*Npar])) #default log(100)
  rs0 =      exp(par[14]+par[14+Npar]*(t >= par[14+2*Npar])) #age-independent loss of S #default 0
  rn0 =      exp(par[15]+par[15+Npar]*(t >= par[15+2*Npar])) #age-independent loss of S #default 0
  
  #I include carrying capacities as part of the amh/inhb scales
  lnamh = state[["lnn"]]
  amh   = exp(lnamh)
  #lnamh = state[["lnn"]] #for debug
  lninhb = state[["lnn"]]
  
  #approx meno state based on log(s) and random threshold
  menostate = Sigmoid(-(state[["lns"]]-lnsMeno)/menoRate)
  
  #f = 1/(1+exp((state[["lnn"]]-lnkn)*hillf))*(1+df*menostate) #update: move inhibin to q since it is compensating by shortening follicular length
  qeff = q/(1+exp((state[["lnn"]]-lnkn)*hillf))
  f = 1+df*menostate
  
  dlns = -p/(1+exp((lnamh-lnk)*hill))-h*exp(a*t)-rs0
  dlnn =  p/(1+exp((lnamh-lnk)*hill))*exp(state[["lns"]]-state[["lnn"]])-r*exp(an*t)-qeff*f-rn0
  
  
  dsdeath = h*exp(a*t+state[["lns"]])
  dsremoval = rs0
  dndeath = r*exp(an*t+state[["lnn"]])
  dfshloss = q*f*exp(state[["lnn"]])
  dnremoval = rn0
  
  
  names(f)=NULL
  names(menostate)=NULL
  names(amh)=NULL
  names(lninhb)=NULL
  names(menostate)=NULL
  res=list(c(dlns,dlnn,dsdeath,dsremoval,dndeath,dfshloss,dnremoval),f=f,lnamh=lnamh,lninhb=lninhb,menostate=menostate)
  #names(res)[2]="f"
  return(res)
}


Plot.snf0 = function(s, #sim object
                     targetS=wallace,
                     tmRef=gReferenceSurvivalCurveNHANES
)
{
  #notes:
  #don't compare to ALL nhanes survival curve, it doesn't make sense
  #because this includes hysterectomy that is NOT low S
  library(gridExtra)
  
  g = list()
  
  
  v=c("lns","lnn","menostate","f","age","lnamh","lnfsh")
  aggs = aggregate(s[[1]][,v],by=list(ageCut=round(s[[1]][,"age"])),mean,na.rm=T,drop=F)
  aggs[,sprintf("%ssd",v)] = aggregate(s[[1]][,v],by=list(ageCut=round(s[[1]][,"age"])),sd,na.rm=T,drop=F)[,v]
  aggs[,sprintf("%shigh",v)] = aggregate(s[[1]][,v],by=list(ageCut=round(s[[1]][,"age"])),quantile,probs=pnorm(1),na.rm=T,drop=F)[,v]
  aggs[,sprintf("%slow",v)] = aggregate(s[[1]][,v],by=list(ageCut=round(s[[1]][,"age"])),quantile,probs=pnorm(-1),na.rm=T,drop=F)[,v]
  #aggs[,sprintf("%sse",v)] = aggregate(s[[1]][,v],by=list(ageCut=round(s[[1]][,"age"])),SEM,na.rm=T,drop=F)[,v]
  
  
  sf = survfit(Surv(s[[2]][,"tm"],event=s[[2]][,"status"])~1)
  plotdf = list()
  plotdf[[1]] = data.frame(t=sf$time,s=sf$surv,lower=sf$lower,upper=sf$upper,group="Sim")
  #plotdf[[1]] = data.frame(t=aggs[,"age"],s=1-aggs[,"menostate"],lower=1-aggs[,"menostate"]-aggs[,"menostatesd"],upper=1-aggs[,"menostate"]+aggs[,"menostatesd"],group="Sim")
  plotdf[[2]] = tmRef[,c("t","s","lower","upper")]
  plotdf[[2]][,"group"]="Reference"
  plotdf[[3]] = data.frame(t=aggs[,c("age")], s=1-aggs[,"menostate"])
  plotdf[[3]][,"lower"]=1-aggs[,"menostatehigh"]
  plotdf[[3]][,"upper"]=1-aggs[,"menostatelow"]
  plotdf[[3]][,"group"]="menostate"
  plotdf=do.call(rbind,plotdf)
  cols = c(Sim="blue",Reference="black",menostate="forestgreen")
  g[[1]] = ggplot(subset(plotdf,group!="Reference"),aes(x=t,y=s,ymin=lower,ymax=upper,colour=group,fill=group))+
    geom_point(data=subset(plotdf,group=="Reference"))+
    geom_line()+
    geom_ribbon(alpha=.3,colour=NA)+
    scale_colour_manual(values=cols)+
    scale_fill_manual(values=cols)+
    labs(x="Age",y="Menopause-free survival")+
    theme_minimal(base_size=14)+
    theme(legend.position=c(.3,.3),
          legend.title=element_blank())
  
  plotdf=list()
  plotdf[[1]] = aggs[,c("age","lns")]
  plotdf[[1]][,"lower"]=aggs[,"lnslow"]
  plotdf[[1]][,"upper"]=aggs[,"lnshigh"]
  plotdf[[1]][,"group"]="Sim"
  plotdf[[2]] = data.frame(age=targetS[,"age"],lns=log(targetS[,"follicles"]),lower=NA,upper=NA,group="Reference")
  plotdf=do.call(rbind,plotdf)
  cols = c(Sim="blue",Reference="black")
  #names(cols)=c("Sim","Wallace et al")
  g[[2]] = ggplot(subset(plotdf,group=="Sim"),aes(x=age,y=lns,ymin=lower,ymax=upper,colour=group,fill=group))+
    geom_point(data=subset(plotdf,group=="Reference"))+
    geom_line()+
    geom_ribbon(alpha=.3,colour=NA)+
    scale_colour_manual(values=cols)+
    scale_fill_manual(values=cols)+
    labs(x="Age",y="ln(S) (non-growing follicles)")+
    scale_y_continuous(limits=c(1,NA))+
    theme_minimal(base_size=14)+
    theme(legend.position="none")
  
  
  plotdf=list()
  plotdf[[1]] = aggs[,c("age","lnamh","lnamhlow","lnamhhigh","lnfsh","lnfshlow","lnfshhigh")]
  plotdf[[1]][,"group"]="Sim"
  plotdf[[2]] = data.frame(age=agg0[,"RIDAGEYR"],
                           lnamh=agg0[,"LBXAMH"],lnamhlow=agg0[,"LBXAMH"]-agg0[,"LBXAMHsd"],lnamhhigh=agg0[,"LBXAMH"]+agg0[,"LBXAMHsd"],
                           lnfsh=agg0[,"LBXFSH"],lnfshlow=agg0[,"LBXFSH"]-agg0[,"LBXFSHsd"],lnfshhigh=agg0[,"LBXFSH"]+agg0[,"LBXFSHsd"],
                           group="Reference")
  plotdf=do.call(rbind,plotdf)
  cols = c(Sim="blue",Reference="black")
  #names(cols)=c("Sim","Wallace et al")
  g[[3]] = ggplot(subset(plotdf,group=="Sim"),aes(x=age,y=lnamh,ymin=lnamhlow,ymax=lnamhhigh,colour=group,fill=group))+
    geom_pointrange(data=subset(plotdf,group=="Reference"))+
    geom_line()+
    geom_ribbon(alpha=.3,colour=NA)+
    scale_colour_manual(values=cols)+
    scale_fill_manual(values=cols)+
    labs(x="Age",y="ln(AMH)")+
    theme_minimal(base_size=14)+
    theme(legend.position="none")
  
  g[[4]] = ggplot(subset(plotdf,group=="Sim"),aes(x=age,y=lnfsh,ymin=lnfshlow,ymax=lnfshhigh,colour=group,fill=group))+
    geom_pointrange(data=subset(plotdf,group=="Reference"))+
    geom_line()+
    geom_ribbon(alpha=.3,colour=NA)+
    scale_colour_manual(values=cols)+
    scale_fill_manual(values=cols)+
    labs(x="Age",y="ln(FSH)")+
    theme_minimal(base_size=14)+
    theme(legend.position="none")
  
  #return(g)
  
  
  nrow=2
  ncol=2
  return(marrangeGrob(g,nrow=nrow,ncol=ncol,top=NULL))
}

RMSE.snf0 = function(s, #sim object 
                     targetAgg, #aggregated data
                     targetS=wallace, #wallace data
                     v = c("lnamh","lnfsh"),
                     logScale=!(grepl("ln",v)),
                     ageCol="age",
                     lnsCol="lns",
                     vtarget = c("LBXAMH","LBXFSH"),
                     targetAgeCol="RIDAGEYR",
                     w="default", #weights
                     nsim=100, #max number to fit with
                     ageLimits=c(20,60),
                     tmRef=gReferenceSurvivalCurveNHANES
)
{
  #correlation across features
  
  
  #age cuts
  targetAgg = targetAgg[targetAgg[,targetAgeCol] >= ageLimits[1] & targetAgg[,targetAgeCol] <= ageLimits[2], ]
  
  
  
  dt = c(diff(targetAgg[,targetAgeCol])/2,median(diff(targetAgg[,targetAgeCol])/2))
  
  df=s[[1]]
  #log scale
  for (j in 1:length(v))
  {
    if(logScale[j]) df[,v[j]] = log(df[,v[j]])
  }
  
  
  if(is.character(w))
  {
    w = c(1e1, #menopause survival curve
          1e-1, #lns
          rep(1,length(vtarget)) #1/length(vtarget)
    )
    w=w/sum(w)
  }
  
  
  
  
  cuts = c(targetAgg[1,targetAgeCol]-dt[1],targetAgg[,targetAgeCol]+dt)
  agg = aggregate(df[,c(ageCol,lnsCol,"menostate",v),drop=F],by=list(ageCut=cut(df[,ageCol],cuts)),mean,na.rm=T,drop=F)
  
  #menopause
  #menopause
  #option 1. can be problematic due to pileup:
  #sf = survfit(Surv(s[[2]][,"tm"],event=s[[2]][,"status"])~1)
  #inds = do.call(c,lapply(tmRef[,"t"],FindMatchInd,y=sf$time,dropOutOfRange=FALSE))
  #d = w[1]*mean((sf$surv[inds]-tmRef[,"s"])^2,na.rm=T)
  #option 2.
  inds = do.call(c,lapply(tmRef[,"t"],FindMatchInd,y=agg[,"age"],dropOutOfRange=FALSE))
  d = w[1]*mean((1-agg[inds,"menostate"]-tmRef[,"s"])^2,na.rm=T)
  
  #S
  inds = do.call(c,lapply(targetS[,"age"],FindMatchInd,y=agg[,ageCol],dropOutOfRange=TRUE))
  d = d+w[2]*mean((agg[inds,lnsCol]-log(targetS[,"follicles"]))^2,na.rm=T)
  
  
  #NHANES
  for (i in 1:length(vtarget))
  {
    
    d = d+w[i+2]*mean((agg[,v[i]]-targetAgg[,vtarget[i]])^2,na.rm=T)
    #print(d)
  }
  
  
  return(d)
}

Fit.snf0 = function(
    targetAgg,
    targetRef=gReferenceSurvivalCurveNHANES,
    targetS=wallace,
    t=seq(0,80*365.25,by=90),
    nsim=1,
    Ntm=200,
    statePar0=c(lns=12.7,lnn=log(100),lnssd=.5,lnnsd=0),
    lbStatePar0=c(statePar0[1:2]-1,.3,0),
    ubStatePar0=c(statePar0[1:2]+1,1,1),
    fixStatePar=rep(T,4),
    obsPar0=c(amh=-5,fsh=1.5),
    lbObsPar0=obsPar0-2,
    ubObsPar0=obsPar0+2,
    fixObsPar=rep(T,2),
    dynPar0 = log(c(p=.0016,r=0.02,h=1.5e-5,a=.089/365.25,hill=2,kn=400,hillf=2,an=1e-10,
                    df=10,q=8e-3,sMeno=20,menoRate=2,k=100,rs0=1e-10,rn0=1e-10)),
    lbDynPar0 = dynPar0-2,
    ubDynPar0 = dynPar0+2,
    fixDynPar = c(p=F,r=F,h=F,a=T,hill=T,kn=F,hillf=T,an=T,
                  df=T,q=F,sMeno=T,menoRate=T,k=T,rs0=T,rn0=T),
    dDynPar0=rep(0,length(dynPar0)),
    lbDDynPar0=rep(-2,length(dDynPar0)),
    ubDDynPar0=rep(2,length(dDynPar0)),
    fixDDynPar = rep(T,length(dDynPar0)),
    tDynPar0 = rep(0,length(dynPar0)),
    lbTDynPar0=rep(0,length(tDynPar0)),
    ubTDynPar0=rep(60,length(tDynPar0)),
    fixTDynPar = rep(T,length(tDynPar0)),
    optimizer=c("NLOPT_GN_MLSL","NLOPT_LN_BOBYQA"), #NLOPT_GN_MLSL_LDS
    maxeval=c(3e2,3e2),
    rmseWeights=c(1e1,1e-1,1,1),
    includeSim=TRUE,
    fixedSeed=TRUE
)
{
  #3 parameter types:
  #1. dynamical ode parameters
  #2. dynamical state parameters
  #3. observation parameters
  
  #optimizer="NLOPT_LN_NELDERMEAD"
  #optimizer="NLOPT_GN_ISRES"
  #optimizer="NLOPT_LN_COBYLA"
  #optimizer="NLOPT_LN_BOBYQA" #fast
  #optimizer=c("NLOPT_LD_AUGLAG","NLOPT_LN_BOBYQA")
  
  if(dynPar0[4] > 1e-2) warning("aging rate in S is very large, are you sure you're on the days scale?")
  if(dynPar0[8] > 1e-2) warning("aging rate in N is very large, are you sure you're on the days scale?")
  
  #globals
  Ndyn=15
  
  #figure out which parameters are fixed and which aren't
  defaultPar=c(statePar0,obsPar0,dynPar0,dDynPar0,tDynPar0)
  varyInds=which(!c(fixStatePar,fixObsPar,fixDynPar,fixDDynPar,fixTDynPar))
  
  Obj = function(par)
  {
    p = defaultPar
    p[varyInds]=par
    statePar=p[1:4]
    obsPar  =p[5:6]
    dynPar  =p[1:Ndyn+6]
    dDynPar =p[1:Ndyn+6+Ndyn]
    tDynPar =p[1:Ndyn+6+2*Ndyn]
    st=c(lns=statePar[1],lnn=statePar[2],sdeath=0,sremoval=0,ndeath=0,fshloss=0,nremoval=0)
    names(st)=c("lns","lnn","sdeath","sremoval","ndeath","fshloss","nremoval")
    if(fixedSeed) set.seed(1234)
    
    s=tryCatch(Sim.snf0(state0=st,
                        par=dynPar,
                        dpar=dDynPar,
                        td=tDynPar,
                        hetSD = c(statePar[3:4]),
                        amhPar=obsPar[1],
                        minAMH=-4,
                        fshPar=obsPar[2],
                        t = t,
                        n=nsim,
                        Ntm=Ntm
    ),error=function(e){return(NA)})
    if(all(is.na(s))) return(1e10) #sim failed
    #s[[1]][,"lnamh"]=pmax(-4,s[[1]][,"lnn"]+obsPar[1])
    #s[[1]][,"lnfsh"]=log(s[[1]][,"f"])+obsPar[2]
    #set default values - in case ode silently failed
    s[[1]][is.na(s[[1]][,"lnamh"]),"lnamh"] = -1
    s[[1]][is.na(s[[1]][,"lnfsh"]),"lnfsh"] = -1
   
    
    r = RMSE.snf0(s,targetAgg = targetAgg,targetS = targetS,w=rmseWeights,tmRef = targetRef) #fits mean #n=1
    #r = WassersteinByAge(s,targetAggQ = nhanesRefQ,w=c(1,1,1,1)) #fit quantiles #needs n>1 #looks good
    return(r)
  }
  
  
  opts = list(algorithm = optimizer,xtol_rel = 1e-6,maxeval = maxeval,print_level=0) 
  if(length(optimizer)>1)
  {
    opts = list( algorithm = optimizer[1],maxeval = maxeval[1],xtol_rel = 1e-6,
                 local_opts = list(algorithm = optimizer[2],xtol_rel = 1e-6,maxeval = maxeval[2]) ) 
  }
  
  par0=defaultPar[varyInds]
  lb=c(lbStatePar0,lbObsPar0,lbDynPar0,lbDDynPar0,lbTDynPar0)[varyInds]
  ub=c(ubStatePar0,ubObsPar0,ubDynPar0,ubDDynPar0,ubTDynPar0)[varyInds]
  #print(length(par0))
  #print(length(lb))
  #print(length(ub))
  #print(defaultPar)
  op = nloptr::nloptr(
    x0 = par0,
    eval_f = Obj,
    lb=lb,ub=ub,
    opts = opts
  )
  results = list(op=op)
  results$par = list(defaultPar=defaultPar,varyInds=varyInds,par0=par0,lb=lb,ub=ub)
  p=defaultPar
  p[varyInds]=op$solution
  statePar=p[1:4]
  obsPar  =p[5:6]
  dynPar  =p[1:Ndyn+6]
  dDynPar =p[1:Ndyn+6+Ndyn]
  tDynPar =p[1:Ndyn+6+2*Ndyn]
  results$fitPar=list(statePar=statePar,obsPar=obsPar,dynPar=dynPar,dDynPar=dDynPar,tDynPar=tDynPar)
  if(includeSim)
  {
    results$sim = tryCatch(Sim.snf0(results),error=function(e){return(e)})
  }
  
  return(results)
}

Sim.snf0 = function(fit=NULL,
                    state0=c(lns=12.7,lnn=log(100),sdeath=0,sremoval=0,ndeath=0,fshloss=0,nremoval=0), 
                    par=log(c(p=.0016,r=0.02,h=1.5e-5,a=.089/365.25,hill=2,kn=400,hillf=2,an=1e-10,
                              df=10,q=8e-3,sMeno=20,menoRate=2,k=100,rs0=1e-10,rn0=1e-10)),
                    dpar=rep(0,length(par)), #change in parameter
                    td=rep(0,length(par)), #age at which parameter changed
                    t = seq(0,80*365,by=365),
                    n=100, #heterogeneity
                    hetSD = c(.5,0),
                    amhPar=-5,
                    minAMH=-4,
                    fshPar=1.5,
                    Ntm=50+150*(n<1.01), #number of tm per sim
                    dropOutOfRange=F #for tm
)
{
  #notes:
  #you'll get pileup at min(t) and max(t) for tm because menostate doesn't go exactly [0,1]
  #set dropOutOfRange=TRUE to get an ad hoc fix
  
  if(!is.null(fit))
  {
    state0=c(fit$fitPar$statePar[1:2],rep(0,5))
    names(state0)=c("lns","lnn","sdeath","sremoval","ndeath","fshloss","nremoval")
    hetSD=fit$fitPar$statePar[3:4]
    amhPar=fit$fitPar$obsPar[1]
    fshPar=fit$fitPar$obsPar[2]
    par =fit$fitPar$dynPar
    dpar=fit$fitPar$dDynPar
    td  =fit$fitPar$tDynPar 
  }
  
  st = state0
  out = ode(y = st, times = t, func = ode.snf0, parms = c(par,dpar,td))
  out = data.frame(out)
  out[,"age"]=out[,"time"]/365.25
  out[,"run"]=1
  
  tm = data.frame(lns0=as.numeric(st[1]),lnn0=as.numeric(st[2]),tm=rep(NA_real_,Ntm),run=1)
  tm[,"tm"] = out[do.call(c,lapply(runif(nrow(tm),0,1),FindMatchInd,y=out[,"menostate"],dropOutOfRange=dropOutOfRange)),"age"]
  tm[,"last_age"] = max(out[,"age"],na.rm=T)
  
  if(n<=1)
  {
    #add log amh/fsh
    out[,"lnamh"]=pmax(minAMH,out[,"lnamh"]+amhPar)
    out[,"lnfsh"]=log(out[,"f"])+fshPar
    
    #add censorship
    tm[,"status"] = 1*!is.na(tm[,"tm"])
    tm[is.na(tm[,"tm"]),"tm"] = tm[is.na(tm[,"tm"]),"last_age"]
    
    return(list(df=out,tm=tm))
  } else
  {
    tm  = list(tm)
    out = list(out)
    for (i in 2:n)
    {
      st[1] = rnorm(1,state0[1],hetSD[1])
      st[2] = rnorm(1,state0[2],hetSD[2])
      out[[i]] = ode(y = st, times = t, func = ode.snf0, parms = c(par,dpar,td))
      out[[i]] = data.frame(out[[i]])
      out[[i]][,"age"]=out[[i]][,"time"]/365.25
      out[[i]][,"run"]=i
      
      tm[[i]] = data.frame(lns0=as.numeric(st[1]),lnn0=as.numeric(st[2]),tm=rep(NA_real_,Ntm),run=i)
      tm[[i]][,"tm"] = out[[i]][do.call(c,lapply(runif(nrow(tm[[i]]),0,1),FindMatchInd,y=out[[i]][,"menostate"],dropOutOfRange=dropOutOfRange)),"age"]
      tm[[i]][,"last_age"] = max(out[[i]][,"age"],na.rm=T)
    }
    out = do.call(rbind,out)
    tm = do.call(rbind,tm)
    
    out[,"lnamh"]=pmax(minAMH,out[,"lnamh"]+amhPar)
    out[,"lnfsh"]=log(out[,"f"])+fshPar
    
    #add censorship
    tm[,"status"] = 1*!is.na(tm[,"tm"])
    tm[is.na(tm[,"tm"]),"tm"] = tm[is.na(tm[,"tm"]),"last_age"]
    
    return(list(df=out,tm=tm))
  }
  
}
####end original SNF model

###Aging + feedback, SNFEH model with hill function
rootfunc.snfeh <- function(t, state, par) { #monitors sign flipping
  
  
  Npar=14
  #hill=      exp(par[[5]]+par[[5+Npar]]*(t >= par[[5+2*Npar]]))
  lnkn  =        (par[[6]]+par[[6+Npar]]*(t >= par[[6+2*Npar]]))
  hillf =     exp(par[[7]]+par[[7+Npar]]*(t >= par[[7+2*Npar]]))

  dhea       = exp(par[[1+3*Npar]])
  lE2        = exp(par[[2+3*Npar]])
  ovulation  = exp(par[[3+3*Npar]])
  p32        = exp(par[[4+3*Npar]])
  x50        = exp(par[[5+3*Npar]])
  x5l        = exp(par[[6+3*Npar]])
  pr         = exp(par[[7+3*Npar]])
  rMin       = exp(par[[8+3*Npar]])
  fshSurge   = exp(par[[9+3*Npar]])
  g          = exp(par[[10+3*Npar]])
  E2Rn       = exp(par[[11+3*Npar]])
  RRn        = exp(par[[12+3*Npar]])
  lt50       = exp(par[[13+3*Npar]])
  k23        = exp(par[[14+3*Npar]])
  
  #QSS
  #inhibin A
  #represents primary luteal phase feedback on FSH, stops growth
  x5 = x5l*state[["l"]]+x50
  lninhb = state[["lnn"]]
  
  #values depend on phase
  if( state[["l"]] > 0.5)
  {
    x3 = lE2 +dhea
    x2 = g*k23/(k23+x3)/x5/(1+exp((lninhb-lnkn)*hillf)) + fshSurge*(state[["timer"]] <= 1)
  } else
  {
    rE2rn = state[["r"]]^E2Rn
    x2 = 0.5/rE2rn/p32*(-dhea-k23 +sqrt((dhea+k23)^2+4*g*k23/(1+exp((lninhb-lnkn)*hillf))/x5*p32*rE2rn))
    x3 = p32*x2*rE2rn+dhea
  }
  

  return(c(x3 - ovulation,state["timer"] - lt50,state["timer"] - lt50*2))
}

eventfunc.snfeh <- function(t, state, par) {
  
  Npar=14
  #hill=      exp(par[[5]]+par[[5+Npar]]*(t >= par[[5+2*Npar]]))
  lnkn=         (par[[6]]+par[[6+Npar]]*(t >= par[[6+2*Npar]]))
  hillf=     exp(par[[7]]+par[[7+Npar]]*(t >= par[[7+2*Npar]]))
 
  
  dhea       = exp(par[[1+3*Npar]])
  lE2        = exp(par[[2+3*Npar]])
  ovulation  = exp(par[[3+3*Npar]])
  p32        = exp(par[[4+3*Npar]])
  x50        = exp(par[[5+3*Npar]])
  x5l        = exp(par[[6+3*Npar]])
  pr         = exp(par[[7+3*Npar]])
  rMin       = exp(par[[8+3*Npar]])
  fshSurge   = exp(par[[9+3*Npar]])
  g          = exp(par[[10+3*Npar]])
  E2Rn       = exp(par[[11+3*Npar]])
  RRn        = exp(par[[12+3*Npar]])
  lt50       = exp(par[[13+3*Npar]])
  k23        = exp(par[[14+3*Npar]])
  
  #QSS
  #inhibin A
  #represents primary luteal phase feedback on FSH, stops growth
  x5 = x5l*state[["l"]]+x50
  lninhb = state[["lnn"]]
  
  #values depend on phase
  if( state[["l"]] > 0.5)
  {
    x3 = lE2 +dhea
    #x2 = g/x5/x3/(1+exp((lninhb-lnkn)*hillf))
    x2 = g*k23/(k23+x3)/x5/(1+exp((lninhb-lnkn)*hillf)) + fshSurge*(state[["timer"]] <= 1)
  } else
  {
    rE2rn = state[["r"]]^E2Rn
    x2 = 0.5/rE2rn/p32*(-dhea-k23 +sqrt((dhea+k23)^2+4*g*k23/(1+exp((lninhb-lnkn)*hillf))/x5*p32*rE2rn))
    x3 = p32*x2*rE2rn+dhea
  }
  
  #start of luteal
  if (state[["l"]] < .5 & (x3 > ovulation-1e-6)) { 
    state["timer"] = 0  
    state["r"]   = rMin   #kill r (it transforms)
    state["l"]    = 1
    
  }
  
  #end of luteal
  #if (state[["l"]] > .5 & state["timer"] > lt50-1e-6) {
  #  state["timer"] = 0
  #  state["l"]    = 0
  #}
  
  #failure of dominant follicle (~anovulation) #restart timer
    #we need this because antral follicle state is acting on derivative not r
  #if (state[["r"]] < rMin*.9) 
  #{
  #  state["timer"] = 0
  #  state["l"]    = 0
  #  state["r"]   = rMin   #kill r (it transforms)
  #}
  
  #stacking two events here for convenience:
    #lt50 is tuned for luteal phase time
    #it now also deals with killing off follicles that aren't growing
  if (state["timer"] > lt50-1e-6) 
  {
    if(state[["l"]] > .5) #end of luteal
    {
      state["timer"] = 0
      state["l"]    = 0 
    } else if (state["timer"] > lt50*1.2-1e-6) #anovulation
    {
      state["timer"] = 0  
      state["r"]   = rMin   #kill r (it transforms)
      state["l"]    = 0
    }
  }
  
  
  return(state)
}

ode.snfeh = function(t, state, par) {
  
  #print(par)
  
  Npar=14
  pn=        exp(par[[1]]+par[[1+Npar]]*(t >= par[[1+2*Npar]]))
  rnan=      exp(par[[2]]+par[[2+Npar]]*(t >= par[[2+2*Npar]]))
  h=         exp(par[[3]]+par[[3+Npar]]*(t >= par[[3+2*Npar]]))
  a=         exp(par[[4]]+par[[4+Npar]]*(t >= par[[4+2*Npar]]))
  hill=      exp(par[[5]]+par[[5+Npar]]*(t >= par[[5+2*Npar]]))
  lnkn=         (par[[6]]+par[[6+Npar]]*(t >= par[[6+2*Npar]]))
  hillf=     exp(par[[7]]+par[[7+Npar]]*(t >= par[[7+2*Npar]]))
  an=        exp(par[[8]]+par[[8+Npar]]*(t >= par[[8+2*Npar]]))
  q=         exp(par[[9]]+par[[9+Npar]]*(t >= par[[9+2*Npar]]))
  antralStateLocation =   (par[[10]]+par[[10+Npar]]*(t >= par[[10+2*Npar]])) #default log(20)
  antralStateScale     =  exp(par[[11]]+par[[11+Npar]]*(t >= par[[11+2*Npar]])) #default 2
  lnk =         (par[[12]]+par[[12+Npar]]*(t >= par[[12+2*Npar]])) #default log(100)
  rs0 =      exp(par[[13]]+par[[13+Npar]]*(t >= par[[13+2*Npar]])) #age-independent loss of S #default 0
  rn0 =      exp(par[[14]]+par[[14+Npar]]*(t >= par[[14+2*Npar]])) #age-independent loss of N #default 0
  
  dhea       = exp(par[[1+3*Npar]])
  lE2        = exp(par[[2+3*Npar]])
  ovulation  = exp(par[[3+3*Npar]])
  p32        = exp(par[[4+3*Npar]])
  x50        = exp(par[[5+3*Npar]])
  x5l        = exp(par[[6+3*Npar]])
  pr         = exp(par[[7+3*Npar]])
  rMin       = exp(par[[8+3*Npar]])
  fshSurge   = exp(par[[9+3*Npar]])
  g          = exp(par[[10+3*Npar]])
  E2Rn       = exp(par[[11+3*Npar]])
  RRn        = exp(par[[12+3*Npar]])
  lt50       = exp(par[[13+3*Npar]])
  k23        = exp(par[[14+3*Npar]])
  
#print(ovulation)
  
    #QSS
    #inhibin A
    #represents primary luteal phase feedback on FSH, stops growth
    x5 = x5l*state[["l"]]+x50
    
    lnamh = state[["lnn"]]
    amh   = exp(lnamh)
    lninhb = state[["lnn"]]
    
    #values depend on phase
    if( state[["l"]] > 0.5)
    {
      x3 = lE2+dhea
      x2 = g*k23/(k23+x3)/x5/(1+exp((lninhb-lnkn)*hillf)) + fshSurge*(state[["timer"]] <= 1)
    } else
    {
      rE2rn = state[["r"]]^E2Rn
      x2 = 0.5/rE2rn/p32*(-dhea-k23 +sqrt((dhea+k23)^2+4*g*k23/(1+exp((lninhb-lnkn)*hillf))/x5*p32*rE2rn))
      x3 = p32*x2*rE2rn+dhea
    }
    
    #decline of dormant follicles:
    dlns = -pn/(1+exp((lnamh-lnk)*hill))-h*exp(a*t)-rs0
    #antral follicles:
    dlnn =  pn/(1+exp((lnamh-lnk)*hill))*exp(state[["lns"]]-state[["lnn"]])-rnan*exp(an*t)-q*x2-rn0
    
    #this is presumably something like an exponential distribution or gamma-like if multiple steps
    #log helps normalize such distributions (i think exactly 0 is measure 0 so its fine) e.g. sum(rexp(10000) < 1e-6) is 0
    lnUsedForCycle = log(q)+log(x2)+(state[["lnn"]])
    antralState = Sigmoid((lnUsedForCycle-antralStateLocation)/antralStateScale)
    
    #radius of dominant follicle
    #assume menopause = no antral follicles
      #need a removal term to kill off eventually #put in events
    rRRn = state[["r"]]^RRn
    #print(state[["timer"]])
    #kill values:
      #30 too short
      #365 minimal deviation of normal growth trajectories but doesn't give up gracefully
    dr = pr*x2*rRRn*antralState
    
    #luteal phase - changes only via triggers
    dl = 0
    
    #exponentially averaged l
    dlave = (state[["l"]]-state[["lave"]])/90 #365.25
    #dlave = (state[["l"]]-state[["lave"]])/90 #365.25
    
    dtimer = 1
    
    #track removal
    dsdeath = h*exp(a*t+state[["lns"]])
    dsremoval = rs0
    dndeath = rnan*exp(an*t+state[["lnn"]])
    dfshloss = exp(lnUsedForCycle)
    dnremoval = rn0
    
    list(c(dlns,dlnn,dr,dl,dlave,dtimer,dsdeath,dsremoval,dndeath,dfshloss,dnremoval),x2=x2,x3=x3,x5=x5,antralState=antralState,amh=amh,lnamh=lnamh,lninhb=lninhb,
         dsdeath=dsdeath,dsremoval=dsremoval,dndeath=dndeath,dfshloss=dfshloss,dnremoval=dnremoval,dr=dr)
  
}


Plot.snfeh = function(s, #sim object
                      targetAgg=agg0,
                    targetS=wallace,
                    tmRef=gReferenceSurvivalCurveNHANES, #not good
                    tpRef=gReferenceFollicularTime
)
{
  #notes:
  #don't compare to ALL nhanes survival curve, it doesn't make sense
  #because this includes hysterectomy that is NOT low S
  library(gridExtra)
  
  g = list()
  
  #s[[1]][,"meno"] = s[[1]][,"antralState"]
  v=c("lns","lnn","menostate","age","lnamh","lnfsh","lnp4","l","lave")
  aggs = aggregate(s[[1]][,v],by=list(ageCut=round(s[[1]][,"age"])),mean,na.rm=T,drop=F)
  aggs[,sprintf("%ssd",v)] = aggregate(s[[1]][,v],by=list(ageCut=round(s[[1]][,"age"])),sd,na.rm=T,drop=F)[,v]
  aggs[,sprintf("%shigh",v)] = aggregate(s[[1]][,v],by=list(ageCut=round(s[[1]][,"age"])),quantile,probs=pnorm(1),na.rm=T,drop=F)[,v]
  aggs[,sprintf("%slow",v)] = aggregate(s[[1]][,v],by=list(ageCut=round(s[[1]][,"age"])),quantile,probs=pnorm(-1),na.rm=T,drop=F)[,v]
  aggs[,sprintf("%sse",v)] = aggregate(s[[1]][,v],by=list(ageCut=round(s[[1]][,"age"])),SEM,na.rm=T,drop=F)[,v]
  
  
  g[[1]] = ggplot(aggs,aes(x=age,y=lave))+
    geom_point(aes(y=l),col="blue")+
    geom_line(col="blue")+
    geom_ribbon(aes(ymin=lave-lavese,ymax=lave+lavese),col=NA,fill='blue',alpha=.25)+
    geom_point(data=tpRef,aes(x=age,y=tl/tp))+geom_smooth(data=tpRef,aes(x=age,y=tl/tp),col='black')+
    theme_minimal(base_size=18)
  
  sf = survfit(Surv(s[[2]][,"tm"],event=s[[2]][,"status"])~1)
  plotdf = list()
  plotdf[[1]] = data.frame(t=sf$time,s=sf$surv,lower=sf$lower,upper=sf$upper,group="Sim")
  plotdf[[2]] = tmRef[,c("t","s","lower","upper")]
  plotdf[[2]][,"group"]="Reference"
  plotdf[[3]] = data.frame(t=aggs[,c("age")], s=1-aggs[,"menostate"])
  plotdf[[3]][,"lower"]=1-aggs[,"menostatehigh"]
  plotdf[[3]][,"upper"]=1-aggs[,"menostatelow"]
  plotdf[[3]][,"group"]="menostate"
  plotdf=do.call(rbind,plotdf)
  cols = c(Sim="blue",Reference="black",menostate="forestgreen")
  g[[2]] = ggplot(subset(plotdf,group!="Reference"),aes(x=t,y=s,ymin=lower,ymax=upper,colour=group,fill=group))+
    geom_point(data=subset(plotdf,group=="Reference"))+
    geom_line()+
    geom_ribbon(alpha=.3,colour=NA)+
    scale_colour_manual(values=cols)+
    scale_fill_manual(values=cols)+
    labs(x="Age",y="Menopause-free survival")+
    theme_minimal(base_size=14)+
    theme(legend.position=c(.3,.3),
          legend.title=element_blank())
  
  plotdf=list()
  plotdf[[1]] = aggs[,c("age","lns")]
  plotdf[[1]][,"lower"]=aggs[,"lnslow"]
  plotdf[[1]][,"upper"]=aggs[,"lnshigh"]
  plotdf[[1]][,"group"]="Sim"
  plotdf[[2]] = data.frame(age=targetS[,"age"],lns=log(targetS[,"follicles"]),lower=NA,upper=NA,group="Reference")
  plotdf=do.call(rbind,plotdf)
  cols = c(Sim="blue",Reference="black")
  #names(cols)=c("Sim","Wallace et al")
  g[[3]] = ggplot(subset(plotdf,group=="Sim"),aes(x=age,y=lns,ymin=lower,ymax=upper,colour=group,fill=group))+
    geom_point(data=subset(plotdf,group=="Reference"))+
    geom_line()+
    geom_ribbon(alpha=.3,colour=NA)+
    scale_colour_manual(values=cols)+
    scale_fill_manual(values=cols)+
    labs(x="Age",y="ln(S) (non-growing follicles)")+
    scale_y_continuous(limits=c(1,NA))+
    theme_minimal(base_size=14)+
    theme(legend.position="none")
  
  
  plotdf=list()
  plotdf[[1]] = aggs[,c("age","lnamh","lnamhlow","lnamhhigh","lnfsh","lnfshlow","lnfshhigh","lnp4","lnp4low","lnp4high")]
  plotdf[[1]][,"group"]="Sim"
  plotdf[[2]] = data.frame(age=targetAgg[,"RIDAGEYR"],
                           lnamh=targetAgg[,"LBXAMH"],lnamhlow=targetAgg[,"LBXAMH"]-targetAgg[,"LBXAMHsd"],lnamhhigh=targetAgg[,"LBXAMH"]+targetAgg[,"LBXAMHsd"],
                           lnfsh=targetAgg[,"LBXFSH"],lnfshlow=targetAgg[,"LBXFSH"]-targetAgg[,"LBXFSHsd"],lnfshhigh=targetAgg[,"LBXFSH"]+targetAgg[,"LBXFSHsd"],
                           lnp4=targetAgg[,"LBXPG4"],lnp4low=targetAgg[,"LBXPG4"]-targetAgg[,"LBXPG4sd"],lnp4high=targetAgg[,"LBXPG4"]+targetAgg[,"LBXPG4sd"],
                           group="Reference")
  plotdf=do.call(rbind,plotdf)
  cols = c(Sim="blue",Reference="black")
  #names(cols)=c("Sim","Wallace et al")
  g[[4]] = ggplot(subset(plotdf,group=="Sim"),aes(x=age,y=lnamh,ymin=lnamhlow,ymax=lnamhhigh,colour=group,fill=group))+
    geom_pointrange(data=subset(plotdf,group=="Reference"))+
    geom_line()+
    geom_ribbon(alpha=.3,colour=NA)+
    scale_colour_manual(values=cols)+
    scale_fill_manual(values=cols)+
    labs(x="Age",y="ln(AMH)")+
    theme_minimal(base_size=14)+
    theme(legend.position="none")
  
  g[[5]] = ggplot(subset(plotdf,group=="Sim"),aes(x=age,y=lnfsh,ymin=lnfshlow,ymax=lnfshhigh,colour=group,fill=group))+
    geom_pointrange(data=subset(plotdf,group=="Reference"))+
    geom_line()+
    geom_ribbon(alpha=.3,colour=NA)+
    scale_colour_manual(values=cols)+
    scale_fill_manual(values=cols)+
    labs(x="Age",y="ln(FSH)")+
    theme_minimal(base_size=14)+
    theme(legend.position="none")
  
  g[[6]] = ggplot(subset(plotdf,group=="Sim"),aes(x=age,y=lnp4,ymin=lnp4low,ymax=lnp4high,colour=group,fill=group))+
    geom_pointrange(data=subset(plotdf,group=="Reference"))+
    geom_line()+
    geom_ribbon(alpha=.3,colour=NA)+
    scale_colour_manual(values=cols)+
    scale_fill_manual(values=cols)+
    labs(x="Age",y="ln(P4)")+
    theme_minimal(base_size=14)+
    theme(legend.position="none")
  
  

  
  
  nrow=2
  ncol=3
  return(marrangeGrob(g,nrow=nrow,ncol=ncol,top=NULL))
}

RMSE.snfeh = function(s, #sim object 
                    targetAgg, #aggregated data
                    targetS=wallace, #wallace data
                    tpRef=gReferenceFollicularTime,
                    v = c("lnamh","lnfsh","lnp4"),
                    logScale=!(grepl("ln",v)),
                    ageCol="age",
                    lnsCol="lns",
                    lCol="lave", #"l" or "lave"
                    vtarget = c("LBXAMH","LBXFSH","LBXPG4"),
                    targetAgeCol="RIDAGEYR",
                    w="default", #weights
                    minW=1e-8, #ignore components if weight below this
                    nsim=100, #max number to fit with
                    ageLimits=c(20,60),
                    tmRef=gReferenceSurvivalCurveNHANES #better to not use this
)
{
  #correlation across features
  
  
  #age cuts
  targetAgg = targetAgg[targetAgg[,targetAgeCol] >= ageLimits[1] & targetAgg[,targetAgeCol] <= ageLimits[2], ]
  
  
  
  dt = c(diff(targetAgg[,targetAgeCol])/2,median(diff(targetAgg[,targetAgeCol])/2))
  
  df=s[[1]]
  #log scale
  for (j in 1:length(v))
  {
    if(logScale[j]) df[,v[j]] = log(df[,v[j]])
  }
  
  
  if(is.character(w))
  {
    w = c(1e1, #menopause survival curve
          1e-1, #lns
          1,   #period timing
          rep(1,length(vtarget)) #1/length(vtarget)
    )
    w=w/sum(w)
  }
  
  d = 0
  
  
  #print(dim(df))
  
  cuts = c(targetAgg[1,targetAgeCol]-dt[1],targetAgg[,targetAgeCol]+dt)
  agg = aggregate(df[,c(ageCol,lnsCol,"menostate",lCol,v),drop=F],
                  by=list(ageCut=cut(df[,ageCol],cuts)),mean,na.rm=T,drop=F)
  
  #menopause
  #menopause
  if( w[1] > minW)
  {
    #option 1. can be problematic due to pileup:
    #sf = survfit(Surv(s[[2]][,"tm"],event=s[[2]][,"status"])~1)
    #inds = do.call(c,lapply(tmRef[,"t"],FindMatchInd,y=sf$time,dropOutOfRange=FALSE))
    #d = w[1]*mean((sf$surv[inds]-tmRef[,"s"])^2,na.rm=T)
    #option 2.
    inds = do.call(c,lapply(tmRef[,"t"],FindMatchInd,y=agg[,"age"],dropOutOfRange=FALSE))

    d = d+w[1]*mean((1-agg[inds,"menostate"]-tmRef[,"s"])^2,na.rm=T)
  }

  
  #S
  if( w[2] > minW)
  {
    inds = do.call(c,lapply(targetS[,"age"],FindMatchInd,y=agg[,ageCol],dropOutOfRange=TRUE))
    d = d+w[2]*mean((agg[inds,lnsCol]-log(targetS[,"follicles"]))^2,na.rm=T)
  }
  
  #cycles
  if( w[3] > minW)
  {
    inds = do.call(c,lapply(tpRef[,"age"],FindMatchInd,y=agg[,ageCol],dropOutOfRange=TRUE))
    d = d+w[3]*mean((agg[inds,lCol]-tpRef[,"tl"]/tpRef[,"tp"])^2,na.rm=T)
  }
  

  
  #NHANES
  for (i in 1:length(vtarget))
  {
    if( w[i+3] > minW)
    {
      d = d+w[i+3]*mean((agg[,v[i]]-targetAgg[,vtarget[i]])^2,na.rm=T) 
    }

    #print(d)
  }
  
  
  return(d)
}


RMSEByStatus.snfh = function(s, #sim object 
                            targetAgg, #aggregated data by status
                            targetS=wallace, #wallace data
                            v = c("lnamh","lnfsh","lnp4"),
                            logScale=!(grepl("ln",v)),
                            ageCol="age",
                            lnsCol="lns",
                            vtarget = c("LBXAMH","LBXFSH","LBXPG4"),
                            weights = sprintf("%sweight",vtarget),
                            targetAgeCol="RIDAGEYR",
                            targetStatusCol="menopause",
                            w="default", #weights
                            nsim=100, #max number to fit with
                            ageLimits=c(20,60),
                            tmRef=gReferenceSurvivalCurveNHANES,
                            anRef=gReferenceAnovulation,
                            minW=1e-8
)
{
  #warning("PROBLEM: this only works with heterogeneity and even then not necessarily, need to think of another way to do this")
  
  
  #age cuts
  targetAgg = targetAgg[targetAgg[,targetAgeCol] >= ageLimits[1] & targetAgg[,targetAgeCol] <= ageLimits[2], ]
  
  
  
  dt = c(diff(targetAgg[,targetAgeCol])/2,median(diff(targetAgg[,targetAgeCol])/2))
  
  df=s[[1]]
  #log scale
  for (j in 1:length(v))
  {
    if(logScale[j]) df[,v[j]] = log(df[,v[j]])
  }
  
  
  if(is.character(w))
  {
    w = c(1, #menopause survival curve
          1, #lns
          1, #anovulation
          rep(1,length(vtarget)) #1/length(vtarget)
    )
    w=w/sum(w)
  }
  

  #print(colnames(df))
  
  cuts = c(targetAgg[1,targetAgeCol]-dt[1],targetAgg[,targetAgeCol]+dt)
  #print(colnames(df))
  agg = aggregate(df[,c(ageCol,lnsCol,"menostate",v),drop=F],by=list(ageCut=cut(df[,ageCol],cuts)),mean,na.rm=T,drop=F)

  
  #menopause - state independent
  if( w[1] > minW)
  {
    #option 1. can be problematic due to pileup:
    #sf = survfit(Surv(s[[2]][,"tm"],event=s[[2]][,"status"])~1)
    #inds = do.call(c,lapply(tmRef[,"t"],FindMatchInd,y=sf$time,dropOutOfRange=FALSE))
    #d = w[1]*mean((sf$surv[inds]-tmRef[,"s"])^2,na.rm=T)
    #option 2.
    inds = do.call(c,lapply(tmRef[,"t"],FindMatchInd,y=agg[,"age"],dropOutOfRange=FALSE))
    d = w[1]*mean((1-agg[inds,"menostate"]-tmRef[,"s"])^2,na.rm=T)
  }
  

  #aggregate by state - state dependent
  df[,"notmenostate"] = 1-df[,"menostate"]
  agg0 = ProbAgg(temp = df[, c(ageCol, v, "notmenostate"), drop = FALSE],v=c(ageCol,"notmenostate",v),cuts=cuts,probCol="notmenostate")
  
  agg1 = ProbAgg(temp = df[, c(ageCol, v, "menostate"), drop = FALSE],v=c(ageCol,"menostate",v),cuts=cuts,probCol="menostate")
  
  status0 = targetAgg[,targetStatusCol] < .5
  status0[is.na(status0)]=F
  targetAgg0 = targetAgg[status0,,drop=F]
  inds = do.call(c,lapply(agg0[,ageCol],FindMatchInd,y=targetAgg0[,targetAgeCol],dropOutOfRange=TRUE))
  targetAgg0 = targetAgg0[inds,,drop=F]
  
  status1 = targetAgg[,targetStatusCol] > .5
  status1[is.na(status1)]=F
  targetAgg1 = targetAgg[status1,,drop=F]
  inds = do.call(c,lapply(agg1[,ageCol],FindMatchInd,y=targetAgg1[,targetAgeCol],dropOutOfRange=TRUE))
  targetAgg1 = targetAgg1[inds,,drop=F]
  
  #S - only includes pre-menopausal women
  if( w[2] > minW)
  {
    #print(agg0)
    inds = do.call(c,lapply(targetS[,"age"],FindMatchInd,y=agg0[,ageCol],dropOutOfRange=TRUE))
    d = d+w[2]*mean((agg0[inds,lnsCol]-log(targetS[,"follicles"]))^2,na.rm=T)
  }
  
  #NHANES
  for (i in 1:length(vtarget))
  {
    if( w[i+3] > minW)
    {
      #print(vtarget[i])
      #print(targetAgg[,vtarget[i]])
      #print(agg[,v[i]])
      #print(targetAgg0[,vtarget[i]])
      #print(mean(targetAgg0[,weights[i]]*(agg0[,v[i]]-targetAgg0[,vtarget[i]])^2,na.rm=T))
      #print(w[i+3])
      d = d+w[i+3]*mean(targetAgg0[,weights[i]]*(agg0[,v[i]]-targetAgg0[,vtarget[i]])^2,na.rm=T)
    
      #print(targetAgg1[,vtarget[i]])
      #print(mean(targetAgg0[,weights[i]]*(agg1[,v[i]]-targetAgg1[,vtarget[i]])^2,na.rm=T))
      d = d+w[i+3]*mean(targetAgg1[,weights[i]]*(agg1[,v[i]]-targetAgg1[,vtarget[i]])^2,na.rm=T)
      #print(w[i+2])
      #print(d)
    }
  }
  
  
  return(d)
}

Fit.snfeh = function(
    targetAgg,
    targetRef=gReferenceSurvivalCurveNHANES,
    targetS=wallace,
    targetPeriods=gReferenceFollicularTime,
    t=seq(0,80*365.25,by=180),
    nsim=1,
    Ntm=200,
    statePar0=c(lns=12.7,lnn=log(100),r=5e-2,lnssd=.5,lnnsd=0,rsd=0),
    lbStatePar0=c(statePar0[1:3]-1,.3,0,0),
    ubStatePar0=c(statePar0[1:3]+1,1,1,1),
    fixStatePar=rep(T,6),
    minAMH=-4,
    minP4=1,
    obsPar0=c(amh=-5,fsh=1.5,p4=6),
    lbObsPar0=obsPar0-5,
    ubObsPar0=obsPar0+5,
    fixObsPar=rep(F,length(obsPar0)),
    fbPar0=log(c(dhea=0.15, lE2=.35, ovulation=1, p32=2.55, x50=1, x5l=0, pr=0.2,rMin=2.3e-1,
                 fshSurge=0.75,g=1,E2Rn=4,RRn=2,lt50=12.4,k23=.5)), #feedback parameters #note these have multiple constraints
    lbFBPar0=fbPar0-2,
    ubFBPar0=fbPar0+2,
    fixFBPar=c(dhea=F, lE2=F, ovulation=F, p32=T, x50=T, x5l=T, pr=F,rMin=F,fshSurge=T,g=T,E2Rn=T,RRn=T,lt50=T,k23=T),
    dynPar0 = log(c(p=.0016,r=1e-10,h=5e-6,a=.089/365.25,hill=2,kn=400,hillf=2,an=1e-10,
                    q=1e-2,antralStateLocation=10/28,antralStateScale=.5,k=100,rs0=1e-10,rn0=1e-10)),
    lbDynPar0 = dynPar0-2,
    ubDynPar0 = dynPar0+2,
    fixDynPar = c(p=F,r=F,h=F,a=T,hill=T,kn=F,hillf=T,an=T,
                  q=F,sMeno=T,menoRate=T,k=T,rs0=T,rn0=T),
    dDynPar0=rep(0,length(dynPar0)),
    lbDDynPar0=rep(-2,length(dDynPar0)),
    ubDDynPar0=rep(2,length(dDynPar0)),
    fixDDynPar = rep(T,length(dDynPar0)),
    tDynPar0 = rep(0,length(dynPar0)),
    lbTDynPar0=rep(0,length(tDynPar0)),
    ubTDynPar0=rep(60,length(tDynPar0)),
    fixTDynPar = rep(T,length(tDynPar0)),
    optimizer=c("NLOPT_GN_MLSL","NLOPT_LN_BOBYQA"), #NLOPT_GN_MLSL_LDS
    maxeval=c(3e2,3e2),
    rmseWeights=c(1,1,1,1,1),
    targetAgeCol="RIDAGEYR",
    ageLimits=c(20,60),
    includeSim=TRUE,
    fixedSeed=TRUE
)
{
  #to do:
    #we probably need inhibin A to get FSH right, may be hard/impossible to fit right now
      #e2 could be better for fitting then
  
  
  #4 parameter types:
  #1. dynamical ode parameters
  #2. dynamical state parameters
  #3. observation parameters
  #4. feedback parameters
  
  #optimizer="NLOPT_LN_NELDERMEAD"
  #optimizer="NLOPT_GN_ISRES"
  #optimizer="NLOPT_LN_COBYLA"
  #optimizer="NLOPT_LN_BOBYQA" #fast
  #optimizer=c("NLOPT_LD_AUGLAG","NLOPT_LN_BOBYQA")
  
  if(dynPar0[4] > 1e-2) warning("aging rate in S is very large, are you sure you're on the days scale?")
  if(dynPar0[8] > 1e-2) warning("aging rate in N is very large, are you sure you're on the days scale?")
  
  targetAgg = targetAgg[targetAgg[,targetAgeCol] >= ageLimits[1] & targetAgg[,targetAgeCol] <= ageLimits[2], ]
  
  dt = c(diff(targetAgg[,targetAgeCol])/2,median(diff(targetAgg[,targetAgeCol])/2))
  ageCuts = c(targetAgg[1,targetAgeCol]-dt[1],targetAgg[,targetAgeCol]+dt)

  
  AMHObj = function(par,y,target)
  {
    y=pmax(minAMH,y+par)
    return(mean((y-target)^2,na.rm=T))
  }
  FSHObj = function(par,y,target)
  {
    y=y+par
    return(mean((y-target)^2,na.rm=T))
  }
  P4Obj = function(par,y,target)
  {
    y=pmax(minP4,y*par)
    return(mean((y-target)^2,na.rm=T))
  }

  
  
  
  
  #globals
  Nstate=length(statePar0)
  Nobs=length(obsPar0)
  Ndyn=length(dynPar0)
  Nfb =length(fbPar0)
  
  #variable #idk how scope works here - to do check
  amhPar = obsPar0[1]
  fshPar = obsPar0[2]
  p4Par  = obsPar0[3]
  
  #figure out which parameters are fixed and which aren't
  defaultPar=c(statePar0,dynPar0,dDynPar0,tDynPar0,fbPar0)
  varyInds=which(!c(fixStatePar,fixDynPar,fixDDynPar,fixTDynPar,fixFBPar))
  
  Obj = function(par,ret="e")
  {
    p = defaultPar
    p[varyInds]=par
    statePar=p[1:Nstate]
    dynPar  =p[1:Ndyn+Nstate]
    dDynPar =p[1:Ndyn+Ndyn+Nstate]
    tDynPar =p[1:Ndyn+2*Ndyn+Nstate]
    fpPar   =p[1:Nfb+3*Ndyn+Nstate]
    st=c(lns=statePar[1],lnn=statePar[2],r=fpPar[8],l=0,lave=0,timer=0,sdeath=0,sremoval=0,ndeath=0,fshloss=0,nremoval=0)
    names(st)=c("lns","lnn","r","l","lave","timer","sdeath","sremoval","ndeath","fshloss","nremoval")
    if(fixedSeed) set.seed(1234)

    s=tryCatch(Sim.snfeh(state0=st,
                       par=dynPar,
                       dpar=dDynPar,
                       td=tDynPar,
                       hetSD = c(statePar[1:3+3]),
                       amhPar=0, #ignore these, will optimize later
                       minAMH=-Inf,
                       fshPar=0,
                       minP4=-Inf,
                       p4Par=1,
                       t = t,
                       n=nsim,
                       Ntm=Ntm
    ),error=function(e){return(NA)})
    if(all(is.na(s))) 
    {
      if(ret=="par") return(obsPar0)
      else return(1e10) #sim failed
    }
    #set default values - in case ode silently failed
    s[[1]][is.na(s[[1]][,"lnamh"]),"lnamh"] = -1
    s[[1]][is.na(s[[1]][,"lnfsh"]),"lnfsh"] = -1
    s[[1]][is.na(s[[1]][,"lnp4"]),"lnp4"] = -1
    
    #optimize obs par:
    agg = aggregate(s[[1]][,c("lnamh","lnfsh","lnp4"),drop=F],
                    by=list(ageCut=cut(s[[1]][,"age"],ageCuts)),mean,na.rm=T,drop=F)
    
    #amh
    if(fixObsPar[1]) amhPar = obsPar0[1]
    else
    {
      op=optim(obsPar0[1],AMHObj,method="Brent",lower=lbObsPar0[1],upper=ubObsPar0[1],
               y=agg[,"lnamh"],target=targetAgg[,"LBXAMH"])
      amhPar = op$par
    }
    
    #fsh
    if(fixObsPar[2]) fshPar = obsPar0[2]
    else
    {
      op=optim(obsPar0[2],FSHObj,method="Brent",lower=lbObsPar0[2],upper=ubObsPar0[2],
               y=agg[,"lnfsh"],target=targetAgg[,"LBXFSH"])
      fshPar = op$par
    }
    #p4
    if(fixObsPar[3]) p4Par = obsPar0[3]
    else
    {
      op=optim(obsPar0[3],P4Obj,method="Brent",lower=lbObsPar0[3],upper=ubObsPar0[3],
               y=agg[,"lnp4"],target=targetAgg[,"LBXPG4"])
      p4Par = op$par
    }
    
    if(ret=="par") return(c(amhPar,fshPar,p4Par))

    s[[1]][,"lnamh"]=pmax(minAMH,s[[1]][,"lnamh"]+amhPar)
    s[[1]][,"lnfsh"]=s[[1]][,"lnfsh"]+fshPar
    s[[1]][,"lnp4"]= pmax(minP4,s[[1]][,"l"]*p4Par)
    
    r = RMSE.snfeh(s,targetAgg = targetAgg,targetS = targetS,tmRef = targetRef,tpRef=targetPeriods,
                  w=rmseWeights,targetAgeCol=targetAgeCol)

    return(r)
  }
  
  
  opts = list(algorithm = optimizer,xtol_rel = 1e-6,maxeval = maxeval,print_level=0) 
  if(length(optimizer)>1)
  {
    opts = list( algorithm = optimizer[1],maxeval = maxeval[1],xtol_rel = 1e-6,
                 local_opts = list(algorithm = optimizer[2],xtol_rel = 1e-6,maxeval = maxeval[2]) ) 
  }
  
  par0=defaultPar[varyInds]
  lb=c(lbStatePar0,lbDynPar0,lbDDynPar0,lbTDynPar0,lbFBPar0)[varyInds]
  ub=c(ubStatePar0,ubDynPar0,ubDDynPar0,ubTDynPar0,ubFBPar0)[varyInds]
  #print(length(par0))
  #print(length(lb))
  #print(length(ub))
  #print(defaultPar)
  op = nloptr::nloptr(
    x0 = par0,
    eval_f = Obj,
    lb=lb,ub=ub,
    opts = opts,
    ret="e"
  )
  results = list(op=op)
  results$par = list(defaultPar=defaultPar,varyInds=varyInds,par0=par0,lb=lb,ub=ub)
  p=defaultPar
  p[varyInds]=op$solution
  statePar=p[1:Nstate]
  dynPar  =p[1:Ndyn+Nstate]
  dDynPar =p[1:Ndyn+Ndyn+Nstate]
  tDynPar =p[1:Ndyn+2*Ndyn+Nstate]
  fbPar   =p[1:Nfb+3*Ndyn+Nstate]
  
  #get obs par
  obsPar=Obj(op$solution,ret="par")
  
  results$fitPar=list(statePar=statePar,obsPar=obsPar,dynPar=dynPar,
                      dDynPar=dDynPar,tDynPar=tDynPar,fbPar=fbPar)
  if(includeSim)
  {
    results$sim = tryCatch(Sim.snfeh(results),error=function(e){return(e)})
  }
  
  return(results)
}

Sim.snfeh = function(fit=NULL,
                   state0=c(lns=12.7,lnn=log(100),r=5e-2,l=0,lave=0,timer=0,sdeath=0,sremoval=0,ndeath=0,fshloss=0,nremoval=0), 
                   fbPar=log(c(dhea=0.15, lE2=.35, ovulation=1, p32=2.55, x50=1, x5l=0, pr=0.195,rMin=2.3e-1,
                                fshSurge=0.75,g=8,E2Rn=4,RRn=2,lt50=12.4,k23=.5)), #feedback parameters #note these have multiple constraints
                   par=log(c(p=.0016,r=1e-10,h=1.5e-5,a=.089/365.25,hill=2,kn=400,hillf=2,an=1e-10,
                             q=1e-2,antralStateLocation=10/28,antralStateScale=.5,k=100,rs0=1e-10,rn0=1e-10)),
                   dpar=rep(0,length(par)), #change in parameter
                   td=rep(0,length(par)), #age at which parameter changed
                   t = seq(0,80*365.25,by=180), #spacing shouldn't matter
                   n=50, #heterogeneity
                   hetSD = c(.5,0,.2), #lns,lnn,rmin #min to get some heterogeneity in timing
                   amhPar=-5,
                   minAMH=-4,
                   fshPar=.75,
                   p4Par=6,
                   minP4=1,
                   Ntm=50+150*(n<1.01), #number of tm per sim
                   dropOutOfRange=F, #for tm
                   mc.cores=1
)
{
  #notes:
  #you'll get pileup at min(t) and max(t) for tm because menostate doesn't go exactly [0,1]
  #set dropOutOfRange=TRUE to get an ad hoc fix
  
  if(!is.null(fit))
  {
    state0=c(fit[["fitPar"]][["statePar"]][1:3],rep(0,8))
    names(state0)=c("lns","lnn","r","l","lave","timer","sdeath","sremoval","ndeath","fshloss","nremoval")
    hetSD=fit$fitPar$statePar[1:3+3]
    amhPar=fit$fitPar$obsPar[1]
    fshPar=fit$fitPar$obsPar[2]
    p4Par=fit$fitPar$obsPar[3]
    par =fit$fitPar$dynPar
    dpar=fit$fitPar$dDynPar
    td  =fit$fitPar$tDynPar 
    fbPar =fit$fitPar$fbPar
  }
  
  state0[3]=exp(fbPar[8])
  #print(state0)
  
  if(mc.cores > 1 & n > 1)
  {
    #not fully validated but looks good
    #for some reason set.seed() isn't giving exactly the same results (???)
    library(parallel)
    l = list()
    l[[1]] = state0
    for (i in 2:n)
    {
      st =state0
      st[1] = rnorm(1,state0[1],hetSD[1])
      st[2] = rnorm(1,state0[2],hetSD[2])
      st[3] = exp(rnorm(1,log(state0[3]),hetSD[3]))
      l[[i]] = st
    }
    MCFUN = function(st0)
    {
      return(Sim.snfeh(state0=st0,
                      fbPar=fbPar,
                      par=par,
                      dpar=dpar, #change in parameter
                      td=td, #age at which parameter changed
                      t = t, #spacing shouldn't matter
                      n=1, #heterogeneity
                      hetSD = hetSD, #lns,lnn,rmin #min to get some heterogeneity in timing
                      amhPar=amhPar,
                      minAMH=minAMH,
                      fshPar=fshPar,
                      p4Par=p4Par,
                      minP4=minP4,
                      Ntm=Ntm, #number of tm per sim
                      dropOutOfRange=dropOutOfRange,
                      mc.cores=1))
    }
    res = mclapply(l,MCFUN,mc.cores=mc.cores)
    out = list()
    tm = list()
    for (i in 1:length(res))
    {
      out[[i]] = res[[i]][[1]]
      tm[[i]]  = res[[i]][[2]]
    }
    out = do.call(rbind,out)
    tm = do.call(rbind,tm)
    
    return(list(df=out,tm=tm))
    #return("mc.cores > 1 not yet supported (to do using recursion!)")
  }
  
  st = state0
  out = ode(y = st, times = t, func = ode.snfeh, parms = c(par,dpar,td,fbPar),
            rootfunc = rootfunc.snfeh,
            events = list(func = eventfunc.snfeh, root = TRUE))
  out = data.frame(out)

  out[,"age"]=out[,"time"]/365.25
  out[,"run"]=1
  out[,"menostate"]=1-out[,"antralState"]
  
  tm = data.frame(lns0=as.numeric(st[1]),lnn0=as.numeric(st[2]),tm=rep(NA_real_,Ntm),run=1)
  tm[,"tm"] = out[do.call(c,lapply(runif(nrow(tm),0,1),FindMatchInd,y=out[,"menostate"],dropOutOfRange=dropOutOfRange)),"age"]
  tm[,"last_age"] = max(out[,"age"],na.rm=T)
  
  if(n<=1)
  {
    #add log amh/fsh
    out[,"lnamh"]=pmax(minAMH,out[,"lnamh"]+amhPar)
    out[,"lnfsh"]=log(out[,"x2"])+fshPar
    out[,"lnp4"]= pmax(minP4,out[,"l"]*p4Par)
    
    #add censorship
    tm[,"status"] = 1*!is.na(tm[,"tm"])
    tm[is.na(tm[,"tm"]),"tm"] = tm[is.na(tm[,"tm"]),"last_age"]
    
    return(list(df=out,tm=tm))
  } else
  {
    tm  = list(tm)
    out = list(out)
    for (i in 2:n)
    {
      st[1] = rnorm(1,state0[1],hetSD[1])
      st[2] = rnorm(1,state0[2],hetSD[2])
      st[3] = exp(rnorm(1,log(state0[3]),hetSD[3]))
      out[[i]] = ode(y = st, times = t, func = ode.snfeh, parms = c(par,dpar,td,fbPar),
                     rootfunc = rootfunc.snfeh,
                     events = list(func = eventfunc.snfeh, root = TRUE))
      out[[i]] = data.frame(out[[i]])
      out[[i]][,"age"]=out[[i]][,"time"]/365.25
      out[[i]][,"run"]=i
      out[[i]][,"menostate"]=1-out[[i]][,"antralState"]
      
      tm[[i]] = data.frame(lns0=as.numeric(st[1]),lnn0=as.numeric(st[2]),tm=rep(NA_real_,Ntm),run=i)
      tm[[i]][,"tm"] = out[[i]][do.call(c,lapply(runif(nrow(tm[[i]]),0,1),FindMatchInd,y=out[[i]][,"menostate"],dropOutOfRange=dropOutOfRange)),"age"]
      tm[[i]][,"last_age"] = max(out[[i]][,"age"],na.rm=T)
    }
    out = do.call(rbind,out)
    tm = do.call(rbind,tm)
    
    out[,"lnamh"]=pmax(minAMH,out[,"lnamh"]+amhPar)
    out[,"lnfsh"]=log(out[,"x2"])+fshPar
    out[,"lnp4"]= pmax(minP4,out[,"l"]*p4Par)
    
    #add censorship
    tm[,"status"] = 1*!is.na(tm[,"tm"])
    tm[is.na(tm[,"tm"]),"tm"] = tm[is.na(tm[,"tm"]),"last_age"]
    
    return(list(df=out,tm=tm))
  }
  
}
####end aging + feedback, SNFEH model with hill function

###Aging model + reasonable feedback, SNFE model
rootfunc.snfe <- function(t, state, par) { #monitors sign flipping
  
  
  Npar=14
  #hill=      exp(par[[5]]+par[[5+Npar]]*(t >= par[[5+2*Npar]]))
  lnkn=         (par[[6]]+par[[6+Npar]]*(t >= par[[6+2*Npar]]))
  hillf=     exp(par[[7]]+par[[7+Npar]]*(t >= par[[7+2*Npar]]))
  
  dhea       = exp(par[[1+3*Npar]])
  lE2        = exp(par[[2+3*Npar]])
  ovulation  = exp(par[[3+3*Npar]])
  p32        = exp(par[[4+3*Npar]])
  x50        = exp(par[[5+3*Npar]])
  x5l        = exp(par[[6+3*Npar]])
  pr         = exp(par[[7+3*Npar]])
  rMin       = exp(par[[8+3*Npar]])
  fshSurge   = exp(par[[9+3*Npar]])
  g          = exp(par[[10+3*Npar]])
  E2Rn       = exp(par[[11+3*Npar]])
  RRn        = exp(par[[12+3*Npar]])
  lt50       = exp(par[[13+3*Npar]])
  
  #QSS
  #inhibin A
  #represents primary luteal phase feedback on FSH, stops growth
  x5 = x5l*state[["l"]]+x50
  lninhb = state[["lnn"]]
  
  #values depend on phase
  if( state[["l"]] > 0.5)
  {
    x3 = lE2 +dhea
    x2 = g/x5/x3/(1+exp((lninhb-lnkn)*hillf))
  } else
  {
    rE2rn = state[["r"]]^E2Rn
    x2 = 0.5/rE2rn/p32*(-dhea +sqrt(dhea^2+4*g/(1+exp((lninhb-lnkn)*hillf))/x5*p32*rE2rn))
    x3 = p32*x2*rE2rn+dhea
  }
  
  
  return(c(x3 - ovulation,state["timer"] - lt50,state["timer"] - lt50*2))
}

eventfunc.snfe <- function(t, state, par) {
  
  Npar=14
  #hill=      exp(par[[5]]+par[[5+Npar]]*(t >= par[[5+2*Npar]]))
  lnkn=         (par[[6]]+par[[6+Npar]]*(t >= par[[6+2*Npar]]))
  hillf=     exp(par[[7]]+par[[7+Npar]]*(t >= par[[7+2*Npar]]))
  
  dhea       = exp(par[[1+3*Npar]])
  lE2        = exp(par[[2+3*Npar]])
  ovulation  = exp(par[[3+3*Npar]])
  p32        = exp(par[[4+3*Npar]])
  x50        = exp(par[[5+3*Npar]])
  x5l        = exp(par[[6+3*Npar]])
  pr         = exp(par[[7+3*Npar]])
  rMin       = exp(par[[8+3*Npar]])
  fshSurge   = exp(par[[9+3*Npar]])
  g          = exp(par[[10+3*Npar]])
  E2Rn       = exp(par[[11+3*Npar]])
  RRn        = exp(par[[12+3*Npar]])
  lt50       = exp(par[[13+3*Npar]])
  
  #QSS
  #inhibin A
  #represents primary luteal phase feedback on FSH, stops growth
  x5 = x5l*state[["l"]]+x50
  lninhb = state[["lnn"]]
  
  #values depend on phase
  if( state[["l"]] > 0.5)
  {
    x3 = lE2 +dhea
    x2 = g/x5/x3/(1+exp((lninhb-lnkn)*hillf))
  } else
  {
    rE2rn = state[["r"]]^E2Rn
    x2 = 0.5/rE2rn/p32*(-dhea +sqrt(dhea^2+4*g/(1+exp((lninhb-lnkn)*hillf))/x5*p32*rE2rn))
    x3 = p32*x2*rE2rn+dhea
  }
  
  #start of luteal
  if (state[["l"]] < .5 & (x3 > ovulation-1e-6)) { 
    state["timer"] = 0  
    state["r"]   = rMin   #kill r (it transforms)
    state["l"]    = 1
    
  }
  
  #end of luteal
  #if (state[["l"]] > .5 & state["timer"] > lt50-1e-6) {
  #  state["timer"] = 0
  #  state["l"]    = 0
  #}
  
  #failure of dominant follicle (~anovulation) #restart timer
  #we need this because antral follicle state is acting on derivative not r
  #if (state[["r"]] < rMin*.9) 
  #{
  #  state["timer"] = 0
  #  state["l"]    = 0
  #  state["r"]   = rMin   #kill r (it transforms)
  #}
  
  #stacking two events here for convenience:
  #lt50 is tuned for luteal phase time
  #it now also deals with killing off follicles that aren't growing
  if (state["timer"] > lt50-1e-6) 
  {
    if(state[["l"]] > .5) #end of luteal
    {
      state["timer"] = 0
      state["l"]    = 0 
    } else if (state["timer"] > lt50*1.2-1e-6) #anovulation
    {
      state["timer"] = 0  
      state["r"]   = rMin   #kill r (it transforms)
      state["l"]    = 0
    }
  }
  
  
  return(state)
}

ode.snfe = function(t, state, par) {
  
  #print(par)
  
  Npar=14
  pn=        exp(par[[1]]+par[[1+Npar]]*(t >= par[[1+2*Npar]]))
  rnan=      exp(par[[2]]+par[[2+Npar]]*(t >= par[[2+2*Npar]]))
  h=         exp(par[[3]]+par[[3+Npar]]*(t >= par[[3+2*Npar]]))
  a=         exp(par[[4]]+par[[4+Npar]]*(t >= par[[4+2*Npar]]))
  hill=      exp(par[[5]]+par[[5+Npar]]*(t >= par[[5+2*Npar]]))
  lnkn=         (par[[6]]+par[[6+Npar]]*(t >= par[[6+2*Npar]]))
  hillf=     exp(par[[7]]+par[[7+Npar]]*(t >= par[[7+2*Npar]]))
  an=        exp(par[[8]]+par[[8+Npar]]*(t >= par[[8+2*Npar]]))
  q=         exp(par[[9]]+par[[9+Npar]]*(t >= par[[9+2*Npar]]))
  antralStateLocation =   (par[[10]]+par[[10+Npar]]*(t >= par[[10+2*Npar]])) #default log(20)
  antralStateScale     =  exp(par[[11]]+par[[11+Npar]]*(t >= par[[11+2*Npar]])) #default 2
  lnk =         (par[[12]]+par[[12+Npar]]*(t >= par[[12+2*Npar]])) #default log(100)
  rs0 =      exp(par[[13]]+par[[13+Npar]]*(t >= par[[13+2*Npar]])) #age-independent loss of S #default 0
  rn0 =      exp(par[[14]]+par[[14+Npar]]*(t >= par[[14+2*Npar]])) #age-independent loss of N #default 0
  #k23 =      exp(par[[15]]+par[[15+Npar]]*(t >= par[[15+2*Npar]]))
  
  dhea       = exp(par[[1+3*Npar]])
  lE2        = exp(par[[2+3*Npar]])
  ovulation  = exp(par[[3+3*Npar]])
  p32        = exp(par[[4+3*Npar]])
  x50        = exp(par[[5+3*Npar]])
  x5l        = exp(par[[6+3*Npar]])
  pr         = exp(par[[7+3*Npar]])
  rMin       = exp(par[[8+3*Npar]])
  fshSurge   = exp(par[[9+3*Npar]])
  g          = exp(par[[10+3*Npar]])
  E2Rn       = exp(par[[11+3*Npar]])
  RRn        = exp(par[[12+3*Npar]])
  lt50       = exp(par[[13+3*Npar]])
  
  #print(ovulation)
  
  #QSS
  #inhibin A
  #represents primary luteal phase feedback on FSH, stops growth
  x5 = x5l*state[["l"]]+x50
  
  lnamh = state[["lnn"]]
  amh   = exp(lnamh)
  lninhb = state[["lnn"]]
  
  #values depend on phase
  if( state[["l"]] > 0.5)
  {
    x3 = lE2+dhea
    x2 = g/x5/x3/(1+exp((lninhb-lnkn)*hillf))
  } else
  {
    rE2rn = state[["r"]]^E2Rn
    x2 = 0.5/rE2rn/p32*(-dhea+sqrt(dhea^2+4*g/(1+exp((lninhb-lnkn)*hillf))/x5*p32*rE2rn))     #exact inversion
    x3 = p32*x2*rE2rn+dhea
  }
  
  #decline of dormant follicles:
  dlns = -pn/(1+exp((lnamh-lnk)*hill))-h*exp(a*t)-rs0
  #antral follicles:
  dlnn =  pn/(1+exp((lnamh-lnk)*hill))*exp(state[["lns"]]-state[["lnn"]])-rnan*exp(an*t)-q*x2-rn0
  
  #this is presumably something like an exponential distribution or gamma-like if multiple steps
  #log helps normalize such distributions (i think exactly 0 is measure 0 so its fine) e.g. sum(rexp(10000) < 1e-6) is 0
  lnUsedForCycle = log(q)+log(x2)+(state[["lnn"]])
  antralState = Sigmoid((lnUsedForCycle-antralStateLocation)/antralStateScale)
  
  #radius of dominant follicle
  #assume menopause = no antral follicles
  #need a removal term to kill off eventually #put in events
  rRRn = state[["r"]]^RRn
  #print(state[["timer"]])
  #kill values:
  #30 too short
  #365 minimal deviation of normal growth trajectories but doesn't give up gracefully
  dr = pr*x2*rRRn*antralState
  
  #luteal phase - changes only via triggers
  dl = 0
  
  #exponentially averaged l
  dlave = (state[["l"]]-state[["lave"]])/90 #365.25
  #dlave = (state[["l"]]-state[["lave"]])/90 #365.25
  
  dtimer = 1
  
  #track removal
  dsdeath = h*exp(a*t+state[["lns"]])
  dsremoval = rs0
  dndeath = rnan*exp(an*t+state[["lnn"]])
  dfshloss = exp(lnUsedForCycle)
  dnremoval = rn0
  
  list(c(dlns,dlnn,dr,dl,dlave,dtimer,dsdeath,dsremoval,dndeath,dfshloss,dnremoval),x2=x2,x3=x3,x5=x5,antralState=antralState,amh=amh,lnamh=lnamh,lninhb=lninhb,
       dsdeath=dsdeath,dsremoval=dsremoval,dndeath=dndeath,dfshloss=dfshloss,dnremoval=dnremoval,dr=dr)
  
}


Plot.snfe = function(s, #sim object
                     targetAgg=agg0,
                     targetS=wallace,
                     tmRef=gReferenceSurvivalCurveNHANES, #not good
                     tpRef=gReferenceFollicularTime,
                     ageCol="age",
                     lCol="lave", #l or lave
                     aggByStatus=TRUE #should do this
)
{
  #notes:
  #don't compare to ALL nhanes survival curve, it doesn't make sense
  #because this includes hysterectomy that is NOT low S
  library(gridExtra)
  
  g = list()
  
  #s[[1]][,"meno"] = s[[1]][,"antralState"]
  v=c("lns","lnn","menostate","age","lnamh","lnfsh","lnp4","l","lave")
  aggs = aggregate(s[[1]][,v],by=list(ageCut=round(s[[1]][,"age"])),mean,na.rm=T,drop=F)
  aggs[,sprintf("%ssd",v)] = aggregate(s[[1]][,v],by=list(ageCut=round(s[[1]][,"age"])),sd,na.rm=T,drop=F)[,v]
  aggs[,sprintf("%shigh",v)] = aggregate(s[[1]][,v],by=list(ageCut=round(s[[1]][,"age"])),quantile,probs=pnorm(1),na.rm=T,drop=F)[,v]
  aggs[,sprintf("%slow",v)] = aggregate(s[[1]][,v],by=list(ageCut=round(s[[1]][,"age"])),quantile,probs=pnorm(-1),na.rm=T,drop=F)[,v]
  aggs[,sprintf("%sse",v)] = aggregate(s[[1]][,v],by=list(ageCut=round(s[[1]][,"age"])),SEM,na.rm=T,drop=F)[,v]
  
  aggs0=aggs
  #aggs1=aggs
  if(aggByStatus)
  {
    vtemp = c(v,"lns",lCol)
    s[[1]][,"notmenostate"] = 1-s[[1]][,"menostate"]
    s[[1]][,"lns2"] = s[[1]][,"lns"]^2 #for estimated SD
    vtemp2 = sprintf("%s_squared",vtemp)
    s[[1]][,vtemp2] = s[[1]][,vtemp]^2
    cuts = sort(unique(round(s[[1]][,"age"])))
    cuts = c(cuts[1]-.5,cuts+.5)
    aggs0 = ProbAgg(temp = s[[1]][, c(ageCol, vtemp,vtemp2, "notmenostate"), drop = FALSE],v=c(ageCol,"notmenostate",vtemp,vtemp2),cuts=cuts,probCol="notmenostate")
    
    aggs1 = ProbAgg(temp = s[[1]][, c(ageCol, vtemp,vtemp2, "menostate"), drop = FALSE],v=c(ageCol,"menostate",vtemp,vtemp2),cuts=cuts,probCol="menostate")
    
    
    aggs0[,sprintf("%sse",vtemp)]   = sqrt(aggs0[,vtemp2]-aggs0[,vtemp]^2)
    aggs0[,sprintf("%shigh",vtemp)] = aggs0[,vtemp]-aggs0[,sprintf("%sse",vtemp)]
    aggs0[,sprintf("%slow",vtemp)]  = aggs0[,vtemp]+aggs0[,sprintf("%sse",vtemp)]
    #aggs0[,"lnslow"]            = aggs0[,"lns"]-sqrt(aggs0[,"lns2"]-aggs0[,"lns"]^2)
    #aggs0[,"lnshigh"]           = aggs0[,"lns"]+sqrt(aggs0[,"lns2"]-aggs0[,"lns"]^2)
    
    aggs1[,sprintf("%sse",vtemp)]   = sqrt(aggs1[,vtemp2]-aggs1[,vtemp]^2)
    aggs1[,sprintf("%shigh",vtemp)] = aggs1[,vtemp]-aggs1[,sprintf("%sse",vtemp)]
    aggs1[,sprintf("%slow",vtemp)]  = aggs1[,vtemp]+aggs1[,sprintf("%sse",vtemp)]

    
    aggs0[,"menopause"] = 1-aggs0[,"notmenostate"]
    aggs1[,"menopause"] = aggs1[,"menostate"]
    #cols = c(ageCol,v,"menopause","lns",lCol)
    #aggs = rbind(aggs0[,cols],aggs1[,cols]) # to do
  }

  
  g[[1]] = ggplot(aggs0,aes(x=age,y=lave))+
    geom_point(aes(y=l),col="blue")+
    geom_line(col="blue")+
    geom_ribbon(aes(ymin=lave-lavese,ymax=lave+lavese),col=NA,fill='blue',alpha=.25)+
    geom_point(data=tpRef,aes(x=age,y=tl/tp))+geom_smooth(data=tpRef,aes(x=age,y=tl/tp),col='black')+
    theme_minimal(base_size=18)
  
  sf = survfit(Surv(s[[2]][,"tm"],event=s[[2]][,"status"])~1)
  plotdf = list()
  plotdf[[1]] = data.frame(t=sf$time,s=sf$surv,lower=sf$lower,upper=sf$upper,group="Sim")
  plotdf[[2]] = tmRef[,c("t","s","lower","upper")]
  plotdf[[2]][,"group"]="Reference"
  plotdf[[3]] = data.frame(t=aggs[,c("age")], s=1-aggs[,"menostate"])
  plotdf[[3]][,"lower"]=1-aggs[,"menostatehigh"]
  plotdf[[3]][,"upper"]=1-aggs[,"menostatelow"]
  plotdf[[3]][,"group"]="menostate"
  plotdf=do.call(rbind,plotdf)
  cols = c(Sim="blue",Reference="black",menostate="forestgreen")
  g[[2]] = ggplot(subset(plotdf,group!="Reference"),aes(x=t,y=s,ymin=lower,ymax=upper,colour=group,fill=group))+
    geom_point(data=subset(plotdf,group=="Reference"))+
    geom_line()+
    geom_ribbon(alpha=.3,colour=NA)+
    scale_colour_manual(values=cols)+
    scale_fill_manual(values=cols)+
    labs(x="Age",y="Menopause-free survival")+
    theme_minimal(base_size=14)+
    theme(legend.position=c(.3,.3),
          legend.title=element_blank())
  
  plotdf=list()
  plotdf[[1]] = aggs0[,c("age","lns")]
  plotdf[[1]][,"lower"]=aggs0[,"lnslow"]
  plotdf[[1]][,"upper"]=aggs0[,"lnshigh"]
  plotdf[[1]][,"group"]="Sim"
  plotdf[[2]] = data.frame(age=targetS[,"age"],lns=log(targetS[,"follicles"]),lower=NA,upper=NA,group="Reference")
  plotdf=do.call(rbind,plotdf)
  cols = c(Sim="blue",Reference="black")
  #names(cols)=c("Sim","Wallace et al")
  g[[3]] = ggplot(subset(plotdf,group=="Sim"),aes(x=age,y=lns,ymin=lower,ymax=upper,colour=group,fill=group))+
    geom_point(data=subset(plotdf,group=="Reference"))+
    geom_line()+
    geom_ribbon(alpha=.3,colour=NA)+
    scale_colour_manual(values=cols)+
    scale_fill_manual(values=cols)+
    labs(x="Age",y="ln(S) (non-growing follicles)")+
    scale_y_continuous(limits=c(1,NA))+
    theme_minimal(base_size=14)+
    theme(legend.position="none")
  
  
  plotdf=list()
  plotdf[[1]] = aggs[,c("age","lnamh","lnamhlow","lnamhhigh","lnfsh","lnfshlow","lnfshhigh","lnp4","lnp4low","lnp4high")]
  plotdf[[1]][,"group"]="Sim"
  plotdf[[2]] = data.frame(age=targetAgg[,"RIDAGEYR"],
                           lnamh=targetAgg[,"LBXAMH"],lnamhlow=targetAgg[,"LBXAMH"]-targetAgg[,"LBXAMHsd"],lnamhhigh=targetAgg[,"LBXAMH"]+targetAgg[,"LBXAMHsd"],
                           lnfsh=targetAgg[,"LBXFSH"],lnfshlow=targetAgg[,"LBXFSH"]-targetAgg[,"LBXFSHsd"],lnfshhigh=targetAgg[,"LBXFSH"]+targetAgg[,"LBXFSHsd"],
                           lnp4=targetAgg[,"LBXPG4"],lnp4low=targetAgg[,"LBXPG4"]-targetAgg[,"LBXPG4sd"],lnp4high=targetAgg[,"LBXPG4"]+targetAgg[,"LBXPG4sd"],
                           group="Reference")
  plotdf=do.call(rbind,plotdf)
  cols = c(Sim="blue",Reference="black")
  #names(cols)=c("Sim","Wallace et al")
  g[[4]] = ggplot(subset(plotdf,group=="Sim"),aes(x=age,y=lnamh,ymin=lnamhlow,ymax=lnamhhigh,colour=group,fill=group))+
    geom_pointrange(data=subset(plotdf,group=="Reference"))+
    geom_line()+
    geom_ribbon(alpha=.3,colour=NA)+
    scale_colour_manual(values=cols)+
    scale_fill_manual(values=cols)+
    labs(x="Age",y="ln(AMH)")+
    theme_minimal(base_size=14)+
    theme(legend.position="none")
  
  g[[5]] = ggplot(subset(plotdf,group=="Sim"),aes(x=age,y=lnfsh,ymin=lnfshlow,ymax=lnfshhigh,colour=group,fill=group))+
    geom_pointrange(data=subset(plotdf,group=="Reference"))+
    geom_line()+
    geom_ribbon(alpha=.3,colour=NA)+
    scale_colour_manual(values=cols)+
    scale_fill_manual(values=cols)+
    labs(x="Age",y="ln(FSH)")+
    theme_minimal(base_size=14)+
    theme(legend.position="none")
  
  g[[6]] = ggplot(subset(plotdf,group=="Sim"),aes(x=age,y=lnp4,ymin=lnp4low,ymax=lnp4high,colour=group,fill=group))+
    geom_pointrange(data=subset(plotdf,group=="Reference"))+
    geom_line()+
    geom_ribbon(alpha=.3,colour=NA)+
    scale_colour_manual(values=cols)+
    scale_fill_manual(values=cols)+
    labs(x="Age",y="ln(P4)")+
    theme_minimal(base_size=14)+
    theme(legend.position="none")
  
  
  
  
  
  nrow=2
  ncol=3
  return(marrangeGrob(g,nrow=nrow,ncol=ncol,top=NULL))
}

RMSE.snfe = function(s, #sim object 
                     targetAgg, #aggregated data
                     targetS=wallace, #wallace data
                     tpRef=gReferenceFollicularTime,
                     v = c("lnamh","lnfsh","lnp4"),
                     logScale=!(grepl("ln",v)),
                     ageCol="age",
                     lnsCol="lns",
                     lCol="lave", #"l" or "lave"
                     vtarget = c("LBXAMH","LBXFSH","LBXPG4"),
                     targetAgeCol="RIDAGEYR",
                     w="default", #weights
                     minW=1e-8, #ignore components if weight below this
                     nsim=100, #max number to fit with
                     ageLimits=c(20,60),
                     tmRef=gReferenceSurvivalCurveNHANES #better to not use this
)
{
  #correlation across features
  
  
  #age cuts
  targetAgg = targetAgg[targetAgg[,targetAgeCol] >= ageLimits[1] & targetAgg[,targetAgeCol] <= ageLimits[2], ]
  
  
  
  dt = c(diff(targetAgg[,targetAgeCol])/2,median(diff(targetAgg[,targetAgeCol])/2))
  
  df=s[[1]]
  #log scale
  for (j in 1:length(v))
  {
    if(logScale[j]) df[,v[j]] = log(df[,v[j]])
  }
  
  
  if(is.character(w))
  {
    w = c(1e1, #menopause survival curve
          1e-1, #lns
          1,   #period timing
          rep(1,length(vtarget)) #1/length(vtarget)
    )
    w=w/sum(w)
  }
  
  d = 0
  
  
  #print(dim(df))
  
  cuts = c(targetAgg[1,targetAgeCol]-dt[1],targetAgg[,targetAgeCol]+dt)
  agg = aggregate(df[,c(ageCol,lnsCol,"menostate",lCol,v),drop=F],
                  by=list(ageCut=cut(df[,ageCol],cuts)),mean,na.rm=T,drop=F)
  
  #menopause
  #menopause
  if( w[1] > minW)
  {
    #option 1. can be problematic due to pileup:
    #sf = survfit(Surv(s[[2]][,"tm"],event=s[[2]][,"status"])~1)
    #inds = do.call(c,lapply(tmRef[,"t"],FindMatchInd,y=sf$time,dropOutOfRange=FALSE))
    #d = w[1]*mean((sf$surv[inds]-tmRef[,"s"])^2,na.rm=T)
    #option 2.
    inds = do.call(c,lapply(tmRef[,"t"],FindMatchInd,y=agg[,"age"],dropOutOfRange=FALSE))
    
    d = d+w[1]*mean((1-agg[inds,"menostate"]-tmRef[,"s"])^2,na.rm=T)
  }
  
  
  #S
  if( w[2] > minW)
  {
    inds = do.call(c,lapply(targetS[,"age"],FindMatchInd,y=agg[,ageCol],dropOutOfRange=TRUE))
    d = d+w[2]*mean((agg[inds,lnsCol]-log(targetS[,"follicles"]))^2,na.rm=T)
  }
  
  #cycles
  if( w[3] > minW)
  {
    inds = do.call(c,lapply(tpRef[,"age"],FindMatchInd,y=agg[,ageCol],dropOutOfRange=TRUE))
    d = d+w[3]*mean((agg[inds,lCol]-tpRef[,"tl"]/tpRef[,"tp"])^2,na.rm=T)
  }
  
  
  
  #NHANES
  for (i in 1:length(vtarget))
  {
    if( w[i+3] > minW)
    {
      d = d+w[i+3]*mean((agg[,v[i]]-targetAgg[,vtarget[i]])^2,na.rm=T) 
    }
    
    #print(d)
  }
  
  
  return(d)
}

RMSEByStatus.snfe = function(s, #sim object 
                             targetAgg, #aggregated data by status
                             targetS=wallace, #wallace data
                             tpRef=gReferenceFollicularTime,
                             v = c("lnamh","lnfsh","lnp4"),
                             logScale=!(grepl("ln",v)),
                             ageCol="age",
                             lnsCol="lns",
                             lCol="lave", #"l" or "lave"
                             vtarget = c("LBXAMH","LBXFSH","LBXPG4"),
                             weights = sprintf("%sweight",vtarget),
                             targetAgeCol="RIDAGEYR",
                             targetStatusCol="menopause",
                             w="default", #weights
                             nsim=100, #max number to fit with
                             ageLimits=c(20,60),
                             tmRef=gReferenceSurvivalCurveNHANES,
                             anRef=gReferenceAnovulation,
                             minW=1e-8
)
{
  #looks not too bad, could work
  #warning("PROBLEM: this only works with heterogeneity and even then not necessarily, need to think of another way to do this")
  
  
  #age cuts
  targetAgg = targetAgg[targetAgg[,targetAgeCol] >= ageLimits[1] & targetAgg[,targetAgeCol] <= ageLimits[2], ]
  
  
  
  dt = unique(c(diff(targetAgg[,targetAgeCol])/2,median(diff(targetAgg[,targetAgeCol])/2)))
  
  df=s[[1]]
  #log scale
  for (j in 1:length(v))
  {
    if(logScale[j]) df[,v[j]] = log(df[,v[j]])
  }
  
  
  if(is.character(w))
  {
    w = c(1, #menopause survival curve
          1, #lns
          1, #cycles
          rep(1,length(vtarget)) #1/length(vtarget)
    )
    w=w/sum(w)
  }
  
  
  #print(colnames(df))
  
  cuts = c(targetAgg[1,targetAgeCol]-dt[1],targetAgg[,targetAgeCol]+dt)
  #print(colnames(df))
  agg = aggregate(df[,c(ageCol,lnsCol,"menostate",v),drop=F],by=list(ageCut=cut(df[,ageCol],cuts)),mean,na.rm=T,drop=F)
  
  d=0
  #print(w)
  
  #menopause - state independent
  if( w[1] > minW)
  {
    #option 1. can be problematic due to pileup:
    #sf = survfit(Surv(s[[2]][,"tm"],event=s[[2]][,"status"])~1)
    #inds = do.call(c,lapply(tmRef[,"t"],FindMatchInd,y=sf$time,dropOutOfRange=FALSE))
    #d = w[1]*mean((sf$surv[inds]-tmRef[,"s"])^2,na.rm=T)
    #option 2.
    inds = do.call(c,lapply(tmRef[,"t"],FindMatchInd,y=agg[,"age"],dropOutOfRange=FALSE))
    d = d+w[1]*mean((1-agg[inds,"menostate"]-tmRef[,"s"])^2,na.rm=T)
    #print(d)
  }
  
  
  #aggregate by state - state dependent
  df[,"notmenostate"] = 1-df[,"menostate"]
  agg0 = ProbAgg(temp = df[, c(ageCol, v, "notmenostate","lns",lCol), drop = FALSE],v=c(ageCol,"notmenostate","lns",v,lCol),cuts=cuts,probCol="notmenostate")
  
  agg1 = ProbAgg(temp = df[, c(ageCol, v, "menostate","lns",lCol), drop = FALSE],v=c(ageCol,"menostate","lns",v,lCol),cuts=cuts,probCol="menostate")
  
  status0 = targetAgg[,targetStatusCol] < .5
  status0[is.na(status0)]=F
  targetAgg0 = targetAgg[status0,,drop=F]
  inds = do.call(c,lapply(agg0[,ageCol],FindMatchInd,y=targetAgg0[,targetAgeCol],dropOutOfRange=TRUE))
  targetAgg0 = targetAgg0[inds,,drop=F]
  
  #debug:
  #print("check column alignment:")
  #print(data.frame(agg0[,c("age","notmenostate")],targetAgg0[,c("age","menopause")]))
  #print(all.equal(round(agg0[,"age"]),round(targetAgg0[,"age"])))

  
  status1 = targetAgg[,targetStatusCol] > .5
  status1[is.na(status1)]=F
  targetAgg1 = targetAgg[status1,,drop=F]
  inds = do.call(c,lapply(agg1[,ageCol],FindMatchInd,y=targetAgg1[,targetAgeCol],dropOutOfRange=TRUE))
  targetAgg1 = targetAgg1[inds,,drop=F]
  
  #debug:
  #print("check column alignment:")
  #print(data.frame(agg1[,c("age","menostate")],targetAgg1[,c("age","menopause")]))
  #print(all.equal(round(agg1[,"age"]),round(targetAgg1[,"age"])))
  
  #S - only includes pre-menopausal women
  if( w[2] > minW)
  {
    #print(agg0)
    inds = do.call(c,lapply(targetS[,"age"],FindMatchInd,y=agg0[,ageCol],dropOutOfRange=TRUE))
    #print(agg0[inds,lnsCol])
    d = d+w[2]*mean((agg0[inds,lnsCol]-log(targetS[,"follicles"]))^2,na.rm=T)
    #print(d)
  }
  
  #cycles - only includes pre-menopausal women
  if( w[3] > minW)
  {
    inds = do.call(c,lapply(tpRef[,"age"],FindMatchInd,y=agg0[,ageCol],dropOutOfRange=TRUE))
    d = d+w[3]*mean((agg0[inds,lCol]-tpRef[,"tl"]/tpRef[,"tp"])^2,na.rm=T)
    #print(d)
  }
  
  #NHANES
  for (i in 1:length(vtarget))
  {
    if( w[i+3] > minW)
    {
      #print(vtarget[i])
      #print(targetAgg[,vtarget[i]])
      #print(agg[,v[i]])
      #print(targetAgg0[,vtarget[i]])
      #print(mean(targetAgg0[,weights[i]]*(agg0[,v[i]]-targetAgg0[,vtarget[i]])^2,na.rm=T))
      #print(w[i+3])
      d = d+w[i+3]*mean(targetAgg0[,weights[i]]*(agg0[,v[i]]-targetAgg0[,vtarget[i]])^2,na.rm=T)
      
      #print(targetAgg1[,vtarget[i]])
      #print(mean(targetAgg0[,weights[i]]*(agg1[,v[i]]-targetAgg1[,vtarget[i]])^2,na.rm=T))
      d = d+w[i+3]*mean(targetAgg1[,weights[i]]*(agg1[,v[i]]-targetAgg1[,vtarget[i]])^2,na.rm=T)
      #print(w[i+2])
      #print(d)
    }
  }
  
  
  return(d)
}

Fit.snfe = function(
    targetAgg,
    targetRef=gReferenceSurvivalCurveNHANES,
    targetS=wallace,
    targetPeriods=gReferenceFollicularTime,
    t=seq(0,80*365.25,by=180),
    nsim=1,
    Ntm=200,
    statePar0=c(lns=12.7,lnn=log(100),r=5e-2,lnssd=.5,lnnsd=0,rsd=0),
    lbStatePar0=c(statePar0[1:3]-1,.3,0,0),
    ubStatePar0=c(statePar0[1:3]+1,1,1,1),
    fixStatePar=rep(T,length(statePar0)),
    minAMH=-4,
    minP4=1,
    obsPar0=c(amh=-5,fsh=1.5,p4=6),
    lbObsPar0=obsPar0-5,
    ubObsPar0=obsPar0+5,
    fixObsPar=rep(F,length(obsPar0)),
    fbPar0=log(c(dhea=0.1, lE2=.4, ovulation=1.5, p32=1, x50=.5, x5l=1, pr=2/14,rMin=5e-2,
                     fshSurge=1e-10,g=1,E2Rn=4,RRn=2,lt50=12.4)), #feedback parameters
    lbFBPar0=fbPar0-2,
    ubFBPar0=fbPar0+2,
    fixFBPar=c(dhea=F, lE2=F, ovulation=F, p32=T, x50=T, x5l=T, pr=F,rMin=F,
               fshSurge=T,g=T,E2Rn=T,RRn=T,lt50=T),
    dynPar0 = log(c(p=.0016,r=1e-10,h=5e-6,a=.089/365.25,hill=2,kn=400,hillf=2,an=1e-10,
                    q=1e-2,antralStateLocation=10/28,antralStateScale=.5,k=100,rs0=1e-10,rn0=1e-10)),
    lbDynPar0 = dynPar0-2,
    ubDynPar0 = dynPar0+2,
    fixDynPar = c(p=F,r=F,h=F,a=T,hill=T,kn=F,hillf=T,an=T,
                  q=F,antralStateLocation=T,antralStateScale=T,k=T,rs0=T,rn0=T),
    dDynPar0=rep(0,length(dynPar0)),
    lbDDynPar0=rep(-2,length(dynPar0)),
    ubDDynPar0=rep(2,length(dynPar0)),
    fixDDynPar = rep(T,length(dynPar0)),
    tDynPar0 = rep(0,length(dynPar0)),
    lbTDynPar0=rep(0,length(dynPar0)),
    ubTDynPar0=rep(60,length(dynPar0)),
    fixTDynPar = rep(T,length(dynPar0)),
    optimizer=c("NLOPT_GN_MLSL","NLOPT_LN_BOBYQA"), #NLOPT_GN_MLSL_LDS
    maxeval=c(3e2,3e2),
    rmseWeights=c(1,1,1,1,1),
    targetAgeCol="RIDAGEYR",
    ageLimits=c(20,60),
    includeSim=TRUE,
    fixedSeed=TRUE,
    lossByStatus = TRUE, #startify loss by status?
    mc.cores=1 #for sim
)
{
  #to do:
  #we probably need inhibin A to get FSH right, may be hard/impossible to fit right now
  #e2 could be better for fitting then
  
  
  #4 parameter types:
  #1. dynamical ode parameters
  #2. dynamical state parameters
  #3. observation parameters
  #4. feedback parameters
  
  #optimizer="NLOPT_LN_NELDERMEAD"
  #optimizer="NLOPT_GN_ISRES"
  #optimizer="NLOPT_LN_COBYLA"
  #optimizer="NLOPT_LN_BOBYQA" #fast
  #optimizer=c("NLOPT_LD_AUGLAG","NLOPT_LN_BOBYQA")
  
  if(dynPar0[4] > 1e-2) warning("aging rate in S is very large, are you sure you're on the days scale?")
  if(dynPar0[8] > 1e-2) warning("aging rate in N is very large, are you sure you're on the days scale?")
  
  if(lossByStatus)
  {
    RMSELOSS = RMSEByStatus.snfe # #
    
    #make sure agg is sorted
    if(!any(grepl("menopause",colnames(targetAgg)))) stop("menopause column not found in targetAgg, you must have it to run lossByStatus=TRUE")
    targetAgg = targetAgg[sort.list(targetAgg[,"menopause"]),]
  } else RMSELOSS = RMSE.snfe
  
  
  targetAgg = targetAgg[targetAgg[,targetAgeCol] >= ageLimits[1] & targetAgg[,targetAgeCol] <= ageLimits[2], ]
  
  #dt = c(diff(targetAgg[,targetAgeCol])/2,median(diff(targetAgg[,targetAgeCol])/2))
  #ageCuts = c(targetAgg[1,targetAgeCol]-dt[1],targetAgg[,targetAgeCol]+dt)
  ages=sort(unique(targetAgg[,targetAgeCol]))
  dt = c(diff(ages)/2,median(diff(ages)/2))
  ageCuts = c(ages[1]-dt[1],ages+dt)
  
  
  AMHObj = function(par,y,target)
  {
    y=pmax(minAMH,y+par)
    return(mean((y-target)^2,na.rm=T))
  }
  FSHObj = function(par,y,target)
  {
    y=y+par
    return(mean((y-target)^2,na.rm=T))
  }
  P4Obj = function(par,y,target)
  {
    y=pmax(minP4,y*par)
    return(mean((y-target)^2,na.rm=T))
  }
  
  
  
  
  
  #globals
  Nstate=length(statePar0)
  Nobs=length(obsPar0)
  Ndyn=length(dynPar0)
  Nfb =length(fbPar0)
  
  #variable #idk how scope works here - to do check
  amhPar = obsPar0[1]
  fshPar = obsPar0[2]
  p4Par  = obsPar0[3]
  
  #figure out which parameters are fixed and which aren't
  if(length(statePar0)!=length(lbStatePar0)) stop("|statePar0| != length(lbStatePar0)")
  if(length(statePar0)!=length(ubStatePar0)) stop("|statePar0| != length(ubStatePar0)")
  if(length(dynPar0)!=length(lbDynPar0)) stop("|dynPar0| != length(lbDynPar0)")
  if(length(dynPar0)!=length(ubDynPar0)) stop("|dynPar0| != length(ubDynPar0)")
  if(length(dDynPar0)!=length(lbDDynPar0)) stop("|dDynPar0| != length(lbDDynPar0)")
  if(length(dDynPar0)!=length(ubDDynPar0)) stop("|dDynPar0| != length(ubDDynPar0)")
  if(length(tDynPar0)!=length(lbTDynPar0)) stop("|tDynPar0| != length(lbTDynPar0)")
  if(length(tDynPar0)!=length(ubTDynPar0)) stop("|tDynPar0| != length(ubTDynPar0)")
  if(length(fbPar0)!=length(lbFBPar0)) stop("|fbPar0| != length(lbFBPar0)")
  if(length(fbPar0)!=length(ubFBPar0)) stop("|fbPar0| != length(ubFBPar0)")
  
  defaultPar=c(statePar0,dynPar0,dDynPar0,tDynPar0,fbPar0)
  varyInds=which(!c(fixStatePar,fixDynPar,fixDDynPar,fixTDynPar,fixFBPar))
  defaultParLB=c(lbStatePar0,lbDynPar0,lbDDynPar0,lbTDynPar0,lbFBPar0)
  names(defaultParLB)=names(defaultPar)
  defaultParUB=c(ubStatePar0,ubDynPar0,ubDDynPar0,ubTDynPar0,ubFBPar0)
  names(defaultParUB)=names(defaultPar)
  
  Obj = function(par,ret="e")
  {
    p = defaultPar
    p[varyInds]=par
    statePar=p[1:Nstate]
    dynPar  =p[1:Ndyn+Nstate]
    dDynPar =p[1:Ndyn+Ndyn+Nstate]
    tDynPar =p[1:Ndyn+2*Ndyn+Nstate]
    fpPar   =p[1:Nfb+3*Ndyn+Nstate]
    st=c(lns=statePar[1],lnn=statePar[2],r=fpPar[8],l=0,lave=0,timer=0,sdeath=0,sremoval=0,ndeath=0,fshloss=0,nremoval=0)
    names(st)=c("lns","lnn","r","l","lave","timer","sdeath","sremoval","ndeath","fshloss","nremoval")
    if(fixedSeed) set.seed(1234)
    
    s=tryCatch(Sim.snfe(state0=st,
                        par=dynPar,
                        dpar=dDynPar,
                        td=tDynPar,
                        hetSD = c(statePar[1:3+3]),
                        amhPar=0, #ignore these, will optimize later
                        minAMH=-Inf,
                        fshPar=0,
                        minP4=-Inf,
                        p4Par=1,
                        t = t,
                        n=nsim,
                        Ntm=Ntm,
                        mc.cores=mc.cores
    ),error=function(e){return(NA)})
    if(all(is.na(s))) 
    {
      if(ret=="par") return(obsPar0)
      else return(1e10) #sim failed
    }
    #set default values - in case ode silently failed
    s[[1]][is.na(s[[1]][,"lnamh"]),"lnamh"] = -1
    s[[1]][is.na(s[[1]][,"lnfsh"]),"lnfsh"] = -1
    s[[1]][is.na(s[[1]][,"lnp4"]),"lnp4"] = -1
    
    #optimize obs par:
    if(lossByStatus)
    {
      s[[1]][,"menopause"] = s[[1]][,"menostate"]
      s[[1]][,"notmenopause"] = 1-s[[1]][,"menostate"]
      #print(head(s[[1]]))
      agg0 = ProbAgg(temp = s[[1]][, c("age", c("lnamh","lnfsh","lnp4"), "notmenopause"), drop = FALSE],
                     v=c("age","notmenopause","lnamh","lnfsh","lnp4"),cuts=ageCuts,probCol="notmenopause")
      agg0[,"menopause"] = 1-agg0[,"notmenopause"]
      #print(agg0[,"age"])
      #print(dim(agg0))
      
      agg1 = ProbAgg(temp = s[[1]][, c("age", c("lnamh","lnfsh","lnp4"), "menopause"), drop = FALSE],
                     v=c("age","menopause","lnamh","lnfsh","lnp4"),cuts=ageCuts,probCol="menopause")
      #print(dim(agg1))
      
      #print("merging")
      #print(colnames(agg0))
      #print(colnames(agg1))
      agg = rbind(agg0[,colnames(agg1),drop=F],agg1)
      
      #print(agg)
      
      #debug:
      #print("check column alignment:")
      #print(dim(agg))
      #print(dim(targetAgg))
      #print(agg[,"age"])
      #print(targetAgg[,"age"])
      #print(data.frame(agg[,c("age","menopause")],targetAgg[,c("age","menopause")]))
      #print(all.equal(round(agg[,"age"]),round(targetAgg[,"age"])))
      #print(all.equal(agg[,"menopause"],targetAgg[,"menopause"]))
    } else
    {
      agg = aggregate(s[[1]][,c("lnamh","lnfsh","lnp4"),drop=F],
                      by=list(ageCut=cut(s[[1]][,"age"],ageCuts)),mean,na.rm=T,drop=F)
    }

    
    #amh
    if(fixObsPar[1]) amhPar = obsPar0[1]
    else
    {
      op=optim(obsPar0[1],AMHObj,method="Brent",lower=lbObsPar0[1],upper=ubObsPar0[1],
               y=agg[,"lnamh"],target=targetAgg[,"LBXAMH"])
      amhPar = op$par
    }
    
    #fsh
    if(fixObsPar[2]) fshPar = obsPar0[2]
    else
    {
      op=optim(obsPar0[2],FSHObj,method="Brent",lower=lbObsPar0[2],upper=ubObsPar0[2],
               y=agg[,"lnfsh"],target=targetAgg[,"LBXFSH"])
      fshPar = op$par
    }
    #p4
    if(fixObsPar[3]) p4Par = obsPar0[3]
    else
    {
      op=optim(obsPar0[3],P4Obj,method="Brent",lower=lbObsPar0[3],upper=ubObsPar0[3],
               y=agg[,"lnp4"],target=targetAgg[,"LBXPG4"])
      p4Par = op$par
    }
    
    if(ret=="par") return(c(amhPar,fshPar,p4Par))
    
    s[[1]][,"lnamh"]=pmax(minAMH,s[[1]][,"lnamh"]+amhPar)
    s[[1]][,"lnfsh"]=s[[1]][,"lnfsh"]+fshPar
    s[[1]][,"lnp4"]= pmax(minP4,s[[1]][,"l"]*p4Par)
    
    r = RMSELOSS(s,targetAgg = targetAgg,targetS = targetS,tmRef = targetRef,tpRef=targetPeriods,
                  w=rmseWeights,targetAgeCol=targetAgeCol)
    if(is.nan(r))
    {
      warning("RMSELOSS failed")
      print(r)
      return(1e10)
    }
    return(r)
  }
  
  
  opts = list(algorithm = optimizer,xtol_rel = 1e-6,maxeval = maxeval,print_level=0) 
  if(length(optimizer)>1)
  {
    opts = list( algorithm = optimizer[1],maxeval = maxeval[1],xtol_rel = 1e-6,
                 local_opts = list(algorithm = optimizer[2],xtol_rel = 1e-6,maxeval = maxeval[2]) ) 
  }

  par0=defaultPar[varyInds]
  lb=defaultParLB[varyInds]
  ub=defaultParUB[varyInds]
  if(any(lb > par0))
  {
    print("par0:")
    print(par0)
    print("lb:")
    print(lb)
    print('offender:')
    print(which(lb > par0))
    print(par0[lb > par0])
    stop("lb > par0")
  }
  if(any(ub < par0))
  {
    print("par0:")
    print(par0)
    print("ub:")
    print(ub)
    print('offender:')
    print(which(lb > par0))
    print(par0[lb > par0])
    stop("ub < par0")
  }
  
  if(maxeval[1] < 0) return(Obj(par0)) #debug
  
  #print(length(par0))
  #print(length(lb))
  #print(length(ub))
  #print(defaultPar)
  op = nloptr::nloptr(
    x0 = par0,
    eval_f = Obj,
    lb=lb,ub=ub,
    opts = opts,
    ret="e"
  )
  results = list(op=op)
  results$par = list(defaultPar=defaultPar,varyInds=varyInds,par0=par0,lb=lb,ub=ub)
  p=defaultPar
  p[varyInds]=op$solution
  statePar=p[1:Nstate]
  dynPar  =p[1:Ndyn+Nstate]
  dDynPar =p[1:Ndyn+Ndyn+Nstate]
  tDynPar =p[1:Ndyn+2*Ndyn+Nstate]
  fbPar   =p[1:Nfb+3*Ndyn+Nstate]
  
  #get obs par
  obsPar=Obj(op$solution,ret="par")
  
  results$fitPar=list(statePar=statePar,obsPar=obsPar,dynPar=dynPar,
                      dDynPar=dDynPar,tDynPar=tDynPar,fbPar=fbPar)
  if(includeSim)
  {
    results$sim = tryCatch(Sim.snfe(results),error=function(e){return(e)})
  }
  
  return(results)
}

Sim.snfe = function(fit=NULL,
                    state0=c(lns=12.7,lnn=log(100),r=5e-2,l=0,lave=0,timer=0,sdeath=0,sremoval=0,ndeath=0,fshloss=0,nremoval=0), 
                    fbPar=log(c(dhea=0.1, lE2=.4, ovulation=1.5, p32=1, x50=.5, x5l=1, 
                                pr=2/14,rMin=5e-2,fshSurge=1e-10,g=1,E2Rn=4,RRn=2,lt50=12.4)), #feedback parameters #I made g bigger to account for inhibin
                    par=log(c(p=.0016,r=1e-10,h=5e-6,a=.089/365.25,hill=2,kn=400,hillf=2,an=1e-10,
                              q=1e-2,antralStateLocation=10/28,antralStateScale=.5,k=100,rs0=1e-10,rn0=1e-10)),
                    dpar=rep(0,length(par)), #change in parameter
                    td=rep(0,length(par)), #age at which parameter changed
                    t = seq(0,80*365.25,by=180), #spacing shouldn't matter
                    n=50, #heterogeneity
                    hetSD = c(.5,0,.2), #lns,lnn,rmin #min to get some heterogeneity in timing
                    amhPar=-5,
                    minAMH=-4,
                    fshPar=.75,
                    p4Par=6,
                    minP4=1,
                    Ntm=50+150*(n<1.01), #number of tm per sim
                    dropOutOfRange=F,#for tm
                    mc.cores=1 
)
{
  #notes:
  #you'll get pileup at min(t) and max(t) for tm because menostate doesn't go exactly [0,1]
  #set dropOutOfRange=TRUE to get an ad hoc fix
  
  if(!is.null(fit))
  {
    state0=c(fit[["fitPar"]][["statePar"]][1:3],rep(0,8))
    names(state0)=c("lns","lnn","r","l","lave","timer","sdeath","sremoval","ndeath","fshloss","nremoval")
    hetSD=fit$fitPar$statePar[1:3+3]
    amhPar=fit$fitPar$obsPar[1]
    fshPar=fit$fitPar$obsPar[2]
    p4Par=fit$fitPar$obsPar[3]
    par =fit$fitPar$dynPar
    dpar=fit$fitPar$dDynPar
    td  =fit$fitPar$tDynPar 
    fbPar =fit$fitPar$fbPar
  }
  
  state0[3]=exp(fbPar[8])
  #print(state0)
  
  if(mc.cores > 1 & n > 1)
  {
    #not fully validated but looks good
      #for some reason set.seed() isn't giving exactly the same results (???)
    library(parallel)
    l = list()
    l[[1]] = state0
    for (i in 2:n)
    {
      st =state0
      st[1] = rnorm(1,state0[1],hetSD[1])
      st[2] = rnorm(1,state0[2],hetSD[2])
      st[3] = exp(rnorm(1,log(state0[3]),hetSD[3]))
      l[[i]] = st
    }
    MCFUN = function(st0)
    {
      return(Sim.snfe(state0=st0,
      fbPar=fbPar,
      par=par,
      dpar=dpar, #change in parameter
      td=td, #age at which parameter changed
      t = t, #spacing shouldn't matter
      n=1, #heterogeneity
      hetSD = hetSD, #lns,lnn,rmin #min to get some heterogeneity in timing
      amhPar=amhPar,
      minAMH=minAMH,
      fshPar=fshPar,
      p4Par=p4Par,
      minP4=minP4,
      Ntm=Ntm, #number of tm per sim
      dropOutOfRange=dropOutOfRange,
      mc.cores=1))
    }
    res = mclapply(l,MCFUN,mc.cores=mc.cores)
    out = list()
    tm = list()
    for (i in 1:length(res))
    {
      out[[i]] = res[[i]][[1]]
      tm[[i]]  = res[[i]][[2]]
    }
    out = do.call(rbind,out)
    tm = do.call(rbind,tm)
    
    return(list(df=out,tm=tm))
    #return("mc.cores > 1 not yet supported (to do using recursion!)")
  }
  
  st = state0
  out = ode(y = st, times = t, func = ode.snfe, parms = c(par,dpar,td,fbPar),
            rootfunc = rootfunc.snfe,
            events = list(func = eventfunc.snfe, root = TRUE))
  out = data.frame(out)
  
  out[,"age"]=out[,"time"]/365.25
  out[,"run"]=1
  out[,"menostate"]=1-out[,"antralState"]
  
  tm = data.frame(lns0=as.numeric(st[1]),lnn0=as.numeric(st[2]),tm=rep(NA_real_,Ntm),run=1)
  tm[,"tm"] = out[do.call(c,lapply(runif(nrow(tm),0,1),FindMatchInd,y=out[,"menostate"],dropOutOfRange=dropOutOfRange)),"age"]
  tm[,"last_age"] = max(out[,"age"],na.rm=T)
  
  if(n<=1)
  {
    #add log amh/fsh
    out[,"lnamh"]=pmax(minAMH,out[,"lnamh"]+amhPar)
    out[,"lnfsh"]=log(out[,"x2"])+fshPar
    out[,"lnp4"]= pmax(minP4,out[,"l"]*p4Par)
    
    #add censorship
    tm[,"status"] = 1*!is.na(tm[,"tm"])
    tm[is.na(tm[,"tm"]),"tm"] = tm[is.na(tm[,"tm"]),"last_age"]
    
    return(list(df=out,tm=tm))
  } else
  {
    tm  = list(tm)
    out = list(out)
    for (i in 2:n)
    {
      st[1] = rnorm(1,state0[1],hetSD[1])
      st[2] = rnorm(1,state0[2],hetSD[2])
      st[3] = exp(rnorm(1,log(state0[3]),hetSD[3]))
      out[[i]] = ode(y = st, times = t, func = ode.snfe, parms = c(par,dpar,td,fbPar),
                     rootfunc = rootfunc.snfe,
                     events = list(func = eventfunc.snfe, root = TRUE))
      out[[i]] = data.frame(out[[i]])
      out[[i]][,"age"]=out[[i]][,"time"]/365.25
      out[[i]][,"run"]=i
      out[[i]][,"menostate"]=1-out[[i]][,"antralState"]
      
      tm[[i]] = data.frame(lns0=as.numeric(st[1]),lnn0=as.numeric(st[2]),tm=rep(NA_real_,Ntm),run=i)
      tm[[i]][,"tm"] = out[[i]][do.call(c,lapply(runif(nrow(tm[[i]]),0,1),FindMatchInd,y=out[[i]][,"menostate"],dropOutOfRange=dropOutOfRange)),"age"]
      tm[[i]][,"last_age"] = max(out[[i]][,"age"],na.rm=T)
    }
    out = do.call(rbind,out)
    tm = do.call(rbind,tm)
    
    out[,"lnamh"]=pmax(minAMH,out[,"lnamh"]+amhPar)
    out[,"lnfsh"]=log(out[,"x2"])+fshPar
    out[,"lnp4"]= pmax(minP4,out[,"l"]*p4Par)
    
    #add censorship
    tm[,"status"] = 1*!is.na(tm[,"tm"])
    tm[is.na(tm[,"tm"]),"tm"] = tm[is.na(tm[,"tm"]),"last_age"]
    
    return(list(df=out,tm=tm))
  }
  
}
####end aging + feedback, SNFE model

####S Model with heterogeneity (shet) (autonomous S model with fixed conversion to AMH)

Detection = function(x, lnLOD = log(0.02), beta = 0.75) {
  #detection limits:
  #AMH: 0.02
  #FSH: 0.21
  #PG4: 0.608 
  z = (x - lnLOD) / beta
  lnLOD + beta * (pmax(z, 0) + log1p(exp(-abs(z))))
}

## d/dx Detection(x).  Note the shift AND the /beta -- both were missing.
DetectionGrad = function(x, lnLOD = log(0.02), beta = 0.75) {
  stats::plogis((x - lnLOD) / beta)
}

ode.shet = function(t, state, par, basisFunctions,hyperPar=c(log(1),12.5,log(3))) {
  
  #parameters in gradient
  lnp = par[[1]]
  p  = exp(lnp)
  lnk=     par[[2]]
  n  = exp(par[[3]]) #should be ~2
  
  #parameters not in gradient
  menarcheScale= exp(hyperPar[3])
  menarcheRise = (hyperPar[[1]]) #should be ~exp(log(1)) = 1 #TODO CHECK THIS
  tcp          =     hyperPar[[2]]  #should be ~12.5
  
  #print(c(p,lnk,n,menarcheRise,tcp))
  #print(hyperPar)
  
  
  nb = length(basisFunctions)
  
  r = 0
  for (i in seq_len(nb)) r = r + par[[i + 3]] * basisFunctions[[i]](t)
  
  #quadratic solution of QSS:
  #lnamh = menarcheRise * (stats::plogis((t - tcp) / menarcheScale) - 1) + lnk-log(2)+log(-1+sqrt(1+4*exp(lnp+state[["lns"]]-lnk-lnrn))) #quadratic solution
  #N ~ S^1/2 approximation
  lnamh = menarcheRise * (stats::plogis((t - tcp) / menarcheScale) - 1) + state[["lns"]]/2
  
  
  amhfb  = stats::plogis(-n * (lnamh - lnk))    
  lnamhfb = stats::plogis(-n * (lnamh - lnk),log.p = T)    
  #damhfb = stats::dlogis(-n * (lnamh - lnk))     #underflow problem past age ~65
  pdamhfb = exp(lnp+stats::dlogis(-n * (lnamh - lnk),log=T))  
  
  dlns   = -exp(r) - p * amhfb
  dfdlns = - (-n) * pdamhfb/2                    # df/dlns
  
  gr = c(
    dfdlns * state[["lnsp"]] - exp(lnp+lnamhfb),     #d/dlnp
    dfdlns * state[["lnsk"]] - (n) * pdamhfb,    #d/dlnk          
    dfdlns * state[["lnsn"]] + (n) * (lnamh - lnk) * pdamhfb #d/dlnn
  )
  
  for (i in seq_len(nb)) {
    gr[i + 3] = dfdlns * state[[sprintf("lnsb%02d", i)]] - exp(r) * basisFunctions[[i]](t)
  }
  

  
  aging_rate=exp(r+state[["lns"]])
  ln_feedback_rate=log(p)+lnamhfb+state[["lns"]]
  feedback_rate=exp(ln_feedback_rate)
  #list(c(dlns,aging_rate,feedback_rate, gr),aging_rate=aging_rate,feedback_rate=feedback_rate,ln_feedback_rate=ln_feedback_rate,lnamh=lnamh)
  list(c(dlns,aging=aging_rate,feedback=feedback_rate, gr),aging_rate=aging_rate,feedback_rate=feedback_rate,ln_feedback_rate=ln_feedback_rate,lnamh=lnamh,r=r)
}


ode.int.shet = function(t, state, par, basisFunctions,
                        intStart=0,intStop=1e4,intPar=rep(0,10),intBPar=rep(0,100),
                        hyperPar=c(log(5),12.5,log(3))) {
  #interventions
  #parameters in gradient
  lnp = par[[1]]
  #p  = exp(lnp)
  #lnk=     par[[2]]
  #n  = exp(par[[3]]) #should be ~2
  #interventions:
  intervene = 1*(t >= intStart & t < intStop)
  p      = exp(par[[1]]+intPar[[1]]*intervene) #dp
  lnk    = par[[2]]+intPar[[2]]*intervene #dlnk
  n      = exp(par[[3]]+intPar[[3]]*intervene) #dn
  dlnamh = intPar[[4]]*intervene
  rs     = (intPar[[5]]*intervene) #*(abs(intPar[[5]]) > 1e-8) #kill s
  tshifted = t - intPar[[6]]*intervene #shift time for basis
  #tscaled     = tshifted*(1+intPar[[7]]*intervene) #scale time for basis
  tscaled     = tshifted*exp(intPar[[7]]*intervene) #scale time for basis
  
  #parameters not in gradient
  menarcheScale= exp(hyperPar[3])
  menarcheRise = (hyperPar[[1]]) #should be ~exp(log(1)) = 1 #TODO CHECK THIS
  tcp          =     hyperPar[[2]]  #should be ~12.5
  
  #print(c(p,lnk,n,menarcheRise,tcp))
  
  #print(hyperPar)
  #print(intPar)
  #print(intBPar)
  
  #print(intervene)
  
  nb = length(basisFunctions)
  
  r = 0
  for (i in seq_len(nb)) r = r + (par[[i + 3]] + intBPar[[i]]*intervene) * basisFunctions[[i]](tscaled)
  
  
  lnamh = menarcheRise * (stats::plogis((t - tcp) / menarcheScale) - 1) + state[["lns"]]/2 +dlnamh
  
  
  amhfb  = stats::plogis(-n * (lnamh - lnk))    
  lnamhfb = stats::plogis(-n * (lnamh - lnk),log.p = T)    
  #damhfb = stats::dlogis(-n * (lnamh - lnk))     #underflow problem past age ~65
  pdamhfb = exp(lnp+stats::dlogis(-n * (lnamh - lnk),log=T))  
  
  dlns   = -exp(r) - p * amhfb - rs
  #dfdlns = - (-n) * pdamhfb/2                    # df/dlns
  dfdlns = 0
  
  #don't bother computing gradient
  gr = rep(0,nb+3)
  

  
  aging_rate=exp(r+state[["lns"]])
  ln_feedback_rate=log(p)+lnamhfb+state[["lns"]]
  feedback_rate=exp(ln_feedback_rate)

  list(c(dlns,aging=aging_rate,feedback=feedback_rate, gr),aging_rate=aging_rate,feedback_rate=feedback_rate,ln_feedback_rate=ln_feedback_rate,lnamh=lnamh,r=r)
}

Predict.int.shet =function(par,                 # full parameter vector (ODE params, logloc, logsc, amhsc)
                       basisFunctions,
                       intPar=NULL, #intervention dynamical parameters, see ode.int.shet
                       intBPar=NULL, #interventions on basis parameters
                       fit=NULL,
                       lns0     = 12.7,     # mean initial condition
                       lns0sd   = 0.5,      # sd of initial condition across women
                       gridSize = 9,        # quadrature nodes (use the same value as the fit)
                       times    = seq(0, 65, by = 0.5),
                       hyperPar = c(log(5), 12.5,log(3)),
                       lnLOD    = log(0.02),  # AMH detection limit (log scale)
                       beta     = 0.75,       # softness of the detection floor
                       epsilon  = 1e-6,
                       rtol = 1e-8, atol = 1e-8,
                       mc.cores = 1,
                       event=NULL,
                       eventPar=c(20,log(2)), #time and par
                       intStart=0,
                       intStop=1e4,
                       Nsamp=1e3 #internal for computing survival stats
)
{
  
  #event happens?
  performEvent=FALSE
  EventFunc=NULL
  if(!is.null(event))
  {
    eventTime=eventPar[1]
    performEvent=TRUE
    if(tolower(event)=="sdeath")
    {
      
      EventFunc <- function(t, state, par,...) {
        state["lns"] <- state["lns"] - eventPar[2]
        return(state)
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
  Np = nb + 3
  stopifnot(length(par) == Np + 3)
  
  if(is.null(intPar)) intPar=rep(0,100)
  if(is.null(intBPar)) intBPar=rep(0,nb)
  
  #print("hyperPar:")
  #print(hyperPar)
    
  ## ---- parameters ----
  lnp   = par[1];  p = exp(lnp)
  lnk   = par[2]
  n     = exp(par[3])
  L     = exp(par[Np + 1])            # menopause location (on ln feedback rate)
  S     = exp(par[Np + 2])            # menopause scale
  amhsc = par[Np + 3]                 # AMH offset (log scale)
  menarcheScale= exp(hyperPar[[3]])
  menarcheRise = (hyperPar[[1]])
  tcp          = hyperPar[[2]]
  
  ## ---- quadrature over the initial condition ----
  gq    = statmod::gauss.quad.prob(gridSize, "normal", mu = lns0, sigma = lns0sd)
  nodes = gq$nodes
  wq    = gq$weights                  # sum(wq) = 1
  
  ## ---- solve the ODE at each node ----
  #state0 = c(lns = NA_real_, aging_rate = 0, feedback_rate = 0, lnsp = 0, lnsk = 0, lnsn = 0) #CLAUDE fucked up here
  state0 = c(lns = NA_real_, aging_total = 0, feedback_total = 0, lnsp = 0, lnsk = 0, lnsn = 0)
  for (i in seq_len(nb)) state0[[sprintf("lnsb%02d", i)]] = 0
  
  times    = sort(unique(times))
  odeTimes = sort(unique(c(0, times)))  # the ODE must start at 0
  
  if(performEvent)
  {
    odeTimes = sort(unique(c(0, times,eventTime)))

    
    
    solveNode = function(q) {
      st = state0
      st[["lns"]] = nodes[q]
      #print(deSolve::ode(y = st, times = odeTimes, func = ode.int.shet,
      #                   parms = par[1:Np], basisFunctions = basisFunctions,
      #                   intStart=intStart,intStop=intStop,intPar=intPar,intBPar=intBPar,
      #                   hyperPar = hyperPar, rtol = rtol, atol = atol,
      #                   events = list(func = EventFunc,time = eventTime))) #debug
      out = try(deSolve::ode(y = st, times = odeTimes, func = ode.int.shet,
                             parms = par[1:Np], basisFunctions = basisFunctions,
                             intStart=intStart,intStop=intStop,intPar=intPar,intBPar=intBPar,
                             hyperPar = hyperPar, rtol = rtol, atol = atol,
                             events = list(func = EventFunc,time = eventTime)),
                silent = TRUE)
      if (inherits(out, "try-error"))    return(NULL)
      if (nrow(out) < length(odeTimes))  return(NULL)
      if (anyNA(out))                    return(NULL)
      out[match(times, odeTimes), , drop = FALSE]
    }
    
  } else
  {
    solveNode = function(q) {
      st = state0
      st[["lns"]] = nodes[q]
      #print(deSolve::ode(y = st, times = odeTimes, func = ode.int.shet,
      #                   parms = par[1:Np], basisFunctions = basisFunctions,
      #                   intStart=intStart,intStop=intStop,intPar=intPar,intBPar=intBPar,
      #                   hyperPar = hyperPar, rtol = rtol, atol = atol)) #debug
      out = try(deSolve::ode(y = st, times = odeTimes, func = ode.int.shet,
                             parms = par[1:Np], basisFunctions = basisFunctions,
                             intStart=intStart,intStop=intStop,intPar=intPar,intBPar=intBPar,
                             hyperPar = hyperPar, rtol = rtol, atol = atol),
                silent = TRUE)
      if (inherits(out, "try-error"))    return(NULL)
      if (nrow(out) < length(odeTimes))  return(NULL)
      if (anyNA(out))                    return(NULL)
      out[match(times, odeTimes), , drop = FALSE]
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
  amhTrue   = numeric(nT)   # mean log AMH without detection limit
  amhObsMeno = numeric(nT) #| meno #log scale
  amhTrueMeno = numeric(nT)
  amhObsNoMeno = numeric(nT) #| not meno
  amhTrueNoMeno = numeric(nT)
  agingMean = numeric(nT)   # mean follicle loss rate from aging
  fbMean    = numeric(nT)   # mean follicle loss rate from feedback
  loss_ratio = numeric(nT)  #ratio of aging/fb
  agingPer = numeric(nT)   # mean follicle loss rate from aging per S
  fbPer    = numeric(nT)   # mean follicle loss rate from feedback per S
  agingTotal = numeric(nT)   #  mean total follicle loss rate from aging
  fbTotal    = numeric(nT)   # mean total follicle loss rate from feedback
  poi       = numeric(nT) #menopause before age 40
  earlym    = numeric(nT) #age 40-45
  normalm   = numeric(nT) #age 45-54
  latem     = numeric(nT) #age 55+
  tmave     = numeric(nT)
  tmsd      = numeric(nT)
  tmcv      = numeric(nT)
  tmicv     = numeric(nT)
  t50       = numeric(nT)
  t25       = numeric(nT)
  t75       = numeric(nT)
  steepness  = numeric(nT)
  byNode    = vector("list", gridSize)
  
  for (q in seq_len(gridSize)) {
    out   = nodeOut[[q]]
    lns   = out[, "lns"]
    lnamh = out[, "lnamh"]
    y     = out[, "ln_feedback_rate"]
    r     = out[, "r"]
    
    
    ## survival at this node
    x  = (y - L) / S
    sm = stats::plogis(x) #down = lower S = more menopause = smaller value #good
    #tmsamp = stats::rlogis(Nsamp,x)
    tmsamp = sample(out[,"time"],size=Nsamp,replace=Nsamp > nrow(out),prob=stats::dlogis(x))
    
    ## d sm / dt by the chain rule (exact, no finite differences):
    ##   y = ln p + log sigma(u) + lns,  u = -n (lnamh - lnk),  lnamh = m(t) + lns/2
    u        = -n * (lnamh - lnk)
    dlnsdt   = -exp(r) - p * stats::plogis(u)
    dmdt     = menarcheRise * stats::dlogis((times - tcp) / menarcheScale) / menarcheScale
    dlnamhdt = dmdt + dlnsdt / 2
    dudt     = -n * dlnamhdt
    dydt     = stats::plogis(-u) * dudt + dlnsdt
    dsmdt    = stats::dlogis(x) / S * dydt
    
    surv      = surv     + wq[q] * sm
    menoDens  = menoDens - wq[q] * dsmdt
    lnsMean   = lnsMean  + wq[q] * lns
    lns2      = lns2     + wq[q] * lns^2
    condNum   = condNum  + wq[q] * ( (sm + epsilon) * lns )
    condNum2  = condNum2 + wq[q] * ( (sm + epsilon) * lns^2 )
    
    amhObs    = amhObs   + wq[q] * Detection(lnamh + amhsc, lnLOD = lnLOD, beta = beta)
    amhTrue   = amhTrue  + wq[q] * (lnamh + amhsc)
    amhObsMeno = amhObsMeno + wq[q] * ( (1-sm + epsilon) * Detection(lnamh + amhsc, lnLOD = lnLOD, beta = beta) )
    amhTrueMeno = amhTrueMeno + wq[q] * ( (1-sm + epsilon) * (lnamh + amhsc) )
    amhObsNoMeno = amhObsNoMeno + wq[q] * ( (sm + epsilon) * Detection(lnamh + amhsc, lnLOD = lnLOD, beta = beta) )
    amhTrueNoMeno = amhTrueNoMeno + wq[q] * ( (sm + epsilon) * (lnamh + amhsc) )
    
    agingMean = agingMean + wq[q] * exp(r + lns)
    fbMean    = fbMean    + wq[q] * exp(y)
    loss_ratio = loss_ratio + wq[q] * exp(r + lns-y)
    agingPer = agingPer + wq[q] * exp(r)
    fbPer     = fbPer + wq[q] * exp(y-lns)
    agingTotal = agingTotal + wq[q] * out[,"aging_total"]
    fbTotal    = fbTotal    + wq[q] * out[,"feedback_total"]
    
    t25n = unname(out[which.min(abs(sm-.25)),"time"])
    t50n = unname(out[which.min(abs(sm-.5)),"time"])
    t75n = unname(out[which.min(abs(sm-.75)),"time"])
    t50       = t50 + wq[q] * t50n
    t25       = t25 + wq[q] * t25n
    t75       = t75 + wq[q] * t75n
    steepness = steepness+ wq[q] * t50n/(t25n-t75n)
  
    tmaven = mean(tmsamp)
    tmave = tmave + wq[q] * tmaven
    tmsdn = sd(tmsamp)
    tmsd  = tmsd  + wq[q] * tmsdn
    tmcv  = tmcv  + wq[q] * tmsdn/tmaven
    tmicv = tmicv  + wq[q] * tmaven/tmsdn
    
    poin  = 1-sm[which.min(abs(out[,"time"]-40))]
    earlyn = 1-sm[which.min(abs(out[,"time"]-45))]
    normaln = 1-sm[which.min(abs(out[,"time"]-55))]
    laten = sm[which.min(abs(out[,"time"]-55))]
    poi       = poi + wq[q] * poin
    earlym    = earlym + wq[q] * (earlyn-poin)
    normalm   = normalm + wq[q] * (normaln-earlyn)
    latem     = latem + wq[q] * laten
    
    byNode[[q]] = data.frame(t = times, node = q, lns0 = nodes[q], weight = wq[q],
                             lns = lns, surv = sm, lnamh = lnamh + amhsc,
                             r = r, 
                             aging_rate = exp(r + lns), feedback_rate = exp(y),
                             loss_ratio=exp(r + lns-y),
                             aging_rate_per_s = exp(r), feedback_rate_per_s =  exp(y-lns),
                             agingTotal = out[,"aging_total"], fbTotal= out[,"feedback_total"],
                             poi=poin,earlym=earlyn-poin,normalm=normaln-earlyn,latem=laten,
                             t25=t25n,t50=t50n,t75=t75n,steepness=t50n/(t25n-t75n),
                             tm=tmaven,tmsd=tmsdn,tmcv=tmsdn/tmaven,tmicv=tmaven/tmsdn
    )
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
                   lnamh_true     = amhTrue,
                   lnamhObsMeno=amhObsMeno,lnamhTrueMeno=amhTrueMeno,
                   lnamhObsNoMeno=amhObsNoMeno,lnamhTrueNoMeno=amhTrueNoMeno,
                   r=r,
                   aging_rate     = agingMean,
                   feedback_rate  = fbMean,
                   loss_ratio = loss_ratio,
                   aging_rate_per_s     = agingPer,
                   feedback_rate_per_s  = fbPer,
                   agingTotal = agingTotal,
                   fbTotal = fbTotal,
                   poi=poi,earlym=earlym,normalm=normalm,latem=latem,
                   t25=t25,t50=t50,t75=t75,steepness=steepness,
                   tm=tmave,tmsd=tmsd,tmcv=tmcv,tmicv=tmicv
  )
  
  intPar = list(intPar=intPar,intBPar=intBPar,intStart=intStart,intStop=intStop,
                event=event,eventPar=eventPar,EventFunc=EventFunc
                )
  return(list(pop = pop, byNode = do.call(rbind, byNode), par = par,
       lns0 = lns0, lns0sd = lns0sd, gridSize = gridSize,intPar=intPar))
}


Sim.shet = function(par,            # ODE parameters (first Np of the full vector are used)
                         age,            # data
                         tmRef,          # matrix with columns "t" and "s"
                         basisFunctions,
                         hdata    = agg0,       # hormone data
                         lns0     = 12.7,       # mean initial condition, not fitted
                         lns0sd   = 0.5,        # sd of initial condition across women, not fitted
                         hyperPar = c(log(1), 12.5,log(3)),
                         ageCol   = "RIDAGEYR",
                         lnamhCol = "LBXAMH",
                         gridSize = 9,          # quadrature nodes; keep FIXED across iterations
                         rtol = 1e-8, 
                         atol = 1e-8,
                         mc.cores=1,
                         tooph=Inf #time of SINGLE oophorectomy
                    )
{
  ## Solves the ODE at every quadrature node and keeps what ode_mse_grad.shet needs.
  ## Nothing here depends on logloc, logsc or amhsc, so one simulation can be reused
  ## for any values of those. Returns NULL (with a warning) if the solver fails.
  
  #drop NAs from hdata (same rule as ode_mse_grad.shet, so rows line up)
  hdata = hdata[!is.na(hdata[, lnamhCol]) & !is.na(hdata[, ageCol]), , drop = FALSE]
  
  nb = length(basisFunctions)
  Np = nb + 3                                   # ODE parameters
  stopifnot(length(par) >= Np)
  odePar = par[1:Np]
  
  gq    = statmod::gauss.quad.prob(gridSize, "normal", mu = lns0, sigma = lns0sd)
  nodes = gq$nodes
  wq    = gq$weights                            # sum(wq * f(nodes)) = E[f]; sum(wq) = 1
  
  #state0 = c(lns = NA_real_, aging_rate = 0, feedback_rate = 0, lnsp = 0, lnsk = 0, lnsn = 0)
  state0 = c(lns = NA_real_, aging_total = 0, feedback_total = 0, lnsp = 0, lnsk = 0, lnsn = 0) #fix
  for (i in seq_len(nb)) state0[[sprintf("lnsb%02d", i)]] = 0
  sensCols = c("lnsp", "lnsk", "lnsn", sprintf("lnsb%02d", seq_len(nb)))
  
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
      out = try(deSolve::ode(y = st, times = times, func = ode.shet,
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
      out = try(deSolve::ode(y = st, times = times, func = ode.shet,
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
    
    ## d ln_feedback_rate / d theta (ODE params only)
    u   = -n * (yh[, "lnamh"] - lnk)
    qfb = stats::plogis(-u)                     # d log(sigma(u)) / du
    Sm  = Slns * (1 - qfb * n / 2)              # via lns
    Sm[, 1] = Sm[, 1] + 1                       # log p
    Sm[, 2] = Sm[, 2] + qfb * n                 # lnk
    Sm[, 3] = Sm[, 3] + qfb * u                 # log n
    
    nodeData[[q]] = list(lnsq   = yh[, "lns"],
                         y      = yh[, "ln_feedback_rate"],
                         Slns   = Slns,
                         Sm     = Sm,
                         lnamhH = yh[iH, "lnamh"],
                         SlnsH  = Slns[iH, , drop = FALSE])
  }
  rm(out)
  
  list(odePar = odePar, nodeData = nodeData, wq = wq, nodes = nodes,
       nA = nA, nM = nM, nH = nH, gridSize = gridSize, lns0 = lns0, lns0sd = lns0sd)
}

ode_hybrid_grad.shet = function(par,
                             lns,            # data: log(s) observations, aligned with `age`
                             age,            # data
                             tmRef,          # matrix/data.frame with columns "t" and "s" (s = survival prob in [0,1])
                             basisFunctions,
                             hdata    = agg0,       # hormone data
                             lns0     = 12.7,       # mean initial condition, not fitted
                             lns0sd   = 0.5,        # sd of initial condition across women, not fitted
                             hyperPar = c(log(5), 12.5,log(3)),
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
                             sim      = NULL,       # output of Sim.shet at par[1:Np]; NULL = simulate here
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
  Np = nb + 3                                   # ODE parameters
  stopifnot(length(par) == Np + 3)
  stopifnot(length(lns) == length(age))
  stopifnot(all(c("t", "s") %in% colnames(tmRef)))
  stopifnot(all(tmRef[, "s"] >= 0 & tmRef[, "s"] <= 1))
  
  npar     = length(par)
  iIn      = Np + 1:3                           # logloc, logsc, amhsc
  parNames = c("logp", "k", "logn", sprintf("b%02d", seq_len(nb)), "logloc", "logsc", "amhsc")
  fail     = list(objective = 1e6, gradient = setNames(rep(0, npar), parNames))
  
  nA = length(age); nM = nrow(tmRef); nH = nrow(hdata); nR = nA + nM + nH
  iA = seq_len(nA); iM = nA + seq_len(nM)
  
  ## ---- simulation: supplied, or computed here ----
  if (is.null(sim)) {
    sim = Sim.shet(par, age = age, tmRef = tmRef, basisFunctions = basisFunctions,
                   hdata = hdata, lns0 = lns0, lns0sd = lns0sd, hyperPar = hyperPar,
                   ageCol = ageCol, lnamhCol = lnamhCol, gridSize = gridSize,
                   rtol = rtol, atol = atol)
    if (is.null(sim)) return(fail)
  } else {
    if (!isTRUE(all.equal(unname(sim$odePar), unname(par[1:Np]), tolerance = 0)))
      stop("sim was computed at different ODE parameters than par[1:Np]")
    if (sim$nA != nA || sim$nM != nM || sim$nH != nH || sim$gridSize != gridSize ||
        sim$lns0 != lns0 || sim$lns0sd != lns0sd)
      stop("sim does not match the data, gridSize, lns0 or lns0sd passed here")
  }
  nodeData = sim$nodeData
  wq       = sim$wq
  
  ## fixed per-age WLS weights (multiply the model-dependent survival weight)
  nu = if (is.null(nobs)) rep(1, nA) else nobs / mean(nobs)
  
  L = exp(par[Np + 1]); S = exp(par[Np + 2]); amhsc = par[Np + 3]
  nc = if (fullGrad) Np + 2 else 2              # columns of the D* matrices (amhsc handled apart)
  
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
      SX  = cbind(nd$Slns,  0, 0)               # d lns_q / d theta, padded
      SXH = cbind(nd$SlnsH, 0, 0)
    } else {
      Dsm = dLS
      SX  = 0; SXH = 0                          # lns does not depend on loc/sc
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
    ## lnamh = m(t) + lns/2, m(t) parameter-free
    xH    = nd$lnamhH + amhsc
    gH    = DetectionGrad(xH, lnLOD = lnLOD, beta = beta)
    Hhat  = Hhat  + wq[q] * Detection(xH, lnLOD = lnLOD, beta = beta)
    DHhat = DHhat + wq[q] * gH * SXH / 2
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
  #rA = lns               - cstar[iA]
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
  
  wA = nu * W[iA]                               # weight on follicle residuals
  #e  = w[1] * mean(wA * rho) + w[2] * mean(devM) + w[3] * mean(rH^2)
  e  = w[1] * mean(follicleWeight * rho) + w[2] * mean(devM) + w[3] * mean(rH^2)
  
  
  ## ---- gradient (vector * matrix recycles down rows, so each row is scaled) ----
  #gr = w[1] * colMeans(nu * rho * DShat[iA, , drop = FALSE] - wA * rhop * Dcstar[iA, , drop = FALSE]) +
  #  w[2] * colMeans(DdevM) +
  #  w[3] * colMeans(-2 * rH * DHhat)
  gr = w[1] * colMeans(rho * DfollicleWeight - follicleWeight * rhop * DfollicleModelMean) +
    w[2] * colMeans(DdevM) +
    w[3] * colMeans(-2 * rH * DHhat)
  gr = c(gr, w[3] * mean(-2 * rH * DHc))        # amhsc enters only the AMH term
  if (!fullGrad) gr = c(rep(NA_real_, Np), gr)  # ODE components not computed
  names(gr) = parNames
  
  list(objective = e, gradient = gr)
}

ode_mse_grad.shet = function(par,
                             lns,            # data: log(s) observations, aligned with `age`
                             age,            # data
                             tmRef,          # matrix with columns "t" and "s"
                             basisFunctions,
                             hdata    = agg0,       # hormone data
                             lns0     = 12.7,       # mean initial condition, not fitted
                             lns0sd   = 0.5,        # sd of initial condition across women, not fitted
                             hyperPar = c(log(5), 12.5,log(3)),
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
                             sim      = NULL,       # output of Sim.shet at par[1:Np]; NULL = simulate here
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

  #drop NAs from hdata
  hdata = hdata[!is.na(hdata[, lnamhCol]) & !is.na(hdata[, ageCol]), , drop = FALSE]
  
  nb = length(basisFunctions)
  Np = nb + 3                                   # ODE parameters
  stopifnot(length(par) == Np + 3)
  stopifnot(length(lns) == length(age))
  stopifnot(all(c("t", "s") %in% colnames(tmRef)))
  
  npar     = length(par)
  iIn      = Np + 1:3                           # logloc, logsc, amhsc
  parNames = c("logp", "k", "logn", sprintf("b%02d", seq_len(nb)), "logloc", "logsc", "amhsc")
  fail     = list(objective = 1e6, gradient = setNames(rep(0, npar), parNames))
  
  nA = length(age); nM = nrow(tmRef); nH = nrow(hdata); nR = nA + nM + nH
  iA = seq_len(nA); iM = nA + seq_len(nM)
  
  ## ---- simulation: supplied, or computed here ----
  if (is.null(sim)) {
    sim = Sim.shet(par, age = age, tmRef = tmRef, basisFunctions = basisFunctions,
                        hdata = hdata, lns0 = lns0, lns0sd = lns0sd, hyperPar = hyperPar,
                        ageCol = ageCol, lnamhCol = lnamhCol, gridSize = gridSize,
                        rtol = rtol, atol = atol)
    if (is.null(sim)) return(fail)
  } else {
    if (!isTRUE(all.equal(unname(sim$odePar), unname(par[1:Np]), tolerance = 0)))
      stop("sim was computed at different ODE parameters than par[1:Np]")
    if (sim$nA != nA || sim$nM != nM || sim$nH != nH || sim$gridSize != gridSize ||
        sim$lns0 != lns0 || sim$lns0sd != lns0sd)
      stop("sim does not match the data, gridSize, lns0 or lns0sd passed here")
  }
  nodeData = sim$nodeData
  wq       = sim$wq
  
  ## fixed per-age WLS weights (multiply the model-dependent survival weight)
  nu = if (is.null(nobs)) rep(1, nA) else nobs / mean(nobs)
  
  L = exp(par[Np + 1]); S = exp(par[Np + 2]); amhsc = par[Np + 3]
  nc = if (fullGrad) Np + 2 else 2              # columns of the D* matrices (amhsc handled apart)
  
  ## ---- accumulate population quantities over nodes ----
  Shat = numeric(nR); DShat = matrix(0, nR, nc)     # population survival
  A    = numeric(nR); DA    = matrix(0, nR, nc)     # numerator of c*
  Hhat = numeric(nH); DHhat = matrix(0, nH, nc)     # population observed log AMH
  DHc  = numeric(nH)                                # d Hhat / d amhsc
  lnsMeanUncond  = numeric(nR); DlnsMeanUncond = matrix(0, nR, nc)  # E[lns], all women
  
  for (q in seq_len(sim$gridSize)) {
    nd = nodeData[[q]]
    
    x   = (nd$y - L) / S
    sm  = stats::plogis(x)                      # Pr(surviving menopause) at this node
    d   = stats::dlogis(x)
    dLS = cbind(-d * L / S,                     # log loc
                -d * (nd$y - L) / S)            # log sc
    if (fullGrad) {
      Dsm = cbind(nd$Sm * (d / S), dLS)         # d sm / d theta
      SX  = cbind(nd$Slns,  0, 0)               # d lns_q / d theta, padded
      SXH = cbind(nd$SlnsH, 0, 0)
    } else {
      Dsm = dLS
      SX  = 0; SXH = 0                          # lns does not depend on loc/sc
    }
    
    Shat  = Shat  + wq[q] * sm
    DShat = DShat + wq[q] * Dsm
    
    ## numerator of the conditional mean

      ps = sm + epsilon
      A  = A  + wq[q] * ps * nd$lnsq
      DA = DA + wq[q] * (Dsm * nd$lnsq + ps * SX)

    
    ## AMH with detection limit, applied per woman before averaging
    ## lnamh = m(t) + lns/2, m(t) parameter-free
    xH    = nd$lnamhH + amhsc
    gH    = DetectionGrad(xH, lnLOD = lnLOD, beta = beta)
    Hhat  = Hhat  + wq[q] * Detection(xH, lnLOD = lnLOD, beta = beta)
    DHhat = DHhat + wq[q] * gH * SXH / 2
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
  #rA = lns               - cstar[iA] #updated to handle unconditional
  rM = tmRef[, "s"]      - Shat[iM]
  rH = hdata[, lnamhCol] - Hhat
  
  ## Huber on the lns residual: keeps the gradient finite when the fit is far off
  a    = abs(rA)
  rho  = ifelse(a <= huber, rA^2,   2 * huber * a - huber^2)
  rhop = ifelse(a <= huber, 2 * rA, 2 * huber * sign(rA))      # d rho / d rA
  
  wA = nu * W[iA]                               # weight on follicle residuals
  #e  = w[1] * mean(wA * rho) + w[2] * mean(rM^2) + w[3] * mean(rH^2)
  e  = w[1] * mean(follicleWeight * rho) + w[2] * mean(rM^2) + w[3] * mean(rH^2)
  

  
  ## ---- gradient (vector * matrix recycles down rows, so each row is scaled) ----
  #gr = w[1] * colMeans(nu * rho * DShat[iA, , drop = FALSE] - wA * rhop * Dcstar[iA, , drop = FALSE]) +
  #  w[2] * colMeans(-2 * rM * DShat[iM, , drop = FALSE]) +
  #  w[3] * colMeans(-2 * rH * DHhat)
  gr = w[1] * colMeans(rho * DfollicleWeight - follicleWeight * rhop * DfollicleModelMean) +
    w[2] * colMeans(-2 * rM * DShat[iM, , drop = FALSE]) +
    w[3] * colMeans(-2 * rH * DHhat)
  gr = c(gr, w[3] * mean(-2 * rH * DHc))        # amhsc enters only the AMH term
  if (!fullGrad) gr = c(rep(NA_real_, Np), gr)  # ODE components not computed
  names(gr) = parNames
  
  list(objective = e, gradient = gr)
}


Predict.shet = function(
                        par,                 # full parameter vector (ODE params, logloc, logsc, amhsc)
                        basisFunctions,
                        fit=NULL,
                        lns0     = 12.7,     # mean initial condition
                        lns0sd   = 0.5,      # sd of initial condition across women
                        gridSize = 9,        # quadrature nodes (use the same value as the fit)
                        times    = seq(0, 65, by = 0.5), #problem: menopause does sometimes happen after age 65 but ode will crash...
                        slopeLag = round(1/mean(diff(times))),
                        hyperPar = c(log(5), 12.5,log(3)),
                        lnLOD    = log(0.02),  # AMH detection limit (log scale)
                        beta     = 0.75,       # softness of the detection floor
                        epsilon  = 1e-6,
                        rtol = 1e-8, atol = 1e-8,
                        mc.cores = 1,
                        Nsamp=1e3, #internal for computing survival stats
                        computeDeriv=TRUE, #for amh
                        tooph=Inf,
                        oophKill=log(2)
                        )
{
  ## Population predictions from a fitted parameter vector, computed the same way as in
  ## ode_mse_grad.shet. Returns
  ##   pop    : one row per time -- the curves the fit compares to data, plus a few extras
  ##   byNode : one row per time and quadrature node (long format, for plotting individual trajectories)

  if(!is.null(fit))
  {
    par = fit[["par"]]
    basisFunctions = fit[["basisFunctions"]]
    lns0   = fit[["lns0"]]
    lns0sd = fit[["lns0sd"]]
    hyperPar = fit[["lossArgs"]][["hyperPar"]]
  } else if (is.null(par) | is.null(basisFunctions)) stop("You must provide par + basisFunctions or a fit")
  
  nb = length(basisFunctions)
  Np = nb + 3
  stopifnot(length(par) == Np + 3)
  
  ## ---- parameters ----
  lnp   = par[1];  p = exp(lnp)
  lnk   = par[2]
  n     = exp(par[3])
  L     = exp(par[Np + 1])            # menopause location (on ln feedback rate)
  S     = exp(par[Np + 2])            # menopause scale
  amhsc = par[Np + 3]                 # AMH offset (log scale)
  menarcheScale= exp(hyperPar[[3]])
  menarcheRise = (hyperPar[[1]])
  tcp          = hyperPar[[2]]
  
  ## ---- quadrature over the initial condition ----
  gq    = statmod::gauss.quad.prob(gridSize, "normal", mu = lns0, sigma = lns0sd)
  nodes = gq$nodes
  wq    = gq$weights                  # sum(wq) = 1
  
  ## ---- solve the ODE at each node ----
  #state0 = c(lns = NA_real_, aging_rate = 0, feedback_rate = 0, lnsp = 0, lnsk = 0, lnsn = 0) #CLAUDE fucked up here
  state0 = c(lns = NA_real_, aging_total = 0, feedback_total = 0, lnsp = 0, lnsk = 0, lnsn = 0)
  for (i in seq_len(nb)) state0[[sprintf("lnsb%02d", i)]] = 0
  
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
      #print(deSolve::ode(y = st, times = odeTimes, func = ode.shet,
      #                   parms = par[1:Np], basisFunctions = basisFunctions,
      #                   hyperPar = hyperPar, rtol = rtol, atol = atol,
      #                   events = list(func = SurgeryEvent,time = tooph))) #debug
      out = try(deSolve::ode(y = st, times = odeTimes, func = ode.shet,
                             parms = par[1:Np], basisFunctions = basisFunctions,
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
      #print(deSolve::ode(y = st, times = odeTimes, func = ode.shet,
      #                   parms = par[1:Np], basisFunctions = basisFunctions,
      #                   hyperPar = hyperPar, rtol = rtol, atol = atol)) #debug
      out = try(deSolve::ode(y = st, times = odeTimes, func = ode.shet,
                             parms = par[1:Np], basisFunctions = basisFunctions,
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
  amhObs2    = numeric(nT)  # E[amh^2]
  amhTrue   = numeric(nT)   # mean log AMH without detection limit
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
  earlym    = numeric(nT) #age 40-45
  normalm   = numeric(nT) #age 45-54
  latem     = numeric(nT) #age 55+
  tmave     = numeric(nT)
  tmsd      = numeric(nT)
  tmcv      = numeric(nT)
  tmicv     = numeric(nT)
  lnamhSlope = numeric(nT) #1 year slope (approx from cladue)
  ddtlnamh   = numeric(nT) #derivative
  ddtlnamhobs= numeric(nT) #derivative
  byNode    = vector("list", gridSize)
  
  for (q in seq_len(gridSize)) {
    out   = nodeOut[[q]]
    lns   = out[, "lns"]
    lnamh = out[, "lnamh"]
    y     = out[, "ln_feedback_rate"]
    r     = out[, "r"]
    

    ## survival at this node
    x  = (y - L) / S
    sm = stats::plogis(x)
    #tmsamp = stats::rlogis(Nsamp,x)
    tmsamp = sample(out[,"time"],size=Nsamp,replace=Nsamp > nrow(out),prob=stats::dlogis(x))
    
    ## d sm / dt by the chain rule (exact, no finite differences):
    ##   y = ln p + log sigma(u) + lns,  u = -n (lnamh - lnk),  lnamh = m(t) + lns/2
    u        = -n * (lnamh - lnk)
    dlnsdt   = -exp(r) - p * stats::plogis(u)
    dmdt     = menarcheRise * stats::dlogis((times - tcp) / menarcheScale) / menarcheScale
    dlnamhdt = dmdt + dlnsdt / 2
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
    amhObs2       = amhObs2        + wq[q] * Detection(lnamh + amhsc, lnLOD = lnLOD, beta = beta)^2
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
    
    tmaven = mean(tmsamp)
    tmave = tmave + wq[q] * tmaven
    tmsdn = sd(tmsamp)
    tmsd  = tmsd  + wq[q] * tmsdn
    tmcv  = tmcv  + wq[q] * tmsdn/tmaven
    tmicv = tmicv  + wq[q] * tmaven/tmsdn
    
    poin      = 1-sm[which.min(abs(out[,"time"]-40))]
    earlyn    = 1-sm[which.min(abs(out[,"time"]-45))]
    normaln   = 1-sm[which.min(abs(out[,"time"]-55))]
    laten     = sm[which.min(abs(out[,"time"]-55))]
    poi       = poi + wq[q] * poin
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
                             r = r, lnamhSlope=lnamhSlopen,ddtlnamh=ddtlnamhn,ddtlnamhobs=ddtlnamhobsn,
                             aging_rate = exp(r + lns), feedback_rate = exp(y),
                             loss_ratio = exp(r + lns-y),
                             aging_rate_per_s = exp(r), feedback_rate_per_s =  exp(y-lns),
                             agingTotal = out[,"aging_total"], fbTotal= out[,"feedback_total"],
                             poi=poin,earlym=earlyn-poin,normalm=normaln-earlyn,latem=laten,
                             t25=t25n,t50=t50n,t75=t75n,steepness=t50n/(t25n-t75n),
                             t1=t1n,t5=t5n,t10=t10n,t90=t90n,t95=t95n,t99=t99n,
                             tm=tmaven,tmsd=tmsdn,tmcv=tmsdn/tmaven,tmicv=tmaven/tmsdn
                             )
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
                   lnamh_obs_sd   = sqrt(amhObs2-amhObs^2),
                   lnamh_true     = amhTrue,
                   raw_amh        = rawAMH,
                   lnamhObsMeno=amhObsMeno,lnamhTrueMeno=amhTrueMeno,
                   lnamhObsNoMeno=amhObsNoMeno,lnamhTrueNoMeno=amhTrueNoMeno,
                   r=r, lnamhSlope=lnamhSlope,ddtlnamh=ddtlnamh,ddtlnamhobs=ddtlnamhobs,
                   aging_rate     = agingMean,
                   feedback_rate  = fbMean,
                   loss_ratio=loss_ratio,
                   aging_rate_per_s     = agingPer,
                   feedback_rate_per_s  = fbPer,
                   agingTotal = agingTotal,
                   fbTotal = fbTotal,
                   poi=poi,earlym=earlym,normalm=normalm,latem=latem,
                   t25=t25,t50=t50,t75=t75,steepness=steepness,
                   t1=t1,t5=t5,t10=t10,t90=t90,t95=t95,t99=t99,
                   tm=tmave,tmsd=tmsd,tmcv=tmcv,tmicv=tmicv
                   )
  
  list(pop = pop, byNode = do.call(rbind, byNode), par = par,
       lns0 = lns0, lns0sd = lns0sd, gridSize = gridSize)
}

PrepBasisFunctions = function(basis="spline",Nb=NULL,
                              includeIntercept=TRUE,includePar0=FALSE,
                              basisPar=NULL #optional argument
                              )
{
  basisFunctions=list()
  par0=c(log(.074),12.7/2,log(2),log(log(100)),0)
  if(tolower(basis)=="linear")
  {
    #special case of poly
    basis="poly"
    Nb=1
  }
  
  if(grepl("ispline",tolower(basis))) #iSPLINE BASIS
  {
    if(is.null(basisPar)) basisPar=c(.5,0,65.5) #step size, start, stop
    if(is.null(Nb)) Nb=6
    print("ispline basis")
    library(splines2)
    ttest= seq(basisPar[2],basisPar[3],by=basisPar[1]) #range(pr0[,"t"])
    bmat = iSpline(ttest, df = Nb)
    shift=0
    if(includeIntercept)
    {
      basisFunctions[[1]] = function(x) {return(rep(1,length(x)))}
      shift=1
    } 
    for (k in 1: ncol(bmat))
    {
      basisFunctions[[k+shift]] = approxfun(ttest,bmat[,k],yright=0,yleft=0)
    }
    
    start = 2 - shift
    end   = Nb + 1
    bpar0 = c(-3,rep(0,Nb))[start:end]
    blb   = c(-10,rep(-4,Nb))[start:end] #splines can get quite sharp
    bub   = c(1,rep(4,Nb))[start:end]
    
    par0=c( par0[1:3], bpar0, par0[4:5])
    
    lb = par0-3
    lb[2] = 0 #log(k)
    lb[3] = log(2) #log(n)
    lb[1:length(basisFunctions)+3] = blb
    lb[1+length(basisFunctions)+3] = 0 #log(loc) 
    ub = par0+3
    ub[2] = 14 #log(k)
    ub[3] = log(4) #log(n)
    ub[1:length(basisFunctions)+3] = bub
    ub[1+length(basisFunctions)+3] = 2 #log(loc) 
    
  } else if(grepl("spline",tolower(basis))) #SPLINE BASIS
  {
    if(is.null(basisPar)) basisPar=c(.5,0,65.5) #step size, start, stop
    if(is.null(Nb)) Nb=6
    print("spline basis")
    library(splines2)
    ttest= seq(basisPar[2],basisPar[3],by=basisPar[1]) #range(pr0[,"t"])
    bmat = bSpline(ttest, df = Nb)
    shift=0
    if(includeIntercept)
    {
      basisFunctions[[1]] = function(x) {return(rep(1,length(x)))}
      shift=1
    } 
    for (k in 1: ncol(bmat))
    {
      basisFunctions[[k+shift]] = approxfun(ttest,bmat[,k],yright=0,yleft=0)
    }
    
    start = 2 - shift
    end   = Nb + 1
    bpar0 = c(-3,rep(0,Nb))[start:end]
    blb   = c(-10,rep(-4,Nb))[start:end] #splines can get quite sharp
    bub   = c(1,rep(4,Nb))[start:end]
    
    
    par0=c( par0[1:3], bpar0, par0[4:5])
    
    lb = par0-3
    lb[2] = 0 #log(k)
    lb[3] = log(2) #log(n)
    lb[1:length(basisFunctions)+3] = blb
    lb[1+length(basisFunctions)+3] = 0 #log(loc) 
    ub = par0+3
    ub[2] = 14 #log(k)
    ub[3] = log(4) #log(n)
    ub[1:length(basisFunctions)+3] = bub
    ub[1+length(basisFunctions)+3] = 2 #log(loc) 
    
  } else if(grepl("polysp",tolower(basis))) #polynomial+spline
  {
    if(is.null(basisPar)) basisPar=c(.5,0,65.5,1) #step size, start, stop, number of polynomials
    Npoly = basisPar[4]
    if(is.null(Nb)) Nb=6+Npoly
    print("spline+poly basis")
    library(splines2)
    ttest= seq(basisPar[2],basisPar[3],by=basisPar[1]) #range(pr0[,"t"])
    bmat = bSpline(ttest, df = Nb-Npoly)
    shift=0
    if(includeIntercept)
    {
      basisFunctions[[1]] = function(x) {return(rep(1,length(x)))}
      shift=1
    } 
    for (k in 1: ncol(bmat))
    {
      basisFunctions[[k+shift]] = approxfun(ttest,bmat[,k],yright=0,yleft=0)
    }

    polyFunctions=list()
    polyFunctions[[1]] = function(x) {return(x)}
    polyFunctions[[2]] = function(x) {return(x^2)}
    polyFunctions[[3]] = function(x) {return(x^3)}
    polyFunctions[[4]] = function(x) {return(x^4)}
    polyFunctions[[5]] = function(x) {return(x^5)}
    if(Npoly > 5) stop("poly > 5 not supported")
    if(Npoly < 1) stop("poly < 1 not supported")
    basisFunctions=c(basisFunctions,polyFunctions[1:Npoly])
    
    start = 2 - shift
    end   = Nb + 1
    bpar0 = c(-3,rep(0,Nb))[start:end]
    blb   = c(-10,rep(-4,Nb))[start:end] #splines can get quite sharp
    bub   = c(1,rep(4,Nb))[start:end]
    
    
    par0=c( par0[1:3], bpar0, par0[4:5])
    
    lb = par0-3
    lb[2] = 0 #log(k)
    lb[3] = log(2) #log(n)
    lb[1:length(basisFunctions)+3] = blb
    lb[1+length(basisFunctions)+3] = 0 #log(loc) 
    ub = par0+3
    ub[2] = 14 #log(k)
    ub[3] = log(4) #log(n)
    ub[1:length(basisFunctions)+3] = bub
    ub[1+length(basisFunctions)+3] = 2 #log(loc) 
    
  } else if(grepl("const",tolower(basis))) #piecewise constant
  {
    if(is.null(Nb)) Nb=0
    print("constant basis")
    shift=0
    if(includeIntercept)
    {
      basisFunctions[[1]] = function(x) {return(rep(1,length(x)))}
      shift=1
    } else 
    {
      #stop("You must have an intercept if you're using const, otherwise it'll be empty")
      warning("You have selected no basis functions")
    }
    if(Nb > 0) stop("NB >0 not supported for  constant")

    
    bpar0 = c(-1)
    blb   = c(-10)
    bub   = c(1)
    
    
    par0=c( par0[1:3], bpar0, par0[4:5])
    
    
    lb = par0-3
    lb[2] = 0 #log(k)
    lb[3] = log(2) #log(n)
    lb[1:length(basisFunctions)+3] = blb
    lb[1+length(basisFunctions)+3] = 0 #log(loc) 
    ub = par0+3
    ub[2] = 14 #log(k)
    ub[3] = log(4) #log(n)
    ub[1:length(basisFunctions)+3] = bub
    ub[1+length(basisFunctions)+3] = 2 #log(loc) 
    
  } else if(grepl("step",tolower(basis))) #piecewise constant
  {
    if(is.null(basisPar)) basisPar=c(0,66) #start, stop
    if(is.null(Nb)) Nb=12
    print("step basis")
    bps = seq(basisPar[1],basisPar[2],length=Nb+2) #evenly spaced breakpoints
    bps = bps[-c(1,length(bps))]
    shift=0
    if(includeIntercept)
    {
      basisFunctions[[1]] = function(x) {return(rep(1,length(x)))}
      shift=1
    } 
    basisFunctions[[1+shift]] = function(x) {return(1.0*(x>bps[1]))}
    basisFunctions[[2+shift]] = function(x) {return(1.0*(x>bps[2]))}
    basisFunctions[[3+shift]] = function(x) {return(1.0*(x>bps[3]))}
    basisFunctions[[4+shift]] = function(x) {return(1.0*(x>bps[4]))}
    basisFunctions[[5+shift]] = function(x) {return(1.0*(x>bps[5]))}
    basisFunctions[[6+shift]] = function(x) {return(1.0*(x>bps[6]))}
    basisFunctions[[7+shift]] = function(x) {return(1.0*(x>bps[7]))}
    basisFunctions[[8+shift]] = function(x) {return(1.0*(x>bps[8]))}
    basisFunctions[[9+shift]] = function(x) {return(1.0*(x>bps[9]))}
    basisFunctions[[10+shift]] = function(x) {return(1.0*(x>bps[10]))}
    basisFunctions[[11+shift]] = function(x) {return(1.0*(x>bps[11]))}
    basisFunctions[[12+shift]] = function(x) {return(1.0*(x>bps[12]))}
    basisFunctions[[13+shift]] = function(x) {return(1.0*(x>bps[13]))}
    basisFunctions[[14+shift]] = function(x) {return(1.0*(x>bps[14]))}
    if(Nb > 14) stop("NB >14 not supported for pw constant")
    basisFunctions =basisFunctions[1:(Nb+shift)]
    
    start = 2 - shift
    end   = Nb + 1
    bpar0 = c(-3,rep(0,Nb))[start:end]
    blb   = c(-10,rep(-3,Nb))[start:end]
    bub   = c(1,rep(3,Nb))[start:end]
    
    par0=c( par0[1:3], bpar0, par0[4:5])

    
    lb = par0-3
    lb[2] = 0 #log(k)
    lb[3] = log(2) #log(n)
    lb[1:length(basisFunctions)+3] = blb
    lb[1+length(basisFunctions)+3] = 0 #log(loc) 
    ub = par0+3
    ub[2] = 14 #log(k)
    ub[3] = log(4) #log(n)
    ub[1:length(basisFunctions)+3] = bub
    ub[1+length(basisFunctions)+3] = 2 #log(loc) 
    
  } else if(grepl("pwclinear",tolower(basis))) #piecewise constant
  {
    #warning("pwc+linear has no infant basis")
    if(is.null(Nb)) Nb=5
    print("pw constant + linear basis")
    bps = seq(0,65,length=Nb+1) #evenly spaced breakpoints
    #bps = bps[-c(1,length(bps))]
    #bps = bps[-1] #keep last one for functions
    bps = bps[-length(bps)] #keep FIRST one for functions #drops last one since redundant with const
    shift=0
    if(includeIntercept)
    {
      basisFunctions[[1]] = function(x) {return(rep(1,length(x)))}
      shift=1
    } 
    basisFunctions[[1+shift]] = function(x) {return(x)}
    basisFunctions[[2+shift]] = function(x) {return(1.0*(x>bps[1])*(x<=bps[2]))}
    basisFunctions[[3+shift]] = function(x) {return(1.0*(x>bps[2])*(x<=bps[3]))}
    basisFunctions[[4+shift]] = function(x) {return(1.0*(x>bps[3])*(x<=bps[4]))}
    basisFunctions[[5+shift]] = function(x) {return(1.0*(x>bps[4])*(x<=bps[5]))}
    basisFunctions[[6+shift]] = function(x) {return(1.0*(x>bps[5])*(x<=bps[6]))}
    basisFunctions[[7+shift]] = function(x) {return(1.0*(x>bps[6])*(x<=bps[7]))}
    basisFunctions[[8+shift]] = function(x) {return(1.0*(x>bps[7])*(x<=bps[8]))}
    basisFunctions[[9+shift]] = function(x) {return(1.0*(x>bps[8])*(x<=bps[9]))}
    basisFunctions[[10+shift]] = function(x) {return(1.0*(x>bps[9])*(x<=bps[10]))}
    basisFunctions[[11+shift]] = function(x) {return(1.0*(x>bps[10])*(x<=bps[11]))}
    basisFunctions[[12+shift]] = function(x) {return(1.0*(x>bps[11])*(x<=bps[12]))}
    basisFunctions[[13+shift]] = function(x) {return(1.0*(x>bps[12])*(x<=bps[13]))}
    basisFunctions[[14+shift]] = function(x) {return(1.0*(x>bps[13])*(x<=bps[14]))}
    basisFunctions[[15+shift]] = function(x) {return(1.0*(x>bps[14]))}
    if(Nb > 15) stop("NB >15 not supported for pw constant")
    basisFunctions =basisFunctions[1:(Nb+shift)]
    
    start = 2 - shift
    end   = Nb + 1
    bpar0 = c(-3,rep(0,Nb))[start:end]
    blb   = c(-10,rep(-3,Nb))[start:end] 
    bub   = c(1,rep(3,Nb))[start:end]
    
    par0=c( par0[1:3], bpar0, par0[4:5])
    
    lb = par0-3
    lb[2] = 0 #log(k)
    lb[3] = log(2) #log(n)
    lb[1:length(basisFunctions)+3] = blb
    lb[1+length(basisFunctions)+3] = 0 #log(loc) 
    ub = par0+3
    ub[2] = 14 #log(k)
    ub[3] = log(4) #log(n)
    ub[1:length(basisFunctions)+3] = bub
    ub[1+length(basisFunctions)+3] = 2 #log(loc) 
    
  } else if(grepl("pwc",tolower(basis))) #piecewise constant
  {
    if(is.null(Nb)) Nb=12
    print("pw constant basis")
    bps = seq(0,65,length=Nb+2) #evenly spaced breakpoints
    #bps = bps[-c(1,length(bps))]
    bps = bps[-1] #keep last one for functions
    shift=0
    if(includeIntercept)
    {
      basisFunctions[[1]] = function(x) {return(rep(1,length(x)))}
      shift=1
    } 
    basisFunctions[[1+shift]] = function(x) {return(1.0*(x>bps[1])*(x<=bps[2]))}
    basisFunctions[[2+shift]] = function(x) {return(1.0*(x>bps[2])*(x<=bps[3]))}
    basisFunctions[[3+shift]] = function(x) {return(1.0*(x>bps[3])*(x<=bps[4]))}
    basisFunctions[[4+shift]] = function(x) {return(1.0*(x>bps[4])*(x<=bps[5]))}
    basisFunctions[[5+shift]] = function(x) {return(1.0*(x>bps[5])*(x<=bps[6]))}
    basisFunctions[[6+shift]] = function(x) {return(1.0*(x>bps[6])*(x<=bps[7]))}
    basisFunctions[[7+shift]] = function(x) {return(1.0*(x>bps[7])*(x<=bps[8]))}
    basisFunctions[[8+shift]] = function(x) {return(1.0*(x>bps[8])*(x<=bps[9]))}
    basisFunctions[[9+shift]] = function(x) {return(1.0*(x>bps[9])*(x<=bps[10]))}
    basisFunctions[[10+shift]] = function(x) {return(1.0*(x>bps[10])*(x<=bps[11]))}
    basisFunctions[[11+shift]] = function(x) {return(1.0*(x>bps[11])*(x<=bps[12]))}
    basisFunctions[[12+shift]] = function(x) {return(1.0*(x>bps[12])*(x<=bps[13]))}
    basisFunctions[[13+shift]] = function(x) {return(1.0*(x>bps[13])*(x<=bps[14]))}
    basisFunctions[[14+shift]] = function(x) {return(1.0*(x>bps[14]))}
    if(Nb > 14) stop("NB >14 not supported for pw constant")
    basisFunctions =basisFunctions[1:(Nb+shift)]
    
    
    start = 2 - shift
    end   = Nb + 1
    bpar0 = c(-3,rep(0,Nb))[start:end]
    blb   = c(-10,rep(-3,Nb))[start:end]
    bub   = c(1,rep(3,Nb))[start:end]
    
    par0=c( par0[1:3], bpar0, par0[4:5])
    
    lb = par0-3
    lb[2] = 0 #log(k)
    lb[3] = log(2) #log(n)
    lb[1:length(basisFunctions)+3] = blb
    lb[1+length(basisFunctions)+3] = 0 #log(loc) 
    ub = par0+3
    ub[2] = 14 #log(k)
    ub[3] = log(4) #log(n)
    ub[1:length(basisFunctions)+3] = bub
    ub[1+length(basisFunctions)+3] = 2 #log(loc) 
    
  } else if(grepl("menarche",tolower(basis))) #3 or 4 or 5
  {
    if(is.null(Nb)) Nb = 4
    print("pwlinear basis at menarche")
    bps = c(12.5,35,5) #menarche and late preg and early age
    shift=0
    if(includeIntercept)
    {
      basisFunctions[[1]] = function(x) {return(rep(1,length(x)))}
      shift=1
    } 
    basisFunctions[[1+shift]] = function(x) {return(x)}
    basisFunctions[[2+shift]] = function(x) {return(pmax(0,bps[1]-x))} #x until bp
    basisFunctions[[3+shift]] = function(x) {return(pmax(0,x-bps[2]))} #x after bp
    basisFunctions[[4+shift]] = function(x) {return(pmax(0,bps[3]-x))} #x until bp
    basisFunctions = basisFunctions[1:(Nb+shift)]
    if(Nb > 4) stop("NB >3 not supported for pw linear")

    start = 2 - shift
    end   = Nb + 1
    bpar0 = c(-3,rep(0,Nb))[start:end]
    blb   = c(-10,rep(-3,Nb))[start:end] 
    bub   = c(1,rep(3,Nb))[start:end]
    
    
    par0=c( par0[1:3], bpar0, par0[4:5])
    
    lb = par0-3
    lb[2] = 0 #log(k)
    lb[3] = log(2) #log(n)
    lb[1:length(basisFunctions)+3] = blb
    lb[1+length(basisFunctions)+3] = 0 #log(loc) 
    ub = par0+3
    ub[2] = 14 #log(k)
    ub[3] = log(4) #log(n)
    ub[1:length(basisFunctions)+3] = bub
    ub[1+length(basisFunctions)+3] = 2 #log(loc) 
    
  }  else if(grepl("pwlinear",tolower(basis)))
  {
    if(is.null(Nb)) Nb=4
    print("pwlinear basis")
    bps = seq(0,65,length=Nb+2) #evenly spaced breakpoints
    bps = bps[-c(1,length(bps))]
    shift=0
    if(includeIntercept)
    {
      basisFunctions[[1]] = function(x) {return(rep(1,length(x)))}
      shift=1
    } 
    basisFunctions[[1+shift]] = function(x) {return(pmax(0,x-bps[1]))}
    basisFunctions[[2+shift]] = function(x) {return(pmax(0,x-bps[2]))}
    basisFunctions[[3+shift]] = function(x) {return(pmax(0,x-bps[3]))}
    basisFunctions[[4+shift]] = function(x) {return(pmax(0,x-bps[4]))}
    basisFunctions[[5+shift]] = function(x) {return(pmax(0,x-bps[5]))}
    basisFunctions = basisFunctions[1:(Nb+shift)]
    if(Nb > 4) stop("NB >4 not supported for pw linear")
    
    start = 2 - shift
    end   = Nb + 1
    bpar0 = c(-3,rep(0,Nb))[start:end]
    blb   = c(-10,rep(-3,Nb))[start:end] 
    bub   = c(1,rep(3,Nb))[start:end]
    
    
    par0=c( par0[1:3], bpar0, par0[4:5])
    
    lb = par0-3
    lb[2] = 0 #log(k)
    lb[3] = log(2) #log(n)
    lb[1:length(basisFunctions)+3] = blb
    lb[1+length(basisFunctions)+3] = 0 #log(loc) 
    ub = par0+3
    ub[2] = 14 #log(k)
    ub[3] = log(4) #log(n)
    ub[1:length(basisFunctions)+3] = bub
    ub[1+length(basisFunctions)+3] = 2 #log(loc) 
    
  }  else if(grepl("infweib",tolower(basis))) #infant gompertz i.e. infants different, gompertz after age[2]
  {
    if(is.null(basisPar)) basisPar = c(5,13)
    if(is.null(Nb)) Nb=3
    bp=seq(basisPar[1],basisPar[2],length=pmax(2,Nb-1))
    #print(bp)
    print(sprintf("infant weibull basis, truncated at t=%.2f years",max(bp)))
    
    #warning("not sure weibull works")
    
    shift=0
    if(includeIntercept)
    {
      basisFunctions[[1]] = function(x) {return(rep(1,length(x)))}
      shift=1
    } 
    basisFunctions[[1+shift]] = function(x) {return(pmax(max(bp[1:pmax(2,Nb-1)]),log(x)))}
    basisFunctions[[2+shift]] = function(x) {return(1*(x < bp[1]))}
    basisFunctions[[3+shift]] = function(x) {return(1*(x < bp[2]))}
    basisFunctions[[4+shift]] = function(x) {return(1*(x < bp[3]))}
    basisFunctions[[5+shift]] = function(x) {return(1*(x < bp[4]))}
    basisFunctions[[6+shift]] = function(x) {return(1*(x < bp[5]))}
    basisFunctions = basisFunctions[1:(Nb+shift)]
    if(Nb > 5) stop("NB >5 not supported for polynomial")
    
    start = 2 - shift
    end   = Nb + 1
    bpar0 = c(-7.7,1.6,rep(0,5))[start:end]
    blb   = c(-10,0.5,rep(-5,5))[start:end]
    bub   = c(1,10,rep(5,5))[start:end]

    
    
    par0=c( par0[1:3], bpar0, par0[4:5])
    #par0=c(-0.596,3.96,0.693,-7.754,1.587,0.982,-0.279,-4.753)
    
    lb = par0-3
    lb[2] = 0 #log(k)
    lb[3] = log(2) #log(n)
    lb[1:length(basisFunctions)+3] = blb
    lb[1+length(basisFunctions)+3] = 0 #log(loc) 
    ub = par0+3
    ub[2] = 14 #log(k)
    ub[3] = log(4) #log(n)
    ub[1:length(basisFunctions)+3] = bub
    ub[1+length(basisFunctions)+3] = 2 #log(loc) 
    
  }   else if(grepl("weib",tolower(basis))) #weibull h = k*t^(k-1)/lambda^k i.e. log(t)
  {
    if(is.null(basisPar)) basisPar = 1/12 #prevent log(0)
    if(is.null(Nb)) Nb=1
    print(sprintf("weibull basis, truncated at t=%.1f months",basisPar[1]*12))
    
    #warning("not sure weibull works")
    
    shift=0
    if(includeIntercept)
    {
      basisFunctions[[1]] = function(x) {return(rep(1,length(x)))}
      shift=1
    } 
    basisFunctions[[1+shift]] = function(x) {return(log(pmax(basisPar[1],x)))}
    
    start = 2 - shift
    end   = 2
    bpar0 = c(-7.7,1.6)[start:end]
    blb   = c(-10,.5)[start:end]
    bub   = c(1,10)[start:end]
    
    
    par0=c( par0[1:3], bpar0, par0[4:5])
    
    lb = par0-3
    lb[2] = 0 #log(k)
    lb[3] = log(2) #log(n)
    lb[1:length(basisFunctions)+3] = blb
    lb[1+length(basisFunctions)+3] = 0 #log(loc) 
    ub = par0+3
    ub[2] = 14 #log(k)
    ub[3] = log(4) #log(n)
    ub[1:length(basisFunctions)+3] = bub
    ub[1+length(basisFunctions)+3] = 2 #log(loc) 
    
  } else if(grepl("infgomp",tolower(basis))) #infant gompertz i.e. infants different, gompertz after age[2]
  {
    if(is.null(basisPar)) basisPar = c(5,13)
    if(is.null(Nb)) Nb=3
    bp=seq(basisPar[1],basisPar[2],length=pmax(2,Nb-1))
    #print(bp)
    print(sprintf("infant gompertz basis, truncated at t=%.2f years",max(bp)))
    
    #warning("not sure weibull works")
    
    shift=0
    if(includeIntercept)
    {
      basisFunctions[[1]] = function(x) {return(rep(1,length(x)))}
      shift=1
    } 
    basisFunctions[[1+shift]] = function(x) {return(pmax(max(bp[1:pmax(2,Nb-1)]),x))}
    basisFunctions[[2+shift]] = function(x) {return(1*(x < bp[1]))}
    basisFunctions[[3+shift]] = function(x) {return(1*(x < bp[2]))}
    basisFunctions[[4+shift]] = function(x) {return(1*(x < bp[3]))}
    basisFunctions[[5+shift]] = function(x) {return(1*(x < bp[4]))}
    basisFunctions[[6+shift]] = function(x) {return(1*(x < bp[5]))}
    basisFunctions = basisFunctions[1:(Nb+shift)]
    if(Nb > 5) stop("NB >5 not supported for polynomial")
    

    start = 2 - shift
    end   = Nb + 1
    bpar0 = c(-7.7,.09,rep(0,5))[start:end]
    blb   = c(-10,0,rep(-5,5))[start:end]
    bub   = c(1,.2,rep(5,5))[start:end]
    
    
    par0=c( par0[1:3], bpar0, par0[4:5])
    
    lb = par0-3
    lb[2] = 0 #log(k)
    lb[3] = log(2) #log(n)
    lb[1:length(basisFunctions)+3] = blb
    lb[1+length(basisFunctions)+3] = 0 #log(loc) 
    ub = par0+3
    ub[2] = 14 #log(k)
    ub[3] = log(4) #log(n)
    ub[1:length(basisFunctions)+3] = bub
    ub[1+length(basisFunctions)+3] = 2 #log(loc) 
    
  }  else if(grepl("gomp",tolower(basis))) #gompertz basis i.e. poly to linear order 
  {
    Nb=1
    print("Gompertz basis (beta=0.09; fixed log-linear)")
    shift=0
    if(includeIntercept)
    {
      basisFunctions[[1]] = function(x) {return(rep(1,length(x)))}
      shift=1
    } 
    basisFunctions[[1+shift]] = function(x) {return(x)}
    
    start = 2 - shift
    end = Nb+1
    bpar0 = c(-3,0.09)[start:end]
    blb   = c(-10,0.09)[start:end]
    bub   = c(1,0.09)[start:end]
    
    
    par0=c( par0[1:3], bpar0, par0[4:5])
    
    lb = par0-3
    lb[2] = 0 #log(k)
    lb[3] = log(2) #log(n)
    lb[1:length(basisFunctions)+3] = blb
    lb[1+length(basisFunctions)+3] = 0 #log(loc) 
    ub = par0+3
    ub[2] = 14 #log(k)
    ub[3] = log(4) #log(n)
    ub[1:length(basisFunctions)+3] = bub
    ub[1+length(basisFunctions)+3] = 2 #log(loc) 
    
  }   else #POLYNOMIAL BASIS (Default)
  {
    if(is.null(Nb)) Nb=2
    print("defaulting to polynomial basis")
    shift=0
    if(includeIntercept)
    {
      basisFunctions[[1]] = function(x) {return(rep(1,length(x)))}
      shift=1
    } 
    basisFunctions[[1+shift]] = function(x) {return(x)}
    basisFunctions[[2+shift]] = function(x) {return(x^2)}
    basisFunctions[[3+shift]] = function(x) {return(x^3)}
    basisFunctions[[4+shift]] = function(x) {return(x^4)}
    basisFunctions = basisFunctions[1:(Nb+shift)]
    if(Nb > 4) stop("NB >4 not supported for polynomial")
    #for (i in 1:Nb)  basisFunctions[[i+1]] = function(x) {return(x^i)} #doesn't work
    
    start = 2 - shift
    end = Nb+1
    bpar0 = c(0,0.01,rep(0,Nb-1))[start:end]
    bpar0[1:min(c(Nb+1,3))] = c(-5.82009, 0.02732949, 0.001440699)[start:min(c(Nb+1,3))]
    blb   = c(-10,rep(0,Nb))[start:end]
    bub   = c(1,1/5^(1:Nb))[start:end]
    

    par0=c( par0[1:3], bpar0, par0[4:5])

    lb = par0-3
    lb[2] = 0 #log(k)
    lb[3] = log(2) #log(n)
    lb[1:length(basisFunctions)+3] = blb
    lb[1+length(basisFunctions)+3] = 0 #log(loc) 
    ub = par0+3
    ub[2] = 14 #log(k)
    ub[3] = log(4) #log(n)
    ub[1:length(basisFunctions)+3] = bub
    ub[1+length(basisFunctions)+3] = 2 #log(loc) 
  }
  

  if(includePar0) return(list(basisFunctions=basisFunctions,par0=par0,lb=lb,ub=ub))
  else   return(basisFunctions)
}

Fit.shet = function(data,
                    tmRef,
                    hdata,
                    lns0=12.7,
                    lns0sd=.5,
                    gridSize=9,
                    #basis = "poly",
                    basis = "spline",
                    hyperPar=c(log(5),12.5,log(3)), #menarche effect size, age
                    Nb = NULL, #number of basis functions #default depends on type
                    optimizer= c("NLOPT_GN_MLSL","NLOPT_LD_MMA"), #outer: ODE parameters
                    print_level=0,
                    maxeval=c(2e2,1e2),
                    weights=c(1,10,1), #relative weight of log(follicles) vs menopause distribution vs AMH (second must be big or misfit)
                    ret="default",
                    includePred=TRUE,
                    fixHill=TRUE,
                    fixedPar=NULL, #names or names + values
                    par0=NULL, #default from PrepBasisFunctions
                    lb=NULL,   #default from PrepBasisFunctions
                    ub=NULL,
                    basisPar=NULL, #parameters for PrepBasisFunctions
                    innerOpt=TRUE, #nested: optimize logloc, logsc, amhsc for each simulation
                    innerOptimizer="NLOPT_LD_LBFGS",
                    innerMaxeval=200,
                    checkDerivatives=FALSE,
                    huber=Inf, # delta on the lns residual; Inf = plain squares
                    nobs=NULL, #per-age observation counts -> WLS weights
                    ageCol="RIDAGEYR",
                    lnamhCol="LBXAMH", #must already be log(AMH)
                    ageRange=c(20,60), #for hdata
                    lnLOD=log(0.02),
                    beta=0.75,
                    rtol=1e-8,
                    atol=1e-8,
                    lossFunction=ode_mse_grad.shet, #can also be ode_hybrid_grad.shet
                    conditionalMean=TRUE, #fit to conditional mean E[lns | not meno]
                    mc.cores=1 #for simulation #no reason to go past gridSize
)
{
  #NLOPT_LD_LBFGS #should be better for smooth problems
  #NLOPT_LD_MMA #should be better for sharp discontinuities
  
  hdata = hdata[!is.na(hdata[, lnamhCol]) & !is.na(hdata[, ageCol]), , drop = FALSE]
  hdata = hdata[hdata[,ageCol] >= ageRange[1] & hdata[,ageCol] <= ageRange[2],,drop=FALSE]
  
  
  bfArgs = list(basis=basis, includePar0=TRUE,basisPar=basisPar)
  if(!is.null(Nb)) bfArgs$Nb = Nb
  bf = do.call(PrepBasisFunctions, bfArgs)
  basisFunctions = bf[["basisFunctions"]]
  
  nb   = length(basisFunctions)
  Np   = nb + 3                  #ODE parameters (outer)
  npar = Np + 3                  #+ logloc, logsc, amhsc (inner)
  iOde = 1:Np
  iIn  = Np + 1:3
  parNames = c("logp", "k", "logn", sprintf("b%02d", seq_len(nb)), "logloc", "logsc", "amhsc")
  
  #starting values and bounds; append amhsc if PrepBasisFunctions predates it
  if(is.null(par0)) par0 = bf[["par0"]]
  if(is.null(lb))   lb   = bf[["lb"]]
  if(is.null(ub))   ub   = bf[["ub"]]
  if(is.null(lb) || is.null(ub)) stop("supply lb and ub (PrepBasisFunctions did not return them)")
  if(length(par0) == npar - 1) par0 = c(par0, 0)
  if(length(lb)   == npar - 1) lb   = c(lb, -6)
  if(length(ub)   == npar - 1) ub   = c(ub,  6)
  stopifnot(length(par0) == npar, length(lb) == npar, length(ub) == npar)
  names(par0) = names(lb) = names(ub) = parNames
  
  
  ## ---- fixed parameters ----
  ## par0 holds the fixed values; the optimizers only ever see the free ones
  if(is.character(fixedPar)) fixedPar = par0[fixedPar]                  #names only -> par0 values
  if(fixHill && !("logn" %in% names(fixedPar))) fixedPar = c(fixedPar, logn = unname(par0["logn"]))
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
  odeFromFree = function(x) { th = unname(par0[iOde]); th[freeOde] = x; th }          #length Np
  parFromInner = function(th, ip) { p = c(th, unname(par0[iIn])); p[freeIn] = ip; p } #length npar
  
  
  opts = list(algorithm = optimizer[1],xtol_rel = 1e-8,maxeval = maxeval[1],print_level=print_level,check_derivatives=F) 
  if(length(optimizer)>1)
  {
    opts = list( algorithm = optimizer[1],maxeval = maxeval[1],xtol_rel = 1e-8,print_level=print_level,
                 local_opts = list(algorithm = optimizer[2],xtol_rel = 1e-8,maxeval = maxeval[2]) ) 
  }
  innerOpts = list(algorithm = innerOptimizer, xtol_rel = 1e-10, ftol_rel = 1e-12, maxeval = innerMaxeval)
  
  #everything LOSS needs besides par and sim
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
  
  loss     = function(par, sim = NULL, fullGrad = TRUE) do.call(lossFunction, c(list(par = par, sim = sim, fullGrad = fullGrad), lossArgs))
  simulate = function(th) do.call(Sim.shet, c(list(par = th), simArgs))
  
  ## ---- inner problem: logloc, logsc, amhsc for one fixed simulation (no ODE solves) ----
  #innerLower = lb[iIn]
  #innerUpper = ub[iIn]
  innerLower = unname(lb[freeIn])    #CHANGED: free inner parameters only
  innerUpper = unname(ub[freeIn])
  innerState = new.env()               #warm start: last inner optimum
  #innerState$par = par0[iIn]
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
      #ev = loss(c(th, ip), sim, fullGrad = FALSE)
      #list(objective = ev$objective, gradient = unname(ev$gradient[iIn]))
    }
    #debug:
    #o  = nloptr::nloptr(x0 = unique(list(unname(innerState$par), unname(par0[iIn])))[[1]], eval_f = f, lb = innerLower, ub = innerUpper, opts = innerOpts)
    #return(o)
    
    #start from the last optimum and from par0; keep the best
    #starts = unique(list(unname(innerState$par), unname(par0[iIn])))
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
      failOut = list(objective = 1e6, gradient = rep(0, length(x)))
      th  = odeFromFree(x) #use only free parameters                                                       
      sim = simulate(th)
      if(is.null(sim)) return(failOut)
      ib = fitInner(th, sim)
      if(is.null(ib)) { warning("inner optimization failed"); return(failOut) }
      innerState$par = ib$solution
      ev = loss(parFromInner(th, ib$solution), sim, fullGrad = TRUE)             #free par only
      list(objective = ev$objective, gradient = unname(ev$gradient[freeOde]))    #free par only
      #ev = loss(c(th, ib$solution), sim, fullGrad = TRUE)
      #list(objective = ev$objective, gradient = unname(ev$gradient[iOde]))
    }
    free = freeOde #free par only
    #x0 = par0[iOde]; lbO = lb[iOde]; ubO = ub[iOde]
  } else {
    free = c(freeOde, freeIn) #free par only
    p = unname(par0); p[free] = x    
    par = setNames(par, parNames)
    outer_f = function(p) { ev = loss(p); 
    #list(objective = ev$objective, gradient = unname(ev$gradient)) 
    list(objective = ev$objective, gradient = unname(ev$gradient[free]))       #free par only
    }
    x0 = par0; lbO = lb; ubO = ub
  }
  x0 = unname(par0[free]); lbO = unname(lb[free]); ubO = unname(ub[free])   #free par
  
  print("fitting...")
  if(maxeval[1] < 0) #debug mode
  {
    print("debug mode")
    return(outer_f(x0))
    #op = list(solution=unname(x0))
  }
  else op = nloptr::nloptr(x0 = x0, eval_f = outer_f, lb = lbO, ub = ubO, opts = opts)
  
  if(ret=="op") return(op)
  
  ## ---- final evaluation at the solution ----
  if(innerOpt)
  {
    #print(odeFromFree(op$solution)) #debug
    th  = odeFromFree(op$solution)                                               #free par only
    #th  = op$solution
    sim = simulate(th)
    #print(simulate(th)) #debug
    if(is.null(sim)) stop("simulation failed at the solution")
    ib  = fitInner(th, sim)
    #print(ib) #debug
    if(is.null(ib)) stop("inner optimization failed at the solution")
    #par = setNames(c(th, ib$solution), parNames)
    par = setNames(parFromInner(th, ib$solution), parNames)                      #free par only
    if(ib$status < 0) warning("inner optimizer returned status ", ib$status, " at the solution")
    atBound = abs(par[freeIn] - lb[freeIn]) < 1e-6 | abs(par[freeIn] - ub[freeIn]) < 1e-6
    if(any(atBound)) warning("inner parameter(s) at bound: ", paste(parNames[freeIn][atBound], collapse=", "))
    #if(ib$status < 0) warning("inner optimizer returned status ", ib$status, " at the solution")
    #atBound = abs(par[iIn] - innerLower) < 1e-6 | abs(par[iIn] - innerUpper) < 1e-6
    #if(any(atBound)) warning("inner parameter(s) at bound: ", paste(names(par)[iIn][atBound], collapse=", "))
    objective = loss(par, sim)$objective
  } else {
    #par = setNames(op$solution, parNames)
    par = unname(par0); par[free] = op$solution                                  #free par only
    objective = loss(par)$objective
  }
  
  res = list(par=par,objective=objective,pr=NULL,op=op,lns0=lns0,lns0sd=lns0sd,basisFunctions=basisFunctions,
             gridSize=gridSize,lb=lb,ub=ub,innerOpt=innerOpt,
             lossArgs=lossArgs,simArgs=simArgs,lossFunction=lossFunction,
             profile=outer_f)
  
  if(includePred) 
  {
    #res[["pr"]] = Predict.shet(par,basisFunctions,lns0=lns0,lns0sd=lns0sd,gridSize=gridSize)
    res[["pr"]] = Predict.shet(fit=res)
  }
  
  return(res) #profile(th): profiled objective & gradient in the ODE parameters (useful for checks)
}

SHETToSNF = function( fit, #shet fit
                     targetAgg, #aggregated data
                     targetS=wallace, #wallace data
                     v = c("lnamh","lnfsh","lnp4"),
                     logScale=!(grepl("ln",v)),
                     ageCol="age",
                     lnsCol="lns",
                     vtarget = c("LBXAMH","LBXFSH","LBXPG4"),
                     targetAgeCol="RIDAGEYR",
                     w="default", #weights
                     ageLimits=c(20,60),
                     tmRef=gReferenceSurvivalCurveNHANES,
                     anRef=gReferenceAnovulation,
                     pred=NULL #can provide prediction to speed up
)
{
  #purpose: convert a SHET fit into starting parameter values for SNF model
  
  if(is.null(pred))
  {
    if(is.null(fit$pr))
    {
      pred = Predict.shet(fit=fit)
    }
    else
    {
      pred = fit$pr
    }
  }
  
  #age cuts
  targetAgg = targetAgg[targetAgg[,targetAgeCol] >= ageLimits[1] & targetAgg[,targetAgeCol] <= ageLimits[2], ]
  
  
  
  dt = c(diff(targetAgg[,targetAgeCol])/2,median(diff(targetAgg[,targetAgeCol])/2))
  
  df=s[[1]]
  #log scale
  for (j in 1:length(v))
  {
    if(logScale[j]) df[,v[j]] = log(df[,v[j]])
  }
  
  
  if(is.character(w))
  {
    w = c(1, #menopause survival curve
          1, #lns
          1e-4, #anovulation #really hard to fit
          rep(1,length(vtarget)) #1/length(vtarget)
    )
    w=w/sum(w)
  }
  
  par0=fit$par
  snfPar = log(c(p=NA_real_,r=NA_real_,h=NA_real_,a=NA_real_,hill=2,kn=NA_real_,hillf=2,an=1e-10,
             df=NA_real_,q=NA_real_,lnMeno=NA_real_,menoRate=NA_real_,lnk=NA_real_,
             rs0=1e-10,rn0=1e-10,
             aPeriod=NA_real_,aPeriodRate=NA_real_,df2=NA_real_))

  #computed parameters
  #easy parameters:
  #was: S/k0 now N^2/k^2, we know log(N)=2+log(S)/2
  #log(S)-log(k0) = 2*log(N)-4-2*log(k0) = 2*(log(N)-(log(k0)+2) ) -> log(k)=log(k0)+2
  snfPar["lnk"]      = par0[2]+2
  snfPar["lnMeno"]  = exp(par0[6]) #exp(par0[6]) vs log(flux) -> menoLoc = log( exp(exp(par0[6])) )
  #
  snfPar["menoRate"] = par0[7] #exp(par0[7]) for log(flux) -> menoSc = log(exp(par0[7]))
  snfPar["h"]        = par0[4]
  snfPar["a"]        = log(par0[5])
  
}


InitialPar.shet = function(sdata,
                           hdata=NULL,
                           ageCol="RIDAGEYR",
                           amhCol="LBXAMH",
                           lnLOD=log(.02),
                           includePr0=T,
                           dp=3,
                           ... #to pr
                           )
{
  #assumptions:
    #0. constant model, r(t)=r0
    #1. bilinear fit to two regimes: S >> k & S << k
    #2. k ~ S
  library(segmented)
  
  k = median(sdata[,"follicles"])
  
  m = lm(log(follicles)~age,sdata)

  
  s = segmented(m,npsi=1)
  
  #linear chunk at young ages
  agetest=seq(0,s$psi[1,"Est."],length=100)
  pr = predict(s,data.frame(age=agetest))
  m2 = lm(follicles~age,data.frame(age=agetest,follicles=exp(pr)))
  
  lns0=predict(s,data.frame(age=0))
  S0=exp(lns0)
  
  A = matrix(1,nrow=2,ncol=2)
  #mixed removal:
  A[1,1]=S0 
  A[1,2]=-k#
  A[2,1]=1
  A[2,2]=1
  
  #removal is all from atresia:
  Aa=A
  Aa[1,1]=S0 
  Aa[1,2]=0
  
  #removal is all from feedback:
  Af=A
  Af[1,1]=0 #let's have constant removal to start #for stability
  Af[1,2]=k #
  
  #solves a %*% x = b for x
    #solve(a,b)
  r0p = solve(A,-c(coef(m2)["age"], coef(s)["age"]+coef(s)["U1.age"]))
  r0pa = solve(Aa,-c(coef(m2)["age"], coef(s)["age"]+coef(s)["U1.age"]))
  r0pf = solve(Af,-c(coef(m2)["age"], coef(s)["age"]+coef(s)["U1.age"]))

  #print(A)
  #print(r0p)
  #print(-c(coef(s)["age"], coef(s)["age"]+coef(s)["U1.age"]))
  #print(s)
  

  
  amhsc=NA
  if(!is.null(hdata))
  {
    hdata[,"lnamhobs"] = hdata[,amhCol]
    lnamh = predict(s,data.frame(age=hdata[,ageCol]))/2
    hdata[,"lnamh"] = pmax(lnLOD,lnamh)
    msc = lm(I(lnamhobs-lnamh)~1,hdata)
    amhsc = coef(msc)[["(Intercept)"]]
  }
  
  p0=c(logp=log(r0p[2]),k=log(k),logn=log(2),b01=log(r0p[1]),logloc=0,logsc=0,amhsc=amhsc)
  lb=p0-dp
  ub=p0+dp
  lb["logp"]=min(log(c(r0p[2],r0pa[2],r0pf[2])),na.rm=T)-dp
  ub["logp"]=max(log(c(r0p[2],r0pa[2],r0pf[2])),na.rm=T)+dp
  lb["b01"] =min(log(c(r0p[1],r0pa[1],r0pf[1])),na.rm=T)-dp
  ub["b01"] =max(log(c(r0p[1],r0pa[1],r0pf[1])),na.rm=T)+dp
  
  pr=NULL
  if(includePr0)
  {
    pr = Predict.shet(par=p0,lns0=lns0,basisFunctions = PrepBasisFunctions("const"),...)
  }
  

  
  return(list(lns0=lns0,par0=p0,r0=log(r0p[1]),lb=lb,ub=ub,amhsc=amhsc,pr=pr))
  
}
####end SHET model
