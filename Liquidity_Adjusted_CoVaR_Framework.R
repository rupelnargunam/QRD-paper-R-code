
########################################################################
# Liquidity Adjusted CoVaR Framework with Stopping Time, ES and TCV
########################################################################

rm(list = ls())

library(copula)
library(actuar)

set.seed(123)

########################################################################
# PARAMETERS
########################################################################

SampleSizes <- c(100, 500, 1000, 3000, 5000, 10000)

Tmax <- 250
alpha <- 0.95
v <- 0.05
kendallTau <- 0.20

########################################################################
# INITIAL BALANCE SHEET
########################################################################

ASF0 <- 110
RSF0 <- 100

########################################################################
# CALIBRATED ASF / RSF DYNAMICS
########################################################################

muA <- -0.0015
sigmaA <- 0.025

muR <- 0.0008
sigmaR <- 0.020

########################################################################
# PARETO MARGINS
########################################################################

shapeX <- 2
scaleX <- 2

shapeU <- 2
scaleU <- 2

########################################################################
# ROTATED CLAYTON COPULA
########################################################################

theta <- iTau(claytonCopula(), kendallTau)
cop <- claytonCopula(param = theta, dim = 2)

########################################################################
# RESULTS STORAGE
########################################################################

Results <- data.frame(
  Npaths = SampleSizes,
  DefaultedPaths = NA,
  MeanTau = NA,
  MedianTau = NA,
  MinTau = NA,
  MaxTau = NA,
  DefaultRate = NA,
  MeanNSFR = NA,
  MeanXtau = NA,
  MeanUtau = NA,
  VaR = NA,
  CoVaR = NA,
  ES = NA,
  TCV = NA,
  StressMultiplier = NA,
  KendallTau = NA,
  CoVaR_CI_Lower = NA,
  CoVaR_CI_Upper = NA,
  TCV_CI_Lower = NA,
  TCV_CI_Upper = NA
)

########################################################################
# MONTE CARLO LOOP
########################################################################

for(s in seq_along(SampleSizes))
{
  Npaths <- SampleSizes[s]

  cat("\\nRunning N =", Npaths, "\\n")

  UV <- rCopula(Npaths * Tmax, cop)
  UV[,2] <- 1 - UV[,2]

  Xall <- matrix(
    qpareto(UV[,1], shape = shapeX, scale = scaleX),
    nrow = Npaths,
    byrow = TRUE
  )

  Uall <- matrix(
    qpareto(UV[,2], shape = shapeU, scale = scaleU),
    nrow = Npaths,
    byrow = TRUE
  )

  ASF <- matrix(0, Npaths, Tmax)
  RSF <- matrix(0, Npaths, Tmax)

  ASF[,1] <- ASF0
  RSF[,1] <- RSF0

  for(t in 2:Tmax)
  {
    ASF[,t] <- ASF[,t-1] * exp(muA + sigmaA * rnorm(Npaths))
    RSF[,t] <- RSF[,t-1] * exp(muR + sigmaR * rnorm(Npaths))
  }

  NSFR <- ASF / RSF

  tau.store <- apply(NSFR, 1, function(x){
    idx <- which(x < 1)[1]
    if(is.na(idx)) return(NA)
    idx
  })

  Defaulted <- !is.na(tau.store)

  tau.store <- tau.store[Defaulted]

  if(length(tau.store) < 20)
  {
    warning(paste("Too few defaulted paths for N =", Npaths))
    next
  }

  rowIndex <- which(Defaulted)

  NSFR.store <- NSFR[cbind(rowIndex, tau.store)]
  Xtau.store <- Xall[cbind(rowIndex, tau.store)]
  Utau.store <- Uall[cbind(rowIndex, tau.store)]

  StoppingTimeData <- data.frame(
    Path = rowIndex,
    Tau = tau.store,
    NSFR_tau = NSFR.store,
    X_tau = Xtau.store,
    U_tau = Utau.store
  )

  write.csv(
    StoppingTimeData,
    paste0("Stopping_Time_Data_N_", Npaths, ".csv"),
    row.names = FALSE
  )

  L <- quantile(Xtau.store, probs = v)

  U.cond <- Utau.store[Xtau.store <= L]

  VaR <- quantile(Utau.store, probs = alpha)
  CoVaR <- quantile(U.cond, probs = alpha)

  ES <- mean(U.cond[U.cond > CoVaR])

  TailSample <- U.cond[U.cond > CoVaR]

  TCV <- var(TailSample)

  StressMultiplier <- as.numeric(CoVaR / VaR)

  KendallEmpirical <- cor(
    Xtau.store,
    Utau.store,
    method = "kendall"
  )

  B <- 500

  CoVaR.boot <- numeric(B)
  TCV.boot <- numeric(B)

  for(b in 1:B)
  {
    samp <- sample(U.cond, replace = TRUE)

    qb <- quantile(samp, probs = alpha)

    CoVaR.boot[b] <- qb

    tailb <- samp[samp > qb]

    TCV.boot[b] <- if(length(tailb) > 1) var(tailb) else NA
  }

  CoVaR.CI <- quantile(
    CoVaR.boot,
    probs = c(0.025,0.975),
    na.rm = TRUE
  )

  TCV.CI <- quantile(
    TCV.boot,
    probs = c(0.025,0.975),
    na.rm = TRUE
  )

  Results$DefaultedPaths[s] <- length(tau.store)
  Results$MeanTau[s] <- mean(tau.store)
  Results$MedianTau[s] <- median(tau.store)
  Results$MinTau[s] <- min(tau.store)
  Results$MaxTau[s] <- max(tau.store)
  Results$DefaultRate[s] <- mean(Defaulted)
  Results$MeanNSFR[s] <- mean(NSFR.store)
  Results$MeanXtau[s] <- mean(Xtau.store)
  Results$MeanUtau[s] <- mean(Utau.store)
  Results$VaR[s] <- VaR
  Results$CoVaR[s] <- CoVaR
  Results$ES[s] <- ES
  Results$TCV[s] <- TCV
  Results$StressMultiplier[s] <- StressMultiplier
  Results$KendallTau[s] <- KendallEmpirical
  Results$CoVaR_CI_Lower[s] <- CoVaR.CI[1]
  Results$CoVaR_CI_Upper[s] <- CoVaR.CI[2]
  Results$TCV_CI_Lower[s] <- TCV.CI[1]
  Results$TCV_CI_Upper[s] <- TCV.CI[2]

  if(Npaths == max(SampleSizes))
  {
    StoppingTimeSummary <- StoppingTimeData
  }
}

Results$LiquidityPremium <- Results$CoVaR - Results$VaR

write.csv(
  Results,
  "Liquidity_Adjusted_CoVaR_Results.csv",
  row.names = FALSE
)

cat("\\n====================================================\\n")
cat("LIQUIDITY ADJUSTED CONDITIONAL CREDIT VAR\\n")
cat("====================================================\\n")
print(round(Results,4))

if(exists("StoppingTimeSummary"))
{
  cat("\\n====================================================\\n")
  cat("FIRST 20 STOPPING TIME OBSERVATIONS\\n")
  cat("====================================================\\n")
  print(head(StoppingTimeSummary,20))
}
