# =========================================================
# EWMA BILATERAL LIMITS USING TRANSIENT STATES. 
# First, run Program A to obtain fY0
# =========================================================
library(pracma)
library(expm)
library(rstudioapi)
clear()
rm(list = ls())
gc()
setwd(
  dirname(
    rstudioapi::getActiveDocumentContext()$path
  )
)
cat(getwd(), "\n")
options(digits = 15)
tic()

# =========================================================
# INPUTS
# =========================================================
lambda <- 0.25
d_EWMA <- 100
#Obtain the LCL and UCL by running Program A
LI <- 3.87761261538542
LS <- 6.66066877489211

ARL0_target <- 370.4

# Optimization weight for tail balancing
w_bal <- 1e7

# =========================================================
# LOAD MCA DISTRIBUTION
# =========================================================

load("MCA_LN_results.RData")

# =========================================================
# DISTRIBUTION OF Y
# =========================================================

muY <- sum(mid0 * fY0)

sdY <- sqrt(sum((mid0 - muY)^2 * fY0))

# =========================================================
# EWMA STANDARD DEVIATION
# =========================================================

sdZ <- sqrt(lambda/(2-lambda)) * sdY

# =========================================================
# INITIAL EWMA VALUE
# =========================================================

Z0 <- exp(mu_0 + sigma_0^2/2) * n

# =========================================================
# CDF OF Y
# =========================================================

Fy <- cumsum(fY0)

cdf <- approxfun(
  x = mid0,
  y = Fy,
  method = "constant",
  f = 0,
  rule = 2
)

# =========================================================
# OBJECTIVE FUNCTION
# =========================================================

ObjFun <- function(par){
  
  LCL <- par[1]
  UCL <- par[2]
  
  if(LCL >= UCL){
    return(1e20)
  }
  
  # =====================================================
  # GRID
  # =====================================================
  
  delta_E <- (UCL - LCL) / d_EWMA
  
  grid_E <- seq(LCL, UCL, length.out = d_EWMA + 1)
  
  Y <- rowMeans(
    cbind(grid_E[1:d_EWMA], grid_E[2:(d_EWMA + 1)])
  )
  
  H <- d_EWMA
  
  # =====================================================
  # TRANSITION MATRIX
  # =====================================================
  
  BBB <- matrix(0, H, H)
  
  # =====================================================
  # SIGNAL PROBABILITIES
  # =====================================================
  
  PL <- numeric(H)
  PU <- numeric(H)
  
  for(J in 1:H){
    
    zj <- Y[J]
    
    limL <- (LCL - (1-lambda)*zj)/lambda
    limU <- (UCL - (1-lambda)*zj)/lambda
    
    PL[J] <- cdf(max(limL,0))
    PU[J] <- 1 - cdf(max(limU,0))
    
    for(K in 1:H){
      
      zk <- Y[K]
      
      L1 <- (zk + delta_E/2 - (1-lambda)*zj)/lambda
      L2 <- (zk - delta_E/2 - (1-lambda)*zj)/lambda
      
      BBB[J,K] <- cdf(max(L1,0)) - cdf(max(L2,0))
    }
  }
  
  # =====================================================
  # INITIAL STATE
  # =====================================================
  
  idx0 <- which.min(abs(Y - Z0))
  
  V <- rep(0,H)
  V[idx0] <- 1
  
  # =====================================================
  # ARL
  # =====================================================
  
  Nmat <- solve(diag(H) - BBB + diag(1e-10,H))
  
  ARL0 <- as.numeric(V %*% Nmat %*% rep(1,H))
  
  # =====================================================
  # QUASI-STATIONARY DISTRIBUTION
  # =====================================================
  
  ev <- eigen(t(BBB))
  
  idx_ev <- which.max(Re(ev$values))
  
  pi_stat <- Re(ev$vectors[,idx_ev])
  pi_stat <- pi_stat / sum(pi_stat)
  
  # =====================================================
  # GLOBAL SIGNAL PROBABILITIES
  # =====================================================
  
  pL <- sum(pi_stat * PL)
  pU <- sum(pi_stat * PU)
  
  # =====================================================
  # OBJECTIVE FUNCTION (FINAL)
  # =====================================================
  
  OBJ <- (ARL0 - ARL0_target)^2 +
    w_bal * (pL - pU)^2
  
  cat(
    "ARL =", ARL0,
    " pL =", pL,
    " pU =", pU,
    "\n"
  )
  
  return(OBJ)
}

# =========================================================
# INITIAL VALUES
# =========================================================

LCL0 <- Z0 - 3*sdZ
#LCL0=4.56308231386849 
UCL0 <- Z0 + 3*sdZ
#UCL0=5.85161570638516
# =========================================================
# OPTIMIZATION
# =========================================================

opt <- optim(
  par = c(LCL0, UCL0),
  fn = ObjFun,
  method = "L-BFGS-B",
  #method = "Nelder-Mead",
  lower = c(LI, Z0),
  upper = c(Z0, LS)
)

# =========================================================
# FINAL RESULTS
# =========================================================

LCL_opt <- opt$par[1]
UCL_opt <- opt$par[2]

# =========================================================
# FINAL GRID
# =========================================================

delta_E <- (UCL_opt - LCL_opt) / d_EWMA

grid_E <- seq(LCL_opt, UCL_opt, length.out = d_EWMA + 1)

Y <- rowMeans(
  cbind(grid_E[1:d_EWMA], grid_E[2:(d_EWMA + 1)])
)

H <- d_EWMA

# =========================================================
# FINAL MATRIX
# =========================================================

BBB <- matrix(0, H, H)

PL <- numeric(H)
PU <- numeric(H)

for(J in 1:H){
  
  zj <- Y[J]
  
  limL <- (LCL_opt - (1-lambda)*zj)/lambda
  limU <- (UCL_opt - (1-lambda)*zj)/lambda
  
  PL[J] <- cdf(max(limL,0))
  PU[J] <- 1 - cdf(max(limU,0))
  
  for(K in 1:H){
    
    zk <- Y[K]
    
    L1 <- (zk + delta_E/2 - (1-lambda)*zj)/lambda
    L2 <- (zk - delta_E/2 - (1-lambda)*zj)/lambda
    
    BBB[J,K] <- cdf(max(L1,0)) - cdf(max(L2,0))
  }
}

# =========================================================
# FINAL ARL
# =========================================================

idx0 <- which.min(abs(Y - Z0))

V <- rep(0,H)
V[idx0] <- 1

Nmat <- solve(diag(H) - BBB + diag(1e-10,H))

ARL0_final <- as.numeric(V %*% Nmat %*% rep(1,H))

# =========================================================
# FINAL STATIONARY DISTRIBUTION
# =========================================================

ev <- eigen(t(BBB))

idx_ev <- which.max(Re(ev$values))

pi_stat <- Re(ev$vectors[,idx_ev])
pi_stat <- pi_stat / sum(pi_stat)

pL_final <- sum(pi_stat * PL)
pU_final <- sum(pi_stat * PU)

# =========================================================
# OUTPUT
# =========================================================

cat("\nFINAL RESULTS\n\n")

cat("LCL_opt =", LCL_opt, "\n")
cat("UCL_opt =", UCL_opt, "\n")
cat("ARL0 =", ARL0_final, "\n")
cat("pL =", pL_final, "\n")
cat("pU =", pU_final, "\n")


toc()