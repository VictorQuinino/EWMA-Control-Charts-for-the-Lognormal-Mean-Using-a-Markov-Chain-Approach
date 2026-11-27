# =========================================================
# PROGRAM CZ: EWMA ARL1, SDRL1 AND MRL1 USING ONLY TRANSIENT STATES
# First, run Program A (with the out-of-control parameters mu_1, sigma_1)
# to obtain fY1 and mid1, and Program AZ to obtain the EWMA limits.
# =========================================================
library(rstudioapi)
rm(list = ls())
setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
cat(getwd(), "\n")
options(digits = 15)
t0 <- Sys.time()

# =========================================================
# LOAD THE DISTRIBUTION OF Y UNDER H1 (Program A)
# AND THE EWMA LIMITS (Program AZ: LCL_opt, UCL_opt, lambda, d_EWMA, Z0)
# =========================================================
load("MCA_LN_results.RData")
load("EWMA_limits.RData")

cdf_mid <- function(f, mid){
  C <- cumsum(f)
  function(y){
    i <- findInterval(y, mid)
    out <- numeric(length(y)); out[i > 0] <- C[i[i > 0]]
    if(!is.null(dim(y))) dim(out) <- dim(y)
    out
  }
}
cdf1 <- cdf_mid(fY1, mid1)

# =========================================================
# EWMA CHAIN (Brook-Evans, d_EWMA transient states, midpoint transitions)
# rows: current state; columns: next state
# =========================================================
build_chain <- function(LCL, UCL, H, lambda, cdf, Z0){
  dE <- (UCL - LCL) / H
  z  <- LCL + (seq_len(H) - 0.5) * dE
  A  <- outer(z, z, function(zj, zk) (zk + dE / 2 - (1 - lambda) * zj) / lambda)
  C  <- outer(z, z, function(zj, zk) (zk - dE / 2 - (1 - lambda) * zj) / lambda)
  B  <- cdf(A) - cdf(C)
  PL <- cdf((LCL - (1 - lambda) * z) / lambda)        # one-step signal below LCL
  PU <- 1 - cdf((UCL - (1 - lambda) * z) / lambda)    # one-step signal above UCL
  v  <- rep(0, H); v[which.min(abs(z - Z0))] <- 1     # start at the state containing Z0
  list(B = B, z = z, PL = PL, PU = PU, v = v)
}

# ARL, SDRL and median run length (MRL) from the substochastic matrix B
rl_stats <- function(B, v, tmax = 1e6){
  H   <- nrow(B)
  IB  <- diag(H) - B
  x   <- solve(IB, rep(1, H))          # N 1
  ARL <- sum(v * x)
  y   <- solve(IB, x)                  # N N 1
  SDRL <- sqrt(2 * sum(v * y) - ARL - ARL^2)   # E(RL^2) = v (2N - I) N 1
  s <- v; t <- 0
  repeat{                               # P(RL > t) = v B^t 1
    t <- t + 1
    s <- as.vector(s %*% B)
    if(sum(s) <= 0.5 || t >= tmax) break
  }
  c(ARL = ARL, SDRL = SDRL, MRL = t)
}

arl_only <- function(ch) sum(ch$v * solve(diag(nrow(ch$B)) - ch$B, rep(1, nrow(ch$B))))

# =========================================================
# ARL1, SDRL1, MRL1 (chain started at Z0, the in-control mean of Y)
# =========================================================
ch <- build_chain(LCL_opt, UCL_opt, d_EWMA, lambda, cdf1, Z0)
rl <- rl_stats(ch$B, ch$v)

cat("\nFINAL RESULTS\n\n")
cat("mu_1 =", mu_1, "  sigma_1 =", sigma_1, "\n")
cat("LCL =", LCL_opt, "  UCL =", UCL_opt, "\n\n")
cat("ARL1 =", rl["ARL"], "\n")
cat("SDRL1 =", rl["SDRL"], "\n")
cat("MRL1 =", rl["MRL"], "\n\n")
cat("time (s):", round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1), "\n")
