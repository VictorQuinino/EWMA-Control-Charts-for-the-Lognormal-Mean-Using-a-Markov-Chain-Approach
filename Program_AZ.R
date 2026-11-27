# =========================================================
# PROGRAM AZ: EWMA CONTROL LIMITS (EWMA-MCY) USING TRANSIENT STATES
# First, run Program A to obtain fY0 and mid0 (distribution of Y).
# The limits solve Equation (8): ARL0 = ARL0_target and pL = pU, where pL and
# pU are computed from the quasi-stationary distribution. Equation (8) should
# be solved for increasing values of d_EWMA until the limits stabilize
# (Table 2); d_EWMA = 2000 is sufficient for the designs of the paper.
# The limits are saved in EWMA_limits.RData for Programs BZ, CZ and EQL_Z.
# =========================================================
library(rstudioapi)
rm(list = ls())
gc()
setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
cat(getwd(), "\n")
options(digits = 15)
t0 <- Sys.time()

# =========================================================
# INPUTS
# =========================================================
lambda      <- 0.25
d_EWMA      <- 2000
ARL0_target <- 370.4

# =========================================================
# LOAD THE DISTRIBUTION OF Y AND THE SHEWHART LIMITS (Program A)
# =========================================================
load("MCA_LN_results.RData")

# F_Y(y) = sum_i f_Y(Ebar_i) I(Ebar_i <= y)
cdf_mid <- function(f, mid){
  C <- cumsum(f)
  function(y){
    i <- findInterval(y, mid)
    out <- numeric(length(y)); out[i > 0] <- C[i[i > 0]]
    if(!is.null(dim(y))) dim(out) <- dim(y)
    out
  }
}
cdf <- cdf_mid(fY0, mid0)

muY <- sum(mid0 * fY0)
sdY <- sqrt(sum((mid0 - muY)^2 * fY0))
sdZ <- sqrt(lambda / (2 - lambda)) * sdY
Z0  <- n * exp(mu_0 + sigma_0^2 / 2)           # in-control mean of Y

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

# quasi-stationary signal probabilities (left eigenvector of B, power iteration)
qs_signal <- function(ch, tol = 1e-13, itmax = 20000){
  p <- rep(1 / nrow(ch$B), nrow(ch$B))
  for(it in 1:itmax){
    q <- as.vector(p %*% ch$B); q <- q / sum(q)
    if(max(abs(q - p)) < tol){ p <- q; break }
    p <- q
  }
  c(pL = sum(p * ch$PL), pU = sum(p * ch$PU))
}

# Equation (8): ARL0 = ARL0_target and pL = pU (both terms in relative units),
# solved by Newton's method with a finite-difference Jacobian (step h exp(mu_0)). Since F_Y is a
# step function, the residuals cannot be made exactly zero; tol = 1e-7 gives
# the ARL0 within 370.4 +/- 0.00004
ewma_limits <- function(cdf, Z0, lambda, H, start, ARL0_target = 370.4,
                        tol = 1e-7, h = 1e-5, itmax = 30, trace = TRUE){
  EqFun <- function(par){
    ch <- build_chain(par[1], par[2], H, lambda, cdf, Z0)
    a  <- arl_only(ch); pp <- qs_signal(ch)
    unname(c(a / ARL0_target - 1, (pp["pL"] - pp["pU"]) / (pp["pL"] + pp["pU"])))
  }
  x <- start; Fx <- EqFun(x)
  for(it in 1:itmax){
    if(trace) cat(sprintf("it %2d  LCL = %.6f  UCL = %.6f  F = (%.2e, %.2e)\n",
                          it - 1, x[1], x[2], Fx[1], Fx[2]))
    if(max(abs(Fx)) < tol) break
    hs <- h * exp(mu_0)                     # step in the scale of Y (mu acts as a scale parameter)
    J <- cbind(EqFun(x + c(hs, 0)) - Fx, EqFun(x + c(0, hs)) - Fx) / hs
    step <- solve(J, Fx)
    s <- 1                                  # step halving if the residual increases
    repeat{
      xn <- x - s * step; Fn <- EqFun(xn)
      if(max(abs(Fn)) < max(abs(Fx)) || s < 1e-3) break
      s <- s / 2
    }
    if(max(abs(Fn)) >= max(abs(Fx))) break  # no further improvement
    x <- xn; Fx <- Fn
  }
  if(max(abs(Fx)) >= 1e-5) warning("Equation (8) not solved; check the starting values")
  x
}

# =========================================================
# SOLUTION
# =========================================================
# stage 1 (coarse chain, H1 = 300 states): nested root finding, robust to the
# starting values (Z0 -/+ 3 sdZ may fail for strongly skewed Y or large lambda)
EqH <- function(par, H){
  ch <- build_chain(par[1], par[2], H, lambda, cdf, Z0)
  pp <- qs_signal(ch)
  unname(c(arl_only(ch) / ARL0_target - 1, (pp["pL"] - pp["pU"]) / (pp["pL"] + pp["pU"])))
}
H1   <- 300
L_lo <- max(LCLy, Z0 - 6 * sdZ); U_hi <- min(UCLy, Z0 + 8 * sdZ)
lcl_given_ucl <- function(U) uniroot(function(L) EqH(c(L, U), H1)[1],
                                     c(L_lo, Z0 - 0.05 * sdZ), tol = 1e-10)$root
U_min <- uniroot(function(U) EqH(c(L_lo, U), H1)[1], c(Z0 + 0.05 * sdZ, U_hi), tol = 1e-10)$root
U1 <- uniroot(function(U) EqH(c(lcl_given_ucl(U), U), H1)[2], c(U_min + 1e-6 * exp(mu_0), U_hi),
              tol = 1e-10)$root
L1 <- lcl_given_ucl(U1)
# stage 2 (d_EWMA states), starting from the stage-1 solution
lz <- ewma_limits(cdf, Z0, lambda, d_EWMA, start = c(L1, U1),
                  ARL0_target = ARL0_target)
LCL_opt <- lz[1]
UCL_opt <- lz[2]
if(LCL_opt < LCLy || UCL_opt > UCLy || LCL_opt >= UCL_opt)
  warning("EWMA limits outside the Shewhart limits; check the starting values")

# =========================================================
# FINAL RESULTS
# =========================================================
ch <- build_chain(LCL_opt, UCL_opt, d_EWMA, lambda, cdf, Z0)
rl <- rl_stats(ch$B, ch$v)
pp <- qs_signal(ch)

cat("\nFINAL RESULTS\n\n")
cat("LCL_opt =", LCL_opt, "\n")
cat("UCL_opt =", UCL_opt, "\n")
cat("ARL0 =", rl["ARL"], "  SDRL0 =", rl["SDRL"], "  MRL0 =", rl["MRL"], "\n")
cat("pL =", pp["pL"], "  pU =", pp["pU"], "\n")

# limits saved for Programs BZ, CZ and EQL_Z
save(LCL_opt, UCL_opt, lambda, d_EWMA, Z0, file = "EWMA_limits.RData")

cat("time (s):", round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1), "\n")
