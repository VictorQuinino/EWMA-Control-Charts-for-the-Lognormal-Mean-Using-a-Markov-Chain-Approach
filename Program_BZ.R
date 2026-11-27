# =========================================================
# PROGRAM BZ: MONTE CARLO VERIFICATION OF THE EWMA (EWMA-MCY) ARLs
# First, run Program AZ to obtain the EWMA limits (EWMA_limits.RData).
# Each run starts at Z0 = n * exp(mu_0 + sigma_0^2 / 2) and stops at the
# first sample for which Z falls outside [LCL, UCL]. The ARL is estimated in
# 'reps' independent replications of 'runs' runs each; the 95% confidence
# interval is computed across replications (Subsection 4: reps = 500,
# runs = 10^6). With reps = 1 (Table S3: runs = 10^6 for each shift), the
# interval is ARL +/- 1.96 SDRL / sqrt(runs).
# =========================================================
library(pracma)
library(Rcpp)
library(rstudioapi)
clear()
rm(list = ls())
tic()
setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
cat(getwd(), "\n")
options(digits = 15)

# =========================================================
# INPUTS
# =========================================================
reps <- 500          # independent replications
runs <- 1000000      # runs per replication
n    <- 5
seed <- 2026

mu    <- 0.01        # use mu = 0 and sigma = 0.2 for the in-control case
sigma <- 0.282

# =========================================================
# EWMA LIMITS FROM PROGRAM AZ (LCL_opt, UCL_opt, lambda, Z0)
# =========================================================
load("EWMA_limits.RData")
cat("LCL =", LCL_opt, "  UCL =", UCL_opt, "  lambda =", lambda, "  Z0 =", Z0, "\n")

# =========================================================
# RUN-LENGTH SIMULATION
# returns sum(RL), sum(RL^2), number of lower and upper signals
# =========================================================
cppFunction('
NumericVector ewma_rl(double runs, int n, double mu, double sigma,
                      double lambda, double LCL, double UCL, double Z0) {
  double s1 = 0.0, s2 = 0.0, nL = 0.0, nU = 0.0;
  for (double i = 0; i < runs; i++) {
    double z = Z0;
    double rl = 0.0;
    while (true) {
      double y = 0.0;
      for (int j = 0; j < n; j++) y += R::rlnorm(mu, sigma);
      z = lambda * y + (1.0 - lambda) * z;
      rl += 1.0;
      if (z < LCL) { nL += 1.0; break; }
      if (z > UCL) { nU += 1.0; break; }
    }
    s1 += rl; s2 += rl * rl;
  }
  return NumericVector::create(s1, s2, nL, nU);
}
')

set.seed(seed)
arl_r <- numeric(reps); s1 <- 0; s2 <- 0; nL <- 0; nU <- 0
for(r in 1:reps){
  out <- ewma_rl(runs, n, mu, sigma, lambda, LCL_opt, UCL_opt, Z0)
  arl_r[r] <- out[1] / runs
  s1 <- s1 + out[1]; s2 <- s2 + out[2]; nL <- nL + out[3]; nU <- nU + out[4]
}

N    <- reps * runs
ARL  <- s1 / N
SDRL <- sqrt((s2 - N * ARL^2) / (N - 1))
se   <- if(reps > 1) sd(arl_r) / sqrt(reps) else SDRL / sqrt(runs)

# =========================================================
# OUTPUT
# =========================================================
cat("\n====================================\n")
cat("mu =", mu, "  sigma =", sigma, "  reps =", reps, "  runs per rep =", runs, "\n")
cat("ARL  =", ARL, "  95% CI = [", ARL - 1.96 * se, ",", ARL + 1.96 * se, "]\n")
cat("SDRL =", SDRL, "\n")
cat("Proportion of signals below LCL =", nL / (reps * runs), "\n")
cat("Proportion of signals above UCL =", nU / (reps * runs), "\n")
cat("====================================\n")

toc()
