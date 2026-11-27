# =========================================================
# PROGRAM MC: MONTE CARLO RUN LENGTHS FOR ANY GIVEN LIMITS
# Simulates the run length of the Shewhart (MCDY) or EWMA (EWMA-MCY) chart
# for Y = sum of n lognormal observations, with given control limits and
# process parameters. Used for the MCS checks of Sections S3-S5 (other values
# of n, sigma_0 and lambda) and of Subsection 5.4 (charts based on the
# lognormal approximation), always with runs = 10^6. Programs B and BZ do the same
# for the limits saved by Programs A and AZ.
# =========================================================
library(Rcpp)
options(digits = 15)

# =========================================================
# INPUTS
# =========================================================
chart  <- "EWMA"          # "Shewhart" or "EWMA"
n      <- 5
mu     <- 0.1149          # process parameters (LN(mu, sigma)); e.g. +10% in the mean,
sigma  <- 0.4592          # %xi_0 = 0, for mu_0 = 0 and sigma_0 = 0.5
LCL    <- 5.1592          # control limits (here: EWMA-MCY, lambda = 0.05, Table of Subsection 5.5)
UCL    <- 6.2371
lambda <- 0.05            # ignored for the Shewhart chart
Z0     <- n * exp(0.5^2 / 2)   # in-control mean of Y (EWMA starting value)
runs   <- 1000000        # 10^6 run lengths (all MCS checks of the paper)
seed   <- 2026

# =========================================================
# RUN-LENGTH SIMULATION (lambda = 1 gives the Shewhart chart)
# =========================================================
cppFunction('
NumericVector rl_sim(double runs, int n, double mu, double sigma,
                     double lambda, double LCL, double UCL, double Z0) {
  double s1 = 0.0, s2 = 0.0;
  for (double i = 0; i < runs; i++) {
    double z = Z0, rl = 0.0;
    while (true) {
      double y = 0.0;
      for (int j = 0; j < n; j++) y += R::rlnorm(mu, sigma);
      z = lambda * y + (1.0 - lambda) * z;
      rl += 1.0;
      if (z < LCL || z > UCL) break;
    }
    s1 += rl; s2 += rl * rl;
  }
  return NumericVector::create(s1, s2);
}')

set.seed(seed)
lam <- if(chart == "Shewhart") 1 else lambda
out  <- rl_sim(runs, n, mu, sigma, lam, LCL, UCL, Z0)
ARL  <- out[1] / runs
SDRL <- sqrt((out[2] - runs * ARL^2) / (runs - 1))
hw   <- 1.96 * SDRL / sqrt(runs)

cat("\n====================================\n")
cat(chart, " chart: mu =", mu, " sigma =", sigma, " n =", n, " runs =", runs, "\n")
cat("ARL  =", ARL, "  95% CI = [", ARL - hw, ",", ARL + hw, "]\n")
cat("SDRL =", SDRL, "\n")
cat("====================================\n")
