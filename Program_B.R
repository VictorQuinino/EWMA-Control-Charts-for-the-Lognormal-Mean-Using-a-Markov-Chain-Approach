# =========================================================
# PROGRAM B: MONTE CARLO VERIFICATION OF THE SHEWHART (MCDY) ARLs
# First, run Program A to obtain the control limits LCLy and UCLy.
# Two designs:
#   "replications": 'reps' independent replications of 'runs' samples each;
#                   ARL = 1 / (proportion of signals) in each replication, and
#                   the 95% CI is computed across replications (Subsection 3.3:
#                   reps = 500, runs = 10^6).
#   "run_lengths" : 'runs' run lengths; 95% CI = ARL +/- 1.96 SDRL / sqrt(runs)
#                   (Table S3: runs = 10^6 for each shift).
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
design <- "replications"   # "replications" or "run_lengths"
reps   <- 500              # replications (design "replications")
runs   <- 1000000          # samples per replication, or number of run lengths
seed   <- 2026

mu_0    <- 0
sigma_0 <- 0.2
mu_1    <- 0.01            # example of Subsection 3.3
sigma_1 <- 0.282

# =========================================================
# CONTROL LIMITS FROM PROGRAM A (MCDY)
# =========================================================
lim  <- new.env(); load("MCA_LN_results.RData", envir = lim)   # LCLy, UCLy and n of Program A
LCLy <- lim$LCLy; UCLy <- lim$UCLy; n <- lim$n
if(lim$mu_0 != mu_0 || lim$sigma_0 != sigma_0)
  stop("Program A was run with different in-control parameters")
cat("LCL_Y =", LCLy, "  UCL_Y =", UCLy, "  n =", n, "\n")

# =========================================================
# SIMULATION
# =========================================================
cppFunction('
double signal_prop(double runs, int n, double mu, double sigma,
                   double LCL, double UCL) {
  double cnt = 0.0;
  for (double i = 0; i < runs; i++) {
    double s = 0.0;
    for (int j = 0; j < n; j++) s += R::rlnorm(mu, sigma);
    if (s < LCL || s > UCL) cnt += 1.0;
  }
  return cnt / runs;
}')

cppFunction('
NumericVector rl_shewhart(double runs, int n, double mu, double sigma,
                          double LCL, double UCL) {
  double s1 = 0.0, s2 = 0.0;
  for (double i = 0; i < runs; i++) {
    double rl = 0.0;
    while (true) {
      double s = 0.0;
      for (int j = 0; j < n; j++) s += R::rlnorm(mu, sigma);
      rl += 1.0;
      if (s < LCL || s > UCL) break;
    }
    s1 += rl; s2 += rl * rl;
  }
  return NumericVector::create(s1, s2);
}')

sim_arl <- function(mu, sigma){
  if(design == "replications"){
    arl <- numeric(reps)
    for(r in 1:reps) arl[r] <- 1 / signal_prop(runs, n, mu, sigma, LCLy, UCLy)
    m <- mean(arl); hw <- 1.96 * sd(arl) / sqrt(reps)
  } else {
    out  <- rl_shewhart(runs, n, mu, sigma, LCLy, UCLy)
    m    <- out[1] / runs
    SDRL <- sqrt((out[2] - runs * m^2) / (runs - 1))
    hw   <- 1.96 * SDRL / sqrt(runs)
  }
  c(mean = m, lower = m - hw, upper = m + hw)
}

set.seed(seed)
res0 <- sim_arl(mu_0, sigma_0)
res1 <- sim_arl(mu_1, sigma_1)

# =========================================================
# OUTPUT
# =========================================================
cat("\n====================================\n")
cat("design =", design, "\n")
cat("ARL0: mean =", res0["mean"], "  95% CI = [", res0["lower"], ",", res0["upper"], "]\n")
cat("ARL1: mean =", res1["mean"], "  95% CI = [", res1["lower"], ",", res1["upper"], "]\n")
cat("====================================\n")

toc()
