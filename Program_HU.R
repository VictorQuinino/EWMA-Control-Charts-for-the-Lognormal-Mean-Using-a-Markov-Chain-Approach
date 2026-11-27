# =========================================================
# PROGRAM HU: CHARTS OF HUANG ET AL. (2016) AND THEIR EWMA EXTENSION,
# CALIBRATED BY THE LOGNORMAL APPROXIMATION (Subsection 5.4, Table 7)
# Self-contained.
#
# Shewhart-H: Xbar chart of Huang et al. (2016), with limits
#             theta_0 -/+ L xi_0 / sqrt(n) (on Y: n theta_0 -/+ L sqrt(n) xi_0).
# EWMA-H    : extension of the same criterion to the EWMA chart, with limits
#             Z0 -/+ L sqrt(lambda / (2 - lambda)) sqrt(n) xi_0, Z0 = n theta_0.
# Shewhart-LT: chart with limits constructed from the logarithms of the
#             observations (normal-theory limits for mu, transformed back to
#             the original scale) and applied to Xbar: exp(mu_0 -/+ L sigma_0 / sqrt(n))
#             (on Y: n exp(mu_0 -/+ L sigma_0 / sqrt(n))), also considered by
#             Huang et al. (2016). Its limits are centered at exp(mu_0), the
#             median of X, rather than at theta_0.
# In all charts, L is chosen so that ARL0 = ARL0_target when Y follows the
# lognormal (Fenton-Wilkinson) approximation LN(mu*, sigma*); for the EWMA-H
# chart, this ARL0 is computed with the Brook-Evans chain built from the
# approximation.
# As in Program LNA, the actual values are computed with the distribution of Y
# obtained by MCDY (Shewhart-H and Shewhart-LT) and with the EWMA-MCY chain
# (EWMA-H), and are validated by MCS with runs_mcs run lengths for each chart.
# Set validate = FALSE to skip the MCS.
# Output: actual ARL0 and share of false alarms below the lower limit
# (Table 7), and actual ARL1 for shifts in the mean with %xi_0 = 0.
# =========================================================
library(pracma)
library(Rcpp)
options(digits = 15)
t0 <- Sys.time()

# =========================================================
# INPUTS
# =========================================================
n_set     <- c(3, 5, 10)
sigma_set <- c(0.2, 0.5, 1.0)        # mu_0 = 0 (mu acts only as a scale parameter)
lambda    <- 0.25
ARL0_target <- 370.4
d         <- 500000                  # states for the distribution of Y (Program A)
use_fft   <- TRUE                    # same results as the direct recursion, much faster
d_EWMA    <- 2000                    # states of the EWMA chain for the actual values
d_cal     <- 1000                    # states of the EWMA chain used to calibrate L
eps_Ly    <- 1e-8
theta_set <- c(-20, -10, -5, -2, 2, 5, 10, 20)   # % mean shifts (xi_0 = 0) for ARL1
arl1_for  <- list(c(n = 5, sigma = 0.5), c(n = 5, sigma = 1.0))
validate  <- TRUE                    # MCS validation of the in-control values
runs_mcs  <- 1e6                     # MCS run lengths for each chart
seed      <- 2026

# =========================================================
# L_y FROM THE ORDER-STATISTICS BOUND (Eq. (3))
# P(Y > Ly) <= P{X_(n) + (n-1) X_(n-1) > Ly} = eps
# =========================================================
tail_T <- function(L, n, sigma, mu = 0){
  zs <- (log(L / n) - mu) / sigma
  a  <- pbinom(1, n, pnorm(zs, lower.tail = FALSE), lower.tail = FALSE)
  g  <- function(z){
    n * (n - 1) * pnorm(z)^(n - 2) * dnorm(z) *
      pnorm((log(L - (n - 1) * exp(mu + sigma * z)) - mu) / sigma,
            lower.tail = FALSE)
  }
  a + integrate(g, -Inf, zs, rel.tol = 1e-10, abs.tol = 1e-16)$value
}

Ly_bound <- function(n, sigma, mu = 0, eps = 1e-8){
  L0 <- uniroot(function(L) tail_T(L, n, sigma, 0) - eps,
                c(n * 1.0001, 1e7), tol = 1e-12)$root
  L0 * exp(mu)                       # mu acts only as a scale parameter
}

# =========================================================
# MARKOV CHAIN FOR Y (MCDY): f_Y = b P^n
# Exact first step from Y_0 = 0 (state E0), then n - 1 transitions with the
# midpoint kernel p_ij = F(S_j - Ebar_i) - F(S_{j-1} - Ebar_i) and row
# normalization. Since the rows of P are shifted copies of the same kernel,
# P is not stored (memory linear in d).
# use_fft = TRUE computes the same products b P^t by fast convolution, which
# is much faster for large d.
# =========================================================
cppFunction('
NumericVector MCA_core_cpp(NumericVector k, NumericVector Srow, NumericVector f0,
                           int d, int steps, int m){
  NumericVector f = clone(f0);
  for(int iter = 0; iter < steps; iter++){
    NumericVector g(d);
    for(int h = 0; h < m; h++){
      double kh = k[h];
      if(kh <= 0.0) continue;
      int i_max = d - h;
      for(int i = 0; i < i_max; i++) g[h + i] += kh * (f[i] / Srow[i]);
    }
    double sg = 0.0;
    for(int i = 0; i < d; i++){
      if(!R_finite(g[i]) || g[i] < 0.0) g[i] = 0.0;
      sg += g[i];
    }
    if(sg <= 0.0) stop("Numerical instability: sum(g)=0");
    for(int i = 0; i < d; i++) f[i] = g[i] / sg;
  }
  return f;
}')

MCA_LN <- function(d, n, mu, sigma, Ly, use_fft = FALSE){
  delta <- Ly / d
  edges <- (0:d) * delta
  mid   <- (edges[1:d] + edges[2:(d + 1)]) / 2
  # kernel: k_0 = F(delta/2), k_h = F((h + 1/2) delta) - F((h - 1/2) delta), h >= 1
  h <- 0:(d - 1)
  k <- plnorm((h + 0.5) * delta, meanlog = mu, sdlog = sigma) -
       plnorm(pmax((h - 0.5) * delta, 0), meanlog = mu, sdlog = sigma)
  k[!is.finite(k) | k < 0] <- 0
  k <- k / sum(k)
  # exact first step: Y_1 = X_1, from Y_0 = 0
  f0 <- diff(plnorm(edges, meanlog = mu, sdlog = sigma))
  f0[f0 < 0] <- 0
  f0 <- f0 / sum(f0)
  if(!use_fft){
    m <- max(which(k > .Machine$double.xmin))
    Srow <- cumsum(k)[pmin(d:1, m)]          # row sums before normalization
    Srow[Srow <= 0] <- 1
    f <- MCA_core_cpp(k = k, Srow = Srow, f0 = f0, d = d, steps = n - 1, m = m)
  } else {
    Srow <- cumsum(k)[d:1]
    Srow[Srow < 1e-12] <- 1
    N <- nextn(2 * d); K <- fft(c(k, rep(0, N - d)))
    f <- f0
    for(it in seq_len(n - 1)){
      g <- Re(fft(fft(c(f / Srow, rep(0, N - d))) * K, inverse = TRUE)) / N
      f <- g[1:d]; f[f < 0] <- 0; f <- f / sum(f)
    }
  }
  f[!is.finite(f) | f < 0] <- 0
  list(f = f / sum(f), mid = mid, edges = edges, delta = delta)
}

# =========================================================
# DISTRIBUTION FUNCTION OF Y ON THE INTERVAL MIDPOINTS (no interpolation)
# F_Y(y) = sum_i f_Y(Ebar_i) I(Ebar_i <= y),  P(Y < y) = sum_i f_Y(Ebar_i) I(Ebar_i < y)
# =========================================================
cdf_mid <- function(f, mid){
  C <- cumsum(f)
  function(y){
    i <- findInterval(y, mid)
    out <- numeric(length(y)); out[i > 0] <- C[i[i > 0]]
    if(!is.null(dim(y))) dim(out) <- dim(y)
    out
  }
}
below_mid <- function(f, mid, y){
  i <- findInterval(y, mid, left.open = TRUE)
  ifelse(i > 0, cumsum(f)[pmax(i, 1)], 0)
}

# Shewhart limits: weighted empirical quantiles at the midpoints (alpha/2 and 1 - alpha/2)
shewhart_limits <- function(f, mid, a2 = pnorm(-3)){
  C <- cumsum(f)
  c(LCL = mid[which(C >= a2)[1]], UCL = mid[which(C >= 1 - a2)[1]])
}
# signal probability P(Y < LCL) + P(Y > UCL)
signal_prob <- function(f, mid, LCL, UCL)
  below_mid(f, mid, LCL) + 1 - cdf_mid(f, mid)(UCL)

shift_params <- function(a, b, mu0, sigma0){
  th0 <- exp(mu0 + sigma0^2 / 2); xi0 <- th0 * sqrt(exp(sigma0^2) - 1)
  th1 <- th0 * (1 + a); xi1 <- xi0 * (1 + b)
  s2  <- log(1 + (xi1 / th1)^2)
  c(mu1 = log(th1) - s2 / 2, sigma1 = sqrt(s2))
}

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
# MCS OF THE RUN LENGTH (validation)
# =========================================================
cppFunction('
NumericVector shew_rl(double runs, int n, double mu, double sigma, double LCL, double UCL){
  double s1 = 0, s2 = 0, nL = 0;
  for(double i = 0; i < runs; i++){
    double rl = 0;
    while(true){
      double s = 0; for(int j = 0; j < n; j++) s += R::rlnorm(mu, sigma);
      rl += 1;
      if(s < LCL){ nL += 1; break; }
      if(s > UCL) break;
    }
    s1 += rl; s2 += rl * rl;
  }
  return NumericVector::create(s1, s2, nL);
}')
cppFunction('
NumericVector ewma_rl(double runs, int n, double mu, double sigma, double lambda,
                      double LCL, double UCL, double Z0){
  double s1 = 0, s2 = 0, nL = 0;
  for(double i = 0; i < runs; i++){
    double z = Z0, rl = 0;
    while(true){
      double y = 0; for(int j = 0; j < n; j++) y += R::rlnorm(mu, sigma);
      z = lambda * y + (1 - lambda) * z; rl += 1;
      if(z < LCL){ nL += 1; break; }
      if(z > UCL) break;
    }
    s1 += rl; s2 += rl * rl;
  }
  return NumericVector::create(s1, s2, nL);
}')
mcs_summ <- function(o){
  A <- o[1] / runs_mcs; sd <- sqrt((o[2] - runs_mcs * A^2) / (runs_mcs - 1))
  c(ARL = A, lo = A - 1.96 * sd / sqrt(runs_mcs), hi = A + 1.96 * sd / sqrt(runs_mcs),
    lower = o[3] / runs_mcs)
}
mcs_shew <- function(n, mu, s, lim)     mcs_summ(shew_rl(runs_mcs, n, mu, s, lim[1], lim[2]))
mcs_ewma <- function(n, mu, s, lim, Z0) mcs_summ(ewma_rl(runs_mcs, n, mu, s, lambda, lim[1], lim[2], Z0))

# =========================================================
# LIMITS OF THE H AND LT CHARTS FOR (n, sigma_0), CALIBRATED BY THE APPROXIMATION
# =========================================================
design <- function(n, s0){
  th0 <- exp(s0^2 / 2); xi0 <- th0 * sqrt(exp(s0^2) - 1); Z0 <- n * th0
  ss  <- sqrt(log((exp(s0^2) + n - 1) / n)); uu <- s0^2 / 2 + log(n) - ss^2 / 2   # Y ~ LN(uu, ss)
  Ffw <- function(y) plnorm(y, uu, ss)
  pS  <- function(L) Ffw(Z0 - L * sqrt(n) * xi0) + 1 - Ffw(Z0 + L * sqrt(n) * xi0)
  LS  <- uniroot(function(L) 1 / pS(L) - ARL0_target, c(1, 8), tol = 1e-10)$root
  sZ  <- sqrt(lambda / (2 - lambda)) * sqrt(n) * xi0
  LE  <- uniroot(function(L) arl_only(build_chain(Z0 - L * sZ, Z0 + L * sZ, d_cal, lambda, Ffw, Z0)) -
                   ARL0_target, c(1.5, 6), tol = 1e-8)$root
  # Shewhart-LT: limits n exp(-/+ L sigma_0 / sqrt(n)) for Y (mu_0 = 0)
  pT  <- function(L) Ffw(n * exp(-L * s0 / sqrt(n))) + 1 - Ffw(n * exp(L * s0 / sqrt(n)))
  LT  <- uniroot(function(L) 1 / pT(L) - ARL0_target, c(1, 10), tol = 1e-10)$root
  list(Z0 = Z0, LS = LS, S = Z0 + c(-1, 1) * LS * sqrt(n) * xi0, LE = LE, E = Z0 + c(-1, 1) * LE * sZ,
       LT = LT, T = n * exp(c(-1, 1) * LT * s0 / sqrt(n)))
}

# actual ARL (MCDY / EWMA-MCY chain) and share of signals below the lower limit
actual <- function(r, ds){
  F <- cdf_mid(r$f, r$mid)
  pL <- below_mid(r$f, r$mid, ds$S[1]); pU <- 1 - F(ds$S[2])
  ch <- build_chain(ds$E[1], ds$E[2], d_EWMA, lambda, F, ds$Z0)
  N1 <- solve(diag(d_EWMA) - ch$B, cbind(rep(1, d_EWMA), ch$PL, ch$PU))
  tL <- below_mid(r$f, r$mid, ds$T[1]); tU <- 1 - F(ds$T[2])
  c(S_ARL = 1 / (pL + pU), S_lower = pL / (pL + pU),
    T_ARL = 1 / (tL + tU), T_lower = tL / (tL + tU),
    E_ARL = sum(ch$v * N1[, 1]), E_lower = sum(ch$v * N1[, 2]) / sum(ch$v * (N1[, 2] + N1[, 3])))
}

# =========================================================
# 1. ACTUAL IN-CONTROL PERFORMANCE (Table 7)
# =========================================================
set.seed(seed)
tab0 <- NULL; des <- list()
for(s0 in sigma_set) for(n in n_set){
  ds <- design(n, s0); des[[paste(n, s0)]] <- ds
  a0 <- actual(MCA_LN(d, n, 0, s0, Ly_bound(n, s0, 0, eps_Ly), use_fft), ds)
  row <- data.frame(sigma0 = s0, n = n, LS = ds$LS, S_ARL0 = a0[["S_ARL"]], S_lower = 100 * a0[["S_lower"]],
                    LE = ds$LE, E_ARL0 = a0[["E_ARL"]], E_lower = 100 * a0[["E_lower"]],
                    LT = ds$LT, T_ARL0 = a0[["T_ARL"]], T_lower = 100 * a0[["T_lower"]])
  cat(sprintf("sigma0 = %.1f  n = %2d | Shewhart-H: L = %.4f ARL0 = %.2f lower = %.1f%% | EWMA-H: L = %.4f ARL0 = %.2f lower = %.1f%% | Shewhart-LT: L = %.4f ARL0 = %.2f lower = %.1f%%\n",
              s0, n, ds$LS, a0[["S_ARL"]], 100 * a0[["S_lower"]], ds$LE, a0[["E_ARL"]], 100 * a0[["E_lower"]],
              ds$LT, a0[["T_ARL"]], 100 * a0[["T_lower"]]))
  if(validate){
    rS <- mcs_shew(n, 0, s0, ds$S); rE <- mcs_ewma(n, 0, s0, ds$E, ds$Z0); rT <- mcs_shew(n, 0, s0, ds$T)
    row <- cbind(row, S_MCS = rS[["ARL"]], S_lo = rS[["lo"]], S_hi = rS[["hi"]],
                 E_MCS = rE[["ARL"]], E_lo = rE[["lo"]], E_hi = rE[["hi"]],
                 T_MCS = rT[["ARL"]], T_lo = rT[["lo"]], T_hi = rT[["hi"]])
    cat(sprintf("        MCS: Shewhart-H ARL0 = %.2f [%.2f, %.2f] | EWMA-H ARL0 = %.2f [%.2f, %.2f] | Shewhart-LT ARL0 = %.2f [%.2f, %.2f]\n",
                rS[1], rS[2], rS[3], rE[1], rE[2], rE[3], rT[1], rT[2], rT[3]))
  }
  tab0 <- rbind(tab0, row)
}

# =========================================================
# 2. ACTUAL ARL1 FOR SHIFTS IN THE MEAN WITH %xi_0 = 0
# =========================================================
tab1 <- NULL
for(cs in arl1_for){
  n <- cs[["n"]]; s0 <- cs[["sigma"]]; ds <- des[[paste(n, s0)]]
  for(a in theta_set){
    p  <- shift_params(a / 100, 0, 0, s0)
    a1 <- actual(MCA_LN(d, n, p["mu1"], p["sigma1"], Ly_bound(n, p["sigma1"], p["mu1"], eps_Ly), use_fft), ds)
    tab1 <- rbind(tab1, data.frame(sigma0 = s0, n = n, theta = a, S_ARL1 = a1[["S_ARL"]], E_ARL1 = a1[["E_ARL"]],
                                   T_ARL1 = a1[["T_ARL"]]))
    cat(sprintf("sigma0 = %.1f  n = %2d  theta = %+3d%% | Shewhart-H ARL1 = %.2f | EWMA-H ARL1 = %.2f | Shewhart-LT ARL1 = %.2f\n",
                s0, n, a, a1[["S_ARL"]], a1[["E_ARL"]], a1[["T_ARL"]]))
  }
}

cat("\nACTUAL IN-CONTROL PERFORMANCE OF THE H AND LT CHARTS\n"); print(round(tab0, 2), row.names = FALSE)
cat("\nACTUAL ARL1 OF THE H AND LT CHARTS\n");                  print(round(tab1, 2), row.names = FALSE)
write.csv(tab0, "HU_ARL0.csv", row.names = FALSE)
write.csv(tab1, "HU_ARL1.csv", row.names = FALSE)
cat("\ntime (min):", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "\n")
