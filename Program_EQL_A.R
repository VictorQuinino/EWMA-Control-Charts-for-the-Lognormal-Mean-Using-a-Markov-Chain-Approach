# =========================================================
# PROGRAM EQL_A: ARL1, SDRL1, MRL1 AND EQL FOR THE SHEWHART (MCDY) CHART
# Mean shifts %theta in [-20%, 20%] (step 1%), SD shifts %xi in {0,2,5,10,20}%
# EQL = (1/K) sum_k delta_k^2 * mean_j ARL1(theta_k, xi_j), delta_k = %theta_k/100
# First run Program A to obtain the control limits LCLy and UCLy.
# =========================================================
library(Rcpp)
library(rstudioapi)
setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
options(digits = 15)
t0 <- Sys.time()

# ---------- INPUTS ----------
d       <- 500000        # states for the out-of-control distributions (as in Program A)
n       <- 5
eps_Ly  <- 1e-8
use_fft <- TRUE          # same results as the direct recursion, much faster
mu_0    <- 0
sigma_0 <- 0.2
a_grid <- setdiff(round(seq(-0.20, 0.20, by = 0.01), 2), 0)   # K = 40 mean shifts
b_grid <- c(0, 0.02, 0.05, 0.10, 0.20)                         # J = 5 SD shifts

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

# =========================================================
# (mu1, sigma1) FROM RELATIVE SHIFTS IN THE MEAN (a) AND SD (b) OF X
# =========================================================
shift_params <- function(a, b, mu0, sigma0){
  th0 <- exp(mu0 + sigma0^2 / 2)
  xi0 <- th0 * sqrt(exp(sigma0^2) - 1)
  th1 <- th0 * (1 + a); xi1 <- xi0 * (1 + b)
  s2  <- log(1 + (xi1 / th1)^2)
  c(mu1 = log(th1) - s2 / 2, sigma1 = sqrt(s2))
}

SDRL <- function(p) sqrt(1 - p) / p
MRL  <- function(p) ceiling(log(0.5) / log(1 - p))

# =========================================================
# IN-CONTROL LIMITS (Program A)
# =========================================================
lim  <- new.env(); load("MCA_LN_results.RData", envir = lim)
LCLy <- lim$LCLy
UCLy <- lim$UCLy
if(lim$n != n || lim$mu_0 != mu_0 || lim$sigma_0 != sigma_0)
  stop("Program A was run with different in-control parameters")
cat("LCL_Y =", LCLy, "  UCL_Y =", UCLy, "\n")

# =========================================================
# OUT-OF-CONTROL ARL, SDRL, MRL OVER THE GRID
# =========================================================
out <- data.frame()
for(a in a_grid){
  for(b in b_grid){
    p   <- shift_params(a, b, mu_0, sigma_0)
    r1  <- MCA_LN(d, n, p["mu1"], p["sigma1"],
                  Ly_bound(n, p["sigma1"], p["mu1"], eps_Ly), use_fft)
    p1  <- signal_prob(r1$f, r1$mid, LCLy, UCLy)
    out <- rbind(out, data.frame(theta = 100 * a, xi = 100 * b,
                                 h1 = unname(p["mu1"] - mu_0),
                                 h2 = unname(p["sigma1"] / sigma_0),
                                 ARL1 = 1 / p1, SDRL1 = SDRL(p1), MRL1 = MRL(p1)))
  }
  cat(sprintf("theta = %+5.1f%%  concluido\n", 100 * a))
}

# =========================================================
# EQL: average over SD shifts, then weighted mean over mean shifts
# =========================================================
ARLbar <- aggregate(ARL1 ~ theta, data = out, FUN = mean)
ARLbar$delta <- ARLbar$theta / 100
ARLbar$w     <- ARLbar$delta^2 * ARLbar$ARL1

EQL_neg <- mean(ARLbar$w[ARLbar$theta < 0])
EQL_pos <- mean(ARLbar$w[ARLbar$theta > 0])
EQL_tot <- mean(ARLbar$w)
ARL0    <- 1 / signal_prob(lim$fY0, lim$mid0, LCLy, UCLy)
n_bias  <- sum(out$ARL1 > ARL0)                  # shifts with ARL1 > ARL0 (Tables 6 and 9)

cat("\n====================================\n")
cat("Shewhart (MCDY): EQL negativos =", round(EQL_neg, 4),
    "  positivos =", round(EQL_pos, 4), "  total =", round(EQL_tot, 4), "\n")
cat("shifts with ARL1 > ARL0 =", n_bias, "of", nrow(out), "\n")
cat("tempo (s):", round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1), "\n")
cat("====================================\n")

write.csv(out,    "EQL_A_grid.csv",   row.names = FALSE)
write.csv(ARLbar, "EQL_A_ARLbar.csv", row.names = FALSE)
