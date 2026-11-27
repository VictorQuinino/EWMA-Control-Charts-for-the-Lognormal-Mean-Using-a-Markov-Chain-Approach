# =========================================================
# PROGRAM A: DISTRIBUTION OF Y BY THE MARKOV CHAIN (MCDY), SHEWHART LIMITS,
# ARL0/ARL1, SDRL AND MRL (Section 3, Table 1)
# The limits are the weighted empirical quantiles at the interval midpoints.
# Saves MCA_LN_results.RData for Programs B, AZ, CZ, EQL_A and EQL_Z.
# =========================================================
library(pracma)
library(writexl)
library(Rcpp)
library(rstudioapi)
clear()
tic()
setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
cat(getwd(), "\n")
options(digits = 15)

# =========================================================
# INPUTS
# =========================================================
d       <- 500000      # number of intervals (Table 1)
n       <- 5
eps_Ly  <- 1e-8
use_fft <- FALSE       # TRUE: same results, much faster for large d

# ---------- IN-CONTROL ----------
mu_0    <- 0
sigma_0 <- 0.2

# ---------- OUT-OF-CONTROL ----------
# example of Subsection 3.3: increases of about 3.02% in the mean
# and 46.72% in the standard deviation of X
mu_1    <- 0.01
sigma_1 <- 0.282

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
# IN-CONTROL DISTRIBUTION AND LIMITS
# =========================================================
Ly_0 <- Ly_bound(n, sigma_0, mu_0, eps_Ly)
Ly_1 <- Ly_bound(n, sigma_1, mu_1, eps_Ly)

cat("Computando distribuicao IC...\n")
res0 <- MCA_LN(d, n, mu_0, sigma_0, Ly_0, use_fft)
fY0  <- res0$f; mid0 <- res0$mid; edges0 <- res0$edges

lim  <- shewhart_limits(fY0, mid0)
LCLy <- unname(lim["LCL"])
UCLy <- unname(lim["UCL"])

p0   <- signal_prob(fY0, mid0, LCLy, UCLy)
ARL0 <- 1 / p0

# =========================================================
# OUT-OF-CONTROL DISTRIBUTION AND ARL1
# =========================================================
cat("Computando distribuicao OOC...\n")
res1 <- MCA_LN(d, n, mu_1, sigma_1, Ly_1, use_fft)
fY1  <- res1$f; mid1 <- res1$mid; edges1 <- res1$edges

p1   <- signal_prob(fY1, mid1, LCLy, UCLy)
ARL1 <- 1 / p1

# =========================================================
# SDRL AND MEDIAN RUN LENGTH (geometric run length)
# =========================================================
SDRL <- function(p) sqrt(1 - p) / p
MRL  <- function(p) ceiling(log(0.5) / log(1 - p))

# =========================================================
# OUTPUT
# =========================================================
cat("\n====================================\n")
cat("d =", d, "  n =", n, "\n")
cat("Ly_0 =", Ly_0, "  Ly_1 =", Ly_1, "\n\n")
cat("LCL Xbar =", LCLy / n, "  UCL Xbar =", UCLy / n, "\n")
cat("LCL Y =", LCLy, "  UCL Y =", UCLy, "\n\n")
cat("ARL0 =", ARL0, "  SDRL0 =", SDRL(p0), "  MRL0 =", MRL(p0), "\n")
cat("ARL1 =", ARL1, "  SDRL1 =", SDRL(p1), "  MRL1 =", MRL(p1), "\n")
cat("====================================\n\n")

# =========================================================
# SAVE
# =========================================================
save(d, n, mu_0, sigma_0, mu_1, sigma_1, Ly_0, Ly_1, LCLy, UCLy,
     fY0, mid0, edges0, fY1, mid1, edges1,
     file = "MCA_LN_results.RData")

writexl::write_xlsx(data.frame(fY0 = fY0, mid0 = mid0, fY1 = fY1, mid1 = mid1), "Dados.xlsx")

toc()
