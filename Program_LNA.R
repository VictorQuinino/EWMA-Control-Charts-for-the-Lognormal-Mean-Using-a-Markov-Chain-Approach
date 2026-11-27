# =========================================================
# PROGRAM LNA: COMPARISON WITH THE LOGNORMAL APPROXIMATION OF Y (Subsection 5.4)
# Self-contained.
#
# The comparison charts replace the distribution of Y by the Fenton-Wilkinson
# approximation Y ~ LN(mu*, sigma*) (same mean and variance), keeping the
# design criteria of the proposed charts:
#   Shewhart-LNA: limits = alpha/2 and 1 - alpha/2 quantiles of LN(mu*, sigma*);
#   EWMA-LNA    : limits from ARL0 = ARL0_target and pL = pU (as in Program AZ),
#                 with the chain of Z built from LN(mu*, sigma*).
# Nominal values are computed under the approximation; actual values under the
# distribution of Y obtained by MCDY (as in Program A), validated by MCS
# (Program MC, 10^6 runs).
#
# Output: actual ARL0 and share of false alarms below the lower limit
# (Table 7), and nominal and actual ARL1 (Table 8 and Table S12).
# =========================================================
library(pracma)
library(Rcpp)
options(digits = 15)
t0 <- Sys.time()

# =========================================================
# INPUTS
# =========================================================
sigma_0 <- 0.5                     # mu_0 = 0 (mu acts only as a scale parameter)
n       <- 5
lambda  <- 0.25
ARL0_target <- 370.4
d       <- 500000                  # states for the in-control Y (Program A)
d1      <- 500000                  # states for the out-of-control Y
use_fft <- TRUE                    # same results as the direct recursion, much faster
d_EWMA  <- 2000
eps_Ly  <- 1e-8
theta_set <- c(-20, -10, -5, -2, 2, 5, 10, 20)   # % shifts in the mean of X
xi_set    <- c(0, 10, 20)                        # % shifts in the SD of X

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
# solved by Newton's method with a finite-difference Jacobian. Since F_Y is a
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
    J <- cbind(EqFun(x + c(h, 0)) - Fx, EqFun(x + c(0, h)) - Fx) / h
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

Z0 <- n * exp(sigma_0^2 / 2)
arl_ewma <- function(LCL, UCL, cdf) arl_only(build_chain(LCL, UCL, d_EWMA, lambda, cdf, Z0))

# =========================================================
# 1. DISTRIBUTION OF Y (MCDY) AND FENTON-WILKINSON APPROXIMATION
# =========================================================
r0 <- MCA_LN(d, n, 0, sigma_0, Ly_bound(n, sigma_0, 0, eps_Ly), use_fft)
F0 <- cdf_mid(r0$f, r0$mid)
ss <- sqrt(log((exp(sigma_0^2) + n - 1) / n))              # sigma*
uu <- sigma_0^2 / 2 + log(n) - ss^2 / 2                     # mu*
Ffw <- function(y) plnorm(y, uu, ss)
cat("mu* =", uu, "  sigma* =", ss, "\n")

# =========================================================
# 2. SHEWHART-LNA
# =========================================================
pS <- pnorm(-3)
LS <- qlnorm(pS, uu, ss); US <- qlnorm(1 - pS, uu, ss)
thS <- c(pL = below_mid(r0$f, r0$mid, LS), pU = 1 - F0(US))
cat(sprintf("Shewhart-LNA: LCL = %.6f UCL = %.6f | actual ARL0 = %.2f, lower share = %.1f%%\n",
            LS, US, 1 / sum(thS), 100 * thS["pL"] / sum(thS)))

# =========================================================
# 3. EWMA-LNA (design as in Program AZ, with the approximation)
# =========================================================
sdZ <- sqrt(lambda / (2 - lambda)) * sqrt(n * exp(sigma_0^2) * (exp(sigma_0^2) - 1))
EqFun <- function(par, H = d_EWMA){
  ch   <- build_chain(par[1], par[2], H, lambda, Ffw, Z0)
  ARL0 <- sum(ch$v * solve(diag(H) - ch$B, rep(1, H)))
  pp   <- qs_signal(ch)
  unname(c(ARL0 / ARL0_target - 1, (pp["pL"] - pp["pU"]) / (pp["pL"] + pp["pU"])))
}
# stage 1 (coarse chain, H = 300): nested root finding, robust to the starting values
H1 <- 300
lcl_given_ucl <- function(U) uniroot(function(L) EqFun(c(L, U), H1)[1],
                                     c(Z0 - 6 * sdZ, Z0 - 0.5 * sdZ), tol = 1e-10)$root
U_min <- uniroot(function(U) EqFun(c(Z0 - 6 * sdZ, U), H1)[1],   # smallest admissible UCL
                 c(Z0 + 0.5 * sdZ, Z0 + 6 * sdZ), tol = 1e-10)$root
U1 <- uniroot(function(U) EqFun(c(lcl_given_ucl(U), U), H1)[2],
              c(U_min + 1e-6, Z0 + 6 * sdZ), tol = 1e-10)$root
L1 <- lcl_given_ucl(U1)
# stage 2 (d_EWMA states), starting from the stage-1 solution
lz <- ewma_limits(Ffw, Z0, lambda, d_EWMA, start = c(L1, U1), ARL0_target = ARL0_target, tol = 1e-10)
LZ <- lz[1]; UZ <- lz[2]
chT <- build_chain(LZ, UZ, d_EWMA, lambda, F0, Z0)
ppT <- qs_signal(chT)
cat(sprintf("EWMA-LNA: LCL = %.6f UCL = %.6f | nominal ARL0 = %.2f, actual ARL0 = %.2f, lower share = %.1f%%\n",
            LZ, UZ, arl_ewma(LZ, UZ, Ffw), arl_ewma(LZ, UZ, F0), 100 * ppT["pL"] / sum(ppT)))

# =========================================================
# 4. NOMINAL AND ACTUAL ARL1
# =========================================================
out <- NULL
for(a in theta_set) for(b in xi_set){
  p  <- shift_params(a / 100, b / 100, 0, sigma_0)
  r1 <- MCA_LN(d1, n, p["mu1"], p["sigma1"], Ly_bound(n, p["sigma1"], p["mu1"], eps_Ly), use_fft)
  F1 <- cdf_mid(r1$f, r1$mid)
  # approximation under the shift: same moment matching with (mu1, sigma1)
  s1 <- sqrt(log((exp(p["sigma1"]^2) + n - 1) / n)); u1 <- p["mu1"] + p["sigma1"]^2 / 2 + log(n) - s1^2 / 2
  F1fw <- function(y) plnorm(y, u1, s1)
  out <- rbind(out, data.frame(theta = a, xi = b,
    S_nominal = 1 / (F1fw(LS) + 1 - F1fw(US)), S_actual = 1 / signal_prob(r1$f, r1$mid, LS, US),
    E_nominal = arl_ewma(LZ, UZ, F1fw),         E_actual = arl_ewma(LZ, UZ, F1)))
  cat(sprintf("theta = %+3d%%  xi = %2d%%  done\n", a, b))
}
cat("\nNOMINAL AND ACTUAL ARL1 OF THE CHARTS BASED ON THE LOGNORMAL APPROXIMATION\n")
print(round(out, 2), row.names = FALSE)
write.csv(out, sprintf("LNA_comparison_s%.1f_n%d.csv", sigma_0, n), row.names = FALSE)
cat("\ntime (min):", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "\n")
