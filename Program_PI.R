# =========================================================
# PROGRAM PI: EFFECT OF ESTIMATING mu_0 AND sigma_0 FROM PHASE I DATA
# (Subsection 6.2). Self-contained.
#
# For each Phase I size m_I (subgroups of size n) and each of R Phase I
# samples:
#   1. mu_0 and sigma_0 are estimated by maximum likelihood (mean and
#      standard deviation, divisor N, of the logarithms of the N = m_I * n
#      observations);
#   2. the MCDY limits (as in Program A) and the EWMA-MCY limits (as in
#      Program AZ) are computed with the estimates;
#   3. the conditional ARL of these limits is computed under the true
#      in-control parameters (CARL0) and under selected out-of-control
#      parameters (CARL1).
#
# Since X ~ LN(mu, sigma) implies X exp(-mu) ~ LN(0, sigma), the limits for
# (mu_hat, sigma_hat) are exp(mu_hat) times those for (0, sigma_hat). Under
# a process LN(mu_1, sigma_1), the conditional ARL therefore depends only on
# (mu_hat - mu_1, sigma_hat). The limits are computed on a grid of sigma and
# interpolated; the EWMA-MCY conditional ARLs are computed on a grid of
# (mu_hat - mu_0, sigma) and interpolated (cubic, log scale).
#
# The ML estimates are generated from their exact joint distribution:
# mu_hat ~ N(mu_0, sigma_0^2 / N) and N sigma_hat^2 / sigma_0^2 ~ chi2(N - 1),
# independent, which is equivalent to generating the N observations.
# =========================================================
library(pracma)
library(Rcpp)
options(digits = 15)
t0 <- Sys.time()

# =========================================================
# INPUTS
# =========================================================
mu_0    <- 8.0                     # in-control parameters (application)
sigma_0 <- 0.25
n       <- 5
lambda  <- 0.25
ARL0_target <- 370.4
d       <- 500000                  # states for the distribution of Y (Program A)
use_fft <- TRUE                    # same results as the direct recursion, much faster
d_EWMA  <- 1000                    # states for the EWMA chain (Program AZ)
eps_Ly  <- 1e-8
m_set   <- c(20, 50, 100, 200, 300, 500, 1000, 2000, 5000)   # Phase I sizes
R       <- 10000                   # Phase I samples for each m_I
seed    <- 20261114

# out-of-control processes: % shifts in the mean (theta) and SD (xi) of X,
# and the shift of the application (mu_1 = 7.8, sigma_1 = 0.25)
shift_params <- function(a, b, mu0, sigma0){
  th0 <- exp(mu0 + sigma0^2 / 2)
  xi0 <- th0 * sqrt(exp(sigma0^2) - 1)
  th1 <- th0 * (1 + a); xi1 <- xi0 * (1 + b)
  s2  <- log(1 + (xi1 / th1)^2)
  c(mu1 = log(th1) - s2 / 2, sigma1 = sqrt(s2))
}
scen <- list("in-control"  = c(mu1 = mu_0, sigma1 = sigma_0),
             "-10% (xi 0)" = shift_params(-0.10, 0, mu_0, sigma_0),
             "+10% (xi 0)" = shift_params( 0.10, 0, mu_0, sigma_0),
             "application" = c(mu1 = 7.8, sigma1 = 0.25))

# grids: sigma (relative to sigma_0) and a = mu_hat - mu_0 (about 6 SE for the smallest m_I)
s_grid <- sigma_0 * seq(0.60, 1.40, by = 0.02)
a_max  <- 6 * sigma_0 / sqrt(min(m_set) * n)
a_grid <- seq(-a_max, a_max, length.out = 29)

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

dist_Y <- function(sigma) MCA_LN(d, n, 0, sigma, Ly_bound(n, sigma, 0, eps_Ly), use_fft)   # LN(0, sigma)
cdf_of <- function(res) cdf_mid(res$f, res$mid)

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

arl_chain <- function(LCL, UCL, cdf, Z0) arl_only(build_chain(LCL, UCL, d_EWMA, lambda, cdf, Z0))

# =========================================================
# 1. LIMITS FOR (0, sigma) ON THE SIGMA GRID
# =========================================================
lim_grid <- matrix(NA, length(s_grid), 5,
                   dimnames = list(NULL, c("LCLy", "UCLy", "LCLz", "UCLz", "Z0")))
j0 <- which.min(abs(s_grid - sigma_0))
ord <- c(j0:length(s_grid), (j0 - 1):1)          # start at sigma_0 and move outwards
for(j in ord){
  s   <- s_grid[j]
  res <- dist_Y(s); cdf <- cdf_of(res)
  lim <- shewhart_limits(res$f, res$mid); LCLy <- lim[1]; UCLy <- lim[2]
  Z0  <- n * exp(s^2 / 2)
  if(j == j0){
    sdZ <- sqrt(lambda / (2 - lambda)) * sqrt(sum((res$mid - sum(res$mid * res$f))^2 * res$f))
    start <- c(Z0 - 3 * sdZ, Z0 + 3 * sdZ)      # as in Program AZ
  } else {
    jn <- if(j > j0) j - 1 else j + 1           # neighbouring solution
    start <- lim_grid[jn, c("LCLz", "UCLz")] * Z0 / lim_grid[jn, "Z0"]
  }
  lz <- ewma_limits(cdf, Z0, lambda, d_EWMA, start, ARL0_target, trace = FALSE)
  lim_grid[j, ] <- c(LCLy, UCLy, lz, Z0)
  cat(sprintf("sigma = %.4f  LCLy = %.6f  UCLy = %.6f  LCLz = %.6f  UCLz = %.6f\n",
              s, LCLy, UCLy, lz[1], lz[2]))
}
spl_lim <- lapply(1:5, function(k) splinefun(log(s_grid), log(lim_grid[, k]), method = "natural"))
lim_at  <- function(k, s) exp(spl_lim[[k]](log(s)))   # limits (and Z0) for (0, s)

# cubic (4-point Lagrange) interpolation along the sigma grid, vectorised
interp_s <- function(M, s){
  x <- log(s_grid); J <- length(x)
  i <- pmin(pmax(findInterval(log(s), x) - 1, 1), J - 3)
  out <- 0
  for(r in 0:3){
    w <- 1
    for(q in 0:3) if(q != r) w <- w * (log(s) - x[i + q]) / (x[i + r] - x[i + q])
    out <- out + w * M[cbind(seq_along(s), i + r)]
  }
  out
}

# =========================================================
# 2. CONDITIONAL ARL UNDER EACH PROCESS
# =========================================================
carl_fun <- list()
for(nm in names(scen)){
  h1 <- unname(scen[[nm]]["mu1"]) - mu_0
  s1 <- unname(scen[[nm]]["sigma1"])
  r1 <- dist_Y(s1); F1 <- cdf_of(r1)           # Y for LN(0, sigma_1)
  # MCDY: closed form
  shew <- local({r1 <- r1; h1 <- h1; function(a, s){
    e <- exp(a - h1); 1 / signal_prob(r1$f, r1$mid, e * lim_at(1, s), e * lim_at(2, s))}})
  # EWMA-MCY: grid in (a, sigma), interpolation of log CARL
  logC <- matrix(NA, length(a_grid), length(s_grid))
  for(j in seq_along(s_grid)) for(i in seq_along(a_grid)){
    e <- exp(a_grid[i] - h1)
    logC[i, j] <- log(arl_chain(e * lim_grid[j, "LCLz"], e * lim_grid[j, "UCLz"],
                                F1, e * lim_grid[j, "Z0"]))
  }
  spl_a <- lapply(seq_along(s_grid), function(j) splinefun(a_grid, logC[, j], method = "natural"))
  ewma <- local({spl_a <- spl_a; function(a, s){
    a <- pmin(pmax(a, min(a_grid)), max(a_grid))
    s <- pmin(pmax(s, min(s_grid)), max(s_grid))
    M <- sapply(spl_a, function(f) f(a)); if(is.null(dim(M))) M <- matrix(M, nrow = 1)
    exp(interp_s(M, s))}})
  carl_fun[[nm]] <- list(shew = shew, ewma = ewma)
  cat("grid of conditional ARLs:", nm, "\n")
}

# =========================================================
# 3. MONTE CARLO OVER PHASE I SAMPLES
# =========================================================
set.seed(seed)
summ <- function(x) c(mean(x), sd(x), quantile(x, c(0.10, 0.50, 0.90), names = FALSE))
out <- NULL
for(m in m_set){
  N <- m * n
  mu_hat  <- rnorm(R, mu_0, sigma_0 / sqrt(N))
  sig_hat <- sigma_0 * sqrt(rchisq(R, N - 1) / N)       # ML estimator (divisor N)
  if(any(sig_hat < min(s_grid) | sig_hat > max(s_grid) | abs(mu_hat - mu_0) > a_max))
    cat("warning: estimates outside the grid for m_I =", m, "\n")
  a <- mu_hat - mu_0
  for(nm in names(scen)){
    cS <- carl_fun[[nm]]$shew(a, sig_hat); cE <- carl_fun[[nm]]$ewma(a, sig_hat)
    out <- rbind(out, data.frame(process = nm, m_I = m,
      t(setNames(summ(cS), paste0("S_", c("mean", "sd", "P10", "P50", "P90")))),
      t(setNames(summ(cE), paste0("E_", c("mean", "sd", "P10", "P50", "P90"))))))
  }
  cat("m_I =", m, "done\n")
}
for(nm in names(scen)){                                   # known parameters
  cS <- carl_fun[[nm]]$shew(0, sigma_0); cE <- carl_fun[[nm]]$ewma(0, sigma_0)
  out <- rbind(out, data.frame(process = nm, m_I = Inf,
    S_mean = cS, S_sd = 0, S_P10 = cS, S_P50 = cS, S_P90 = cS,
    E_mean = cE, E_sd = 0, E_P10 = cE, E_P50 = cE, E_P90 = cE))
}

# =========================================================
# OUTPUT (S: MCDY, E: EWMA-MCY; mean = AARL, sd = SDARL)
# =========================================================
for(nm in names(scen)){
  cat("\nCONDITIONAL ARL OVER PHASE I SAMPLES -", nm, "\n")
  print(round(out[out$process == nm, -1], 2), row.names = FALSE)
}
write.csv(out, "PhaseI_results.csv", row.names = FALSE)
cat("\ntime (min):", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "\n")
