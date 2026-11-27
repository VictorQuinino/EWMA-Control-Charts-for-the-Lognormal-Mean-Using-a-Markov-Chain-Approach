# =========================================================
# PROGRAM CP: APPLICATION OF SUBSECTION 6.1 - MONITORING (Table 10, Figures 6
# and 7) AND POST-SIGNAL DIAGNOSIS BY THE CHANGE-POINT ESTIMATOR
# Part 1: for the data of Table 10, computes Y, the EWMA statistic Z and the
# decisions of the MCDY and EWMA-MCY charts, with the limits obtained with
# Programs A and AZ for mu_0 = 8.0, sigma_0 = 0.25, n = 5 and lambda = 0.25, and
# draws Figures 6 and 7 (files Xbar.pdf and EWMAbar.pdf).
# Part 2: post-signal diagnosis.
# Maximum likelihood change-point estimator for simultaneous changes in the
# mean and the variance of l = ln X (Pignatiello and Samuel, 2001; Lee and
# Park, 2007). For a signal at subgroup t:
#   G(tau) = sum (l - mu_0)^2 / sigma_0^2 - N_tau - N_tau ln(s2_tau / sigma_0^2),
# where the sum and the ML variance s2_tau use the N_tau = n (t - tau)
# observations of subgroups tau + 1, ..., t, and tau_hat = argmax G(tau),
# tau in {0, ..., t - 1}. For subgroups tau_hat + 1, ..., t, mu_hat and sigma_hat
# are the mean and the standard deviation of the logarithms, with 95%
# confidence intervals from the t and chi-square distributions.
# Self-contained (data of Table 10).
# =========================================================
options(digits = 15)

# =========================================================
# INPUTS
# =========================================================
mu_0    <- 8.0
sigma_0 <- 0.25
conf    <- 0.95
lambda  <- 0.25
LCL_Y   <- 10888.26        # MCDY limits (Program A)
UCL_Y   <- 21478.14
LCL_Z   <- 13602.18        # EWMA-MCY limits (Program AZ)
UCL_Z   <- 17443.26

# data of Table 10 (30 subgroups of size n = 5)
X <- rbind(
  c(3426.11, 2967.85, 2342.67, 2885.32, 2531.00),
  c(2966.42, 2430.22, 1781.20, 4078.09, 2221.31),
  c(2505.97, 2813.76, 4064.38, 3157.22, 2667.56),
  c(2650.18, 3740.04, 4082.02, 4667.20, 2858.84),
  c(2559.23, 2137.94, 2453.04, 3471.76, 2880.20),
  c(1985.89, 2000.32, 2668.90, 3243.01, 4188.21),
  c(2957.52, 2987.03, 3408.03, 2891.90, 2348.60),
  c(3911.31, 3615.23, 3976.67, 2753.35, 2981.99),
  c(2583.31, 3050.86, 4281.91, 4230.80, 2282.33),
  c(2698.48, 3150.12, 2622.33, 2312.56, 4592.00),
  c(2411.80, 2206.58, 3233.21, 2549.74, 2554.00),
  c(2519.05, 3703.22, 3075.92, 2308.32, 2673.85),
  c(3946.55, 2963.04, 2186.46, 3082.85, 2902.72),
  c(3340.21, 3904.02, 3108.83, 2781.68, 3754.20),
  c(2669.44, 3508.14, 2587.34, 3694.60, 3758.45),
  c(3086.60, 3206.83, 1634.90, 3387.92, 2260.13),
  c(2849.71, 2559.32, 2625.12, 4744.16, 2842.96),
  c(2036.24, 2793.27, 2215.48, 3436.08, 3106.73),
  c(2295.62, 2787.60, 2721.22, 3104.94, 4018.33),
  c(3251.99, 3656.20, 2145.65, 3037.99, 2831.23),
  c(1704.77, 2950.00, 2115.54, 2374.94, 3464.78),
  c(2314.29, 2243.75, 3598.83, 1888.34, 2948.22),
  c(3596.06, 2664.01, 2756.24, 2017.33, 3059.72),
  c(2311.72, 2964.59, 1749.58, 3394.77, 1964.36),
  c(1664.03, 1619.47, 3781.39, 1952.37, 2765.24),
  c(2784.53, 2441.90, 3678.74, 2850.82, 2087.11),
  c(3619.16, 2416.75, 2646.39, 3010.46, 1801.09),
  c(3347.37, 1715.95, 3549.99, 2299.84, 2700.71),
  c(2924.16, 2796.01, 2570.13, 2502.00, 2676.18),
  c(1976.08, 2075.34, 1744.82, 2749.23, 1979.01))
n <- ncol(X)

# =========================================================
# PART 1: MONITORING (Table 10, Figures 6 and 7)
# =========================================================
Y  <- rowSums(X)
Z0 <- n * exp(mu_0 + sigma_0^2 / 2)                 # in-control mean of Y
Z  <- as.numeric(stats::filter(lambda * Y, 1 - lambda, method = "recursive", init = Z0))
decY <- ifelse(Y < LCL_Y | Y > UCL_Y, "Out-of-control", "In-control")
decZ <- ifelse(Z < LCL_Z | Z > UCL_Z, "Out-of-control", "In-control")
tab10 <- data.frame(Sample = seq_len(nrow(X)), round(X, 2), Y = round(Y, 2), Decision_Y = decY,
                    Z = round(Z, 2), Decision_Z = decZ)
names(tab10)[2:(n + 1)] <- paste0("X", 1:n)
cat("TABLE 10\n"); print(tab10, row.names = FALSE)
write.csv(tab10, "Table10.csv", row.names = FALSE)
signals <- c(which(decZ == "Out-of-control")[1], which(decY == "Out-of-control")[1])   # first signals
cat("\nFirst signal: EWMA-MCY at sample", signals[1], "  MCDY at sample", signals[2], "\n")

plot_chart <- function(file, v, LCL, UCL, CL, ylab, main){
  pdf(file, width = 9, height = 4.5)
  r <- range(c(v, LCL, UCL)); r <- r + c(-0.05, 0.08) * diff(r)
  plot(v, type = "b", pch = 19, ylim = r, xlab = "Sample", ylab = ylab, main = main)
  abline(h = c(LCL, UCL), lty = 2); abline(h = CL, lty = 3)
  out <- v < LCL | v > UCL; points(which(out), v[out], pch = 19, col = "red")
  text(length(v), c(LCL, UCL, CL), c("LCL", "UCL", "CL"), pos = 3, cex = 0.8)
  invisible(dev.off())
}
plot_chart("Xbar.pdf",    Y, LCL_Y, UCL_Y, Z0, "Y", "Shewhart Control Chart - MCDY")
plot_chart("EWMAbar.pdf", Z, LCL_Z, UCL_Z, Z0, "Z", "EWMA Control Chart - EWMA-MCY")

# =========================================================
# PART 2: CHANGE-POINT ESTIMATOR AND CONFIDENCE INTERVALS
# =========================================================
change_point <- function(X, t, mu_0, sigma_0, conf = 0.95){
  L <- log(X)
  G <- sapply(0:(t - 1), function(tau){
    l  <- as.vector(L[(tau + 1):t, ])
    N  <- length(l)
    s2 <- mean((l - mean(l))^2)                     # ML variance (divisor N)
    sum((l - mu_0)^2) / sigma_0^2 - N - N * log(s2 / sigma_0^2)
  })
  tau <- which.max(G) - 1
  l   <- as.vector(L[(tau + 1):t, ]); N <- length(l)
  m   <- mean(l); s <- sd(l); a <- 1 - conf
  list(t = t, tau = tau, N = N, G = G,
       mu = m,  mu_ci = m + c(-1, 1) * qt(1 - a / 2, N - 1) * s / sqrt(N),
       sigma = s, sigma_ci = sqrt((N - 1) * s^2 / qchisq(c(1 - a / 2, a / 2), N - 1)))
}

for(t in signals){
  r <- change_point(X, t, mu_0, sigma_0, conf)
  cat("\n====================================\n")
  cat("Signal at subgroup t =", t, "  tau_hat =", r$tau,
      "  (subgroups", r$tau + 1, "to", t, ", N =", r$N, ")\n")
  cat(sprintf("mu_hat    = %.4f   %d%% CI = [%.4f, %.4f]   (mu_0 = %.2f)\n",
              r$mu, 100 * conf, r$mu_ci[1], r$mu_ci[2], mu_0))
  cat(sprintf("sigma_hat = %.4f   %d%% CI = [%.4f, %.4f]   (sigma_0 = %.2f)\n",
              r$sigma, 100 * conf, r$sigma_ci[1], r$sigma_ci[2], sigma_0))
  cat("====================================\n")
}
