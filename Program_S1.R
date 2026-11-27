# =========================================================
# PROGRAM S1: SMALL NUMERICAL EXAMPLE OF THE CHAIN FOR Y (Section S1,
# Tables S1 and S2 of the Supplementary Material). Self-contained.
# Builds the full (d + 1) x (d + 1) transition matrix P, with the degenerate
# state E0 = {0} for Y_0 and the intervals E_j = (S_{j-1}, S_j], S_j = j w,
# w = L_y / d, using the midpoint transitions and row normalization of
# Subsection 3.2, and computes f_Y = b P^n.
# =========================================================
options(digits = 15)

# =========================================================
# INPUTS
# =========================================================
n     <- 3
d     <- 5
mu    <- 0
sigma <- 0.2
eps   <- 1e-8

# =========================================================
# L_y FROM THE ORDER-STATISTICS BOUND (Eq. (3))
# =========================================================
tail_T <- function(L, n, sigma, mu = 0){
  zs <- (log(L / n) - mu) / sigma
  a  <- pbinom(1, n, pnorm(zs, lower.tail = FALSE), lower.tail = FALSE)
  g  <- function(z){
    n * (n - 1) * pnorm(z)^(n - 2) * dnorm(z) *
      pnorm((log(L - (n - 1) * exp(mu + sigma * z)) - mu) / sigma, lower.tail = FALSE)
  }
  a + integrate(g, -Inf, zs, rel.tol = 1e-10, abs.tol = 1e-16)$value
}
Ly <- uniroot(function(L) tail_T(L, n, sigma, 0) - eps, c(n * 1.0001, 1e7), tol = 1e-12)$root * exp(mu)

# =========================================================
# TRANSITION MATRIX P (states E0, E1, ..., Ed)
# =========================================================
w   <- Ly / d
S   <- (0:d) * w
mid <- (S[-1] + S[-(d + 1)]) / 2
F   <- function(x) ifelse(x > 0, plnorm(x, mu, sigma), 0)
P   <- matrix(0, d + 1, d + 1, dimnames = list(paste0("E", 0:d), paste0("E", 0:d)))
P[1, -1] <- F(S[-1]) - F(S[-(d + 1)])                          # from Y_0 = 0 (exact)
for(i in 1:d) for(j in i:d) P[i + 1, j + 1] <- F(S[j + 1] - mid[i]) - F(S[j] - mid[i])
raw <- P                                                        # before normalization
P   <- P / rowSums(P)                                           # row normalization

# =========================================================
# DISTRIBUTION OF Y: f_Y = b P^n
# =========================================================
b <- c(1, rep(0, d))
f <- b; for(t in 1:n) f <- as.vector(f %*% P)
fY <- f[-1]

# =========================================================
# OUTPUT
# =========================================================
cat("L_y =", round(Ly, 3), "  w =", round(w, 3), "\n")
cat("p_12 = F(1.5w) - F(0.5w) =", round(F(1.5 * w) - F(0.5 * w), 4), "\n\n")
cat("Rows E4 and E5 before normalization (sums",
    round(sum(raw[5, ]), 5), "and", round(sum(raw[6, ]), 5), "):\n")
print(round(raw[5:6, ], 5))
cat("\nTable S1: transition matrix P\n");             print(round(P, 4))
cat("\nTable S2: distribution of Y = X1 + ... + Xn\n")
print(data.frame(State = paste0("E", 1:d),
                 Interval = sprintf("(%.3f, %.3f]", S[-(d + 1)], S[-1]),
                 Midpoint = round(mid, 3), fY = round(fY, 4), FY = round(cumsum(fY), 4)),
      row.names = FALSE)
