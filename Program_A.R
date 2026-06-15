library(pracma)
library(expm)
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

d <- 200000
n <- 5

# ---------- IN-CONTROL ----------
mu_0 <- 0
sigma_0 <- 0.2
uu0=mu_0+0.5*(sigma_0^2)-0.5*log((exp(sigma_0^2)+(n-1))/n)+log(n)
ss0=(log((exp(sigma_0^2)+(n-1))/n))^0.5
Epson=0.999999
Ly_0 <- qlnorm(Epson, uu0, ss0)

# ---------- OUT-OF-CONTROL ----------
mu_1 <- 0
sigma_1 <- 0.2
uu1=mu_1+0.5*(sigma_1^2)-0.5*log((exp(sigma_1^2)+(n-1))/n)+log(n)
ss1=(log((exp(sigma_1^2)+(n-1))/n))^0.5
Ly_1 <- qlnorm(Epson, uu1, ss1)

# =========================================================
# RCPP MCA CORE
# =========================================================

cppFunction('

NumericVector MCA_core_cpp(
    NumericVector k,
    NumericVector Srow,
    int d,
    int n,
    int m
){

    NumericVector f(d);

    f[0] = 1.0;

    for(int iter = 0; iter < n; iter++){

        NumericVector g(d);

        for(int h = 0; h < m; h++){

            double kh = k[h];

            if(kh <= 0.0)
                continue;

            int i_max = d - h;

            for(int i = 0; i < i_max; i++){

                g[h + i] += kh * (f[i] / Srow[i]);
            }
        }

        double sg = 0.0;

        for(int i = 0; i < d; i++){

            if(!R_finite(g[i]) || g[i] < 0.0)
                g[i] = 0.0;

            sg += g[i];
        }

        if(sg <= 0.0){

            stop("Numerical instability: sum(g)=0");
        }

        for(int i = 0; i < d; i++){

            f[i] = g[i] / sg;
        }
    }

    return f;
}
')

# =========================================================
# SAFE WEIGHTED QUANTILE
# =========================================================

safe_weighted_quantile <- function(
    x,
    w,
    probs
){
  
  ok <- is.finite(x) &
    is.finite(w) &
    (w >= 0)
  
  x <- x[ok]
  w <- w[ok]
  
  sw <- sum(w)
  
  if(sw <= 0){
    
    stop("Invalid weights")
  }
  
  w <- w / sw
  
  ord <- order(x)
  
  x <- x[ord]
  w <- w[ord]
  
  cw <- cumsum(w)
  
  sapply(probs, function(p){
    
    x[which(cw >= p)[1]]
  })
}

# =========================================================
# MCA FUNCTION
# =========================================================

MCA_LN <- function(
    d,
    n,
    mu,
    sigma,
    Ly
){
  
  # -------------------------------------------------------
  # GRID
  # -------------------------------------------------------
  
  delta <- Ly / d
  
  grid <- seq(
    0,
    Ly,
    length.out = d + 1
  )
  
  State <- cbind(
    grid[1:d],
    grid[2:(d + 1)]
  )
  
  mid <- rowMeans(State)
  
  # -------------------------------------------------------
  # EXACT KERNEL
  # (MESMO MÉTODO ORIGINAL)
  # -------------------------------------------------------
  
  x <- mid - mid[1]
  
  hi <- x + delta/2
  
  lo <- pmax(
    x - delta/2,
    0
  )
  
  Fhi <- plnorm(
    hi,
    meanlog = mu,
    sdlog = sigma
  )
  
  Flo <- plnorm(
    lo,
    meanlog = mu,
    sdlog = sigma
  )
  
  k <- Fhi - Flo
  
  # -------------------------------------------------------
  # NUMERICAL CLEANING
  # -------------------------------------------------------
  
  k[!is.finite(k)] <- 0
  
  k[k < 0] <- 0
  
  sk <- sum(k)
  
  if(sk <= 0){
    
    stop("Kernel degenerou")
  }
  
  # normalização explícita
  k <- k / sk
  
  # -------------------------------------------------------
  # EFFECTIVE SUPPORT
  # -------------------------------------------------------
  
  tol <- .Machine$double.xmin
  
  idx <- which(k > tol)
  
  if(length(idx) == 0){
    
    stop("Kernel vazio")
  }
  
  m <- max(idx)
  
  # -------------------------------------------------------
  # ROW NORMALIZATION
  # -------------------------------------------------------
  
  cs <- cumsum(k)
  
  m_i <- pmin(
    d:1,
    m
  )
  
  Srow <- cs[m_i]
  
  Srow[Srow <= 0] <- 1
  
  # -------------------------------------------------------
  # MCA VIA C++
  # -------------------------------------------------------
  
  f <- MCA_core_cpp(
    k = k,
    Srow = Srow,
    d = d,
    n = n,
    m = m
  )
  
  # -------------------------------------------------------
  # FINAL CLEANING
  # -------------------------------------------------------
  
  f[!is.finite(f)] <- 0
  
  f[f < 0] <- 0
  
  sf <- sum(f)
  
  if(sf <= 0){
    
    stop("Distribuição final degenerou")
  }
  
  f <- f / sf
  
  return(list(
    f = f,
    mid = mid,
    delta = delta
  ))
}

# =========================================================
# IN-CONTROL DISTRIBUTION
# =========================================================

cat("Computando distribuição IC...\n")

res0 <- MCA_LN(
  d = d,
  n = n,
  mu = mu_0,
  sigma = sigma_0,
  Ly = Ly_0
)

fY0 <- res0$f
mid0 <- res0$mid

cat("sum(fY0) =", sum(fY0), "\n")

# =========================================================
# CONTROL LIMITS
# =========================================================

CL <- safe_weighted_quantile(
  x = mid0,
  w = fY0,
  probs = c(
    pnorm(-3),
    1 - pnorm(-3)
  )
)

LCLy <- CL[1]
UCLy <- CL[2]

# =========================================================
# ARL0
# =========================================================

signal0 <- (
  mid0 < LCLy |
    mid0 > UCLy
)

p0 <- sum(
  signal0 * fY0
)

ARL0 <- ifelse(
  p0 <= 0,
  Inf,
  1 / p0
)

# =========================================================
# OUT-OF-CONTROL DISTRIBUTION
# =========================================================

cat("Computando distribuição OOC...\n")

res1 <- MCA_LN(
  d = d,
  n = n,
  mu = mu_1,
  sigma = sigma_1,
  Ly = Ly_1
)

fY1 <- res1$f
mid1 <- res1$mid

cat("sum(fY1) =", sum(fY1), "\n")

# =========================================================
# ARL1
# =========================================================

signal1 <- (
  mid1 < LCLy |
    mid1 > UCLy
)

p1 <- sum(
  signal1 * fY1
)

ARL1 <- ifelse(
  p1 <= 0,
  Inf,
  1 / p1
)

# =========================================================
# OUTPUT
# =========================================================

cat("\n====================================\n")

cat("d =", d, "\n")
cat("n =", n, "\n\n")

cat("LCL Xbar =", LCLy / n, "\n")
cat("UCL Xbar =", UCLy / n, "\n\n")

cat("LCL Y =", LCLy, "\n")
cat("UCL Y =", UCLy, "\n\n")

cat("ARL0 =", ARL0, "\n")
cat("ARL1 =", ARL1, "\n\n")

cat("Delta =", res0$delta, "\n")

cat("====================================\n\n")

# =========================================================
# SAVE
# =========================================================

save(
  d,
  n,
  mu_0,
  sigma_0,
  Ly_0,
  fY0,
  mid0,
  fY1,
  mid1,
  file = "MCA_LN_results.RData"
)

Dados <- data.frame(
  fY0 = fY0,
  mid0 = mid0,
  fY1 = fY1,
  mid1 = mid1
)

writexl::write_xlsx(
  Dados,
  "Dados.xlsx"
)

toc()