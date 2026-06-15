library(pracma)
library(Rcpp)
library(rstudioapi)
tic()
clear()
setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
cat(getwd(), "\n")
options(digits = 15)
n <- 5 #Sample size
alpha <- 2 * (1 - pnorm(3)) # Desired significance level = 0.002699796
lower_alpha <- alpha / 2
upper_alpha <- 1 - alpha / 2
runs <- 100000000

mu_0  <- 0
sigma_0 <- 0.2  
mu_1 <- -0.24707
sigma_1 <- 0.29639

cppFunction('
NumericVector rsum_lnorm(int runs, int n, double shape, double scale) {
  NumericVector out(runs);
  
  for (int i = 0; i < runs; i++) {
    double s = 0.0;
    for (int j = 0; j < n; j++) {
      s += R::rlnorm(shape, scale);
    }
    out[i] = s;
  }
  
  return out;
}
')

Rsum <- rsum_lnorm(runs, n, mu_0, sigma_0)


LCLy <- quantile(Rsum, lower_alpha)
UCLy  <- quantile(Rsum, upper_alpha)


Rsum0 <- rsum_lnorm(runs, n, mu_0, sigma_0)
ARL_0  <-  1 / (mean(Rsum0 < LCLy) + mean(Rsum0 > UCLy))

Rsum1 <- rsum_lnorm(runs, n, mu_1, sigma_1)

ARL_1  <-  1 / (mean(Rsum1 < LCLy) + mean(Rsum1 > UCLy))

cat('LCLy = ', LCLy, "\n")
cat('UCLy = ', UCLy, "\n")
cat('ARL0 = ', ARL_0, "\n")
cat('ARL1 = ', ARL_1, "\n")

toc()


