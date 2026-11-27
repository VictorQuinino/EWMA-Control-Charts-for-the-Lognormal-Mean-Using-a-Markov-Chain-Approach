R programs for "A Two-Stage Markov Chain Approach for EWMA Monitoring of Lognormal
Processes Using Sample Means with No Closed-Form Sum Distributions"

Required packages: Rcpp, pracma (Programs A, AZ, B, BZ, CZ, EQL_A and EQL_Z also use
rstudioapi to set the working directory; Program A also uses writexl).

The distribution of Y is computed on the interval midpoints, without interpolation:
the Shewhart limits are the weighted empirical quantiles at the midpoints, and the
EWMA chain uses F_Y(y) = sum_i f_Y(Ebar_i) I(Ebar_i <= y).

Option use_fft (Programs A, EQL_A, EQL_Z, LNA, HU and PI): TRUE computes the same
products b P^t by fast convolution, with the same results and much shorter times
for large d. Program A uses the direct recursion by default (times of Table 1).

Order of execution and purpose
1. Program_A.R      - L_y (Eq. (3)), distribution of Y by the Markov chain (MCDY), Shewhart
                      limits, ARL0/ARL1, SDRL and MRL. Saves MCA_LN_results.RData.
2. Program_B.R      - Monte Carlo check of the Shewhart ARLs for the in-control and
                      out-of-control parameters of its INPUTS block (needs step 1).
3. Program_AZ.R     - EWMA-MCY limits from Equation (8) (ARL0 = 370.4 and pL = pU,
                      quasi-stationary distribution). Saves EWMA_limits.RData (needs step 1).
4. Program_BZ.R     - Monte Carlo check of the EWMA ARLs (needs step 3).
5. Program_CZ.R     - EWMA ARL1, SDRL1 and MRL1 for the out-of-control parameters of
                      Program A (needs steps 1 and 3).
6. Program_EQL_A.R  - ARL1, SDRL1 and MRL1 over the 200 shifts of the EQL grid, EQL and
                      number of shifts with ARL1 > ARL0 for the Shewhart chart (needs step 1).
7. Program_EQL_Z.R  - the same for the EWMA chart (needs steps 1 and 3).
8. Program_LNA.R    - comparison with the lognormal (Fenton-Wilkinson) approximation of Y:
                      Shewhart-LNA and EWMA-LNA (Subsection 5.4, Tables 7, 8 and S12).
                      Self-contained.
9. Program_MC.R     - Monte Carlo run lengths of the Shewhart or EWMA chart for any given
                      limits and parameters (MCS checks of Subsection 5.4 and Sections S3-S5).
10. Program_PI.R    - effect of estimating mu_0 and sigma_0 from Phase I data: conditional
                      in-control and out-of-control ARL (Subsection 6.2, Tables 11 and 12).
                      Self-contained.
11. Program_CP.R    - application of Subsection 6.1: Y, Z and decisions of Table 10,
                      Figures 6 and 7, and post-signal diagnosis by the maximum likelihood
                      change-point estimator for simultaneous changes in mu and sigma
                      (tau_hat, mu_hat, sigma_hat and 95% confidence intervals).
                      Self-contained (data of Table 10; limits from Programs A and AZ).
12. Program_HU.R    - charts calibrated by the lognormal approximation: the Xbar chart of
                      Huang et al. (2016), with limits symmetric about the in-control mean
                      (Shewhart-H), its EWMA extension (EWMA-H), and the chart with limits
                      constructed from the logarithms of the observations and transformed back
                      to the original scale (Shewhart-LT); actual values by MCDY, validated by
                      MCS with 10^6 runs (Subsection 5.4, Table 7). Self-contained.
13. Program_S1.R    - small example of the chain for Y (n = 3, d = 5): transition matrix P
                      and f_Y = b P^n (Section S1, Tables S1 and S2). Self-contained.

Settings used in the paper (change the INPUTS block of each program)
- All distributions of Y: d = 500,000, eps = 1e-8 for L_y; EWMA chain: d_EWMA = 2000
  (d_EWMA = 1000 in Program PI).
- Example of Sections 3-4 (Tables 1 and 2): mu_0 = 0, sigma_0 = 0.2, n = 5, lambda = 0.25;
  out-of-control mu_1 = 0.01, sigma_1 = 0.282. Table 1: vary d in Program A; Table 2:
  vary d_EWMA in Program AZ.
- Section 5: mu_0 = 0, sigma_0 in {0.2, 0.5, 1.0}, n in {3, 5, 10}, lambda = 0.25.
  Main case: n = 5, sigma_0 = 0.5.
- Subsection 5.5 (effect of lambda): change 'lambda' in Program_AZ.R (0.02 to 0.90) and
  run Programs AZ, CZ and EQL_Z for each value (Table 9, Tables S13-S14) (n = 5, sigma_0 = 0.5).
- Application (Section 6): mu_0 = 8.0, sigma_0 = 0.25, n = 5; out-of-control
  mu_1 = 7.8, sigma_1 = 0.25. The data are in Table 10 of the paper and in Program CP.
- Monte Carlo simulation: Subsections 3.3 and 4, 500 replications of 10^6 runs
  (Programs B and BZ); Sections S2-S5, Subsection 5.4 and the application, 10^6 runs
  (Programs B and BZ with design "run_lengths" / reps = 1, Program MC, or Program HU).
- Table 9, columns for mean shifts up to +/-50% and +/-75%: in Program_EQL_Z.R, set
  a_grid <- setdiff(round(seq(-0.50, 0.50, by = 0.025), 3), 0) (K = 40) or
  a_grid <- setdiff(round(seq(-0.75, 0.75, by = 0.025), 3), 0) (K = 60).
- Table S15: run Programs A, AZ and EQL_Z for each combination of n, sigma_0 and lambda.
  For sigma_0 = 1.0 and for large lambda, Program AZ uses the robust starting values
  (stage 1 with a coarse chain), as in Program LNA.
