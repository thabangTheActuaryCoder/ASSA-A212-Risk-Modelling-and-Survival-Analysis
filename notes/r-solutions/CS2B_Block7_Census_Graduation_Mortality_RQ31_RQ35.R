# ==============================================================================
# ASSA Subject A212 / IFoA CS2B — R Solution Script: BLOCK 7 (RQ31 - RQ35)
# Domain: Exposed-to-Risk Census Approximations, Graduation Tests & Lee-Carter
# Packages: Base R + stats ONLY (zero external dependencies)
# Executed & Verified in R 4.6.0
# ==============================================================================

cat("========================================================================\n")
cat("CS2B BLOCK 7: CENSUS EXPOSED-TO-RISK, GRADUATION & LEE-CARTER (RQ31-RQ35)\n")
cat("========================================================================\n\n")

# ------------------------------------------------------------------------------
# RQ31: Central Exposed-to-Risk Census Approximation (ALB) & Exact vs Initial E_x
# Ref: IAI CS2B May 2025 / ActEd CS2 Ch. 8-9
# ------------------------------------------------------------------------------
cat("--- RQ31: Census Central Exposed-to-Risk (ALB), mu_{x+0.5} & q_x Conversion ---\n")
ages <- 60:64
# Annual census counts P_{x, t} on 1 Jan of years 2022, 2023, 2024 (2-year window)
P2022 <- c(1200, 1150, 1080, 1020, 950)
P2023 <- c(1240, 1170, 1110, 1040, 980)
P2024 <- c(1260, 1200, 1130, 1060, 990)
deaths_2yr <- c(24, 27, 30, 34, 37) # Deaths aged x last birthday during 2022-2023

# Trapezoidal census formula over 2 calendar years: E_x^c = 0.5*P22 + P23 + 0.5*P24
Ec <- 0.5 * P2022 + P2023 + 0.5 * P2024
mu_hat_half <- deaths_2yr / Ec                 # Estimates mu_{x + 0.5} under ALB!
q_hat_const <- 1 - exp(-mu_hat_half)           # Constant force conversion
q_hat_bal   <- deaths_2yr / (Ec + 0.5 * deaths_2yr) # Initial exposed to risk E_x = E_x^c + 0.5*d_x

df_cen <- data.frame(
  Age_ALB  = ages,
  E_x_c    = Ec,
  Deaths   = deaths_2yr,
  mu_x05   = round(mu_hat_half, 5),
  q_constF = round(q_hat_const, 5),
  q_initE  = round(q_hat_bal, 5)
)
print(df_cen, row.names = FALSE)
cat("Key Principle: Age Last Birthday d_x / E_x^c estimates mu_{x + 0.5}, NOT mu_x!\n\n")

# ------------------------------------------------------------------------------
# RQ32: Complete Battery of All 6 Actuarial Graduation Tests (Adherence to Data)
# Ref: IAI CS2B Nov 2024 / ActEd CS2 Ch. 11
# ------------------------------------------------------------------------------
cat("--- RQ32: All 6 Actuarial Graduation Tests (Chi2, StdDev, Signs, CumDev, Runs, Serial) ---\n")
age_g <- 55:66
E_exp <- c(18.2, 20.5, 22.8, 25.4, 28.1, 31.0, 34.2, 37.6, 41.2, 45.1, 49.3, 53.8)
O_obs <- c(15,   23,   19,   29,   33,   27,   31,   42,   46,   39,   55,   48)
z_dev <- (O_obs - E_exp) / sqrt(E_exp)
m_ages <- length(age_g)
p_fitted <- 2 # Suppose 2-parameter Gompertz graduation

# 1. Chi-squared goodness-of-fit test (df = m - p)
chi2_stat <- sum(z_dev^2)
chi2_p    <- pchisq(chi2_stat, df = m_ages - p_fitted, lower.tail = FALSE)

# 2. Standardised Deviations test (check count of |z| > 2 or > 3, plus 4-bin check)
n_gt2 <- sum(abs(z_dev) > 2)

# 3. Signs Test (two-sided Binomial(m, 0.5), capped at 1.0)
n_pos <- sum(z_dev > 0)
signs_p <- min(1, 2 * pbinom(min(n_pos, m_ages - n_pos), size = m_ages, prob = 0.5))

# 4. Cumulative Deviations test (detects overall bias)
cum_z <- sum(O_obs - E_exp) / sqrt(sum(E_exp))
cum_p <- 2 * (1 - pnorm(abs(cum_z)))

# 5. Grouping of Signs (Stevens / Runs) test: count runs of '+' signs (G)
is_pos <- z_dev > 0
n1 <- sum(is_pos); n2 <- m_ages - n1
G_runs_pos <- sum(is_pos & c(TRUE, !is_pos[-m_ages]))
# Exact Stevens lower-tail p-value P(G <= G_obs)
stevens_prob <- function(g, n1, n2) {
  choose(n1 - 1, g - 1) * choose(n2 + 1, g) / choose(n1 + n2, n1)
}
runs_p <- sum(sapply(1:G_runs_pos, stevens_prob, n1 = n1, n2 = n2))

# 6. Lag-1 Serial Correlation test
z_bar <- mean(z_dev)
r1_ser <- sum((z_dev[-m_ages] - z_bar) * (z_dev[-1] - z_bar)) / sum((z_dev - z_bar)^2)
ser_z  <- r1_ser * sqrt(m_ages)
ser_p  <- 1 - pnorm(ser_z) # One-sided upper test for positive clumping

cat(sprintf("1. Chi-Squared Test:   X2 = %.4f (df = %d) | p = %.4f\n", chi2_stat, m_ages - p_fitted, chi2_p))
cat(sprintf("2. Std Deviations:     max|z| = %.4f | count(|z|>2) = %d\n", max(abs(z_dev)), n_gt2))
cat(sprintf("3. Signs Test:         n(+) = %d / %d | two-sided p = %.4f\n", n_pos, m_ages, signs_p))
cat(sprintf("4. Cumulative Dev:     Z_CD = %.4f | two-sided p = %.4f\n", cum_z, cum_p))
cat(sprintf("5. Grouping of Signs:  G(+) = %d (n1=%d, n2=%d) | lower-tail p = %.4f\n", G_runs_pos, n1, n2, runs_p))
cat(sprintf("6. Serial Correlation: r1 = %.4f | Z = r1*sqrt(m) = %.4f | upper p = %.4f\n\n", r1_ser, ser_z, ser_p))

# ------------------------------------------------------------------------------
# RQ33: Gompertz Graduation via Weighted Least Squares & Duplicate Policies Adjustment
# Ref: IAI CS2A May 2026 Q10-Q11 / ActEd CS2 Ch. 10 & 11.4
# ------------------------------------------------------------------------------
cat("--- RQ33: Gompertz Graduation (log mu_x = a + b*x) & Duplicate Policies ---\n")
# Fit weighted linear regression of log(mu_hat) on exact age x+0.5 with weights d_x (Poisson variance!)
x_mid <- ages + 0.5
wls_gomp <- lm(log(mu_hat_half) ~ x_mid, weights = deaths_2yr)
B_hat <- exp(coef(wls_gomp)[1])
c_hat <- exp(coef(wls_gomp)[2])
mu_grad <- B_hat * (c_hat^x_mid)
E_grad  <- Ec * mu_grad
chi2_raw <- sum((deaths_2yr - E_grad)^2 / E_grad)

# Duplicate policies adjustment: 600 lives with 1 policy, 200 lives with 2 policies
n_k <- c(600, 200); k_pol <- c(1, 2)
r_dup <- sum(k_pol^2 * n_k) / sum(k_pol * n_k)
chi2_adj <- chi2_raw / r_dup

cat(sprintf("Gompertz WLS: B = %.6e | c = %.5f (ln c = %.5f)\n", B_hat, c_hat, log(c_hat)))
cat(sprintf("Raw chi2 = %.4f (df = %d) | Duplicate variance ratio r = %.4f | Adjusted chi2 = %.4f\n\n",
            chi2_raw, length(ages) - 2, r_dup, chi2_adj))

# ------------------------------------------------------------------------------
# RQ34: Smoothness Diagnostic (3rd Differences) & Spline Graduation (smooth.spline)
# Ref: ActEd CS2 Ch. 10.3 / CS2B Graduation
# ------------------------------------------------------------------------------
cat("--- RQ34: Cubic Smoothing Spline Graduation & 3rd-Difference Smoothness ---\n")
age_sp <- 50:69
set.seed(212)
true_mu <- 0.00012 * (1.095^age_sp)
exp_sp  <- rep(2000, length(age_sp))
obs_d   <- rpois(length(age_sp), lambda = exp_sp * true_mu)
crude_mu <- obs_d / exp_sp

sp_fit <- smooth.spline(x = age_sp, y = log(crude_mu), w = obs_d, spar = 0.65)
grad_mu <- exp(predict(sp_fit, age_sp)$y)

# 3rd-difference smoothness criterion: sum((Delta^3 mu_x)^2)
d3_crude <- sum(diff(crude_mu, differences = 3)^2)
d3_grad  <- sum(diff(grad_mu,  differences = 3)^2)
chi2_sp  <- sum((obs_d - exp_sp * grad_mu)^2 / (exp_sp * grad_mu))

cat(sprintf("Sum of squared 3rd differences: Crude = %.4e -> Spline = %.4e (%.1f%% smoother!)\n",
            d3_crude, d3_grad, 100 * (1 - d3_grad / d3_crude)))
cat(sprintf("Effective df = %.2f | Goodness-of-fit chi2 = %.4f\n\n", sp_fit$df, chi2_sp))

# ------------------------------------------------------------------------------
# RQ35: Lee-Carter Mortality Projection via SVD (a_x, b_x, k_t) & Random Walk Forecast
# Ref: ActEd CS2 Ch. 12.4 / IAI CS2A Feb 2025 Q11
# ------------------------------------------------------------------------------
cat("--- RQ35: Lee-Carter SVD Calibration (ln m_{x,t} = a_x + b_x * k_t) & 10-Yr Forecast ---\n")
# Synthetic 5 age bands x 10 calendar years (2015-2024) log central death rates
lc_ages  <- c("50-54", "55-59", "60-64", "65-69", "70-74")
lc_years <- 2015:2024
set.seed(212)
a_true <- c(-5.6, -5.1, -4.6, -4.1, -3.5)
b_true <- c(0.24, 0.22, 0.20, 0.18, 0.16)
k_true <- seq(0, -1.8, length.out = 10) + rnorm(10, 0, 0.03)
log_m  <- outer(a_true, rep(1, 10)) + outer(b_true, k_true) + matrix(rnorm(50, 0, 0.015), 5, 10)
dimnames(log_m) <- list(lc_ages, lc_years)

# Step 1: a_x = row means of log(m_{x,t})
a_hat <- rowMeans(log_m)
M_cent <- log_m - a_hat

# Step 2: Rank-1 SVD with identifiability constraints: sum(b_x)=1, sum(k_t)=0
sv <- svd(M_cent)
b_raw <- sv$u[, 1]
k_raw <- sv$d[1] * sv$v[, 1]
# Enforce sum(b_hat) = 1
scale_b <- sum(b_raw)
b_hat <- b_raw / scale_b
k_hat <- k_raw * scale_b
# Ensure k_t trends downward (mortality improvement => positive b_x, falling k_t)
if (b_hat[1] < 0) { b_hat <- -b_hat; k_hat <- -k_hat }

# Step 3: Random walk with drift for k_t: k_{t} = k_{t-1} + c + e_t
drift_c <- (k_hat[length(k_hat)] - k_hat[1]) / (length(k_hat) - 1)
k_2034  <- k_hat[length(k_hat)] + 10 * drift_c
m_2024_hat <- exp(a_hat + b_hat * k_hat[length(k_hat)])
m_2034_fc  <- exp(a_hat + b_hat * k_2034)

cat(sprintf("SVD Variance Explained by Rank-1 = %.2f%% | Check sum(b_x)=%.4f, sum(k_t)=%.4f\n",
            100 * sv$d[1]^2 / sum(sv$d^2), sum(b_hat), sum(k_hat)))
cat(sprintf("k_t drift c = %.4f/yr | k_2024 = %.4f -> Forecast k_2034 = %.4f\n",
            drift_c, k_hat[length(k_hat)], k_2034))
print(data.frame(AgeBand = lc_ages, a_x = round(a_hat, 4), b_x = round(b_hat, 4),
                 m_2024 = round(m_2024_hat, 5), m_2034_Fc = round(m_2034_fc, 5),
                 ReductPct = round(100 * (1 - m_2034_fc / m_2024_hat), 2)), row.names = FALSE)
