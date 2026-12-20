# ==============================================================================
# ASSA Subject A212 / IFoA CS2B — R Solution Script: BLOCK 2 (RQ06 - RQ10)
# Domain: Copulas, Tail Dependence, Extreme Value Theory (GEV & GPD)
# Packages: Base R + stats ONLY (zero external dependencies)
# Executed & Verified in R 4.6.0
# ==============================================================================

cat("========================================================================\n")
cat("CS2B BLOCK 2: COPULAS, TAIL DEPENDENCE & EXTREME VALUE THEORY (RQ06-RQ10)\n")
cat("========================================================================\n\n")

# ------------------------------------------------------------------------------
# RQ06: Clayton vs Gumbel vs Frank Copula CDFs, Tail Dependence & Sklar Joint Prob
# Ref: IFoA CS2A/B Sep 2025 Q4 / IAI CS2B Feb 2025 Q2
# ------------------------------------------------------------------------------
cat("--- RQ06: Archimedean Copulas (Clayton, Gumbel, Frank) & Tail Dependence ---\n")
C_clayton <- function(u, v, alpha) (u^(-alpha) + v^(-alpha) - 1)^(-1 / alpha)
C_gumbel  <- function(u, v, alpha) exp(-((-log(u))^alpha + (-log(v))^alpha)^(1 / alpha))
C_frank   <- function(u, v, alpha) {
  (-1 / alpha) * log(1 + ((exp(-alpha * u) - 1) * (exp(-alpha * v) - 1)) / (exp(-alpha) - 1))
}

u0 <- 0.90; v0 <- 0.90
alpha_c <- 2; alpha_g <- 2; alpha_f <- 5

# Joint exceedance P(U > u0, V > v0) = 1 - u0 - v0 + C(u0, v0)
ex_ind <- (1 - u0) * (1 - v0)
ex_c   <- 1 - u0 - v0 + C_clayton(u0, v0, alpha_c)
ex_g   <- 1 - u0 - v0 + C_gumbel(u0, v0, alpha_g)
ex_f   <- 1 - u0 - v0 + C_frank(u0, v0, alpha_f)

cat(sprintf("At u = v = 0.90 (marginal 10%% tail): Independence P(U>0.9,V>0.9) = %.5f\n", ex_ind))
cat(sprintf("Clayton (alpha=2): C(0.9,0.9)=%.5f | Joint Upper Tail=%.5f | lam_L=%.4f, lam_U=0.0000\n",
            C_clayton(u0, v0, alpha_c), ex_c, 2^(-1 / alpha_c)))
cat(sprintf("Gumbel  (alpha=2): C(0.9,0.9)=%.5f | Joint Upper Tail=%.5f | lam_L=0.0000, lam_U=%.4f\n",
            C_gumbel(u0, v0, alpha_g), ex_g, 2 - 2^(1 / alpha_g)))
cat(sprintf("Frank   (alpha=5): C(0.9,0.9)=%.5f | Joint Upper Tail=%.5f | lam_L=0.0000, lam_U=0.0000\n\n",
            C_frank(u0, v0, alpha_f), ex_f))

# ------------------------------------------------------------------------------
# RQ07: Simulating Bivariate Clayton vs Gaussian Copula & Empirical Tail Co-Exceedance
# Ref: IAI CS2B Feb 2025 Q2 / ActEd CS2 Ch. 16
# ------------------------------------------------------------------------------
cat("--- RQ07: Simulating Bivariate Clayton (alpha=2) vs Gaussian (rho=0.7) Copula ---\n")
set.seed(212)
n_cop <- 20000

# Exact conditional inversion for Clayton(alpha):
# C_{2|1}(v|u) = u^(-alpha-1) * (u^(-alpha) + v^(-alpha) - 1)^(-1 - 1/alpha) = w
# => v = (u^(-alpha) * (w^(-alpha/(alpha+1)) - 1) + 1)^(-1/alpha)
u1 <- runif(n_cop); w1 <- runif(n_cop)
v1_clayton <- (u1^(-2) * (w1^(-2 / 3) - 1) + 1)^(-1 / 2)

# Gaussian copula with rho = 0.7071 (matching Spearman/Kendall rank strength)
rho_g <- 0.7071
z1 <- rnorm(n_cop); z2 <- rho_g * z1 + sqrt(1 - rho_g^2) * rnorm(n_cop)
u2_gauss <- pnorm(z1); v2_gauss <- pnorm(z2)

# Compare empirical lower-tail (5%) and upper-tail (95%) co-exceedance probabilities
cat(sprintf("Clayton  (alpha=2): Kendall tau=%.4f | P(V<0.05|U<0.05)=%.4f | P(V>0.95|U>0.95)=%.4f\n",
            cor(u1, v1_clayton, method = "kendall"),
            mean(v1_clayton[u1 < 0.05] < 0.05),
            mean(v1_clayton[u1 > 0.95] > 0.95)))
cat(sprintf("Gaussian (rho=0.71): Kendall tau=%.4f | P(V<0.05|U<0.05)=%.4f | P(V>0.95|U>0.95)=%.4f\n\n",
            cor(u2_gauss, v2_gauss, method = "kendall"),
            mean(v2_gauss[u2_gauss < 0.05] < 0.05),
            mean(v2_gauss[u2_gauss > 0.95] > 0.95)))

# ------------------------------------------------------------------------------
# RQ08: Peaks-Over-Threshold (POT) GPD MLE via nlm() & Tail VaR / TVaR
# Ref: IAI CS2B Nov 2023 / ActEd CS2 Ch. 17
# ------------------------------------------------------------------------------
cat("--- RQ08: GPD Peaks-Over-Threshold (POT) MLE & 99%/99.5% Tail Risk ---\n")
set.seed(212)
# Generate heavy-tailed catastrophe losses from Pareto(alpha=3.5, scale=50)
raw_loss <- 50 * (runif(5000)^(-1 / 3.5) - 1)
u_thresh <- 80
exc <- raw_loss[raw_loss > u_thresh] - u_thresh
phi_u <- length(exc) / length(raw_loss)

# GPD negative log-likelihood: f(y) = (1/beta) * (1 + gamma*y/beta)^(-1/gamma - 1)
nll_gpd <- function(par) {
  gam  <- par[1]
  beta <- exp(par[2])
  if (abs(gam) < 1e-6) return(sum(log(beta) + exc / beta))
  t_val <- 1 + gam * exc / beta
  if (any(t_val <= 0)) return(1e12)
  sum(log(beta) + (1 / gam + 1) * log(t_val))
}
fit_gpd <- nlm(nll_gpd, p = c(0.2, log(mean(exc))))
gam_hat  <- fit_gpd$estimate[1]
beta_hat <- exp(fit_gpd$estimate[2])

gpd_var <- function(p) u_thresh + (beta_hat / gam_hat) * (((1 - p) / phi_u)^(-gam_hat) - 1)
gpd_es  <- function(p) {
  vp <- gpd_var(p)
  (vp + beta_hat - gam_hat * u_thresh) / (1 - gam_hat)
}

cat(sprintf("Threshold u = %.0f | Exceedances n_u = %d (phi_u = %.4f)\n", u_thresh, length(exc), phi_u))
cat(sprintf("GPD MLE: gamma = %.4f (True 1/3.5 = %.4f) | beta = %.4f (True (50+80)/3.5 = %.4f)\n",
            gam_hat, 1 / 3.5, beta_hat, (50 + u_thresh) / 3.5))
cat(sprintf("GPD VaR_99.0%% = R%.2f (Empirical = R%.2f) | TVaR_99.0%% = R%.2f\n",
            gpd_var(0.99), quantile(raw_loss, 0.99), gpd_es(0.99)))
cat(sprintf("GPD VaR_99.5%% = R%.2f (Empirical = R%.2f) | TVaR_99.5%% = R%.2f\n\n",
            gpd_var(0.995), quantile(raw_loss, 0.995), gpd_es(0.995)))

# ------------------------------------------------------------------------------
# RQ09: Mean Excess Function e(u) Diagnostic for Threshold Selection
# Ref: ActEd CS2 Ch. 17.3 / IAI CS2B EVT
# ------------------------------------------------------------------------------
cat("--- RQ09: Empirical Mean Excess Function e(u) Threshold Diagnostic ---\n")
u_grid <- c(20, 40, 60, 80, 100, 120)
me_vals <- sapply(u_grid, function(u) mean(raw_loss[raw_loss > u] - u))
me_true <- (50 + u_grid) / (3.5 - 1) # Linear with positive slope 1/(alpha-1) = 0.40!
me_df <- data.frame(
  Threshold_u = u_grid,
  Count_nu    = sapply(u_grid, function(u) sum(raw_loss > u)),
  Emp_e_u     = round(me_vals, 2),
  True_e_u    = round(me_true, 2)
)
print(me_df, row.names = FALSE)
lm_me <- coef(lm(me_vals ~ u_grid))
cat(sprintf("Linear slope of e(u) = %.4f (True gamma/(1-gamma) = %.4f > 0 => Heavy Fréchet tail!)\n\n",
            lm_me[2], (1 / 3.5) / (1 - 1 / 3.5)))

# ------------------------------------------------------------------------------
# RQ10: Block Maxima GEV MLE Fitting & 1-in-100-Year Return Level
# Ref: ActEd CS2 Ch. 17.1 / IAI CS2B Jul 2022
# ------------------------------------------------------------------------------
cat("--- RQ10: Block Maxima GEV MLE & 1-in-100-Year Catastrophe Return Level ---\n")
set.seed(212)
# 100 annual block maxima (each max of 365 daily Pareto(alpha=3.5, scale=50) claims)
annual_max <- replicate(100, max(50 * (runif(365)^(-1 / 3.5) - 1)))

nll_gev <- function(par) {
  alpha_g <- par[1]
  beta_g  <- exp(par[2])
  gam_g   <- par[3]
  z <- (annual_max - alpha_g) / beta_g
  if (abs(gam_g) < 1e-6) return(sum(log(beta_g) + z + exp(-z)))
  t_val <- 1 + gam_g * z
  if (any(t_val <= 1e-10)) return(1e10)
  sum(log(beta_g) + (1 + 1 / gam_g) * log(t_val) + t_val^(-1 / gam_g))
}
fit_gev <- optim(c(median(annual_max), log(sd(annual_max) / 2), 0.25), nll_gev, method = "Nelder-Mead")
a_hat <- fit_gev$par[1]
b_hat <- exp(fit_gev$par[2])
g_hat <- fit_gev$par[3]

# Return level x_T solves G(x_T) = 1 - 1/T => x_T = alpha + (beta/gamma)*((-ln(1-1/T))^(-gamma) - 1)
ret_level <- function(T_yr) a_hat + (b_hat / g_hat) * ((-log(1 - 1 / T_yr))^(-g_hat) - 1)

cat(sprintf("100-Year Block Maxima: Min = %.1f | Median = %.1f | Max = %.1f\n",
            min(annual_max), median(annual_max), max(annual_max)))
cat(sprintf("GEV MLE: alpha = %.2f | beta = %.2f | gamma = %.4f (%s)\n",
            a_hat, b_hat, g_hat,
            ifelse(g_hat > 0, "Frechet (heavy tail)", ifelse(g_hat < 0, "Weibull", "Gumbel"))))
cat(sprintf("Return Levels: 1-in-20yr = R%.2f | 1-in-50yr = R%.2f | 1-in-100yr = R%.2f\n",
            ret_level(20), ret_level(50), ret_level(100)))
