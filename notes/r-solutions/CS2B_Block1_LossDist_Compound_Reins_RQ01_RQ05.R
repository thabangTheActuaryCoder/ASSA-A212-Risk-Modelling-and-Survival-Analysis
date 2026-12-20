# ==============================================================================
# ASSA Subject A212 / IFoA CS2B — R Solution Script: BLOCK 1 (RQ01 - RQ05)
# Domain: Loss Distributions, MLE Fitting, Compound Models & Reinsurance
# Packages: Base R + stats ONLY (zero external dependencies)
# Executed & Verified in R 4.6.0
# ==============================================================================

cat("========================================================================\n")
cat("CS2B BLOCK 1: LOSS DISTRIBUTIONS, COMPOUND MODELS & REINSURANCE (RQ01-RQ05)\n")
cat("========================================================================\n\n")

# ------------------------------------------------------------------------------
# RQ01: Lognormal vs Gamma MLE Fitting via nlm() & AIC Comparison
# Ref: IAI CS2B Jul 2022 / ActEd CS2 Ch. 13
# ------------------------------------------------------------------------------
cat("--- RQ01: Lognormal vs Gamma MLE Fitting (nlm & AIC) ---\n")
set.seed(212)
claims <- round(rlnorm(250, meanlog = 8.5, sdlog = 0.75), 2)

# Closed-form Lognormal MLE sanity check
mu_ln_exact  <- mean(log(claims))
sig_ln_exact <- sqrt(mean((log(claims) - mu_ln_exact)^2)) # MLE divides by n!

# Numerical MLE via nlm() using log-parameterisation for positivity
nll_lnorm <- function(theta) {
  mu  <- theta[1]
  sig <- exp(theta[2])
  -sum(dlnorm(claims, meanlog = mu, sdlog = sig, log = TRUE))
}
fit_ln <- nlm(nll_lnorm, p = c(mean(log(claims)), log(sd(log(claims)))))
aic_ln <- 2 * fit_ln$minimum + 2 * 2

nll_gamma <- function(theta) {
  alpha <- exp(theta[1])
  rate  <- exp(theta[2])
  -sum(dgamma(claims, shape = alpha, rate = rate, log = TRUE))
}
m1 <- mean(claims); v1 <- var(claims)
fit_ga <- nlm(nll_gamma, p = c(log(m1^2 / v1), log(m1 / v1)))
aic_ga <- 2 * fit_ga$minimum + 2 * 2

cat(sprintf("Sample n = %d | Mean = R%.2f | SD = R%.2f\n", length(claims), m1, sd(claims)))
cat(sprintf("Lognormal MLE: mu = %.4f, sigma = %.4f (exact: %.4f, %.4f) | NLL = %.2f | AIC = %.2f\n",
            fit_ln$estimate[1], exp(fit_ln$estimate[2]), mu_ln_exact, sig_ln_exact, fit_ln$minimum, aic_ln))
cat(sprintf("Gamma MLE:     alpha = %.4f, rate = %.6f | NLL = %.2f | AIC = %.2f\n",
            exp(fit_ga$estimate[1]), exp(fit_ga$estimate[2]), fit_ga$minimum, aic_ga))
cat(sprintf("Preferred model by AIC: %s (Delta AIC = %.2f)\n\n",
            ifelse(aic_ln < aic_ga, "Lognormal", "Gamma"), abs(aic_ga - aic_ln)))

# ------------------------------------------------------------------------------
# RQ02: Compound Poisson-Gamma Simulation & Excess-of-Loss (XoL) Reinsurance
# Ref: IAI CS2B Sep 2021 / IFoA CS2B Compound Aggregate Claims
# ------------------------------------------------------------------------------
cat("--- RQ02: Compound Poisson-Gamma & XoL Reinsurance (M = R15,000) ---\n")
set.seed(212)
nsim <- 20000
lam <- 6; sh <- 3; rt <- 0.0003; M <- 15000
N_sim <- rpois(nsim, lambda = lam)
gross <- net <- reins <- numeric(nsim)

for (i in seq_len(nsim)) {
  if (N_sim[i] > 0) {
    sev <- rgamma(N_sim[i], shape = sh, rate = rt)
    gross[i] <- sum(sev)
    net[i]   <- sum(pmin(sev, M))        # Vectorised cap! Never min()!
    reins[i] <- sum(pmax(sev - M, 0))    # Vectorised excess! Never max()!
  }
}

# Exact analytical check for Gross S
EX  <- sh / rt
EX2 <- (sh / rt^2) + EX^2
cat(sprintf("Analytical Gross: Mean = R%.2f | SD = R%.2f\n", lam * EX, sqrt(lam * EX2)))
cat(sprintf("Simulated  Gross: Mean = R%.2f | SD = R%.2f | VaR99 = R%.2f\n",
            mean(gross), sd(gross), quantile(gross, 0.99)))
cat(sprintf("Simulated  Net:   Mean = R%.2f | SD = R%.2f | VaR99 = R%.2f\n",
            mean(net), sd(net), quantile(net, 0.99)))
cat(sprintf("Simulated  Reins: Mean = R%.2f | SD = R%.2f | VaR99 = R%.2f\n",
            mean(reins), sd(reins), quantile(reins, 0.99)))
cat(sprintf("VaR99 Reduction = R%.2f (%.2f%%) for %.2f%% ceded mean\n\n",
            quantile(gross, 0.99) - quantile(net, 0.99),
            100 * (1 - quantile(net, 0.99) / quantile(gross, 0.99)),
            100 * mean(reins) / mean(gross)))

# ------------------------------------------------------------------------------
# RQ03: Pareto XoL Reinsurance — Unconditional vs Conditional Mean & Inflation
# Ref: IFoA CS2A/B Apr 2025 Q2 / ActEd CS2 Ch. 14
# ------------------------------------------------------------------------------
cat("--- RQ03: Pareto(alpha=3, lambda=200) XoL Treaty & 10% Claim Inflation ---\n")
alpha <- 3; lambda_p <- 200; M_ret <- 300; k_inf <- 1.10

# Pareto survival P(X > x) = (lambda / (lambda + x))^alpha
p_exceed_base <- (lambda_p / (lambda_p + M_ret))^alpha
cond_mean_base <- (lambda_p + M_ret) / (alpha - 1)   # E[X - M | X > M]
uncond_mean_base <- p_exceed_base * cond_mean_base   # E[max(X - M, 0)]

# Under 10% inflation: kX ~ Pareto(alpha, k * lambda), retention fixed at M
lam_inf <- k_inf * lambda_p
p_exceed_inf <- (lam_inf / (lam_inf + M_ret))^alpha
cond_mean_inf <- (lam_inf + M_ret) / (alpha - 1)
uncond_mean_inf <- p_exceed_inf * cond_mean_inf

# Monte Carlo verification via inverse transform X = lambda * (U^(-1/alpha) - 1)
set.seed(212)
U <- runif(100000)
X_base <- lambda_p * (U^(-1 / alpha) - 1)
X_inf  <- k_inf * X_base
Z_base <- pmax(X_base - M_ret, 0)
Z_inf  <- pmax(X_inf  - M_ret, 0)

cat(sprintf("Base (k=1.00): P(X>M) = %.4f | E[Z|X>M] = R%.2f | E[Z] = R%.4f (MC: R%.4f)\n",
            p_exceed_base, cond_mean_base, uncond_mean_base, mean(Z_base)))
cat(sprintf("Infl (k=1.10): P(kX>M)= %.4f | E[Z|kX>M]= R%.2f | E[Z] = R%.4f (MC: R%.4f)\n",
            p_exceed_inf, cond_mean_inf, uncond_mean_inf, mean(Z_inf)))
cat(sprintf("Reinsurer leveraged inflation increase = +%.2f%% (vs +10.00%% gross!)\n\n",
            100 * (uncond_mean_inf / uncond_mean_base - 1)))

# ------------------------------------------------------------------------------
# RQ04: Compound Negative Binomial Moments, Normal & Translated Gamma Approx
# Ref: ActEd CS2 Ch. 15 / IAI CS2B Mar 2021
# ------------------------------------------------------------------------------
cat("--- RQ04: Compound NegBin Aggregate Claims — Exact Moments vs Approximations ---\n")
# N ~ NegBin(k=10, p=0.4) -> E[N]=k(1-p)/p=15, Var(N)=k(1-p)/p^2=37.5
k_nb <- 10; p_nb <- 0.4
EN <- k_nb * (1 - p_nb) / p_nb
VN <- k_nb * (1 - p_nb) / p_nb^2
# Severity X ~ Exp(rate = 0.01): m1=100, m2=20000, m3=6e6
rate_x <- 0.01
m1x <- 1 / rate_x; m2x <- 2 / rate_x^2; m3x <- 6 / rate_x^3

ES <- EN * m1x
VS <- EN * (m2x - m1x^2) + VN * m1x^2
# 3rd central moment of NegBin: k(1-p)(2-p)/p^3
mu3_N <- k_nb * (1 - p_nb) * (2 - p_nb) / p_nb^3
mu3_X <- 2 / rate_x^3
# Exact 3rd central moment of compound S: E[N]*mu3_X + 3*Var(N)*m1x*Var(X) + mu3_N*m1x^3
mu3_S <- EN * mu3_X + 3 * VN * m1x * (m2x - m1x^2) + mu3_N * m1x^3
skew_S <- mu3_S / (VS^(3/2))

# Translated Gamma parameters: S approx k_tg + Gamma(alpha_tg, beta_tg)
alpha_tg <- 4 / skew_S^2
beta_tg  <- sqrt(alpha_tg / VS)
k_tg     <- ES - alpha_tg / beta_tg

threshold <- 3000
p_norm <- 1 - pnorm(threshold, mean = ES, sd = sqrt(VS))
p_tg   <- 1 - pgamma(threshold - k_tg, shape = alpha_tg, rate = beta_tg)

# Large-sample Monte Carlo truth
set.seed(212)
N_mc <- rnbinom(100000, size = k_nb, prob = p_nb)
S_mc <- ifelse(N_mc == 0, 0, rgamma(100000, shape = pmax(N_mc, 1), rate = rate_x))
S_mc[N_mc == 0] <- 0
p_mc <- mean(S_mc > threshold)

cat(sprintf("Exact: E[S] = %.2f | SD[S] = %.2f | Skew(S) = %.4f\n", ES, sqrt(VS), skew_S))
cat(sprintf("Translated Gamma: alpha = %.4f, beta = %.6f, shift k = %.2f\n", alpha_tg, beta_tg, k_tg))
cat(sprintf("P(S > 3000): Normal = %.4f | Trans-Gamma = %.4f | MC Truth = %.4f\n\n",
            p_norm, p_tg, p_mc))

# ------------------------------------------------------------------------------
# RQ05: Panjer Recursion Algorithm for Exact Discrete Compound Poisson PMF
# Ref: ActEd CS2 Ch. 15.5 / IFoA CS2B
# ------------------------------------------------------------------------------
cat("--- RQ05: Panjer Recursion for Exact Compound Poisson Distribution ---\n")
lam_p <- 2.5
# Discrete severity f(1)=0.5, f(2)=0.3, f(3)=0.2 (f(0)=0)
f_sev <- c(0.5, 0.3, 0.2) # indices 1, 2, 3
max_s <- 15
g <- numeric(max_s + 1)   # g[1] = g(0), ..., g[s+1] = g(s)
g[1] <- exp(-lam_p)       # a = 0, b = lam_p

for (s in 1:max_s) {
  acc <- 0
  for (j in 1:min(s, length(f_sev))) {
    acc <- acc + (lam_p * j / s) * f_sev[j] * g[s - j + 1]
  }
  g[s + 1] <- acc
}

s_vals <- 0:max_s
df_panjer <- data.frame(s = s_vals, g_s = round(g, 6), CDF = round(cumsum(g), 6))
print(df_panjer[1:11, ], row.names = FALSE)
cat(sprintf("Exact P(S <= 5) = %.6f | Exact P(S > 8) = %.6f\n",
            sum(g[1:6]), 1 - sum(g[1:9])))
cat(sprintf("Check E[S] via Panjer (trunc 15) = %.4f vs Exact lambda*E[X] = %.4f\n",
            sum(s_vals * g), lam_p * sum((1:3) * f_sev)))
