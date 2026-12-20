# ==============================================================================
# ASSA Subject A212 / IFoA CS2B — R Solution Script: BLOCK 6 (RQ26 - RQ30)
# Domain: Survival Models — Kaplan-Meier, Nelson-Aalen, Log-Rank & Cox PH
# Packages: Base R + stats + survival ONLY
# Executed & Verified in R 4.6.0
# ==============================================================================

library(survival)

cat("========================================================================\n")
cat("CS2B BLOCK 6: SURVIVAL ANALYSIS — KM, NELSON-AALEN & COX PH (RQ26-RQ30)\n")
cat("========================================================================\n\n")

# ------------------------------------------------------------------------------
# RQ26: Kaplan-Meier vs Naive Uncensored Bias & Greenwood 95% Confidence Intervals
# Ref: IAI CS2B May 2024 Q1 / ActEd CS2 Ch. 5
# ------------------------------------------------------------------------------
cat("--- RQ26: Kaplan-Meier Estimator, Greenwood SE & Censoring Bias Check ---\n")
# 12 patients; status=1 death, status=0 right-censored
t_pat <- c(2, 4, 5, 7, 8, 10, 12, 15, 18, 20, 24, 30)
d_pat <- c(1, 0, 1, 1, 0,  1,  0,  1,  0,  1,  0,  1)

km_fit <- survfit(Surv(t_pat, d_pat) ~ 1, conf.type = "plain")
# NOTE R SURVIVAL TRAP: km_fit$std.err is SE(log S_hat); Greenwood SE(S_hat) = surv * std.err!
km_tab <- data.frame(
  time    = km_fit$time,
  n_risk  = km_fit$n.risk,
  n_event = km_fit$n.event,
  S_hat   = round(km_fit$surv, 4),
  GreenSE = round(km_fit$surv * km_fit$std.err, 4),
  L95     = round(km_fit$lower, 4),
  U95     = round(km_fit$upper, 4)
)
print(km_tab[km_tab$n_event > 0, ], row.names = FALSE)

# Demonstrate bias of dropping censored lives completely!
naive_mean <- mean(t_pat[d_pat == 1])
km_med <- unname(summary(km_fit)$table["median"])
cat(sprintf("KM Median Survival = %.1f months | S_hat(15) = %.4f (95%% CI: [%.4f, %.4f])\n",
            km_med, summary(km_fit, times = 15)$surv,
            summary(km_fit, times = 15)$lower, summary(km_fit, times = 15)$upper))
cat(sprintf("TRAP CHECK: Naive mean of deaths only = %.2f (ignores 5 censored survivors!)\n\n", naive_mean))

# ------------------------------------------------------------------------------
# RQ27: Nelson-Aalen Cumulative Hazard H_hat(t) vs Kaplan-Meier S_hat(t)
# Ref: ActEd CS2 Ch. 5.3 / IFoA CS2B Survival
# ------------------------------------------------------------------------------
cat("--- RQ27: Nelson-Aalen Cumulative Hazard & exp(-H_hat) vs KM Survival ---\n")
na_fit <- survfit(Surv(t_pat, d_pat) ~ 1, type = "fh") # Fleming-Harrington / Nelson-Aalen
# Exact manual Nelson-Aalen H_hat(t) = sum(d_j / n_j) and variance sum(d_j / n_j^2)
ev_idx <- which(km_fit$n.event > 0)
dj <- km_fit$n.event[ev_idx]; nj <- km_fit$n.risk[ev_idx]
H_na <- cumsum(dj / nj)
Var_H_na <- cumsum(dj / (nj^2))
S_na <- exp(-H_na)

comp_na <- data.frame(
  time   = km_fit$time[ev_idx],
  H_NA   = round(H_na, 4),
  SE_H   = round(sqrt(Var_H_na), 4),
  S_NA   = round(S_na, 4),
  S_KM   = round(km_fit$surv[ev_idx], 4),
  Diff   = round(S_na - km_fit$surv[ev_idx], 4)
)
print(comp_na, row.names = FALSE)
cat("Notice: Because exp(-x) >= 1 - x for all x >= 0, S_NA(t) >= S_KM(t) ALWAYS!\n\n")

# ------------------------------------------------------------------------------
# RQ28: Two-Sample KM, Log-Rank Test & Cox PH (Smoker vs Non-Smoker)
# Ref: IAI CS2B Nov 2024 Q2 / CS2B Worked Benchmark
# ------------------------------------------------------------------------------
cat("--- RQ28: Two-Sample KM, Log-Rank Test & Cox PH Hazard Ratio ---\n")
surv_df <- data.frame(
  time   = c(4, 7, 9, 11, 14, 18, 22, 25, 30, 34,  6, 10, 15, 19, 24, 28, 33, 38, 42, 46),
  status = c(1, 1, 0,  1,  1,  0,  1,  1,  0,  1,  1,  0,  1,  1,  0,  1,  0,  1,  0,  1),
  group  = factor(rep(c("Smoker", "NonSmoker"), each = 10))
)

km2 <- survfit(Surv(time, status) ~ group, data = surv_df)
lr2 <- survdiff(Surv(time, status) ~ group, data = surv_df)
cx2 <- coxph(Surv(time, status) ~ group, data = surv_df)
p_lr <- pchisq(lr2$chisq, df = 1, lower.tail = FALSE)

print(summary(km2)$table[, c("records", "events", "median", "0.95LCL", "0.95UCL")])
cat(sprintf("Log-Rank Test: chi2 = %.4f, df = 1, p-value = %.4f\n", lr2$chisq, p_lr))
cat(sprintf("Cox PH: beta(Smoker) = %.4f | HR = exp(beta) = %.4f | Wald p = %.4f\n\n",
            coef(cx2), exp(coef(cx2)), summary(cx2)$coefficients[, "Pr(>|z|)"]))

# ------------------------------------------------------------------------------
# RQ29: Multivariable Cox PH With Interaction & PH Assumption Diagnostic (cox.zph)
# Ref: IAI CS2B May 2026 Q2 (treatment_group * icu_admission Cox PH!)
# ------------------------------------------------------------------------------
cat("--- RQ29: Multivariable Cox PH With Interaction & cox.zph() PH Test ---\n")
set.seed(212)
n_cox <- 180
age_c <- round(rnorm(n_cox, mean = 55, sd = 10))
trt   <- factor(sample(c("Standard", "NewDrug"), n_cox, replace = TRUE), levels = c("Standard", "NewDrug"))
icu   <- rbinom(n_cox, 1, 0.35)
# True log hazard: 0.03*(age-55) - 0.55*(trt==NewDrug) + 0.85*icu + 0.35*(trt==NewDrug)*icu
lin_pred <- 0.03 * (age_c - 55) - 0.55 * (trt == "NewDrug") + 0.85 * icu + 0.35 * (trt == "NewDrug") * icu
t_true <- rexp(n_cox, rate = 0.05 * exp(lin_pred))
c_time <- runif(n_cox, 5, 35)
obs_t  <- pmin(t_true, c_time)
obs_ev <- as.integer(t_true <= c_time)
df_cox <- data.frame(time = obs_t, event = obs_ev, age = age_c, trt = trt, icu = icu)

fit_main <- coxph(Surv(time, event) ~ age + trt + icu, data = df_cox)
fit_int  <- coxph(Surv(time, event) ~ age + trt * icu, data = df_cox)
lrt_stat <- 2 * (fit_int$loglik[2] - fit_main$loglik[2])
lrt_p    <- pchisq(lrt_stat, df = 1, lower.tail = FALSE)
zph_res  <- cox.zph(fit_main)

cat("Main-Effects Cox PH Summary (coef, HR = exp(coef), p-value):\n")
print(round(summary(fit_main)$coefficients[, c("coef", "exp(coef)", "Pr(>|z|)")], 4))
cat(sprintf("LRT for Interaction (trt * icu): stat = %.4f, df = 1, p-value = %.4f\n", lrt_stat, lrt_p))
cat("Schoenfeld Proportional Hazards Diagnostic (cox.zph):\n")
print(round(zph_res$table, 4))
cat("\n")

# ------------------------------------------------------------------------------
# RQ30: Parametric Weibull & Exponential Survival MLEs via survreg()
# Ref: IAI CS2A Nov 2026 Q16 / ActEd CS2 Ch. 4
# ------------------------------------------------------------------------------
cat("--- RQ30: Parametric Weibull vs Exponential Survival via survreg() ---\n")
# CRITICAL R TRAP: survreg() uses AFT parameterisation!
# Weibull shape k = 1 / scale; scale lambda_weib = exp(intercept) => S(t) = exp(-(t/lambda)^k)
sr_exp  <- survreg(Surv(time, event) ~ 1, data = df_cox, dist = "exponential")
sr_weib <- survreg(Surv(time, event) ~ 1, data = df_cox, dist = "weibull")

k_weib <- 1 / sr_weib$scale
lam_weib <- exp(coef(sr_weib))
lam_exp_rate <- exp(-coef(sr_exp)) # hazard rate = 1 / exp(intercept)

cat(sprintf("Exponential survreg: intercept=%.4f => hazard rate = %.5f | AIC = %.2f\n",
            coef(sr_exp), lam_exp_rate, AIC(sr_exp)))
cat(sprintf("Weibull     survreg: intercept=%.4f, scale=%.4f => shape k=%.4f, scale=%.2f | AIC=%.2f\n",
            coef(sr_weib), sr_weib$scale, k_weib, lam_weib, AIC(sr_weib)))
cat(sprintf("Weibull S(10) = %.4f vs Exponential S(10) = %.4f\n",
            exp(-(10 / lam_weib)^k_weib), exp(-lam_exp_rate * 10)))
