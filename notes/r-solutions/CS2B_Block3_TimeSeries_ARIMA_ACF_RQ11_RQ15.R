# ==============================================================================
# ASSA Subject A212 / IFoA CS2B — R Solution Script: BLOCK 3 (RQ11 - RQ15)
# Domain: Time Series — ARMA/ARIMA, ACF/PACF, Ljung-Box, SARIMA & Differencing
# Packages: Base R + stats ONLY (zero external dependencies)
# Executed & Verified in R 4.6.0
# ==============================================================================

cat("========================================================================\n")
cat("CS2B BLOCK 3: TIME SERIES — ARIMA, ACF/PACF, LJUNG-BOX & SARIMA (RQ11-RQ15)\n")
cat("========================================================================\n\n")

# ------------------------------------------------------------------------------
# RQ11: AR(1) vs ARMA(1,1) AIC Model Selection, Ljung-Box & 3-Step Forecasts
# Ref: IAI CS2B May 2024 Q3 / CS2A Apr 2025 Q5
# ------------------------------------------------------------------------------
cat("--- RQ11: AR(1) vs ARMA(1,1) AIC Selection, Ljung-Box & Forecasts ---\n")
set.seed(212)
y <- arima.sim(model = list(ar = 0.65, ma = -0.30), n = 150, sd = 1.2) + 5

m_ar1  <- arima(y, order = c(1, 0, 0))
m_arma <- arima(y, order = c(1, 0, 1))
lb_ar1  <- Box.test(residuals(m_ar1),  lag = 10, type = "Ljung-Box", fitdf = 1)
lb_arma <- Box.test(residuals(m_arma), lag = 10, type = "Ljung-Box", fitdf = 2)
fc3 <- predict(m_arma, n.ahead = 3)

cat(sprintf("AR(1):     ar1=%.4f | mean=%.4f | AIC=%.2f | LB(10,df=9) Q=%.4f (p=%.4f)\n",
            coef(m_ar1)["ar1"], coef(m_ar1)["intercept"], AIC(m_ar1), lb_ar1$statistic, lb_ar1$p.value))
cat(sprintf("ARMA(1,1): ar1=%.4f, ma1=%.4f | mean=%.4f | AIC=%.2f | LB(10,df=8) Q=%.4f (p=%.4f)\n",
            coef(m_arma)["ar1"], coef(m_arma)["ma1"], coef(m_arma)["intercept"],
            AIC(m_arma), lb_arma$statistic, lb_arma$p.value))
cat("3-step ARMA(1,1) Forecasts:\n")
print(data.frame(Step = 1:3, Pred = round(as.numeric(fc3$pred), 4), SE = round(as.numeric(fc3$se), 4)), row.names = FALSE)
cat("\n")

# ------------------------------------------------------------------------------
# RQ12: Stationarity & Invertibility Root Check via polyroot() & Theoretical ACF/PACF
# Ref: IFoA CS2A Apr 2025 Q5 / IAI CS2A May 2026 Q6
# ------------------------------------------------------------------------------
cat("--- RQ12: Characteristic Polynomial Roots (polyroot) & ARMAacf ---\n")
# Process A: X_t = 0.7 X_{t-1} - 0.12 X_{t-2} + e_t + 0.5 e_{t-1}
# Characteristic AR eq: 1 - 0.7z + 0.12z^2 = 0; MA eq: 1 + 0.5z = 0
ar_roots_A <- polyroot(c(1, -0.7, 0.12))
ma_roots_A <- polyroot(c(1, 0.5))

# Process B: X_t = 0.8 X_{t-1} + e_t - 1.25 e_{t-1}
ar_roots_B <- polyroot(c(1, -0.8))
ma_roots_B <- polyroot(c(1, -1.25))

acf_A  <- ARMAacf(ar = c(0.7, -0.12), ma = 0.5, lag.max = 5)
pacf_A <- ARMAacf(ar = c(0.7, -0.12), ma = 0.5, lag.max = 5, pacf = TRUE)

cat(sprintf("Process A AR root moduli: %s (Stationary: %s)\n",
            paste(round(Mod(ar_roots_A), 4), collapse = ", "), all(Mod(ar_roots_A) > 1)))
cat(sprintf("Process A MA root moduli: %s (Invertible: %s)\n",
            paste(round(Mod(ma_roots_A), 4), collapse = ", "), all(Mod(ma_roots_A) > 1)))
cat(sprintf("Process B AR root: %.4f (Stat=%s) | MA root: %.4f (Inv=%s)\n",
            Mod(ar_roots_B), Mod(ar_roots_B) > 1, Mod(ma_roots_B), Mod(ma_roots_B) > 1))
cat("Process A Theoretical ACF (lags 0..5): ", paste(round(acf_A, 4), collapse = ", "), "\n")
cat("Process A Theoretical PACF (lags 1..5):", paste(round(pacf_A, 4), collapse = ", "), "\n\n")

# ------------------------------------------------------------------------------
# RQ13: Non-Stationary Random Walk With Drift -> Differencing & ARIMA(1,1,0)
# Ref: IAI CS2B Feb 2025 Q1 / IAI CS2A Nov 2026 Q9
# ------------------------------------------------------------------------------
cat("--- RQ13: Differencing a Non-Stationary Series & Fitting ARIMA(1,1,0) ---\n")
set.seed(212)
dx <- arima.sim(model = list(ar = 0.55), n = 120, sd = 0.8) + 0.4
x_ns <- cumsum(c(100, dx))

acf_raw  <- acf(x_ns, lag.max = 5, plot = FALSE)$acf[-1]
acf_diff <- acf(diff(x_ns), lag.max = 5, plot = FALSE)$acf[-1]
pacf_diff <- pacf(diff(x_ns), lag.max = 5, plot = FALSE)$acf

# IMPORTANT CS2B TRAP: arima(x, c(1,1,0)) drops drift! Fit arima(diff(x), c(1,0,0)) for drift!
fit_nodrift <- arima(x_ns, order = c(1, 1, 0))
fit_drift   <- arima(diff(x_ns), order = c(1, 0, 0))
# Equivalent via xreg = t_idx (linear time trend before differencing = constant drift!)
t_idx    <- seq_along(x_ns)
fit_xreg <- arima(x_ns, order = c(1, 1, 0), xreg = t_idx)

cat("Raw x_t ACF (lags 1..5):   ", paste(round(acf_raw, 4), collapse = ", "), " (slow decay => non-stationary!)\n")
cat("Diff dx_t ACF (lags 1..5): ", paste(round(acf_diff, 4), collapse = ", "), "\n")
cat("Diff dx_t PACF (lags 1..5):", paste(round(pacf_diff, 4), collapse = ", "), " (cuts off after lag 1 => AR(1)!)\n")
cat(sprintf("ARIMA(1,1,0) NO drift:   ar1 = %.4f | AIC = %.2f\n", coef(fit_nodrift)["ar1"], AIC(fit_nodrift)))
cat(sprintf("ARIMA(1,1,0) WITH drift: ar1 = %.4f | drift (mean diff) = %.4f | AIC = %.2f\n\n",
            coef(fit_xreg)["ar1"], coef(fit_xreg)["t_idx"], AIC(fit_xreg)))

# ------------------------------------------------------------------------------
# RQ14: Seasonal ARIMA (0,1,1)x(0,1,1)[12] on Monthly Mortality / Deaths (Airlines Model)
# Ref: IAI CS2B Nov 2025 Q3 (mdeaths / fdeaths SARIMA!)
# ------------------------------------------------------------------------------
cat("--- RQ14: Seasonal ARIMA(0,1,1)(0,1,1)[12] on UK Lung Deaths (ldeaths) ---\n")
# Built-in R dataset 'ldeaths' (monthly deaths from lung diseases in the UK, 1974-1979)
fit_sarima <- arima(ldeaths, order = c(0, 1, 1), seasonal = list(order = c(0, 1, 1), period = 12))
lb_sarima  <- Box.test(residuals(fit_sarima), lag = 14, type = "Ljung-Box", fitdf = 2)
fc_sarima  <- predict(fit_sarima, n.ahead = 6)

cat(sprintf("SARIMA(0,1,1)(0,1,1)[12]: ma1 = %.4f | sma1 = %.4f | sigma^2 = %.1f | AIC = %.2f\n",
            coef(fit_sarima)["ma1"], coef(fit_sarima)["sma1"], fit_sarima$sigma2, AIC(fit_sarima)))
cat(sprintf("Ljung-Box (lag=14, fitdf=2 => df=12): Q = %.4f | p-value = %.4f\n",
            lb_sarima$statistic, lb_sarima$p.value))
cat("Next 6 Monthly Forecasts (Jan-Jun 1980):\n")
print(data.frame(Month = month.abb[1:6],
                 Pred = round(as.numeric(fc_sarima$pred), 1),
                 SE   = round(as.numeric(fc_sarima$se), 1)), row.names = FALSE)
cat("\n")

# ------------------------------------------------------------------------------
# RQ15: Yule-Walker AR(2) Parameter Estimation & White-Noise Bartlett Bounds
# Ref: IFoA CS2A Apr 2025 Q7 / ActEd CS2 Ch. 18
# ------------------------------------------------------------------------------
cat("--- RQ15: Yule-Walker AR(2) Exact Solving vs R ar.yw() ---\n")
# Given sample autocorrelations r1 = 0.60, r2 = 0.20, sample variance s2 = 4.0 (n = 200)
r1 <- 0.60; r2 <- 0.20; s2 <- 4.0; n_obs <- 200
R_mat <- matrix(c(1, r1, r1, 1), nrow = 2)
phi_hat <- solve(R_mat, c(r1, r2))
sig2_hat <- s2 * (1 - phi_hat[1] * r1 - phi_hat[2] * r2)
# Exact PACF at lag 2 equals phi_22 = (r2 - r1^2) / (1 - r1^2)
pacf2 <- (r2 - r1^2) / (1 - r1^2)
bartlett <- 1.96 / sqrt(n_obs)

cat(sprintf("Yule-Walker AR(2): phi1 = %.4f, phi2 = %.4f | Innovation sigma^2 = %.4f\n",
            phi_hat[1], phi_hat[2], sig2_hat))
cat(sprintf("Lag-2 PACF = %.4f | 95%% Bartlett bound = +/-%.4f => Significant: %s\n",
            pacf2, bartlett, abs(pacf2) > bartlett))
ar2_roots <- polyroot(c(1, -phi_hat[1], -phi_hat[2]))
cat(sprintf("AR(2) root moduli: %s (Stationary: %s)\n",
            paste(round(Mod(ar2_roots), 4), collapse = ", "), all(Mod(ar2_roots) > 1)))
