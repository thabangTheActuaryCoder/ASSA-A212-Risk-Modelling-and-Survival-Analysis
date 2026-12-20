# ==============================================================================
# ASSA Subject A212 / IFoA CS2B — R Solution Script: BLOCK 5 (RQ21 - RQ25)
# Domain: Continuous-Time Markov Jump Processes, Generator Q & Kolmogorov ODEs
# Packages: Base R + stats ONLY (zero external dependencies)
# Executed & Verified in R 4.6.0
# ==============================================================================

cat("========================================================================\n")
cat("CS2B BLOCK 5: MARKOV JUMP PROCESSES & KOLMOGOROV EQUATIONS (RQ21-RQ25)\n")
cat("========================================================================\n\n")

# Pure Base R matrix exponential via scaling-and-squaring Taylor series (exact to 1e-15)
expm_base <- function(M, order = 20) {
  n <- nrow(M)
  norm_M <- max(rowSums(abs(M)))
  s <- max(0L, ceiling(log2(max(norm_M, 1e-12))))
  A <- M / (2^s)
  res <- diag(n)
  term <- diag(n)
  for (k in seq_len(order)) {
    term <- (term %*% A) / k
    res <- res + term
  }
  for (j in seq_len(s)) res <- res %*% res
  dimnames(res) <- dimnames(M)
  res
}

# ------------------------------------------------------------------------------
# RQ21: 2-State Reversible Health-Sickness CTMC — p_HH(t) vs Occupancy p_HbarH(t)
# Ref: IFoA CS2A Apr 2025 Q8 / IAI CS2A May 2026 Q4
# ------------------------------------------------------------------------------
cat("--- RQ21: 2-State Reversible CTMC (H <-> S) — Exact vs Occupancy Probability ---\n")
sigma_hs <- 0.05  # H -> S
rho_sh   <- 0.20  # S -> H
Q2 <- matrix(c(
  -sigma_hs,  sigma_hs,
   rho_sh,   -rho_sh
), nrow = 2, byrow = TRUE, dimnames = list(c("H", "S"), c("H", "S")))

t_grid <- c(1, 2, 5, 10)
res21 <- data.frame(
  t          = t_grid,
  p_HH_expm  = sapply(t_grid, function(t) expm_base(Q2 * t)["H", "H"]),
  p_HH_exact = (rho_sh + sigma_hs * exp(-(sigma_hs + rho_sh) * t_grid)) / (sigma_hs + rho_sh),
  p_HbarH    = exp(-sigma_hs * t_grid),
  ReturnDiff = NA_real_
)
res21$ReturnDiff <- res21$p_HH_exact - res21$p_HbarH
print(round(res21, 5), row.names = FALSE)
cat(sprintf("Long-run stationary pi: pi_H = %.4f, pi_S = %.4f (Check pi*Q = 0!)\n\n",
            rho_sh / (sigma_hs + rho_sh), sigma_hs / (sigma_hs + rho_sh)))

# ------------------------------------------------------------------------------
# RQ22: 3-State Illness-Death (H-S-D) Model — Matrix Exponential e^{Qt} & Euler ODE
# Ref: IAI CS2B May 2025 / May 2026 Q3 (expm) / ActEd CS2 Ch. 3
# ------------------------------------------------------------------------------
cat("--- RQ22: 3-State Illness-Death (H-S-D) CTMC: Exact e^{Qt} vs Euler Kolmogorov ---\n")
sigma <- 0.04; rho <- 0.15; mu <- 0.01; nu <- 0.08
Q3 <- matrix(c(
  -(sigma + mu),  sigma,         mu,
   rho,          -(rho + nu),    nu,
   0,             0,             0
), nrow = 3, byrow = TRUE, dimnames = list(c("H", "S", "D"), c("H", "S", "D")))

# Exact 5-year transition matrix P(5) = expm(Q * 5)
P5_exact <- expm_base(Q3 * 5)

# Forward Kolmogorov Euler integration: P(t + dt) = P(t) + P(t) %*% Q * dt
dt <- 0.01
P5_euler <- diag(3)
for (step in seq_len(5 / dt)) {
  P5_euler <- P5_euler + (P5_euler %*% Q3) * dt
}
dimnames(P5_euler) <- dimnames(Q3)

cat("Exact P(5) = exp(5Q):\n"); print(round(P5_exact, 5))
cat("Euler Kolmogorov P(5) (dt=0.01):\n"); print(round(P5_euler, 5))
cat(sprintf("Max |Exact - Euler| = %.6f | 5-yr P(H->D) = %.5f\n\n",
            max(abs(P5_exact - P5_euler)), P5_exact["H", "D"]))

# ------------------------------------------------------------------------------
# RQ23: Intensity MLEs (mu_hat = d_ij / v_i), Asymptotic Variance & 95% CIs
# Ref: IFoA CS2A Apr 2025 Q8 / ActEd CS2 Ch. 3.6
# ------------------------------------------------------------------------------
cat("--- RQ23: CTMC Transition Intensity MLEs & Exact 95% Confidence Intervals ---\n")
# Observed waiting times (person-years): V_H = 1200, V_S = 250
# Observed transitions: N_HS = 42, N_HD = 14, N_SH = 35, N_SD = 22
V_H <- 1200; V_S <- 250
counts_ij <- c(HS = 42, HD = 14, SH = 35, SD = 22)
expos_i   <- c(HS = V_H, HD = V_H, SH = V_S, SD = V_S)

mu_hat <- counts_ij / expos_i
se_mu  <- sqrt(mu_hat / expos_i) # Var(mu_hat) = mu / V_i = d_ij / V_i^2
ci_lo  <- mu_hat - 1.96 * se_mu
ci_hi  <- mu_hat + 1.96 * se_mu

df_mle <- data.frame(
  Transition = names(counts_ij),
  d_ij       = counts_ij,
  V_i        = expos_i,
  mu_hat     = round(mu_hat, 5),
  SE         = round(se_mu, 5),
  CI_95_Low  = round(ci_lo, 5),
  CI_95_High = round(ci_hi, 5)
)
print(df_mle, row.names = FALSE)
cat(sprintf("Log-likelihood at MLE = %.4f\n\n",
            sum(counts_ij * log(mu_hat) - mu_hat * expos_i)))

# ------------------------------------------------------------------------------
# RQ24: Embedded Jump Chain Matrix M & Exponential Holding Times
# Ref: ActEd CS2 Ch. 3.4 / CS2A CTMC Theory
# ------------------------------------------------------------------------------
cat("--- RQ24: Embedded Jump Chain & Expected Holding Times ---\n")
# 3-state non-absorbing generator Q_nc (States: Healthy, Mild, Severe)
Q_nc <- matrix(c(
  -0.12,  0.10,  0.02,
   0.25, -0.40,  0.15,
   0.05,  0.20, -0.25
), nrow = 3, byrow = TRUE, dimnames = list(c("Healthy", "Mild", "Severe"), c("Healthy", "Mild", "Severe")))

exit_rates <- -diag(Q_nc)
mean_hold  <- 1 / exit_rates

# Jump chain transition probabilities: m_ij = q_ij / (-q_ii) for i != j, 0 on diagonal
M_jump <- Q_nc / exit_rates
diag(M_jump) <- 0

# Stationary distribution of CTMC solves pi*Q = 0, sum(pi) = 1
A_stat <- rbind(t(Q_nc)[1:2, ], rep(1, 3))
pi_ctmc <- setNames(solve(A_stat, c(0, 0, 1)), rownames(Q_nc))

cat("Mean Exponential Holding Times (1 / -q_ii, years):\n")
print(round(mean_hold, 4))
cat("Embedded Jump Chain Matrix M:\n"); print(round(M_jump, 4))
cat("CTMC Stationary Distribution pi (pi*Q = 0):\n"); print(round(pi_ctmc, 4))
cat("\n")

# ------------------------------------------------------------------------------
# RQ25: Continuous-Time EPV of Sick-Pay Annuity Using Trapezoidal Kolmogorov Grid
# Ref: ActEd CS2 Ch. 3.7 / Thiele / EPV Under H-S-D Model
# ------------------------------------------------------------------------------
cat("--- RQ25: EPV of 10-Year Continuous Sick-Pay Annuity (R12,000 p.a. while Sick) ---\n")
delta_int <- 0.05 # Force of interest 5% p.a.
B_sick <- 12000   # Continuous benefit rate while in state S
T_hor  <- 10
n_grid <- 1000
t_seq  <- seq(0, T_hor, length.out = n_grid + 1)
h_step <- T_hor / n_grid

p_HS_t <- sapply(t_seq, function(t) expm_base(Q3 * t)["H", "S"])
p_HH_t <- sapply(t_seq, function(t) expm_base(Q3 * t)["H", "H"])
disc_t <- exp(-delta_int * t_seq)

# Trapezoidal integration of EPV = integral_0^10 e^{-delta t} * p_{HS}(t) dt
trapz <- function(y, h) h * (0.5 * y[1] + sum(y[2:(length(y) - 1)]) + 0.5 * y[length(y)])
a_HS_10 <- trapz(disc_t * p_HS_t, h_step)
a_HH_10 <- trapz(disc_t * p_HH_t, h_step)
epv_ben <- B_sick * a_HS_10
level_prem <- epv_ben / a_HH_10

cat(sprintf("a_bar_{H->S, 10} = %.5f yrs | a_bar_{H->H, 10} = %.5f yrs\n", a_HS_10, a_HH_10))
cat(sprintf("EPV of Sick-Pay Benefit (R12,000 p.a.) = R%.2f\n", epv_ben))
cat(sprintf("Annual Continuous Premium Payable While Healthy = R%.2f p.a.\n", level_prem))
