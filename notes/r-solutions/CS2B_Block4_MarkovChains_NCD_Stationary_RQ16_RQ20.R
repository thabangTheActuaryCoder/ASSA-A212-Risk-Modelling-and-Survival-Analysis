# ==============================================================================
# ASSA Subject A212 / IFoA CS2B — R Solution Script: BLOCK 4 (RQ16 - RQ20)
# Domain: Discrete-Time Markov Chains (DTMCs), NCD Scales & Absorbing Chains
# Packages: Base R + stats ONLY (zero external dependencies)
# Executed & Verified in R 4.6.0
# ==============================================================================

cat("========================================================================\n")
cat("CS2B BLOCK 4: MARKOV CHAINS, NCD SCALES & ABSORBING CHAINS (RQ16-RQ20)\n")
cat("========================================================================\n\n")

# Helper: Matrix power P^n in pure Base R
mat_pow <- function(M, n) {
  res <- diag(nrow(M))
  for (k in seq_len(n)) res <- res %*% M
  dimnames(res) <- dimnames(M)
  res
}

# Helper: Exact stationary distribution pi*P = pi via eigen(t(P))
stationary_pi <- function(P) {
  eig <- eigen(t(P))
  idx <- which.min(abs(eig$values - 1))
  v <- Re(eig$vectors[, idx])
  v / sum(v)
}

# ------------------------------------------------------------------------------
# RQ16: 3-State NCD Motor Scale — P^3, Stationary pi & Long-Run Premium
# Ref: IAI CS2B Nov 2024 Q3 / IFoA CS2A Sep 2025 Q1
# ------------------------------------------------------------------------------
cat("--- RQ16: 3-State NCD Markov Chain (0%, 25%, 50% Discount) ---\n")
P_ncd3 <- matrix(c(
  0.25, 0.75, 0.00,
  0.20, 0.00, 0.80,
  0.10, 0.15, 0.75
), nrow = 3, byrow = TRUE,
dimnames = list(c("0%", "25%", "50%"), c("0%", "25%", "50%")))

P3 <- mat_pow(P_ncd3, 3)
pi3 <- setNames(stationary_pi(P_ncd3), colnames(P_ncd3))
prem3 <- c(10000, 7500, 5000)
lr_prem3 <- sum(pi3 * prem3)

cat("3-Step Transition Matrix P^3:\n")
print(round(P3, 4))
cat("Stationary distribution pi:", paste(sprintf("%s=%.4f", names(pi3), pi3), collapse = ", "), "\n")
cat(sprintf("Max |pi*P - pi| = %.2e | Long-Run Annual Premium = R%.2f\n\n",
            max(abs(as.numeric(pi3 %*% P_ncd3) - pi3)), lr_prem3))

# ------------------------------------------------------------------------------
# RQ17: 4-State Poisson-Driven NCD Scale With Step-Back-Two Rules
# Ref: ActEd CS2 Ch. 2 / IAI CS2B Sep 2021
# ------------------------------------------------------------------------------
cat("--- RQ17: 4-State Poisson(lambda=0.18) NCD Scale (0%, 25%, 40%, 60%) ---\n")
# Rules: 0 claims -> +1 level (capped at 60%); 1 claim -> -1 level (floored at 0%);
# >=2 claims -> drop to 0% immediately!
lam_c <- 0.18
p0 <- dpois(0, lam_c)          # 0 claims
p1 <- dpois(1, lam_c)          # 1 claim
p2p <- 1 - p0 - p1             # >=2 claims

P_ncd4 <- matrix(c(
  p1 + p2p, p0, 0,  0,         # From 0%
  p1 + p2p, 0,  p0, 0,         # From 25%
  p2p,      p1, 0,  p0,        # From 40%
  p2p,      0,  p1, p0         # From 60%
), nrow = 4, byrow = TRUE,
dimnames = list(c("0%", "25%", "40%", "60%"), c("0%", "25%", "40%", "60%")))

pi4 <- setNames(stationary_pi(P_ncd4), colnames(P_ncd4))
disc4 <- c(0, 0.25, 0.40, 0.60)
base_prem <- 12000
lr_disc <- sum(pi4 * disc4)
lr_prem4 <- base_prem * (1 - lr_disc)

cat(sprintf("Poisson(0.18): p0=%.4f, p1=%.4f, p>=2=%.4f\n", p0, p1, p2p))
print(round(P_ncd4, 4))
cat("Stationary pi:", paste(sprintf("%s=%.4f", names(pi4), pi4), collapse = ", "), "\n")
cat(sprintf("Long-Run Avg Discount = %.2f%% | Expected Annual Premium = R%.2f\n\n",
            100 * lr_disc, lr_prem4))

# ------------------------------------------------------------------------------
# RQ18: Estimating Transition Matrix P From Observed Transitions & Chi-Sq Homogeneity
# Ref: IAI CS2B Mar 2022 / ActEd CS2 Ch. 2.5
# ------------------------------------------------------------------------------
cat("--- RQ18: MLE Transition Matrix Estimation From Observed Counts ---\n")
# Observed 1-year transition counts across 3 credit/health states (A, B, C)
N_counts <- matrix(c(
  160, 30, 10,
   25, 95, 30,
    5, 20, 75
), nrow = 3, byrow = TRUE, dimnames = list(c("A", "B", "C"), c("A", "B", "C")))

row_tot <- rowSums(N_counts)
P_hat   <- N_counts / row_tot
se_hat  <- sqrt(P_hat * (1 - P_hat) / row_tot)

cat("Observed Transition Counts:\n"); print(N_counts)
cat("MLE Transition Matrix P_hat (n_ij / n_i.):\n"); print(round(P_hat, 4))
cat("Standard Errors sqrt(p_hat*(1-p_hat)/n_i.):\n"); print(round(se_hat, 4))
cat(sprintf("95%% CI for p_AB = [%.4f, %.4f]\n\n",
            P_hat["A", "B"] - 1.96 * se_hat["A", "B"],
            P_hat["A", "B"] + 1.96 * se_hat["A", "B"]))

# ------------------------------------------------------------------------------
# RQ19: Absorbing Markov Chain — Fundamental Matrix N = (I - Q)^(-1) & Absorption Probs
# Ref: IAI CS2B Nov 2024 Q3 / ActEd CS2 Ch. 2
# ------------------------------------------------------------------------------
cat("--- RQ19: Absorbing Markov Chain — Fundamental Matrix & Expected Time ---\n")
# States: Transient = {Active (1), Impaired (2)}; Absorbing = {Lapsed (3), Dead (4)}
Q_tr <- matrix(c(
  0.85, 0.08,
  0.10, 0.70
), nrow = 2, byrow = TRUE, dimnames = list(c("Active", "Impaired"), c("Active", "Impaired")))

R_ab <- matrix(c(
  0.05, 0.02,
  0.05, 0.15
), nrow = 2, byrow = TRUE, dimnames = list(c("Active", "Impaired"), c("Lapsed", "Dead")))

I2 <- diag(2)
N_fund <- solve(I2 - Q_tr)            # Expected visits to transient states before absorption
t_abs  <- rowSums(N_fund)             # Expected steps to absorption
B_abs  <- N_fund %*% R_ab             # Absorption probabilities B = N * R

cat("Fundamental Matrix N = (I - Q)^(-1):\n"); print(round(N_fund, 4))
cat("Expected years before exit (Lapse or Death):", paste(sprintf("%s=%.4f", names(t_abs), t_abs), collapse = ", "), "\n")
cat("Ultimate Absorption Probabilities B = N * R:\n"); print(round(B_abs, 4))
cat("\n")

# ------------------------------------------------------------------------------
# RQ20: Monte Carlo Simulation of DTMC Sample Paths & Empirical Mean Recurrence Time
# Ref: IAI CS2B Nov 2024 Q3 / CS2B Simulation
# ------------------------------------------------------------------------------
cat("--- RQ20: Simulating 50,000 Steps of 3-State NCD Chain vs Exact 1/pi_i ---\n")
set.seed(212)
n_steps <- 50000
states <- integer(n_steps)
states[1] <- 1L # Start in 0% discount

for (t in 2:n_steps) {
  probs <- P_ncd3[states[t - 1], ]
  states[t] <- sample.int(3, size = 1, prob = probs)
}

emp_pi <- prop.table(table(states))
names(emp_pi) <- c("0%", "25%", "50%")
exact_recur <- 1 / pi3

# Empirical mean recurrence time = average gap between consecutive visits to state i
emp_recur <- sapply(1:3, function(s) mean(diff(which(states == s))))
names(emp_recur) <- c("0%", "25%", "50%")

comp_df <- data.frame(
  State       = c("0%", "25%", "50%"),
  Exact_pi    = round(as.numeric(pi3), 4),
  Sim_pi      = round(as.numeric(emp_pi), 4),
  Exact_1_pi  = round(as.numeric(exact_recur), 4),
  Sim_Recur   = round(as.numeric(emp_recur), 4)
)
print(comp_df, row.names = FALSE)
