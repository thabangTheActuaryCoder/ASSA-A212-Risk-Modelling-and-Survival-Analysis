# ==============================================================================
# ASSA Subject A212 / IFoA CS2B — R Solution Script: BLOCK 8 (RQ36 - RQ40)
# Domain: Machine Learning — Confusion Matrix, Decision Trees, Ridge/Lasso, k-Means, CV
# Packages: Base R + stats ONLY (zero external dependencies)
# Executed & Verified in R 4.6.0
# ==============================================================================

cat("========================================================================\n")
cat("CS2B BLOCK 8: MACHINE LEARNING — TREES, REGULARISATION & K-MEANS (RQ36-RQ40)\n")
cat("========================================================================\n\n")

# ------------------------------------------------------------------------------
# RQ36: Fraud Classification Metrics (Confusion Matrix, Precision, Recall, F1, AUC)
# Ref: IAI CS2B Nov 2024 Q1 / CS2A Sep 2025 Q8
# ------------------------------------------------------------------------------
cat("--- RQ36: Logistic Claims-Fraud Classifier, Thresholds, F1 & Exact ROC-AUC ---\n")
set.seed(212)
n_ml <- 400
claim_amt <- rlnorm(n_ml, meanlog = 9.0, sdlog = 0.8)
prior_clm <- rpois(n_ml, lambda = 1.2)
pol_age   <- runif(n_ml, 0.1, 10)
logit_p   <- -1.6 + 0.85 * (log(claim_amt) - 9.0) + 0.90 * prior_clm - 0.35 * pol_age
fraud     <- rbinom(n_ml, 1, plogis(logit_p))
df_fraud  <- data.frame(fraud, log_amt = log(claim_amt), prior_clm, pol_age)

# 70/30 Train-Test Split
tr_idx <- 1:280; te_idx <- 281:400
glm_f  <- glm(fraud ~ log_amt + prior_clm + pol_age, data = df_fraud[tr_idx, ], family = binomial())
p_test <- predict(glm_f, newdata = df_fraud[te_idx, ], type = "response")
y_test <- df_fraud$fraud[te_idx]

eval_thresh <- function(th) {
  pred <- as.integer(p_test >= th)
  TP <- sum(pred == 1 & y_test == 1); FP <- sum(pred == 1 & y_test == 0)
  FN <- sum(pred == 0 & y_test == 1); TN <- sum(pred == 0 & y_test == 0)
  prec <- ifelse(TP + FP > 0, TP / (TP + FP), 0)
  rec  <- ifelse(TP + FN > 0, TP / (TP + FN), 0)
  f1   <- ifelse(prec + rec > 0, 2 * prec * rec / (prec + rec), 0)
  c(Thresh = th, TP = TP, FP = FP, FN = FN, TN = TN,
    Acc = round((TP + TN) / length(y_test), 4),
    Prec = round(prec, 4), Rec = round(rec, 4), F1 = round(f1, 4))
}

# Exact Mann-Whitney / Wilcoxon formula for ROC-AUC in 2 lines of base R!
rk <- rank(p_test)
n1 <- sum(y_test == 1); n0 <- sum(y_test == 0)
auc_val <- (sum(rk[y_test == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)

res_th <- rbind(eval_thresh(0.50), eval_thresh(0.25))
print(res_th)
cat(sprintf("Test Fraud Prevalence = %.2f%% | Test ROC-AUC = %.4f\n\n", 100 * mean(y_test), auc_val))

# ------------------------------------------------------------------------------
# RQ37: Decision Tree Impurity Splits — Exact Gini Index & Shannon Entropy Gain
# Ref: IAI CS2B May 2026 Q1 / May 2024 Q2 / ActEd CS2 Ch. 20
# ------------------------------------------------------------------------------
cat("--- RQ37: CART Decision Tree Split Selection via Gini Index & Entropy ---\n")
gini_fn    <- function(y) { p <- mean(y); 2 * p * (1 - p) }
entropy_fn <- function(y) { p <- mean(y); if (p == 0 || p == 1) 0 else -(p * log2(p) + (1 - p) * log2(1 - p)) }

y_tr <- df_fraud$fraud[tr_idx]
x_tr <- df_fraud$prior_clm[tr_idx]
G_root <- gini_fn(y_tr); H_root <- entropy_fn(y_tr)

splits <- 0:3
split_eval <- t(sapply(splits, function(s) {
  L <- y_tr[x_tr <= s]; R <- y_tr[x_tr > s]
  wL <- length(L) / length(y_tr); wR <- 1 - wL
  G_split <- wL * gini_fn(L) + wR * gini_fn(R)
  H_split <- wL * entropy_fn(L) + wR * entropy_fn(R)
  c(Cut_LE = s, nL = length(L), nR = length(R),
    Gini_Gain = round(G_root - G_split, 5),
    Info_Gain = round(H_root - H_split, 5))
}))
cat(sprintf("Root Node (n=%d): Fraud Rate=%.4f | Gini=%.5f | Entropy=%.5f\n",
            length(y_tr), mean(y_tr), G_root, H_root))
print(as.data.frame(split_eval), row.names = FALSE)
best_cut <- splits[which.max(split_eval[, "Gini_Gain"])]
cat(sprintf("Optimal CART split on prior_clm: prior_clm <= %d (max Gini Gain = %.5f)\n\n",
            best_cut, max(split_eval[, "Gini_Gain"])))

# ------------------------------------------------------------------------------
# RQ38: Ridge (L2) Regression & Feature Scaling Trap on Correlated Rating Factors
# Ref: IFoA CS2A Sep 2025 Q8 / ActEd CS2 Ch. 20
# ------------------------------------------------------------------------------
cat("--- RQ38: Closed-Form Ridge (L2) Regularisation & Scaling Sensitivity ---\n")
set.seed(212)
n_reg <- 120
x1 <- rnorm(n_reg)
x2 <- 0.92 * x1 + rnorm(n_reg, 0, 0.35)  # Highly collinear rating factor!
x3 <- rnorm(n_reg)                        # Noise feature
y_reg <- 2.5 * x1 + 0.5 * x2 + rnorm(n_reg, 0, 1.2)
X_raw <- cbind(x1, x2, x3)
X_std <- scale(X_raw)
y_c   <- y_reg - mean(y_reg)

# Exact closed-form Ridge: beta_hat(lambda) = (X'X + lambda*I)^(-1) X'y
ridge_fit <- function(X, y, lam) as.numeric(solve(crossprod(X) + lam * diag(ncol(X)), crossprod(X, y)))

lam_grid <- c(0, 1, 10, 50, 200)
coef_mat <- t(sapply(lam_grid, function(l) {
  b <- ridge_fit(X_std, y_c, l)
  c(lambda = l, b1 = round(b[1], 4), b2 = round(b[2], 4), b3 = round(b[3], 4),
    L2_Norm = round(sqrt(sum(b^2)), 4))
}))
print(as.data.frame(coef_mat), row.names = FALSE)
cat("Notice: Ridge shrinks correlated betas smoothly toward 0 (L2_Norm falls) WITHOUT exact zeros!\n\n")

# ------------------------------------------------------------------------------
# RQ39: K-Means Unsupervised Risk Clustering — Scaling Trap & Elbow Method (WSS)
# Ref: ActEd CS2 Ch. 20.4 / IAI CS2B Clustering
# ------------------------------------------------------------------------------
cat("--- RQ39: K-Means Policyholder Clustering, Feature Scaling & Elbow WSS ---\n")
set.seed(212)
# 3 latent risk segments: Age (20-75) vs Annual Sum Insured (R50k - R500k)
seg_age <- c(rnorm(40, 28, 4), rnorm(40, 48, 5), rnorm(40, 65, 4))
seg_si  <- c(rnorm(40, 90000, 15000), rnorm(40, 280000, 30000), rnorm(40, 160000, 25000))
X_pol   <- cbind(Age = seg_age, SumInsured = seg_si)
X_pol_s <- scale(X_pol) # Mandatory standardisation before Euclidean distance!

wss <- sapply(1:5, function(k) {
  set.seed(212)
  kmeans(X_pol_s, centers = k, nstart = 25)$tot.withinss
})
set.seed(212)
km3 <- kmeans(X_pol_s, centers = 3, nstart = 25)
km3_unscaled <- kmeans(X_pol, centers = 3, nstart = 25)

cat("Elbow Diagnostic (Standardised Total Within-Cluster SS):\n")
print(data.frame(k = 1:5, Total_WSS = round(wss, 2), Pct_Var_Explained = round(100 * (1 - wss / wss[1]), 1)), row.names = FALSE)
cat(sprintf("k=3 Standardised Cluster Sizes: %s (True: 40, 40, 40)\n", paste(sort(km3$size), collapse = ", ")))
cat(sprintf("k=3 UNSCALED Trap Cluster Sizes: %s (SumInsured drowns out Age!)\n\n", paste(sort(km3_unscaled$size), collapse = ", ")))

# ------------------------------------------------------------------------------
# RQ40: 5-Fold Cross-Validation & Bias-Variance Trade-Off Across Polynomial Degrees
# Ref: ActEd CS2 Ch. 20.1 / CS2B Model Complexity
# ------------------------------------------------------------------------------
cat("--- RQ40: 5-Fold Cross-Validation Demonstrating Bias-Variance Trade-Off ---\n")
set.seed(212)
n_cv <- 100
x_cv <- runif(n_cv, -3, 3)
y_cv <- 1.5 + 0.8 * x_cv - 0.6 * x_cv^2 + rnorm(n_cv, 0, 1.4) # True degree = 2!
df_cv <- data.frame(x = x_cv, y = y_cv)
folds <- sample(rep(1:5, length.out = n_cv))

degrees <- c(1, 2, 3, 5, 8)
cv_res <- t(sapply(degrees, function(deg) {
  m_full <- lm(y ~ poly(x, deg, raw = TRUE), data = df_cv)
  train_mse <- mean(residuals(m_full)^2)
  fold_mse <- sapply(1:5, function(k) {
    m_k <- lm(y ~ poly(x, deg, raw = TRUE), data = df_cv[folds != k, ])
    pred_k <- predict(m_k, newdata = df_cv[folds == k, ])
    mean((df_cv$y[folds == k] - pred_k)^2)
  })
  c(Degree = deg, Train_MSE = round(train_mse, 4), CV_5Fold_MSE = round(mean(fold_mse), 4))
}))
print(as.data.frame(cv_res), row.names = FALSE)
best_deg <- degrees[which.min(cv_res[, "CV_5Fold_MSE"])]
cat(sprintf("Optimal degree by 5-Fold CV = %d (Train MSE always drops, CV MSE U-shapes!)\n", best_deg))
