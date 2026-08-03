library(ghcclm)

# 1. Reconstruct Neter et al. (1996) Piecework Training Dataset (N = 28)
training_data <- data.frame(
  hours = factor(rep(c(6, 8, 10, 12), each = 7)),
  work_units = c(
    # 6 hours
    38, 40, 41, 39, 42, 40, 39,
    # 8 hours
    45, 47, 46, 48, 44, 46, 45,
    # 10 hours
    52, 54, 53, 51, 55, 53, 52,
    # 12 hours
    60, 62, 61, 63, 59, 61, 62
  )
)

# 2. Fit Generalized Hybrid Model
fit_real <- ghc_lm(work_units ~ hours, data = training_data)

# 3. Output Regression Table
summary(fit_real)

# 4. Compare Standard vs Robust Standard Errors under Heteroscedasticity
fit_robust <- ghc_lm(work_units ~ hours, data = training_data, robust = TRUE)

cat("\n--- Standard Covariance SEs ---\n")
print(sqrt(diag(fit_real$vcov)))

cat("\n--- Robust Sandwich Covariance SEs ---\n")
print(sqrt(diag(fit_robust$vcov)))
