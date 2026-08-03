library(ghcclm)

run_ghc_simulation <- function(S = 1000, K = 4, n_vec = c(30, 30, 30, 30), alpha = 0.05) {
  N <- sum(n_vec)

  # Condition number check on design matrix
  XH <- build_ghc_matrix(K = K, n = n_vec)
  kappa_val <- attr(XH, "condition_number")

  # Track simulation metrics
  beta_estimates <- matrix(NA, nrow = S, ncol = K)
  p_values <- matrix(NA, nrow = S, ncol = K)

  # Null Hypothesis setup: all group means equal (mu_1 = mu_2 = ... = mu_K = 50)
  true_cell_means <- rep(50, K)

  # Analytical Mapping (Theorem 1): C_inv %*% mu
  C_op <- attr(XH, "C_operator")
  true_beta <- as.vector(solve(C_op) %*% true_cell_means)

  set.seed(2026)
  for (s in 1:S) {
    # Generate response under null
    group_factor <- factor(rep(1:K, times = n_vec))
    y <- unlist(lapply(1:K, function(i) rnorm(n_vec[i], mean = true_cell_means[i], sd = 1)))

    sim_data <- data.frame(y = y, group = group_factor)
    fit <- ghc_lm(y ~ group, data = sim_data)

    beta_estimates[s, ] <- fit$coefficients$Estimate
    p_values[s, ] <- fit$coefficients$`Pr(>|t|)`
  }

  # Calculate Metrics
  rmse <- sqrt(colMeans((beta_estimates - matrix(true_beta, nrow = S, ncol = K, byrow = TRUE))^2))
  type1_error <- colMeans(p_values < alpha)

  cat("====================================================\n")
  cat(sprintf(" Simulation Results (S = %d, K = %d, N = %d)\n", S, K, N))
  cat("====================================================\n")
  cat(sprintf("Condition Number kappa(X_H): %.4f\n\n", kappa_val))

  results_df <- data.frame(
    Parameter = paste0("beta_", 0:(K-1)),
    True_Value = true_beta,
    Mean_Estimate = colMeans(beta_estimates),
    RMSE = rmse,
    Type_I_Error = type1_error
  )
  print(results_df)
}

# Run Balanced Simulation
run_ghc_simulation(S = 1000, K = 4, n_vec = c(30, 30, 30, 30))

# Run Unbalanced Simulation
run_ghc_simulation(S = 1000, K = 4, n_vec = c(10, 20, 50, 100))
