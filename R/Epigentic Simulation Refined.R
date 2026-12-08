# Required packages ('nnet' and 'parallel' come pre-installed with standard R)
# install.packages(c("glmnet", "ggplot2", "dplyr", "tidyr"))
library(glmnet)
library(nnet)
library(parallel)
library(ggplot2)
library(dplyr)
library(tidyr)

set.seed(42)

# ------------------------------------------------------------------------------
# 1. Lin's CCC, Ageing Error & Non-Linear Methylation Data Generation Functions
# ------------------------------------------------------------------------------
calc_ccc <- function(x, y) {
  if (sd(x) == 0 || sd(y) == 0) return(0)
  (2 * cov(x, y)) / (var(x) + var(y) + (mean(x) - mean(y))^2)
}

add_ageing_error <- function(true_age,
                             age_cv = 0.10,
                             age_sd_min = 0.25,
                             age_bias = 0.0,
                             round_ages = FALSE,
                             min_allowed_age = 0.1) {
  if (age_cv == 0 && age_sd_min == 0 && age_bias == 0) {
    obs_age <- true_age
  } else {
    sd_vec <- pmax(age_sd_min, age_cv * true_age)
    obs_age <- true_age * (1 + age_bias) + rnorm(length(true_age), mean = 0, sd = sd_vec)
  }
  obs_age <- pmax(min_allowed_age, obs_age)
  if (round_ages) obs_age <- round(obs_age)
  return(obs_age)
}

resolve_cpg_patterns <- function(n_cpgs,
                                 methylation_pattern = c("linear", "mixed", "logarithmic", "threshold", "quadratic"),
                                 cpg_patterns = NULL) {
  valid_types <- c("linear", "logarithmic", "threshold", "quadratic")
  
  if (!is.null(cpg_patterns)) {
    stopifnot(length(cpg_patterns) == n_cpgs)
    stopifnot(all(cpg_patterns %in% valid_types))
    return(cpg_patterns)
  }
  
  methylation_pattern <- match.arg(methylation_pattern)
  
  if (methylation_pattern != "mixed") {
    return(rep(methylation_pattern, times = n_cpgs))
  }
  
  probs <- c(linear = 0.40, logarithmic = 0.30, threshold = 0.15, quadratic = 0.15)
  sample(names(probs), size = n_cpgs, replace = TRUE, prob = probs)
}

compute_age_basis <- function(age, pattern, min_age, max_age) {
  mid_age   <- 0.5 * (min_age + max_age)
  age_span  <- max_age - min_age
  ref_ages  <- seq(min_age, max_age, length.out = 2000)
  
  raw_fn <- switch(
    pattern,
    "linear"      = function(a) a,
    "logarithmic" = function(a) log(pmax(0, a - min_age) + 1),
    "threshold"   = function(a) plogis((a - mid_age) / (0.12 * age_span)),
    "quadratic"   = function(a) ((a - mid_age) / age_span)^2
  )
  
  ref_vals <- raw_fn(ref_ages)
  (raw_fn(age) - mean(ref_vals)) / sd(ref_vals)
}

simulate_fish_methylation <- function(n_fish,
                                      cpg_correlations,
                                      min_age = 1,
                                      max_age = 15,
                                      baseline_logits = NULL,
                                      age_distribution = c("uniform", "skewed_young"),
                                      methylation_pattern = c("linear", "mixed", "logarithmic", "threshold", "quadratic"),
                                      cpg_patterns = NULL,
                                      age_cv = 0.10,
                                      age_sd_min = 0.25,
                                      age_bias = 0.0,
                                      round_ages = FALSE) {
  age_distribution <- match.arg(age_distribution)
  n_cpgs <- length(cpg_correlations)
  stopifnot(all(abs(cpg_correlations) <= 1))
  
  resolved_patterns <- resolve_cpg_patterns(n_cpgs, methylation_pattern, cpg_patterns)
  
  if (age_distribution == "uniform") {
    true_age <- runif(n_fish, min = min_age, max = max_age)
  } else {
    true_age <- min_age + (max_age - min_age) * rbeta(n_fish, shape1 = 1.5, shape2 = 3)
  }
  
  if (is.null(baseline_logits)) {
    baseline_logits <- runif(n_cpgs, min = -1.5, max = 1.5)
  }
  
  signal_matrix <- matrix(0, nrow = n_fish, ncol = n_cpgs)
  for (pat in unique(resolved_patterns)) {
    cols <- which(resolved_patterns == pat)
    basis_vec <- compute_age_basis(true_age, pattern = pat, min_age = min_age, max_age = max_age)
    signal_matrix[, cols] <- outer(basis_vec, cpg_correlations[cols])
  }
  
  noise_matrix <- matrix(rnorm(n_fish * n_cpgs), nrow = n_fish, ncol = n_cpgs)
  z_methylation <- signal_matrix +
    sweep(noise_matrix, 2, sqrt(1 - cpg_correlations^2), `*`)
  
  beta_matrix <- plogis(sweep(z_methylation * 0.85, 2, baseline_logits, `+`))
  colnames(beta_matrix) <- paste0("CpG_", seq_len(n_cpgs))
  
  observed_age <- add_ageing_error(
    true_age = true_age,
    age_cv = age_cv,
    age_sd_min = age_sd_min,
    age_bias = age_bias,
    round_ages = round_ages
  )
  
  list(
    true_age = true_age,
    observed_age = observed_age,
    methylation = beta_matrix,
    baseline_logits = baseline_logits,
    cpg_patterns = resolved_patterns
  )
}

# ------------------------------------------------------------------------------
# 2A. Domain-Optimized Elastic Net Pipeline
# ------------------------------------------------------------------------------
horvath_transform <- function(age, maturity_age) {
  age_safe <- pmax(0, age)
  ifelse(
    age_safe <= maturity_age,
    log((age_safe + 1) / (maturity_age + 1)),
    (age_safe - maturity_age) / (maturity_age + 1)
  )
}

horvath_inv_transform <- function(y_trans, maturity_age, min_pred = 0.05) {
  raw_age <- ifelse(
    y_trans <= 0,
    (maturity_age + 1) * exp(pmin(y_trans, 0)) - 1,
    y_trans * (maturity_age + 1) + maturity_age
  )
  pmax(min_pred, raw_age)
}

beta_to_mval <- function(beta_mat, eps = 1e-4) {
  b_clip <- pmin(1 - eps, pmax(eps, beta_mat))
  m_mat  <- log(b_clip / (1 - b_clip))
  if (is.matrix(beta_mat)) {
    dim(m_mat)      <- dim(beta_mat)
    dimnames(m_mat) <- dimnames(beta_mat)
  }
  m_mat
}

fit_predict_enet_opt <- function(x_train,
                                 y_train,
                                 x_test,
                                 maturity_age = 3.75,
                                 alpha_grid = c(0.1, 0.5, 0.9),
                                 nfolds = 10) {
  x_train <- as.matrix(x_train)
  x_test  <- as.matrix(x_test)
  y_train <- as.numeric(y_train)
  
  n <- nrow(x_train)
  if (is.null(n) || length(n) != 1L || n < 6L || length(y_train) != n) {
    stop(sprintf(
      "Invalid training inputs: x_train class=%s, dim=%s, length(y_train)=%d",
      paste(class(x_train), collapse = "/"),
      paste(dim(x_train), collapse = "x"),
      length(y_train)
    ), call. = FALSE)
  }
  
  nfolds <- max(3L, min(as.integer(nfolds), n))
  foldid <- sample(rep(seq_len(nfolds), length.out = n))
  obs_weights <- rep(1, n)
  
  x_train_m <- as.matrix(beta_to_mval(x_train))
  x_test_m  <- as.matrix(beta_to_mval(x_test))
  y_train_horv <- as.numeric(horvath_transform(y_train, maturity_age))
  
  configs <- expand.grid(
    alpha     = alpha_grid,
    use_mval  = c(FALSE, TRUE),
    transform = c("none", "horvath"),
    stringsAsFactors = FALSE
  )
  
  best_cv_mae <- Inf
  best_fit    <- NULL
  best_cfg    <- NULL
  
  for (i in seq_len(nrow(configs))) {
    cfg <- configs[i, ]
    x_tr_cur <- if (cfg$use_mval) x_train_m else x_train
    y_tr_cur <- if (cfg$transform == "horvath") y_train_horv else y_train
    
    fit <- tryCatch(
      suppressWarnings(
        cv.glmnet(
          x = x_tr_cur,
          y = y_tr_cur,
          weights = obs_weights,
          alpha = cfg$alpha,
          foldid = foldid,
          type.measure = "mae",
          grouped = (n >= 3L * nfolds),
          keep = TRUE
        )
      ),
      error = function(e) {
        stop(sprintf(
          "cv.glmnet failed (glmnet %s) | x: %s [%s] | y: %s (len %d, NAs=%d) | alpha=%.2f | msg: %s",
          as.character(packageVersion("glmnet")),
          paste(class(x_tr_cur), collapse = "/"),
          paste(dim(x_tr_cur), collapse = "x"),
          paste(class(y_tr_cur), collapse = "/"),
          length(y_tr_cur),
          sum(is.na(y_tr_cur)),
          cfg$alpha,
          conditionMessage(e)
        ), call. = FALSE)
      }
    )
    
    min_idx <- which.min(fit$cvm)
    if (length(min_idx) == 0L) next
    
    oof_raw <- fit$fit.preval[, min_idx]
    oof_age <- if (cfg$transform == "horvath") {
      horvath_inv_transform(oof_raw, maturity_age)
    } else {
      pmax(0.05, oof_raw)
    }
    
    cv_mae_years <- mean(abs(oof_age - y_train))
    
    if (is.finite(cv_mae_years) && cv_mae_years < best_cv_mae) {
      best_cv_mae <- cv_mae_years
      best_fit    <- fit
      best_cfg    <- cfg
    }
  }
  
  if (is.null(best_fit)) {
    stop("All Elastic Net configurations failed to produce finite CV error.", call. = FALSE)
  }
  
  x_te_best <- if (best_cfg$use_mval) x_test_m else x_test
  raw_preds <- as.numeric(predict(best_fit, newx = x_te_best, s = "lambda.min"))
  
  final_preds <- if (best_cfg$transform == "horvath") {
    horvath_inv_transform(raw_preds, maturity_age)
  } else {
    pmax(0.05, raw_preds)
  }
  
  coefs <- as.numeric(coef(best_fit, s = "lambda.min"))[-1]
  
  list(
    preds          = final_preds,
    val_cv_mae     = best_cv_mae,
    n_selected     = sum(coefs != 0),
    best_alpha     = best_cfg$alpha,
    best_transform = best_cfg$transform,
    best_mval      = best_cfg$use_mval
  )
}

# ------------------------------------------------------------------------------
# 2B. Domain-Optimized Neural Network (MLP) Pipeline
# ------------------------------------------------------------------------------
score_cpgs_poly2 <- function(x_tr, y_tr) {
  y_c    <- y_tr - mean(y_tr)
  ss_tot <- sum(y_c^2)
  if (ss_tot <= 1e-12) return(rep(0, times = ncol(x_tr)))
  
  u1    <- sweep(x_tr, 2, colMeans(x_tr), "-")
  u1_ss <- colSums(u1^2)
  
  x_sq  <- x_tr^2
  u2    <- sweep(x_sq, 2, colMeans(x_sq), "-")
  
  proj_coef <- ifelse(u1_ss > 1e-12, colSums(u1 * u2) / u1_ss, 0)
  u2_perp   <- u2 - sweep(u1, 2, proj_coef, "*")
  u2_ss     <- colSums(u2_perp^2)
  
  ss_reg1 <- ifelse(u1_ss > 1e-12, (as.numeric(crossprod(y_c, u1))^2) / u1_ss, 0)
  ss_reg2 <- ifelse(u2_ss > 1e-12, (as.numeric(crossprod(y_c, u2_perp))^2) / u2_ss, 0)
  
  (ss_reg1 + ss_reg2) / ss_tot
}

fit_predict_mlp_opt <- function(x_train,
                                y_train,
                                x_test,
                                top_k_grid = c(35, 150),
                                size_grid = c(3, 6),
                                decay_grid = c(0.05, 0.35, 1.5),
                                nfolds = 5,
                                n_ensemble = 5,
                                maxit = 200) {
  n <- nrow(x_train)
  p <- ncol(x_train)
  nfolds <- max(3L, min(as.integer(nfolds), n))
  top_k_grid <- unique(pmax(1L, pmin(p, as.integer(top_k_grid))))
  
  fold_ids <- sample(rep(seq_len(nfolds), length.out = n))
  
  fold_cache <- vector("list", nfolds)
  for (k in seq_len(nfolds)) {
    tr_idx <- which(fold_ids != k)
    va_idx <- which(fold_ids == k)
    
    x_tr <- x_train[tr_idx, , drop = FALSE]
    y_tr <- y_train[tr_idx]
    x_va <- x_train[va_idx, , drop = FALSE]
    
    mu_x <- colMeans(x_tr)
    sd_x <- apply(x_tr, 2, sd)
    sd_x[sd_x == 0 | is.na(sd_x)] <- 1
    
    x_tr_sc <- sweep(sweep(x_tr, 2, mu_x, "-"), 2, sd_x, "/")
    x_va_sc <- sweep(sweep(x_va, 2, mu_x, "-"), 2, sd_x, "/")
    
    mu_y <- mean(y_tr)
    sd_y <- max(sd(y_tr), 1e-6)
    y_tr_sc <- (y_tr - mu_y) / sd_y
    
    cpg_order <- order(score_cpgs_poly2(x_tr_sc, y_tr), decreasing = TRUE)
    
    fold_cache[[k]] <- list(
      va_idx    = va_idx,
      x_tr_sc   = x_tr_sc,
      x_va_sc   = x_va_sc,
      y_tr_sc   = y_tr_sc,
      w_tr      = rep(1, nrow(x_tr_sc)),
      mu_y      = mu_y,
      sd_y      = sd_y,
      cpg_order = cpg_order
    )
  }
  
  configs <- expand.grid(
    top_k = top_k_grid,
    size  = size_grid,
    decay = decay_grid,
    stringsAsFactors = FALSE
  )
  
  best_cv_mae <- Inf
  best_cfg    <- NULL
  
  for (i in seq_len(nrow(configs))) {
    cfg <- configs[i, ]
    max_nwts <- (cfg$top_k + 1L) * cfg$size + (cfg$size + 1L) + 500L
    oof_preds <- numeric(n)
    
    for (k in seq_len(nfolds)) {
      fc   <- fold_cache[[k]]
      cols <- fc$cpg_order[seq_len(cfg$top_k)]
      
      nn_cv <- nnet(
        x = fc$x_tr_sc[, cols, drop = FALSE],
        y = fc$y_tr_sc,
        weights = fc$w_tr,
        size = cfg$size,
        linout = TRUE,
        decay = cfg$decay,
        maxit = maxit,
        MaxNWts = max_nwts,
        trace = FALSE
      )
      pred_sc <- as.numeric(predict(nn_cv, newdata = fc$x_va_sc[, cols, drop = FALSE]))
      oof_preds[fc$va_idx] <- pred_sc * fc$sd_y + fc$mu_y
    }
    
    cv_mae <- mean(abs(oof_preds - y_train))
    if (is.finite(cv_mae) && cv_mae < best_cv_mae) {
      best_cv_mae <- cv_mae
      best_cfg    <- cfg
    }
  }
  
  mu_x_full <- colMeans(x_train)
  sd_x_full <- apply(x_train, 2, sd)
  sd_x_full[sd_x_full == 0 | is.na(sd_x_full)] <- 1
  
  x_train_sc <- sweep(sweep(x_train, 2, mu_x_full, "-"), 2, sd_x_full, "/")
  x_test_sc  <- sweep(sweep(x_test,  2, mu_x_full, "-"), 2, sd_x_full, "/")
  
  mu_y_full <- mean(y_train)
  sd_y_full <- max(sd(y_train), 1e-6)
  y_train_sc <- (y_train - mu_y_full) / sd_y_full
  w_full     <- rep(1, nrow(x_train_sc))
  
  full_order <- order(score_cpgs_poly2(x_train_sc, y_train), decreasing = TRUE)
  best_cols  <- full_order[seq_len(best_cfg$top_k)]
  max_nwts   <- (best_cfg$top_k + 1L) * best_cfg$size + (best_cfg$size + 1L) + 500L
  
  ens_preds <- matrix(0, nrow = nrow(x_test), ncol = n_ensemble)
  for (s in seq_len(n_ensemble)) {
    final_nn <- nnet(
      x = x_train_sc[, best_cols, drop = FALSE],
      y = y_train_sc,
      weights = w_full,
      size = best_cfg$size,
      linout = TRUE,
      decay = best_cfg$decay,
      maxit = maxit + 100L,
      MaxNWts = max_nwts,
      trace = FALSE
    )
    pred_sc <- as.numeric(predict(final_nn, newdata = x_test_sc[, best_cols, drop = FALSE]))
    ens_preds[, s] <- pred_sc * sd_y_full + mu_y_full
  }
  
  final_preds <- pmax(0.05, rowMeans(ens_preds))
  
  list(
    preds      = final_preds,
    val_cv_mae = best_cv_mae,
    n_selected = best_cfg$top_k,
    best_size  = best_cfg$size,
    best_decay = best_cfg$decay
  )
}

# ------------------------------------------------------------------------------
# 3. Single-Replicate Worker Function (With Full Call-Stack Diagnostics)
# ------------------------------------------------------------------------------
run_single_replicate <- function(task_idx) {
  err_trace <- NULL
  
  res <- tryCatch(
    withCallingHandlers({
      task   <- task_grid[task_idx, ]
      scen   <- scenario_objects[[task$scen_id]]
      n      <- task$sample_size
      rep_id <- task$replicate
      
      train_data <- simulate_fish_methylation(
        n_fish = n,
        cpg_correlations = scen$cpg_correlations,
        min_age = scen$min_age,
        max_age = scen$max_age,
        baseline_logits = scen$fixed_baselines,
        age_distribution = scen$age_distribution,
        cpg_patterns = scen$fixed_patterns,
        age_cv = scen$train_age_cv,
        age_sd_min = scen$train_age_sd_min,
        age_bias = scen$train_age_bias,
        round_ages = scen$round_ages
      )
      
      score_model <- function(model_name, preds, val_cv_mae, n_selected = NA_integer_) {
        data.frame(
          Trajectory    = scen$traj_name,
          CpG_Signal    = scen$cpg_name,
          Ageing_Error  = scen$err_name,
          Model         = model_name,
          sample_size   = n,
          replicate     = rep_id,
          Val_CV_MAE    = val_cv_mae,
          Perceived_MAE = mean(abs(preds - scen$test_data$observed_age)),
          True_MAE      = mean(abs(preds - scen$test_data$true_age)),
          Perceived_R2  = ifelse(sd(preds) == 0, 0, cor(preds, scen$test_data$observed_age)^2),
          True_R2       = ifelse(sd(preds) == 0, 0, cor(preds, scen$test_data$true_age)^2),
          Perceived_CCC = calc_ccc(preds, scen$test_data$observed_age),
          True_CCC      = calc_ccc(preds, scen$test_data$true_age),
          True_Bias     = mean(preds - scen$test_data$true_age),
          Selected_CpGs = n_selected,
          stringsAsFactors = FALSE
        )
      }
      
      # --- Model A: Domain-Optimized Elastic Net ---
      n_folds_enet <- min(10L, max(3L, floor(n / 3)))
      enet_fit <- fit_predict_enet_opt(
        x_train = train_data$methylation,
        y_train = train_data$observed_age,
        x_test  = scen$test_data$methylation,
        maturity_age = scen$maturity_age,
        nfolds = n_folds_enet
      )
      
      res_enet <- score_model(
        model_name = "Elastic Net",
        preds = enet_fit$preds,
        val_cv_mae = enet_fit$val_cv_mae,
        n_selected = enet_fit$n_selected
      )
      
      # --- Model B: Domain-Optimized Neural Network (MLP) ---
      n_folds_mlp <- min(5L, max(3L, floor(n / 5)))
      mlp_fit <- fit_predict_mlp_opt(
        x_train = train_data$methylation,
        y_train = train_data$observed_age,
        x_test  = scen$test_data$methylation,
        top_k_grid = c(35L, ncol(train_data$methylation)),
        nfolds = n_folds_mlp,
        n_ensemble = 5L
      )
      
      res_mlp <- score_model(
        model_name = "Neural Network (MLP)",
        preds = mlp_fit$preds,
        val_cv_mae = mlp_fit$val_cv_mae,
        n_selected = mlp_fit$n_selected
      )
      
      rbind(res_enet, res_mlp)
    }, error = function(e) {
      calls <- vapply(sys.calls(), function(cl) paste(deparse(cl)[1L], collapse = ""), character(1L))
      err_trace <<- paste(tail(calls, 6L), collapse = " -> ")
    }),
    error = function(e) {
      stop(sprintf("Task %d failed: %s\nCall chain: %s", task_idx, conditionMessage(e), err_trace), call. = FALSE)
    }
  )
  
  res
}

# ------------------------------------------------------------------------------
# 4. Define Factorial Grid & Execute Parallel Simulation
# ------------------------------------------------------------------------------
n_total_cpgs <- 150

cpg_scenarios <- list(
  "High Signal (15 strong, 35 mod)" = c(
    runif(15, 0.75, 0.90),
    runif(25, 0.45, 0.65),
    runif(10, -0.65, -0.45),
    rep(0, n_total_cpgs - 50)
  ),
  "Moderate Signal (5 strong, 35 mod)" = c(
    runif(5, 0.70, 0.80),
    runif(35, 0.35, 0.55),
    rep(0, n_total_cpgs - 40)
  ),
  "Weak Signal (40 weak CpGs)" = c(
    runif(40, 0.20, 0.35),
    rep(0, n_total_cpgs - 40)
  )
)

error_scenarios <- list(
  "No Error (Known-Age)"        = list(cv = 0.00, sd_min = 0.00, bias = 0.00),
  "Random Error (CV = 10%)"     = list(cv = 0.10, sd_min = 0.25, bias = 0.00),
  "Biased Error (CV 10%, -10%)" = list(cv = 0.10, sd_min = 0.25, bias = -0.10)
)

trajectory_scenarios <- list(
  "Linear Methylation"       = "linear",
  "Non-Linear (Mixed Blend)" = "mixed"
)

sim_params <- list(
  sample_sizes     = c(25, 45, 70, 100, 134, 200, 300),
  n_reps           = 25,
  n_test           = 500,
  min_age          = 1,
  max_age          = 15,
  maturity_age     = 3.75,
  age_distribution = "uniform", # Change to "skewed_young" for wild catch curves
  round_ages       = FALSE
)

scenario_objects <- list()
s_idx <- 1

for (traj_name in names(trajectory_scenarios)) {
  for (cpg_name in names(cpg_scenarios)) {
    for (err_name in names(error_scenarios)) {
      cfg <- error_scenarios[[err_name]]
      corrs <- cpg_scenarios[[cpg_name]]
      fixed_baselines <- runif(length(corrs), min = -1.5, max = 1.5)
      fixed_patterns  <- resolve_cpg_patterns(length(corrs), trajectory_scenarios[[traj_name]])
      
      test_data <- simulate_fish_methylation(
        n_fish = sim_params$n_test,
        cpg_correlations = corrs,
        min_age = sim_params$min_age,
        max_age = sim_params$max_age,
        baseline_logits = fixed_baselines,
        age_distribution = sim_params$age_distribution,
        cpg_patterns = fixed_patterns,
        age_cv = cfg$cv,
        age_sd_min = cfg$sd_min,
        age_bias = cfg$bias,
        round_ages = sim_params$round_ages
      )
      
      scenario_objects[[s_idx]] <- list(
        traj_name        = traj_name,
        cpg_name         = cpg_name,
        err_name         = err_name,
        cpg_correlations = corrs,
        fixed_baselines  = fixed_baselines,
        fixed_patterns   = fixed_patterns,
        test_data        = test_data,
        min_age          = sim_params$min_age,
        max_age          = sim_params$max_age,
        maturity_age     = sim_params$maturity_age,
        age_distribution = sim_params$age_distribution,
        train_age_cv     = cfg$cv,
        train_age_sd_min = cfg$sd_min,
        train_age_bias   = cfg$bias,
        round_ages       = sim_params$round_ages
      )
      s_idx <- s_idx + 1
    }
  }
}

task_grid <- expand.grid(
  scen_id     = seq_along(scenario_objects),
  sample_size = sim_params$sample_sizes,
  replicate   = seq_len(sim_params$n_reps),
  KEEP.OUT.ATTRS = FALSE
)

# Pre-flight single-task check on main thread before spawning workers
message("Running single-task pre-flight verification...")
invisible(run_single_replicate(1))

n_cores <- max(1L, parallel::detectCores() - 1L)
message(sprintf(
  "Launching %d simulation tasks across %d CPU cores...",
  nrow(task_grid), n_cores
))

t_start <- Sys.time()
cl <- parallel::makeCluster(n_cores)

results_list <- tryCatch({
  parallel::clusterSetRNGStream(cl, iseed = 42)
  
  parallel::clusterEvalQ(cl, {
    library(glmnet)
    library(nnet)
  })
  
  parallel::clusterExport(
    cl,
    varlist = c(
      "calc_ccc", "add_ageing_error", "resolve_cpg_patterns",
      "compute_age_basis", "simulate_fish_methylation",
      "horvath_transform", "horvath_inv_transform", "beta_to_mval",
      "fit_predict_enet_opt", "score_cpgs_poly2", "fit_predict_mlp_opt",
      "run_single_replicate", "scenario_objects", "task_grid"
    ),
    envir = environment()
  )
  
  parallel::parLapplyLB(cl, seq_len(nrow(task_grid)), run_single_replicate)
}, finally = {
  parallel::stopCluster(cl)
})

elapsed <- round(as.numeric(difftime(Sys.time(), t_start, units = "secs")), 1)
message(sprintf("Simulation complete in %.1f seconds.", elapsed))

sim_grid <- bind_rows(results_list) %>%
  mutate(
    Trajectory   = factor(Trajectory, levels = names(trajectory_scenarios)),
    CpG_Signal   = factor(CpG_Signal, levels = names(cpg_scenarios)),
    Ageing_Error = factor(Ageing_Error, levels = names(error_scenarios)),
    Model        = factor(Model, levels = c("Elastic Net", "Neural Network (MLP)"))
  )

# Select which trajectory to display ("Non-Linear (Mixed Blend)" or "Linear Methylation")
active_traj <- "Non-Linear (Mixed Blend)"

# ------------------------------------------------------------------------------
# FIGURE 1: Elastic Net vs. Neural Network MAE Across Signal & Error Regimes
# ------------------------------------------------------------------------------
fig1_df <- sim_grid %>%
  dplyr::filter(Trajectory == active_traj) %>%
  pivot_longer(
    cols = c(Perceived_MAE, True_MAE),
    names_to = "Metric",
    values_to = "MAE"
  ) %>%
  group_by(Model, CpG_Signal, Ageing_Error, sample_size, Metric) %>%
  summarise(
    median_MAE = median(MAE),
    low_MAE    = quantile(MAE, 0.10),
    high_MAE   = quantile(MAE, 0.90),
    .groups    = "drop"
  ) %>%
  mutate(Metric = recode(Metric,
                         "Perceived_MAE" = "Perceived MAE (vs. Observed Age)",
                         "True_MAE"      = "True MAE (vs. Latent True Age)"
  ))

p1 <- ggplot(fig1_df, aes(x = sample_size, y = median_MAE, color = Model, fill = Model, linetype = Metric)) +
  geom_ribbon(
    data = dplyr::filter(fig1_df, Metric == "True MAE (vs. Latent True Age)"),
    aes(ymin = low_MAE, ymax = high_MAE),
    alpha = 0.12, color = NA
  ) +
  geom_line(linewidth = 0.95) +
  geom_point(size = 1.8) +
  facet_grid(Ageing_Error ~ CpG_Signal) +
  scale_x_continuous(breaks = c(25, 70, 134, 200, 300)) +
  scale_linetype_manual(values = c("True MAE (vs. Latent True Age)" = "solid",
                                   "Perceived MAE (vs. Observed Age)" = "dashed")) +
  labs(
    title = paste0("Figure 1: Elastic Net vs. Neural Network Error (", active_traj, ")"),
    subtitle = "Solid = True MAE (with 10th-90th percentile ribbons); Dashed = Perceived MAE against noisy otolith ages",
    x = "Training Sample Size (Number of Fish)",
    y = "Mean Absolute Error (Years)",
    color = "Algorithm", fill = "Algorithm", linetype = "Evaluation Target"
  ) +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom", legend.box = "vertical")

print(p1)

ggsave(
  filename = paste0("Figure1_Model_Comparison", active_traj, ".png"),
  plot = p1,
  width = 10,
  height = 7,
  dpi = 300,
  bg = "white"
)

# ------------------------------------------------------------------------------
# FIGURE 2: Apparent vs. True R-Squared (Elastic Net vs. Neural Network)
# ------------------------------------------------------------------------------
fig2_df <- sim_grid %>%
  dplyr::filter(Trajectory == active_traj, Ageing_Error == "Random Error (CV = 10%)") %>%
  pivot_longer(
    cols = c(Perceived_R2, True_R2),
    names_to = "R2_Type",
    values_to = "R2"
  ) %>%
  group_by(Model, CpG_Signal, sample_size, R2_Type) %>%
  summarise(
    median_R2 = median(R2),
    low_R2    = quantile(R2, 0.10),
    high_R2   = quantile(R2, 0.90),
    .groups   = "drop"
  ) %>%
  mutate(R2_Type = recode(R2_Type,
                          "Perceived_R2" = "Perceived R² (vs. Noisy Otolith Age)",
                          "True_R2"      = "True R² (vs. Latent Chronological Age)"
  ))

p2 <- ggplot(fig2_df, aes(x = sample_size, y = median_R2, color = Model, fill = Model, linetype = R2_Type)) +
  geom_ribbon(
    data = dplyr::filter(fig2_df, R2_Type == "True R² (vs. Latent Chronological Age)"),
    aes(ymin = low_R2, ymax = high_R2),
    alpha = 0.14, color = NA
  ) +
  geom_line(linewidth = 1.05) +
  geom_point(size = 2.0) +
  facet_wrap(~CpG_Signal, nrow = 1) +
  scale_y_continuous(limits = c(0, 1)) +
  scale_x_continuous(breaks = c(25, 70, 134, 200, 300)) +
  scale_linetype_manual(values = c("True R² (vs. Latent Chronological Age)" = "solid",
                                   "Perceived R² (vs. Noisy Otolith Age)" = "dashed")) +
  labs(
    title = paste0("Figure 2: True vs. Perceived R² (", active_traj, ")"),
    subtitle = "Evaluated under Random Otolith Error (CV = 10%) across sample sizes",
    x = "Training Sample Size (Number of Fish)",
    y = "Explained Variance (R²)",
    color = "Algorithm", fill = "Algorithm", linetype = "Evaluation Target"
  ) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "bottom", legend.box = "vertical")

print(p2)

ggsave(
  filename = paste0("Figure2b_True_R2", active_traj, ".png"),
  plot = p2,
  width = 10,
  height = 7,
  dpi = 300,
  bg = "white"
)

# ------------------------------------------------------------------------------
# FIGURE 2B: Apparent vs. True Lin's CCC (Elastic Net vs. Neural Network)
# ------------------------------------------------------------------------------
fig2b_df <- sim_grid %>%
  dplyr::filter(Trajectory == active_traj, Ageing_Error == "Random Error (CV = 10%)") %>%
  pivot_longer(
    cols = c(Perceived_CCC, True_CCC),
    names_to = "CCC_Type",
    values_to = "CCC"
  ) %>%
  group_by(Model, CpG_Signal, sample_size, CCC_Type) %>%
  summarise(
    median_CCC = median(CCC),
    low_CCC    = quantile(CCC, 0.10),
    high_CCC   = quantile(CCC, 0.90),
    .groups    = "drop"
  ) %>%
  mutate(CCC_Type = recode(CCC_Type,
                           "Perceived_CCC" = "Perceived Lin's CCC (vs. Noisy Otolith Age)",
                           "True_CCC"      = "True Lin's CCC (vs. Latent Chronological Age)"
  ))

p2b <- ggplot(fig2b_df, aes(x = sample_size, y = median_CCC, color = Model, fill = Model, linetype = CCC_Type)) +
  geom_ribbon(
    data = dplyr::filter(fig2b_df, CCC_Type == "True Lin's CCC (vs. Latent Chronological Age)"),
    aes(ymin = low_CCC, ymax = high_CCC),
    alpha = 0.14, color = NA
  ) +
  geom_line(linewidth = 1.05) +
  geom_point(size = 2.0) +
  facet_wrap(~CpG_Signal, nrow = 1) +
  scale_y_continuous(limits = c(0, 1)) +
  scale_x_continuous(breaks = c(25, 70, 134, 200, 300)) +
  scale_linetype_manual(values = c("True Lin's CCC (vs. Latent Chronological Age)" = "solid",
                                   "Perceived Lin's CCC (vs. Noisy Otolith Age)" = "dashed")) +
  labs(
    title = paste0("Figure 2B: True vs. Perceived Lin's CCC (", active_traj, ")"),
    subtitle = "Evaluated under Random Otolith Error (CV = 10%) across sample sizes",
    x = "Training Sample Size (Number of Fish)",
    y = "Lin's Concordance Correlation (ρc)",
    color = "Algorithm", fill = "Algorithm", linetype = "Evaluation Target"
  ) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "bottom", legend.box = "vertical")

print(p2b)

ggsave(
  filename = paste0("Figure2b_True_CCC", active_traj, ".png"),
  plot = p2b,
  width = 10,
  height = 7,
  dpi = 300,
  bg = "white"
)

# ------------------------------------------------------------------------------
# FIGURE 3: Number of Selected CpG Predictors vs. Sample Size (Elastic Net)
# ------------------------------------------------------------------------------
fig3_df <- sim_grid %>%
  dplyr::filter(Trajectory == active_traj, Model == "Elastic Net") %>%
  group_by(CpG_Signal, Ageing_Error, sample_size) %>%
  summarise(
    median_CpGs = median(Selected_CpGs),
    low_CpGs    = quantile(Selected_CpGs, 0.10),
    high_CpGs   = quantile(Selected_CpGs, 0.90),
    .groups     = "drop"
  )

p3 <- ggplot(fig3_df, aes(x = sample_size, y = median_CpGs, color = CpG_Signal, fill = CpG_Signal)) +
  geom_ribbon(aes(ymin = low_CpGs, ymax = high_CpGs), alpha = 0.12, color = NA) +
  geom_line(linewidth = 1.0) +
  geom_point(size = 2.0) +
  facet_wrap(~Ageing_Error, nrow = 1) +
  scale_x_continuous(breaks = c(25, 70, 134, 200, 300)) +
  labs(
    title = paste0("Figure 3: Number of CpG Sites Retained by Elastic Net (", active_traj, ")"),
    subtitle = "Reflects joint CV tuning of alpha, Beta vs. M-values, and Horvath age transformation",
    x = "Training Sample Size (Number of Fish)",
    y = "Number of Selected CpG Sites",
    color = "Panel Quality", fill = "Panel Quality"
  ) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "bottom", legend.direction = "vertical")

print(p3)

ggsave(
  filename = paste0("Figure3_number_cpg_sites", active_traj, ".png"),
  plot = p3,
  width = 10,
  height = 7,
  dpi = 300,
  bg = "white"
)

# ------------------------------------------------------------------------------
# FIGURE 4: Minimum Sample Size Required for Target Accuracy (Model Comparison)
# ------------------------------------------------------------------------------
target_mae <- 1.25  # Target true chronological error threshold (in years)

fig4_df <- sim_grid %>%
  dplyr::filter(Trajectory == active_traj) %>%
  group_by(Model, CpG_Signal, Ageing_Error, sample_size) %>%
  summarise(median_True_MAE = median(True_MAE), .groups = "drop") %>%
  group_by(Model, CpG_Signal, Ageing_Error) %>%
  summarise(
    min_N = ifelse(
      any(median_True_MAE <= target_mae),
      min(sample_size[median_True_MAE <= target_mae]),
      NA_real_
    ),
    .groups = "drop"
  ) %>%
  mutate(
    label_txt = ifelse(is.na(min_N), ">300", paste0(min_N)),
    plot_N    = ifelse(is.na(min_N), 320, min_N),
    reached   = !is.na(min_N)
  )

p4 <- ggplot(fig4_df, aes(x = CpG_Signal, y = plot_N, fill = Model, alpha = reached)) +
  geom_col(position = position_dodge(width = 0.78), width = 0.70) +
  geom_text(
    aes(label = label_txt, group = Model),
    position = position_dodge(width = 0.78),
    vjust = -0.4, size = 3.0, fontface = "bold"
  ) +
  facet_wrap(~Ageing_Error, nrow = 1) +
  scale_alpha_manual(values = c("TRUE" = 1.0, "FALSE" = 0.35), guide = "none") +
  scale_y_continuous(limits = c(0, 365), breaks = c(0, 70, 134, 200, 300)) +
  labs(
    title = paste0("Figure 4: Minimum Sample Size for True MAE ≤ ", target_mae, " Yrs (", active_traj, ")"),
    subtitle = "Faded bars (>300) fail to reach target accuracy within the tested sample size range",
    x = "CpG Panel Signal Strength",
    y = "Minimum Required Training Sample Size",
    fill = "Algorithm"
  ) +
  theme_minimal(base_size = 11) +
  theme(axis.text.x = element_text(angle = 20, hjust = 1), legend.position = "bottom")

print(p4)

ggsave(
  filename = paste0("Figure4_Min_Sample_Size", active_traj, ".png"),
  plot = p4,
  width = 10,
  height = 7,
  dpi = 300,
  bg = "white"
)

# ------------------------------------------------------------------------------
# FIGURE 5: Direct Trajectory Comparison (Linear vs. Non-Linear Methylation)
# ------------------------------------------------------------------------------
fig5_df <- sim_grid %>%
  dplyr::filter(Ageing_Error == "Random Error (CV = 10%)") %>%
  group_by(Trajectory, Model, CpG_Signal, sample_size) %>%
  summarise(
    median_True_MAE = median(True_MAE),
    low_MAE         = quantile(True_MAE, 0.10),
    high_MAE        = quantile(True_MAE, 0.90),
    .groups         = "drop"
  )

p5 <- ggplot(fig5_df, aes(x = sample_size, y = median_True_MAE, color = Model, fill = Model)) +
  geom_ribbon(aes(ymin = low_MAE, ymax = high_MAE), alpha = 0.14, color = NA) +
  geom_line(linewidth = 1.05) +
  geom_point(size = 2.0) +
  facet_grid(Trajectory ~ CpG_Signal) +
  scale_x_continuous(breaks = c(25, 70, 134, 200, 300)) +
  labs(
    title = "Figure 5: Linear vs. Non-Linear Methylation — Elastic Net vs. Neural Network (MLP)",
    subtitle = "Evaluated under Random Otolith Error (CV = 10%)",
    x = "Training Sample Size (Number of Fish)",
    y = "True Mean Absolute Error (Years)",
    color = "Algorithm", fill = "Algorithm"
  ) +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom")

print(p5)

ggsave(
  filename = paste0("Figure5_Linear_v_nonlinear_", active_traj, ".png"),
  plot = p5,
  width = 10,
  height = 7,
  dpi = 300,
  bg = "white"
)

# ------------------------------------------------------------------------------
# 6. Multi-Metric Synthesis: Joint Pass/Fail Gates & Composite Desirability
# ------------------------------------------------------------------------------
desire_smaller <- function(x, ideal, unacc) {
  pmin(1, pmax(0, (unacc - x) / (unacc - ideal)))
}
desire_larger <- function(x, ideal, unacc) {
  pmin(1, pmax(0, (x - unacc) / (ideal - unacc)))
}

eval_summary <- sim_grid %>%
  dplyr::filter(Trajectory == active_traj) %>%
  group_by(Model, CpG_Signal, Ageing_Error, sample_size) %>%
  summarise(
    med_True_MAE   = median(True_MAE),
    p90_True_MAE   = quantile(True_MAE, 0.90),
    med_True_CCC   = median(True_CCC),
    abs_med_Bias   = abs(median(True_Bias)),
    perception_gap = median(True_MAE - Perceived_MAE),
    med_CpGs       = median(Selected_CpGs),
    .groups        = "drop"
  ) %>%
  mutate(
    d_mae       = desire_smaller(med_True_MAE, ideal = 0.50, unacc = 2.50),
    d_stability = desire_smaller(p90_True_MAE, ideal = 0.75, unacc = 3.25),
    d_ccc       = desire_larger(med_True_CCC,  ideal = 0.96, unacc = 0.65),
    d_bias      = desire_smaller(abs_med_Bias, ideal = 0.05, unacc = 1.00),
    Desirability = (d_mae * d_stability * d_ccc * d_bias)^(1 / 4),
    Passes_All_Gates = (
      med_True_MAE <= 1.25 &
        p90_True_MAE <= 1.60 &
        med_True_CCC >= 0.88 &
        abs_med_Bias <= 0.30
    )
  )

joint_min_n <- eval_summary %>%
  group_by(Model, CpG_Signal, Ageing_Error) %>%
  summarise(
    Min_N_All_Gates = ifelse(
      any(Passes_All_Gates),
      min(sample_size[Passes_All_Gates]),
      NA_real_
    ),
    Max_Desirability = round(max(Desirability), 3),
    .groups = "drop"
  )

print(joint_min_n)

p6 <- ggplot(eval_summary, aes(x = factor(sample_size), y = Model, fill = Desirability)) +
  geom_tile(color = "white", linewidth = 0.6) +
  geom_text(
    aes(label = ifelse(Passes_All_Gates, sprintf("%.2f*", Desirability), sprintf("%.2f", Desirability))),
    size = 3.1, fontface = "bold",
    color = ifelse(eval_summary$Desirability > 0.55, "white", "gray15")
  ) +
  facet_grid(Ageing_Error ~ CpG_Signal) +
  scale_fill_viridis_c(option = "mako", limits = c(0, 1), name = "Composite\nDesirability") +
  labs(
    title = paste0("Figure 6: Multi-Metric Desirability Scorecard (", active_traj, ")"),
    subtitle = "Values range 0-1 (geometric mean); asterisk (*) denotes passing all 4 simultaneous quality gates",
    x = "Training Sample Size (Number of Fish)",
    y = NULL
  ) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "right")

print(p6)

ggsave(
  filename = paste0("Figure6_Desirability_", active_traj, ".png"),
  plot = p6,
  width = 10,
  height = 7,
  dpi = 300,
  bg = "white"
)

save.image("G:/My Drive/Research/Epigenetics Simulation/Epigentic_Clock_Best_Practices_Simulation_Repo/R/workspace_epigentic_sim.RData")