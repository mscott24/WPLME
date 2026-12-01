# run_simulations_full.R
# Author: Matthew R. Scott
#
# To run:
#   source("run_simulations.R")
#   run_simulations()
#
# Results are written to ~/data/simulation_results. Matching condition checkpoints
# are reused when the script is run again.

source(file.path("functions", "functions.R"))

simulation_scenarios <- function() {
  base <- list(N = 200, times = 0:6, dropout = 0.15, jitter = 0,
               beta = c(0, -1, 0, 0.30),
               Psi = matrix(c(0.50, 0.05, 0.05, 0.16), 2, 2),
               sigma_sq_ep = 0.50, eta = c(log(0.75), log(0.70)),
               wp_random = ~ t | Patient, wp_diffusion = ~ covar)
  scenario <- function(id, label, ...) {
    s <- modifyList(base, c(list(id = id, label = label), list(...)))
    for (name in c("wp_random", "wp_diffusion"))
      environment(s[[name]]) <- baseenv()
    s
  }
  list(
    scenario(1, "Large trial", N = 400, times = 0:12, dropout = 0.30),
    scenario(2, "Moderate trial with long follow-up", times = 0:12, dropout = 0.30),
    scenario(3, "Moderate trial with short follow-up"),
    scenario(4, "Small trial with short follow-up", N = 100),
    scenario(5, "Irregular visits", jitter = 0.30),
    scenario(6, "Higher reference diffusion variance rate", eta = c(log(1.50), base$eta[2])),
    scenario(7, "Higher random slope variance",
             Psi = matrix(c(0.50, 0.075, 0.075, 0.36), 2, 2)),
    scenario(8, "Null treatment effect on diffusion", eta = c(base$eta[1], 0)),
    scenario(9, "Arm-specific random slope and measurement error variances",
             eta = c(base$eta[1], 0),
             Psi = matrix(c(0.50, 0.05, 0.05, 0.24), 2, 2),
             Psi_treatment = matrix(c(0.50, 0.05, 0.05, 0.08), 2, 2),
             sigma_sq_ep = 0.75, sigma_sq_ep_treatment = 0.25),
    scenario(10, "LME-generated data", eta = numeric(0),
             wp_random = ~ 1 | Patient, wp_diffusion = ~ 1),
    scenario(11, "Random intercept plus Wiener-generated data", Psi = matrix(0.50, 1, 1),
             eta = log(1.06), wp_random = ~ 1 | Patient, wp_diffusion = ~ 1)
  )
}

# Independent Bern(0.5) treatment; Gaussian random effects; Wiener
# increments with variance exp(eta_0 + eta_1*covar)*dt; independent error.
# Exponential dropout has P(dropout by planned final time)=s$dropout.
# Baseline is always retained. Time units are months, not visit indices.
simulate_data <- function(s, seed) {
  set.seed(seed)
  do.call(rbind, lapply(seq_len(s$N), function(i) {
    t <- s$times
    if (s$jitter > 0) t[-1] <- sort(t[-1] + runif(length(t) - 1, -s$jitter, s$jitter))
    a <- rbinom(1, 1, 0.5)
    Psi <- if (a == 1 && !is.null(s$Psi_treatment)) s$Psi_treatment else s$Psi
    error_variance <- if (a == 1 && !is.null(s$sigma_sq_ep_treatment)) {
      s$sigma_sq_ep_treatment
    } else {
      s$sigma_sq_ep
    }
    u <- drop(rnorm(nrow(Psi)) %*% chol(Psi))
    random <- u[1] + if (length(u) == 2) u[2] * t else 0
    wiener <- rep(0, length(t))
    if (length(s$eta)) {
      variance <- exp(s$eta[1] + if (length(s$eta) == 2) s$eta[2] * a else 0)
      wiener <- cumsum(rnorm(length(t), sd = sqrt(variance * c(t[1], diff(t)))))
    }
    y <- s$beta[1] + s$beta[2] * t + s$beta[3] * a + s$beta[4] * t * a +
      random + wiener + rnorm(length(t), sd = sqrt(error_variance))
    dropout_time <- if (s$dropout > 0) rexp(1, -log(1 - s$dropout) / max(s$times)) else Inf
    if (dropout_time > max(s$times)) dropout_time <- Inf
    keep <- t <= dropout_time
    keep[1] <- TRUE
    data.frame(Patient = i, t = t[keep], covar = a, Y = y[keep])
  }))
}

# Truths refer to the generating model. S10 has no finite true eta_0. For S9,
# the fitted common slope and error variances have no single generating value.
parameter_truth <- function(s) {
  Psi <- matrix(0, 2, 2)
  Psi[seq_len(nrow(s$Psi)), seq_len(ncol(s$Psi))] <- s$Psi
  c(setNames(s$beta, paste0("beta_", 0:3)),
    eta_0 = if (length(s$eta)) s$eta[1] else NA_real_,
    eta_1 = if (length(s$eta) == 2) s$eta[2] else NA_real_,
    psi_00 = Psi[1, 1], psi_10 = Psi[2, 1],
    psi_11 = if (is.null(s$Psi_treatment)) Psi[2, 2] else NA_real_,
    sigma_sq_ep = if (is.null(s$sigma_sq_ep_treatment)) s$sigma_sq_ep else NA_real_,
    Delta_Y_tstar = max(s$times) * s$beta[4],
    R_diff = if (length(s$eta) == 2) exp(s$eta[2]) else NA_real_)
}

fit_terms <- function(s, model) {
  c(paste0("beta_", 0:3),
    if (model == "WP") paste0("eta_", seq_len(if (s$id %in% 10:11) 1 else 2) - 1),
    "psi_00", if (model == "LME" || !s$id %in% 10:11) c("psi_10", "psi_11"),
    "sigma_sq_ep", "Delta_Y_tstar", if (model == "WP" && !s$id %in% 10:11) "R_diff")
}

# Wald tests of fixed effects, log-diffusion coefficients, and the RE cov
# have null value 0. R_diff has null value 1. eta_0=0 means diffusion variance
# equals 1, not absence of diffusion. 
test_null <- function(term) {
  out <- rep(NA_real_, length(term))
  out[grepl("^beta_|^eta_", term) | term == "Delta_Y_tstar"] <- 0
  out[term == "R_diff"] <- 1
  out
}

extract_estimates <- function(fit, s, model, alpha) {
  beta_names <- c("(Intercept)" = "beta_0", t = "beta_1", covar = "beta_2",
                  "t:covar" = "beta_3")
  parts <- lapply(c("fixed", "diffusion", "variance"), function(component) {
    b <- coef(fit, component = component)
    if (!length(b)) return(NULL)
    se <- sqrt(diag(vcov(fit, component = component)))
    ci <- confint(fit, component = component, level = 1 - alpha)
    term <- switch(component,
                   fixed = unname(beta_names[names(b)]),
                   diffusion = paste0("eta_", seq_along(b) - 1),
                   variance = c("psi_00", if (fit$q == 2) c("psi_10", "psi_11"), "sigma_sq_ep"))
    data.frame(term = term, estimate = unname(b), se = unname(se),
               lcl = ci[, 1], ucl = ci[, 2], row.names = NULL)
  })
  z <- do.call(rbind, parts)
  delta <- z[z$term == "beta_3", ]
  delta$term <- "Delta_Y_tstar"
  delta[c("estimate", "se", "lcl", "ucl")] <- delta[c("estimate", "se", "lcl", "ucl")] * max(s$times)
  z <- rbind(z, delta)
  if (fit$r == 2) {
    ratio <- z[z$term == "eta_1", ]
    ratio$term <- "R_diff"
    ratio$se <- exp(ratio$estimate) * ratio$se
    ratio[c("estimate", "lcl", "ucl")] <- exp(ratio[c("estimate", "lcl", "ucl")])
    z <- rbind(z, ratio)
  }
  z$true_value <- unname(parameter_truth(s)[z$term])
  z$null_value <- test_null(z$term)
  z$p_value <- 2 * pnorm(-abs((z$estimate - z$null_value) / z$se))
  z$p_value[!is.finite(z$se) | z$se <= 0] <- NA_real_
  z$p_value[z$term == "R_diff"] <- z$p_value[z$term == "eta_1"]
  z
}

fit_dataset <- function(dat, s, model, alpha) {
  warnings <- character(0)
  error <- ""
  fit <- tryCatch(withCallingHandlers({
    q <- if (model == "WP" && s$id %in% 10:11) 1 else 2
    r <- if (model == "LME") 0 else if (s$id %in% 10:11) 1 else 2
    # Fixed, truth-independent initial values, shared across scenarios.
    start <- list(eta = rep(0, r),
                  Psi = if (q == 1) matrix(0.25, 1, 1) else diag(c(0.25, 0.10)),
                  sigma_sq_ep = 0.25)
    if (model == "WP") {
      random_formula <- s$wp_random
      diffusion_formula <- s$wp_diffusion
    } else {
      random_formula <- ~ t | Patient
      diffusion_formula <- NULL
    }
    WPLME(fixed = Y ~ t * covar, data = dat, random = random_formula,
          diffusion = diffusion_formula, time = ~ t, start = start)
  }, warning = function(w) {
    warnings <<- c(warnings, conditionMessage(w)); invokeRestart("muffleWarning")
  }), error = function(e) {error <<- conditionMessage(e); NULL})
  valid <- !is.null(fit) && fit$opt$convergence == 0 &&
    all(is.finite(c(fit$beta, fit$eta, fit$Psi, fit$sigma_sq_ep, fit$logLik)))
  terms <- fit_terms(s, model)
  estimates <- data.frame(term = terms, estimate = NA_real_, se = NA_real_,
                          lcl = NA_real_, ucl = NA_real_,
                          true_value = unname(parameter_truth(s)[terms]),
                          null_value = test_null(terms), p_value = NA_real_)
  if (valid) estimates <- extract_estimates(fit, s, model, alpha)
  estimates$fit_ok <- valid
  status <- data.frame(fit_ok = valid,
                       convergence = if (is.null(fit)) NA_integer_ else fit$opt$convergence,
                       hessian_ok = if (is.null(fit)) FALSE else all(is.finite(fit$vcov_theta)),
                       n_obs = nrow(dat), n_patients = length(unique(dat$Patient)),
                       logLik = if (valid) fit$logLik else NA_real_,
                       AIC = if (valid) AIC(fit) else NA_real_, BIC = if (valid) BIC(fit) else NA_real_,
                       warnings = paste(unique(warnings), collapse = " | "), error = error)
  list(estimates = estimates, status = status)
}

run_condition <- function(s, condition, n_sim, alpha, base_seed, output_dir, overwrite) {
  seed <- base_seed + 100 * s$id + match(condition, c("main", "mean_null", "diffusion_null"))
  settings <- list(code_version = 2, scenario = s, condition = condition,
                   n_sim = n_sim, alpha = alpha, seed = seed)
  settings$scenario$run_mean_null <- NULL
  file <- file.path(output_dir, sprintf("scenario_%02d_%s.rds", s$id, condition))
  if (file.exists(file) && !overwrite) {
    cached <- readRDS(file)
    # Older Scenario 9 checkpoints included this scheduling flag in their settings.
    cached$settings$scenario$run_mean_null <- NULL
    if (!identical(cached$settings, settings))
      stop("Checkpoint settings changed: ", file, ". Use a new directory or overwrite=TRUE.")
    message("Reusing S", s$id, " ", condition)
    return(cached)
  }
  set.seed(seed)
  seeds <- sample.int(.Machine$integer.max, n_sim)
  estimates <- status <- vector("list", 2 * n_sim)
  for (b in seq_len(n_sim)) {
    dat <- simulate_data(s, seeds[b])
    for (model in c("WP", "LME")) {
      k <- 2 * (b - 1) + match(model, c("WP", "LME"))
      fit <- fit_dataset(dat, s, model, alpha)
      key <- data.frame(scenario = s$id, label = s$label, condition = condition,
                        model = model, replicate = b, seed = seeds[b])
      estimates[[k]] <- cbind(key, fit$estimates)
      status[[k]] <- cbind(key, fit$status)
    }
    if (b %in% ceiling(n_sim * c(0.25, 0.50, 0.75, 1))) {
      message("S", s$id, " ", condition, ": ", b, "/", n_sim,
              " (", round(100 * b / n_sim), "%)")
    }
  }
  result <- list(settings = settings, estimates = do.call(rbind, estimates),
                 status = do.call(rbind, status))
  saveRDS(result, file)
  result
}

safe_mean <- function(x) if (length(x)) mean(x) else NA_real_

summarize_performance <- function(estimates, alpha) {
  groups <- split(estimates, interaction(estimates[c("scenario", "condition", "model", "term")], drop = TRUE))
  do.call(rbind, lapply(groups, function(z) {
    truth <- z$true_value[1]
    null <- z$null_value[1]
    good <- z$fit_ok & is.finite(z$estimate)
    ci_ok <- good & is.finite(z$lcl) & is.finite(z$ucl) & z$lcl <= z$ucl
    test_ok <- good & is.finite(z$se) & z$se > 0 & is.finite(z$p_value) & is.finite(null)
    x <- z$estimate[good]
    empirical_sd <- if (length(x) > 1) sd(x) else NA_real_
    bias <- safe_mean(x) - truth
    rate <- safe_mean(z$p_value[test_ok] < alpha)
    is_null <- is.finite(truth) && is.finite(null) && abs(truth - null) < 1e-12
    has_target <- is.finite(truth) && is.finite(null)
    cbind(z[1, c("scenario", "label", "condition", "model", "term")],
          data.frame(true_value = truth, null_value = null, n_attempted = nrow(z),
                     n_est = sum(good), n_ci = sum(ci_ok), n_test = sum(test_ok),
                     mean = safe_mean(x), sd = empirical_sd, bias = bias,
                     standardized_bias = if (is.finite(empirical_sd) && empirical_sd > 0) bias / empirical_sd else NA_real_,
                     relative_bias_pct = if (is.finite(truth) && truth != 0) 100 * bias / truth else NA_real_,
                     rmse = if (is.finite(truth)) sqrt(safe_mean((x - truth)^2)) else NA_real_,
                     mean_model_se = safe_mean(z$se[good & is.finite(z$se)]),
                     coverage = if (is.finite(truth)) safe_mean(z$lcl[ci_ok] <= truth & truth <= z$ucl[ci_ok]) else NA_real_,
                     mean_ci_width = safe_mean(z$ucl[ci_ok] - z$lcl[ci_ok]),
                     rejection_rate = rate, power = if (has_target && !is_null) rate else NA_real_,
                     type1_error = if (has_target && is_null) rate else NA_real_,
                     mcse_rejection = if (sum(test_ok)) sqrt(rate * (1 - rate) / sum(test_ok)) else NA_real_))
  }))
}

# Compare models only when BOTH fits on the same generated dataset are valid.
summarize_selection <- function(status) {
  groups <- split(status, interaction(status[c("scenario", "condition")], drop = TRUE))
  do.call(rbind, lapply(groups, function(z) {
    wp <- z[z$model == "WP" & z$fit_ok, c("replicate", "AIC", "BIC")]
    lme <- z[z$model == "LME" & z$fit_ok, c("replicate", "AIC", "BIC")]
    paired <- merge(wp, lme, by = "replicate", suffixes = c("_WP", "_LME"))
    do.call(rbind, lapply(c("AIC", "BIC"), function(criterion) {
      delta <- paired[[paste0(criterion, "_WP")]] - paired[[paste0(criterion, "_LME")]]
      cbind(z[1, c("scenario", "label", "condition")],
            data.frame(criterion = criterion, n_pairs = length(delta),
                       wp_selected = sum(delta < -1e-8), lme_selected = sum(delta > 1e-8),
                       ties = sum(abs(delta) <= 1e-8), wp_pct = 100 * safe_mean(delta < -1e-8),
                       lme_pct = 100 * safe_mean(delta > 1e-8), mean_wp_minus_lme = safe_mean(delta)))
    }))
  }))
}

run_simulations <- function(n_sim = 1000, scenario_ids = 1:11, alpha = 0.05,
                            base_seed = 2026, output_dir = file.path("data", "simulation_results"),
                            run_null = TRUE, overwrite = FALSE) {
  scenarios <- simulation_scenarios()
  stopifnot(length(n_sim) == 1, is.finite(n_sim), n_sim >= 1, n_sim == as.integer(n_sim),
            length(alpha) == 1, is.finite(alpha), alpha > 0, alpha < 1,
            length(scenario_ids) > 0, all(scenario_ids %in% seq_along(scenarios)),
            !anyDuplicated(scenario_ids))
  scenarios <- scenarios[scenario_ids]
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  scenario_table <- do.call(rbind, lapply(scenarios, function(s) {
    cbind(data.frame(scenario = s$id, label = s$label, N = s$N,
                     t_star = max(s$times), planned_visits = length(s$times), dropout = s$dropout,
                     visit_jitter = s$jitter),
          as.data.frame(as.list(parameter_truth(s))))
  }))
  stratified_rows <- which(vapply(scenarios, function(s) !is.null(s$Psi_treatment), logical(1)))
  if (length(stratified_rows)) {
    scenario_table$psi_11_reference <- scenario_table$psi_11_treatment <- NA_real_
    scenario_table$sigma_sq_ep_reference <- scenario_table$sigma_sq_ep_treatment <- NA_real_
    for (i in stratified_rows) {
      s <- scenarios[[i]]
      scenario_table$psi_11_reference[i] <- s$Psi[2, 2]
      scenario_table$psi_11_treatment[i] <- s$Psi_treatment[2, 2]
      scenario_table$sigma_sq_ep_reference[i] <- s$sigma_sq_ep
      scenario_table$sigma_sq_ep_treatment[i] <- s$sigma_sq_ep_treatment
    }
  }
  results <- list()
  for (s in scenarios) {
    # Scenarios 8 and 9 already have a null diffusion effect in their main condition.
    conditions <- c("main", if (run_null) "mean_null",
                    if (run_null && length(s$eta) == 2 && s$eta[2] != 0) "diffusion_null")
    for (condition in conditions) {
      dgm <- s
      if (condition == "mean_null") dgm$beta[4] <- 0
      if (condition == "diffusion_null") dgm$eta[2] <- 0
      results[[length(results) + 1]] <- run_condition(
        dgm, condition, n_sim, alpha, base_seed, output_dir, overwrite)
    }
  }
  estimates <- do.call(rbind, lapply(results, `[[`, "estimates"))
  status <- do.call(rbind, lapply(results, `[[`, "status"))
  performance <- summarize_performance(estimates, alpha)
  performance$alpha <- alpha
  performance$se_ratio <- with(performance,
                               ifelse(is.finite(sd) & sd > 0, mean_model_se / sd, NA_real_))
  performance$mcse_coverage <- with(performance, sqrt(coverage * (1 - coverage) / n_ci))
  tests <- performance[is.finite(performance$null_value), ]
  selection <- summarize_selection(status)
  tables <- list(scenario_table = scenario_table, performance = performance, tests = tests,
                 model_selection = selection, fit_status = status)
  for (name in names(tables))
    write.csv(tables[[name]], file.path(output_dir, paste0(name, ".csv")), row.names = FALSE)
  writeLines(capture.output(sessionInfo()), file.path(output_dir, "sessionInfo.txt"))
  focus <- tests[tests$term %in% c("beta_3", "eta_1"),
                 c("scenario", "condition", "model", "term", "n_test", "power", "type1_error")]
  print(focus, row.names = FALSE)
  message("Results saved in ", normalizePath(output_dir))
  invisible(tables)
}

if (sys.nframe() == 0) {
  run_simulations()
}
