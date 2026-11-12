# functions.R
# Author: Matthew Scott
# 
# Run a Wiener process mixed-effects model
# 
# To run:
# source("functions.R")
# fit <- WPLME(Y ~ t * covar, data = dat, random = ~ t | Patient,
#              diffusion = ~ covar, time = ~ t)
# 
# Notes: 
# -User can use: summary(fit), confint(fit), AIC(fit), and predict(fit, level = 0)
# -Diffusion covariates must be constant within patient for this current version 
# -All returned row-level quantities follow the retained data (fit$rows)
# -na.omit is default

.wp_unpack <- function(theta, q, r) {
  L <- matrix(0, q, q)
  if (q) {
    L[lower.tri(L, diag = TRUE)] <- theta[r + seq_len(q * (q + 1) / 2)]
    diag(L) <- exp(diag(L))
  }
  list(eta = theta[seq_len(r)], Psi = tcrossprod(L),
       sigma_sq_ep = exp(tail(theta, 1)))
}

.wp_pack <- function(eta, Psi, sigma_sq_ep) {
  L <- if (nrow(Psi)) t(chol(Psi)) else Psi
  if (nrow(L)) diag(L) <- log(diag(L))
  c(eta, L[lower.tri(L, diag = TRUE)], log(sigma_sq_ep))
}

.wp_solve <- function(R, b) backsolve(R, forwardsolve(t(R), b))

.wp_cov <- function(s, par) {
  V <- diag(par$sigma_sq_ep, length(s$y))
  if (ncol(s$Z)) V <- V + s$Z %*% par$Psi %*% t(s$Z)
  if (length(par$eta)) V <- V + exp(sum(s$g * par$eta)) * s$K
  V
}

# Redo failed covariance factorizations with a small diagonal regularization.
.wp_cov_chol <- function(s, par) {
  V <- .wp_cov(s, par)
  tryCatch(chol(V), error = function(e) {
    diag(V) <- diag(V) + 1e-8 * mean(diag(V))
    chol(V)
  })
}

# Profile out beta; factor each patient's covariance only once per evaluation.
.wp_profile <- function(theta, subjects, q, r, details = FALSE) {
  tryCatch({
    par <- .wp_unpack(theta, q, r)
    W <- lapply(subjects, function(s) {
      R <- .wp_cov_chol(s, par)
      list(w = forwardsolve(t(R), cbind(s$X, s$y)),
           ld = 2 * sum(log(diag(R))))
    })
    p <- ncol(subjects[[1]]$X)
    A <- Reduce(`+`, lapply(W, function(z) crossprod(z$w[, seq_len(p), drop = FALSE])))
    b <- Reduce(`+`, lapply(W, function(z)
      crossprod(z$w[, seq_len(p), drop = FALSE], z$w[, p + 1])))
    R <- chol(A)
    beta <- drop(.wp_solve(R, b))
    quad <- sum(vapply(W, function(z)
      sum((z$w[, p + 1] - z$w[, seq_len(p), drop = FALSE] %*% beta)^2), 0.0))
    n <- sum(vapply(subjects, function(s) length(s$y), 0L))
    nll <- (sum(vapply(W, `[[`, 0.0, "ld")) + quad + n * log(2 * pi)) / 2
    if (!is.finite(nll)) stop("Non-finite likelihood")
    if (details) list(nll = nll, beta = beta, Vbeta = chol2inv(R), par = par) else nll
  }, error = function(e) if (details) stop(conditionMessage(e)) else 1e100)
}

# fixed: Y ~ t * treatment; random: ~ t | id (one grouping level).
# start: optional list(eta = ..., Psi = ..., sigma_sq_ep = ...).
# hessian = FALSE skips uncertainty calculations during exploratory fitting.
WPLME <- function(fixed, data, random = ~ 1 | Patient, diffusion = ~ 1,
                  time = ~ t, start = NULL, na.action = na.omit,
                  control = list(), hessian = TRUE) {
  cl <- match.call()
  if (!inherits(fixed, "formula") || length(fixed) != 3L)
    stop("fixed must be a two-sided formula.")
  if (!inherits(random, "formula") || length(random) != 2L ||
      !is.call(random[[2]]) || !identical(random[[2]][[1]], as.name("|")) ||
      !is.symbol(random[[2]][[3]])) stop("Use random = ~ terms | id, with one grouping column.")
  if (!inherits(time, "formula") || length(time) != 2L)
    stop("time must be a one-sided formula, such as ~ t.")
  if (!is.null(diffusion) && (!inherits(diffusion, "formula") || length(diffusion) != 2L))
    stop("diffusion must be a one-sided formula or NULL.")
  group <- as.character(random[[2]][[3]])
  zform <- as.formula(call("~", random[[2]][[2]]), env = environment(random))
  data <- as.data.frame(data)
  if (!group %in% names(data)) stop("Grouping column is missing from data.")
  forms <- list(fixed, zform, time)
  if (!is.null(diffusion)) forms <- c(forms, list(diffusion))
  frames <- Filter(function(x) ncol(x) > 0L,
                   lapply(forms, model.frame, data = data, na.action = na.pass))
  ok <- do.call(complete.cases, c(frames, list(data[[group]])))
  rows <- match.fun(na.action)(data.frame(row = seq_len(nrow(data)),
                                          missing = ifelse(ok, 0, NA_real_)))$row
  if (!length(rows) || any(!ok[rows])) stop("No usable observations, or na.action retained missing data.")
  data <- data[rows, , drop = FALSE]
  frame <- function(f) model.frame(f, data, na.action = na.fail, drop.unused.levels = TRUE)
  xf <- frame(fixed)
  zf <- frame(zform)
  tf <- frame(time)
  if (!is.null(model.offset(xf))) stop("Offsets are not supported.")
  X <- model.matrix(fixed, xf)
  Z <- model.matrix(zform, zf)
  y <- model.response(xf)
  ti <- tf[[1]]
  G <- if (is.null(diffusion)) matrix(0, nrow(data), 0) else model.matrix(diffusion, frame(diffusion))
  p <- ncol(X)
  q <- ncol(Z)
  r <- ncol(G)
  if (!is.numeric(y) || !is.null(dim(y)) || ncol(tf) != 1L || !is.numeric(ti))
    stop("Use one numeric response and one numeric time variable.")
  if (any(!is.finite(c(y, ti, X, Z, G))) || (r && any(ti < 0)))
    stop("Model inputs must be finite; Wiener times must be nonnegative.")
  if (!p || nrow(X) <= p || qr(X)$rank < p) stop("Fixed-effects design must have full rank and n > p.")
  if (!is.null(diffusion) && !r) stop("Use diffusion = NULL to omit Wiener diffusion.")
  indices <- split(seq_along(y), as.character(data[[group]]))
  if (q && length(indices) < 2L) stop("Random effects require at least two subjects.")
  subjects <- lapply(indices, function(i) {
    if (r && any(abs(sweep(G[i, , drop = FALSE], 2, G[i[1], ], `-`)) > 1e-10))
      stop("Diffusion covariates must be constant within each subject.")
    list(i = i, y = y[i], X = X[i, , drop = FALSE], Z = Z[i, , drop = FALSE],
         t = ti[i], g = if (r) G[i[1], ] else numeric(0), K = outer(ti[i], ti[i], pmin))
  })
  if (r && qr(G[vapply(indices, `[`, 0L, 1L), , drop = FALSE])$rank < r)
    stop("Diffusion design must have full rank across subjects.")
  v <- max(mean(lm.fit(X, y)$residuals^2), 1e-4)
  eta <- if (r) drop(qr.solve(G, rep(log(v / max(max(ti), 1)), length(y)))) else numeric(0)
  Psi <- if (q) diag(v / pmax(colMeans(Z^2), 1), q) else matrix(0, 0, 0)
  initial <- modifyList(list(eta = eta, Psi = Psi, sigma_sq_ep = v / 2),
                        if (is.null(start)) list() else start)
  if (length(initial$eta) != r || !identical(dim(initial$Psi), c(q, q)) ||
      any(!is.finite(c(initial$eta, initial$Psi, initial$sigma_sq_ep))) ||
      length(initial$sigma_sq_ep) != 1L || initial$sigma_sq_ep <= 0 ||
      !isTRUE(all.equal(initial$Psi, t(initial$Psi), check.attributes = FALSE)))
    stop("start must contain finite eta, a symmetric positive-definite Psi, and positive sigma_sq_ep of the correct dimensions.")
  theta <- .wp_pack(initial$eta, initial$Psi, initial$sigma_sq_ep)
  if (!is.null(control$fnscale) && control$fnscale <= 0)
    stop("control$fnscale must be positive: the objective is a negative log-likelihood.")
  opt <- optim(theta, .wp_profile, subjects = subjects, q = q, r = r,
               method = "BFGS", control = modifyList(list(maxit = 2000, reltol = 1e-9), control))
  out <- .wp_profile(opt$par, subjects, q, r, details = TRUE)
  Vtheta <- matrix(NA_real_, length(theta), length(theta))
  if (hessian) {
    Vtheta <- tryCatch(chol2inv(chol(optimHess(opt$par, .wp_profile,
                                               subjects = subjects, q = q, r = r))), error = function(e) Vtheta)
    if (anyNA(Vtheta)) warning("Hessian is not positive definite; covariance-parameter SEs/CIs are unavailable.")
  }
  if (opt$convergence != 0L) warning("Optimizer did not converge: code ", opt$convergence, ".")
  par <- out$par
  names(out$beta) <- colnames(X)
  dimnames(out$Vbeta) <- list(colnames(X), colnames(X))
  names(par$eta) <- colnames(G)
  dimnames(par$Psi) <- list(colnames(Z), colnames(Z))
  spec <- function(f, mf) list(terms = terms(f, data = data),
                               xlevels = stats::.getXlevels(terms(f, data = data), mf),
                               contrasts = attr(model.matrix(f, mf), "contrasts"))
  structure(list(call = cl, fixed = fixed, random = random, diffusion = diffusion,
                 time = time, group = group, data = data, rows = rows, subjects = subjects,
                 beta = out$beta, eta = par$eta, Psi = par$Psi, sigma_sq_ep = par$sigma_sq_ep,
                 vcov = out$Vbeta, vcov_theta = Vtheta, opt = opt, logLik = -out$nll,
                 df = p + length(theta), nobs = length(y), q = q, r = r, method = "ML",
                 fixed_spec = spec(fixed, xf), random_spec = spec(zform, zf),
                 diffusion_spec = if (r) spec(diffusion, frame(diffusion)) else NULL), class = "wplme")
}

.wp_variances <- function(object, theta = object$opt$par) {
  a <- .wp_unpack(theta, object$q, object$r)
  ii <- which(lower.tri(a$Psi, diag = TRUE), arr.ind = TRUE)
  nm <- colnames(object$Psi)
  psinames <- if (nrow(ii)) paste0("Psi[", nm[ii[, 1]], ",", nm[ii[, 2]], "]") else character(0)
  setNames(c(a$Psi[lower.tri(a$Psi, diag = TRUE)], a$sigma_sq_ep),
           c(psinames, "sigma_sq_ep"))
}

# Central differences for delta-method covariance of natural-scale variances.
.wp_jacobian <- function(f, x) {
  J <- lapply(seq_along(x), function(j) {
    h <- 1e-5 * max(1, abs(x[j]))
    a <- b <- x
    a[j] <- a[j] + h
    b[j] <- b[j] - h
    (f(a) - f(b)) / (2 * h)
  })
  matrix(unlist(J), nrow = length(f(x)), ncol = length(x))
}

coef.wplme <- function(object, component = c("fixed", "diffusion", "variance"), ...) {
  switch(match.arg(component), fixed = object$beta, diffusion = object$eta,
         variance = .wp_variances(object))
}

vcov.wplme <- function(object, component = c("fixed", "diffusion", "variance"), ...) {
  component <- match.arg(component)
  if (component == "fixed") return(object$vcov)
  if (component == "diffusion") {
    i <- seq_len(object$r)
    V <- object$vcov_theta[i, i, drop = FALSE]
  } else {
    J <- .wp_jacobian(function(x) .wp_variances(object, x), object$opt$par)
    V <- J %*% object$vcov_theta %*% t(J)
  }
  dimnames(V) <- rep(list(names(coef(object, component = component))), 2)
  V
}

# Variances use log-scale delta-method intervals, back-transformed to variance
# units. Fixed effects, log-diffusion coefficients, and covariances use Wald CIs.
# These variance intervals are NOT tests for a variance component being zero.
confint.wplme <- function(object, parm, level = 0.95,
                          component = c("fixed", "diffusion", "variance"), ...) {
  component <- match.arg(component)
  if (length(level) != 1L || !is.finite(level) || level <= 0 || level >= 1)
    stop("level must lie strictly between 0 and 1.")
  b <- coef(object, component = component)
  V <- vcov(object, component = component)
  se <- sqrt(diag(V))
  z <- qnorm((1 + level) / 2)
  ci <- cbind(b - z * se, b + z * se)
  if (component == "variance") {
    ij <- which(lower.tri(object$Psi, diag = TRUE), arr.ind = TRUE)
    i <- c(which(ij[, 1] == ij[, 2]), length(b))
    se_log <- se[i] / b[i]
    ci[i, ] <- exp(cbind(log(b[i]) - z * se_log,
                         log(b[i]) + z * se_log))
  }
  dimnames(ci) <- list(names(b), paste0(format(100 * c((1 - level) / 2, (1 + level) / 2)), "%"))
  if (!missing(parm)) ci <- ci[parm, , drop = FALSE]
  ci
}

logLik.wplme <- function(object, ...) structure(object$logLik, df = object$df,
                                                nobs = object$nobs, class = "logLik")
nobs.wplme <- function(object, ...) object$nobs

sigma.wplme <- function(object, ...) sqrt(object$sigma_sq_ep)

formula.wplme <- function(x, ...) x$fixed

update.wplme <- function(object, fixed., ..., evaluate = TRUE) {
  cl <- as.list(object$call)
  if (identical(cl[[1L]], as.name("wplme"))) cl[[1L]] <- as.name("WPLME")
  if (!missing(fixed.)) cl$fixed <- update.formula(object$fixed, fixed.)
  extra <- match.call(expand.dots = FALSE)$...
  cl[names(extra)] <- as.list(extra)
  cl <- as.call(cl)
  if (evaluate) eval(cl, parent.frame()) else cl
}

fixef.wplme <- function(object, ...) object$beta

ranef.wplme <- function(object, ...) {
  ans <- lapply(object$subjects, function(s) {
    w <- .wp_solve(.wp_cov_chol(s, object), s$y - drop(s$X %*% object$beta))
    drop(object$Psi %*% crossprod(s$Z, w))
  })
  ans <- matrix(unlist(ans), nrow = length(ans), ncol = object$q, byrow = TRUE,
                dimnames = list(names(object$subjects), colnames(object$Psi)))
  as.data.frame(ans)
}

.wp_matrix <- function(spec, data) {
  tt <- delete.response(spec$terms)
  mf <- model.frame(tt, data, na.action = na.fail, xlev = spec$xlevels)
  model.matrix(tt, mf, contrasts.arg = spec$contrasts)
}

# Level 0: population mean
# Level 1: conditional latent trajectory, including random effects AND Wiener deviations.
predict.wplme <- function(object, newdata = NULL, level = 1L, ...) {
  if (length(level) != 1L || is.na(level) || !level %in% 0:1) stop("Use level = 0 or 1.")
  d <- if (is.null(newdata)) object$data else as.data.frame(newdata)
  X <- .wp_matrix(object$fixed_spec, d)
  if (any(!is.finite(X))) stop("Prediction design must be finite.")
  ans <- drop(X %*% object$beta)
  if (level == 0L) return(ans)
  if (!object$group %in% names(d)) stop("Conditional predictions require the grouping column.")
  Z <- .wp_matrix(object$random_spec, d)
  ti <- model.frame(object$time, d, na.action = na.fail)[[1]]
  if (any(!is.finite(ti)) || (object$r && any(ti < 0))) stop("Invalid prediction times.")
  G <- if (object$r) .wp_matrix(object$diffusion_spec, d) else NULL
  groups <- as.character(d[[object$group]])
  ans[is.na(groups) | !groups %in% names(object$subjects)] <- NA_real_
  for (id in intersect(unique(groups), names(object$subjects))) {
    i <- which(groups == id)
    s <- object$subjects[[id]]
    C <- Z[i, , drop = FALSE] %*% object$Psi %*% t(s$Z)
    if (object$r) {
      if (any(abs(sweep(G[i, , drop = FALSE], 2, s$g, `-`)) > 1e-10))
        stop("Diffusion covariates for an existing patient must match the fitted data.")
      C <- C + exp(sum(s$g * object$eta)) * outer(ti[i], s$t, pmin)
    }
    w <- .wp_solve(.wp_cov_chol(s, object), s$y - drop(s$X %*% object$beta))
    ans[i] <- ans[i] + drop(C %*% w)
  }
  ans
}

fitted.wplme <- function(object, level = 1L, ...) predict(object, level = level)

residuals.wplme <- function(object, level = 1L, ...)
  model.response(model.frame(object$fixed, object$data)) - fitted(object, level = level)

summary.wplme <- function(object, ...) {
  tab <- function(component) {
    b <- coef(object, component = component)
    se <- sqrt(diag(vcov(object, component = component)))
    cbind(Estimate = b, SE = se, z = b / se, `Pr(>|z|)` = 2 * pnorm(-abs(b / se)))
  }
  structure(list(call = object$call, fixed = tab("fixed"), diffusion = tab("diffusion"),
                 Psi = object$Psi, sigma_sq_ep = object$sigma_sq_ep,
                 logLik = object$logLik, AIC = AIC(object), BIC = BIC(object),
                 nobs = object$nobs, n_groups = length(object$subjects),
                 convergence = object$opt$convergence), class = "summary.wplme")
}
print.summary.wplme <- function(x, digits = 4L, ...) {
  cat("Mixed-effects Wiener model (ML)\n")
  print(x$call)
  cat("\nObservations:", x$nobs, "  Subjects:", x$n_groups,
      "  Convergence code:", x$convergence, "\n")
  cat("\nFixed effects (normal Wald tests):\n")
  printCoefmat(x$fixed, digits = digits)
  if (nrow(x$diffusion)) {
    cat("\nLog-diffusion-variance coefficients (normal Wald tests):\n")
    printCoefmat(x$diffusion, digits = digits)
  }
  if (nrow(x$Psi)) { cat("\nRandom-effects covariance:\n")
    print(round(x$Psi, digits)) }
  cat("\nMeasurement-error variance:", signif(x$sigma_sq_ep, digits),
      "\nlogLik:", signif(x$logLik, digits), " AIC:", signif(x$AIC, digits),
      " BIC:", signif(x$BIC, digits), "\n")
  invisible(x)
}

print.wplme <- function(x, ...) { 
  print(summary(x), ...)
  invisible(x) 
}
