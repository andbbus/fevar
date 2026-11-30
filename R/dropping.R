# Contributing sample: drop low-weight observations and refit ----------------------

#' Drop observations in increasing order of identifying weight, refit the model,
#' and find the largest set whose removal moves beta_x and its SE by less than
#' `tol` (relative). The rest is the "contributing sample" (as in ididvar).
#' Needs an outcome. Uses a coarse grid, then bisection inside the first failing
#' interval (the path need not be monotone, so the result is approximate).
contrib_threshold <- function(fit, x = NULL, tol = 0.05,
                              grid = c(0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95, 0.99)) {
  fit <- as_fit(fit, x)
  if (is.null(fit$spec$y)) stop("An outcome is needed to see how beta changes.", call. = FALSE)
  x <- resolve_x(fit, x)
  n <- nrow(fit$data)
  ord <- order(id_weights(fit, x))
  base <- beta_se(fit, x)
  refit <- function(k) refit_beta(fit, x, if (k > 0) sort(ord[-seq_len(k)]) else seq_len(n))
  rel <- function(a, b) if (is.na(a) || is.na(b) || b == 0) Inf else abs(a / b - 1)
  is_ok <- function(r) rel(r[["beta"]], base[["beta"]]) < tol && rel(r[["se"]], base[["se"]]) < tol
  ks <- unique(pmin(n - 2, round(grid * n)))
  path <- lapply(ks, function(k) { r <- refit(k); c(k = k, r) })
  path <- as.data.frame(do.call(rbind, path))
  path$ok <- vapply(seq_len(nrow(path)), function(i) is_ok(unlist(path[i, c("beta", "se")])), logical(1))
  first_bad <- which(!path$ok)[1]
  if (is.na(first_bad)) {
    k_best <- max(path$k)
  } else if (first_bad == 1) {
    k_best <- 0
  } else {
    lo <- path$k[first_bad - 1]
    hi <- path$k[first_bad]
    while (hi - lo > max(1, n / 1000)) {
      mid <- floor((lo + hi) / 2)
      r <- refit(mid)
      path <- rbind(path, data.frame(k = mid, beta = r[["beta"]], se = r[["se"]], n = r[["n"]], ok = is_ok(r)))
      if (is_ok(r)) lo <- mid else hi <- mid
    }
    k_best <- lo
  }
  path <- path[order(path$k), ]
  path$share_dropped <- path$k / n
  path$rel_beta <- path$beta / base[["beta"]] - 1
  path$rel_se <- path$se / base[["se"]] - 1
  list(path = path, n = n, n_dropped = k_best, n_contributing = n - k_best,
       share_contributing = (n - k_best) / n, tol = tol, beta = base[["beta"]], se = base[["se"]])
}

# Refit the model on rows `keep` of the estimation sample (same FE, controls,
# weights and standard errors); coefficient, SE and N for x (and the p-value).
refit_beta <- function(fit, x, keep, p = FALSE) {
  spec <- fit$spec
  na <- c(beta = NA_real_, se = NA_real_, n = NA_real_, if (p) c(p = NA_real_))
  m <- tryCatch(fit_model(spec, fit$data[keep, , drop = FALSE], fit$fe_q, fit$ctrl_q, tol = 1e-8,
                          vcov = spec_vcov(spec)), error = function(e) NULL)
  if (is.null(m)) return(na)
  ct <- tryCatch(fixest::coeftable(m), error = function(e) NULL)
  key <- intersect(c(x, bt(x)), rownames(ct))
  if (!length(key)) { na[["n"]] <- stats::nobs(m); return(na) }
  c(beta = unname(ct[key[1], 1]), se = unname(ct[key[1], 2]), n = stats::nobs(m),
    if (p) c(p = unname(ct[key[1], 4])))
}
