## ---------------------------------------------------------------------------
## Simulation, likelihood, and summaries for a constant occupancy model.
##
## Detection histories are simulated. Nothing here reads survey observations.
## The likelihood is the constant-psi, constant-p model of
## MacKenzie et al. (2002, Ecology).
## ---------------------------------------------------------------------------

repo_root <- function() {
  candidates <- character()
  ca <- commandArgs(trailingOnly = FALSE)
  file_arg <- sub("^--file=", "", ca[grep("^--file=", ca)])
  if (length(file_arg) >= 1L && nzchar(file_arg[1L])) {
    candidates <- c(
      candidates,
      normalizePath(file.path(dirname(file_arg[1L]), ".."), mustWork = FALSE)
    )
  }
  candidates <- c(candidates, normalizePath(getwd(), mustWork = FALSE))
  for (cand in candidates) {
    if (file.exists(file.path(cand, "R", "config.R"))) return(cand)
  }
  stop("Could not find the repository root (looked for R/config.R).")
}

load_design <- function(path) {
  design <- utils::read.csv(path, stringsAsFactors = FALSE)
  needed <- c("h", "n_sites", "area_ha")
  if (!all(needed %in% names(design))) {
    stop("Design table needs columns h, n_sites, area_ha.")
  }
  banned <- grepl("lat|long|lon|coord|utm|latitude|longitude", names(design), ignore.case = TRUE)
  if (any(banned)) stop("Design table must not contain coordinates.")
  design$n_sites <- as.integer(design$n_sites)
  if (any(!is.finite(design$n_sites) | design$n_sites < 1L)) {
    stop("Every stratum needs a positive site count.")
  }
  design
}

## Site counts used in the grid. Areas are not used.
site_counts <- function(design, modes) {
  known <- c(
    median_stratum = as.integer(round(stats::median(design$n_sites))),
    all_strata = as.integer(sum(design$n_sites))
  )
  if (!all(modes %in% names(known))) {
    stop("site_modes must be 'median_stratum' and/or 'all_strata'.")
  }
  known[modes]
}

build_grid <- function(cfg, design) {
  counts <- site_counts(design, cfg$site_modes)
  grid <- expand.grid(
    site_mode = cfg$site_modes,
    n_surveys = as.integer(cfg$n_surveys),
    psi = cfg$psi_grid,
    p = cfg$p_grid,
    KEEP.OUT.ATTRS = FALSE,
    stringsAsFactors = FALSE
  )
  grid$site_mode <- factor(as.character(grid$site_mode), levels = cfg$site_modes)
  grid <- grid[order(grid$site_mode, grid$n_surveys, grid$psi, grid$p), , drop = FALSE]
  grid$n_sites <- unname(counts[as.character(grid$site_mode)])
  grid$region <- cfg$design
  grid$scen_id <- seq_len(nrow(grid))
  rownames(grid) <- NULL
  if (any(grid$n_surveys < 2L)) {
    stop("Constant occupancy and detection need at least 2 surveys per site.")
  }
  grid
}

## ---------------------------------------------------------------------------
## Simulation. One row per replicate, one column per detection count 0..K.
## ---------------------------------------------------------------------------

simulate_n_k <- function(n_sites, n_surveys, psi, p, reps) {
  n <- n_sites * reps
  y <- stats::rbinom(n, size = n_surveys, prob = p) * stats::rbinom(n, size = 1L, prob = psi)
  idx <- rep.int(seq_len(reps), rep.int(n_sites, reps))
  bin <- idx + reps * y
  counts <- tabulate(bin, nbins = reps * (n_surveys + 1L))
  matrix(counts, nrow = reps, ncol = n_surveys + 1L)
}

## ---------------------------------------------------------------------------
## Likelihood on the logit scale, with analytic gradient and Hessian.
## n_k[k+1] is the number of sites with k detections (k = 0, ..., K).
## ---------------------------------------------------------------------------

log_plogis <- function(x) {
  if (x >= 0) -log1p(exp(-x)) else x - log1p(exp(x))
}

logsumexp2 <- function(a, b) {
  m <- max(a, b)
  if (!is.finite(m)) return(m)
  m + log(exp(a - m) + exp(b - m))
}

eval_one <- function(theta, n_k, n_surveys) {
  psi_logit <- theta[1]
  p_logit <- theta[2]
  psi <- stats::plogis(psi_logit)
  p <- stats::plogis(p_logit)
  q <- stats::plogis(-p_logit)
  log_psi <- log_plogis(psi_logit)
  log_1mpsi <- log_plogis(-psi_logit)
  log_p <- log_plogis(p_logit)
  log_q <- log_plogis(-p_logit)

  log_qK <- n_surveys * log_q
  qK <- exp(log_qK)
  qK1 <- exp((n_surveys - 1) * log_q)
  qK2 <- if (n_surveys <= 2L) 1 else exp((n_surveys - 2) * log_q)

  n0 <- n_k[1]
  ks <- seq_len(n_surveys)
  nk <- n_k[-1]
  n_pos <- sum(nk)
  s_det <- sum(ks * nk)
  s_miss <- sum((n_surveys - ks) * nk)

  da_dpsi <- -1 + qK
  da_dp <- -psi * n_surveys * qK1
  d2a_dp2 <- psi * n_surveys * (n_surveys - 1) * qK2
  d2a_cross <- -n_surveys * qK1

  ll <- 0
  dl_dpsi <- 0
  dl_dp <- 0
  d2l_dpsi2 <- 0
  d2l_dp2 <- 0
  d2l_cross <- 0

  if (n0 > 0) {
    log_a <- logsumexp2(log_1mpsi, log_psi + log_qK)
    inv_a <- exp(-log_a)
    ll <- ll + n0 * log_a
    dl_dpsi <- dl_dpsi + n0 * da_dpsi * inv_a
    dl_dp <- dl_dp + n0 * da_dp * inv_a
    d2l_dpsi2 <- d2l_dpsi2 - n0 * da_dpsi^2 * inv_a^2
    d2l_dp2 <- d2l_dp2 + n0 * d2a_dp2 * inv_a - n0 * da_dp^2 * inv_a^2
    d2l_cross <- d2l_cross + n0 * d2a_cross * inv_a - n0 * da_dpsi * da_dp * inv_a^2
  }
  if (n_pos > 0) {
    ll <- ll + n_pos * log_psi + s_det * log_p + s_miss * log_q
    ll <- ll + sum(nk * lchoose(n_surveys, ks))
    dl_dpsi <- dl_dpsi + n_pos / psi
    dl_dp <- dl_dp + s_det / p - s_miss / q
    d2l_dpsi2 <- d2l_dpsi2 - n_pos / psi^2
    if (s_det > 0) d2l_dp2 <- d2l_dp2 - s_det / p^2
    if (s_miss > 0) d2l_dp2 <- d2l_dp2 - s_miss / q^2
  }

  dpsi <- psi * (1 - psi)
  dp <- p * (1 - p)
  d2psi <- dpsi * (1 - 2 * psi)
  d2p <- dp * (1 - 2 * p)

  g <- c(dl_dpsi * dpsi, dl_dp * dp)
  H <- matrix(0, 2L, 2L)
  H[1, 1] <- d2l_dpsi2 * dpsi^2 + dl_dpsi * d2psi
  H[2, 2] <- d2l_dp2 * dp^2 + dl_dp * d2p
  H[1, 2] <- H[2, 1] <- d2l_cross * dpsi * dp

  ok <- is.finite(ll) && all(is.finite(g)) && all(is.finite(H))
  if (!ok) {
    return(list(ll = -Inf, g = c(0, 0), H = diag(-1, 2L), psi = psi, p = p, ok = FALSE))
  }
  list(ll = ll, g = g, H = H, psi = psi, p = p, ok = TRUE)
}

newton_step <- function(H, g) {
  step <- tryCatch(solve(H, -g), error = function(e) NULL)
  if (!is.null(step) && all(is.finite(step)) && sum(g * step) > 0) {
    len <- max(abs(step))
    if (len > 5) step <- step * (5 / len)
    return(step)
  }
  scale <- 1 / max(1, max(abs(diag(H))))
  step <- g * scale
  len <- max(abs(step))
  if (!is.finite(len) || len == 0) return(rep(0, length(g)))
  if (len > 1) step <- step / len
  step
}

#' Fit constant occupancy by Newton on the logit scale.
#' Returns a point estimate even when it sits on the boundary.
#' Standard errors are returned only for an interior maximum.
fit_occupancy <- function(n_k, n_surveys, boundary_psi = 0.99) {
  n_k <- as.numeric(n_k)
  n_surveys <- as.integer(n_surveys)
  empty <- list(
    psi = NA_real_, p = NA_real_, se_logit_psi = NA_real_,
    lo = NA_real_, hi = NA_real_,
    converged = FALSE, boundary = FALSE, psi_near_1 = FALSE,
    fail = TRUE, ll = NA_real_
  )
  if (length(n_k) != n_surveys + 1L || n_surveys < 2L) return(empty)
  n_sites <- sum(n_k)
  if (!is.finite(n_sites) || n_sites <= 0) return(empty)
  ## No detections: psi and p are not separated. Count the fit as a failure.
  if (n_k[1] >= n_sites - 1e-8) {
    empty$boundary <- TRUE
    return(empty)
  }

  naive <- 1 - n_k[1] / n_sites
  starts <- list(
    moment_start(n_k, n_surveys),
    c(stats::qlogis(0.5), stats::qlogis(0.5)),
    c(stats::qlogis(min(0.9, max(0.1, naive))), stats::qlogis(0.35))
  )

  eval_fun <- function(theta) eval_one(theta, n_k, n_surveys)
  best <- NULL
  for (start in starts) {
    fit <- newton_maximize(start, eval_fun)
    if (!is.finite(fit$ll)) next
    if (is.null(best) || fit$ll > best$ll + 1e-8) best <- fit
  }
  if (is.null(best)) return(empty)

  psi <- stats::plogis(best$theta[1])
  p <- stats::plogis(best$theta[2])
  on_clamp <- any(abs(best$theta) >= 12 - 1e-6)
  usable <- isTRUE(best$converged) || on_clamp
  if (!usable) return(empty)

  se <- NA_real_
  lo <- NA_real_
  hi <- NA_real_
  if (isTRUE(best$converged) && !on_clamp) {
    ev <- eval_fun(best$theta)
    info <- -ev$H
    vals <- tryCatch(eigen(info, symmetric = TRUE, only.values = TRUE)$values, error = function(e) NA)
    if (all(is.finite(vals)) && min(vals) > 1e-8) {
      covar <- tryCatch(solve(info), error = function(e) NULL)
      if (!is.null(covar) && is.finite(covar[1, 1]) && covar[1, 1] > 0) {
        se <- sqrt(covar[1, 1])
        z <- stats::qnorm(0.975)
        lo <- stats::plogis(best$theta[1] - z * se)
        hi <- stats::plogis(best$theta[1] + z * se)
      }
    }
  }

  list(
    psi = psi, p = p, se_logit_psi = se, lo = lo, hi = hi,
    converged = isTRUE(best$converged),
    boundary = on_clamp || psi >= boundary_psi,
    psi_near_1 = psi >= boundary_psi,
    fail = FALSE,
    ll = best$ll
  )
}

moment_start <- function(n_k, n_surveys) {
  n_sites <- sum(n_k)
  n_pos <- n_sites - n_k[1]
  naive <- n_pos / n_sites
  if (n_pos <= 0) return(c(stats::qlogis(0.2), stats::qlogis(0.3)))
  ks <- seq_len(n_surveys)
  mean_k <- sum(ks * n_k[-1]) / n_pos
  p_hat <- NA_real_
  if (mean_k <= 1 + 1e-8) {
    p_hat <- 0.05
  } else if (mean_k >= n_surveys - 1e-6) {
    p_hat <- 0.9
  } else {
    f <- function(prob) {
      n_surveys * prob / (1 - (1 - prob)^n_surveys) - mean_k
    }
    p_hat <- tryCatch(
      stats::uniroot(f, c(1e-4, 1 - 1e-4))$root,
      error = function(e) NA_real_
    )
    if (!is.finite(p_hat)) p_hat <- min(0.9, max(0.05, mean_k / n_surveys))
  }
  pstar <- 1 - (1 - p_hat)^n_surveys
  psi_hat <- naive / max(pstar, 1e-4)
  psi_hat <- min(0.95, max(0.05, psi_hat))
  c(stats::qlogis(psi_hat), stats::qlogis(min(0.95, max(0.05, p_hat))))
}

newton_maximize <- function(start, eval_fun, clamp = 12, maxit = 25L) {
  theta <- pmin(pmax(start, -clamp + 0.5), clamp - 0.5)
  last <- eval_fun(theta)
  if (!isTRUE(last$ok)) {
    return(list(theta = theta, ll = -Inf, converged = FALSE))
  }
  converged <- FALSE
  for (iter in seq_len(maxit)) {
    if (max(abs(last$g)) < 1e-8) {
      converged <- TRUE
      break
    }
    step <- newton_step(last$H, last$g)
    if (max(abs(step)) < 1e-14) break
    accepted <- FALSE
    prop <- theta
    for (bt in seq_len(12L)) {
      prop <- pmin(pmax(theta + step, -clamp), clamp)
      trial <- eval_fun(prop)
      if (isTRUE(trial$ok) && trial$ll >= last$ll - 1e-10) {
        if (max(abs(prop - theta)) < 1e-12) {
          accepted <- FALSE
          break
        }
        theta <- prop
        last <- trial
        accepted <- TRUE
        break
      }
      step <- step / 2
    }
    if (!accepted) break
    if (max(abs(step)) < 1e-12 && max(abs(last$g)) < 1e-6) {
      converged <- TRUE
      break
    }
  }
  on_clamp <- any(abs(theta) >= clamp - 1e-6)
  if (on_clamp && is.finite(last$ll)) {
    ## Parked on the box constraint. Keep the estimate and skip the Wald SE.
    converged <- FALSE
  }
  list(theta = theta, ll = last$ll, converged = converged && !on_clamp)
}

## Community model: species-specific occupancy, one shared detection probability.
eval_community <- function(theta, n_k_list, n_surveys) {
  n_species <- length(n_k_list)
  g <- rep(0, n_species + 1L)
  H <- matrix(0, n_species + 1L, n_species + 1L)
  ll <- 0
  p_logit <- theta[n_species + 1L]
  for (s in seq_len(n_species)) {
    ev <- eval_one(c(theta[s], p_logit), n_k_list[[s]], n_surveys)
    if (!isTRUE(ev$ok)) {
      return(list(ll = -Inf, g = g, H = H, ok = FALSE))
    }
    ll <- ll + ev$ll
    g[s] <- ev$g[1]
    g[n_species + 1L] <- g[n_species + 1L] + ev$g[2]
    H[s, s] <- ev$H[1, 1]
    H[s, n_species + 1L] <- ev$H[1, 2]
    H[n_species + 1L, s] <- ev$H[1, 2]
    H[n_species + 1L, n_species + 1L] <- H[n_species + 1L, n_species + 1L] + ev$H[2, 2]
  }
  list(ll = ll, g = g, H = H, ok = TRUE)
}

fit_community <- function(n_k_list, n_surveys, boundary_psi = 0.99) {
  n_species <- length(n_k_list)
  n_surveys <- as.integer(n_surveys)
  psi <- rep(NA_real_, n_species)
  lo <- rep(NA_real_, n_species)
  hi <- rep(NA_real_, n_species)
  fail <- rep(TRUE, n_species)
  near1 <- rep(FALSE, n_species)

  starts_psi <- rep(stats::qlogis(0.4), n_species)
  p_guess <- c(0.25, 0.5)
  for (s in seq_len(n_species)) {
    st <- moment_start(n_k_list[[s]], n_surveys)
    starts_psi[s] <- st[1]
    p_guess <- c(p_guess, stats::plogis(st[2]))
  }
  p_guess <- p_guess[is.finite(p_guess)]
  start_a <- c(starts_psi, stats::qlogis(stats::median(p_guess)))
  start_b <- c(rep(stats::qlogis(0.5), n_species), stats::qlogis(0.4))

  eval_fun <- function(theta) eval_community(theta, n_k_list, n_surveys)
  best <- NULL
  for (start in list(start_a, start_b)) {
    fit <- newton_maximize(start, eval_fun, maxit = 40L)
    if (!is.finite(fit$ll)) next
    if (is.null(best) || fit$ll > best$ll + 1e-8) best <- fit
  }
  if (is.null(best)) {
    return(list(psi = psi, lo = lo, hi = hi, fail = fail, psi_near_1 = near1, p = NA_real_))
  }

  clamped <- abs(best$theta) >= 12 - 1e-6
  if (!is.finite(best$ll) || (!isTRUE(best$converged) && !any(clamped))) {
    return(list(
      psi = rep(NA_real_, n_species), lo = lo, hi = hi,
      fail = rep(TRUE, n_species), psi_near_1 = near1, p = NA_real_
    ))
  }
  psi <- stats::plogis(best$theta[seq_len(n_species)])
  p_hat <- stats::plogis(best$theta[n_species + 1L])
  near1 <- psi >= boundary_psi

  ## Intervals for species that are not on the boundary. If another species
  ## is parked on the boundary, its parameter is held fixed and the free
  ## block of the information matrix supplies the standard errors. If
  ## detection itself is on the boundary, no occupancy interval is reported.
  ev <- eval_fun(best$theta)
  p_index <- n_species + 1L
  if (isTRUE(ev$ok) && !clamped[p_index]) {
    info <- -ev$H
    free <- !clamped
    sub_info <- info[free, free, drop = FALSE]
    vals <- tryCatch(
      eigen(sub_info, symmetric = TRUE, only.values = TRUE)$values,
      error = function(e) NA_real_
    )
    if (all(is.finite(vals)) && length(vals) >= 1L && min(vals) > 1e-8) {
      covar <- tryCatch(solve(sub_info), error = function(e) NULL)
      if (!is.null(covar)) {
        free_idx <- which(free)
        z <- stats::qnorm(0.975)
        for (s in seq_len(n_species)) {
          if (clamped[s]) next
          pos <- match(s, free_idx)
          v <- covar[pos, pos]
          if (is.finite(v) && v > 0) {
            se <- sqrt(v)
            lo[s] <- stats::plogis(best$theta[s] - z * se)
            hi[s] <- stats::plogis(best$theta[s] + z * se)
          }
        }
      }
    }
  }
  list(
    psi = psi, lo = lo, hi = hi, fail = rep(FALSE, n_species),
    psi_near_1 = near1, p = p_hat
  )
}

## ---------------------------------------------------------------------------
## One scenario: many replicates, then bias, RMSE, coverage, boundary rate.
## ---------------------------------------------------------------------------

run_scenario <- function(n_sites, n_surveys, psi, p, reps, boundary_psi, boundary_psi_low) {
  n_k <- simulate_n_k(n_sites, n_surveys, psi, p, reps)
  psi_hat <- rep(NA_real_, reps)
  p_hat <- rep(NA_real_, reps)
  lo <- rep(NA_real_, reps)
  hi <- rep(NA_real_, reps)
  near1 <- rep(FALSE, reps)

  for (r in seq_len(reps)) {
    fit <- fit_occupancy(n_k[r, ], n_surveys, boundary_psi = boundary_psi)
    psi_hat[r] <- fit$psi
    p_hat[r] <- fit$p
    lo[r] <- fit$lo
    hi[r] <- fit$hi
    near1[r] <- isTRUE(fit$psi_near_1)
  }

  finite <- is.finite(psi_hat)
  has_ci <- is.finite(lo) & is.finite(hi)
  covered <- has_ci & lo <= psi & hi >= psi
  naive <- 1 - n_k[, 1] / n_sites
  wilson <- wilson_covers(naive, n_sites, psi)

  n_fit <- sum(finite)
  if (n_fit > 0) {
    err <- psi_hat[finite] - psi
    mle_bias <- mean(err)
    mle_bias_mcse <- if (n_fit > 1) stats::sd(err) / sqrt(n_fit) else NA_real_
    mle_rmse <- sqrt(mean(err^2))
    mean_psi <- mean(psi_hat[finite])
    median_psi <- stats::median(psi_hat[finite])
  } else {
    mle_bias <- mle_bias_mcse <- mle_rmse <- mean_psi <- median_psi <- NA_real_
  }
  mean_p <- if (any(is.finite(p_hat))) mean(p_hat[is.finite(p_hat)]) else NA_real_
  n_interval <- sum(has_ci)
  coverage <- mean(covered)
  coverage_if <- if (n_interval > 0) mean(covered[has_ci]) else NA_real_

  data.frame(
    n_fit = n_fit,
    mle_bias = mle_bias,
    mle_bias_mcse = mle_bias_mcse,
    mle_rmse = mle_rmse,
    mean_psi_hat = mean_psi,
    median_psi_hat = median_psi,
    mean_p_hat = mean_p,
    coverage = coverage,
    coverage_mcse = sqrt(coverage * (1 - coverage) / reps),
    coverage_if_interval = coverage_if,
    n_interval = n_interval,
    pct_fail = mean(!finite),
    pct_psi_near_1 = mean(near1),
    pct_psi_near_0 = mean(finite & psi_hat <= boundary_psi_low),
    pct_boundary = mean((!finite) | near1),
    naive_mean = mean(naive),
    naive_bias = mean(naive - psi),
    naive_rmse = sqrt(mean((naive - psi)^2)),
    naive_wilson_coverage = mean(wilson),
    stringsAsFactors = FALSE
  )
}

wilson_covers <- function(phat, n, target, z = stats::qnorm(0.975)) {
  den <- 1 + z^2 / n
  center <- (phat + z^2 / (2 * n)) / den
  half <- z * sqrt(phat * (1 - phat) / n + z^2 / (4 * n^2)) / den
  lo <- pmax(0, center - half)
  hi <- pmin(1, center + half)
  lo <= target & hi >= target
}

## ---------------------------------------------------------------------------
## Community comparison for one sample size and one survey count.
## ---------------------------------------------------------------------------

run_community_scenario <- function(n_sites, n_surveys, psi_species, p, reps, boundary_psi) {
  n_species <- length(psi_species)
  counts <- vector("list", n_species)
  for (s in seq_len(n_species)) {
    counts[[s]] <- simulate_n_k(n_sites, n_surveys, psi_species[s], p, reps)
  }

  single_psi <- matrix(NA_real_, reps, n_species)
  single_lo <- matrix(NA_real_, reps, n_species)
  single_hi <- matrix(NA_real_, reps, n_species)
  single_near <- matrix(FALSE, reps, n_species)
  comm_psi <- matrix(NA_real_, reps, n_species)
  comm_lo <- matrix(NA_real_, reps, n_species)
  comm_hi <- matrix(NA_real_, reps, n_species)
  comm_near <- matrix(FALSE, reps, n_species)

  for (r in seq_len(reps)) {
    species_counts <- lapply(counts, function(mat) mat[r, ])
    for (s in seq_len(n_species)) {
      fit <- fit_occupancy(species_counts[[s]], n_surveys, boundary_psi = boundary_psi)
      single_psi[r, s] <- fit$psi
      single_lo[r, s] <- fit$lo
      single_hi[r, s] <- fit$hi
      single_near[r, s] <- isTRUE(fit$psi_near_1)
    }
    joint <- fit_community(species_counts, n_surveys, boundary_psi = boundary_psi)
    comm_psi[r, ] <- joint$psi
    comm_lo[r, ] <- joint$lo
    comm_hi[r, ] <- joint$hi
    comm_near[r, ] <- joint$psi_near_1
  }

  rows <- vector("list", n_species * 2L)
  k <- 1L
  for (s in seq_len(n_species)) {
    rows[[k]] <- species_metrics(
      "single", s, psi_species[s], p, n_sites, n_surveys, reps,
      single_psi[, s], single_lo[, s], single_hi[, s], single_near[, s]
    )
    k <- k + 1L
    rows[[k]] <- species_metrics(
      "community", s, psi_species[s], p, n_sites, n_surveys, reps,
      comm_psi[, s], comm_lo[, s], comm_hi[, s], comm_near[, s]
    )
    k <- k + 1L
  }
  do.call(rbind, rows)
}

species_metrics <- function(estimator, species, psi, p, n_sites, n_surveys, reps,
                            psi_hat, lo, hi, near1) {
  finite <- is.finite(psi_hat)
  has_ci <- is.finite(lo) & is.finite(hi)
  covered <- has_ci & lo <= psi & hi >= psi
  n_fit <- sum(finite)
  if (n_fit > 0) {
    err <- psi_hat[finite] - psi
    bias <- mean(err)
    rmse <- sqrt(mean(err^2))
  } else {
    bias <- NA_real_
    rmse <- NA_real_
  }
  data.frame(
    estimator = estimator,
    species = species,
    psi = psi,
    p = p,
    n_sites = n_sites,
    n_surveys = n_surveys,
    reps = reps,
    n_fit = n_fit,
    bias = bias,
    rmse = rmse,
    coverage = mean(covered),
    pct_fail = mean(!finite),
    pct_psi_near_1 = mean(near1),
    pct_boundary = mean((!finite) | near1),
    stringsAsFactors = FALSE
  )
}

## ---------------------------------------------------------------------------
## Checks that do not depend on the random grid. Called before the long run.
## ---------------------------------------------------------------------------

run_self_checks <- function() {
  ## Score is zero at the true parameter when counts equal expected counts,
  ## because the log-likelihood is linear in the counts.
  psi <- 0.4
  p <- 0.35
  n_surveys <- 4L
  n_sites <- 20000
  pk <- psi * stats::dbinom(0:n_surveys, n_surveys, p)
  pk[1] <- pk[1] + (1 - psi)
  stopifnot(abs(sum(pk) - 1) < 1e-12)
  n_k <- n_sites * pk
  ev <- eval_one(c(stats::qlogis(psi), stats::qlogis(p)), n_k, n_surveys)
  stopifnot(isTRUE(ev$ok))
  stopifnot(max(abs(ev$g)) < 1e-4)

  ## Finite-difference gradient and Hessian at K = 2 and K = 4.
  check_derivatives <- function(n_k, n_surveys, theta0) {
    base <- eval_one(theta0, n_k, n_surveys)
    eps <- 1e-5
    g_fd <- numeric(2)
    H_fd <- matrix(0, 2, 2)
    for (j in 1:2) {
      e <- c(0, 0)
      e[j] <- eps
      up <- eval_one(theta0 + e, n_k, n_surveys)
      dn <- eval_one(theta0 - e, n_k, n_surveys)
      g_fd[j] <- (up$ll - dn$ll) / (2 * eps)
      H_fd[, j] <- (up$g - dn$g) / (2 * eps)
    }
    stopifnot(max(abs(g_fd - base$g)) < 1e-4)
    stopifnot(max(abs(H_fd - base$H)) / max(1, max(abs(base$H))) < 1e-4)
  }
  check_derivatives(c(40, 25, 15), 2L, c(stats::qlogis(0.4), stats::qlogis(0.3)))
  check_derivatives(c(50, 20, 15, 10, 5), 4L, c(stats::qlogis(0.45), stats::qlogis(0.3)))

  ## Newton recovers the true parameter from expected counts.
  fit <- fit_occupancy(n_k, n_surveys)
  stopifnot(is.finite(fit$psi), abs(fit$psi - psi) < 1e-4)
  stopifnot(is.finite(fit$p), abs(fit$p - p) < 1e-4)
  stopifnot(is.finite(fit$lo), fit$lo < psi, fit$hi > psi)
  stopifnot(!fit$fail, !fit$psi_near_1)

  ## No detections is a failed fit, not a precise zero.
  failed <- fit_occupancy(c(30, 0, 0), 2L)
  stopifnot(failed$fail, !is.finite(failed$psi))

  ## Every site detected on every survey piles up at the boundary.
  piled <- fit_occupancy(c(0, 0, 80), 2L)
  stopifnot(!piled$fail, piled$psi_near_1, piled$psi > 0.99)

  ## Hand-computed log-likelihood, including the binomial coefficients.
  ## 2 sites with 0 detections, 1 with 1, 1 with 2. psi = p = 0.5, K = 2.
  ## P(0) = 0.625, P(1) = 0.25, P(2) = 0.125.
  hand <- eval_one(c(stats::qlogis(0.5), stats::qlogis(0.5)), c(2, 1, 1), 2L)
  expect_ll <- 2 * log(0.625) + log(0.25) + log(0.125)
  stopifnot(abs(hand$ll - expect_ll) < 1e-8)

  ## Simulator: mean history frequencies track the occupancy process.
  set.seed(11)
  draws <- simulate_n_k(4000, 3L, 0.5, 0.4, reps = 300)
  p0 <- (1 - 0.5) + 0.5 * (1 - 0.4)^3
  stopifnot(abs(mean(draws[, 1] / 4000) - p0) < 0.01)
  set.seed(21)
  fit_sim <- fit_occupancy(simulate_n_k(8000, 5L, 0.55, 0.45, reps = 1)[1, ], 5L)
  stopifnot(abs(fit_sim$psi - 0.55) < 0.04)
  stopifnot(abs(fit_sim$p - 0.45) < 0.04)

  ## Shared-detection community model recovers species-specific occupancy.
  psi_s <- c(0.2, 0.7)
  p_shared <- 0.4
  k_shared <- 3L
  m_shared <- 30000
  expected <- lapply(psi_s, function(ps) {
    pk <- ps * stats::dbinom(0:k_shared, k_shared, p_shared)
    pk[1] <- pk[1] + (1 - ps)
    m_shared * pk
  })
  joint <- fit_community(expected, k_shared)
  stopifnot(all(is.finite(joint$psi)), max(abs(joint$psi - psi_s)) < 1e-3)
  stopifnot(is.finite(joint$p), abs(joint$p - p_shared) < 1e-3)

  invisible(TRUE)
}
