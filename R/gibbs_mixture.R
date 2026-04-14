#' Gibbs sampler for K-component Gaussian mixture model
#'
#' @param y       numeric vector of observations
#' @param K       number of mixture components
#' @param sigma2  prior variance for each mu_k (default 1)
#' @param n_iter  total number of Gibbs iterations
#' @param burn_in number of initial samples to discard
#' @return list with mu draws, c draws, and posterior summaries
gibbs_mixture <- function(y, K, sigma2 = 1, n_iter = 10000, burn_in = 2000) {
  n       <- length(y)
  n_keep  <- n_iter - burn_in

  # Storage for kept draws
  mu_draws <- matrix(NA_real_, nrow = n_keep, ncol = K)
  c_draws  <- matrix(NA_integer_, nrow = n_keep, ncol = n)

  # Initialise: spread mu near quantiles of y, assign c uniformly
  mu <- as.numeric(quantile(y, probs = seq(0.1, 0.9, length.out = K)))
  c  <- sample(seq_len(K), n, replace = TRUE)

  for (t in seq_len(n_iter)) {

    # ── Step 1: update c_i ────────────────────────────────────────────────────
    # log unnormalised probabilities for each (i, k)
    log_r <- outer(y, mu, FUN = function(yi, muk) -0.5 * (yi - muk)^2)
    # subtract row-max for numerical stability before exp
    log_r <- log_r - apply(log_r, 1, max)
    r     <- exp(log_r)
    r     <- r / rowSums(r)   # n x K matrix of probabilities

    # draw c_i from its categorical distribution
    u    <- runif(n)
    cumr <- t(apply(r, 1, cumsum))
    c    <- rowSums(cumr < u) + 1L   # vectorised categorical draw

    # ── Step 2: update mu_k ───────────────────────────────────────────────────
    for (k in seq_len(K)) {
      idx  <- which(c == k)
      n_k  <- length(idx)

      if (n_k == 0L) {
        # no data assigned: draw from prior
        mu[k] <- rnorm(1, 0, sqrt(sigma2))
      } else {
        ybar_k  <- mean(y[idx])
        tau2_k  <- 1 / (1 / sigma2 + n_k)        # posterior variance
        mu_star <- tau2_k * n_k * ybar_k          # posterior mean
        mu[k]   <- rnorm(1, mu_star, sqrt(tau2_k))
      }
    }

    # ── Store post burn-in draws ──────────────────────────────────────────────
    if (t > burn_in) {
      idx_keep           <- t - burn_in
      mu_draws[idx_keep, ] <- mu
      c_draws[idx_keep, ]  <- c
    }
  }

  # ── Posterior summaries ───────────────────────────────────────────────────
  mu_sorted   <- t(apply(mu_draws, 1, sort))   # resolve label switching
  mu_mean     <- colMeans(mu_sorted)
  mu_ci       <- apply(mu_sorted, 2, quantile, probs = c(0.025, 0.975))

  # Cluster assignments: posterior mode across kept draws
  c_hat <- apply(c_draws, 2, function(x) as.integer(names(which.max(table(x)))))

  list(
    mu_draws  = mu_draws,
    c_draws   = c_draws,
    mu_sorted = mu_sorted,
    mu_mean   = mu_mean,
    mu_ci     = mu_ci,
    c_hat     = c_hat
  )
}
