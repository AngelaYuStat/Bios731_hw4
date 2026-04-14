
#' Run one replicate of the simulation study
#'
#' @param n        sample size
#' @param mu_true  true component means (length K)
#' @param sigma2   prior variance (same as fitting functions)
#' @param n_gibbs  Gibbs chain length
#' @param burn_in  Gibbs burn-in
#' @return data frame row with bias/coverage/time for each method x component
run_one_sim <- function(n,
                        mu_true  = c(0, 5, 10, 20),
                        sigma2   = 100,
                        n_gibbs  = 10000,
                        burn_in  = 2000) {
  K <- length(mu_true)

  # ── Generate data ──────────────────────────────────────────────────────────
  c_true <- sample(seq_len(K), n, replace = TRUE)
  y      <- rnorm(n, mean = mu_true[c_true], sd = 1)

  # ── Gibbs ──────────────────────────────────────────────────────────────────
  t_g  <- system.time(
    g_fit <- gibbs_mixture(y, K = K, sigma2 = sigma2,
                           n_iter = n_gibbs, burn_in = burn_in)
  )["elapsed"]

  # Posterior means (already sorted)
  mu_gibbs <- g_fit$mu_mean
  # 95% CI
  ci_gibbs <- g_fit$mu_ci   # 2 x K matrix: row 1 = 2.5%, row 2 = 97.5%

  # ── CAVI ───────────────────────────────────────────────────────────────────
  t_c  <- system.time(
    c_fit <- cavi_mixture(y, K = K, sigma2 = sigma2)
  )["elapsed"]

  mu_cavi <- c_fit$m

  # ── Assemble results ───────────────────────────────────────────────────────
  results <- data.frame(
    n         = n,
    component = seq_len(K),
    mu_true   = mu_true,

    # Gibbs
    gibbs_est      = mu_gibbs,
    gibbs_bias     = mu_gibbs - mu_true,
    gibbs_cover    = as.integer(
      ci_gibbs[1, ] <= mu_true & mu_true <= ci_gibbs[2, ]
    ),
    gibbs_time     = t_g,

    # CAVI (no credible interval; use normal approximation from s2)
    cavi_est       = mu_cavi,
    cavi_bias      = mu_cavi - mu_true,
    cavi_cover     = as.integer(
      (mu_cavi - 1.96 * sqrt(c_fit$s2)) <= mu_true &
        mu_true <= (mu_cavi + 1.96 * sqrt(c_fit$s2))
    ),
    cavi_time      = t_c
  )
  results
}
