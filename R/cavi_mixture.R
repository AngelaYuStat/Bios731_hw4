#' Compute ELBO for the K-mixture model under mean-field approximation
#'
#' @param y       observations
#' @param phi     n x K matrix of variational cluster probabilities
#' @param m       length-K vector of variational means for mu_k
#' @param s2      length-K vector of variational variances for mu_k
#' @param sigma2  prior variance for mu_k
elbo_mixture <- function(y, phi, m, s2, sigma2) {
  n <- length(y)
  K <- length(m)

  # E_q[log p(mu)]
  term_mu_prior <- sum(
    -0.5 * log(2 * pi * sigma2) - 0.5 * (m^2 + s2) / sigma2
  )

  # E_q[log p(c)] = sum_i sum_k phi_ik * log(1/K) = -n log K
  term_c_prior <- -n * log(K)

  # E_q[log p(y | c, mu)] = sum_i sum_k phi_ik * E[-0.5*(y_i - mu_k)^2 - 0.5*log(2pi)]
  # E[(y_i - mu_k)^2] = (y_i - m_k)^2 + s2_k
  resid2 <- outer(y, m, FUN = function(yi, mk) (yi - mk)^2)  # n x K
  s2_mat <- matrix(s2, nrow = n, ncol = K, byrow = TRUE)      # broadcast s2
  term_lik <- sum(phi * (-0.5 * log(2 * pi) - 0.5 * (resid2 + s2_mat)))

  # -E_q[log q(mu)] = entropy of q(mu) = sum_k 0.5 * log(2*pi*e*s2_k)
  entropy_mu <- sum(0.5 * log(2 * pi * exp(1) * s2))

  # -E_q[log q(c)] = entropy of q(c) = -sum_i sum_k phi_ik * log(phi_ik)
  entropy_c <- -sum(phi * log(phi + .Machine$double.eps))

  term_mu_prior + term_c_prior + term_lik + entropy_mu + entropy_c
}


#' CAVI algorithm for K-component Gaussian mixture model
#'
#' @param y        numeric vector of observations
#' @param K        number of mixture components
#' @param sigma2   prior variance for each mu_k
#' @param max_iter maximum CAVI iterations
#' @param tol      convergence tolerance on absolute ELBO change
#' @return list with variational parameters and ELBO trace
cavi_mixture <- function(y, K, sigma2 = 1, max_iter = 1000, tol = 1e-6) {
  n <- length(y)

  # Initialise variational parameters
  m   <- as.numeric(quantile(y, probs = seq(0.1, 0.9, length.out = K)))
  s2  <- rep(var(y) / K, K)
  phi <- matrix(1 / K, nrow = n, ncol = K)

  elbo_trace <- numeric(max_iter)

  for (iter in seq_len(max_iter)) {

    # ── Update q(c_i): phi_ik ─────────────────────────────────────────────────
    s2_mat  <- matrix(s2, nrow = n, ncol = K, byrow = TRUE)
    log_phi <- -0.5 * (outer(y, m, FUN = function(yi, mk) (yi - mk)^2) + s2_mat)
    # subtract row-max for numerical stability
    log_phi <- log_phi - apply(log_phi, 1, max)
    phi     <- exp(log_phi)
    phi     <- phi / rowSums(phi)

    # ── Update q(mu_k): m_k, s2_k ────────────────────────────────────────────
    phi_sum <- colSums(phi)              # sum_i phi_ik, length K
    s2  <- 1 / (1 / sigma2 + phi_sum)   # posterior variance
    m   <- s2 * colSums(phi * y)        # posterior mean  (phi * y broadcasts)

    # ── ELBO ──────────────────────────────────────────────────────────────────
    elbo_trace[iter] <- elbo_mixture(y, phi, m, s2, sigma2)

    if (iter > 1 &&
        abs(elbo_trace[iter] - elbo_trace[iter - 1]) < tol) {
      elbo_trace <- elbo_trace[seq_len(iter)]
      message("CAVI converged at iteration ", iter)
      break
    }
  }

  # Sort components by mean to address label ordering
  ord <- order(m)

  list(
    m          = m[ord],
    s2         = s2[ord],
    phi        = phi[, ord, drop = FALSE],
    c_hat      = apply(phi, 1, which.max),
    elbo_trace = elbo_trace
  )
}
