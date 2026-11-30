################################################################################
# similarity_functions.R
#
# This file defines similarity (cohesion) functions g(X_h*) used in the PPMx
# component of the Gibbs sampler for the extended stochastic block model (ESBM).
#
# Each similarity function must:
#   1. Accept the following arguments:
#        - Z_minus_v     : (V-1) × H binary membership matrix excluding node v
#        - cluster_sizes : numeric vector of length H with current cluster sizes
#        - v_index       : index of the focal unit v (integer scalar)
#        - H             : number of existing clusters
#        - x             : vector or matrix of covariates (user-provided format)
#        - args          : list of hyperparameters specific to the similarity
#   2. Return a numeric vector of log-weights of length (H + 1):
#        one log-weight for each existing cluster and one for a potential new one.
#   3. Perform basic checks (type or coavariates, length, etc.) and avoid side effects.
#
# The returned log-weights are combined with the urn (partition) term and the
# network likelihood to sample a new cluster assignment for node v.
################################################################################
# 2. Gaussian auxiliary similarity with random mean and fixed variance
#
#    Model:
#        x_i | μ_h ~ N(μ_h, 1)
#        μ_h ~ N(m0, s0^2)
#
#    Integrated predictive:
#        Existing cluster h:  N(x_v | m_h, 1 + s_h^2)
#          s_h^2 = (1/s0^2 + n_h)^(-1)
#          m_h   = s_h^2 * (m0/s0^2 + n_h * x̄_h)
#        New cluster:          N(x_v | m0, 1 + s0^2)
#
#    Inputs:
#        args = list(m0 = ..., s0 = ...)  with s0 > 0
################################################################################

similarity_ppmx_gaussian_mean <- function(mode, x, args,
                                          Z_minus_v = NULL,
                                          cluster_sizes = NULL,
                                          v_index = NULL,
                                          H = NULL,
                                          Z = NULL) {

  if (!is.numeric(args$m0) || !is.numeric(args$s0) || args$s0 <= 0) {
    stop("args must contain m0 (numeric) and s0 > 0.")
  }
  if (!is.numeric(x)) {
    stop("x must be a numeric vector.")
  }

  m0 <- args$m0
  var0 <- args$s0^2

  if (mode == "node") {

    x_minus <- x[-v_index]
    n_h <- as.numeric(cluster_sizes)
    s1_h <- as.numeric(crossprod(Z_minus_v, x_minus))
    bar_h <- ifelse(n_h > 0, s1_h / n_h, 0)

    inv_var0 <- 1 / var0
    var_h <- 1 / (inv_var0 + n_h)
    m_h <- var_h * (inv_var0 * m0 + n_h * bar_h)

    var_pred_old <- 1 + var_h
    var_pred_new <- 1 + var0

    xv <- x[v_index]
    log_old <- -0.5 * (log(2 * pi * var_pred_old) + (xv - m_h)^2 / var_pred_old)
    log_new <- -0.5 * (log(2 * pi * var_pred_new) + (xv - m0)^2 / var_pred_new)

    return(c(log_old, log_new))
  }

  if (mode == "partition") {

    H <- ncol(Z)
    log_g_h <- numeric(H)

    for (h in seq_len(H)) {
      x_h <- x[Z[, h] == 1]
      n_h <- length(x_h)
      s1_h <- sum(x_h)

      log_g_h[h] <- -0.5 * (
        n_h * log(2 * pi) +                  # constant
        log(1 + n_h * var0) +                # block-size penalty
        sum(x_h^2) + m0^2 / var0 -           # covariate effect
          (s1_h + m0 / var0)^2 / (n_h + 1 / var0)
      )
    }

    return(log_g_h)
  }

  stop("mode must be either 'node' or 'partition'.")
}


similarity_dirichlet <- function(mode, x, args,
                                 Z_minus_v = NULL, cluster_sizes = NULL,
                                 v_index = NULL, H = NULL,
                                 Z = NULL) {

  stopifnot(is.factor(x))

  params <- as.numeric(args$params)
  if (length(params) != nlevels(x)) {
    stop("args$params must have length equal to nlevels(x).")
  }

  params_sum <- sum(params)
  X <- stats::model.matrix(~ x - 1)

  if (mode == "node") {

    Vx <- crossprod(Z_minus_v, X[-v_index, , drop = FALSE])
    cat_idx <- as.integer(x[v_index])

    prob_old <- (Vx[, cat_idx] + params[cat_idx]) / (cluster_sizes + params_sum)
    prob_new <- params[cat_idx] / params_sum

    return(log(c(prob_old, prob_new)))
  }

  if (mode == "partition") {

    H <- ncol(Z)
    log_g_h <- numeric(H)

    for (h in seq_len(H)) {
      counts_h <- colSums(X[Z[, h] == 1, , drop = FALSE])
      n_h <- sum(counts_h)

      log_g_h[h] <-
        lgamma(params_sum) - lgamma(params_sum + n_h) +
        sum(lgamma(params + counts_h) - lgamma(params))
    }

    return(log_g_h)
  }

  stop("mode must be either 'node' or 'partition'.")
}


################################################################################
# 4. Deviance-based similarity (Argiento et al., 2024, Section 3)
#
#    g(X_h*) = g(t_h),  t_h = D_h / s,  D_h = sum_{i in A_h} (x_i - xbar_h)^2
#
#    Kernels (no global gamma / lambda: alpha_g plays that role):
#        kernel = "A":  log g(t) = -t            (g_A with gamma = 1)
#        kernel = "B":  log g(t) = -log(1 + t)   (g_B with gamma = 1)
#
#    Scale s:
#        scale = "within": s = 1  (t_h = within deviance)
#        scale = "total":  s = T = sum_i (x_i - xbar)^2  (t_h = within / total)
#
#    0 < g <= 1 and g = 1 for singletons, so with raw calibration the Gamma
#    update for alpha_g has rate b_alpha - log G >= b_alpha > 0.
#
#    Inputs:
#        args = list(kernel = "A" or "B", scale = "within" or "total")
################################################################################

similarity_deviance <- function(mode, x, args,
                                Z_minus_v = NULL,
                                cluster_sizes = NULL,
                                v_index = NULL,
                                H = NULL,
                                Z = NULL) {

  kernel <- if (is.null(args$kernel)) "A" else args$kernel
  scale  <- if (is.null(args$scale)) "within" else args$scale

  if (!kernel %in% c("A", "B")) {
    stop("args$kernel must be 'A' or 'B'.")
  }
  if (!scale %in% c("within", "total")) {
    stop("args$scale must be 'within' or 'total'.")
  }
  if (!is.numeric(x)) {
    stop("x must be a numeric vector.")
  }

  s <- if (scale == "total") sum((x - mean(x))^2) else 1

  log_g <- switch(kernel,
    A = function(t) -t,
    B = function(t) -log1p(t)
  )

  if (mode == "node") {

    x_minus <- x[-v_index]
    n_h  <- as.numeric(cluster_sizes)
    s1_h <- as.numeric(crossprod(Z_minus_v, x_minus))
    s2_h <- as.numeric(crossprod(Z_minus_v, x_minus^2))

    bar_h <- ifelse(n_h > 0, s1_h / n_h, 0)
    D_h   <- pmax(s2_h - n_h * bar_h^2, 0)

    ## within deviance after adding node v to cluster h
    D_plus <- D_h + n_h / (n_h + 1) * (x[v_index] - bar_h)^2

    log_old <- log_g(D_plus / s) - log_g(D_h / s)
    log_new <- 0                      # singleton: t = 0, g = 1

    return(c(log_old, log_new))
  }

  if (mode == "partition") {

    H <- ncol(Z)
    log_g_h <- numeric(H)

    for (h in seq_len(H)) {
      x_h <- x[Z[, h] == 1]
      D_h <- sum((x_h - mean(x_h))^2)
      log_g_h[h] <- log_g(D_h / s)
    }

    return(log_g_h)
  }

  stop("mode must be either 'node' or 'partition'.")
}


## previous verison before mode (parition or node)
# similarity_ppmx_gaussian_mean <- function(Z_minus_v, cluster_sizes, v_index, H, x, args) {
  
#   # --- hyperparameters
#   if (!is.numeric(args$m0) || !is.numeric(args$s0) || args$s0 <= 0)
#     stop("args must contain m0 (numeric) and s0 > 0.")
#   if (!is.numeric(x))
#     stop("x must be a numeric vector.")

#   m0   <- args$m0
#   var0 <- (args$s0^2)         # prior variance

#   # --- cluster sufficient statistics (excluding v)
#   x_minus <- x[-v_index]
#   n_h  <- as.numeric(cluster_sizes)                 # cluster sizes
#   s1_h <- as.numeric(crossprod(Z_minus_v, x_minus)) # sum of x in each cluster
#   bar_h <- ifelse(n_h > 0, s1_h / n_h, 0)

#   # --- posterior mean and variance of μ_h | x_{S_h^{(-v)}}
#   inv_var0 <- 1 / var0
#   var_h <- 1 / (inv_var0 + n_h)
#   m_h   <- var_h * (inv_var0 * m0 + n_h * bar_h)

#   # --- predictive variances: τ_h^2 = 1 + var_h
#   var_pred_old <- 1 + var_h    # existing clusters
#   var_pred_new <- 1 + var0     # new cluster

#   # --- log predictive densities (up to additive constant)
#   xv <- x[v_index]
#   log_old <- -0.5 * (log(2 * pi * var_pred_old) + (xv - m_h)^2 / var_pred_old)
#   log_new <- -0.5 * (log(2 * pi * var_pred_new) + (xv - m0)^2 / var_pred_new)

#   c(log_old, log_new)          # vector of length H + 1
# }


# similarity_dirichlet <- function(Z_minus_v, cluster_sizes, v_index, H, 
#                                 x, args) {
#   # --- check inputs
#   # x: factor with C categories
#   stopifnot(is.factor(x))
  
#   params <- as.numeric(args$params)
#   if (length(params) != nlevels(x))
#     stop("args$params must have length equal to nlevels(x).")
#   params_sum <- sum(params)

#   # --- useful quantities
#   # One-hot representation computed on the fly (fast for one covariate)
#   X <- stats::model.matrix(~ x - 1)               # V x C
#   Vx <- crossprod(Z_minus_v, X[-v_index, , drop = FALSE])  # H x C
#   cat_idx <- as.integer(x[v_index])               # 1..C

#   # --- log densities
#   log_old <- (Vx[, cat_idx] + params[cat_idx]) / (cluster_sizes + params_sum)
#   log_new <-  params[cat_idx] / params_sum

#   log(c(log_old, log_new))                        # numeric length H+1, log-scale
# }

