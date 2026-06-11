# -------------------------------------------------------------------------
# Main Wrapper
# -------------------------------------------------------------------------

mltree_control <- function(split_grid = NULL,
                           max_numeric_splits = Inf,
                           min_rank_distance = 0) {
  list(
    split_grid = split_grid,
    max_numeric_splits = max_numeric_splits,
    min_rank_distance = min_rank_distance
  )
}

make_quantile_split_grid <- function(partition_vars,
                                     probs = c(0.20, 0.33, 0.50, 0.67, 0.80),
                                     na.rm = TRUE) {
  partition_vars <- as.data.frame(partition_vars)
  out <- list()

  for (nm in names(partition_vars)) {
    x <- partition_vars[[nm]]
    if (!is.numeric(x) && !is.integer(x)) next

    x <- as.numeric(x)
    x <- x[is.finite(x)]
    if (length(unique(x)) <= 1L) next

    q <- as.numeric(stats::quantile(
      x,
      probs = probs,
      na.rm = na.rm,
      names = FALSE,
      type = 7
    ))
    q <- sort(unique(q[is.finite(q)]))
    if (length(q) > 0L) out[[nm]] <- q
  }

  out
}

normalize_mltree_control <- function(control) {
  defaults <- mltree_control()
  if (is.null(control)) return(defaults)
  utils::modifyList(defaults, control)
}

prepare_split_grid <- function(split_grid, pv_names) {
  by_var <- stats::setNames(vector("list", length(pv_names)), pv_names)
  if (is.null(split_grid)) {
    return(list(input = NULL, by_var = by_var))
  }

  clean_grid <- function(x) sort(unique(as.numeric(x[is.finite(x)])))

  if (is.numeric(split_grid)) {
    grid <- clean_grid(split_grid)
    by_var[] <- rep(list(grid), length(by_var))
    return(list(input = grid, by_var = by_var))
  }

  if (!is.list(split_grid)) {
    stop("`split_grid` must be NULL, a numeric vector, or a named list.",
         call. = FALSE)
  }

  input <- list()
  grid_names <- names(split_grid)
  if (is.null(grid_names) || any(!nzchar(grid_names))) {
    if (length(split_grid) != length(pv_names)) {
      stop("Unnamed `split_grid` lists must have one element per partition variable.",
           call. = FALSE)
    }
    names(split_grid) <- pv_names
  }

  for (nm in names(split_grid)) {
    if (!nm %in% pv_names) next
    grid <- clean_grid(split_grid[[nm]])
    input[[nm]] <- grid
    by_var[[nm]] <- grid
  }

  list(input = input, by_var = by_var)
}

mltree <- function(y, z, partition_vars = NULL, S = NULL, cat_vars = NULL,
                   trm = 0.15, max_depth = 10,
                   min_obs = NULL, prune = TRUE, verbose = FALSE,
                   min_bic_gain = 0, control = mltree_control()) {

  cl <- match.call()
  control <- normalize_mltree_control(control)

  # Assume y and z are already supplied in the intended matrix form.
  T <- nrow(y)
  n <- ncol(y)
  q <- ncol(z)

  if (is.null(S)) S <- diag(n * q)
  q_beta <- ncol(S)
  q_sigma <- n * (n + 1) / 2

  if (is.null(partition_vars)) partition_vars <- z
  partition_vars <- as.data.frame(partition_vars)
  is_cat <- vapply(partition_vars, function(col) {
    is.factor(col) || is.character(col)
  }, logical(1))
  if (!is.null(cat_vars)) {
    is_cat[] <- FALSE
    is_cat[cat_vars] <- TRUE
    for (j in cat_vars) partition_vars[[j]] <- as.character(partition_vars[[j]])
  }

  p <- ncol(partition_vars)
  if (is.null(min_obs)) {
    min_obs <- max(n + 1, ceiling(q_beta / n) + 1, 5)
  }

  pv_names <- colnames(partition_vars)
  if (is.null(pv_names) || any(!nzchar(pv_names))) {
    pv_names <- paste0("X", seq_len(p))
    colnames(partition_vars) <- pv_names
  }
  z_names <- colnames(z)
  if (is.null(z_names) || any(!nzchar(z_names))) {
    z_names <- paste0("Z", seq_len(q))
  }
  y_names <- colnames(y)
  if (is.null(y_names) || any(!nzchar(y_names))) {
    y_names <- paste0("Y", seq_len(n))
  }

  prepared_split_grid <- prepare_split_grid(control$split_grid, pv_names)
  tol <- 1e-6
  max_iter <- 200
  ols_fast <- is_unrestricted_system(S, n, q)

  tree <- build_node(
    y_node = y,
    z_node = z,
    pv_node = partition_vars,
    depth = 0,
    indices = seq_len(T),
    S = S,
    n = n,
    q = q,
    q_beta = q_beta,
    q_sigma = q_sigma,
    trm = trm,
    max_depth = max_depth,
    min_obs = min_obs,
    is_cat = is_cat,
    pv_names = pv_names,
    split_grid_by_var = prepared_split_grid$by_var,
    max_numeric_splits = control$max_numeric_splits,
    min_rank_distance = control$min_rank_distance,
    min_bic_gain = min_bic_gain,
    tol = tol,
    max_iter = max_iter,
    ols_fast = ols_fast,
    verbose = verbose
  )

  final <- finalize_tree(
    tree = tree,
    y = y,
    z = z,
    S = S,
    n = n,
    q = q,
    q_beta = q_beta,
    q_sigma = q_sigma,
    tol = tol,
    max_iter = max_iter,
    prune = prune,
    ols_fast = ols_fast
  )

  result <- list(
    tree = final$tree,
    T = T,
    n = n,
    q = q,
    q_beta = q_beta,
    q_sigma = q_sigma,
    p = p,
    S = S,
    split_search = "joint",
    split_evaluation = "coefficient",
    covariance_evaluation = "pooled",
    ols_fast_path_active = ols_fast,
    trm = trm,
    max_depth = max_depth,
    min_obs = min_obs,
    min_bic_gain = min_bic_gain,
    control = control,
    split_grid = prepared_split_grid$input,
    prune = prune,
    global_bic = final$bic,
    pv_names = pv_names,
    z_names = z_names,
    y_names = y_names,
    is_cat = is_cat,
    partition_vars = partition_vars,
    call = cl
  )
  class(result) <- "mltree"
  result
}


# -------------------------------------------------------------------------
# Basic Matrix Helpers
# -------------------------------------------------------------------------

is_unrestricted_system <- function(S, n, q) {
  q_full <- n * q
  is.matrix(S) &&
    nrow(S) == q_full &&
    ncol(S) == q_full &&
    isTRUE(all.equal(S, diag(q_full), check.attributes = FALSE))
}


pinv <- function(x, tol = sqrt(.Machine$double.eps)) {
  if (requireNamespace("MASS", quietly = TRUE)) {
    return(MASS::ginv(x, tol = tol))
  }

  sv <- svd(x)
  if (length(sv$d) == 0) {
    return(matrix(0, nrow = ncol(x), ncol = nrow(x)))
  }
  keep <- sv$d > tol * max(sv$d)
  if (!any(keep)) {
    return(matrix(0, nrow = ncol(x), ncol = nrow(x)))
  }

  sv$v[, keep, drop = FALSE] %*%
    (diag(1 / sv$d[keep], nrow = sum(keep)) %*%
       t(sv$u[, keep, drop = FALSE]))
}


logdet_or_inf <- function(x) {
  x <- (x + t(x)) / 2
  det_x <- determinant(x, logarithm = TRUE)
  if (det_x$sign <= 0) return(Inf)
  as.numeric(det_x$modulus)
}


transform_system <- function(y_node, z_node, S, n, q_beta) {
  n_node <- nrow(y_node)
  maty <- matrix(as.vector(t(y_node)), ncol = 1)
  matz <- matrix(0, nrow = n_node * n, ncol = q_beta)
  eye_n <- diag(n)

  for (i in seq_len(n_node)) {
    rows_i <- ((i - 1) * n + 1):(i * n)
    matz[rows_i, ] <- kronecker(eye_n, z_node[i, , drop = FALSE]) %*% S
  }

  list(maty = maty, matz = matz)
}


stacked_rows <- function(indices, n) {
  as.integer(unlist(lapply(indices, function(i) {
    ((i - 1) * n + 1):(i * n)
  }), use.names = FALSE))
}


# -------------------------------------------------------------------------
# Estimation Primitives
# -------------------------------------------------------------------------


fgls_fit <- function(segx, segy, n, tol = 1e-6, max_iter = 200) {
  segment_length <- nrow(segy) / n
  q <- ncol(segx)

  # GLS weight W = I_T (x) Sigma^{-1} is block-diagonal with identical blocks,
  # so X'WX = sum_{i,k} Sigma^{-1}[i,k] * (Xi' Xk) where Xi stacks equation i's
  # regressor rows across the T time blocks. The cross products Xi'Xk and Xi'Yk
  # do NOT depend on Sigma, so precompute them once (avoids forming the full
  # (nT)x(nT) kronecker weight matrix each iteration). Mathematically identical
  # to the explicit-kronecker GLS; only faster.
  eq_rows <- lapply(seq_len(n), function(i)
    seq.int(i, by = n, length.out = segment_length))
  Xi <- lapply(eq_rows, function(r) segx[r, , drop = FALSE])
  Yi <- lapply(eq_rows, function(r) segy[r, , drop = FALSE])
  XX <- lapply(Xi, function(xi) lapply(Xi, function(xk) crossprod(xi, xk)))
  XY <- lapply(Xi, function(xi) lapply(Yi, function(yk) crossprod(xi, yk)))

  beta <- pinv(crossprod(segx)) %*% crossprod(segx, segy)   # initial OLS
  residual <- segy - segx %*% beta
  umat <- matrix(as.vector(residual), ncol = n, byrow = TRUE)
  sigma <- crossprod(umat) / segment_length
  iterations <- 0
  converged <- FALSE

  while (!converged && iterations < max_iter) {
    previous_sigma <- sigma
    si <- pinv(previous_sigma)
    A <- matrix(0, q, q)
    bvec <- matrix(0, q, ncol(segy))
    for (i in seq_len(n)) for (k in seq_len(n)) {
      w <- si[i, k]
      if (w != 0) {
        A <- A + w * XX[[i]][[k]]
        bvec <- bvec + w * XY[[i]][[k]]
      }
    }
    beta <- pinv(A) %*% bvec
    residual <- segy - segx %*% beta
    umat <- matrix(as.vector(residual), ncol = n, byrow = TRUE)
    sigma <- crossprod(umat) / segment_length
    iterations <- iterations + 1
    converged <- max(abs(sigma - previous_sigma)) <= tol
  }

  list(beta = beta, sigma = sigma, iterations = iterations)
}


cross_stats <- function(y_node, z_node) {
  list(
    n = nrow(y_node),
    zz = crossprod(z_node),
    zy = crossprod(z_node, y_node),
    yy = crossprod(y_node)
  )
}


segment_fit <- function(stats) {
  if (stats$n <= 0) return(NULL)

  beta_matrix <- pinv(stats$zz) %*% stats$zy
  sse <- stats$yy - t(stats$zy) %*% beta_matrix
  sse <- (sse + t(sse)) / 2
  sigma <- sse / stats$n
  logdet <- logdet_or_inf(sigma)
  if (!is.finite(logdet)) return(NULL)

  list(
    beta_matrix = beta_matrix,
    beta = matrix(as.vector(beta_matrix), ncol = 1),
    sse = sse,
    sigma = sigma,
    logdet = logdet,
    objective = stats$n * logdet,
    n = stats$n
  )
}


fit_leaf_ols <- function(y_node, z_node, indices, q_beta, q_sigma) {
  fit <- segment_fit(cross_stats(y_node, z_node))
  if (is.null(fit)) return(NULL)

  residuals <- y_node - z_node %*% fit$beta_matrix
  bic <- fit$objective + (q_beta + q_sigma) * log(nrow(y_node))

  list(
    type = "leaf",
    n = nrow(y_node),
    indices = indices,
    coefficients = fit$beta,
    sigma = fit$sigma,
    residuals = residuals,
    logdet = fit$logdet,
    objective = fit$objective,
    bic = bic,
    iterations = 0
  )
}


fit_leaf_fgls <- function(y_node, z_node, indices, S, n, q_beta, q_sigma,
                          tol, max_iter) {
  transformed <- transform_system(y_node, z_node, S, n, q_beta)
  fit <- tryCatch(
    fgls_fit(transformed$matz, transformed$maty, n, tol, max_iter),
    error = function(e) NULL
  )
  if (is.null(fit)) return(NULL)

  residual_vector <- transformed$maty - transformed$matz %*% fit$beta
  residuals <- matrix(as.vector(residual_vector), ncol = n, byrow = TRUE)
  logdet <- logdet_or_inf(fit$sigma)
  if (!is.finite(logdet)) return(NULL)

  objective <- nrow(y_node) * logdet
  bic <- objective + (q_beta + q_sigma) * log(nrow(y_node))

  list(
    type = "leaf",
    n = nrow(y_node),
    indices = indices,
    coefficients = fit$beta,
    sigma = fit$sigma,
    residuals = residuals,
    logdet = logdet,
    objective = objective,
    bic = bic,
    iterations = fit$iterations
  )
}


fit_leaf <- function(y_node, z_node, indices, S, n, q, q_beta, q_sigma,
                     tol, max_iter, ols_fast) {
  if (ols_fast) {
    fit_leaf_ols(y_node, z_node, indices, q_beta, q_sigma)
  } else {
    fit_leaf_fgls(y_node, z_node, indices, S, n, q_beta, q_sigma,
                  tol, max_iter)
  }
}


# -------------------------------------------------------------------------
# Split Evaluation
# -------------------------------------------------------------------------

fit_split_pooled <- function(y_node, z_node, left_mask, S, n, q_beta,
                             q_sigma, tol, max_iter) {
  n_node <- nrow(y_node)
  transformed <- transform_system(y_node, z_node, S, n, q_beta)
  stacked_left <- rep(left_mask, each = n)

  split_matz <- matrix(0, nrow = nrow(transformed$matz), ncol = 2 * q_beta)
  split_matz[stacked_left, seq_len(q_beta)] <-
    transformed$matz[stacked_left, , drop = FALSE]
  split_matz[!stacked_left, q_beta + seq_len(q_beta)] <-
    transformed$matz[!stacked_left, , drop = FALSE]

  fit <- tryCatch(
    fgls_fit(split_matz, transformed$maty, n, tol, max_iter),
    error = function(e) NULL
  )
  if (is.null(fit)) return(NULL)

  residual_vector <- transformed$maty - split_matz %*% fit$beta
  residuals <- matrix(as.vector(residual_vector), ncol = n, byrow = TRUE)
  logdet <- logdet_or_inf(fit$sigma)
  if (!is.finite(logdet)) return(NULL)

  objective <- n_node * logdet
  list(
    objective = objective,
    bic = objective + (2 * q_beta + q_sigma) * log(n_node),
    sigma = fit$sigma,
    beta_left = fit$beta[seq_len(q_beta), , drop = FALSE],
    beta_right = fit$beta[q_beta + seq_len(q_beta), , drop = FALSE],
    residuals = residuals,
    residuals_left = residuals[left_mask, , drop = FALSE],
    residuals_right = residuals[!left_mask, , drop = FALSE],
    iterations = fit$iterations
  )
}


fit_split_leaf_objective <- function(y_node, z_node, left_mask, S, n, q,
                                     q_beta, q_sigma, tol, max_iter,
                                     ols_fast) {
  left <- fit_leaf(
    y_node[left_mask, , drop = FALSE],
    z_node[left_mask, , drop = FALSE],
    which(left_mask),
    S, n, q, q_beta, q_sigma, tol, max_iter, ols_fast
  )
  right <- fit_leaf(
    y_node[!left_mask, , drop = FALSE],
    z_node[!left_mask, , drop = FALSE],
    which(!left_mask),
    S, n, q, q_beta, q_sigma, tol, max_iter, ols_fast
  )
  if (is.null(left) || is.null(right)) return(Inf)
  left$objective + right$objective
}


# -------------------------------------------------------------------------
# Fast Search Primitives
# -------------------------------------------------------------------------

cumulative_stats <- function(y_sorted, z_sorted, n, q) {
  n_node <- nrow(y_sorted)
  cum_zz <- array(0, dim = c(q, q, n_node))
  cum_zy <- array(0, dim = c(q, n, n_node))
  cum_yy <- array(0, dim = c(n, n, n_node))
  zz <- matrix(0, q, q)
  zy <- matrix(0, q, n)
  yy <- matrix(0, n, n)

  for (i in seq_len(n_node)) {
    zi <- z_sorted[i, ]
    yi <- y_sorted[i, ]
    zz <- zz + tcrossprod(zi)
    zy <- zy + tcrossprod(zi, yi)
    yy <- yy + tcrossprod(yi)
    cum_zz[, , i] <- zz
    cum_zy[, , i] <- zy
    cum_yy[, , i] <- yy
  }

  list(
    n = n_node,
    cum_zz = cum_zz,
    cum_zy = cum_zy,
    cum_yy = cum_yy,
    total = list(n = n_node, zz = zz, zy = zy, yy = yy)
  )
}


array_slice <- function(x, i) {
  out <- x[, , i, drop = FALSE]
  dim(out) <- dim(x)[1:2]
  out
}


split_stats <- function(cs, k) {
  left <- list(
    n = k,
    zz = array_slice(cs$cum_zz, k),
    zy = array_slice(cs$cum_zy, k),
    yy = array_slice(cs$cum_yy, k)
  )
  right <- list(
    n = cs$n - k,
    zz = cs$total$zz - left$zz,
    zy = cs$total$zy - left$zy,
    yy = cs$total$yy - left$yy
  )
  list(left = left, right = right)
}


recursive_seg_obj <- function(maty, matz, n, h, tol, max_iter) {
  bigt <- nrow(maty) / n
  out <- rep(Inf, bigt)
  if (bigt < h) return(out)

  idx <- 1:(h * n)
  segx <- matz[idx, , drop = FALSE]
  segy <- maty[idx, , drop = FALSE]
  fit <- tryCatch(fgls_fit(segx, segy, n, tol, max_iter),
                  error = function(e) NULL)
  if (is.null(fit)) return(out)

  bstar <- fit$beta
  vvar <- fit$sigma
  logdet <- logdet_or_inf(vvar)
  if (!is.finite(logdet)) return(out)

  ibigv <- kronecker(diag(h), pinv(vvar))
  ihstar <- pinv(t(segx) %*% ibigv %*% segx)
  ystar <- segy
  zstar <- segx
  warm_sigma <- vvar
  out[h] <- h * logdet

  j <- h + 1
  while (j <= bigt) {
    idx_j <- ((j - 1) * n + 1):(j * n)
    x_j <- matz[idx_j, , drop = FALSE]
    y_j <- maty[idx_j, , drop = FALSE]

    gstar <- ihstar %*% t(x_j)
    tempz <- rbind(zstar, x_j)
    tempy <- rbind(ystar, y_j)
    current_sigma <- warm_sigma
    itr <- 0
    converged <- FALSE
    b <- bstar
    icstar <- NULL

    while (!converged && itr < max_iter) {
      previous_sigma <- current_sigma
      icstar <- pinv(previous_sigma + x_j %*% ihstar %*% t(x_j))
      b <- bstar + gstar %*% icstar %*% (y_j - x_j %*% bstar)
      res <- tempy - tempz %*% b
      umat <- matrix(as.vector(res), ncol = n, byrow = TRUE)
      vvar <- t(umat) %*% umat / j
      itr <- itr + 1
      converged <- max(abs(vvar - previous_sigma)) <= tol
      current_sigma <- vvar
    }

    logdet <- logdet_or_inf(vvar)
    if (is.finite(logdet)) out[j] <- j * logdet
    if (is.null(icstar)) break

    bstar <- b
    zstar <- tempz
    ystar <- tempy
    warm_sigma <- vvar
    ihstar <- ihstar - gstar %*% icstar %*% t(gstar)
    j <- j + 1
  }

  out
}


numeric_split_candidates <- function(x_sorted, h, split_grid = NULL,
                                     max_numeric_splits = Inf,
                                     min_rank_distance = 0) {
  n_node <- length(x_sorted)

  if (is.null(split_grid)) {
    candidate_positions <- which(
      x_sorted[-length(x_sorted)] != x_sorted[-1]
    )
    candidate_positions <- candidate_positions[
      candidate_positions >= h & candidate_positions <= n_node - h
    ]
    if (length(candidate_positions) == 0L) return(NULL)

    if (is.finite(max_numeric_splits) &&
        length(candidate_positions) > max_numeric_splits) {
      keep <- unique(round(seq(
        1,
        length(candidate_positions),
        length.out = max_numeric_splits
      )))
      candidate_positions <- candidate_positions[keep]
    }

    if (min_rank_distance > 0 && length(candidate_positions) > 1L) {
      ranks <- candidate_positions / n_node
      keep <- logical(length(candidate_positions))
      last_rank <- -Inf
      for (i in seq_along(candidate_positions)) {
        if (ranks[i] - last_rank >= min_rank_distance) {
          keep[i] <- TRUE
          last_rank <- ranks[i]
        }
      }
      candidate_positions <- candidate_positions[keep]
    }

    candidate_values <- (
      x_sorted[candidate_positions] + x_sorted[candidate_positions + 1L]
    ) / 2
  } else {
    split_grid <- sort(unique(as.numeric(split_grid[is.finite(split_grid)])))
    split_grid <- split_grid[split_grid > min(x_sorted) & split_grid < max(x_sorted)]
    if (length(split_grid) == 0L) return(NULL)

    candidate_positions <- vapply(split_grid, function(v) {
      sum(x_sorted <= v)
    }, integer(1))
    ok <- candidate_positions >= h & candidate_positions <= n_node - h
    candidate_positions <- candidate_positions[ok]
    candidate_values <- split_grid[ok]

    if (length(candidate_positions) == 0L) return(NULL)
    keep <- !duplicated(candidate_positions)
    candidate_positions <- candidate_positions[keep]
    candidate_values <- candidate_values[keep]
  }

  list(positions = candidate_positions, values = candidate_values)
}

search_numeric_joint_ols <- function(y_sorted, z_sorted, x_sorted, h, n,
                                     q, candidate_positions = NULL) {
  cs <- cumulative_stats(y_sorted, z_sorted, n, q)
  n_node <- nrow(y_sorted)
  if (is.null(candidate_positions)) {
    candidate_positions <- h:(n_node - h)
  }
  best_obj <- Inf
  best_k <- NULL
  best_idx <- NULL

  for (idx in seq_along(candidate_positions)) {
    k <- candidate_positions[idx]
    if (x_sorted[k] == x_sorted[k + 1]) next
    stats <- split_stats(cs, k)
    left <- segment_fit(stats$left)
    right <- segment_fit(stats$right)
    if (is.null(left) || is.null(right)) next

    objective <- left$objective + right$objective
    if (objective < best_obj) {
      best_obj <- objective
      best_k <- k
      best_idx <- idx
    }
  }

  if (is.null(best_k)) return(NULL)
  list(k = best_k, candidate_index = best_idx, objective = best_obj)
}


search_numeric_joint_gls <- function(y_sorted, z_sorted, x_sorted, h, S, n,
                                     q_beta, tol, max_iter,
                                     candidate_positions = NULL) {
  n_node <- nrow(y_sorted)
  if (is.null(candidate_positions)) {
    candidate_positions <- h:(n_node - h)
  }
  transformed <- transform_system(y_sorted, z_sorted, S, n, q_beta)
  forward <- recursive_seg_obj(
    transformed$maty, transformed$matz, n, h, tol, max_iter
  )

  rev_idx <- rev(seq_len(n_node))
  transformed_rev <- transform_system(
    y_sorted[rev_idx, , drop = FALSE],
    z_sorted[rev_idx, , drop = FALSE],
    S, n, q_beta
  )
  backward <- recursive_seg_obj(
    transformed_rev$maty, transformed_rev$matz, n, h, tol, max_iter
  )

  best_obj <- Inf
  best_k <- NULL
  best_idx <- NULL
  for (idx in seq_along(candidate_positions)) {
    k <- candidate_positions[idx]
    if (x_sorted[k] == x_sorted[k + 1]) next
    objective <- forward[k] + backward[n_node - k]
    if (is.finite(objective) && objective < best_obj) {
      best_obj <- objective
      best_k <- k
      best_idx <- idx
    }
  }

  if (is.null(best_k)) return(NULL)
  list(k = best_k, candidate_index = best_idx, objective = best_obj)
}


# -------------------------------------------------------------------------
# Split Search Wrappers
# -------------------------------------------------------------------------

find_num_split <- function(y_node, z_node, x, h, S, n, q, q_beta,
                           q_sigma, tol, max_iter, ols_fast,
                           split_grid = NULL,
                           max_numeric_splits = Inf,
                           min_rank_distance = 0) {
  x <- as.numeric(x)
  if (length(unique(x)) <= 1) return(NULL)

  ord <- order(x)
  y_sorted <- y_node[ord, , drop = FALSE]
  z_sorted <- z_node[ord, , drop = FALSE]
  x_sorted <- x[ord]
  candidates <- numeric_split_candidates(
    x_sorted = x_sorted,
    h = h,
    split_grid = split_grid,
    max_numeric_splits = max_numeric_splits,
    min_rank_distance = min_rank_distance
  )
  if (is.null(candidates)) return(NULL)

  search <- if (ols_fast) {
    search_numeric_joint_ols(
      y_sorted, z_sorted, x_sorted, h, n, q,
      candidate_positions = candidates$positions
    )
  } else {
    search_numeric_joint_gls(y_sorted, z_sorted, x_sorted, h, S, n,
                             q_beta, tol, max_iter,
                             candidate_positions = candidates$positions)
  }
  if (is.null(search)) return(NULL)

  split_val <- candidates$values[search$candidate_index]
  left_mask <- x <= split_val
  final <- fit_split_pooled(
    y_node, z_node, left_mask, S, n, q_beta, q_sigma, tol, max_iter
  )
  if (is.null(final)) return(NULL)

  list(
    left_mask = left_mask,
    split_val = split_val,
    split_left_levels = NULL,
    search_objective = search$objective,
    objective = final$objective,
    bic = final$bic,
    fit = final
  )
}


find_cat_split <- function(y_node, z_node, x, h, S, n, q, q_beta,
                           q_sigma, tol, max_iter, ols_fast) {
  levels_vec <- sort(unique(as.character(x)))
  n_levels <- length(levels_vec)
  if (n_levels < 2) return(NULL)

  best_obj <- Inf
  best_left_levels <- NULL
  n_combos <- 2^(n_levels - 1) - 1

  for (s in 0:(n_combos - 1)) {
    left_levels <- levels_vec[1]
    for (bit in seq_len(n_levels - 1) - 1) {
      if (bitwAnd(s, 2^bit) > 0) {
        left_levels <- c(left_levels, levels_vec[bit + 2])
      }
    }

    left_mask <- as.character(x) %in% left_levels
    n_left <- sum(left_mask)
    n_right <- length(left_mask) - n_left
    if (n_left < h || n_right < h) next

    objective <- fit_split_leaf_objective(
      y_node, z_node, left_mask, S, n, q, q_beta, q_sigma,
      tol, max_iter, ols_fast
    )
    if (is.finite(objective) && objective < best_obj) {
      best_obj <- objective
      best_left_levels <- left_levels
    }
  }

  if (is.null(best_left_levels)) return(NULL)
  left_mask <- as.character(x) %in% best_left_levels
  final <- fit_split_pooled(
    y_node, z_node, left_mask, S, n, q_beta, q_sigma, tol, max_iter
  )
  if (is.null(final)) return(NULL)

  list(
    left_mask = left_mask,
    split_val = NULL,
    split_left_levels = best_left_levels,
    search_objective = best_obj,
    objective = final$objective,
    bic = final$bic,
    fit = final
  )
}


# -------------------------------------------------------------------------
# Tree Growth
# -------------------------------------------------------------------------

build_node <- function(y_node, z_node, pv_node, depth, indices, S, n, q,
                       q_beta, q_sigma, trm, max_depth, min_obs, is_cat,
                       pv_names, split_grid_by_var, max_numeric_splits,
                       min_rank_distance, min_bic_gain,
                       tol, max_iter, ols_fast, verbose) {
  n_node <- nrow(y_node)
  h <- max(ceiling(trm * n_node), min_obs)

  fit0 <- fit_leaf(
    y_node, z_node, indices, S, n, q, q_beta, q_sigma,
    tol, max_iter, ols_fast
  )
  if (is.null(fit0)) {
    stop("A node could not be fit. Try increasing `min_obs` or simplifying `S`.",
         call. = FALSE)
  }

  if (n_node < 2 * h || depth >= max_depth) {
    return(fit0)
  }

  best <- NULL
  best_j <- NULL
  best_split_type <- NULL
  best_bic <- fit0$bic - min_bic_gain

  for (j in seq_along(pv_node)) {
    col_j <- pv_node[[j]]
    if (is_cat[j]) {
      cand <- find_cat_split(
        y_node, z_node, col_j, h, S, n, q, q_beta, q_sigma,
        tol, max_iter, ols_fast
      )
      split_type <- "categorical"
    } else {
      cand <- find_num_split(
        y_node, z_node, col_j, h, S, n, q, q_beta, q_sigma,
        tol, max_iter, ols_fast,
        split_grid = split_grid_by_var[[pv_names[j]]],
        max_numeric_splits = max_numeric_splits,
        min_rank_distance = min_rank_distance
      )
      split_type <- "numeric"
    }

    if (is.null(cand)) next
    if (cand$bic < best_bic) {
      best <- cand
      best_j <- j
      best_split_type <- split_type
      best_bic <- cand$bic
    }
  }

  if (is.null(best_j)) return(fit0)

  if (verbose) {
    print_split(depth, pv_names[best_j], best_split_type, best, fit0$bic,
                n_node)
  }

  left_mask <- best$left_mask
  left_child <- build_node(
    y_node[left_mask, , drop = FALSE],
    z_node[left_mask, , drop = FALSE],
    pv_node[left_mask, , drop = FALSE],
    depth + 1,
    indices[left_mask],
    S, n, q, q_beta, q_sigma, trm, max_depth, min_obs,
    is_cat, pv_names, split_grid_by_var, max_numeric_splits,
    min_rank_distance, min_bic_gain, tol, max_iter, ols_fast, verbose
  )
  right_child <- build_node(
    y_node[!left_mask, , drop = FALSE],
    z_node[!left_mask, , drop = FALSE],
    pv_node[!left_mask, , drop = FALSE],
    depth + 1,
    indices[!left_mask],
    S, n, q, q_beta, q_sigma, trm, max_depth, min_obs,
    is_cat, pv_names, split_grid_by_var, max_numeric_splits,
    min_rank_distance, min_bic_gain, tol, max_iter, ols_fast, verbose
  )

  list(
    type = "internal",
    split_var = best_j,
    split_var_name = pv_names[best_j],
    split_type = best_split_type,
    split_val = if (best_split_type == "numeric") best$split_val else NULL,
    split_left_levels = if (best_split_type == "categorical") {
      best$split_left_levels
    } else {
      NULL
    },
    bic_nosplit = fit0$bic,
    bic_split = best$bic,
    search_objective = best$search_objective,
    objective_nosplit = fit0$objective,
    objective_split = best$objective,
    n = n_node,
    indices = indices,
    left = left_child,
    right = right_child
  )
}


print_split <- function(depth, split_name, split_type, candidate, parent_bic,
                        n_node) {
  if (split_type == "numeric") {
    cat(sprintf(
      "Depth %d: Split on %s <= %.4f (BIC: %.2f -> %.2f, n=%d)\n",
      depth, split_name, candidate$split_val, parent_bic, candidate$bic, n_node
    ))
  } else {
    cat(sprintf(
      "Depth %d: Split on %s in {%s} (BIC: %.2f -> %.2f, n=%d)\n",
      depth, split_name, paste(candidate$split_left_levels, collapse = ", "),
      parent_bic, candidate$bic, n_node
    ))
  }
}


# -------------------------------------------------------------------------
# Pruning and Finalization
# -------------------------------------------------------------------------

count_leaves <- function(node) {
  if (node$type == "leaf") return(1)
  count_leaves(node$left) + count_leaves(node$right)
}


tree_depth <- function(node) {
  if (node$type == "leaf") return(0)
  1 + max(tree_depth(node$left), tree_depth(node$right))
}


collect_leaves <- function(node) {
  if (node$type == "leaf") return(list(node))
  c(collect_leaves(node$left), collect_leaves(node$right))
}


collect_indices <- function(node) {
  if (node$type == "leaf") return(node$indices)
  c(collect_indices(node$left), collect_indices(node$right))
}


collect_residuals <- function(node) {
  if (node$type == "leaf") return(node$residuals)
  rbind(collect_residuals(node$left), collect_residuals(node$right))
}


tree_objective_pooled <- function(node) {
  residuals <- collect_residuals(node)
  sigma <- t(residuals) %*% residuals / nrow(residuals)
  nrow(residuals) * logdet_or_inf(sigma)
}


apply_leaf_updates <- function(node, updates, counter) {
  if (node$type == "leaf") {
    counter$i <- counter$i + 1
    update <- updates[[counter$i]]
    node$coefficients <- update$coefficients
    node$sigma <- update$sigma
    node$residuals <- update$residuals
    node$logdet <- update$logdet
    node$objective <- update$objective
    node$bic <- update$bic
    node$iterations <- update$iterations
    return(node)
  }

  node$left <- apply_leaf_updates(node$left, updates, counter)
  node$right <- apply_leaf_updates(node$right, updates, counter)
  node
}


refit_pooled_tree <- function(node, y, z, S, n, q_beta, q_sigma, tol,
                              max_iter) {
  T <- nrow(y)
  leaves <- collect_leaves(node)
  n_leaves <- length(leaves)
  transformed <- transform_system(y, z, S, n, q_beta)
  tree_matz <- matrix(
    0, nrow = nrow(transformed$matz), ncol = n_leaves * q_beta
  )

  for (leaf_id in seq_along(leaves)) {
    idx <- leaves[[leaf_id]]$indices
    rows <- stacked_rows(idx, n)
    cols <- ((leaf_id - 1) * q_beta + 1):(leaf_id * q_beta)
    tree_matz[rows, cols] <- transformed$matz[rows, , drop = FALSE]
  }

  fit <- tryCatch(
    fgls_fit(tree_matz, transformed$maty, n, tol, max_iter),
    error = function(e) NULL
  )
  if (is.null(fit)) return(list(tree = node, bic = Inf, objective = Inf))

  residual_vector <- transformed$maty - tree_matz %*% fit$beta
  residuals <- matrix(as.vector(residual_vector), ncol = n, byrow = TRUE)
  logdet <- logdet_or_inf(fit$sigma)
  if (!is.finite(logdet)) return(list(tree = node, bic = Inf, objective = Inf))

  updates <- vector("list", n_leaves)
  for (leaf_id in seq_along(leaves)) {
    idx <- leaves[[leaf_id]]$indices
    cols <- ((leaf_id - 1) * q_beta + 1):(leaf_id * q_beta)
    updates[[leaf_id]] <- list(
      coefficients = fit$beta[cols, , drop = FALSE],
      sigma = fit$sigma,
      residuals = residuals[idx, , drop = FALSE],
      logdet = logdet,
      objective = length(idx) * logdet,
      bic = length(idx) * logdet + q_beta * log(T),
      iterations = fit$iterations
    )
  }

  counter <- new.env(parent = emptyenv())
  counter$i <- 0
  updated_tree <- apply_leaf_updates(node, updates, counter)
  objective <- T * logdet
  bic <- objective + (n_leaves * q_beta + q_sigma) * log(T)
  list(tree = updated_tree, bic = bic, objective = objective, sigma = fit$sigma)
}


collapse_to_leaf <- function(node, y, z, S, n, q, q_beta, q_sigma,
                             tol, max_iter, ols_fast) {
  idx <- collect_indices(node)
  fit_leaf(
    y[idx, , drop = FALSE],
    z[idx, , drop = FALSE],
    idx,
    S, n, q, q_beta, q_sigma, tol, max_iter, ols_fast
  )
}


weakest_link <- function(node, y, z, S, n, q, q_beta, q_sigma, tol,
                         max_iter, ols_fast, path = character()) {
  if (node$type == "leaf") return(list(alpha = Inf, path = NULL))

  collapsed <- collapse_to_leaf(
    node, y, z, S, n, q, q_beta, q_sigma, tol, max_iter, ols_fast
  )
  if (is.null(collapsed)) {
    alpha_here <- Inf
  } else {
    subtree_obj <- tree_objective_pooled(node)
    alpha_here <- (collapsed$objective - subtree_obj) / (count_leaves(node) - 1)
  }

  left <- weakest_link(
    node$left, y, z, S, n, q, q_beta, q_sigma, tol, max_iter,
    ols_fast, c(path, "left")
  )
  right <- weakest_link(
    node$right, y, z, S, n, q, q_beta, q_sigma, tol, max_iter,
    ols_fast, c(path, "right")
  )
  candidates <- list(list(alpha = alpha_here, path = path), left, right)
  candidates[[which.min(vapply(candidates, `[[`, numeric(1), "alpha"))]]
}


prune_at <- function(node, path, y, z, S, n, q, q_beta, q_sigma, tol,
                     max_iter, ols_fast) {
  if (length(path) == 0) {
    return(collapse_to_leaf(
      node, y, z, S, n, q, q_beta, q_sigma, tol, max_iter, ols_fast
    ))
  }

  if (path[1] == "left") {
    node$left <- prune_at(
      node$left, path[-1], y, z, S, n, q, q_beta, q_sigma,
      tol, max_iter, ols_fast
    )
  } else {
    node$right <- prune_at(
      node$right, path[-1], y, z, S, n, q, q_beta, q_sigma,
      tol, max_iter, ols_fast
    )
  }
  node
}


finalize_tree <- function(tree, y, z, S, n, q, q_beta, q_sigma, tol,
                          max_iter, prune, ols_fast) {
  initial <- refit_pooled_tree(tree, y, z, S, n, q_beta, q_sigma, tol,
                               max_iter)
  tree <- initial$tree

  if (!prune) {
    return(initial)
  }

  best_tree <- tree
  best_bic <- initial$bic
  current <- tree

  repeat {
    if (current$type == "leaf") break
    weakest <- weakest_link(
      current, y, z, S, n, q, q_beta, q_sigma, tol, max_iter, ols_fast
    )
    if (is.infinite(weakest$alpha)) break

    current <- prune_at(
      current, weakest$path, y, z, S, n, q, q_beta, q_sigma,
      tol, max_iter, ols_fast
    )
    current_fit <- refit_pooled_tree(
      current, y, z, S, n, q_beta, q_sigma, tol, max_iter
    )
    current <- current_fit$tree
    if (current_fit$bic <= best_bic) {
      best_bic <- current_fit$bic
      best_tree <- current
    }
  }

  list(tree = best_tree, bic = best_bic)
}


# -------------------------------------------------------------------------
# Print and Prediction Methods
# -------------------------------------------------------------------------

print_node <- function(node, prefix) {
  if (node$type == "leaf") {
    cat(sprintf(
      "%s[Leaf] n=%d, logdet=%.4f, BIC=%.2f\n",
      prefix, node$n, node$logdet, node$bic
    ))
    return(invisible(NULL))
  }

  if (node$split_type == "numeric") {
    cat(sprintf(
      "%s[Split] %s <= %.4f (n=%d, BIC: %.2f -> %.2f)\n",
      prefix, node$split_var_name, node$split_val,
      node$n, node$bic_nosplit, node$bic_split
    ))
  } else {
    cat(sprintf(
      "%s[Split] %s in {%s} (n=%d, BIC: %.2f -> %.2f)\n",
      prefix, node$split_var_name,
      paste(node$split_left_levels, collapse = ", "),
      node$n, node$bic_nosplit, node$bic_split
    ))
  }

  cat(sprintf("%s  Left:\n", prefix))
  print_node(node$left, paste0(prefix, "    "))
  cat(sprintf("%s  Right:\n", prefix))
  print_node(node$right, paste0(prefix, "    "))
  invisible(NULL)
}


plot.mltree <- function(x, cex = 0.85, main = "mltree", ...) {
  nodes <- list()
  leaf_id <- 0

  add_nodes <- function(node, depth, parent, label) {
    id <- length(nodes) + 1

    if (node$type == "leaf") {
      leaf_id <<- leaf_id + 1
      nodes[[id]] <<- list(
        id = id, parent = parent, depth = depth, type = "leaf",
        x = leaf_id, label = sprintf("%s\nn=%d", label, node$n)
      )
      return(invisible(NULL))
    }

    nodes[[id]] <<- list(
      id = id, parent = parent, depth = depth, type = "internal",
      x = NA_real_, label = label
    )

    if (node$split_type == "numeric") {
      left_label <- sprintf("%s <= %.3f", node$split_var_name, node$split_val)
      right_label <- sprintf("%s > %.3f", node$split_var_name, node$split_val)
    } else {
      lev <- paste(node$split_left_levels, collapse = ", ")
      left_label <- sprintf("%s in {%s}", node$split_var_name, lev)
      right_label <- sprintf("%s not in {%s}", node$split_var_name, lev)
    }

    add_nodes(node$left, depth + 1, id, left_label)
    add_nodes(node$right, depth + 1, id, right_label)
  }

  add_nodes(x$tree, 0, NA_integer_, "All data")

  child_ids <- function(id) {
    which(vapply(nodes, function(nd) {
      !is.na(nd$parent) && nd$parent == id
    }, logical(1)))
  }

  max_depth <- max(vapply(nodes, `[[`, numeric(1), "depth"))
  for (d in seq(max_depth, 0)) {
    for (id in seq_along(nodes)) {
      nd <- nodes[[id]]
      if (nd$type == "internal" && nd$depth == d) {
        ch <- child_ids(id)
        nodes[[id]]$x <- mean(vapply(nodes[ch], `[[`, numeric(1), "x"))
      }
    }
  }

  draw_ellipse <- function(cx, cy, rx, ry, col, border) {
    th <- seq(0, 2 * pi, length.out = 60)
    polygon(cx + rx * cos(th), cy + ry * sin(th), col = col, border = border)
  }

  old_par <- par(mar = c(0.2, 0.2, if (nzchar(main)) 1.5 else 0.2, 0.2))
  on.exit(par(old_par), add = TRUE)

  plot.new()
  plot.window(xlim = c(0.3, leaf_id + 0.7), ylim = c(-(max_depth + 0.6), 0.6))
  if (nzchar(main)) title(main = main, cex.main = 0.9)

  for (nd in nodes) {
    if (is.na(nd$parent)) next
    p <- nodes[[nd$parent]]
    segments(p$x, -p$depth, nd$x, -nd$depth, col = "gray35")
  }

  for (kind in c("internal", "leaf")) {
    for (nd in nodes) {
      if (nd$type != kind) next
      cx <- nd$x
      cy <- -nd$depth
      if (kind == "leaf") {
        rx <- max(strwidth(nd$label, cex = cex) / 2 + 0.15, 0.45)
        draw_ellipse(cx, cy, rx, 0.23, col = "#B8EEB8", border = "gray40")
      } else {
        rx <- max(strwidth(nd$label, cex = cex) / 2 + 0.15, 0.45)
        rect(cx - rx, cy - 0.24, cx + rx, cy + 0.24,
             col = "#FAFAD2", border = "gray40")
      }
      text(cx, cy, nd$label, cex = cex)
    }
  }

  invisible(x)
}


print.mltree <- function(x, plot = interactive(), ...) {
  cat("Multivariate Linear Regression Tree\n")
  cat(sprintf("  Observations: %d\n", x$T))
  cat(sprintf("  Equations:    %d\n", x$n))
  cat(sprintf("  Regressors:   %d\n", x$q))
  cat(sprintf("  Partition vars: %d (%s)\n", x$p, paste(x$pv_names, collapse = ", ")))
  cat("  Split search: joint coefficient/covariance\n")
  cat("  Split evaluation: coefficient-only pooled covariance BIC\n")
  cat(sprintf("  Leaves: %d, Depth: %d\n", count_leaves(x$tree), tree_depth(x$tree)))
  cat(sprintf("  Trimming: %.2f, Min obs: %d\n", x$trm, x$min_obs))
  cat(sprintf("  Min BIC gain: %.3f\n", x$min_bic_gain))
  cat(sprintf("  Max numeric splits: %s\n", if (is.finite(x$control$max_numeric_splits)) {
    as.character(x$control$max_numeric_splits)
  } else {
    "Inf"
  }))
  cat(sprintf("  Min rank distance: %.3f\n", x$control$min_rank_distance))
  cat(sprintf("  OLS fast path: %s\n", if (x$ols_fast_path_active) "yes" else "no"))
  cat(sprintf("  Global BIC: %.2f\n", x$global_bic))
  cat("\nTree structure:\n")
  print_node(x$tree, "  ")
  if (isTRUE(plot)) plot.mltree(x, ...)
  invisible(x)
}


predict.mltree <- function(object, newz, new_partition_vars = NULL, ...) {
  newz <- as.matrix(newz)
  if (is.null(new_partition_vars)) {
    new_partition_vars <- as.data.frame(newz)
  } else if (!is.data.frame(new_partition_vars)) {
    new_partition_vars <- as.data.frame(new_partition_vars)
  }

  n_new <- nrow(newz)
  pred <- matrix(NA_real_, nrow = n_new, ncol = object$n)
  colnames(pred) <- object$y_names

  for (i in seq_len(n_new)) {
    node <- object$tree
    while (node$type == "internal") {
      if (node$split_type == "numeric") {
        if (as.numeric(new_partition_vars[i, node$split_var]) <= node$split_val) {
          node <- node$left
        } else {
          node <- node$right
        }
      } else {
        if (as.character(new_partition_vars[i, node$split_var]) %in%
            node$split_left_levels) {
          node <- node$left
        } else {
          node <- node$right
        }
      }
    }

    x_i <- kronecker(diag(object$n), newz[i, , drop = FALSE]) %*% object$S
    pred[i, ] <- as.numeric(x_i %*% node$coefficients)
  }

  pred
}
