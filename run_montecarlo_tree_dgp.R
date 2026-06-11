# Pure synthetic three-leaf Monte Carlo for the full mltree procedure.
# The DGP has a known nested tree:
#   leaf 1: x1 > 0.65
#   leaf 2: x1 <= 0.65 and x2 <= 0.50
#   leaf 3: x1 <= 0.65 and x2 > 0.50
#
# The bootstrap is a global no-tree diagnostic: every bootstrap draw is
# generated under the no-split model and re-runs the whole BIC tree algorithm.

suppressMessages(library(parallel))
source("mltree.R")

parse_num_grid <- function(name, default) {
  raw <- Sys.getenv(name, "")
  if (!nzchar(raw)) return(default)
  out <- suppressWarnings(as.numeric(trimws(strsplit(raw, ",")[[1]])))
  out <- out[is.finite(out)]
  if (!length(out)) default else out
}

parse_int_grid <- function(name, default) {
  as.integer(parse_num_grid(name, default))
}

nrep <- as.integer(Sys.getenv("MC_REP", "200"))
B <- as.integer(Sys.getenv("MC_B", "199"))
N <- as.integer(Sys.getenv("MC_N", "500"))
M <- as.integer(Sys.getenv("MC_M", "5"))
ncore <- as.integer(Sys.getenv("MC_CORES", "0"))
seed0 <- as.integer(Sys.getenv("MC_SEED", "20260611"))
min_obs <- as.integer(Sys.getenv("MC_MIN_OBS", "75"))
trm <- as.numeric(Sys.getenv("MC_TRM", "0.15"))

deltas <- parse_num_grid("MC_DELTAS", c(0, 0.5, 1.0, 1.5))
rhos <- parse_num_grid("MC_RHOS", c(0, 0.3, 0.6, 0.9))
depths <- parse_int_grid("MC_DEPTHS", c(2L, 3L, 4L))

out_file <- Sys.getenv("MC_OUT", "results/montecarlo_tree_dgp.txt")
dir.create(dirname(out_file), showWarnings = FALSE, recursive = TRUE)
raw_out_file <- Sys.getenv("MC_RAW_OUT", "")
if (nzchar(raw_out_file)) {
  dir.create(dirname(raw_out_file), showWarnings = FALSE, recursive = TRUE)
  if (file.exists(raw_out_file)) file.remove(raw_out_file)
}

if (is.na(ncore) || ncore <= 0L) ncore <- max(1L, detectCores() - 2L)
ncore <- min(ncore, max(1L, nrep))

c1 <- 0.65
c2 <- 0.50

interp_vec <- function(v, m) {
  if (m == length(v)) return(v)
  approx(seq(0, 1, length.out = length(v)), v,
         xout = seq(0, 1, length.out = m), rule = 2)$y
}

beta_components <- function(m) {
  base5 <- c(0.10, 0.12, 0.15, 0.22, 0.30)
  root5 <- c(0.35, 0.32, 0.28, 0.22, 0.16)
  up5 <- c(0.25, 0.22, 0.18, 0.14, 0.10)
  down5 <- c(0.20, 0.18, 0.15, 0.11, 0.08)
  list(
    base = interp_vec(base5, m),
    root = interp_vec(root5, m),
    up = interp_vec(up5, m),
    down = interp_vec(down5, m)
  )
}

make_S <- function(k) {
  q <- k + 1L
  bn <- as.vector(rbind(paste0("a_", seq_len(k)), paste0("b_", seq_len(k))))
  S <- matrix(0, k * q, 2L * k)
  colnames(S) <- bn
  for (j in seq_len(k)) {
    S[(j - 1L) * q + 1L, (j - 1L) * 2L + 1L] <- 1
    S[(j - 1L) * q + 1L + j, (j - 1L) * 2L + 2L] <- 1
  }
  S
}

equicor_chol <- function(rho, m) {
  Sigma <- matrix(rho, m, m)
  diag(Sigma) <- 1
  chol(Sigma)
}

simulate_tree_dgp <- function(seed, rho, delta, n_obs, m) {
  set.seed(seed)
  x1 <- runif(n_obs)
  x2 <- runif(n_obs)
  zsig <- matrix(rnorm(n_obs * m), n_obs, m)
  u <- matrix(rnorm(n_obs * m), n_obs, m) %*% equicor_chol(rho, m)

  leaf <- ifelse(x1 > c1, 1L, ifelse(x2 <= c2, 2L, 3L))
  bc <- beta_components(m)
  beta_leaf <- rbind(
    bc$base - delta * bc$root,
    bc$base + delta * bc$up,
    bc$base - delta * bc$down
  )
  beta <- beta_leaf[leaf, , drop = FALSE]
  y <- zsig * beta + u

  colnames(y) <- paste0("y", seq_len(m))
  z <- cbind(one = 1, zsig)
  colnames(z) <- c("one", paste0("z", seq_len(m)))
  pv <- data.frame(x1 = x1, x2 = x2)
  list(y = y, z = z, pv = pv, leaf = leaf)
}

fit_no_split <- function(y, z, pv, S) {
  mltree(
    y = y, z = z, partition_vars = pv, S = S,
    trm = trm, max_depth = 0L, min_obs = min_obs,
    prune = FALSE, verbose = FALSE
  )
}

fit_selected_tree <- function(y, z, pv, S, max_depth) {
  ctrl <- mltree_control(
    split_grid = NULL,
    max_numeric_splits = Inf,
    min_rank_distance = 0
  )
  mltree(
    y = y, z = z, partition_vars = pv, S = S,
    trm = trm, max_depth = max_depth, min_obs = min_obs,
    prune = TRUE, verbose = FALSE, min_bic_gain = 0,
    control = ctrl
  )
}

tree_metrics <- function(fit) {
  node <- fit$tree
  leaves <- count_leaves(node)
  root_x1 <- isTRUE(node$type == "internal" && node$split_var_name == "x1")
  root_x1_thr <- if (root_x1) node$split_val else NA_real_
  second_x2 <- FALSE
  second_x2_thr <- NA_real_
  if (root_x1 && isTRUE(node$left$type == "internal")) {
    second_x2 <- isTRUE(node$left$split_var_name == "x2")
    if (second_x2) second_x2_thr <- node$left$split_val
  }
  c(
    leaves = leaves,
    any_tree = as.numeric(leaves > 1L),
    exact3 = as.numeric(leaves == 3L),
    over3 = as.numeric(leaves > 3L),
    root_x1 = as.numeric(root_x1),
    second_x2 = as.numeric(second_x2),
    root_x1_thr = root_x1_thr,
    second_x2_thr = second_x2_thr
  )
}

global_gain <- function(h0, fit) {
  h0$global_bic - fit$global_bic
}

one_boot_gain <- function(y_star, z, pv, S, max_depth) {
  h0_star <- fit_no_split(y_star, z, pv, S)
  fit_star <- fit_selected_tree(y_star, z, pv, S, max_depth)
  global_gain(h0_star, fit_star)
}

one_mc_rep <- function(seed, rho, delta, max_depth, n_obs, m, n_boot) {
  dat <- simulate_tree_dgp(seed, rho, delta, n_obs, m)
  S <- make_S(m)

  out <- tryCatch({
    h0 <- fit_no_split(dat$y, dat$z, dat$pv, S)
    fit <- fit_selected_tree(dat$y, dat$z, dat$pv, S, max_depth)
    g_obs <- global_gain(h0, fit)
    fitted0 <- predict(h0, newz = dat$z, new_partition_vars = dat$pv)
    resid0 <- dat$y - fitted0

    boot_g <- numeric(n_boot)
    for (bb in seq_len(n_boot)) {
      e <- sample(c(-1, 1), n_obs, replace = TRUE)
      y_star <- fitted0 + resid0 * e
      boot_g[bb] <- tryCatch(
        one_boot_gain(y_star, dat$z, dat$pv, S, max_depth),
        error = function(err) NA_real_
      )
    }
    boot_g <- boot_g[is.finite(boot_g)]
    pval <- if (length(boot_g)) {
      (1 + sum(boot_g >= g_obs)) / (length(boot_g) + 1)
    } else {
      NA_real_
    }

    met <- tree_metrics(fit)
    c(
      ok = 1,
      pval = pval,
      reject05 = as.numeric(is.finite(pval) && pval <= 0.05),
      reject10 = as.numeric(is.finite(pval) && pval <= 0.10),
      g_obs = g_obs,
      met,
      n_boot_ok = length(boot_g)
    )
  }, error = function(err) {
    c(
      ok = 0, pval = NA_real_, reject05 = NA_real_, reject10 = NA_real_,
      g_obs = NA_real_, leaves = NA_real_, any_tree = NA_real_,
      exact3 = NA_real_, over3 = NA_real_, root_x1 = NA_real_,
      second_x2 = NA_real_, root_x1_thr = NA_real_,
      second_x2_thr = NA_real_, n_boot_ok = 0
    )
  })
  out
}

summarize_cell <- function(mat, delta, rho, max_depth) {
  ok <- mat[, "ok"] == 1
  good <- mat[ok, , drop = FALSE]
  med_or_na <- function(x) {
    x <- x[is.finite(x)]
    if (!length(x)) NA_real_ else median(x)
  }
  mean_or_na <- function(x) {
    x <- x[is.finite(x)]
    if (!length(x)) NA_real_ else mean(x)
  }
  data.frame(
    delta = delta,
    rho = rho,
    max_depth = max_depth,
    reps = nrow(mat),
    ok_reps = sum(ok),
    fail_rate = mean(!ok),
    reject05 = mean_or_na(good[, "reject05"]),
    reject10 = mean_or_na(good[, "reject10"]),
    any_tree = mean_or_na(good[, "any_tree"]),
    avg_leaves = mean_or_na(good[, "leaves"]),
    exact3 = mean_or_na(good[, "exact3"]),
    over3 = mean_or_na(good[, "over3"]),
    root_x1 = mean_or_na(good[, "root_x1"]),
    second_x2 = mean_or_na(good[, "second_x2"]),
    med_x1_threshold = med_or_na(good[, "root_x1_thr"]),
    med_x2_threshold = med_or_na(good[, "second_x2_thr"]),
    avg_boot_ok = mean_or_na(good[, "n_boot_ok"])
  )
}

run_cell <- function(delta, rho, max_depth) {
  seeds <- sample.int(.Machine$integer.max, nrep)
  if (ncore > 1L) {
    res <- parLapply(
      cl, seeds, one_mc_rep,
      rho = rho, delta = delta, max_depth = max_depth,
      n_obs = N, m = M, n_boot = B
    )
  } else {
    res <- lapply(
      seeds, one_mc_rep,
      rho = rho, delta = delta, max_depth = max_depth,
      n_obs = N, m = M, n_boot = B
    )
  }
  mat <- do.call(rbind, res)
  if (nzchar(raw_out_file)) {
    raw <- data.frame(
      delta = delta,
      rho = rho,
      max_depth = max_depth,
      rep_id = seq_len(nrow(mat)),
      seed = seeds,
      mat,
      check.names = FALSE
    )
    write.table(
      raw, raw_out_file, sep = "\t", row.names = FALSE, quote = FALSE,
      append = file.exists(raw_out_file),
      col.names = !file.exists(raw_out_file)
    )
  }
  summarize_cell(mat, delta, rho, max_depth)
}

cat("\n=== Pure synthetic three-leaf mltree Monte Carlo ===\n")
cat(sprintf(
  "N=%d M=%d R=%d B=%d cores=%d min_obs=%d trm=%.2f seed=%d\n",
  N, M, nrep, B, ncore, min_obs, trm, seed0
))
cat(sprintf("deltas: %s\n", paste(deltas, collapse = ", ")))
cat(sprintf("rhos:   %s\n", paste(rhos, collapse = ", ")))
cat(sprintf("depths: %s\n", paste(depths, collapse = ", ")))
cat("all-threshold search: split_grid=NULL, max_numeric_splits=Inf, min_rank_distance=0\n\n")

set.seed(seed0)

cl <- NULL
if (ncore > 1L) {
  wd <- getwd()
  cl <- makeCluster(ncore)
  on.exit(stopCluster(cl), add = TRUE)
  clusterExport(
    cl,
    c(
      "wd", "c1", "c2", "min_obs", "trm", "interp_vec",
      "beta_components", "make_S", "equicor_chol", "simulate_tree_dgp",
      "fit_no_split", "fit_selected_tree", "tree_metrics", "global_gain",
      "one_boot_gain", "one_mc_rep"
    ),
    envir = environment()
  )
  invisible(clusterEvalQ(cl, {
    setwd(wd)
    source("mltree.R")
    NULL
  }))
  clusterSetRNGStream(cl, seed0)
}

results <- list()
idx <- 0L
for (delta in deltas) {
  for (rho in rhos) {
    for (depth in depths) {
      idx <- idx + 1L
      cat(sprintf(
        "[%02d] delta=%.3f rho=%.3f max_depth=%d ...\n",
        idx, delta, rho, depth
      ))
      results[[idx]] <- run_cell(delta, rho, depth)
      print(results[[idx]], row.names = FALSE)
      cat("\n")
      partial <- do.call(rbind, results)
      write.table(partial, out_file, sep = "\t", row.names = FALSE, quote = FALSE)
    }
  }
}

final <- do.call(rbind, results)
write.table(final, out_file, sep = "\t", row.names = FALSE, quote = FALSE)

cat(sprintf("Saved results to %s\n", out_file))
