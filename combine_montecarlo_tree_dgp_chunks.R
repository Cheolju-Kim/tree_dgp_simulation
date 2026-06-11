#!/usr/bin/env Rscript

# Combine SCC chunks from run_montecarlo_tree_dgp.R.
# Prefer raw replication files for exact summaries:
#   Rscript combine_montecarlo_tree_dgp_chunks.R --input=results/scc --out=results/scc_combined

parse_cli <- function(args) {
  opts <- list()
  for (arg in args) {
    if (!startsWith(arg, "--")) next
    arg <- sub("^--", "", arg)
    kv <- strsplit(arg, "=", fixed = TRUE)[[1L]]
    key <- kv[[1L]]
    value <- if (length(kv) == 1L) TRUE else paste(kv[-1L], collapse = "=")
    opts[[key]] <- value
  }
  opts
}

arg_value <- function(opts, key, default = NULL) {
  if (!is.null(opts[[key]])) opts[[key]] else default
}

read_tsvs <- function(files) {
  if (!length(files)) return(NULL)
  do.call(rbind, lapply(files, function(path) {
    dat <- read.delim(path, stringsAsFactors = FALSE, check.names = FALSE)
    dat$source_file <- basename(path)
    dat
  }))
}

mean_or_na <- function(x) {
  x <- x[is.finite(x)]
  if (!length(x)) NA_real_ else mean(x)
}

median_or_na <- function(x) {
  x <- x[is.finite(x)]
  if (!length(x)) NA_real_ else median(x)
}

summarize_raw_group <- function(d) {
  ok <- d$ok == 1
  good <- d[ok, , drop = FALSE]
  data.frame(
    delta = d$delta[1],
    rho = d$rho[1],
    max_depth = d$max_depth[1],
    reps = nrow(d),
    ok_reps = sum(ok),
    fail_rate = mean(!ok),
    reject05 = mean_or_na(good$reject05),
    reject10 = mean_or_na(good$reject10),
    any_tree = mean_or_na(good$any_tree),
    avg_leaves = mean_or_na(good$leaves),
    exact3 = mean_or_na(good$exact3),
    over3 = mean_or_na(good$over3),
    root_x1 = mean_or_na(good$root_x1),
    second_x2 = mean_or_na(good$second_x2),
    med_x1_threshold = median_or_na(good$root_x1_thr),
    med_x2_threshold = median_or_na(good$second_x2_thr),
    avg_boot_ok = mean_or_na(good$n_boot_ok),
    chunks = length(unique(d$source_file))
  )
}

opts <- parse_cli(commandArgs(trailingOnly = TRUE))
input_dir <- normalizePath(arg_value(opts, "input", "results/scc"), mustWork = FALSE)
out_dir <- normalizePath(arg_value(opts, "out", "results/scc_combined"), mustWork = FALSE)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

raw_files <- list.files(input_dir, pattern = "^tree_dgp_raw_.*\\.txt$", full.names = TRUE)
summary_files <- list.files(input_dir, pattern = "^tree_dgp_.*\\.txt$", full.names = TRUE)
summary_files <- summary_files[!grepl("^tree_dgp_raw_", basename(summary_files))]

if (length(raw_files)) {
  raw <- read_tsvs(raw_files)
  key <- paste(raw$delta, raw$rho, raw$max_depth, sep = "|")
  pieces <- split(raw, key)
  combined <- do.call(rbind, lapply(pieces, summarize_raw_group))
  combined <- combined[order(combined$delta, combined$rho, combined$max_depth), ]
  write.table(raw, file.path(out_dir, "montecarlo_tree_dgp_raw_combined.tsv"),
              sep = "\t", row.names = FALSE, quote = FALSE)
  write.table(combined, file.path(out_dir, "montecarlo_tree_dgp_combined.tsv"),
              sep = "\t", row.names = FALSE, quote = FALSE)
  write.csv(combined, file.path(out_dir, "montecarlo_tree_dgp_combined.csv"),
            row.names = FALSE)
  cat(sprintf("Combined %d raw files into %s\n", length(raw_files), out_dir))
} else if (length(summary_files)) {
  summaries <- read_tsvs(summary_files)
  summaries <- summaries[order(summaries$delta, summaries$rho, summaries$max_depth), ]
  write.table(summaries, file.path(out_dir, "montecarlo_tree_dgp_summaries_bound.tsv"),
              sep = "\t", row.names = FALSE, quote = FALSE)
  write.csv(summaries, file.path(out_dir, "montecarlo_tree_dgp_summaries_bound.csv"),
            row.names = FALSE)
  cat(sprintf("No raw files found. Bound %d summary files into %s\n",
              length(summary_files), out_dir))
} else {
  stop("No tree_dgp output files found in: ", input_dir)
}
