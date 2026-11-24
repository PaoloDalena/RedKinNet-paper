# Run time and memory of RedKinNet on one synthetic cohort:
# Rscript run_bench.R <scenario> <size> <output directory> [repetitions] [threshold] [steps, comma-separated]
# Run from the root of the repository. Cohorts of 1e6 are ten independent cohorts of 1e5 side by side.
args <- commandArgs(trailingOnly = TRUE)
scenario <- args[1]
size <- as.numeric(args[2])
out_dir <- args[3]
reps <- if (length(args) >= 4) as.integer(args[4]) else 3
threshold <- if (length(args) >= 5) args[5] else "third"

suppressPackageStartupMessages(library(RedKinNet))
source("R/sim_cohort.R")

simulate <- function(n) {
  switch(scenario,
    biobank = sim_clans(n, p_sample = 0.05),
    family = sim_clans(n, p_sample = 0.7),
    isolate = sim_population(round(n * 1.25), 10, 6, migration = 0.002, sample_frac = c(0.4, 0.3, 0.1),
                             shift = 0.025))
}

set.seed(round(size) + match(scenario, c("biobank", "family", "isolate")))
t0 <- proc.time()[[3]]
if (scenario != "isolate" && size > 1e5) {
  parts <- vector("list", size / 1e5)
  for (k in seq_along(parts)) {
    p <- simulate(1e5)
    p$samples$id <- paste0("P", k, "_", p$samples$id)
    p$pairs$id1 <- paste0("P", k, "_", p$pairs$id1)
    p$pairs$id2 <- paste0("P", k, "_", p$pairs$id2)
    parts[[k]] <- p
  }
  samples <- parts[[1]]$samples
  pairs <- parts[[1]]$pairs
  for (k in seq_along(parts)[-1]) {
    samples <- rbind(samples, parts[[k]]$samples)
    pairs <- rbind(pairs, parts[[k]]$pairs)
  }
  cohort <- list(samples = samples, pairs = pairs)
  rm(parts)
} else {
  cohort <- simulate(size)
}
sim_seconds <- proc.time()[[3]] - t0

measure <- function(expr_fn) {
  invisible(gc(reset = TRUE))
  t <- proc.time()
  value <- tryCatch(expr_fn(), error = function(e) structure(conditionMessage(e), class = "bench_error"))
  d <- proc.time() - t
  mem <- gc()
  list(value = value, elapsed = d[["elapsed"]], cpu = d[["user.self"]] + d[["sys.self"]],
       max_mb = sum(mem[, ncol(mem)]))
}

x <- if (!is.null(cohort$matrix)) cohort$matrix else cohort$pairs[, c("id1", "id2", "kinship")]
samples_arg <- if (is.null(cohort$matrix)) cohort$samples$id
rows <- list()
add_row <- function(step, rep, m, extra = list()) {
  failed <- inherits(m$value, "bench_error")
  rows[[length(rows) + 1]] <<- data.frame(scenario = scenario, size = size, threshold = threshold, step = step,
                                          rep = rep, elapsed = m$elapsed, cpu = m$cpu, max_mb = m$max_mb,
                                          error = if (failed) as.character(m$value) else NA_character_,
                                          extra = paste(names(extra), unlist(extra), sep = "=", collapse = ";"),
                                          stringsAsFactors = FALSE)
}

g <- NULL
for (r in seq_len(reps)) {
  m <- measure(function() rkn_graph_from_kinship(x, threshold, samples = samples_arg, covariates = cohort$samples,
                                                 check = FALSE))
  g <- m$value
  add_row("network", r, m)
  m <- measure(function() rkn_check_samples(x, threshold, samples = samples_arg))
  add_row("check_samples", r, m)
}
comp <- igraph::components(g)
crit <- rkn_criterion_cutoff("call_rate", 0.99, prefer = "above")
methods <- list(
  random_default = function(s) rkn_select_random(g, uniform = FALSE, seed = s),
  random_uniform = function(s) rkn_select_random(g, uniform = TRUE, seed = s),
  criteria_default = function(s) rkn_select_criteria(g, crit, seed = s),
  criteria_optimal = function(s) rkn_select_criteria(g, crit, optimal = TRUE, seed = s),
  global_sex = function(s) rkn_select_global(g, "sex", c(F = 0.5), seed = s),
  global_age = function(s) rkn_select_global(g, "age", 50, seed = s),
  global_age_res10 = function(s) rkn_select_global(g, "age", 50, resolution = 10, seed = s),
  tradeoff_sex = function(s) rkn_tradeoff(g, "sex", c(F = 0.5), seed = s)
)
if (length(args) >= 6) methods <- methods[strsplit(args[6], ",", fixed = TRUE)[[1]]]
for (nm in names(methods)) {
  for (r in seq_len(reps)) {
    m <- measure(function() methods[[nm]](r))
    extra <- list()
    if (!inherits(m$value, "bench_error")) {
      v <- m$value
      if (inherits(v, "rkn_selection")) {
        extra$kept <- length(v$kept)
        if (!is.null(v$family_summary$uniform) && nm == "random_uniform") extra$not_uniform <- sum(!v$family_summary$uniform & v$family_summary$family_size > 1)
        if (!is.null(v$global)) extra$n_inexact <- v$global$n_inexact
      } else if (inherits(v, "rkn_tradeoff")) {
        extra$rows <- nrow(v)
        extra$limited <- attr(v, "tradeoff")$limited
      }
    }
    add_row(nm, r, m, extra)
  }
}

out <- list(results = do.call(rbind, rows),
            network = list(n = igraph::vcount(g), edges = igraph::ecount(g), families = comp$no,
                           in_families = sum(comp$csize[comp$csize > 1]), largest = max(comp$csize)),
            sim_seconds = sim_seconds,
            system = list(node = Sys.info()[["nodename"]], R = R.version.string,
                          RedKinNet = as.character(packageVersion("RedKinNet")),
                          igraph = as.character(packageVersion("igraph")),
                          cpu = tryCatch(system("lscpu | grep 'Model name'", intern = TRUE), error = function(e) NA)))
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
saveRDS(out, file.path(out_dir, sprintf("bench_%s_%s_%s.rds", scenario, format(size, scientific = FALSE), threshold)))
cat(sprintf("%s %g %s done\n", scenario, size, threshold))
