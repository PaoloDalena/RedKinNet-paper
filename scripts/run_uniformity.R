# Uniformity of repeated selections over the maximum sets of single families:
# Rscript run_uniformity.R <output directory> [families per scenario] [draws]
# Families with 6 to 20 members and 3 to 30 maximum sets, from synthetic family studies and
# isolates; every family gets its own range of seeds, so that the tests are independent.
# Run from the root of the repository.
args <- commandArgs(trailingOnly = TRUE)
out_dir <- args[1]
n_families <- if (length(args) >= 2) as.integer(args[2]) else 12
n_draws <- if (length(args) >= 3) as.integer(args[3]) else 2000

suppressPackageStartupMessages(library(RedKinNet))
source("R/sim_cohort.R")
source("R/validate.R")

candidates <- function(g) {
  comp <- igraph::components(g)
  out <- list()
  for (f in which(comp$csize >= 6 & comp$csize <= 20)) {
    sub <- igraph::induced_subgraph(g, which(comp$membership == f))
    sets <- enumerate_maximum(sub)
    if (ncol(sets) >= 3 && ncol(sets) <= 30) out[[length(out) + 1]] <- list(graph = sub, sets = sets)
  }
  out
}

set.seed(4242)
pool <- list()
for (scenario in c("family", "isolate")) {
  cohort <- if (scenario == "family") sim_clans(2000, p_sample = 0.7) else
    sim_population(2400, 10, 6, migration = 0.002, sample_frac = c(0.4, 0.3, 0.1), shift = 0.025)
  found <- list()
  for (th in c("first", "second", "third")) found <- c(found, candidates(cohort_network(cohort, th)))
  # Families with more maximum sets first, so that the tests have more categories.
  n_sets <- integer(length(found))
  for (k in seq_along(found)) n_sets[k] <- ncol(found[[k]]$sets)
  for (k in utils::head(order(-n_sets), n_families)) {
    found[[k]]$scenario <- scenario
    pool[[length(pool) + 1]] <- found[[k]]
  }
}

rows <- list()
hits_all <- list()
for (k in seq_along(pool)) {
  sub <- pool[[k]]$graph
  sets <- pool[[k]]$sets
  keys <- set_keys(sets)
  names_sub <- igraph::V(sub)$name
  for (mode in c("uniform", "default")) {
    hits <- integer(ncol(sets))
    for (s in seq_len(n_draws)) {
      kept <- rkn_select_random(sub, uniform = mode == "uniform", seed = 1e5 * k + s, diagnostics = FALSE)$kept
      key <- paste(sort(match(kept, names_sub)), collapse = "-")
      hits[match(key, keys)] <- hits[match(key, keys)] + 1L
    }
    hits_all[[length(hits_all) + 1]] <- data.frame(family = k, scenario = pool[[k]]$scenario, mode = mode,
                                                   set = seq_along(hits), hits = hits, expected = n_draws / length(hits))
    rows[[length(rows) + 1]] <- data.frame(
      family = k, scenario = pool[[k]]$scenario, members = igraph::vcount(sub), n_sets = ncol(sets), mode = mode,
      p_value = stats::chisq.test(hits, p = rep(1 / length(hits), length(hits)))$p.value,
      never_drawn = sum(hits == 0), max_ratio = max(hits) / (n_draws / length(hits)))
  }
}
res <- do.call(rbind, rows)
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
saveRDS(res, file.path(out_dir, "uniformity.rds"))
saveRDS(do.call(rbind, hits_all), file.path(out_dir, "uniformity_hits.rds"))
for (mode in c("uniform", "default")) {
  r <- res[res$mode == mode, ]
  cat(sprintf("%s: %d families, p < 0.001 in %d, maximum sets never drawn in %d families, KS p-value of the p-values %.3f\n",
              mode, nrow(r), sum(r$p_value < 0.001), sum(r$never_drawn > 0),
              suppressWarnings(stats::ks.test(r$p_value, "punif")$p.value)))
}
