# Validation of one synthetic cohort: Rscript run_validation.R <scenario> <replicate> <output directory>
# [n_test] [n_draws]. Run from the root of the repository.
args <- commandArgs(trailingOnly = TRUE)
scenario <- args[1]
replicate <- as.integer(args[2])
out_dir <- args[3]
n_test <- if (length(args) >= 4) as.integer(args[4]) else 6
n_draws <- if (length(args) >= 5) as.integer(args[5]) else 1000
small <- identical(Sys.getenv("RKN_SMALL"), "true")

suppressPackageStartupMessages(library(RedKinNet))
source("R/sim_cohort.R")
source("R/validate.R")

set.seed(1000 * match(scenario, c("biobank", "family", "isolate")) + replicate)
t0 <- proc.time()[[3]]
cohort <- switch(scenario,
  biobank = sim_clans(if (small) 1000 else 5000, p_sample = 0.05),
  family = sim_clans(if (small) 500 else 2000, p_sample = 0.7),
  isolate = sim_population(2400, 10, 6, migration = 0.002, sample_frac = c(0.4, 0.3, 0.1),
                           shift = 0.025))
res <- list(scenario = scenario, replicate = replicate, n = nrow(cohort$samples),
            versions = c(R = R.version.string, RedKinNet = as.character(packageVersion("RedKinNet")),
                         igraph = as.character(packageVersion("igraph"))))
stamp <- function(...) cat(format(Sys.time(), "%H:%M:%S"), ..., "\n")
for (th in c("first", "second", "third")) {
  g <- cohort_network(cohort, th)
  stamp(scenario, th, "network", igraph::vcount(g), "largest family", max(igraph::components(g)$csize))
  sel <- check_selections(g, seed = replicate)
  stamp(scenario, th, "selections")
  glob <- check_global(g, seed = replicate)
  stamp(scenario, th, "global")
  fam <- check_families(g, n_test = n_test, n_draws = n_draws)
  stamp(scenario, th, "families")
  res[[th]] <- list(families = igraph::components(g)$csize, selections = sel, global = glob, family_checks = fam)
}
res$anomalies <- check_anomalies(plant_anomalies(cohort, n_duplicates = 5, n_contaminated = 5))
res$seconds <- proc.time()[[3]] - t0
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
saveRDS(res, file.path(out_dir, sprintf("validation_%s_%02d.rds", scenario, replicate)))
cat(sprintf("%s %02d done in %.0f s\n", scenario, replicate, res$seconds))
