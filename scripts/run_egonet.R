# Neighbourhood structure of planted contaminated samples, of samples flagged as contaminated by
# mistake and of the other samples, at the third-degree threshold:
# Rscript run_egonet.R <scenario> <replicate> <output directory>. Run from the root of the repository.
args <- commandArgs(trailingOnly = TRUE)
scenario <- args[1]
replicate <- as.integer(args[2])
out_dir <- args[3]
small <- identical(Sys.getenv("RKN_SMALL"), "true")

suppressPackageStartupMessages(library(RedKinNet))
source("R/sim_cohort.R")

# Seeds differ from those of the validation, so these cohorts are new draws of the same scenarios.
set.seed(5000 + 1000 * match(scenario, c("biobank", "family", "isolate")) + replicate)
t0 <- proc.time()[[3]]
cohort <- switch(scenario,
  biobank = sim_clans(if (small) 1000 else 5000, p_sample = 0.05),
  family = sim_clans(if (small) 500 else 2000, p_sample = 0.7),
  isolate = sim_population(2400, 10, 6, migration = 0.002, sample_frac = c(0.4, 0.3, 0.1),
                           shift = 0.025))
cohort <- plant_anomalies(cohort, n_duplicates = 5, n_contaminated = 5)

pairs_only <- is.null(cohort$matrix)
x <- if (pairs_only) cohort$pairs[, c("id1", "id2", "kinship")] else cohort$matrix
samples <- if (pairs_only) cohort$samples$id
chk <- rkn_check_samples(x, "third", samples = samples)
g <- rkn_graph_from_kinship(x, "third", samples = samples, check = FALSE)

tab <- chk$samples
tab$clustering <- igraph::transitivity(g, type = "local", vids = tab$id)
planted <- cohort$anomalies
tab$group <- "other"
tab$group[tab$id %in% planted$duplicates$duplicate] <- "duplicate copy"
tab$group[tab$id %in% planted$contaminated] <- "contaminated"
tab$flagged <- tab$id %in% chk$contamination$id
tab$group[tab$flagged & !tab$id %in% planted$contaminated] <- "false flag"

res <- list(scenario = scenario, replicate = replicate, n = nrow(tab), pairs_only = pairs_only,
            versions = c(R = R.version.string, RedKinNet = as.character(packageVersion("RedKinNet")),
                         igraph = as.character(packageVersion("igraph"))),
            samples = tab[tab$n_relatives >= 2 | tab$group != "other",
                          c("id", "group", "flagged", "n_relatives", "z_relatives", "z_kinship",
                            "clustering")],
            n_other_isolated = sum(tab$n_relatives < 2 & tab$group == "other"),
            seconds = proc.time()[[3]] - t0)
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
saveRDS(res, file.path(out_dir, sprintf("egonet_%s_%02d.rds", scenario, replicate)))
cat(scenario, replicate, "done in", round(res$seconds), "s;",
    "flagged", sum(tab$flagged), "of which planted", sum(tab$flagged & tab$group == "contaminated"), "\n")
