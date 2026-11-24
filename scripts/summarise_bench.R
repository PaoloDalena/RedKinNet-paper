# Summary of the run times: Rscript summarise_bench.R <results directory> <output directory>
# Writes a table of medians and a figure of CPU time against cohort size.
suppressPackageStartupMessages(library(ggplot2))
args <- commandArgs(trailingOnly = TRUE)
in_dir <- args[1]
out_dir <- args[2]
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

rows <- list()
nets <- list()
for (f in list.files(in_dir, pattern = "^bench_.*\\.rds$", full.names = TRUE)) {
  b <- readRDS(f)
  rows[[length(rows) + 1]] <- b$results
  nets[[length(nets) + 1]] <- data.frame(scenario = b$results$scenario[1], size = b$results$size[1], b$network,
                                         node = b$system$node, cpu_model = paste(b$system$cpu, collapse = " "))
}
res <- do.call(rbind, rows)
nets <- do.call(rbind, nets)
ok <- res[is.na(res$error), ]
med <- stats::aggregate(cbind(elapsed, cpu, max_mb) ~ scenario + size + step, ok, stats::median)
errors <- res[!is.na(res$error), c("scenario", "size", "step", "rep", "error")]

labels <- c(network = "Network", check_samples = "Sample check", random_default = "Default rules",
            random_uniform = "Uniform", criteria_default = "Criteria", criteria_optimal = "Criteria, optimal",
            global_sex = "Target proportion", global_age = "Target mean", tradeoff_sex = "Trade-off")
med$function_label <- factor(labels[med$step], levels = labels)
med$scenario <- factor(med$scenario, levels = c("biobank", "family", "isolate"),
                       labels = c("Population cohort", "Family study", "Genetic isolate"))

p <- ggplot(med, aes(size, cpu, colour = function_label)) +
  geom_line() +
  geom_point(size = 1.5) +
  facet_wrap(~ scenario, scales = "free_x") +
  scale_x_log10() +
  scale_y_log10() +
  labs(x = "Samples", y = "CPU time (s)", colour = NULL) +
  theme_bw(base_size = 10) +
  theme(legend.position = "bottom")
ggsave(file.path(out_dir, "scaling.pdf"), p, width = 7.5, height = 3.8)
ggsave(file.path(out_dir, "scaling.png"), p, width = 7.5, height = 3.8, dpi = 200)

saveRDS(list(medians = med, networks = nets, errors = errors), file.path(out_dir, "bench_summary.rds"))
print(nets, row.names = FALSE)
print(stats::reshape(med[, c("scenario", "size", "step", "cpu")], idvar = c("scenario", "size"), timevar = "step",
                     direction = "wide"), row.names = FALSE)
if (nrow(errors) > 0) print(errors, row.names = FALSE)
